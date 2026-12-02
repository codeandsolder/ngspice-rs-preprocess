use anyhow::{Context, Result, ensure};
use ngspice_rs_preprocess::{
    Cancellation, InputFormat, Options, PreparedBundle, Provenance, Request, SourceInput, prepare,
};
use std::{fs, path::Path, process::Command};

fn prepare_source(path: &Path, format: InputFormat) -> Result<PreparedBundle> {
    prepare(
        &Request {
            format,
            input: SourceInput::File(path.to_owned()),
            libraries: Vec::new(),
            search_paths: Vec::new(),
        },
        &Options::default(),
        &Cancellation::default(),
    )
}

fn rows(directory: &Path, source: &[u8], oracle: bool) -> Result<Option<Vec<Vec<f64>>>> {
    fs::create_dir_all(directory)?;
    fs::write(directory.join("deck.cir"), source)?;
    let mut command = Command::new("ngspice");
    if oracle {
        fs::write(directory.join(".spiceinit"), b"set ngbehavior=psa\n")?;
    } else {
        command.arg("-n");
    }
    let result = command
        .args(["-b", "deck.cir"])
        .current_dir(directory)
        .output();
    let output = match result {
        Ok(output) => output,
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => return Ok(None),
        Err(error) => return Err(error.into()),
    };
    ensure!(
        output.status.success(),
        "ngspice: {}\n{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    let data = fs::read_to_string(directory.join("response.dat"))?;
    let values = data
        .lines()
        .skip(1)
        .map(|line| {
            line.split_whitespace()
                .map(str::parse::<f64>)
                .collect::<std::result::Result<Vec<_>, _>>()
        })
        .collect::<std::result::Result<Vec<_>, _>>()?;
    Ok(Some(values))
}

fn compare(source: &[u8], expected: impl Fn(&[f64])) -> Result<()> {
    let directory = tempfile::tempdir()?;
    let path = directory.path().join("source.cir");
    fs::write(&path, source)?;
    let prepared = prepare_source(&path, InputFormat::PspiceDeck)?;
    let native = rows(
        &directory.path().join("native"),
        &prepared.primary.bytes,
        false,
    )?;
    let oracle = rows(&directory.path().join("oracle"), source, true)?;
    if let (Some(native), Some(oracle)) = (native, oracle) {
        assert_eq!(native.len(), oracle.len());
        assert_ne!(native, [] as [Vec<f64>; 0]);
        for (actual, reference) in native.iter().zip(oracle) {
            assert_eq!(actual.len(), reference.len());
            for (&value, expected) in actual.iter().zip(reference) {
                close(value, expected);
            }
            expected(actual);
        }
    }
    Ok(())
}

fn close(actual: f64, expected: f64) {
    let tolerance = 2e-7 * expected.abs().max(1e-6);
    assert!(
        (actual - expected).abs() <= tolerance,
        "{actual} != {expected}"
    );
}

#[test]
fn behavioral_functions_and_table_match_psa_and_analytic_dc_values() -> Result<()> {
    let source = br"PSpice functions
V1 in 0 -2
E1 out 0 VALUE={LIMIT(V(in),3,-1)+PWR(V(in),2)+PWRS(V(in),2)+STP(V(in))+INT(-2.8)+IF((V(in)<0)&~(V(in)>0),10,20)}
E2 tab 0 VALUE={TABLE(V(in),-1,2,0,5,1,10)*2}
R1 out 0 1k
R2 tab 0 1k
.control
set wr_singlescale
set wr_vecnames
dc V1 -2 2 0.5
wrdata response.dat v(out) v(tab)
quit
.endc
.end
";
    compare(source, |row| {
        let x = row[0];
        let step = if x < 0. {
            0.
        } else if x > 0. {
            1.
        } else {
            0.5
        };
        let condition = if x < 0. { 10. } else { 20. };
        close(
            row[1],
            (x.signum() * x).mul_add(x, x.mul_add(x, x.clamp(-1., 3.))) + step - 2. + condition,
        );
        close(
            row[2],
            2. * if x <= 0. {
                3.0_f64.mul_add(x, 5.)
            } else {
                5.0_f64.mul_add(x, 5.)
            },
        );
    })
}

#[test]
fn ground_identity_and_temperature_parameters_preserve_physics() -> Result<()> {
    let source = br"PSpice local ground and temperature
V1 in 0 3
X1 in out CELL
.SUBCKT CELL GND out
R1 GND out 1k
.ENDS CELL
R2 out 0 1k
Etemp t 0 VALUE={TEMP+VT+1e12*GMIN}
Rtemp t 0 1k
X2 subtemp 0 TEMP_CELL
.SUBCKT TEMP_CELL o n
E1 o n VALUE={TEMP+VT+1e12*GMIN}
.ENDS TEMP_CELL
Rsub subtemp 0 1k
.temp 65
.control
set wr_singlescale
set wr_vecnames
op
wrdata response.dat v(out) v(t) v(subtemp)
quit
.endc
.end
";
    compare(source, |row| {
        close(row[1], 1.5);
        close(row[2], (65.0_f64 + 273.15).mul_add(8.617_330_3e-5, 66.));
        close(row[3], row[2]);
    })
}

#[test]
fn user_functions_shadow_compatibility_helpers_in_their_own_scope() -> Result<()> {
    let source = br"PSpice lexical function definitions
V1 in 0 3
E1 out 0 VALUE={PWR(V(in),2)}
X1 in sub CELL
.SUBCKT CELL a b
.func pwr(x,a) {2*x}
E1 b 0 VALUE={PWR(V(a),2)}
.ENDS CELL
R1 out 0 1k
R2 sub 0 1k
.control
set wr_singlescale
set wr_vecnames
op
wrdata response.dat v(out) v(sub)
quit
.endc
.end
";
    compare(source, |row| {
        close(row[1], 9.);
        close(row[2], 6.);
    })
}

#[test]
fn model_inheritance_and_positional_area_tc_and_subcircuit_parameters() -> Result<()> {
    let source = br"PSpice model and instance mappings
V1 in 0 0.6
D1 in 0 local 2
.model base D(IS=1e-12 N=1)
.model local AKO:base D(IS=2e-12)
V2 res 0 1
R1 res 0 1k TC=0.01,0.0001
X1 out 0 CELL PARAMS: gain=3, offset=4
.SUBCKT CELL a b PARAMS: gain=1, offset=2
E1 a b VALUE={gain+offset}
.ENDS CELL
R2 out 0 1k
.temp 65
.control
set wr_singlescale
set wr_vecnames
op
wrdata response.dat i(V1) i(V2) v(out)
quit
.endc
.end
";
    compare(source, |row| {
        assert!(row[1] < 0.);
        close(
            row[2],
            -1. / (1000. * ((0.0001_f64 * 38.).mul_add(38., 0.01_f64.mul_add(38., 1.)))),
        );
        close(row[3], 7.);
    })
}

#[test]
fn library_imports_are_mapped_and_native_mode_does_not_change() -> Result<()> {
    let directory = tempfile::tempdir()?;
    let root = directory.path().join("root.cir");
    let library = directory.path().join("part.lb");
    fs::write(
        &root,
        b"Title\n.lib \"part.lb\"\nX1 out 0 CELL PARAMS: a=2, b=4\n.end\n",
    )?;
    fs::write(&library, b"*#PSPICE\n.subckt CELL o n PARAMS: a=1, b=2\nE1 o n VALUE={IF(a>0,a+b,0)}\n.ends CELL\n.end\n")?;
    let prepared = prepare_source(&root, InputFormat::PspiceDeck)?;
    let text = std::str::from_utf8(&prepared.primary.bytes)?;
    assert!(text.starts_with("Title\n.func "));
    assert!(text.contains("* #PSPICE"));
    assert!(text.contains("X1 out 0 CELL PARAMS: a=2  b=4"));
    assert!(text.ends_with(".end\n"));
    let Provenance::Native { lines, .. } = &prepared.primary.provenance else {
        anyhow::bail!("missing PSpice source map");
    };
    assert_eq!(lines.len(), text.lines().count());
    let (_, origin) = text
        .lines()
        .zip(lines)
        .find(|(line, _)| line.starts_with("E1"))
        .context("missing source")?;
    assert_eq!(origin.source, library.canonicalize()?);
    assert_eq!(origin.line, 3);
    assert!(
        prepare_source(&root, InputFormat::NativeDeck).is_err()
            || !prepare_source(&root, InputFormat::NativeDeck)?
                .primary
                .bytes
                .windows(5)
                .any(|w| w == b".func")
    );
    let include = prepare_source(&library, InputFormat::PspiceLibrary)?;
    assert!(
        !std::str::from_utf8(&include.primary.bytes)?
            .lines()
            .any(|line| line.eq_ignore_ascii_case(".end"))
    );
    fs::write(&library, b"*#HSPICE\nR1 in 0 1k\n")?;
    assert!(prepare_source(&root, InputFormat::PspiceDeck).is_err());
    Ok(())
}

#[test]
fn model_scope_resolution_and_unsupported_physics_are_explicit() -> Result<()> {
    let directory = tempfile::tempdir()?;
    let path = directory.path().join("test.lib");
    for body in [
        ".model A AKO:B D(IS=1e-12)\n.model B AKO:A D(IS=1e-12)\n",
        ".model A AKO:MISSING D(IS=1e-12)\n",
        ".model A D(IS=1e-12)\n.model B AKO:A NPN(BF=80)\n",
        ".model A NPN(LEVEL={gain})\n",
        ".model A D(IS=1e-12 DEV=5%)\n",
        ".distribution foo\n",
        "U1 INV(1) 0 a b D0\n",
    ] {
        fs::write(&path, body)?;
        assert!(
            prepare_source(&path, InputFormat::PspiceLibrary).is_err(),
            "{body}"
        );
    }
    fs::write(&path, b".model A NPN(LEVEL=2)\n")?;
    let prepared = prepare_source(&path, InputFormat::PspiceLibrary)?;
    let text = std::str::from_utf8(&prepared.primary.bytes)?;
    assert!(text.contains("pspice_mextram50412p1_npn"), "{text}");
    fs::write(&path,b".model base D(IS=1e-12)\n.subckt CELL a b\n.model base D(IS=2e-12)\n.model child AKO:base D(N=2)\nD1 a b child\n.ends CELL\n.model global_child AKO:base D(N=3)\n")?;
    let prepared = prepare_source(&path, InputFormat::PspiceLibrary)?;
    let text = std::str::from_utf8(&prepared.primary.bytes)?;
    assert!(text.contains(".model child D(IS=2e-12 N=2)"), "{text}");
    assert!(
        text.contains(".model global_child D(IS=1e-12 N=3)"),
        "{text}"
    );
    Ok(())
}

#[test]
fn continuous_voltage_switch_matches_cubic_logarithmic_law() -> Result<()> {
    let source = br"PSpice voltage switch
V1 control 0 -1
V2 supply 0 1
S1 supply out control 0 MOD1
R1 out 0 100
.model MOD1 VSWITCH(VON=1 VOFF=0 RON=10 ROFF=1000)
.control
set wr_singlescale
set wr_vecnames
dc V1 -0.5 1.5 0.25
wrdata response.dat v(out) i(V1)
quit
.endc
.end
";
    compare(source, |row| {
        let x = row[0].clamp(0., 1.);
        let weight = x * x * (2.0_f64.mul_add(-x, 3.));
        let resistance = ((10_f64.ln() - 1000_f64.ln()).mul_add(weight, 1000_f64.ln())).exp();
        close(row[1], 100. / (100. + resistance));
        // Evaluate the input loading in picoamps, not with a voltage-scale tolerance.
        close(row[2] * 1e12, -row[0]);
    })
}

#[test]
fn explicit_global_ground_and_literal_dotted_nodes_are_preserved() -> Result<()> {
    let source = br"PSpice global ground
.global gnd
V1 in 0 3
X1 in out CELL
.SUBCKT CELL GND out
R1 GND out 1k
.ENDS CELL
R2 out 0 1k
V2 literal.gnd 0 2
.control
set wr_singlescale
set wr_vecnames
op
wrdata response.dat v(out) v(literal.gnd)
quit
.endc
.end
";
    compare(source, |row| {
        close(row[1], 0.);
        close(row[2], 2.);
    })
}

#[test]
fn switch_identity_tracks_source_scope_and_collision_free_native_name() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.cir");
    let lib = dir.path().join("cell.lib");
    fs::write(
        &root,
        b"Switch identities\n.lib cell.lib\nX1 a b c 0 CELL\n.end\n",
    )?;
    fs::write(&lib, b".subckt CELL a b c n\nS1 a b c n SM\n.model SM VSWITCH(VON=1 VOFF=0 RON=10 ROFF=1k)\nR1 a A__ps_S1 1k\n.ends CELL\n")?;
    let prepared = prepare_source(&root, InputFormat::PspiceDeck)?;
    assert_eq!(prepared.device_identities.len(), 1);
    let identity = &prepared.device_identities[0];
    assert_eq!(identity.source, lib.canonicalize()?.to_string_lossy());
    assert_eq!(identity.scope, ["CELL"]);
    assert_eq!(identity.declared, "S1");
    assert_eq!(identity.displayed, "S1");
    assert_ne!(identity.linked.to_ascii_lowercase(), "a__ps_s1");
    let native = std::str::from_utf8(&prepared.primary.bytes)?;
    assert!(native.contains(&format!("{} %gd(c n) %gd(a b) SM", identity.linked)));
    Ok(())
}

#[test]
fn continuous_current_switch_matches_vendor_cubic_log_resistance() -> Result<()> {
    let source = br"PSpice current switch
I1 0 c -1
V1 c 0 0
V2 supply 0 1
W1 supply out V1 MOD1
R1 out 0 100
.model MOD1 ISWITCH(ION=1 IOFF=0 RON=10 ROFF=1000)
.control
set wr_singlescale
set wr_vecnames
dc I1 -0.5 1.5 0.25
wrdata response.dat v(out) i(V1)
quit
.endc
.end
";
    let directory = tempfile::tempdir()?;
    let path = directory.path().join("source.cir");
    fs::write(&path, source)?;
    let prepared = prepare_source(&path, InputFormat::PspiceDeck)?;
    // The C compatibility frontend substitutes aswitch (log-linear),
    // whereas the vendor specifies the cubic law for current control.
    if let Some(values) = rows(
        &directory.path().join("native"),
        &prepared.primary.bytes,
        false,
    )? {
        assert_eq!(values.len(), 9);
        for row in values {
            let x = row[0].clamp(0., 1.);
            let weight = x * x * (2.0_f64.mul_add(-x, 3.));
            let resistance = ((10_f64.ln() - 1000_f64.ln()).mul_add(weight, 1000_f64.ln())).exp();
            close(row[1], 100. / (100. + resistance));
            close(row[2], row[0]);
        }
    }
    let identity = prepared
        .device_identities
        .first()
        .context("missing current switch identity")?;
    assert_eq!(identity.declared, "W1");
    assert!(identity.linked.starts_with('A'));
    Ok(())
}

#[test]
fn nested_braces_are_grouping_inside_parameter_and_model_expressions() -> Result<()> {
    let source = br"Nested expressions
.param a=2 b={{a+1}*2}
V1 in 0 {b}
X1 in out CELL
.subckt CELL a b params: r=1k
R1 a b {{r*2}+r}
.ends
R2 out 0 3k
.model DM D(IS={{1e-12*2}+1e-12})
D1 0 out DM
.control
set wr_singlescale
set wr_vecnames
op
wrdata response.dat v(in) v(out)
quit
.endc
.end
";
    compare(source, |row| {
        close(row[1], 6.);
        close(row[2], 3.);
    })
}

#[test]
fn cur_table_and_conditional_local_ground_preserve_sign_and_topology() -> Result<()> {
    let source = br"Current table and conditional ground
V1 in 0 0.5
G1 out 0 CUR={TABLE(V(in),0,0,1,1m)}
R1 out 0 1k
V2 source 0 3
X1 source divided CELL
.subckt CELL GND out
.param a=2
.if (a>1)
R1 GND out 1k
.else
R1 GND out 2k
.endif
.ends
R2 divided 0 1k
.control
set wr_singlescale
set wr_vecnames
op
wrdata response.dat v(out) v(divided)
quit
.endc
.end
";
    compare(source, |row| {
        close(row[1], -0.5);
        close(row[2], 1.5);
    })
}

#[test]
fn model_temperature_inheritance_preserves_measurement_and_operating_coordinates() -> Result<()> {
    let directory = tempfile::tempdir()?;
    let path = directory.path().join("source.cir");
    let source = br"Temperature model inheritance
.param base_temp=25 delta=10
V1 a 0 1
V2 b 0 1
V3 c 0 1
V4 d 0 1
V5 e 0 1
R1 a 0 ABSOLUTE 1k
R2 b 0 RELATIVE 1k
R3 c 0 DERIVED 1k
R4 d 0 AMBIENT 1k
R5 e 0 DERIVED2 1k
.model ABSOLUTE RES(R=1 TC1=0.001 T_MEASURED=0 T_ABS={base_temp})
.model RELATIVE AKO:ABSOLUTE RES(T_REL_GLOBAL={delta})
.model DERIVED AKO:ABSOLUTE RES(T_REL_LOCAL={delta})
.model AMBIENT AKO:RELATIVE RES(T_REL_LOCAL={delta})
.model DERIVED2 AKO:DERIVED RES(T_REL_LOCAL=5)
.temp 100
.control
set wr_singlescale
set wr_vecnames
op
wrdata response.dat i(v1) i(v2) i(v3) i(v4) i(v5)
quit
.endc
.end
";
    fs::write(&path, source)?;
    let prepared = prepare_source(&path, InputFormat::PspiceDeck)?;
    let native = std::str::from_utf8(&prepared.primary.bytes)?;
    assert!(!native.to_ascii_lowercase().contains("t_rel_"));
    assert!(!native.to_ascii_lowercase().contains("t_abs"));
    assert!(!native.to_ascii_lowercase().contains("t_measured"));
    // Independent vendor-defined temperature coordinates. The C compatibility
    // frontend does not implement T_REL_LOCAL and can miss T_MEASURED when
    // T_ABS also occurs, so it is not the oracle for this particular case.
    if let Some(rows) = rows(
        &directory.path().join("native"),
        &prepared.primary.bytes,
        false,
    )? {
        assert_eq!(rows.len(), 1);
        assert_eq!(rows[0].len(), 6);
        for (&current, temperature) in rows[0][1..].iter().zip([25., 110., 35., 100., 40.]) {
            close(
                current,
                -1. / (1000. * (0.001_f64.mul_add(temperature, 1.))),
            );
        }
    }
    Ok(())
}

#[test]
fn conflicting_model_temperature_customizations_fail() -> Result<()> {
    let directory = tempfile::tempdir()?;
    let path = directory.path().join("source.lib");
    for input in [
        ".model D1 D(T_ABS=20 T_REL_GLOBAL=5)\n",
        ".model D1 D(T_REL_LOCAL=5)\n",
        ".model D1 D(T_ABS=20)\n.model D2 AKO:D1 D(T_REL_LOCAL=5 T_ABS=30)\n",
    ] {
        fs::write(&path, input)?;
        assert!(
            prepare_source(&path, InputFormat::PspiceLibrary).is_err(),
            "{input}"
        );
    }
    Ok(())
}

#[test]
fn passive_model_multipliers_bind_in_declaration_scope_and_per_occurrence() -> Result<()> {
    let directory = tempfile::tempdir()?;
    let path = directory.path().join("source.cir");
    let source = br"Scoped passive multipliers
.param scale=2
V1 a 0 1
V2 b 0 1
V3 c 0 1
V4 d 0 1
X1 a 0 GLOBAL
X2 b 0 LOCAL PARAMS: scale=3
X3 c 0 LOCAL PARAMS: scale=7
R4 d 0 DERIVED 1k
.subckt GLOBAL p n
.param scale=9
R1 p n RM 1k
.ends GLOBAL
.subckt LOCAL p n PARAMS: scale=1
.model RM RES(R={scale})
XH p n NESTED
.subckt NESTED a b
R1 a b RM 1k
.ends NESTED
.ends LOCAL
.model RM RES(R={scale})
.model DERIVED AKO: RM RES(R=4)
.control
set wr_singlescale
set wr_vecnames
op
wrdata response.dat i(v1) i(v2) i(v3) i(v4)
quit
.endc
.end
";
    fs::write(&path, source)?;
    let prepared = prepare_source(&path, InputFormat::PspiceDeck)?;
    if let Some(values) = rows(
        &directory.path().join("native"),
        &prepared.primary.bytes,
        false,
    )? {
        assert_eq!(values.len(), 1);
        for (&current, factor) in values[0][1..].iter().zip([2., 3., 7., 4.]) {
            close(current, -1. / (1000. * factor));
        }
    }
    let Provenance::Native { lines, .. } = &prepared.primary.provenance else {
        anyhow::bail!("missing passive multiplier provenance");
    };
    let emitted = std::str::from_utf8(&prepared.primary.bytes)?;
    assert_eq!(lines.len(), emitted.lines().count());
    for (text, origin) in emitted.lines().zip(lines) {
        if text.starts_with(".param ps_passive_") {
            assert!(
                std::str::from_utf8(source)?
                    .lines()
                    .nth(origin.line - 1)
                    .context("missing original model card")?
                    .starts_with(".model")
            );
        }
    }
    Ok(())
}

#[test]
fn linear_passive_model_multipliers_preserve_complex_ac_admittance() -> Result<()> {
    let directory = tempfile::tempdir()?;
    let path = directory.path().join("source.cir");
    let source = br"Passive AC analytic fixture
.param factor=2
V1 r 0 AC 1
V2 c 0 AC 1
I1 0 l AC 1
R1 r 0 RM 1k
C1 c 0 CM 1n
L1 l 0 LM 1m
.model RM RES(R={factor} TC1=0.001 T_MEASURED=0 T_ABS=25)
.model CM CAP(C={factor} TC1=0.001 T_MEASURED=0 T_ABS=25 VC1=0 VC2=0)
.model LM IND(L={factor} TC1=0.001 T_MEASURED=0 T_ABS=25 IL1=0 IL2=0)
.temp 100
.control
set wr_singlescale
set wr_vecnames
ac lin 3 1000 3000
wrdata response.dat i(v1) i(v2) v(l)
quit
.endc
.end
";
    fs::write(&path, source)?;
    let prepared = prepare_source(&path, InputFormat::PspiceDeck)?;
    if let Some(values) = rows(
        &directory.path().join("native"),
        &prepared.primary.bytes,
        false,
    )? {
        assert_eq!(values.len(), 3);
        for row in values {
            assert_eq!(row.len(), 7);
            let omega = std::f64::consts::TAU * row[0];
            let factor = 2. * 1.025;
            let expected = [
                -1. / (1000. * factor),
                0.,
                0.,
                -omega * 1e-9 * factor,
                0.,
                omega * 1e-3 * factor,
            ];
            for (&value, expected) in row[1..].iter().zip(expected) {
                close(value, expected);
            }
        }
    }
    Ok(())
}

#[test]
fn nonlinear_passive_models_preserve_scope_temperature_and_initial_coordinates() -> Result<()> {
    let directory = tempfile::tempdir()?;
    let path = directory.path().join("source.cir");
    let source = br"Polynomial passive declaration binding
.param a=0.2
.model CM CAP(C=2 VC1={a} VC2=0.07 TC1=0.001 T_MEASURED=0 T_ABS=25)
.model LM IND(L=3 IL1=-0.1 IL2=0.02 TC2=0.001 T_REL_GLOBAL=5)
C1 c 0 CM 1n IC=-2
L1 l 0 LM 1m IC=-0.5
.subckt cell p n params: a=0.4 base=2
.model CM CAP(C={base} VC1={a})
C2 p n CM {base*1n} IC={-a}
.ends cell
X1 c 0 cell a=0.1 base=3
X2 l 0 cell a=0 base=4
.end
";
    fs::write(&path, source)?;
    let prepared = prepare_source(&path, InputFormat::PspiceDeck)?;
    let text = std::str::from_utf8(&prepared.primary.bytes)?.to_ascii_lowercase();
    let cards = model_normalize_ngspice::model_card::parse_model_cards(&prepared.primary.bytes)?;
    let model = cards
        .iter()
        .find(|card| card.name.eq_ignore_ascii_case("CM"))
        .context("missing original capacitor model")?;
    assert_eq!(model.family, "pspice_cap");
    assert_eq!(
        cards
            .iter()
            .filter(|card| card.family == "pspice_cap")
            .count(),
        2
    );
    assert_eq!(
        cards
            .iter()
            .filter(|card| card.family == "pspice_ind")
            .count(),
        1
    );
    for field in [
        "vc1={a}",
        "vc2=0.07",
        "tc1=0.001",
        "tnom=0",
        "temp=25",
        "il1=-0.1",
        "il2=0.02",
        "tc2=0.001",
        "dtemp=5",
    ] {
        assert!(text.contains(field), "{field}: {text}");
    }
    assert!(text.contains("c1 c 0 cm 1n"), "{text}");
    assert!(text.contains("l1 l 0 lm 1m"), "{text}");
    assert!(text.contains("c2 p n cm {base*1n}"), "{text}");
    assert!(!text.contains("ic="), "{text}");
    let policy = prepared
        .initial_conditions
        .context("missing passive IC policy")?;
    let devices = policy.devices;
    assert_eq!(devices.len(), 3);
    for (device, target, scope) in [
        ("C1", "-2", None),
        ("L1", "-0.5", None),
        ("C2", "{-a}", Some("cell")),
    ] {
        let declaration = devices
            .iter()
            .find(|d| d.device.eq_ignore_ascii_case(device))
            .context("missing IC declaration")?;
        assert_eq!(declaration.target.as_deref(), Some(target));
        assert_eq!(declaration.scope.first().map(String::as_str), scope);
        assert_eq!(declaration.mode.as_deref(), Some("2"));
    }
    assert!(!text.contains("ps_passive_"), "{text}");
    Ok(())
}

#[test]
fn nonlinear_passive_coefficients_require_values_and_compatible_instances() -> Result<()> {
    let directory = tempfile::tempdir()?;
    let path = directory.path().join("source.lib");
    for source in [
        ".model CM CAP(VC1)\n",
        ".model CM CAP(VC2=0.1 C)\n",
        ".model LM IND(IL2)\n",
        ".model LM IND(IL1=0.1)\nC1 a b LM 1n\n",
        ".model CM CAP(VC1=0.1)\nC1 a b CM IC=1\n",
    ] {
        fs::write(&path, source)?;
        assert!(
            prepare_source(&path, InputFormat::PspiceLibrary).is_err(),
            "{source}"
        );
    }
    Ok(())
}

#[test]
fn ako_nonlinear_storage_inherits_coefficients_and_local_temperature() -> Result<()> {
    let directory = tempfile::tempdir()?;
    let path = directory.path().join("source.lib");
    fs::write(
        &path,
        br".model base CAP(C=2 VC1=0.1 VC2=0.02 T_ABS=25)
.model child AKO:base CAP(VC2=0.03 T_REL_LOCAL=5)
.model linear AKO:base CAP(VC1=0 VC2=0)
",
    )?;
    let prepared = prepare_source(&path, InputFormat::PspiceLibrary)?;
    let text = std::str::from_utf8(&prepared.primary.bytes)?.to_ascii_lowercase();
    let cards = model_normalize_ngspice::model_card::parse_model_cards(&prepared.primary.bytes)?;
    let child = cards
        .iter()
        .find(|card| card.name.eq_ignore_ascii_case("child"))
        .context("missing inherited storage model")?;
    assert_eq!(child.family, "pspice_cap");
    let field = |name: &str| {
        child
            .parameters
            .iter()
            .rev()
            .find(|p| p.name.eq_ignore_ascii_case(name))
            .and_then(|p| p.expression.as_deref())
    };
    assert_eq!(field("vc1"), Some("0.1"));
    assert_eq!(field("vc2"), Some("0.03"));
    assert!(
        field("temp").is_some_and(|temp| temp.contains("25") && temp.contains('5')),
        "{text}"
    );
    let linear = cards
        .iter()
        .find(|card| card.name.eq_ignore_ascii_case("linear"))
        .context("missing linear override")?;
    assert!(linear.family.eq_ignore_ascii_case("c"), "{text}");
    Ok(())
}

#[test]
fn switch_control_loading_and_gmin_builtin_follow_circuit_option() -> Result<()> {
    let directory = tempfile::tempdir()?;
    let path = directory.path().join("source.cir");
    let source = br"Switch control loading
.options gmin=1e-9
V1 a 0 1
V2 b 0 1
V3 supply 0 1
S1 supply out a 0 THRESHOLD
S2 supply out2 b 0 CONTINUOUS
R1 out 0 100
R2 out2 0 100
.model THRESHOLD VSWITCH(VT=0.5 VH=0 TD=0 RON=10 ROFF=1000)
.model CONTINUOUS VSWITCH(RON=10 ROFF=1000)
E1 report 0 VALUE={1e9*GMIN}
R3 report 0 1k
.control
set wr_singlescale
set wr_vecnames
op
wrdata response.dat i(v1) i(v2) v(out2) v(report)
quit
.endc
.end
";
    fs::write(&path, source)?;
    let request = Request {
        format: InputFormat::PspiceDeck,
        input: SourceInput::File(path),
        libraries: Vec::new(),
        search_paths: Vec::new(),
    };
    let error = prepare(&request, &Options::default(), &Cancellation::default())
        .expect_err("C reference does not implement the source short-transition contract");
    assert!(format!("{error:#}").contains("prepared solver target"));
    let prepared = prepare(
        &request,
        &Options {
            model_target: ngspice_rs_preprocess::ModelTarget::PreparedSolverV1,
            ..Options::default()
        },
        &Cancellation::default(),
    )?;
    let text = std::str::from_utf8(&prepared.primary.bytes)?;
    let threshold = prepared
        .device_identities
        .iter()
        .find(|identity| identity.declared.eq_ignore_ascii_case("S1"))
        .context("missing short-transition switch identity")?;
    let cards = model_normalize_ngspice::model_card::parse_model_cards(&prepared.primary.bytes)?;
    let card = cards
        .iter()
        .find(|card| card.name.eq_ignore_ascii_case("THRESHOLD"))
        .context("missing short-transition switch model")?;
    assert_eq!(card.family, "preprocess_timed_switch");
    assert!(
        text.contains(&format!(
            "{} %vd(a 0) %gd(supply out) THRESHOLD",
            threshold.linked
        )),
        "{text}"
    );
    assert!(text.contains("G__ps_S1 a 0 a 0 1e-9"), "{text}");
    // C ngspice does not implement the qualified native instantaneous
    // descriptor. Isolate the actual emitted control shunt and continuous
    // switch for independent numerical checking; the native solver suite
    // exercises the abrupt conducting branch and threshold equality.
    let c_witness = text
        .lines()
        .filter(|line| {
            let first = line.split_ascii_whitespace().next().unwrap_or_default();
            !(first.eq_ignore_ascii_case(&threshold.linked)
                || (first.eq_ignore_ascii_case(".model")
                    && line
                        .split_ascii_whitespace()
                        .nth(1)
                        .is_some_and(|name| name.eq_ignore_ascii_case("THRESHOLD"))))
        })
        .collect::<Vec<_>>()
        .join("\n")
        + "\n";
    if let Some(values) = rows(
        &directory.path().join("native"),
        c_witness.as_bytes(),
        false,
    )? {
        assert_eq!(values.len(), 1);
        let row = &values[0];
        close(row[1] * 1e9, -1.);
        close(row[2] * 1e9, -1.);
        close(row[3], 100. / 110.);
        close(row[4], 1.);
    }
    Ok(())
}

fn threshold_field<'a>(
    card: &'a model_normalize_ngspice::model_card::ModelCard,
    name: &str,
) -> Result<&'a str> {
    card.parameters
        .iter()
        .find(|field| field.name.eq_ignore_ascii_case(name))
        .and_then(|field| field.expression.as_deref())
        .with_context(|| format!("missing {}.{name}", card.name))
}
fn check_threshold_aliases(
    prepared: &PreparedBundle,
    child: &model_normalize_ngspice::model_card::ModelCard,
    text: &str,
) -> Result<()> {
    let Provenance::Native { lines, .. } = &prepared.primary.provenance else {
        anyhow::bail!("missing short-transition source map");
    };
    for (name, expression) in [("vt", "threshold"), ("td_on", "delay")] {
        let alias = threshold_field(child, name)?
            .strip_prefix('{')
            .and_then(|value| value.strip_suffix('}'))
            .context("expected scoped inherited alias")?;
        assert_ne!(alias, expression);
        let expected = format!(".param {alias}={{{expression}}}");
        let (_, origin) = text
            .lines()
            .zip(lines)
            .find(|(line, _)| line.eq_ignore_ascii_case(&expected))
            .with_context(|| format!("missing inherited setter alias {expected}: {text}"))?;
        assert_eq!(
            origin.line, 3,
            "alias must be emitted at the original model declaration"
        );
    }
    Ok(())
}

#[test]
fn short_transition_switches_bind_scoped_setters_and_transport_policy() -> Result<()> {
    use model_normalize_ngspice::model_card::parse_model_cards;
    let directory = tempfile::tempdir()?;
    let path = directory.path().join("source.cir");
    let source = br"Lexical short-transition switches
.param threshold=-1 delay=0
.model BASE VSWITCH(VT={threshold} VH=.25 TD={delay} RON=10)
.subckt CELL p n cp cn PARAMS: threshold=99 delay=2n local_r=20
.model CHILD AKO:BASE VSWITCH(RON={local_r})
S1 p n cp cn CHILD
.ends CELL
X1 supply 0 control 0 CELL PARAMS: local_r=30
X2 supply 0 control 0 CELL PARAMS: local_r=50
Vsense sense 0 0
W1 supply 0 Vsense CURRENT
.model CURRENT ISWITCH(IT=-1m IH=.25m TD=2n)
.end
";
    fs::write(&path, source)?;
    let request = Request {
        format: InputFormat::PspiceDeck,
        input: SourceInput::File(path),
        libraries: Vec::new(),
        search_paths: Vec::new(),
    };
    let error = prepare(&request, &Options::default(), &Cancellation::default())
        .expect_err("C reference does not implement the source short-transition contract");
    assert!(format!("{error:#}").contains("prepared solver target"));
    let prepared = prepare(
        &request,
        &Options {
            model_target: ngspice_rs_preprocess::ModelTarget::PreparedSolverV1,
            ..Options::default()
        },
        &Cancellation::default(),
    )?;
    let text = std::str::from_utf8(&prepared.primary.bytes)?;
    let cards = parse_model_cards(&prepared.primary.bytes)?;
    let child = cards
        .iter()
        .find(|card| card.name.eq_ignore_ascii_case("CHILD"))
        .context("missing inherited short-transition model")?;
    let base = cards
        .iter()
        .find(|card| card.name.eq_ignore_ascii_case("BASE"))
        .context("missing base short-transition model")?;
    let current = cards
        .iter()
        .find(|card| card.name.eq_ignore_ascii_case("CURRENT"))
        .context("missing current-controlled short-transition model")?;
    for card in [child, base, current] {
        assert_eq!(card.family, "preprocess_timed_switch");
        assert_eq!(threshold_field(card, "instantaneous")?, "1");
        assert_eq!(threshold_field(card, "threshold_policy")?, "1");
        assert_eq!(threshold_field(card, "delay_policy")?, "2");
        assert!(
            card.parameters
                .iter()
                .all(|field| !field.name.eq_ignore_ascii_case("inclusive_rise"))
        );
        assert_eq!(
            threshold_field(card, "td_on")?,
            threshold_field(card, "td_off")?
        );
        assert!(card.parameters.iter().all(|field| {
            !["td", "it", "ih"]
                .iter()
                .any(|name| field.name.eq_ignore_ascii_case(name))
        }));
    }
    assert_eq!(threshold_field(base, "vt")?, "{threshold}");
    assert_eq!(threshold_field(base, "td_on")?, "{delay}");
    assert_eq!(threshold_field(child, "ron")?, "{local_r}");
    assert_eq!(threshold_field(child, "vh")?, ".25");
    assert_eq!(threshold_field(current, "vt")?, "-1m");
    assert_eq!(threshold_field(current, "vh")?, ".25m");
    assert_eq!(threshold_field(current, "td_on")?, "2n");
    check_threshold_aliases(&prepared, child, text)?;
    for (name, ports) in [
        ("S1", "%vd(cp cn) %gd(p n) CHILD"),
        ("W1", "%vnam(Vsense) %gd(supply 0) CURRENT"),
    ] {
        let identity = prepared
            .device_identities
            .iter()
            .find(|identity| identity.declared.eq_ignore_ascii_case(name))
            .with_context(|| format!("missing source switch identity {name}"))?;
        assert!(
            text.contains(&format!("{} {ports}", identity.linked)),
            "{text}"
        );
    }
    assert!(!text.contains("H__ps_W1"), "{text}");
    Ok(())
}

#[test]
fn laplace_source_dialects_preserve_rational_numerator_and_poles() -> Result<()> {
    let directory = tempfile::tempdir()?;
    for (name, format, voltage, current) in [
        (
            "pspice",
            InputFormat::PspiceDeck,
            "E1 out 0 LAPLACE {V(in,ref)} = {(2+3*s*tau)/(1+2*s*tau+(s*tau)^2)}",
            "G1 gout 0 LAPLACE {V(in,ref)} = {(2+3*s*tau)/(1+2*s*tau+(s*tau)^2)}",
        ),
        (
            "simetrix",
            InputFormat::SimetrixDeck,
            "E1 out 0 LAPLACE {V(in,ref)} {(2+3*s*tau)/(1+2*s*tau+(s*tau)^2)}",
            "G1 gout 0 LAPLACE {V(in,ref)} {(2+3*s*tau)/(1+2*s*tau+(s*tau)^2)}",
        ),
        (
            "ltspice",
            InputFormat::NativeDeck,
            "E1 out 0 in ref Laplace=(2+3*s*tau)/(1+2*s*tau+(s*tau)^2)",
            "G1 gout 0 in ref Laplace=(2+3*s*tau)/(1+2*s*tau+(s*tau)^2)",
        ),
    ] {
        let path = directory.path().join(format!("{name}.cir"));
        let source = format!(
            "* Rational transfer syntax\n.param tau=1m\nV1 in ref dc 1 ac 1\nVref ref 0 3\n{voltage}\n{current}\nR1 out 0 1k\nRg gout 0 1\n.end\n"
        );
        fs::write(&path, &source)?;
        let prepared =
            prepare_source(&path, format).with_context(|| format!("preparing {name}"))?;
        let native = std::str::from_utf8(&prepared.primary.bytes)?;
        assert!(native.contains("s_xfer"), "{name}: {native}");
        assert!(
            !native.to_ascii_lowercase().contains(" laplace"),
            "{name}: {native}"
        );
        // The analysis harness is deliberately native and independent of
        // the source dialect's analysis declaration projection.
        let native = format!(
            "{}.control\nset wr_singlescale\nset wr_vecnames\nac lin 5 100 500\nwrdata response.dat v(out) v(gout)\nquit\n.endc\n.end\n",
            native
                .strip_suffix(".end\n")
                .context("missing native terminator")?
        );
        let result = rows(&directory.path().join(name), native.as_bytes(), false)
            .with_context(|| format!("native {name}: {native}"))?;
        if let Some(values) = result {
            assert_eq!(values.len(), 5);
            for row in values {
                let [frequency, real, imaginary, current_real, current_imaginary] = row.as_slice()
                else {
                    anyhow::bail!("unexpected AC row {row:?}");
                };
                // Evaluate the second-order rational function independently at s=jω.
                let omega = std::f64::consts::TAU * frequency * 0.001;
                let dr = omega.mul_add(-omega, 1.);
                let di = 2. * omega;
                let ni = 3. * omega;
                let scale = dr.mul_add(dr, di * di);
                close(*real, 2.0_f64.mul_add(dr, ni * di) / scale);
                close(*imaginary, ni.mul_add(dr, -2. * di) / scale);
                close(*current_real, -*real);
                close(*current_imaginary, -*imaginary);
            }
        }
    }
    Ok(())
}

#[test]
fn singleton_polynomial_gain_survives_native_pspice_admission() -> Result<()> {
    let source = br"PSpice singleton polynomial
V1 in 0 -2
Vs sense 0 0
Is 0 sense -2
E1 e 0 POLY(1) in 0 7
H1 h 0 POLY(1) Vs 7
G1 0 g POLY(1) in 0 7
F1 0 f POLY(1) Vs 7
Rg g 0 1
Rf f 0 1
.control
set wr_singlescale
set wr_vecnames
op
wrdata response.dat v(e) v(h) v(g) v(f)
quit
.endc
.end
";
    let directory = tempfile::tempdir()?;
    let path = directory.path().join("source.cir");
    fs::write(&path, source)?;
    let prepared = prepare_source(&path, InputFormat::PspiceDeck)?;
    if let Some(values) = rows(
        &directory.path().join("native"),
        &prepared.primary.bytes,
        false,
    )? {
        assert_eq!(values.len(), 1);
        assert_eq!(values[0].len(), 5);
        for &value in &values[0][1..] {
            close(value, -14.);
        }
    }
    Ok(())
}

#[test]
fn ekv_level_five_preserves_dialect_and_polarity() -> Result<()> {
    let directory = tempfile::tempdir()?;
    let path = directory.path().join("ekv.lib");
    fs::write(&path, b".model base NMOS(LEVEL=5 KP=50u)\n.model child AKO:base NMOS(VTO=0.6)\n.model p PMOS(LEVEL=5 VTO=-0.5)\n")?;
    let prepared = prepare_source(&path, InputFormat::PspiceLibrary)?;
    let text = std::str::from_utf8(&prepared.primary.bytes)?;
    assert!(text.contains(".model base pspice_ekv26_nmos("), "{text}");
    assert!(text.contains(".model child pspice_ekv26_nmos("), "{text}");
    assert!(text.contains(".model p pspice_ekv26_pmos("), "{text}");
    Ok(())
}

#[test]
fn mextram_level_two_preserves_source_family_and_substrate() -> Result<()> {
    let directory = tempfile::tempdir()?;
    let path = directory.path().join("mextram.cir");
    fs::write(&path, b"MEXTRAM source\nQ1 c b e base 2\nQ2 c b e [sub] child 3\nQ3 c b e p\n.model base NPN(LEVEL=2 BF=180)\n.model child AKO:base NPN(IS=30a)\n.model p PNP(LEVEL=2 EXPHI=1)\n.model classic NPN(LEVEL=1)\n.end\n")?;
    let prepared = prepare_source(&path, InputFormat::PspiceDeck)?;
    let text = std::str::from_utf8(&prepared.primary.bytes)?;
    assert!(
        text.contains(".model base pspice_mextram50412p1_npn("),
        "{text}"
    );
    assert!(
        text.contains(".model child pspice_mextram50412p1_npn("),
        "{text}"
    );
    assert!(
        text.contains(".model p pspice_mextram50412p1_pnp("),
        "{text}"
    );
    assert!(text.contains(".model classic NPN("), "{text}");
    assert!(text.contains("Q1 c b e base area=2"), "{text}");
    assert!(text.contains("Q2 c b e sub child area=3"), "{text}");
    Ok(())
}

#[test]
fn optional_ports_preserve_root_nodes_through_nested_calls() -> Result<()> {
    // Independent PSpice 9.1 .OP witness:
    // outtop = outnest = 3.3333 V, outexp = 4 V; Xnested.foo = 9 V.
    // Implicit global references are also used from within the definition.
    let directory = tempfile::tempdir()?;
    let path = directory.path().join("source.cir");
    fs::write(
        &path,
        br"Optional root node binding
Vfoo foo 0 3
Vbar bar 0 5
Vglob $G_DEMO 0 7
.subckt inner y OPTIONAL: p=foo q=$g_demo r=0 PARAMS: rval=1k
R1 y p {rval}
R2 y q {rval}
R3 y r {rval}
.ends
.subckt middle y
Vlocal foo 0 9
X1 y inner
.ends
.subckt outer y local
Xmiddle y middle
Rlocal local foo 1k
Vouter foo 0 11
.ends
Xtop outtop inner
Xnested outnest outlocal outer
Xexplicit outexp bar inner
Xfull outfull bar foo 0 inner PARAMS: rval=2k
Rload outlocal 0 1k
.OP
.END
",
    )?;
    let prepared = prepare_source(&path, InputFormat::PspiceDeck)?;
    let native = String::from_utf8(prepared.primary.bytes)?;
    assert!(
        !native.to_ascii_uppercase().contains("OPTIONAL:"),
        "{native}"
    );
    assert!(!native.to_ascii_uppercase().contains("$G_DEMO"), "{native}");
    assert!(native.contains(".global "), "{native}");
    // A native control script is a verification harness, not a source
    // analysis rewrite. No helper voltage source aliases the local foo.
    let mut deck = native
        .lines()
        .filter(|line| !line.trim().eq_ignore_ascii_case(".end"))
        .collect::<Vec<_>>()
        .join("\n");
    deck.push_str("\n.control\nset wr_singlescale\nset wr_vecnames\nop\nwrdata response.dat v(outtop) v(outnest) v(outexp) v(outfull) v(outlocal) v(xnested.foo) v(xnested.xmiddle.foo)\nquit\n.endc\n.end\n");
    if let Some(observations) = rows(&directory.path().join("native"), deck.as_bytes(), false)? {
        assert_eq!(observations.len(), 1);
        let row = &observations[0];
        assert_eq!(row.len(), 8, "{row:?}");
        for (&value, expected) in
            row[1..]
                .iter()
                .zip([10. / 3., 10. / 3., 4., 8. / 3., 5.5, 11., 9.])
        {
            close(value, expected);
        }
    }
    Ok(())
}

#[test]
fn optional_port_count_is_checked_before_occurrence_expansion() -> Result<()> {
    let directory = tempfile::tempdir()?;
    let path = directory.path().join("source.cir");
    for call in ["X1 cell", "X1 a b c cell"] {
        fs::write(
            &path,
            format!(
                "optional counts\n.subckt cell a OPTIONAL: b=0\nR1 a b 1k\n.ends\n{call}\n.end\n"
            ),
        )?;
        let error = prepare_source(&path, InputFormat::PspiceDeck)
            .expect_err("invalid optional terminal count");
        assert!(
            format!("{error:#}").contains("incorrect PSpice subcircuit port count"),
            "{error:#}"
        );
    }
    Ok(())
}

#[test]
fn prepared_digital_event_rows_are_admitted_only_for_native_event_consumer() -> Result<()> {
    use ngspice_rs_preprocess::{CodeModelRuntime, ModelTarget};
    let directory = tempfile::tempdir()?;
    let path = directory.path().join("digital.cir");
    fs::write(
        &path,
        b"digital emission
V1 a 0 1
R1 a 0 1k
.model t UGATE(TPLHTY=1n TPHLTY=2n)
.model io UIO()
.subckt cell p y
U1 BUF $G_DPWR $G_DGND p y t io
.ends
X1 $D_HI q cell
U2 INV $G_DPWR $G_DGND q z t io
.tran 1n 10n
.end
",
    )?;
    let request = Request {
        format: InputFormat::PspiceDeck,
        input: SourceInput::File(path),
        libraries: Vec::new(),
        search_paths: Vec::new(),
    };
    assert!(prepare(&request, &Options::default(), &Cancellation::default()).is_err());
    let bundle = prepare(
        &request,
        &Options {
            model_target: ModelTarget::PreparedSolverV1,
            ..Options::default()
        },
        &Cancellation::default(),
    )?;
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    assert_eq!(bundle.required_code_models(), [CodeModelRuntime::Logic]);
    assert_eq!(text.matches("preprocess_logic_constant(").count(), 1);
    assert_eq!(text.matches("preprocess_logic_event(").count(), 2);
    assert!(
        text.lines()
            .any(|line| line.starts_with('a') && line.contains(" %d q "))
    );
    assert!(!text.contains("$D_HI"));
    ngspice_rs_preprocess::bundle::validate(&bundle)?;
    Ok(())
}

#[test]
fn prepared_digital_options_record_only_materialized_electrical_settings() -> Result<()> {
    use model_analysis_plan::{Directive, Disposition};
    use ngspice_rs_preprocess::ModelTarget;
    let directory = tempfile::tempdir()?;
    let path = directory.path().join("digital.cir");
    fs::write(
        &path,
        b"Digital option materialization
.param clock=1G
V1 a 0 1
R1 a 0 1k
.model t UGATE(TPLHTY=1n TPHLTY=2n)
.model io UIO()
U1 BUF $G_DPWR $G_DGND $D_HI q t io
.options DIGFREQ={unused} DIGMNTYMX=2
.options DIGFREQ={clock} DIGERRLIMIT=0
.options DIGERRDEFAULT=5
.end
",
    )?;
    let bundle = prepare(
        &Request {
            format: InputFormat::PspiceDeck,
            input: SourceInput::File(path),
            libraries: Vec::new(),
            search_paths: Vec::new(),
        },
        &Options {
            model_target: ModelTarget::PreparedSolverV1,
            ..Options::default()
        },
        &Cancellation::default(),
    )?;
    let plan = bundle
        .analysis_plan
        .as_ref()
        .context("missing option plan")?;
    let entries: Vec<_> = plan
        .entries
        .iter()
        .filter_map(|entry| {
            if let Directive::Options { settings } = &entry.directive {
                Some((entry.disposition, settings))
            } else {
                None
            }
        })
        .collect();
    assert_eq!(entries.len(), 3);
    assert_eq!(entries[0].0, Disposition::Circuit);
    assert_eq!(entries[1].0, Disposition::RequiresBinding);
    assert_eq!(entries[2].0, Disposition::RequiresBinding);
    for (_, settings) in entries {
        for setting in settings {
            let expected = if setting.name.starts_with("DIGERR") {
                Disposition::RequiresBinding
            } else {
                Disposition::Circuit
            };
            assert_eq!(setting.disposition, expected, "{}", setting.name);
        }
    }
    assert!(plan.requires_binding());
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    assert!(text.contains("delay_grid_frequency=1e9"), "{text}");
    ngspice_rs_preprocess::bundle::validate(&bundle)?;
    Ok(())
}

#[test]
fn explicit_interface_only_deck_selects_occurrence_binding() -> Result<()> {
    use ngspice_rs_preprocess::ModelTarget;
    let directory = tempfile::tempdir()?;
    let path = directory.path().join("interface.cir");
    fs::write(&path, br#"Explicit interface only
.model recv DOUTPUT(S0NAME="0" S0VLO=-1 S0VHI=1 S1NAME="1" S1VLO=2 S1VHI=6 SXNAME="X" RLOAD=10k CLOAD=2p)
.model drv DINPUT(S0NAME="0" S0RLO=10 S0RHI=1Meg S0TSW=1n S1NAME="1" S1RLO=1Meg S1RHI=10 S1TSW=2n S2NAME="X" S2RLO=100 S2RHI=100 S2TSW=3n CLO=4p CHI=5p)
.model io UIO()
V1 a 0 1
V2 vcc 0 5
O1 a 0 recv DGTLNET=d io
N1 out 0 vcc drv DGTLNET=d io
R1 out 0 1k
.tran 1n 10n
.end
"#)?;
    let request = Request {
        format: InputFormat::PspiceDeck,
        input: SourceInput::File(path),
        libraries: Vec::new(),
        search_paths: Vec::new(),
    };
    let error = prepare(&request, &Options::default(), &Cancellation::default())
        .expect_err("event execution needs the prepared solver");
    assert!(
        format!("{error:#}").contains("prepared solver target"),
        "{error:#}"
    );
    let bundle = prepare(
        &request,
        &Options {
            model_target: ModelTarget::PreparedSolverV1,
            ..Options::default()
        },
        &Cancellation::default(),
    )?;
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    assert_eq!(text.matches("preprocess_logic_range(").count(), 1);
    assert_eq!(text.matches("preprocess_logic_conductance(").count(), 2);
    assert!(text.contains("%vd(a 0) %d d"), "{text}");
    ngspice_rs_preprocess::bundle::validate(&bundle)?;
    Ok(())
}

mod automatic_interfaces {
    use super::{Cancellation, InputFormat, Options, Request, Result, SourceInput, fs, prepare};
    use ngspice_rs_preprocess::{ModelTarget, PreparedBundle};

    const WRAPPERS: &str = r#"
.subckt rx ai do dp dg PARAMS: CAPACITANCE=0
.model recv DOUTPUT(S0NAME="0" S0VLO=-1 S0VHI=1.5 S1NAME="1" S1VLO=2.5 S1VHI=6 SXNAME="X" RLOAD=30k CLOAD={CAPACITANCE})
.model mio UIO()
O1 ai dg recv DGTLNET=do mio
.ends rx
.subckt tx di ao dp dg PARAMS: DRVH=50 DRVL=50 CAPACITANCE=0
.model drv DINPUT(S0NAME="0" S0RLO={DRVL} S0RHI=1Meg S0TSW=2ns S1NAME="1" S1RLO=1Meg S1RHI={DRVH} S1TSW=3ns S2NAME="X" S2RLO=100 S2RHI=100 S2TSW=1ns S3NAME="R" S3RLO=100 S3RHI={DRVH} S3TSW=1ns S4NAME="F" S4RLO={DRVL} S4RHI=100 S4TSW=1ns S5NAME="Z" S5RLO=1Meg S5RHI=1Meg S5TSW=1ns CLO={CAPACITANCE})
.model mio UIO()
N1 ao dg dp drv DGTLNET=di mio
.ends tx
"#;
    fn compile(source: &str) -> Result<PreparedBundle> {
        let directory = tempfile::tempdir()?;
        let path = directory.path().join("automatic.cir");
        fs::write(&path, source)?;
        let bundle = prepare(
            &Request {
                format: InputFormat::PspiceDeck,
                input: SourceInput::File(path),
                libraries: Vec::new(),
                search_paths: Vec::new(),
            },
            &Options {
                model_target: ModelTarget::PreparedSolverV1,
                ..Options::default()
            },
            &Cancellation::default(),
        )?;
        ngspice_rs_preprocess::bundle::validate(&bundle)?;
        Ok(bundle)
    }

    #[test]
    fn selected_physical_wrappers_are_elaborated_per_terminal() -> Result<()> {
        let bundle = compile(&format!(
            r#"Automatic interfaces
V1 a 0 1
V2 vcc 0 5
R1 y 0 1k
R2 z 0 1k
.model t UGATE(TPLHTY=4n TPHLTY=4n)
.model io UIO(ATOD1=rx DTOA1=tx DIGPOWER=pow INLD=2p OUTLD=3p DRVH=20 DRVL=10 TSWLH1=1n TSWHL1=2n)
U1 BUF vcc 0 a y t io
U2 BUF vcc 0 a z t io
{WRAPPERS}
.subckt pow g
Rpower g g 1G
.ends pow
.options DIGFREQ=1e9
.end
"#
        ))?;
        let text = std::str::from_utf8(&bundle.primary.bytes)?;
        assert_eq!(text.matches("preprocess_logic_range(").count(), 2, "{text}");
        assert_eq!(
            text.matches("preprocess_logic_conductance(").count(),
            4,
            "{text}"
        );
        assert_eq!(text.matches("preprocess_logic_event(").count(), 2, "{text}");
        assert_eq!(
            text.to_ascii_lowercase().matches("rpower ").count(),
            1,
            "{text}"
        );
        assert_eq!(text.matches("output_capacitance=0e0").count(), 4, "{text}");
        assert!(
            text.contains("delay_paths=[ 0.000000003 0.000000002 ]"),
            "{text}"
        );
        let receiver_nets = text
            .lines()
            .filter(|row| row.contains("%vd(a 0) %d "))
            .map(|row| row.split_whitespace().nth(4))
            .collect::<std::collections::BTreeSet<_>>();
        assert_eq!(receiver_nets.len(), 2, "{text}");
        for output in ["y", "z"] {
            assert!(text.contains(&format!("%gd({output} vcc)")), "{text}");
            assert!(text.contains(&format!("%gd({output} 0)")), "{text}");
        }
        Ok(())
    }

    #[test]
    fn automatic_interfaces_compensate_directional_and_transport_delays() -> Result<()> {
        // Independently measured with PSpice 9.1: on the same analog driver,
        // low->Z and Z->high transitions shift by TSWLH; high->Z and Z->low
        // shift by TSWHL. DLYLINE uses both despite one nominal DLY value.
        for (gate, pins, timing, compensation, expected) in [
            (
                "BUF3",
                "a en y",
                "UTGATE(TPLHTY=4n TPHLTY=4n TPLZTY=4n TPHZTY=4n TPZHTY=4n TPZLTY=4n)",
                "TSWLH1=1n TSWHL1=2n",
                "[ 0.000000003 0.000000002 0.000000003 0.000000002 0.000000002 0.000000003 ]",
            ),
            (
                "DLYLINE",
                "a y",
                "UDLY(DLYTY=4n)",
                "TSWLH1=1n TSWHL1=2n",
                "[ 0.000000003 0.000000002 ]",
            ),
            (
                "BUF",
                "a y",
                "UGATE(TPLHTY=3.5n TPHLTY=3.5n)",
                "TSWLH1=0.5n TSWHL1=0.5n",
                "[ 0.000000004 0.000000004 ]",
            ),
            (
                "BUF",
                "a y",
                "UGATE(TPLHTY=4n TPHLTY=4n)",
                "TSWLH1=5n TSWHL1=6n",
                "[ 0 0 ]",
            ),
        ] {
            let bundle = compile(&format!(
                r#"Directional automatic interfaces
V1 a 0 1
V2 vcc 0 5
V3 en 0 5
R1 y 0 1k
.model t {timing}
.model io UIO(ATOD1=rx DTOA1=tx DIGPOWER=pow {compensation})
U1 {gate} vcc 0 {pins} t io
{WRAPPERS}
.subckt pow g
Rpower g g 1G
.ends pow
.options DIGFREQ=1e9
.end
"#
            ))?;
            let text = std::str::from_utf8(&bundle.primary.bytes)?;
            assert!(text.contains(&format!("delay_paths={expected}")), "{text}");
        }
        Ok(())
    }

    #[test]
    fn negative_transport_corners_keep_the_source_adjustment() -> Result<()> {
        let bundle = compile(
            "Negative transport delays\n.model t UDLY(DLYMN=2n DLYTY=-4n DLYMX=-8n)\n.model io UIO()\nU1 DLYLINE $G_DPWR $G_DGND $D_HI q t io\n.tran 1n 10n\n.end\n",
        )?;
        let text = std::str::from_utf8(&bundle.primary.bytes)?;
        assert!(text.contains("delay_paths=[ 0 0 ]"), "{text}");
        for field in ["DLYTY -4e-9 -> 0e0", "DLYMX -8e-9 -> 0e0"] {
            assert!(
                text.to_ascii_uppercase()
                    .contains(&field.to_ascii_uppercase()),
                "{text}"
            );
        }
        Ok(())
    }

    #[test]
    fn automatic_interfaces_keep_actual_lexical_parameters_and_internal_nodes() -> Result<()> {
        let bundle = compile(&format!(
            r#"Local automatic interfaces
V1 a 0 1
V2 vcc 0 5
.model t UGATE(TPLHTY=4n TPHLTY=4n)
Vpower $G_MEASURE 0 1
{WRAPPERS}
.subckt pow g
Rpower $G_MEASURE g 1k
.ends pow
.subckt cell in out p g PARAMS: cap=2p sink=10
.model io UIO(ATOD1=rx DTOA1=tx DIGPOWER=pow INLD={{cap}} DRVL={{sink}})
Rin in local 100
U1 BUF p g local out t io
Rout out g 1k
.ends cell
X1 a y vcc 0 cell PARAMS: cap=2p sink=10
X2 a z vcc 0 cell PARAMS: cap=5p sink=25
.options DIGFREQ=1e9
.end
"#
        ))?;
        let text = std::str::from_utf8(&bundle.primary.bytes)?;
        assert_eq!(text.matches("preprocess_logic_range(").count(), 2, "{text}");
        assert_eq!(
            text.matches("preprocess_logic_conductance(").count(),
            4,
            "{text}"
        );
        for node in ["x1.local", "x2.local"] {
            assert!(text.contains(&format!("%vd({node} 0)")), "{text}");
        }
        assert!(text.contains("2e-12"), "{text}");
        assert!(text.contains("5e-12"), "{text}");
        assert_eq!(
            text.to_ascii_lowercase().matches("rpower ").count(),
            1,
            "{text}"
        );
        Ok(())
    }
}

mod measured_threshold_switch {
    use super::{
        Cancellation, Context, InputFormat, Options, Path, Request, Result, SourceInput, fs,
        prepare,
    };
    use model_normalize_ngspice::{
        linked_source::{LinkLimits, RootKind, SourceDialect, SourceLinker},
        model_card::parse_spice_constant,
        pspice::{
            digital_source::capture_linked,
            switch_source::{ControlConnection, ResolvedThresholdLaw},
        },
    };
    use model_preprocess_command::{SourceSession, WorkBudget};

    #[derive(serde::Deserialize)]
    struct Model {
        control: String,
        threshold: f64,
        hysteresis: f64,
        delay: f64,
        ron: f64,
        roff: f64,
    }

    #[derive(serde::Deserialize)]
    struct Witness {
        name: String,
        deck: String,
        model: Model,
        rejected: Option<String>,
    }

    fn check_prepared(path: &Path, model: &Model, name: &str) -> Result<()> {
        let bundle = prepare(
            &Request {
                format: InputFormat::PspiceDeck,
                input: SourceInput::File(path.to_owned()),
                libraries: Vec::new(),
                search_paths: Vec::new(),
            },
            &Options {
                model_target: ngspice_rs_preprocess::ModelTarget::PreparedSolverV1,
                ..Options::default()
            },
            &Cancellation::default(),
        )
        .with_context(|| name.to_owned())?;
        ngspice_rs_preprocess::bundle::validate(&bundle)?;
        let cards = model_normalize_ngspice::model_card::parse_model_cards(&bundle.primary.bytes)?;
        let card = cards
            .iter()
            .find(|card| card.family == "preprocess_timed_switch")
            .with_context(|| format!("{name}: missing prepared threshold law"))?;
        for (field_name, expected) in [
            ("vt", model.threshold),
            ("vh", model.hysteresis),
            ("td_on", model.delay),
            ("td_off", model.delay),
            ("ron", model.ron),
            ("roff", model.roff),
            ("instantaneous", 1.),
            ("delay_policy", 2.),
            ("threshold_policy", 1.),
        ] {
            let raw = card
                .parameters
                .iter()
                .find(|field| field.name.eq_ignore_ascii_case(field_name))
                .and_then(|field| field.expression.as_deref())
                .with_context(|| format!("{name}: missing prepared {field_name}"))?;
            let actual = parse_spice_constant(raw)?;
            assert!(
                (actual - expected).abs() <= 4. * f64::EPSILON * expected.abs(),
                "{name}: prepared {field_name}: {actual} != {expected}"
            );
        }
        assert!(
            card.parameters
                .iter()
                .all(|field| !field.name.eq_ignore_ascii_case("inclusive_rise"))
        );
        Ok(())
    }
    fn check_law(
        bound: model_normalize_ngspice::pspice::switch_source::BoundThreshold,
        model: &Model,
        name: &str,
    ) -> Result<()> {
        let (actual_off, actual_on) = match bound.law()? {
            ResolvedThresholdLaw::Transport {
                lower,
                upper,
                delay,
            } => {
                assert!(model.hysteresis >= 0.);
                assert!((delay - model.delay).abs() <= 4. * f64::EPSILON * model.delay.abs());
                (lower, upper)
            }
            ResolvedThresholdLaw::Continuous { off, on } => {
                assert!(model.hysteresis < 0.);
                assert_eq!(model.control, "voltage");
                (off, on)
            }
        };
        for (actual, expected) in [
            (bound.threshold, model.threshold),
            (bound.hysteresis, model.hysteresis),
            (bound.delay, model.delay),
            (bound.ron, model.ron),
            (bound.roff, model.roff),
            (actual_off, model.threshold - model.hysteresis.abs()),
            (actual_on, model.threshold + model.hysteresis.abs()),
        ] {
            assert!(
                (actual - expected).abs() <= 4. * f64::EPSILON * expected.abs(),
                "{name}: {actual} != {expected}"
            );
        }
        Ok(())
    }

    #[test]
    fn measured_threshold_switch_decks_preserve_source_parameters() -> Result<()> {
        let directory = tempfile::tempdir()?;
        let path = directory.path().join("witness.cir");
        let records = include_str!(
            "../../model-normalize-ngspice/tests/fixtures/pspice-digital/threshold-switch-witness.jsonl"
        );
        for line in records.lines() {
            let witness: Witness = serde_json::from_str(line)?;
            fs::write(&path, &witness.deck)?;
            let mut session = SourceSession::default();
            let admitted = session.load(&path)?;
            let linked = SourceLinker {
                dialect: SourceDialect::Pspice,
                ..SourceLinker::default()
            }
            .link_admitted(
                &admitted,
                RootKind::Deck,
                LinkLimits::default(),
                &mut session,
            )?;
            let budget = WorkBudget::default();
            let captured = capture_linked(&linked, RootKind::Deck, &budget)?;
            let [switch] = captured.threshold_switches.as_slice() else {
                anyhow::bail!("{}: expected one threshold switch", witness.name);
            };
            let model = witness.model;
            match &switch.control {
                ControlConnection::Voltage { positive, negative } => {
                    assert_eq!(model.control, "voltage");
                    assert_eq!(positive, "3");
                    assert_eq!(negative, "0");
                }
                ControlConnection::Current { branch } => {
                    assert_eq!(model.control, "current");
                    assert!(branch.eq_ignore_ascii_case("vsense"));
                }
            }
            assert_eq!(switch.terminals, ["1", "2"]);
            assert_eq!(switch.has_nonzero_or_symbolic_delay(), model.delay != 0.);
            check_prepared(&path, &model, &witness.name)?;
            let bound = switch.bind(
                |_, field| {
                    parse_spice_constant(field.expression.as_deref().context("missing field")?)
                },
                &budget,
            );
            if let Some(reason) = witness.rejected {
                let expected = match reason.as_str() {
                    "negative TD" | "negative TD and IH" => "negative PSpice switch delay",
                    "negative IH" => "negative PSpice current-switch hysteresis",
                    _ => anyhow::bail!("unknown reference rejection {reason}"),
                };
                let error = bound.expect_err("the measured invalid model must be rejected");
                assert!(error.to_string().contains(expected), "{error:#}");
                continue;
            }
            check_law(
                bound.with_context(|| witness.name.clone())?,
                &model,
                &witness.name,
            )?;
        }
        Ok(())
    }
}
