//! Explicit `LTspice` source admission and native numerical lowering.
use anyhow::{Context, Result, ensure};
use ngspice_rs_preprocess::{
    Cancellation, InputFormat, Options, Provenance, Request, SourceInput, prepare,
};
use std::{fs, path::Path, process::Command};

#[path = "ltspice/macro_shadow.rs"]
mod macro_shadow;
#[path = "ltspice/trigger_phases.rs"]
mod trigger_phases;

fn prepared(path: &Path, format: InputFormat) -> Result<ngspice_rs_preprocess::PreparedBundle> {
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

fn bind_trigger_scalar(
    control: &ngspice_rs_preprocess::waveform::TriggerControl,
    resolve: impl Fn(&str) -> Result<f64>,
) -> Result<f64> {
    let budget = model_preprocess_command::WorkBudget::default();
    control.bind(&budget, |expression| Ok(resolve(expression).ok()), &resolve)
}

#[test]
fn links_whole_files_and_named_sections_with_original_line_mapping() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    let libs = dir.path().join("sub dir");
    fs::create_dir(&libs)?;
    let library = libs.join("part.lib");
    let component = libs.join("res.inc");
    fs::write(
        &library,
        b"* library\nVignored junk 0 7\n.subckt cell p n\n.include res.inc\n.ends cell\n",
    )?;
    fs::write(&component, b"Rquiet p n 1k\n+ Noiseless ; flag\n")?;
    fs::write(dir.path().join("sections.lib"), b".lib unused\n.model wrong D\n.endl unused\n.lib chosen\n.model right D\nRignored skip 0 1k\n.endl chosen\n")?;
    fs::write(dir.path().join("literal.inc"), b"Rliteral a 0 2k\n")?;
    fs::write(&root, b"ordinary title\n.lib \"sub dir\\part.lib\"\n.lib sections.lib chosen\n.include literal.inc\nX1 a 0 cell\nV1 a 0 1\n.backanno\n.end\n")?;
    let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
    let output = std::str::from_utf8(&bundle.primary.bytes)?;
    assert!(output.starts_with("ordinary title\n"));
    assert!(output.contains(".subckt cell p n"));
    assert!(output.contains("+ noisy=0 ; flag"));
    assert!(output.contains(".model right ltspice_diode"));
    assert!(output.contains("Rliteral a 0 2k"));
    assert!(output.contains("*backanno"));
    assert!(!output.contains("Vignored"));
    assert!(!output.contains("Rignored"));
    assert!(!output.contains(".model wrong"));
    let Provenance::Native { lines, .. } = &bundle.primary.provenance else {
        anyhow::bail!("missing source mapping");
    };
    assert_eq!(lines.len(), output.lines().count());
    for (line, origin) in output.lines().zip(lines) {
        if line.contains("noisy=0") {
            assert_eq!(origin.source, component.canonicalize()?);
            assert_eq!(origin.line, 2);
        }
    }
    Ok(())
}

#[test]
fn source_specific_edits_preserve_names_control_and_native_admission() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(&root, b"limit(x,y,z) noiseless title\nR1 noiseless 0 1k\nR2 p 0 {noiseless}\nR3 p 0 1k noisy=1\n.param noiseless=10\n.func lt_intrinsic_if(c,a,b) {c+a+b}\nB1 n 0 V=if(0.4,1,limit(5,3,-1))\n* limit(x,y,z)\n.control\necho limit(x,y,z)\n.endc\n.backanno\n.end\n")?;
    let native = prepared(&root, InputFormat::NativeDeck)?;
    assert_eq!(native.primary.bytes, fs::read(&root)?);
    let translated = prepared(&root, InputFormat::LtspiceDeck)?;
    let text = std::str::from_utf8(&translated.primary.bytes)?;
    assert!(text.starts_with("limit(x,y,z) noiseless title\n"));
    assert!(text.contains("R1 noiseless 0 1k"));
    assert!(text.contains("R2 p 0 {noiseless}"));
    assert!(text.contains("R3 p 0 1k noisy=1"));
    assert!(text.contains("lt_intrinsic_if_1(0.4,1,lt_intrinsic_limit("));
    assert!(text.contains("echo limit(x,y,z)"));
    assert!(text.contains("* limit(x,y,z)"));
    let Provenance::Native { lines, .. } = &translated.primary.provenance else {
        anyhow::bail!("missing source mapping");
    };
    assert_eq!(lines.len(), text.lines().count());
    assert_eq!(lines[1].line, 7);
    assert_eq!(lines[2].line, 7);
    Ok(())
}

#[test]
fn rejects_ambiguous_flags_and_malformed_intrinsics() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("bad.cir");
    for body in [
        "R1 a 0 1k noiseless noiseless",
        "R1 a 0 1k noiseless=1",
        "R1 a 0 1k noisy=1 noiseless",
        ".backanno unexpected",
        ".model reactive C(Rser=1)",
        "B1 y 0 V=table(v(x),0,0,1)",
        "B1 y 0 V=limit(random(time),0,1)",
    ] {
        fs::write(&root, format!("title\n{body}\n.end\n"))?;
        assert!(prepared(&root, InputFormat::LtspiceDeck).is_err(), "{body}");
    }
    Ok(())
}

#[test]
fn explicit_library_format_preserves_first_model_and_include_safety() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let path = dir.path().join("library.lib");
    fs::write(
        &path,
        b".param x={limit(5,2,-1)}\n.model dtest D(Is=1n)\n.end\n",
    )?;
    let bundle = prepared(&path, InputFormat::LtspiceLibrary)?;
    assert_eq!(bundle.primary.filename, "model.lib");
    let output = std::str::from_utf8(&bundle.primary.bytes)?;
    assert!(output.contains(".param x={lt_intrinsic_limit(5,2,-1)}"));
    assert!(output.contains(".model dtest ltspice_diode(Is=1n)"));
    assert!(!output.lines().any(|line| line.eq_ignore_ascii_case(".end")));
    Ok(())
}

fn native(dir: &Path, deck: &[u8]) -> Result<()> {
    fs::write(dir.join("native.cir"), deck)?;
    let result = Command::new("ngspice")
        .current_dir(dir)
        .args(["-b", "-n", "native.cir"])
        .output()?;
    let log = format!(
        "{}\n{}",
        String::from_utf8_lossy(&result.stdout),
        String::from_utf8_lossy(&result.stderr)
    );
    ensure!(
        result.status.success() && !log.to_ascii_lowercase().contains("error"),
        "{log}"
    );
    Ok(())
}

fn parse_data(text: &str) -> Result<Vec<Vec<f64>>> {
    text.lines()
        .map(|line| {
            line.split_whitespace()
                .map(|value| value.parse::<f64>().map_err(Into::into))
                .collect()
        })
        .collect()
}

fn data(path: &Path) -> Result<Vec<Vec<f64>>> {
    parse_data(&fs::read_to_string(path)?)
}

fn near(actual: f64, expected: f64) -> Result<()> {
    ensure!(
        (actual - expected).abs() <= 1e-9 * expected.abs().max(1.),
        "{actual} != {expected}"
    );
    Ok(())
}

#[test]
fn scalar_intrinsics_match_documented_laws_in_native_dc_and_transient() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(&root, b"title\n.options reltol=1e-10 abstol=1e-14 vntol=1e-12\n.param base={if(0.5,10,20)+limit(3,2,-2)+pwr(-2,2)+pwrs(-2,2)+inv(0.4)+square(-2)}\nVp p 0 {base}\nVin x 0 PWL(0 -3 6u 3)\nB1 y 0 V=if(v(x),10,20)\nB2 z 0 V=limit(v(x),2,-2)\nB3 u 0 V=pwr(v(x),2)\nB4 s 0 V=pwrs(v(x),2)\nB5 w 0 V=inv(v(x))\nB6 q 0 V=square(v(x))\n.backanno\n.end\n")?;
    let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
    let mut deck = bundle
        .primary
        .bytes
        .strip_suffix(b".end\n")
        .context("missing terminator")?
        .to_vec();
    deck.extend_from_slice(b".control\nset numdgt=17\nset wr_singlescale\ndc Vin -3 3 0.125\nwrdata dc.dat v(x) v(p) v(y) v(z) v(u) v(s) v(w) v(q)\ntran 10n 6u 0 10n\nwrdata tran.dat v(x) v(p) v(y) v(z) v(u) v(s) v(w) v(q)\nquit\n.endc\n.end\n");
    native(dir.path(), &deck)?;
    for (filename, minimum) in [("dc.dat", 49), ("tran.dat", 500)] {
        let rows = data(&dir.path().join(filename))?;
        ensure!(rows.len() >= minimum, "missing {filename} samples");
        for row in rows {
            let [
                _,
                input,
                base,
                conditional,
                limited,
                power,
                signed_power,
                inverse,
                squared,
            ] = row.as_slice()
            else {
                anyhow::bail!("unexpected {filename} row");
            };
            near(*base, 27.)?;
            // Use the actual solved input, not the nominal sweep coordinate.
            // At the discontinuity C's Newton trial can lie one ULP on
            // either side of the final printed voltage. Check both output
            // states there, and exact strict threshold for the static base.
            if (*input - 0.5).abs() > 8. * f64::EPSILON {
                near(*conditional, if *input > 0.5 { 10. } else { 20. })
                    .with_context(|| format!("{filename}: input={input:.17e}"))?;
                near(*inverse, if *input > 0.5 { 0. } else { 1. })?;
            } else {
                near(*inverse, inverse.round())?;
                ensure!(
                    (0. ..=1.).contains(inverse),
                    "invalid Boolean value {inverse}"
                );
                near(*conditional, 10.0_f64.mul_add(*inverse, 10.))?;
            }
            near(*limited, input.clamp(-2., 2.))?;
            near(*power, input * input)?;
            near(*signed_power, input.signum() * input * input)?;
            near(*squared, input * input)?;
        }
    }
    Ok(())
}

#[test]
fn vendor_operator_precedence_and_table_limiter_dc_sweep() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    // Independently run with LTspice 24.0.12 on 2026-11-25.
    // The vendor DC sweep uses exact quarter-volt steps and tight tolerances.
    fs::write(&root, b"title\n.options reltol=1e-10 abstol=1e-14 vntol=1e-12\nVx x 0 0\nB1 a 0 V=table(V(x),-1,2,0,5,2,1)\nB2 b 0 V=uplim(V(x),1,.5)\nB3 c 0 V=dnlim(V(x),-1,.5)\nB4 d 0 V=V(x)^0.4\nB5 e 0 V=V(x)&0.6\nB6 f 0 V=V(x)|0.4\nB7 g 0 V=!V(x)\nB8 h 0 V=~V(x)\nB9 j 0 V=1|1&0\nB10 k 0 V=1^1|1\nB11 l 0 V=1|1^1\nB12 m 0 V=-2**2\nB13 n 0 V=2**3**2\nB14 p 0 V=pow(-2,0.5)\nB15 q 0 V=pow(-2,1.5)\nB16 r 0 V=pow(-2,2.5)\nB17 s 0 V=pow(-2,1.25)\nB18 t 0 V=pow(-2,3)\nB19 u 0 V=0**0\nB20 w 0 V=table(V(x),0,10)\nB21 zz 0 V=table(V(x),-1,2,0,5,0,8,2,1)\nB22 z0 0 V=pow(0,-2)\nB23 z1 0 V=pwr(0,0)\nB24 z2 0 V=pwrs(0,0)\nB25 z3 0 V=uplim(V(x),1,0)\nB26 z4 0 V=dnlim(V(x),-1,0)\nB27 z5 0 V=uplim(V(x),1,-.5)\nB28 z6 0 V=dnlim(V(x),-1,-.5)\n.end\n")?;
    let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
    let mut deck = bundle
        .primary
        .bytes
        .strip_suffix(b".end\n")
        .context("missing terminator")?
        .to_vec();
    deck.extend_from_slice(b".control\nset numdgt=17\nset wr_singlescale\ndc Vx -3 3 .25\nwrdata dc.dat v(x) v(a) v(b) v(c) v(d) v(e) v(f) v(g) v(h) v(j) v(k) v(l) v(m) v(n) v(p) v(q) v(r) v(s) v(t) v(u) v(w) v(zz) v(z0) v(z1) v(z2) v(z3) v(z4) v(z5) v(z6)\nquit\n.endc\n.end\n");
    native(dir.path(), &deck)?;
    let rows = data(&dir.path().join("dc.dat"))?;
    assert_eq!(rows.len(), 25);
    let vendor = parse_data(include_str!("fixtures/ltspice/scalar-dc.tsv"))?;
    assert_eq!(vendor.len(), rows.len());
    for (row, reference) in rows.iter().zip(vendor) {
        assert_eq!(reference.len(), 22);
        for (index, (&actual, expected)) in row.iter().zip(reference).enumerate() {
            if (row[1] - 0.5).abs() <= 8. * f64::EPSILON && (5..10).contains(&index) {
                continue;
            }
            near(actual, expected)
                .with_context(|| format!("vendor sweep {}, column={index}", row[0]))?;
        }
    }
    for row in rows {
        let x = row[1];
        let value = if x <= -1. {
            2.
        } else if x <= 0. {
            3.0_f64.mul_add(x, 5.)
        } else {
            2.0_f64.mul_add(-x.min(2.), 5.)
        };
        let upper = |input: f64, width: f64| {
            if width == 0. {
                return input.min(1.);
            }
            if input <= 1. - width {
                input
            } else {
                (-width).mul_add(((1. - width - input) / width).exp(), 1.)
            }
        };
        let duplicate = if x <= 0. {
            value
        } else {
            (-3.5_f64).mul_add(x.min(2.), 8.)
        };
        let boolean = f64::from(x > 0.5);
        let expected = [
            value,
            upper(x, 0.5),
            -upper(-x, 0.5),
            boolean,
            boolean,
            boolean,
            1. - boolean,
            1. - boolean,
            0.,
            1.,
            0.,
            4.,
            512.,
            0.,
            0.,
            0.,
            0.,
            -8.,
            1.,
            10.,
            duplicate,
            0.,
            1.,
            1.,
            upper(x, 0.),
            -upper(-x, 0.),
            upper(x, -0.5),
            -upper(-x, -0.5),
        ];
        assert_eq!(row.len(), expected.len() + 2);
        for (index, (&actual, expected)) in row[2..].iter().zip(expected).enumerate() {
            // Native Newton trial values can land one ULP across a jump.
            if (x - 0.5).abs() <= 8. * f64::EPSILON && (3..8).contains(&index) {
                assert!((0. ..=1.).contains(&actual));
            } else if x.abs() <= 8. * f64::EPSILON && index == 20 {
                assert!([5., 8.].contains(&actual));
            } else {
                near(actual, expected).with_context(|| format!("x={x}, column={index}"))?;
            }
        }
    }
    Ok(())
}

#[test]
fn symbolic_table_knots_and_operators_in_parameter_scope() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(&root, b"title\n.param knot=2\n.param a=table(1,0,3,knot,5) b=table(2,0,3)\n.param e=1|1&0 f=2**3**2 g=-2**2 h=0**0\n.func nested(x) {table(x,0,table(0,0,3),knot,5)}\n.param k={nested(1)}\nVa a 0 {a}\nVb b 0 {b}\nVe e 0 {e}\nVf f 0 {f}\nVg g 0 {g}\nVh h 0 {h}\nVk k 0 {k}\n.end\n")?;
    let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
    let mut deck = bundle
        .primary
        .bytes
        .strip_suffix(b".end\n")
        .context("missing terminator")?
        .to_vec();
    deck.extend_from_slice(b".control\nset numdgt=17\nset wr_singlescale\nop\nwrdata op.dat v(a) v(b) v(e) v(f) v(g) v(h) v(k)\nquit\n.endc\n.end\n");
    native(dir.path(), &deck)?;
    let rows = data(&dir.path().join("op.dat"))?;
    let row = rows.first().context("missing OP")?;
    assert_eq!(row.len(), 8);
    for (&actual, expected) in row[1..].iter().zip([4., 3., 0., 512., 4., 1., 4.]) {
        near(actual, expected)?;
    }
    Ok(())
}

#[test]
fn vendor_ac_slopes_preserve_interpolation_and_exponential_limiting() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(&root, b"title\n.options reltol=1e-10 abstol=1e-14 vntol=1e-12\nVx x 0 DC 0.75 AC 1\nB1 a 0 V=table(V(x),-1,2,0,5,2,1)\nB2 b 0 V=uplim(V(x),1,.5)\nB3 c 0 V=dnlim(-V(x),-1,.5)\nB4 d 0 V=table(V(x),-2,0,-1,1)\nB5 e 0 V=table(V(x),0,10)\nB6 f 0 V=table(V(x),0,0,1,2,2,4)\n.end\n")?;
    let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
    let mut deck = bundle
        .primary
        .bytes
        .strip_suffix(b".end\n")
        .context("missing terminator")?
        .to_vec();
    deck.extend_from_slice(b".control\nset numdgt=17\nset wr_singlescale\nac lin 1 1000 1000\nwrdata ac.dat v(x) v(a) v(b) v(c) v(d) v(e) v(f)\nquit\n.endc\n.end\n");
    native(dir.path(), &deck)?;
    let rows = data(&dir.path().join("ac.dat"))?;
    let row = rows.first().context("missing AC row")?;
    assert_eq!(row.len(), 15);
    near(row[0], 1000.)?;
    for (actual, expected) in row[1..].as_chunks::<2>().0.iter().zip([
        1.,
        -2.,
        0.606_530_659_712_633_4,
        -0.606_530_659_712_633_4,
        0.,
        0.,
        2.,
    ]) {
        near(actual[0], expected)?;
        near(actual[1], 0.)?;
    }
    Ok(())
}

#[test]
fn vendor_parameter_and_device_numeric_phases() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    // LTspice 24.0.12 OP: unbraced engineering percent, braced remainder,
    // subcircuit argument remainder, and static intrinsic boundary values.
    fs::write(&root, b"title\n.param p=3%2 q=-3%2 r=3.5%2\nVx x 0 1\nB1 a 0 V=3%2\nB2 b 0 V={3%2}\nB3 c 0 V={3%2}+3%2\nB4 d 0 V=3%25\nB5 e 0 V=3%\nB6 f 0 V=if(1,3%2,0)\nB7 g 0 V=sqrt(-4)+round(2.5)+round(-2.5)+int(-2.5)+u(0)\nB8 h 0 V=1==2<3\nB9 i 0 V=1<2==1\nVp pnode 0 {p}\nVq qnode 0 {q}\nVr rnode 0 {r}\n.subckt sub a b params: p=3%2\nR1 a b {p}\n.ends sub\nVdefault vd 0 1\nVexplicit ve 0 1\nX1 vd 0 sub\nX2 ve 0 sub p=3%2\n.end\n")?;
    let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
    let mut deck = bundle
        .primary
        .bytes
        .strip_suffix(b".end\n")
        .context("missing terminator")?
        .to_vec();
    deck.extend_from_slice(b".control\nset numdgt=17\nset wr_singlescale\nop\nwrdata op.dat v(a) v(b) v(c) v(d) v(e) v(f) v(g) v(h) v(i) v(pnode) v(qnode) v(rnode) i(vdefault) i(vexplicit)\nquit\n.endc\n.end\n");
    native(dir.path(), &deck)?;
    let rows = data(&dir.path().join("op.dat"))?;
    let row = rows.first().context("missing OP")?;
    let expected = [
        0.032, 1., 1.032, 0.0325, 0.03, 0.032, -2., 1., 1., 1., -1., 1.5, -1., -1.,
    ];
    assert_eq!(row.len(), expected.len() + 1);
    for (&actual, expected) in row[1..].iter().zip(expected) {
        near(actual, expected)?;
    }
    Ok(())
}

#[test]
fn vendor_duplicate_table_knots_preserve_both_macro_evaluation_phases() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    // The same user function evaluates a leading duplicate knot differently
    // in .param and behavioral contexts in LTspice 24.0.12.
    fs::write(&root, b"title\n.options reltol=1e-10 abstol=1e-14 vntol=1e-12\n.func inner(x) {table(x,0,1,0,2,1,3)}\n.func outer(x) {inner(x)}\n.param p=outer(0) q=table(1,1,1,1,2,1,3)\nVx x 0 DC 0 AC 1\nVp pp 0 {p}\nVq qq 0 {q}\nB1 a 0 V=outer(v(x))\nB2 b 0 V={outer(0)}\nB3 c 0 V=table(v(x),0,1,0,2,1,3)\n.end\n")?;
    let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    assert!(text.contains(".func lt_param_INNER"));
    assert!(text.contains(".func lt_param_OUTER"));
    let Provenance::Native { lines, .. } = &bundle.primary.provenance else {
        anyhow::bail!("missing source mapping");
    };
    assert_eq!(lines.len(), text.lines().count());
    let mut deck = bundle
        .primary
        .bytes
        .strip_suffix(b".end\n")
        .context("missing terminator")?
        .to_vec();
    deck.extend_from_slice(b".control\nset numdgt=17\nset wr_singlescale\nop\nwrdata op.dat v(pp) v(qq) v(a) v(b) v(c)\nac lin 1 1 1\nwrdata ac.dat v(a) v(c)\nquit\n.endc\n.end\n");
    native(dir.path(), &deck)?;
    let rows = data(&dir.path().join("op.dat"))?;
    let row = rows.first().context("missing OP")?;
    assert_eq!(row.len(), 6);
    for (&actual, expected) in row[1..].iter().zip([1., 1., 0., 1., 0.]) {
        near(actual, expected)?;
    }
    let rows = data(&dir.path().join("ac.dat"))?;
    let row = rows.first().context("missing AC")?;
    assert_eq!(row.len(), 5);
    for (&actual, expected) in row[1..].iter().zip([1e200, 0., 1e200, 0.]) {
        near(actual, expected)?;
    }
    Ok(())
}

#[test]
fn series_parasitics_preserve_coefficients_and_coupling_scope() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(&root, b"title\n.options reltol=1e-10 abstol=1e-14 vntol=1e-12\nV0 s0 0 AC 1\nRsrc0 s0 a0 .1\nC0 a0 0 2u Rser=5\nV1 s1 0 AC 1\nRsrc1 s1 a1 .1\nC1 a1 0 2u Rser=5 m=3\nV2 s2 0 AC 1\nRsrc2 s2 a2 .1\nL2 a2 0 3m\nV3 s3 0 AC 1\nRsrc3 s3 a3 .1\nL3 a3 0 3m Rser=0 Rpar=0\nV4 s4 0 AC 1\nRsrc4 s4 a4 .1\nL4 a4 0 3m Rser=5 m=3\nV5 s5 0 AC 1\nRsrc5 s5 a5 .1\nV6 s6 0 AC 1\nRsrc6 s6 a6 .1\nX1 a5 a6 coupled\n.subckt coupled a b\nL2 a 0 3m\nL3 b 0 3m\nK1 L2 L3 .5\n.ends coupled\n.end\n")?;
    let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    assert!(!text.contains("R__L"));
    assert!(!text.contains("R__C"));
    assert!(text.contains("L2 a2 0 3m pn_rseries_uncoupled=1m"));
    assert!(text.contains("L3 a3 0 3m pn_rseries=0 pn_rparallel=0"));
    let coupled = text
        .split_once(".subckt coupled a b\n")
        .context("missing coupled scope")?
        .1;
    let coupled = coupled
        .split_once(".ends coupled")
        .context("missing scope end")?
        .0;
    for name in ["L2 a 0 3m", "L3 b 0 3m"] {
        let line = coupled
            .lines()
            .find(|line| line.starts_with(name))
            .context("missing coupled inductor")?;
        assert!(line.contains("pn_rseries_uncoupled=1m"));
        assert!(!line.contains("pn_rseries="));
        assert!(line.contains("pn_gterminal_positive_nominal_inverse_dc=1e-12"));
    }
    assert!(coupled.contains("K1 L2 L3 .5"));
    let Provenance::Native { lines, .. } = &bundle.primary.provenance else {
        anyhow::bail!("missing source mapping");
    };
    assert_eq!(lines.len(), text.lines().count());
    for (line, origin) in text.lines().zip(lines) {
        if line.starts_with("L2 a2 ") {
            assert_eq!(origin.line, 11);
        }
    }
    let library = model_normalize_ngspice::parameter_scope::ModelLibrary::parse_source(
        &bundle.primary.bytes,
        model_normalize_ngspice::linked_source::RootKind::Deck,
    )?;
    for (device, resistance, copies) in [
        ("C0", 5., 1.),
        ("C1", 5., 3.),
        ("L2", 1e-3, 1.),
        ("L3", 0., 1.),
        ("L4", 5., 3.),
    ] {
        let line = text
            .lines()
            .find(|line| line.starts_with(&format!("{device} a")))
            .context("missing original device")?;
        let tail = line
            .splitn(5, ' ')
            .nth(4)
            .context("missing network parameters")?;
        let fields = model_normalize_ngspice::model_card::parse_assignments(tail)?;
        let value = |key: &str| -> Result<Option<f64>> {
            fields
                .iter()
                .find(|field| field.name.eq_ignore_ascii_case(key))
                .map(|field| {
                    library.evaluate_scalar(
                        0,
                        field.expression.as_deref().context("missing value")?,
                        &[],
                    )
                })
                .transpose()
        };
        near(
            value(if device == "L2" {
                "pn_rseries_uncoupled"
            } else {
                "pn_rseries"
            })?
            .context("missing series resistance")?,
            resistance,
        )?;
        near(value("m")?.unwrap_or(1.), copies)?;
    }
    Ok(())
}

#[test]
fn library_topology_is_deferred_but_unsupported_setters_are_diagnostic() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    for card in [
        "L1 a 0 1m Lser=1m",
        "L1 a 0 1m RLshunt=20",
        "C1 a 0 Q={v(a)*v(a)}",
    ] {
        fs::write(&root, format!("title\n{card}\n.end\n"))?;
        assert!(prepared(&root, InputFormat::LtspiceDeck).is_err(), "{card}");
    }
    fs::write(&root, "L1 a b 1m\n")?;
    let bundle = prepared(&root, InputFormat::LtspiceLibrary)?;
    assert!(
        std::str::from_utf8(&bundle.primary.bytes)?.contains("L1 a b 1m pn_rseries_uncoupled=1m")
    );
    fs::write(&root, "L1 a b 1m Rser=0\n")?;
    let bundle = prepared(&root, InputFormat::LtspiceLibrary)?;
    assert!(std::str::from_utf8(&bundle.primary.bytes)?.contains("L1 a b 1m pn_rseries=0"));
    Ok(())
}

#[test]
fn vendor_pulse_timing_defaults_and_relative_duplicate_pwl() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(&root, b"title\nV1 a 0 PULSE(0 1 1u 0 0 2u 10u)\nV2 b 0 PULSE(0 1 1u 0 1u 8u 10u)\nV3 c 0 PULSE(0 1 -1u 0 0 -2u 10u)\nV4 d 0 PULSE(0 1 1u 0 0)\nV5 e 0 PULSE(0 1 1u .1u .1u 8u 10u 1.5)\nV6 f 0 PWL(0 0 +1u 1\n+ +0 3 +0 8\n+ +1u 0)\nV7 g 0 PWL(+1u 1 +1u 2 +2u 0)\nI1 0 h PULSE(0 1 1u 0 0 2u 10u)\nR1 h 0 1\n.end\n")?;
    let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    let Provenance::Native { lines, .. } = &bundle.primary.provenance else {
        anyhow::bail!("missing source mapping");
    };
    assert_eq!(lines.len(), text.lines().count());
    assert!(
        text.lines()
            .any(|line| line.starts_with('*') && !line.contains("+0"))
    );
    let mut deck = bundle
        .primary
        .bytes
        .strip_suffix(b".end\n")
        .context("missing terminator")?
        .to_vec();
    deck.extend_from_slice(b".control\nset numdgt=17\nset wr_singlescale\ntran 5n 25u 0 5n\nwrdata tran.dat v(a) v(b) v(c) v(d) v(e) v(f) v(g) v(h)\nquit\n.endc\n.end\n");
    native(dir.path(), &deck)?;
    let pulse =
        |time: f64, delay: f64, rise: f64, fall: f64, width: f64, period: f64, cycles: f64| {
            let elapsed = time - delay;
            if elapsed <= 0. || (cycles > 0. && elapsed >= cycles * period) {
                return 0.;
            }
            let phase = elapsed % period;
            if phase < rise {
                phase / rise
            } else if phase < rise + width {
                1.
            } else if phase < rise + width + fall {
                (rise + width + fall - phase) / fall
            } else {
                0.
            }
        };
    for row in data(&dir.path().join("tran.dat"))? {
        let t = row[0];
        // Exact left/right choice at a count cutoff is simulator-dependent.
        if (t - 16e-6).abs() < 1e-16 {
            continue;
        }
        let f = if t < 1e-6 {
            4e6 * t
        } else {
            (4e6 * (2e-6 - t)).max(0.)
        };
        let g = if t < 1e-6 {
            1.
        } else if t < 2e-6 {
            1e6 * t
        } else {
            (1e6 * (4e-6 - t)).max(0.)
        };
        let expected = [
            pulse(t, 1e-6, 2e-7, 2e-7, 2e-6, 1e-5, 0.),
            pulse(t, 1e-6, 1e-7, 1e-6, 8e-6, 1e-5, 0.),
            pulse(t, 0., 1e-6, 1e-6, 0., 1e-5, 0.),
            pulse(t, 1e-6, 1e-8, 1e-8, 0., 2e-8 * (1. + 2e-15), 1.),
            pulse(t, 1e-6, 1e-7, 1e-7, 8e-6, 1e-5, 1.5),
            f,
            g,
            pulse(t, 1e-6, 2e-7, 2e-7, 2e-6, 1e-5, 0.),
        ];
        for (&actual, expected) in row[1..].iter().zip(expected) {
            near(actual, expected).with_context(|| format!("time {t}"))?;
        }
    }
    Ok(())
}

#[test]
fn vendor_transient_timing_is_explicit_in_native_decks() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    for (source, expected) in [
        (".tran 1", [1. / 1024., 1., 0., 1. / 1024.]),
        (".tran 0 1 .2", [1. / 1024., 1., 0.2, 1. / 1024.]),
        (".tran .03 1", [0.03, 1., 0., 1. / 1024.]),
        (".tran 0 1 0 .02 uic", [0.02, 1., 0., 0.02]),
        (".tran 0 1 -.2 0", [1. / 1024., 1., 0., 1. / 1024.]),
    ] {
        fs::write(
            &root,
            format!("title\nV1 a 0 1\nR1 a 0 1k\n{source}\n.print tran v(a)\n.end\n"),
        )?;
        let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
        let plan = bundle
            .analysis_plan
            .as_ref()
            .context("missing typed transient plan")?;
        let ngspice_rs_preprocess::analysis_plan::Directive::Transient { intent } =
            &plan.entries[0].directive
        else {
            anyhow::bail!("missing typed transient analysis");
        };
        let bound = intent.bind_closed(&ngspice_rs_preprocess::WorkBudget::default())?;
        let actual = bound.native_timing()?;
        for (&actual, expected) in actual.iter().zip(expected) {
            near(actual, expected)?;
        }
        assert_eq!(
            source.ends_with("uic"),
            bound
                .modes
                .contains(model_normalize_ngspice::ltspice::transient::TransientModifier::Uic)
        );
        let mut deck = bundle.primary.bytes.clone();
        let card = format!(
            ".tran {} {} {} {}{}\n.print tran v(a)\n.end\n",
            actual[0],
            actual[1],
            actual[2],
            actual[3],
            if bound
                .modes
                .contains(model_normalize_ngspice::ltspice::transient::TransientModifier::Uic)
            {
                " UIC"
            } else {
                ""
            }
        );
        let end = deck
            .len()
            .checked_sub(b".end\n".len())
            .context("missing end")?;
        ensure!(&deck[end..] == b".end\n", "missing end");
        deck.truncate(end);
        deck.extend_from_slice(card.as_bytes());
        native(dir.path(), &deck)?;
    }
    for source in [".tran 0 1 1", ".tran 0 1 0 -1"] {
        fs::write(&root, format!("title\n{source}\n.end\n"))?;
        assert!(
            prepared(&root, InputFormat::LtspiceDeck).is_err(),
            "{source}"
        );
    }
    for source in [".tran 0 1 startup", ".tran 0 1 steady"] {
        fs::write(&root, format!("title\n{source}\n.end\n"))?;
        let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
        let plan = bundle
            .analysis_plan
            .as_ref()
            .context("missing typed source mode")?;
        assert!(plan.validate_unbound_execution().is_err());
        let ngspice_rs_preprocess::analysis_plan::Directive::Transient { intent } =
            &plan.entries[0].directive
        else {
            anyhow::bail!("missing typed source mode");
        };
        assert!(
            intent
                .bind_closed(&ngspice_rs_preprocess::WorkBudget::default())?
                .native_timing()
                .is_err()
        );
    }
    Ok(())
}

#[test]
fn comma_delimited_pwl_duplicates_do_not_leave_empty_fields() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(&root, b"title\nV1 a 0 PWL(0,0,1u,1,1u,3,1u,8,2u,0)\n.end\n")?;
    let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
    let output = std::str::from_utf8(&bundle.primary.bytes)?;
    assert!(
        !output.contains(",,") && !output.contains("  ,"),
        "{output}"
    );
    let mut deck = bundle
        .primary
        .bytes
        .strip_suffix(b".end\n")
        .context("missing terminator")?
        .to_vec();
    deck.extend_from_slice(b".control\nset wr_singlescale\ntran 10n 2u 0 10n\nwrdata comma.dat v(a)\nquit\n.endc\n.end\n");
    native(dir.path(), &deck)?;
    for row in data(&dir.path().join("comma.dat"))? {
        let expected = (4e6 * row[0]).min((4e6 * (2e-6 - row[0])).max(0.));
        near(row[1], expected)?;
    }
    Ok(())
}

#[test]
fn vendor_scaled_pwl_signed_coordinates_and_closed_waveform_expressions() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(&root, b"title\nV1 a 0 PWL TIME_SCALE_FACTOR=2 VALUE_SCALE_FACTOR=3 (0 0 +1u 1 +0 3 +1u 0)\nV2 b 0 PWL VALUE_SCALE_FACTOR=-2 TIME_SCALE_FACTOR=.5 (1u 1 +1u 2)\nV3 c 0 PWL(0 0 1u 1 2u 0) TIME_SCALE_FACTOR=2 VALUE_SCALE_FACTOR=3\nV4 d 0 PWL TIME_SCALE_FACTOR=2 TIME_SCALE_FACTOR={2+1} VALUE_SCALE_FACTOR={2*3} (0 0 1u 1 2u 0)\nV5 e 0 PWL(-1u 1 1u 3)\nV6 f 0 PWL TIME_SCALE_FACTOR=-1 (0 1 -1u 3 -2u 8)\nV7 g 0 PWL TIME_SCALE_FACTOR=-1 (2u 1 1u 3 0 8)\nV8 h 0 PWL VALUE_SCALE_FACTOR=0 (0 1 1u 3)\nV9 j 0 PWL(0 1 0 3)\nV10 k 0 PULSE({-2**2} {2**3**2} {1u/2} {1u/10} {1u/10} {1u*2} {1u*10})\nV11 l 0 PWL TIME_SCALE_FACTOR=3%2 (0 0 1u 1 2u 0)\nI1 0 m PWL TIME_SCALE_FACTOR=2 VALUE_SCALE_FACTOR=3\n+ (0 0 +1u 1 +0 3 +1u 0)\nR1 m 0 1\n.end\n")?;
    let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    assert!(!text.to_ascii_lowercase().contains("scale_factor"));
    assert!(text.contains("PULSE(4 512"));
    let Provenance::Native { lines, .. } = &bundle.primary.provenance else {
        anyhow::bail!("missing source mapping");
    };
    assert_eq!(lines.len(), text.lines().count());
    let mut deck = bundle
        .primary
        .bytes
        .strip_suffix(b".end\n")
        .context("missing terminator")?
        .to_vec();
    deck.extend_from_slice(b".control\nset numdgt=17\nset wr_singlescale\ntran 10n 8u 0 10n\nwrdata tran.dat v(a) v(b) v(c) v(d) v(e) v(f) v(g) v(h) v(j) v(k) v(l) v(m)\nquit\n.endc\n.end\n");
    native(dir.path(), &deck)?;
    let rows = data(&dir.path().join("tran.dat"))?;
    assert!(rows.len() > 500);
    for row in rows {
        let t = row[0];
        let triangle = |half: f64, peak: f64| {
            if t <= half {
                peak * t / half
            } else {
                peak * (2. - t / half).max(0.)
            }
        };
        let negative_scale = if t < 1e-6 {
            2e6_f64.mul_add(t, 1.)
        } else {
            5e6_f64.mul_add(t.min(2e-6) - 1e-6, 3.)
        };
        let pulse = if t <= 0.5e-6 {
            4.
        } else if t < 0.6e-6 {
            508e7_f64.mul_add(t - 0.5e-6, 4.)
        } else if t < 2.6e-6 {
            512.
        } else if t < 2.7e-6 {
            508e7_f64.mul_add(2.7e-6 - t, 4.)
        } else {
            4.
        };
        let expected = [
            triangle(2e-6, 6.),
            -2. * (2e6 * t).clamp(1., 2.),
            triangle(1e-6, 1.),
            triangle(3e-6, 6.),
            1e6_f64.mul_add(t.min(1e-6), 2.),
            negative_scale,
            8.,
            0.,
            2.,
            pulse,
            triangle(32e-9, 1.),
            triangle(2e-6, 6.),
        ];
        for (index, (&actual, expected)) in row[1..].iter().zip(expected).enumerate() {
            near(actual, expected).with_context(|| format!("scaled waveform {index}, time {t}"))?;
        }
    }
    Ok(())
}

#[test]
fn vendor_pwl_scaling_rejects_only_unrepresentable_coordinates() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    for card in [
        "V1 a 0 PWL TIME_SCALE_FACTOR=0 (0 0 1u 1)",
        "V1 a 0 PWL TIME_SCALE_FACTOR=-1 (0 0 1u 1)",
        "V1 a 0 PWL (1u 0 0 1)",
    ] {
        fs::write(&root, format!("title\n{card}\n.end\n"))?;
        assert!(prepared(&root, InputFormat::LtspiceDeck).is_err(), "{card}");
    }
    Ok(())
}

#[test]
fn parameterized_source_waveforms_bind_in_actual_scope_and_rebind_candidates() -> Result<()> {
    use model_normalize_ngspice::{linked_source::RootKind, parameter_scope::ModelLibrary};
    use ngspice_rs_preprocess::waveform::Forcing;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(&root,b"title\n.param ltprep_waveform=99\n.subckt unit p n params: width=2u gain=2 shift=-1u scale=1 cycles=1.5\n.func twice(x) {x+x}\nVdrive p 0 DC {gain*10} PULSE(0 {gain} 0 0 0 {width} {width*5} {cycles}) AC 1\nIwave 0 n PWL TIME_SCALE_FACTOR={scale} VALUE_SCALE_FACTOR={gain} ({shift} 1 {shift+width} 3 {shift+width} 5 {shift+twice(width)} 0)\n.ends unit\nX1 a b unit\nX2 c d unit width=3u gain=3\n.end\n")?;
    let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
    assert_eq!(bundle.independent_sources.len(), 2);
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    assert!(text.contains("* mandatory prepared waveform binding for Vdrive"));
    assert!(text.contains("* mandatory prepared waveform binding for Iwave"));
    assert!(text.contains("AC 1"));
    assert!(!text.contains("PULSE("));
    let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
    let scope = library
        .scopes
        .iter()
        .position(|item| {
            item.name
                .as_deref()
                .is_some_and(|name| name.eq_ignore_ascii_case("unit"))
        })
        .context("missing unit scope")?;
    let [pulse, pwl] = bundle.independent_sources.as_slice() else {
        anyhow::bail!("missing source metadata");
    };
    assert_eq!(pulse.scope, ["unit"]);
    assert_eq!(pwl.scope, ["unit"]);
    for (width, gain) in [(2e-6, 2.), (3e-6, 3.), (2e-6, 2.)] {
        let overrides = [(scope, "width", width), (scope, "gain", gain)];
        let resolve = |expression: &str| library.evaluate_scalar(scope, expression, &overrides);
        let pulse = pulse.resolve_waveform(resolve)?;
        near(pulse.dc, gain * 10.)?;
        near(pulse.startup()?, 0.)?;
        let Forcing::PiecewiseLinear {
            knots,
            repeat: Some(repeat),
        } = pulse.forcing
        else {
            anyhow::bail!("missing pulse forcing");
        };
        near(repeat.period, width * 5.)?;
        near(
            repeat.limit.context("missing finite pulse count")?.time,
            width * 7.5,
        )?;
        near(knots[1].time, width * 0.1)?;
        near(knots[1].right, gain)?;
        let pwl = pwl.resolve_waveform(resolve)?;
        near(pwl.startup()?, pwl.dc)?;
        let Forcing::PiecewiseLinear {
            knots,
            repeat: None,
        } = pwl.forcing
        else {
            anyhow::bail!("missing PWL forcing");
        };
        assert_eq!(knots.len(), 3);
        near(knots[0].time, -1e-6)?;
        near(knots[1].time, width - 1e-6)?;
        near(knots[1].right, gain * 4.)?;
        near(pwl.dc, gain * (1. + 3e-6 / width))?;
    }
    let Provenance::Native { lines, .. } = &bundle.primary.provenance else {
        anyhow::bail!("missing provenance");
    };
    assert_eq!(lines.len(), text.lines().count());
    for (line, origin) in text.lines().zip(lines) {
        if line.starts_with(".param ltprep_waveform_")
            || line.contains("mandatory prepared waveform")
        {
            assert!(
                [5, 6].contains(&origin.line),
                "{line} origin {}",
                origin.line
            );
        }
    }
    for source in &bundle.independent_sources {
        let decoded: ngspice_rs_preprocess::waveform::PreparedSource =
            serde_json::from_slice(&serde_json::to_vec(source)?)?;
        assert_eq!(&decoded, source);
    }
    Ok(())
}

#[test]
fn vendor_sine_phase_and_finite_count_preserve_dc_and_startup() -> Result<()> {
    use model_normalize_ngspice::model_card::parse_spice_constant;
    use ngspice_rs_preprocess::waveform::Forcing;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(&root,b"title\nV1 a 0 DC 7 SINE(1 2 1Meg -1u 1e5 30)\nV2 b 0 SIN(1 2 -1Meg 1u -1e5 30)\nV3 c 0 SINE(1 2 0 0 0 90)\nV4 d 0 DC 7 SINE(1 2 1Meg 1u 1e5 30 1.5) AC 2\nV5 e 0 SINE(1 2 -1Meg 0 1e5 30 1.5)\nV6 f 0 SINE(1 2 1Meg -2u 1e5 30 1.5)\nV7 g 0 SINE(1 2 0 1u 1e5 30)\n.end\n")?;
    let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
    assert_eq!(bundle.independent_sources.len(), 4);
    for (item, (dc, startup, frequency, stop_after)) in bundle.independent_sources.iter().zip([
        (7., 2., 1e6, Some(1.5e-6)),
        (2., 2., -1e6, Some(-1.5e-6)),
        (0.139_292_023_575, 0.139_292_023_575, 1e6, Some(1.5e-6)),
        (2., 2., 0., None),
    ]) {
        let wave = item.resolve_waveform(parse_spice_constant)?;
        near(wave.dc, dc)?;
        near(wave.startup()?, startup)?;
        let Forcing::Sine {
            frequency: actual,
            phase,
            stop_after: cutoff,
            ..
        } = wave.forcing
        else {
            anyhow::bail!("missing sine forcing");
        };
        near(actual, frequency)?;
        near(phase, 30.)?;
        assert_eq!(cutoff.map(f64::to_bits), stop_after.map(f64::to_bits));
    }
    let mut deck = bundle
        .primary
        .bytes
        .strip_suffix(b".end\n")
        .context("missing terminator")?
        .to_vec();
    deck.extend_from_slice(b".control\nset numdgt=17\nset wr_singlescale\nop\nwrdata op.dat v(a) v(b) v(c)\ntran 5n 4u 0 5n\nwrdata tran.dat v(a) v(b) v(c)\nquit\n.endc\n.end\n");
    native(dir.path(), &deck)?;
    let rows = data(&dir.path().join("op.dat"))?;
    let row = rows.first().context("missing OP")?;
    for (&actual, expected) in row[1..].iter().zip([7., 2., 3.]) {
        near(actual, expected)?;
    }
    for row in data(&dir.path().join("tran.dat"))? {
        let time = row[0];
        let a_time = time + 1e-6;
        let b_time = (time - 1e-6).max(0.);
        let a = (2. * (-1e5 * a_time).exp()).mul_add(
            (std::f64::consts::TAU * 1e6)
                .mul_add(a_time, 30_f64.to_radians())
                .sin(),
            1.,
        );
        let b = (2. * (1e5 * b_time).exp()).mul_add(
            (-std::f64::consts::TAU * 1e6)
                .mul_add(b_time, 30_f64.to_radians())
                .sin(),
            1.,
        );
        for (&actual, expected) in row[1..].iter().zip([a, b, 3.]) {
            near(actual, expected)?;
        }
    }
    Ok(())
}

#[test]
fn voltage_source_series_resistance_preserves_identity_and_coefficients() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(&root, b"title\n.temp 27\nV1 a 0 DC 1 AC 1 Rser=2 Rser={500*2}\nRload a 0 1k noiseless\nV2 b 0 PULSE(0 1 0 1u 1u 2u 5u) Rser=2\nR2 b 0 3\nV3 c 0 1 Rser={2-2} Cpar=0\nR3 c 0 3\n.end\n")?;
    let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    assert!(!text.contains("R__V"));
    assert!(text.contains("V1 a 0 DC 1 AC 1 pn_rseries={500*2}"));
    assert!(text.contains("V2 b 0 PULSE(") || text.contains("V2 b 0 pulse("));
    assert!(text.contains("V3 c 0 1 pn_rseries={2-2}"));
    let Provenance::Native { lines, .. } = &bundle.primary.provenance else {
        anyhow::bail!("missing source map");
    };
    assert_eq!(lines.len(), text.lines().count());
    for (line, origin) in text.lines().zip(lines) {
        if line.starts_with("V1 a ") {
            assert_eq!(origin.line, 3);
        }
        if line.starts_with("V2 b ") {
            assert_eq!(origin.line, 5);
        }
    }
    Ok(())
}

#[test]
fn source_parasitics_without_equivalent_observations_are_diagnostic() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    for card in [
        "V1 a 0 1 Rpar=1k",
        "I1 a 0 1 Rser=1k",
        "V1 a 0 1 temp=127",
        "V1 a 0 1 Rser=1 temp=127",
        "C1 a 0 1u dtemp=10",
        "C1 a 0 1u tc1=.01",
        "C1 a 0 1u tc2=.01",
        "C1 a 0 1u tnom=27",
        "L1 a 0 1m dtemp=10",
        "L1 a 0 1m tc=.01",
        "L1 a 0 1m tc3=.01",
    ] {
        fs::write(&root, format!("title\n{card}\n.end\n"))?;
        assert!(prepared(&root, InputFormat::LtspiceDeck).is_err(), "{card}");
    }
    Ok(())
}

#[test]
fn exponential_sources_preserve_independent_edges_and_source_bias() -> Result<()> {
    use model_normalize_ngspice::model_card::parse_spice_constant;
    use ngspice_rs_preprocess::waveform::Forcing;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(&root, b"title\nV1 a 0 EXP(1 3 1u 2u 5u 3u)\nI1 0 b EXP(1 3 1u 2u 5u 3u)\nR1 b 0 1\nV2 c 0 DC 7 EXP(1 3 -1u 2u 5u 3u)\nV3 d 0 EXP(1 3 5u 2u 1u 3u)\nV4 e 0 EXP(1 3 0 2u 5u 3u)\nV5 f 0 EXP(1 3 -2u 2u -1u 3u)\n.end\n")?;
    let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
    assert_eq!(bundle.independent_sources.len(), 4);
    for (declaration, expected) in bundle.independent_sources.iter().zip([
        (7., 1.786_938_680_574_733, -1e-6, 5e-6),
        (1., 1., 5e-6, 1e-6),
        (1., 1., 0., 5e-6),
        (
            1.697_303_738_804_693_9,
            1.697_303_738_804_693_9,
            -2e-6,
            -1e-6,
        ),
    ]) {
        let waveform = declaration.resolve_waveform(parse_spice_constant)?;
        let Forcing::Exponential(exp) = waveform.forcing else {
            anyhow::bail!("expected exponential forcing");
        };
        let (dc, startup, rise, fall) = expected;
        near(waveform.dc, dc)?;
        near(waveform.startup()?, startup)?;
        near(exp.rise_delay, rise)?;
        near(exp.fall_delay, fall)?;
        near(exp.rise_tau, 2e-6)?;
        near(exp.fall_tau, 3e-6)?;
        let decoded: ngspice_rs_preprocess::waveform::PreparedSource =
            serde_json::from_slice(&serde_json::to_vec(declaration)?)?;
        assert_eq!(&decoded, declaration);
    }
    let mut deck = bundle
        .primary
        .bytes
        .strip_suffix(b".end\n")
        .context("missing terminator")?
        .to_vec();
    deck.extend_from_slice(b".control\nset numdgt=17\nset wr_singlescale\ntran 20n 10u 0 20n\nwrdata exp.dat v(a) v(b)\nquit\n.endc\n.end\n");
    native(dir.path(), &deck)?;
    for row in data(&dir.path().join("exp.dat"))? {
        let t = row[0];
        let rise = -(-(t - 1e-6).max(0.) / 2e-6).exp_m1();
        let fall = -(-(t - 5e-6).max(0.) / 3e-6).exp_m1();
        let expected = 2_f64.mul_add(rise - fall, 1.);
        near(row[1], expected)?;
        near(row[2], expected)?;
    }
    Ok(())
}

#[test]
fn exp_analysis_dependent_defaults_bind_actual_maximum_step() -> Result<()> {
    use model_normalize_ngspice::model_card::parse_spice_constant;
    use ngspice_rs_preprocess::waveform::Forcing;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(&root, b"title\nV1 a 0 EXP(1 3)\nV2 b 0 EXP(1 3 0)\nV3 c 0 EXP(1 3 -10p 0 1u 20n)\nV4 d 0 DC 7 EXP(1 3 -10p 0 1u 20n)\nI1 0 e EXP(1 3 1u 20n 0 0)\nR1 e 0 1\nV5 f 0 EXP(1 3 -1u)\n.end\n")?;
    let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
    assert_eq!(bundle.independent_sources.len(), 6);
    let native_text = std::str::from_utf8(&bundle.primary.bytes)?;
    assert!(!native_text.contains("EXP("));
    for (index, declaration) in bundle.independent_sources.iter().enumerate() {
        let waveform = declaration.resolve_waveform(parse_spice_constant)?;
        let decoded: ngspice_rs_preprocess::waveform::PreparedSource =
            serde_json::from_slice(&serde_json::to_vec(declaration)?)?;
        assert_eq!(&decoded, declaration);
        near(waveform.dc, [1., 1., 3., 7., 1., 1.][index])?;
        assert!(waveform.startup().is_err());
        assert!(matches!(waveform.forcing, Forcing::ExponentialDefaults(_)));
        for cap in [1e-9, 10e-9, 20e-9, 100e-9, 2e-6 / 1024.] {
            let bound = waveform.clone().bind_transient(cap)?;
            let Forcing::Exponential(exp) = bound.forcing else {
                anyhow::bail!("missing concrete EXP");
            };
            let delta = cap / 1000.;
            let expected_rise = [delta, 0., -10e-12, -10e-12, 1e-6, -1e-6][index];
            let expected_fall = if matches!(index, 2 | 3) {
                1e-6
            } else {
                expected_rise + delta
            };
            let expected_rise_tau = if index == 4 { 20e-9 } else { delta };
            let expected_fall_tau = if matches!(index, 2 | 3) { 20e-9 } else { delta };
            for (actual, expected) in [
                (exp.rise_delay, expected_rise),
                (exp.fall_delay, expected_fall),
                (exp.rise_tau, expected_rise_tau),
                (exp.fall_tau, expected_fall_tau),
            ] {
                ensure!(
                    (actual - expected).abs() <= 2e-15 * expected.abs().max(delta),
                    "timing mismatch: {actual} != {expected}"
                );
            }
            near(bound.dc, waveform.dc)?;
            if matches!(index, 2 | 3) && cap.to_bits() == 20e-9_f64.to_bits() {
                near(bound.startup()?, 1.786_938_680_574_733)?;
            }
        }
        for invalid in [0., -1., f64::INFINITY, f64::NAN, f64::from_bits(1)] {
            assert!(waveform.clone().bind_transient(invalid).is_err());
        }
    }
    Ok(())
}

#[test]
fn exp_default_timing_rebinds_symbolic_occurrences_before_analysis() -> Result<()> {
    use model_normalize_ngspice::{linked_source::RootKind, parameter_scope::ModelLibrary};
    use ngspice_rs_preprocess::waveform::Forcing;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(&root, b"title\n.subckt cell p params: tau=0 bias=2\nV1 p 0 DC {bias} EXP(1 3 -10p {tau} 1u 0)\n.ends cell\nX1 a cell\nX2 b cell tau=10p bias=4\n.end\n")?;
    let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
    let [wave] = bundle.independent_sources.as_slice() else {
        anyhow::bail!("missing symbolic EXP");
    };
    let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
    let scope = library
        .scopes
        .iter()
        .position(|scope| scope.name.as_deref() == Some("cell"))
        .context("missing scope")?;
    for (tau, bias) in [(0., 2.), (10e-12, 4.), (0., 2.)] {
        let overrides = [(scope, "tau", tau), (scope, "bias", bias)];
        let bound =
            wave.resolve_waveform(|value| library.evaluate_scalar(scope, value, &overrides))?;
        near(bound.dc, bias)?;
        let bound = bound.bind_transient(20e-9)?;
        let Forcing::Exponential(exp) = bound.forcing else {
            anyhow::bail!("missing bound EXP");
        };
        let expected = if tau == 0. { 20e-12 } else { tau };
        ensure!((exp.rise_tau - expected).abs() < 1e-25);
        ensure!((exp.fall_tau - 20e-12).abs() < 1e-25);
    }
    fs::write(&root, b"title\nV1 a 0 EXP(1 3 0 -1u)\n.end\n")?;
    assert!(prepared(&root, InputFormat::LtspiceDeck).is_err());
    Ok(())
}

#[test]
fn diode_dialect_retains_model_identity_and_ordered_setters() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("ideal.cir");
    let source = b"ideal diode\nD1 a 0 dm m=3 n=2\n.model dm D(Ron={r}\n+ Roff=100 Vfwd=1 Ilimit=0.25 Epsilon=0.4)\n.param r=2\n.subckt nested a b\nD2 a b dm\n.model dm D(IS=1p)\n.ends\n.end\n";
    fs::write(&root, source)?;
    let native = prepared(&root, InputFormat::NativeDeck)?;
    assert_eq!(native.primary.bytes, source);
    let translated = prepared(&root, InputFormat::LtspiceDeck)?;
    let text = std::str::from_utf8(&translated.primary.bytes)?;
    assert!(text.contains("D1 a 0 dm m=3 n=2"));
    assert!(text.contains(".model dm ltspice_diode(Ron={r}"));
    assert!(text.contains("+ Roff=100 Vfwd=1 Ilimit=0.25 Epsilon=0.4)"));
    assert!(text.contains(".model dm ltspice_diode(IS=1p)"));
    let Provenance::Native { lines, .. } = &translated.primary.provenance else {
        anyhow::bail!("missing source mapping");
    };
    assert_eq!(lines.len(), text.lines().count());
    assert_eq!(lines[2].line, 3);
    assert_eq!(lines[3].line, 4);
    Ok(())
}

#[test]
fn switch_selection_retains_ordered_setters_flags_and_native_isolation() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("switch.cir");
    let source = b"title\nS1 a b c 0 swm ON\n.model swm SW(Ron=1 Roff=1Meg Vh={width} level=2\n+ level=1 level=2 Ilimit=1 Vser=0.1 Lser=0 Epsilon=0.2 ONEWAY)\n.param width=-1\n.model native_csw CSW(Ron=2 Roff=1Meg)\n.end\n";
    fs::write(&root, source)?;
    assert_eq!(
        prepared(&root, InputFormat::NativeDeck)?.primary.bytes,
        source
    );
    let translated = prepared(&root, InputFormat::LtspiceDeck)?;
    let expected = std::str::from_utf8(source)?.replace(" SW(", " ltspice_switch(");
    assert_eq!(translated.primary.bytes, expected.as_bytes());
    let Provenance::Native { lines, .. } = translated.primary.provenance else {
        anyhow::bail!("missing source mapping");
    };
    assert_eq!(lines.len(), expected.lines().count());
    assert_eq!(lines[2].line, 3);
    assert_eq!(lines[3].line, 4);
    Ok(())
}

#[test]
fn diode_dispatch_is_deferred_to_each_resolved_occurrence() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    let source = b"title\n.model plain D\n.model fn D(Level=2 Tox=50 L=2 W=3)\n.model limit_only D(Ilimit=1 Epsilon=0.2)\n.model ordered d(Level=1 level=2 Ron=2)\n.model reversed D(level=2 LEVEL=1 Ron=2)\n.subckt cell p n sel=1\n.model dm D(Level={sel} Ron=2\n+ Roff=100 Vfwd=1)\nD1 p n dm m=2 n=3\n.ends cell\nX1 a 0 cell sel=1\nX2 b 0 cell sel=2\nX3 c 0 cell sel=3\n.end\n";
    fs::write(&root, source)?;
    assert_eq!(
        prepared(&root, InputFormat::NativeDeck)?.primary.bytes,
        source
    );
    let translated = prepared(&root, InputFormat::LtspiceDeck)?;
    let expected = std::str::from_utf8(source)?
        .replace(" D(", " ltspice_diode(")
        .replace(" d(", " ltspice_diode(")
        .replace("plain D\n", "plain ltspice_diode\n");
    assert_eq!(translated.primary.bytes, expected.as_bytes());
    let Provenance::Native { lines, .. } = &translated.primary.provenance else {
        anyhow::bail!("missing source mapping");
    };
    assert_eq!(lines.len(), expected.lines().count());
    for (index, line) in lines.iter().enumerate() {
        assert_eq!(line.line, index + 1);
    }
    Ok(())
}

#[test]
fn pwl_files_use_simulation_root_and_emit_self_contained_native_waveforms() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    let child = dir.path().join("child");
    fs::create_dir(&child)?;
    let include = child.join("part.lib");
    let samples = dir.path().join("wave data.txt");
    fs::write(
        &samples,
        "(0,100%)\n(+1u,3)\n(+0,9)\n\n(+1u,2)\n* end\ninvalid trailing text\n",
    )?;
    fs::write(child.join("wave data.txt"), "0 7 1u 9")?;
    fs::write(&include, "Vwave a 0 PWL FILE=\"wave data.txt\" (+1u 9)\n")?;
    fs::write(
        &root,
        "title\n.include child/part.lib\nIwave 0 b PWL TIME_SCALE_FACTOR=2 VALUE_SCALE_FACTOR=3 FILE=\"wave data.txt\"\nR1 b 0 1\n.end\n",
    )?;
    let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
    let Provenance::Native {
        source_graph: Some(graph),
        ..
    } = &bundle.primary.provenance
    else {
        anyhow::bail!("missing linked provenance");
    };
    assert_eq!(graph.data_sources.len(), 2);
    for visit in &graph.data_sources {
        assert_eq!(visit.path, samples.canonicalize()?);
    }
    assert_eq!(
        graph.data_sources[0].reference.path,
        include.canonicalize()?
    );
    assert_eq!(graph.data_sources[0].reference.line, 1);
    assert_eq!(graph.data_sources[1].reference.path, root.canonicalize()?);
    assert_eq!(graph.data_sources[1].reference.line, 3);
    fs::remove_file(samples)?;
    let mut deck = bundle
        .primary
        .bytes
        .strip_suffix(b".end\n")
        .context("missing terminator")?
        .to_vec();
    deck.extend_from_slice(b".control\nset numdgt=17\nset wr_singlescale\ntran 10n 6u 0 10n\nwrdata wave.dat v(a) v(b)\nquit\n.endc\n.end\n");
    native(dir.path(), &deck)?;
    let rows = data(&dir.path().join("wave.dat"))?;
    assert!(rows.len() > 500);
    let sample = |t: f64| {
        if t <= 1e-6 {
            5e6_f64.mul_add(t, 1.)
        } else {
            (-4e6_f64).mul_add(t.min(2e-6) - 1e-6, 6.)
        }
    };
    for row in rows {
        let t = row[0];
        let a = if t <= 2e-6 {
            sample(t)
        } else {
            7e6_f64.mul_add(t.min(3e-6) - 2e-6, 2.)
        };
        near(row[1], a)?;
        near(row[2], 3. * sample(t / 2.))?;
    }
    Ok(())
}

#[test]
fn file_waveforms_bind_symbolic_scales_and_inline_suffix_at_occurrence() -> Result<()> {
    use model_normalize_ngspice::{linked_source::RootKind, parameter_scope::ModelLibrary};
    use ngspice_rs_preprocess::waveform::Forcing;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(dir.path().join("wave.txt"), "0 1 1u 3\n")?;
    fs::write(
        &root,
        "title\n.subckt cell p params: scale=1 gain=2\nVdrive p 0 DC {gain*10} PWL TIME_SCALE_FACTOR={scale} VALUE_SCALE_FACTOR={gain} FILE=wave.txt (+1u {gain}) AC 1\n.ends cell\nX1 a cell\nX2 b cell scale=2 gain=3\n.end\n",
    )?;
    let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
    let [wave] = bundle.independent_sources.as_slice() else {
        anyhow::bail!("missing file forcing");
    };
    assert_eq!(wave.scope, ["cell"]);
    let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
    let scope = library
        .scopes
        .iter()
        .position(|item| item.name.as_deref() == Some("cell"))
        .context("missing cell scope")?;
    for (scale, gain) in [(1., 2.), (2., 3.), (1., 2.)] {
        let overrides = [(scope, "scale", scale), (scope, "gain", gain)];
        let bound = wave.resolve_waveform(|expression| {
            library.evaluate_scalar(scope, expression, &overrides)
        })?;
        near(bound.dc, gain * 10.)?;
        near(bound.startup()?, gain)?;
        let Forcing::PiecewiseLinear {
            knots,
            repeat: None,
        } = bound.forcing
        else {
            anyhow::bail!("missing PWL forcing");
        };
        assert_eq!(knots.len(), 3);
        near(knots[0].right, gain)?;
        near(knots[1].time, scale * 1e-6)?;
        near(knots[1].right, gain * 3.)?;
        near(knots[2].time, scale * 2e-6)?;
        near(knots[2].right, gain * gain)?;
    }
    Ok(())
}

#[test]
fn file_waveforms_reject_malformed_or_unavailable_samples() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(&root, "title\nV1 a 0 PWL FILE=wave.txt\n.end\n")?;
    assert!(prepared(&root, InputFormat::LtspiceDeck).is_err());
    let samples = dir.path().join("wave.txt");
    for invalid in [
        "",
        "0 1 1u",
        "time value\n0 1",
        "0 NaN",
        "1u 1 0 2",
        "\u{feff}0 1",
        "0 1+2",
    ] {
        fs::write(&samples, invalid)?;
        assert!(
            prepared(&root, InputFormat::LtspiceDeck).is_err(),
            "{invalid}"
        );
    }
    Ok(())
}

fn check_repeat_witnesses(witnesses: &str, count: usize) -> Result<()> {
    use model_normalize_ngspice::model_card::parse_spice_constant;
    use ngspice_rs_preprocess::waveform::Forcing;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(dir.path().join("wave.txt"), "0 1\n1 3\n2 2\n")?;
    let mut cases = 0;
    let mut failures = Vec::new();
    for line in witnesses.lines() {
        let fields = line.split('\t').collect::<Vec<_>>();
        let [name, source, values] = fields.as_slice() else {
            anyhow::bail!("invalid repeat witness {line}");
        };
        let outcome = (|| -> Result<()> {
            fs::write(&root, format!("title\nV1 a 0 {source}\n.end\n"))?;
            let bundle =
                prepared(&root, InputFormat::LtspiceDeck).with_context(|| (*name).to_owned())?;
            let [wave] = bundle.independent_sources.as_slice() else {
                anyhow::bail!("missing repeat waveform {name}");
            };
            let bound = wave
                .resolve_waveform(parse_spice_constant)
                .with_context(|| (*name).to_owned())?;
            let Forcing::StructuredPwl(program) = &bound.forcing else {
                anyhow::bail!("missing structured PWL for {name}");
            };
            near(bound.dc, program.value_at(0., true)?)?;
            for (index, expected) in values.split(',').enumerate() {
                let time = f64::from(u32::try_from(index)?) * 0.5;
                let expected = expected.parse::<f64>()?;
                for right in [false, true] {
                    near(program.value_at(time, right)?, expected)
                        .with_context(|| format!("{name} at {time}: {source}"))?;
                }
            }
            let decoded: ngspice_rs_preprocess::waveform::PreparedSource =
                serde_json::from_slice(&serde_json::to_vec(wave)?)?;
            assert_eq!(&decoded, wave);
            Ok(())
        })();
        if let Err(error) = outcome {
            failures.push(format!("{name}: {error:#}"));
        }
        cases += 1;
    }
    assert_eq!(cases, count);
    assert!(failures.is_empty(), "{}", failures.join("\n"));
    Ok(())
}

#[test]
fn structured_pwl_matches_independent_repeat_witnesses() -> Result<()> {
    check_repeat_witnesses(include_str!("fixtures/ltspice/repeat-witnesses.tsv"), 56)
}

#[test]
fn structured_pwl_matches_random_repeat_witnesses() -> Result<()> {
    check_repeat_witnesses(
        include_str!("fixtures/ltspice/repeat-random-witnesses.tsv"),
        35,
    )
}

#[test]
fn structured_pwl_matches_holdout_repeat_witnesses() -> Result<()> {
    check_repeat_witnesses(
        include_str!("fixtures/ltspice/repeat-holdout-witnesses.tsv"),
        57,
    )
}

#[test]
fn structured_pwl_is_compact_and_supports_exact_indexed_events() -> Result<()> {
    use model_normalize_ngspice::model_card::parse_spice_constant;
    use ngspice_rs_preprocess::waveform::Forcing;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(&root, b"title\nV1 a 0 PWL REPEAT FOR 1000000000 REPEAT FOR 1000 (0 1 1 3 2 2) ENDREPEAT (+1 9) ENDREPEAT\nV2 b 0 PWL REPEAT FOREVER (0 1 1 3 2 2) ENDREPEAT\n.end\n")?;
    let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
    let [finite, forever] = bundle.independent_sources.as_slice() else {
        anyhow::bail!("missing compact repeat forcing");
    };
    let finite = finite.resolve_waveform(parse_spice_constant)?;
    let Forcing::StructuredPwl(finite) = finite.forcing else {
        anyhow::bail!("missing finite program");
    };
    assert!(finite.stored_nodes() < 32);
    assert_eq!(finite.logical_knots(), Some(2_001_000_000_001));
    let end = 2_001_000_000_000.;
    let index = finite.lower_bound(end)?;
    let last = finite.knot(index)?.context("missing finite endpoint")?;
    near(last.time, end)?;
    near(last.right, 9.)?;
    assert!(finite.knot(index + 1)?.is_none());
    near(finite.value_at(end + 1., true)?, 9.)?;
    let forever = forever.resolve_waveform(parse_spice_constant)?;
    let Forcing::StructuredPwl(forever) = forever.forcing else {
        anyhow::bail!("missing unbounded program");
    };
    assert!(forever.stored_nodes() < 16);
    assert_eq!(forever.logical_knots(), None);
    let time = 2_000_000_000_001.;
    let index = forever.lower_bound(time)?;
    let event = forever.knot(index)?.context("missing distant event")?;
    near(event.time, time)?;
    near(event.right, 3.)?;
    near(forever.value_at(time + 0.5, true)?, 2.5)?;
    Ok(())
}

#[test]
fn structured_pwl_binds_symbolic_counts_in_occurrence_and_rejects_malformed_sections() -> Result<()>
{
    use model_normalize_ngspice::{linked_source::RootKind, parameter_scope::ModelLibrary};
    use ngspice_rs_preprocess::waveform::Forcing;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(&root, b"title\n.subckt cell p params: cycles=2 gain=1\nV1 p 0 PWL VALUE_SCALE_FACTOR={gain} REPEAT FOR {cycles} (0 1 1 3 2 2) ENDREPEAT (+1 9)\n.ends cell\nX1 a cell\nX2 b cell cycles=4 gain=2\n.end\n")?;
    let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
    let [wave] = bundle.independent_sources.as_slice() else {
        anyhow::bail!("missing symbolic repeat");
    };
    let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
    let scope = library
        .scopes
        .iter()
        .position(|scope| scope.name.as_deref() == Some("cell"))
        .context("missing scope")?;
    for (count, gain) in [(2., 1.), (4.9, 2.), (2., 1.)] {
        let overrides = [(scope, "cycles", count), (scope, "gain", gain)];
        let bound =
            wave.resolve_waveform(|value| library.evaluate_scalar(scope, value, &overrides))?;
        let Forcing::StructuredPwl(program) = bound.forcing else {
            anyhow::bail!("missing bound repeat program");
        };
        near(
            program.value_at(f64::mul_add(count.trunc(), 2., 1.), true)?,
            gain * 9.,
        )?;
        near(program.value_at(1., true)?, gain * 3.)?;
    }
    for source in [
        "PWL REPEAT FOR 0 (0 1 1 3) ENDREPEAT",
        "PWL REPEAT FOR .9 (0 1 1 3) ENDREPEAT",
        "PWL REPEAT FOR 2 (0 1 1 3)",
        "PWL REPEAT FOR 2 ENDREPEAT",
        "PWL (0 1 1 3) ENDREPEAT",
        "PWL REPEAT FOR 2 (-1 1 1 3) ENDREPEAT",
        "PWL REPEAT FOR 2 (0 1 1 3) ENDREPEAT (1 8 2 9)",
    ] {
        fs::write(&root, format!("title\nV1 a 0 {source}\n.end\n"))?;
        assert!(
            prepared(&root, InputFormat::LtspiceDeck).is_err(),
            "{source}"
        );
    }
    Ok(())
}

#[test]
fn triggered_sources_preserve_runtime_control_scope_and_bias() -> Result<()> {
    use model_normalize_ngspice::{linked_source::RootKind, parameter_scope::ModelLibrary};
    use ngspice_rs_preprocess::waveform::{Forcing, WaveformSpec};
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(&root, b"title\n.param ltprep_trigger=12\n.subckt cell p n ctl params: gain=2 thr=0.25\n.func gate(x) {x > thr}\nVsense ctl local 0\nVdrive p n DC {gain*3} PWL (-1 7 0 2 3 {gain}) TRIGGER (V(ctl)>{thr}) & (I(Vsense)>0) AC 2\nVwave n p SINE(3 2 .25 0 0 90) TRIGGER=V(ctl)>{thr} DC 8\nVrepeat r n PWL REPEAT FOREVER (0 7 1 2 2 5) ENDREPEAT TRIGGER V(ctl) > {thr}\nVexp e n EXP(1 3 -10p 0 1u 20n) TRIGGER V(ctl)>{thr}\nVstatic s n PULSE(3 2 0 .1 .1 1 2) TRIGGER {gain/4}\n.ends cell\nX1 a 0 c cell\nX2 b 0 d cell gain=4\n.end\n")?;
    let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
    let native = std::str::from_utf8(&bundle.primary.bytes)?;
    let lower = native.to_ascii_lowercase();
    assert!(!lower.contains(" trigger "), "{native}");
    let drive = native
        .lines()
        .find(|line| line.starts_with("Vdrive "))
        .context("missing original source")?;
    assert!(
        drive
            .split_ascii_whitespace()
            .collect::<Vec<_>>()
            .ends_with(&["AC", "2"]),
        "{drive}"
    );
    let wave = native
        .lines()
        .find(|line| line.starts_with("Vwave "))
        .context("missing original voltage source")?;
    assert_eq!(
        wave.split_ascii_whitespace().collect::<Vec<_>>(),
        ["Vwave", "n", "p", "DC", "8"]
    );
    let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
    let scope = library
        .scopes
        .iter()
        .position(|scope| scope.name.as_deref() == Some("cell"))
        .context("missing scope")?;
    let [drive, sine, repeat, exp, static_control] = bundle.independent_sources.as_slice() else {
        anyhow::bail!("missing trigger declarations");
    };
    for wave in &bundle.independent_sources {
        let WaveformSpec::LtspiceTriggered { control, .. } = &wave.waveform()?.spec else {
            anyhow::bail!("missing typed trigger");
        };
        assert_eq!(wave.scope, ["cell"]);
        let expression = control.bind(
            &model_preprocess_command::WorkBudget::default(),
            |text| Ok(library.evaluate_scalar(scope, text, &[]).ok()),
            |text| Ok(text.to_owned()),
        )?;
        if wave.source.eq_ignore_ascii_case("Vdrive") {
            assert!(expression.to_ascii_lowercase().contains("i(vsense)"));
            assert!(expression.to_ascii_lowercase().contains("v(ctl)"));
        }
        let decoded: ngspice_rs_preprocess::waveform::PreparedSource =
            serde_json::from_slice(&serde_json::to_vec(wave)?)?;
        assert_eq!(&decoded, wave);
    }
    for gain in [2., 4., 2.] {
        let overrides = [(scope, "gain", gain)];
        let resolve = |value: &str| library.evaluate_scalar(scope, value, &overrides);
        let drive = drive.resolve_waveform(resolve)?;
        near(drive.dc, gain * 3.)?;
        near(drive.startup()?, 2.)?;
        let sine = sine.resolve_waveform(resolve)?;
        near(sine.dc, 8.)?;
        near(sine.startup()?, 5.)?;
        let repeat = repeat.resolve_waveform(resolve)?;
        let Forcing::Triggered { waveform, .. } = repeat.forcing else {
            anyhow::bail!("missing repeat trigger");
        };
        let Forcing::StructuredPwl(program) = *waveform else {
            anyhow::bail!("missing nested repeat forcing");
        };
        near(program.value_at(1., true)?, 2.)?;
        near(program.value_at(3., true)?, 2.)?;
        let exp = exp.resolve_waveform(resolve)?;
        near(exp.dc, 3.)?;
        assert!(exp.startup().is_err());
        let exp = exp.bind_transient(20e-9)?;
        near(exp.startup()?, 1.786_938_680_574_733)?;
        assert!(
            matches!(exp.forcing, Forcing::Triggered { waveform, .. } if matches!(*waveform, Forcing::Exponential(_)))
        );
        let static_control = static_control.resolve_waveform(resolve)?;
        near(static_control.startup()?, 3.)?;
        let Forcing::Triggered { control, .. } = static_control.forcing else {
            anyhow::bail!("missing static trigger control");
        };
        near(bind_trigger_scalar(&control, resolve)?, gain / 4.)?;
    }
    Ok(())
}

#[test]
fn trigger_clock_uses_strict_threshold_and_rollback_safe_reset() -> Result<()> {
    use ngspice_rs_preprocess::waveform::{TriggerClock, TriggerControl};
    for (control, enabled) in [
        (-1., false),
        (0., false),
        (0.25, false),
        (0.5, false),
        (0.50001, true),
        (1., true),
    ] {
        assert_eq!(TriggerControl::enabled(control)?, enabled);
    }
    assert!(TriggerControl::enabled(f64::NAN).is_err());
    let disabled = TriggerClock::default();
    assert_eq!(disabled.local_time(3.)?, None);
    assert_eq!(disabled.transition(3., 0.5)?, disabled);
    let running = disabled.transition(3., 0.75)?;
    assert_eq!(running.local_time(3.)?, Some(0.));
    assert_eq!(running.local_time(4.)?, Some(1.));
    assert_eq!(running.transition(4., 1.)?, running);
    // Speculative falling and rising observations do not modify accepted state.
    let rejected = running.transition(4., 0.25)?;
    assert_eq!(rejected.local_time(4.)?, None);
    assert_eq!(running.local_time(4.)?, Some(1.));
    let rearmed = rejected.transition(6., 0.75)?;
    assert_eq!(rearmed.local_time(6.)?, Some(0.));
    assert_eq!(rearmed.local_time(7.)?, Some(1.));
    assert!(rearmed.local_time(5.).is_err());
    assert!(running.transition(f64::INFINITY, 0.).is_err());
    assert!(running.transition(4., f64::NAN).is_err());
    Ok(())
}

#[test]
fn malformed_triggers_are_not_emitted_as_native_sources() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    for source in [
        "PWL(0 1 1 2) TRIGGER",
        "PWL(0 1 1 2) TRIGGER=",
        "PWL(0 1 1 2) TRIGGER V(ctl)>",
        "PWL(0 1 1 2) TRIGGER V(ctl)> TRIGGER 1",
        "PWL(0 1 1 2) TRIGGER 1 TRIGGER V(ctl)>",
        "PWL(0 1 1 2) TRIGGER 1 TRIGGER",
        "PWL(0 1 1 2) TRIGGER= TRIGGER 1",
        "PWL(0 1 1 2) TRIGGER 0 TRIGGER TRIGGER 1",
        "PWL(0 1 1 2) TRIGGER 1 + TRIGGER 0",
        "TRIGGER TRIGGER 0 PWL(0 1 1 2)",
        "TRIGGER 1 + TRIGGER 0 PWL(0 1 1 2)",
        "SINE(0 1 1) TRIGGER {V(ctl)>}",
    ] {
        fs::write(
            &root,
            format!("title\n.param trigger=1\nV1 a 0 {source}\n.end\n"),
        )?;
        assert!(
            prepared(&root, InputFormat::LtspiceDeck).is_err(),
            "{source}"
        );
    }
    Ok(())
}

#[test]
fn structured_pwl_seek_preserves_valid_events_near_numeric_horizon() -> Result<()> {
    use model_normalize_ngspice::model_card::parse_spice_constant;
    use ngspice_rs_preprocess::waveform::Forcing;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(&root, b"title\nV1 a 0 PWL REPEAT FOREVER (1 3) ENDREPEAT\nV2 b 0 PWL REPEAT FOREVER (1e300 3) ENDREPEAT\nV3 c 0 PWL REPEAT FOR 9007199254740992 (1 3) ENDREPEAT\n.end\n")?;
    let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
    let [single, large, finite] = bundle.independent_sources.as_slice() else {
        anyhow::bail!("missing repeat sources");
    };
    let single = single.resolve_waveform(parse_spice_constant)?;
    let Forcing::StructuredPwl(single) = single.forcing else {
        anyhow::bail!("missing unbounded program");
    };
    // These are exact integers beyond the previous conservative 2^52 cap.
    for (time, index) in [
        (4_503_599_627_370_497., 4_503_599_627_370_496),
        (9_007_199_254_740_991., 9_007_199_254_740_990),
        (9_007_199_254_740_992., 9_007_199_254_740_991),
    ] {
        assert_eq!(single.lower_bound(time)?, index);
        assert_eq!(
            single
                .knot(index)?
                .context("missing representable event")?
                .time
                .to_bits(),
            time.to_bits()
        );
    }
    assert!(single.knot(9_007_199_254_740_992).is_err());
    assert!(single.lower_bound(9_007_199_254_740_994.).is_err());
    let large = large.resolve_waveform(parse_spice_constant)?;
    let Forcing::StructuredPwl(large) = large.forcing else {
        anyhow::bail!("missing large-period program");
    };
    // Doubling the logical upper bracket may overflow physical f64 time,
    // but earlier finite events remain individually queryable.
    let time = 1.5e308;
    let index = large.lower_bound(time)?;
    let current = large.knot(index)?.context("missing finite upper knot")?;
    assert!(current.time >= time);
    assert!(large.knot(index - 1)?.context("missing lower knot")?.time < time);
    let finite = finite.resolve_waveform(parse_spice_constant)?;
    let Forcing::StructuredPwl(finite) = finite.forcing else {
        anyhow::bail!("missing large finite program");
    };
    assert_eq!(finite.logical_knots(), Some(9_007_199_254_740_992));
    assert_eq!(
        finite.lower_bound(9_007_199_254_740_992.)?,
        9_007_199_254_740_991
    );
    assert_eq!(
        finite.lower_bound(9_007_199_254_740_994.)?,
        9_007_199_254_740_992
    );
    Ok(())
}

#[test]
fn current_trigger_terminates_suffix_without_binding_control() -> Result<()> {
    use model_normalize_ngspice::model_card::parse_spice_constant;
    use ngspice_rs_preprocess::waveform::{Forcing, WaveformSpec};
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(&root, b"title\nIplain a 0 PWL(0 2 2m 4) TRIGGER\nIbefore g 0 DC 7 TRIGGER 1 PWL(0 2 2m 4)\nIstatic h 0 2 TRIGGER V(ctl)>0.5\nIfile i 0 PWL(0 2 2m 4) TRIGGER 0 FILE=missing.txt\nIignored b 0 PWL(0 2 2m 4) TRIGGER {unknown_function(V(ghost))} DC 7 AC 2\nIrepeat c 0 DC 7 AC 2 PWL REPEAT FOREVER (0 2 2m 4 3m 3) ENDREPEAT TRIGGER V(ctl)>\nIsine d 0 SINE(3 2 250) TRIGGER=1\nIpulse e 0 PULSE(3 2 0 .1m .1m 1m 2m) TRIGGER V(ctl) TRIGGER 1\nIexp f 0 EXP(3 2 0 .1m 1m .1m) TRIGGER V(ctl)>0.5\n.end\n")?;
    let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
    let native = std::str::from_utf8(&bundle.primary.bytes)?;
    let lower = native.to_ascii_lowercase();
    assert!(!lower.contains("trigger"), "{native}");
    assert!(!lower.contains("ghost"), "{native}");
    for (name, expected) in [
        ("Ibefore", "Ibefore g 0 DC 7"),
        ("Istatic", "Istatic h 0 2"),
    ] {
        assert_eq!(
            native
                .lines()
                .find(|line| line.starts_with(name))
                .context("missing current source")?
                .trim(),
            expected
        );
    }
    assert!(!lower.contains("missing.txt"), "{native}");
    let line = native
        .lines()
        .find(|line| line.starts_with("Iignored "))
        .context("missing current source")?;
    assert!(!line.to_ascii_lowercase().contains("ac"), "{line}");
    assert!(!line.contains('7'), "{line}");
    let line = native
        .lines()
        .find(|line| line.starts_with("Irepeat "))
        .context("missing repeated source")?;
    assert!(line.contains("DC 7 AC 2"), "{line}");
    for waveform in &bundle.independent_sources {
        assert!(matches!(
            waveform.waveform()?.spec,
            WaveformSpec::Ltspice(_)
        ));
        assert!(!matches!(
            waveform.resolve_waveform(parse_spice_constant)?.forcing,
            Forcing::Triggered { .. }
        ));
    }
    let repeat = bundle
        .independent_sources
        .iter()
        .find(|wave| wave.source.eq_ignore_ascii_case("irepeat"))
        .context("missing structured current waveform")?;
    let repeat = repeat.resolve_waveform(parse_spice_constant)?;
    near(repeat.dc, 7.)?;
    let Forcing::StructuredPwl(program) = repeat.forcing else {
        anyhow::bail!("missing repeat law");
    };
    near(program.value_at(0.0005, true)?, 2.5)?;
    near(program.value_at(0.0035, true)?, 3.25)?;
    Ok(())
}

#[test]
fn numeric_literal_chronology_is_exact_for_inline_and_file_pwl() -> Result<()> {
    use model_normalize_ngspice::model_card::parse_spice_constant;
    use ngspice_rs_preprocess::waveform::Forcing;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(dir.path().join("wave.txt"), "0 1 +.1 2 +.2 3 .3 4 1 6\n")?;
    for source in [
        "PWL REPEAT FOR 2 (0 1 +.1 2 +.2 3 .3 4 1 6) ENDREPEAT",
        "PWL REPEAT FOR 2 FILE=wave.txt ENDREPEAT",
        "PWL REPEAT FOR 2 (0 1 +.1 2) FILE=tail.txt ENDREPEAT",
    ] {
        fs::write(dir.path().join("tail.txt"), "+.2 3 .3 4 1 6\n")?;
        fs::write(&root, format!("title\nV1 a 0 {source}\n.end\n"))?;
        let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
        let [wave] = bundle.independent_sources.as_slice() else {
            anyhow::bail!("missing repeat waveform");
        };
        let bound = wave.resolve_waveform(parse_spice_constant)?;
        let Forcing::StructuredPwl(program) = bound.forcing else {
            anyhow::bail!("missing structured PWL");
        };
        let coincident = 0.300_000_000_000_000_04_f64;
        let index = program.lower_bound(coincident)?;
        let knot = program.knot(index)?.context("missing coincident knot")?;
        assert_eq!(knot.time.to_bits(), coincident.to_bits(), "{source}");
        near(knot.right, 4.)?;
    }
    for source in [
        "PWL REPEAT FOR 2 (0 1 .3 2 0.29999999999999993 3 1 4) ENDREPEAT",
        "PWL REPEAT FOR 2 (0 1 1.0000000000000002 2 1 3 2 4) ENDREPEAT",
    ] {
        fs::write(&root, format!("title\nV1 a 0 {source}\n.end\n"))?;
        assert!(
            prepared(&root, InputFormat::LtspiceDeck).is_err(),
            "{source}"
        );
    }
    Ok(())
}

#[test]
fn vendor_waveform_literals_and_occurrence_substitution_match_bits() -> Result<()> {
    use model_normalize_ngspice::{linked_source::RootKind, parameter_scope::ModelLibrary};
    use ngspice_rs_preprocess::waveform::Forcing;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    for row in include_str!("fixtures/ltspice/numeric-waveform-phase.tsv")
        .lines()
        .skip(1)
    {
        let fields = row.split('\t').collect::<Vec<_>>();
        let [
            literal,
            inline_bits,
            file_bits,
            bare_bits,
            _,
            parameter_bits,
            _,
        ] = fields.as_slice()
        else {
            anyhow::bail!("invalid numeric phase witness {row}");
        };
        fs::write(
            dir.path().join("wave.txt"),
            format!("0 {literal} 1 {literal}\n"),
        )?;
        let mut deck = format!(
            "title\nVinline a 0 PWL REPEAT FOR 2 (0 {literal} 1 {literal}) ENDREPEAT\nVfile b 0 PWL REPEAT FOR 2 FILE=wave.txt ENDREPEAT\nVbare c 0 {literal}\n"
        );
        if *parameter_bits != "-" {
            use std::fmt::Write as _;
            writeln!(
                deck,
                ".param p={literal}\nVparam d 0 PWL REPEAT FOR 2 (0 {{p}} 1 {{p}}) ENDREPEAT"
            )?;
        }
        deck.push_str(".end\n");
        fs::write(&root, deck)?;
        let bundle = prepared(&root, InputFormat::LtspiceDeck)
            .with_context(|| format!("preparing {literal}"))?;
        let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
        let text = std::str::from_utf8(&bundle.primary.bytes)?;
        let bare = text
            .lines()
            .find(|line| line.starts_with("Vbare "))
            .context("missing bare source")?;
        let bare = bare
            .split_whitespace()
            .last()
            .context("missing bare scalar")?;
        assert_eq!(
            model_normalize_ngspice::model_card::parse_spice_constant(bare)?.to_bits(),
            u64::from_str_radix(bare_bits, 16)?,
            "bare {literal}"
        );
        let cases = [
            ("Vinline", *inline_bits),
            ("Vfile", *file_bits),
            ("Vparam", *parameter_bits),
        ];
        for (name, bits) in cases {
            if bits == "-" {
                continue;
            }
            let waveform = bundle
                .independent_sources
                .iter()
                .find(|wave| wave.source.eq_ignore_ascii_case(name))
                .context("missing phase waveform")?;
            let bound = waveform
                .resolve_waveform(|raw| library.evaluate_scalar(0, raw, &[]))
                .with_context(|| format!("binding {name} {literal}"))?;
            let Forcing::StructuredPwl(program) = bound.forcing else {
                anyhow::bail!("missing repeat law");
            };
            assert_eq!(
                program.value_at(0., true)?.to_bits(),
                u64::from_str_radix(bits, 16)?,
                "{name} {literal}"
            );
        }
    }
    Ok(())
}

#[test]
fn numeric_function_specializations_preserve_static_and_runtime_values() -> Result<()> {
    use model_normalize_ngspice::{linked_source::RootKind, parameter_scope::ModelLibrary};
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(&root, b"title\n.func residue(x) {(x+0.3-3/10)*1e16}\n.func inner(x) {residue(x)}\n.func nested(x) {inner(x)}\n.param p=residue(0) q=nested(0)\nVx x 0 0\nB1 a 0 V={(V(x)+0.3-3/10)*1e16}\nB2 b 0 V=nested(V(x))\nB3 c 0 V={nested(0)}\n.end\n")?;
    let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
    let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
    for scalar in ["p", "q"] {
        assert_eq!(
            library.evaluate_scalar(0, scalar, &[])?.to_bits(),
            0_f64.to_bits()
        );
    }
    let runtime = library.evaluate_scalar(0, "nested(0)", &[])?;
    assert_eq!(runtime.to_bits(), 0.555_111_512_312_578_3_f64.to_bits());
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    let dynamic = text
        .lines()
        .find(|line| line.starts_with("B1 "))
        .context("missing dynamic expression")?;
    assert!(dynamic.contains("0.30000000000000004"), "{dynamic}");
    let static_call = text
        .lines()
        .find(|line| line.starts_with("B3 "))
        .context("missing static call")?;
    assert!(static_call.contains("lt_param_NESTED"), "{static_call}");
    Ok(())
}

#[test]
fn numeric_flat_pwl_collision_preserves_exact_signed_chronology() -> Result<()> {
    use model_normalize_ngspice::{linked_source::RootKind, parameter_scope::ModelLibrary};
    use ngspice_rs_preprocess::waveform::Forcing;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    for (scale, points) in [
        ("1", "0 1 +.1 2 +.2 3 .3 4 1 6"),
        ("-1", "0 1 +-.1 2 +-.2 3 -.3 4 -1 6"),
        ("-1", "0 1 -.1 2 -.3 3 -0.30000000000000004 4 -1 6"),
    ] {
        fs::write(
            &root,
            format!(
                "title\n.param scale={scale}\nV1 a 0 PWL TIME_SCALE_FACTOR={{scale}} ({points})\n.end\n"
            ),
        )?;
        let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
        let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
        let [wave] = bundle.independent_sources.as_slice() else {
            anyhow::bail!("missing bound PWL");
        };
        let bound = wave.resolve_waveform(|raw| library.evaluate_scalar(0, raw, &[]))?;
        let Forcing::PiecewiseLinear {
            knots,
            repeat: None,
        } = bound.forcing
        else {
            anyhow::bail!("expected flat PWL");
        };
        assert_eq!(knots.len(), 4, "{points}");
        assert_eq!(
            knots[2].time.to_bits(),
            0.300_000_000_000_000_04_f64.to_bits(),
            "{points}"
        );
        assert_eq!(knots[2].right.to_bits(), 3.5_f64.to_bits(), "{points}");
    }
    Ok(())
}

#[test]
fn physical_model_literals_use_direct_numeric_conversion() -> Result<()> {
    use model_normalize_ngspice::model_card::{parse_model_cards, parse_spice_constant};
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(
        &root,
        b"title\n.model direct SW(Ron=.3 Roff=3a Vt=300m Vh=1.00000000000000000000001)\n.end\n",
    )?;
    let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
    let cards = parse_model_cards(&bundle.primary.bytes)?;
    let [card] = cards.as_slice() else {
        anyhow::bail!("missing switch model");
    };
    for (field, expected) in card.parameters.iter().zip([
        0.300_000_000_000_000_04_f64,
        3.,
        0.3,
        0.999_999_999_999_999_9,
    ]) {
        let raw = field.expression.as_deref().context("missing model value")?;
        assert_eq!(
            parse_spice_constant(raw)?.to_bits(),
            expected.to_bits(),
            "{}",
            field.name
        );
    }
    Ok(())
}

#[test]
fn prepared_numeric_occurrences_keep_exact_model_and_device_substitution() -> Result<()> {
    use model_normalize_ngspice::{linked_source::RootKind, parameter_scope::ModelLibrary};
    use ngspice_rs_preprocess::ModelTarget;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(&root, b"title\n.param p=300m\n.model direct SW(Ron=300m)\n.model bound SW(Ron={p})\nVdirect a 0 300m\nVbound b 0 {p}\nRdirect c 0 300m\nRbound d 0 {p}\nBbound e 0 V={p}\n.subckt cell q params: p=300m\n.model scoped SW(Ron={p})\nR1 q 0 {p}\n.ends cell\nX1 f cell p=0.29999999999999993\n.end\n")?;
    let bundle = prepare(
        &Request {
            format: InputFormat::LtspiceDeck,
            input: SourceInput::File(root),
            libraries: Vec::new(),
            search_paths: Vec::new(),
        },
        &Options {
            model_target: ModelTarget::PreparedSolverV1,
            ..Options::default()
        },
        &Cancellation::default(),
    )?;
    let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    let direct = 0.3_f64;
    let bound = 0.300_000_000_000_000_04_f64;
    for (name, expected) in [("direct", direct), ("bound", bound), ("scoped", bound)] {
        let model = library
            .models
            .iter()
            .find(|model| model.card.name.eq_ignore_ascii_case(name))
            .context("missing model")?;
        let raw = model
            .card
            .parameters
            .iter()
            .find(|field| field.name.eq_ignore_ascii_case("Ron"))
            .and_then(|field| field.expression.as_deref())
            .context("missing Ron")?;
        assert_eq!(
            library.evaluate_scalar(model.scope, raw, &[])?.to_bits(),
            expected.to_bits(),
            "{name}"
        );
        if name == "scoped" {
            let actual = library.evaluate_scalar(
                model.scope,
                raw,
                &[(model.scope, "p", 0.299_999_999_999_999_93)],
            )?;
            assert_eq!(actual.to_bits(), bound.to_bits());
        }
    }
    for (name, expected) in [
        ("Vdirect", direct),
        ("Vbound", bound),
        ("Rdirect", direct),
        ("Rbound", bound),
    ] {
        let line = text
            .lines()
            .find(|line| line.starts_with(name))
            .context("missing source")?;
        let (_, raw) = line
            .rsplit_once(char::is_whitespace)
            .context("missing scalar")?;
        assert_eq!(
            library.evaluate_scalar(0, raw, &[])?.to_bits(),
            expected.to_bits(),
            "{line}"
        );
    }
    let line = text
        .lines()
        .find(|line| line.starts_with("Bbound"))
        .context("missing behavioral source")?;
    assert!(line.contains("ltspice_substitute(p)"), "{line}");
    Ok(())
}

#[test]
fn nested_macro_braces_group_in_the_callers_numeric_phase() -> Result<()> {
    use model_normalize_ngspice::{linked_source::RootKind, parameter_scope::ModelLibrary};
    use ngspice_rs_preprocess::ModelTarget;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(&root, b"title\n.func foo(x) {{x+.3-3/10}*1e16}\n.func formal(time) {(time+.3-3/10)*1e16}\n.param a=foo(0) b=formal(0)\nB1 a 0 V=foo(0)\nB2 b 0 V={foo(0)}\nB3 c 0 V=formal(0)\nB4 d 0 V={formal(0)}\n.end\n")?;
    for model_target in [ModelTarget::NativeNgspice, ModelTarget::PreparedSolverV1] {
        let bundle = prepare(
            &Request {
                format: InputFormat::LtspiceDeck,
                input: SourceInput::File(root.clone()),
                libraries: Vec::new(),
                search_paths: Vec::new(),
            },
            &Options {
                model_target,
                ..Options::default()
            },
            &Cancellation::default(),
        )?;
        let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
        for name in ["a", "b"] {
            assert_eq!(
                library.evaluate_scalar(0, name, &[])?.to_bits(),
                0_f64.to_bits()
            );
        }
        let text = std::str::from_utf8(&bundle.primary.bytes)?;
        for (name, expected) in [
            ("B1", 0.555_111_512_312_578_3_f64),
            ("B2", 0.),
            ("B3", 0.555_111_512_312_578_3),
            ("B4", 0.),
        ] {
            let line = text
                .lines()
                .find(|line| line.starts_with(name))
                .context("missing behavioral source")?;
            let (_, expression) = line.split_once('=').context("missing source expression")?;
            assert_eq!(
                library.evaluate_scalar(0, expression, &[])?.to_bits(),
                expected.to_bits(),
                "{line}"
            );
        }
    }
    Ok(())
}

#[test]
fn waveform_macro_substitution_is_static_and_physical_fields_are_not_arithmetic() -> Result<()> {
    use model_normalize_ngspice::{linked_source::RootKind, parameter_scope::ModelLibrary};
    use ngspice_rs_preprocess::waveform::Forcing;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(&root, b"title\n.func f(x) {{x+.3-3/10}*1e16}\n.param p=0\nV1 a 0 PWL REPEAT FOR 2 (0 {f(p)} 1 {f(p)}) ENDREPEAT\nV2 b 0 {f(p)}\n.end\n")?;
    let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
    let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
    let [wave] = bundle.independent_sources.as_slice() else {
        anyhow::bail!("missing repeat waveform");
    };
    let bound = wave.resolve_waveform(|raw| library.evaluate_scalar(0, raw, &[]))?;
    let Forcing::StructuredPwl(program) = bound.forcing else {
        anyhow::bail!("missing repeat law");
    };
    assert_eq!(program.value_at(0., true)?.to_bits(), 0_f64.to_bits());
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    let source = text
        .lines()
        .find(|line| line.starts_with("V2 "))
        .context("missing independent source")?;
    let raw = source.split_whitespace().last().context("missing scalar")?;
    assert_eq!(
        library.evaluate_scalar(0, raw, &[])?.to_bits(),
        0_f64.to_bits()
    );
    for card in [
        "V1 a 0 3D-2",
        "V1 a 0 2*3",
        "V1 a 0 PWL(0 3D-2 1 1)",
        "V1 a 0 PWL(0 f(0) 1 1)",
        "V1 a 0 PWL(0 2*3 1 1)",
    ] {
        fs::write(&root, format!("title\n.func f(x) {{x}}\n{card}\n.end\n"))?;
        assert!(prepared(&root, InputFormat::LtspiceDeck).is_err(), "{card}");
    }
    Ok(())
}

#[test]
fn prepared_macro_braces_retain_both_calling_occurrence_phases() -> Result<()> {
    use model_normalize_ngspice::{
        linked_source::RootKind, native_scalar::LTSPICE_PHASE_SELECT, parameter_scope::ModelLibrary,
    };
    use ngspice_rs_preprocess::ModelTarget;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(&root, b"title\nVx x 0 0\n.func d() {(V(x)+.3-3/10)*1e16}\n.func nested() {d()}\n.func s() {(.3-3/10)*1e16}\n.func discard(x) {0}\nBroot a 0 V={nested()}\nBdiscard b 0 V={discard(V(x))+(.3-3/10)*1e16}\nBnested c 0 V={d()+{s()}}\nBinner e 0 V=1+{s()}\nBtable f 0 V={s()+table(0,0,1,0,2,1,3)}\n.subckt cell p n\n.func d() {(.3-3/10)*1e16}\nBshadow p n V={nested()}\nRshadow p n {nested()+1}\n.ends cell\nX1 q 0 cell\n.end\n")?;
    let bundle = prepare(
        &Request {
            format: InputFormat::LtspiceDeck,
            input: SourceInput::File(root),
            libraries: Vec::new(),
            search_paths: Vec::new(),
        },
        &Options {
            model_target: ModelTarget::PreparedSolverV1,
            ..Options::default()
        },
        &Cancellation::default(),
    )?;
    let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    let expression = |name: &str| -> Result<&str> {
        let line = text
            .lines()
            .find(|line| line.starts_with(name))
            .context("missing behavioral source")?;
        Ok(line.split_once('=').context("missing expression")?.1)
    };
    let root = expression("Broot")?;
    assert!(root.contains(LTSPICE_PHASE_SELECT), "{root}");
    assert!(
        root.to_ascii_lowercase().contains("lt_param_nested("),
        "{root}"
    );
    assert!(root.contains(",nested("), "{root}");
    assert!(library.evaluate_scalar(0, root, &[]).is_err());
    let scope = library
        .scopes
        .iter()
        .position(|scope| {
            scope
                .name
                .as_deref()
                .is_some_and(|name| name.eq_ignore_ascii_case("cell"))
        })
        .context("missing cell scope")?;
    for (name, scope, expected) in [
        ("Bshadow", scope, 0_f64),
        ("Bdiscard", 0, 0.),
        ("Binner", 0, 1.),
        ("Btable", 0, 1.),
    ] {
        let raw = expression(name)?;
        assert!(raw.contains(LTSPICE_PHASE_SELECT), "{name}: {raw}");
        assert_eq!(
            library.evaluate_scalar(scope, raw, &[])?.to_bits(),
            expected.to_bits(),
            "{name}: {raw}"
        );
    }
    let nested = expression("Bnested")?;
    assert_eq!(nested.matches(LTSPICE_PHASE_SELECT).count(), 2, "{nested}");
    let resistor = text
        .lines()
        .find(|line| line.starts_with("Rshadow"))
        .context("missing passive law")?;
    let raw = resistor
        .split_whitespace()
        .last()
        .context("missing passive expression")?;
    assert_eq!(
        library.evaluate_scalar(scope, raw, &[])?.to_bits(),
        1_f64.to_bits(),
        "{resistor}"
    );
    Ok(())
}

#[test]
fn prepared_phase_selection_respects_runtime_symbol_shadowing() -> Result<()> {
    use model_normalize_ngspice::{
        linked_source::{RootKind, SourceDialect},
        native_scalar::LTSPICE_PHASE_SELECT,
        parameter_scope::ModelLibrary,
    };
    use ngspice_rs_preprocess::ModelTarget;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    fs::write(&root, b"title\n.param time=0 hertz=0 frequency=0 temper=0\n.func discard(x) {0}\nB1 a 0 V={(time+.3-3/10)*1e16}\nB2 b 0 V={(hertz+.3-3/10)*1e16}\nB3 c 0 V={(frequency+.3-3/10)*1e16}\nB4 d 0 V={(temper+.3-3/10)*1e16}\nB5 e 0 V={discard(V(node:with#hierarchy))+(.3-3/10)*1e16}\n.end\n")?;
    let bundle = prepare(
        &Request {
            format: InputFormat::LtspiceDeck,
            input: SourceInput::File(root),
            libraries: Vec::new(),
            search_paths: Vec::new(),
        },
        &Options {
            model_target: ModelTarget::PreparedSolverV1,
            ..Options::default()
        },
        &Cancellation::default(),
    )?;
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    let dialects = vec![SourceDialect::Ltspice; text.lines().count()];
    assert!(ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck).is_err());
    let library = ModelLibrary::parse_source_mapped(
        &bundle.primary.bytes,
        RootKind::Deck,
        &dialects,
        ngspice_rs_preprocess::WorkBudget::default(),
    )?;
    for line in text.lines().filter(|line| line.starts_with('B')) {
        let (_, expression) = line
            .split_once('=')
            .context("missing behavioral expression")?;
        assert!(expression.contains(LTSPICE_PHASE_SELECT), "{line}");
        assert_eq!(
            library.evaluate_scalar(0, expression, &[])?.to_bits(),
            0_f64.to_bits(),
            "{line}"
        );
    }
    Ok(())
}

#[test]
fn repeated_voltage_trigger_clauses_bind_in_order_and_last_wins() -> Result<()> {
    use model_normalize_ngspice::{linked_source::RootKind, parameter_scope::ModelLibrary};
    use ngspice_rs_preprocess::waveform::{Forcing, TriggerClock, WaveformSpec};
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("trigger.cir");
    fs::write(&root, b"title\n.subckt cell p n params: gate=1\n.func threshold(x) {x > 0.5}\nV1 p n PWL(0 2 1 4) TRIGGER 0 TRIGGER 1\nV2 q n PWL(0 2 1 4) TRIGGER 1 TRIGGER 0\nV3 r n PWL REPEAT FOREVER (0 2 1 4) ENDREPEAT TRIGGER 0 DC 7 TRIGGER={threshold(gate)} AC 2\nV4 s n SINE(3 2 1) TRIGGER {1-gate} TRIGGER {gate}\nV5 t n PULSE(3 2 0 .1 .1 1 2) TRIGGER 1 TRIGGER 0 TRIGGER {gate}\nV6 u n EXP(1 3 1 1 2 1) TRIGGER 0 TRIGGER 1\n.ends cell\nX1 a 0 cell gate=1\nX2 b 0 cell gate=0\n.end\n")?;
    let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
    let native = std::str::from_utf8(&bundle.primary.bytes)?;
    let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
    let scope = library
        .scopes
        .iter()
        .position(|scope| scope.name.as_deref() == Some("cell"))
        .context("missing cell scope")?;
    assert_eq!(bundle.independent_sources.len(), 6);
    assert!(!native.to_ascii_lowercase().contains(" trigger "));
    let repeat = native
        .lines()
        .find(|line| line.starts_with("V3 "))
        .context("missing repeat source")?;
    assert_eq!(
        repeat.split_ascii_whitespace().collect::<Vec<_>>(),
        ["V3", "r", "n", "DC", "7", "AC", "2"]
    );
    for gate in [0., 1.] {
        let expected = [1., 0., gate, gate, gate, 1.];
        let overrides = [(scope, "gate", gate)];
        let resolve = |expression: &str| library.evaluate_scalar(scope, expression, &overrides);
        for (index, declaration) in bundle.independent_sources.iter().enumerate() {
            let WaveformSpec::LtspiceTriggered { control, .. } = &declaration.waveform()?.spec
            else {
                anyhow::bail!("missing trigger");
            };
            let mut observed = Vec::new();
            let active = control.bind(
                &model_preprocess_command::WorkBudget::default(),
                |expression| Ok(resolve(expression).ok()),
                |expression| {
                    let value = resolve(expression)?;
                    observed.push(value);
                    Ok::<_, anyhow::Error>(value)
                },
            )?;
            let ordered = match index {
                1 => vec![1., 0.],
                2 => vec![0., gate],
                3 => vec![1. - gate, gate],
                4 => vec![1., 0., gate],
                _ => vec![0., 1.],
            };
            assert_eq!(observed, ordered);
            near(active, expected[index])?;
            let resolved = declaration.resolve_waveform(resolve)?;
            let Forcing::Triggered {
                control: resolved_control,
                ..
            } = resolved.forcing
            else {
                anyhow::bail!("missing resolved trigger");
            };
            assert_eq!(&resolved_control, control);
            let clock = TriggerClock::default().transition(0., active)?;
            assert_eq!(clock.local_time(0.5)?.is_some(), expected[index] > 0.5);
            let decoded: ngspice_rs_preprocess::waveform::PreparedSource =
                serde_json::from_slice(&serde_json::to_vec(declaration)?)?;
            assert_eq!(&decoded, declaration);
        }
    }
    Ok(())
}

#[test]
fn superseded_voltage_triggers_still_require_occurrence_binding() -> Result<()> {
    use model_normalize_ngspice::{linked_source::RootKind, parameter_scope::ModelLibrary};
    use ngspice_rs_preprocess::waveform::WaveformSpec;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("invalid-trigger.cir");
    for control in [
        "TRIGGER {missing} TRIGGER 1",
        "TRIGGER 1 TRIGGER {missing}",
        "TRIGGER {missing_function(1)} TRIGGER 1",
        "TRIGGER 1 TRIGGER {missing_function(1)}",
        "TRIGGER {f(1,2)} TRIGGER 1",
        "TRIGGER 1 TRIGGER {f(1,2)}",
    ] {
        fs::write(
            &root,
            format!("title\n.func f(x) {{x}}\nV1 a 0 PWL(0 1 1 2) {control}\n.end\n"),
        )?;
        let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
        let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
        let [declaration] = bundle.independent_sources.as_slice() else {
            anyhow::bail!("missing waveform");
        };
        let WaveformSpec::LtspiceTriggered {
            control: clauses, ..
        } = &declaration.waveform()?.spec
        else {
            anyhow::bail!("missing trigger");
        };
        assert_eq!(clauses.expressions().count(), 2);
        assert!(
            bind_trigger_scalar(clauses, |expression| library.evaluate_scalar(
                0,
                expression,
                &[]
            ))
            .is_err(),
            "{control}"
        );
    }
    Ok(())
}

// Evaluate the resolved inner law at the interior native measurement point.
// This is an independent test observer, not a second production clock.
fn trigger_reference_sample(
    waveform: &ngspice_rs_preprocess::waveform::ResolvedWaveform,
    control: f64,
) -> Result<f64> {
    use ngspice_rs_preprocess::waveform::{Forcing, TriggerClock};
    let Some(time) = TriggerClock::default()
        .transition(0., control)?
        .local_time(0.5)?
    else {
        return waveform.startup();
    };
    let Forcing::Triggered {
        waveform: inner, ..
    } = &waveform.forcing
    else {
        anyhow::bail!("missing clocked waveform");
    };
    match inner.as_ref() {
        Forcing::StructuredPwl(program) => program.value_at(time, true),
        Forcing::PiecewiseLinear { knots, repeat } => {
            let time = repeat.map_or(time, |r| (time - r.origin).rem_euclid(r.period));
            let right = knots.partition_point(|knot| knot.time <= time);
            let left = knots
                .get(right.checked_sub(1).context("no preceding knot")?)
                .context("missing preceding knot")?;
            Ok(knots.get(right).map_or(left.right, |next| {
                ((time - left.time) / (next.time - left.time))
                    .mul_add(next.left - left.right, left.right)
            }))
        }
        Forcing::Sine {
            offset,
            amplitude,
            frequency,
            delay,
            damping,
            phase,
            ..
        } => {
            let elapsed = time - delay;
            let angle = (elapsed * frequency).mul_add(std::f64::consts::TAU, phase.to_radians());
            Ok((amplitude * (-damping * elapsed).exp()).mul_add(angle.sin(), *offset))
        }
        Forcing::Exponential(exp) => {
            let rise = -(-(time - exp.rise_delay).max(0.) / exp.rise_tau).exp_m1();
            let fall = -(-(time - exp.fall_delay).max(0.) / exp.fall_tau).exp_m1();
            Ok((exp.pulsed - exp.initial).mul_add(rise - fall, exp.initial))
        }
        _ => anyhow::bail!("unexpected native reference waveform"),
    }
}

#[test]
fn repeated_voltage_trigger_native_reference() -> Result<()> {
    use model_normalize_ngspice::{linked_source::RootKind, parameter_scope::ModelLibrary};
    use ngspice_rs_preprocess::waveform::Forcing;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("trigger-reference.cir");
    for line in include_str!("fixtures/ltspice/trigger-precedence.tsv")
        .lines()
        .filter(|line| !line.starts_with('#'))
    {
        let fields: Vec<_> = line.split_ascii_whitespace().collect();
        let [family, mode, enabled, disabled] = fields.as_slice() else {
            anyhow::bail!("invalid native trigger fixture");
        };
        let shape = match *family {
            "pwl" => "PWL(0 2 1 4)",
            "repeat" => "PWL REPEAT FOREVER (0 2 1 4 2 3) ENDREPEAT",
            "sine" => "SINE(3 2 .25 0 0 90)",
            "pulse" => "PULSE(3 2 0 .1 .1 1 2)",
            "exp" => "EXP(1 3 .1 .2 .6 .2)",
            _ => anyhow::bail!("unknown reference shape {family}"),
        };
        let (source, scope) = if matches!(*mode, "direct" | "prefix" | "straddled") {
            let controls = |first, last| match *mode {
                "prefix" => format!("TRIGGER {first} TRIGGER {last} {shape}"),
                "straddled" => format!("TRIGGER {first} {shape} TRIGGER {last}"),
                _ => format!("{shape} TRIGGER {first} TRIGGER {last}"),
            };
            (
                format!(
                    "title\nV1 a 0 {}\nV2 b 0 {}\n.end\n",
                    controls(0, 1),
                    controls(1, 0)
                ),
                0,
            )
        } else {
            let (global, local, control) = match *mode {
                "scoped" => ("", "", "{gate}"),
                "local-macro" => ("", ".func threshold(x) {x > 0.5}\n", "{threshold(gate)}"),
                "global-macro" => (".func threshold(x) {x > 0.5}\n", "", "{threshold(gate)}"),
                _ => anyhow::bail!("unknown reference scope {mode}"),
            };
            (
                format!(
                    "title\n{global}.subckt cell p n params: gate=1\n{local}V1 p n {shape} TRIGGER {{1-gate}} TRIGGER={control}\n.ends cell\nX1 a 0 cell gate=1\nX2 b 0 cell gate=0\n.end\n"
                ),
                1,
            )
        };
        fs::write(&root, source)?;
        let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
        let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
        for (index, expected) in [enabled, disabled].into_iter().enumerate() {
            let overrides = [(scope, "gate", if index == 0 { 1. } else { 0. })];
            let resolve = |expression: &str| library.evaluate_scalar(scope, expression, &overrides);
            let declaration = bundle
                .independent_sources
                .get(if scope == 0 { index } else { 0 })
                .context("missing native reference waveform")?;
            let waveform = declaration.resolve_waveform(resolve)?;
            let Forcing::Triggered { control, .. } = &waveform.forcing else {
                anyhow::bail!("missing native reference trigger");
            };
            let active = bind_trigger_scalar(control, resolve)?;
            let actual = trigger_reference_sample(&waveform, active)?;
            let expected: f64 = expected.parse()?;
            // Native transient measurements store single-precision voltage
            // samples and interpolate them at the requested time.
            ensure!(
                (actual - expected).abs() <= 2e-7,
                "{family} {mode} {index}: {actual} != {expected}"
            );
        }
    }
    Ok(())
}

#[test]
fn prefix_voltage_trigger_distinguishes_waveforms_and_expression_calls() -> Result<()> {
    use model_normalize_ngspice::{linked_source::RootKind, parameter_scope::ModelLibrary};
    use ngspice_rs_preprocess::waveform::WaveformSpec;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("prefix-trigger.cir");
    fs::write(&root, b"title\nV1 a 0 TRIGGER exp(0) PWL(0 2 1 4)\nV2 b 0 TRIGGER sin(1) PWL(0 2 1 4)\nV3 c 0 TRIGGER 1 + sin(1) PWL(0 2 1 4)\nV4 d 0 TRIGGER 0 DC 7 PWL(0 2 1 4) TRIGGER 1 AC 2\nV5 e 0 TRIGGER 0 AC 2 PWL(0 2 1 4) TRIGGER 1\nV6 f 0 TRIGGER 0 PWL(0 2 1 4)\n.end\n")?;
    let bundle = prepared(&root, InputFormat::LtspiceDeck)?;
    let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
    let native = std::str::from_utf8(&bundle.primary.bytes)?;
    let resolve = |expression: &str| library.evaluate_scalar(0, expression, &[]);
    assert_eq!(bundle.independent_sources.len(), 6);
    for (index, declaration) in bundle.independent_sources.iter().enumerate() {
        let WaveformSpec::LtspiceTriggered { control, .. } = &declaration.waveform()?.spec else {
            anyhow::bail!("missing prefix trigger");
        };
        near(
            bind_trigger_scalar(control, resolve)?,
            [1., 1_f64.sin(), 1. + 1_f64.sin(), 1., 1., 0.][index],
        )?;
        let resolved = declaration.resolve_waveform(resolve)?;
        near(resolved.dc, if index == 3 { 7. } else { 2. })?;
        let line = native
            .lines()
            .find(|line| line.starts_with(&format!("V{} ", index + 1)))
            .context("missing emitted source")?;
        assert!(!line.to_ascii_lowercase().contains("trigger"), "{line}");
        if matches!(index, 3 | 4) {
            assert!(line.contains("AC 2"), "{line}");
        }
    }
    fs::write(
        &root,
        b"title\nV1 a 0 TRIGGER V(ctl)> PWL(0 2 1 4) TRIGGER 1\n.end\n",
    )?;
    assert!(prepared(&root, InputFormat::LtspiceDeck).is_err());
    Ok(())
}

#[test]
fn prepared_bsim3_retains_source_identity_and_occurrence_parameters() -> Result<()> {
    use model_prepare_mos::HspiceMosKind;
    use ngspice_rs_preprocess::{ModelBindingKind, ModelTarget};

    let dir = tempfile::tempdir()?;
    let root = dir.path().join("bsim3.cir");
    fs::write(dir.path().join("cell.lib"), b".subckt cell d g s params: width=3u lev=8\n.model n nmos level=53 vlevel={lev} version=3.3.9 vth0=.5 tox=10n rsh=100 VGS_MAX=0.1 rdc=100 Rdc=200\nM1 d g s s n L=1u W=2u W={width} NRD=2\n.ends cell\n")?;
    fs::write(&root, b"* LTspice BSIM3 source bindings\n* legacy comment \xe9\n.include cell.lib\n.model p pmos level=49 version=3.2.4 vth0=-.5 tox=10n\nM0 d g 0 0 p\nX1 d g 0 cell width=3u lev=7\nX2 d g 0 cell width=6u lev=49\nVd d 0 1\nVg g 0 1\n.op\n.end\n")?;
    let request = Request {
        format: InputFormat::LtspiceDeck,
        input: SourceInput::File(root),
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
    assert_eq!(bundle.bsim3.occurrences.len(), 3);
    assert_eq!(bundle.bsim3.models.len(), 3);
    assert!(
        bundle
            .bsim3
            .models
            .values()
            .all(|model| model.kind == HspiceMosKind::LtspiceBsim3)
    );
    assert_eq!(
        bundle
            .model_bindings
            .iter()
            .filter(|binding| binding.kind == ModelBindingKind::PreparedBsim3)
            .count(),
        3
    );
    assert!(
        bundle
            .model_selections
            .iter()
            .all(|selection| selection.effective_version.as_deref() == Some("3.3.0"))
    );
    // A prepared bundle must carry its source policy, occurrence identities
    // and version diagnostic through the actual wire contract, with no
    // requirement to reopen the original source or library.
    let output = dir.path().join("prepared");
    fs::create_dir(&output)?;
    for artifact in bundle.artifacts() {
        fs::write(output.join(&artifact.filename), &artifact.bytes)?;
    }
    ngspice_rs_preprocess::bundle::write_manifest(
        &bundle,
        fs::File::create(output.join("manifest.json"))?,
    )?;
    fs::remove_file(dir.path().join("cell.lib"))?;
    fs::remove_file(dir.path().join("bsim3.cir"))?;
    let restored = ngspice_rs_preprocess::bundle::read_bundle(
        &output,
        &ngspice_rs_preprocess::WorkBudget::default(),
    )?;
    assert_eq!(restored.bsim3, bundle.bsim3);
    assert_eq!(restored.model_bindings, bundle.model_bindings);
    let bundle = restored;
    compare_prepared_bsim3_occurrences(&bundle)
}

fn compare_prepared_bsim3_occurrences(
    bundle: &ngspice_rs_preprocess::PreparedBundle,
) -> Result<()> {
    use model_normalize_ngspice::{linked_source::RootKind, parameter_scope::ModelLibrary};
    use model_prepare_mos::HspiceMosCandidateContext;

    let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
    let candidates = bundle.bsim3.compile_bsim3_candidate(
        HspiceMosCandidateContext {
            temperature_k: 300.15,
            nominal_temperature_k: 300.15,
            gmin: 1e-12,
            fingerprint: [2; 16],
        },
        |raw| library.evaluate_scalar(0, raw, &[]),
    )?;
    let mut geometries = Vec::new();
    let mut levels = Vec::new();
    for (_, (_, candidate)) in candidates {
        let metadata = candidate
            .ltspice_source
            .context("missing LTspice source selection")?;
        let source = metadata.selection;
        if source.unrecognized_version {
            let ignored: Vec<_> = metadata
                .ignored_model_parameters
                .iter()
                .map(|name| name.to_ascii_lowercase())
                .collect();
            assert_eq!(ignored, ["vgs_max", "rdc", "rdc"]);
        } else {
            assert_eq!(metadata.ignored_model_parameters, [] as [String; 0]);
        }
        let width = candidate.drawn_geometry_m[1];
        geometries.push(width);
        levels.push(source.level);
        assert_eq!(
            source.unrecognized_version,
            source.version.as_deref() == Some("3.3.9")
        );
        assert_eq!(
            source.version.as_deref(),
            Some(if source.unrecognized_version {
                "3.3.9"
            } else {
                "3.2.4"
            })
        );
    }
    geometries.sort_by(f64::total_cmp);
    levels.sort_unstable();
    assert_eq!(levels, [7, 49, 49]);
    for (actual, expected) in geometries.into_iter().zip([3e-6, 5e-6, 6e-6]) {
        assert!((actual - expected).abs() < 1e-18);
    }
    Ok(())
}

#[test]
fn prepared_bsim3_bin_lookup_matches_source_declaration_precedence() -> Result<()> {
    use model_normalize_ngspice::{linked_source::RootKind, parameter_scope::ModelLibrary};
    use model_prepare_mos::HspiceMosCandidateContext;
    use ngspice_rs_preprocess::ModelTarget;

    let dir = tempfile::tempdir()?;
    let root = dir.path().join("bins.cir");
    let low =
        ".model n.1 nmos level=7 tox=10n vth0=.5 u0=400 nch=1e17 lmin=.5u lmax=2u wmin=1u wmax=5u";
    let high =
        ".model n.2 nmos level=8 tox=10n vth0=.8 u0=400 nch=1e17 lmin=.5u lmax=2u wmin=5u wmax=10u";
    let exact = ".model n nmos level=49 tox=10n vth0=.65 u0=400 nch=1e17";
    let request = Request {
        format: InputFormat::LtspiceDeck,
        input: SourceInput::File(root.clone()),
        libraries: Vec::new(),
        search_paths: Vec::new(),
    };
    let options = Options {
        model_target: ModelTarget::PreparedSolverV1,
        ..Options::default()
    };
    let context = HspiceMosCandidateContext {
        temperature_k: 300.15,
        nominal_temperature_k: 300.15,
        gmin: 1e-12,
        fingerprint: [2; 16],
    };
    let cases = [
        (format!("{low}\n{high}"), "n", "1u", Some(0.5)),
        (format!("{low}\n{high}"), "n", "5u", Some(0.8)),
        (format!("{high}\n{low}"), "n", "5u", Some(0.5)),
        (format!("{low}\n{high}"), "n", "10u", Some(0.8)),
        (
            format!("{low}\n{high}"),
            "n",
            "10.00000000000002u",
            Some(0.8),
        ),
        (format!("{low}\n{high}"), "n", "10.0000000000002u", None),
        (
            format!("{low}\n{high}"),
            "n",
            ".999999999999995u",
            Some(0.5),
        ),
        (format!("{low}\n{high}"), "n", ".99999999999998u", None),
        (format!("{low}\n{high}"), "n", "11u", None),
        (format!("{low}\n{high}"), "n.1", "7u", Some(0.5)),
        (format!("{exact}\n{low}\n{high}"), "n", "3u", Some(0.5)),
        (format!("{low}\n{high}\n{exact}"), "n", "3u", Some(0.65)),
        (
            format!("{exact} wmax=5u\n{low}\n{high}"),
            "n",
            "11u",
            Some(0.65),
        ),
        (low.replace("wmin=1u", "wmin=5u"), "n", "5u", Some(0.5)),
        (format!("{low} XL=20n\n{high}"), "n", "5.005u", Some(0.8)),
        (low.replace("n.1", "n.1.1"), "n.1", "3u", Some(0.5)),
        (low.replace("n.1", "n.1.1"), "n", "3u", None),
        (
            format!("{low}\n{}", high.replace("n.2", "n.1")),
            "n",
            "3u",
            None,
        ),
    ];
    for (models, reference, width, expected) in cases {
        fs::write(
            &root,
            format!(
                "* LTspice bin lookup\n{models}\nM1 d g 0 0 {reference} L=1u W={width}\nVd d 0 1\nVg g 0 1.2\n.op\n.end\n"
            ),
        )?;
        let result = prepare(&request, &options, &Cancellation::default());
        let Some(expected) = expected else {
            assert!(result.is_err(), "{models}, {reference}, {width}");
            continue;
        };
        let bundle = result.with_context(|| format!("{models}, {reference}, {width}"))?;
        let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
        let compiled = bundle
            .bsim3
            .compile_bsim3_candidate(context, |raw| library.evaluate_scalar(0, raw, &[]))?;
        let (_, artifact) = compiled.values().next().context("missing compiled bin")?;
        let actual = artifact.artifact.metadata(&artifact.prepared)?.vth0;
        assert!(
            (actual - expected).abs() < 1e-12,
            "{models}, {reference}, {width}: {actual} != {expected}"
        );
    }
    compare_swept_bsim3_bins(&root, &request, &options, context, low, high)
}

fn compare_swept_bsim3_bins(
    root: &Path,
    request: &Request,
    options: &Options,
    context: model_prepare_mos::HspiceMosCandidateContext,
    low: &str,
    high: &str,
) -> Result<()> {
    use model_normalize_ngspice::{linked_source::RootKind, parameter_scope::ModelLibrary};

    // A runtime geometry change must reselect the bin, not reuse the nominal
    // declaration selected during source graph validation.
    fs::write(
        root,
        format!(
            "* LTspice swept bin\n.param width=3u\n{low}\n{high}\nM1 d g 0 0 n L=1u W={{width}}\n.end\n"
        ),
    )?;
    let bundle = prepare(request, options, &Cancellation::default())?;
    let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
    for (raw_width, threshold) in [("3u", 0.5), ("5u", 0.8), ("10u", 0.8)] {
        let width = model_normalize_ngspice::ltspice::parse_parameter_literal(raw_width)?;
        let compiled = bundle
            .bsim3
            .compile_bsim3_candidate(context, |raw| {
                library.evaluate_scalar(0, raw, &[(0, "width", width)])
            })
            .with_context(|| format!("swept width {raw_width} ({width:.17e})"))?;
        let (_, artifact) = compiled.values().next().context("missing swept bin")?;
        let actual = artifact.artifact.metadata(&artifact.prepared)?.vth0;
        assert!((actual - threshold).abs() < 1e-12, "width={width:e}");
    }
    Ok(())
}

#[test]
fn prepared_bsim3_retains_native_mixed_model_occurrences() -> Result<()> {
    use model_normalize_ngspice::{
        linked_source::RootKind, parameter_scope::ModelLibrary, statement_token_spans,
    };
    use ngspice_rs_preprocess::{ModelBindingKind, ModelTarget};

    let dir = tempfile::tempdir()?;
    let root = dir.path().join("mixed.cir");
    fs::write(&root, b"* mixed LTspice model families\n.subckt cell d g s params: copies=2\n.model n nmos level=7 tox=10n vth0=.5 u0=400 nch=1e17\n.model v vdmos Nchan VTO=.5 KP=1m\n.model q npn IS=1e-14 BF=100\n.model j njf VTO=-2 BETA=1m\n.model classic nmos level=1 VTO=.5 KP=1m\nM1 d g s s n L=1u W=10u\nM2 d g s v M={copies}\nQ1 d g s q\nJ1 d g s j\nM3 d g s s classic L=1u W=10u\n.ends cell\nX1 d g 0 cell copies=3\nVd d 0 1\nVg g 0 1.2\n.op\n.end\n")?;
    let bundle = prepare(
        &Request {
            format: InputFormat::LtspiceDeck,
            input: SourceInput::File(root),
            libraries: Vec::new(),
            search_paths: Vec::new(),
        },
        &Options {
            model_target: ModelTarget::PreparedSolverV1,
            ..Options::default()
        },
        &Cancellation::default(),
    )?;
    assert_eq!(bundle.bsim3.occurrences.len(), 1);
    let native = bundle
        .model_bindings
        .iter()
        .filter(|binding| binding.kind == ModelBindingKind::Native)
        .collect::<Vec<_>>();
    assert_eq!(native.len(), 4);
    let output = std::str::from_utf8(&bundle.primary.bytes)?;
    let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
    for (model, instance, index) in [
        ("v", "M2", 4),
        ("q", "Q1", 4),
        ("j", "J1", 4),
        ("classic", "M3", 5),
    ] {
        let binding = native
            .iter()
            .find(|binding| {
                bundle.model_selections[binding.selection]
                    .card
                    .name
                    .eq_ignore_ascii_case(model)
            })
            .context("missing native binding")?;
        let row = output
            .lines()
            .find(|row| {
                row.split_whitespace()
                    .next()
                    .is_some_and(|name| name.eq_ignore_ascii_case(instance))
            })
            .context("missing native occurrence")?;
        let spans = statement_token_spans(row)?;
        assert_eq!(&row[spans[index].clone()], binding.alias);
        let card = library
            .models
            .iter()
            .find(|card| card.card.name.eq_ignore_ascii_case(&binding.alias))
            .context("missing native declaration")?;
        assert_eq!(
            card.card.family.to_ascii_lowercase(),
            bundle.model_selections[binding.selection]
                .card
                .family
                .to_ascii_lowercase()
        );
        if model == "v" {
            let raw = model_translate_simplis::syntax::simple_assignment_value(row, "M")?
                .context("missing multiplicity")?;
            let value = library.evaluate_scalar(0, &raw, &[])?;
            assert!((value - 3.).abs() < 1e-14);
        }
    }
    Ok(())
}

#[test]
fn prepared_bsim3_retains_existing_native_classic_mos_families() -> Result<()> {
    use model_preprocess_simplis::source_dialect::model_mapping::Device;
    use ngspice_rs_preprocess::{ModelBindingKind, ModelTarget};

    let dir = tempfile::tempdir()?;
    let root = dir.path().join("companion-levels.cir");
    let request = Request {
        format: InputFormat::LtspiceDeck,
        input: SourceInput::File(root.clone()),
        libraries: Vec::new(),
        search_paths: Vec::new(),
    };
    let options = Options {
        model_target: ModelTarget::PreparedSolverV1,
        ..Options::default()
    };
    for (level, expected) in [
        (0, Device::Mos1),
        (1, Device::Mos1),
        (2, Device::Mos2),
        (3, Device::Mos3),
        (4, Device::Bsim1),
        (5, Device::Bsim2),
        (6, Device::Mos6),
    ] {
        fs::write(
            &root,
            format!(
                "* companion level\n.model n nmos level=7 tox=10n vth0=.5\n.model other pmos level={level}\nM1 d g 0 0 n L=1u W=10u\nM2 s g 0 0 other L=1u W=10u\n.end\n"
            ),
        )?;
        let bundle = prepare(&request, &options, &Cancellation::default())?;
        let binding = bundle
            .model_bindings
            .iter()
            .find(|binding| binding.kind == ModelBindingKind::Native)
            .context("missing native companion")?;
        let selection = &bundle.model_selections[binding.selection];
        assert_eq!(selection.mapping.device, expected);
        assert_eq!(selection.declared_level, Some(level));
        assert_eq!(bundle.bsim3.occurrences.len(), 1);
    }
    for level in [9, 12, 14, 54] {
        fs::write(
            &root,
            format!(
                "* distinct source family\n.model n nmos level=7\n.model other nmos level={level}\nM1 d g 0 0 n L=1u W=10u\nM2 d g 0 0 other L=1u W=10u\n.end\n"
            ),
        )?;
        let error = prepare(&request, &options, &Cancellation::default())
            .expect_err("unqualified family must not be substituted");
        assert!(
            format!("{error:#}").contains("unqualified LTspice MOS level"),
            "{error:#}"
        );
    }
    Ok(())
}
