use super::contract::{SELECTORS, Spec};
use anyhow::Result;
use std::{fs, path::Path};

const MODEL32: &str = " CAPMOD=3 XPART=0.5 RDSW=150 LINT=10N WINT=10N CJ=1M CJSW=2E-10 CJSWG=3E-10 TCJ=.001 TCJSW=.002 TCJSWG=.003 CGSO=3E-10 CGDO=2E-10 NOIMOD=4 KF=1E-25";
const OPTIONS: &str = ".OPTIONS NUMDGT=8 TNOM=27 RELTOL=1E-7 ABSTOL=1E-14 VNTOL=1E-9\n.TEMP 27 77";

struct Model {
    level: u8,
    selector: Option<&'static str>,
    polarity: &'static str,
}

impl Model {
    fn number(&self, magnitude: &str, negative: bool) -> String {
        if (self.polarity == "PMOS") == negative {
            magnitude.to_owned()
        } else {
            format!("-{magnitude}")
        }
    }

    fn label(&self) -> String {
        self.selector
            .map_or_else(|| "default".to_owned(), |value| value.replace('.', "_"))
    }

    fn stem(&self) -> String {
        format!(
            "l{}_{}_{}",
            self.level,
            self.label(),
            self.polarity.to_ascii_lowercase()
        )
    }

    fn card(&self) -> String {
        let version = self
            .selector
            .map_or_else(String::new, |value| format!(" VERSION={value}"));
        format!(
            ".MODEL MOD {} LEVEL={}{version} VTH0={} TOX=8N K1=.5 K2=-.02 MOBMOD=1",
            self.polarity,
            self.level,
            self.number("0.6", false)
        )
    }

    fn spec(
        &self,
        suffix: &str,
        analysis: &str,
        geometry: Option<u8>,
        excited: Option<&str>,
    ) -> Spec {
        Spec {
            file: format!("{}_{suffix}.cir", self.stem()),
            level: self.level,
            selector: self.selector.map(str::to_owned),
            polarity: self.polarity.to_owned(),
            analysis: analysis.to_owned(),
            geometry,
            excited: excited.map(str::to_owned),
        }
    }

    fn admission(&self) -> (Spec, String) {
        let label = self.label();
        let card = self.card();
        let level = self.level;
        let polarity = self.polarity;
        let low = self.number("0.1", false);
        let gate = self.number("0.8", false);
        let bulk = self.number("0.2", true);
        let high = self.number("1.9", false);
        let deck = format!(
            "Selector admission level={level} version={label} {polarity}
VD D 0 {low}
VG G 0 {gate}
VS S 0 0
VB B 0 {bulk}
M1 D G S B MOD L=1U W=5U AD=2P AS=3P PD=7U PS=9U NRD=0 NRS=0
{card}
{OPTIONS}
.DC VG {low} {high} {low}
.PRINT DC I(VD) I(VS) I(VB)
.END
"
        );
        (self.spec("admission", "admission", None, None), deck)
    }

    fn ac(&self, geometry: u8, excited: &str) -> (Spec, String) {
        let stem = self.stem();
        let card = self.card();
        let drain = self.number("0.1", false);
        let gate = self.number("0.8", false);
        let bulk = self.number("0.2", true);
        let (length, width) = if geometry == 0 {
            ("1", "5")
        } else {
            ("0.6", "2")
        };
        let (ed, eg, es, eb) = ("D", "G", "S", "B");
        let (ed, eg, es, eb) = (
            u8::from(excited == ed),
            u8::from(excited == eg),
            u8::from(excited == es),
            u8::from(excited == eb),
        );
        let deck = format!(
            "Complex terminal response {stem} geometry={geometry} excitation={excited}
VD D 0 DC {drain} AC {ed}
VG G 0 DC {gate} AC {eg}
VS S 0 DC 0 AC {es}
VB B 0 DC {bulk} AC {eb}
M1 D G S B MOD L={length}U W={width}U AD=2P AS=3P PD=7U PS=9U NRD=0 NRS=0
{card}{MODEL32}
{OPTIONS}
.AC LIN 3 1MEG 1G
.PRINT AC IR(VD) II(VD) IR(VG) II(VG)
.PRINT AC IR(VS) II(VS) IR(VB) II(VB)
.END
"
        );
        (
            self.spec(
                &format!("g{geometry}_ac{}", excited.to_ascii_lowercase()),
                "ac",
                Some(geometry),
                Some(excited),
            ),
            deck,
        )
    }

    fn transient(&self) -> (Spec, String) {
        let stem = self.stem();
        let card = self.card();
        let d = self.number("0.1", false);
        let low = self.number("0.2", false);
        let high = self.number("1.8", false);
        let b = self.number("0.2", true);
        let deck = format!(
            "Transient terminal response {stem}
VD D 0 {d}
VG G 0 PWL(0 {low} 1N {low} 3N {high} 5N {high})
VS S 0 0
VB B 0 {b}
M1 D G S B MOD L=1U W=5U AD=2P AS=3P PD=7U PS=9U NRD=0 NRS=0
{card}{MODEL32}
{OPTIONS}
.TRAN .1N 5N 0 .025N
.PRINT TRAN I(VD) I(VG) I(VS) I(VB)
.END
"
        );
        (self.spec("transient", "transient", None, None), deck)
    }
}

pub fn witnesses() -> Vec<(Spec, String)> {
    let mut cases = Vec::new();
    for level in [6, 7] {
        for selector in SELECTORS {
            for polarity in ["NMOS", "PMOS"] {
                let model = Model {
                    level,
                    selector,
                    polarity,
                };
                cases.push(model.admission());
                if level == 7 {
                    for geometry in [0, 1] {
                        for excited in ["D", "G", "S", "B"] {
                            cases.push(model.ac(geometry, excited));
                        }
                    }
                    cases.push(model.transient());
                }
            }
        }
    }
    cases
}

pub fn write_json(path: &Path, value: &impl serde::Serialize) -> Result<()> {
    use std::io::Write;
    let mut output = fs::OpenOptions::new()
        .create_new(true)
        .write(true)
        .open(path)?;
    serde_json::to_writer_pretty(&mut output, value)?;
    output.write_all(b"\n")?;
    Ok(())
}

pub fn generate(root: &Path) -> Result<()> {
    fs::create_dir(root)?;
    let dir = root.join("decks");
    fs::create_dir(&dir)?;
    let mut specs = Vec::new();
    for (spec, deck) in witnesses() {
        fs::write(dir.join(&spec.file), deck)?;
        specs.push(spec);
    }
    write_json(&root.join("manifest.json"), &specs)?;
    println!("{} cases, {} decks", specs.len(), specs.len());
    Ok(())
}
