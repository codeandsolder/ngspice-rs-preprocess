//! The pinned external simulator must be selected by the actual test child.
use std::{env, error::Error, path::Path, process::Command};

#[test]
#[ignore = "requires the digest-pinned ngspice reference runtime"]
fn child_process_uses_the_pinned_reference() -> Result<(), Box<dyn Error>> {
    let reference = Path::new("/opt/ngspice-47/bin/ngspice");
    let path = env::var_os("PATH").ok_or("missing PATH")?;
    let selected = env::split_paths(&path)
        .map(|dir| dir.join("ngspice"))
        .find(|candidate| candidate.is_file())
        .ok_or("ngspice missing from PATH")?;
    assert_eq!(selected, reference);
    assert_eq!(
        env::var_os("NGSPICE_BIN").as_deref(),
        Some(reference.as_os_str())
    );
    assert_eq!(env::var("SPICE_LIB_DIR")?, "/opt/ngspice-47/share/ngspice");
    assert_eq!(
        env::var("SPICE_SCRIPTS")?,
        "/opt/ngspice-47/share/ngspice/scripts"
    );
    assert_eq!(
        env::var("SPICE_HELP_DIR")?,
        "/opt/ngspice-47/share/ngspice/helpdir"
    );
    let child = Command::new("ngspice").arg("--version").output()?;
    let pinned = Command::new(reference).arg("--version").output()?;
    assert!(child.status.success() && pinned.status.success());
    assert_eq!(child.stdout, pinned.stdout);
    let version = String::from_utf8(child.stdout)?;
    assert!(version.contains("ngspice-47 :") && version.contains("KLU Direct Linear Solver"));
    Ok(())
}
