//! What Leaf doesn't pass on. Leaf starts an extension in its install folder
//! with no HOME and no terminal size, so relative paths, `~` and the width of
//! the view are worked out here from the parent process and its terminal.

use std::ffi::CStr;
use std::os::fd::AsRawFd;
use std::path::{Path, PathBuf};

/// The columns Leaf's border, padding and margin take on each row.
const CHROME: usize = 6;

/// The folder the person ran `leaf` in.
#[cfg(target_os = "macos")]
pub fn directory() -> Option<PathBuf> {
    use std::os::unix::ffi::OsStrExt;
    let mut info: libc::proc_vnodepathinfo = unsafe { std::mem::zeroed() };
    let size = size_of::<libc::proc_vnodepathinfo>() as libc::c_int;
    let read = unsafe {
        libc::proc_pidinfo(
            libc::getppid(),
            libc::PROC_PIDVNODEPATHINFO,
            0,
            (&raw mut info).cast(),
            size,
        )
    };
    if read != size {
        return None;
    }
    // The kernel ends the path with a NUL inside the buffer.
    let path = unsafe { CStr::from_ptr((&raw const info.pvi_cdir.vip_path).cast()) };
    let path = PathBuf::from(std::ffi::OsStr::from_bytes(path.to_bytes()));
    path.is_absolute().then_some(path)
}

#[cfg(not(target_os = "macos"))]
pub fn directory() -> Option<PathBuf> {
    std::fs::read_link(format!("/proc/{}/cwd", unsafe { libc::getppid() })).ok()
}

fn home() -> Option<PathBuf> {
    use std::os::unix::ffi::OsStrExt;
    let entry = unsafe { libc::getpwuid(libc::getuid()) };
    if entry.is_null() {
        return None;
    }
    let dir = unsafe { CStr::from_ptr((*entry).pw_dir) };
    Some(PathBuf::from(std::ffi::OsStr::from_bytes(dir.to_bytes())))
}

/// Resolves a path as the person's shell would have.
pub fn resolve(path: &str) -> Result<PathBuf, String> {
    if path == "~" || path.starts_with("~/") {
        let home = home().ok_or("Can't find your home folder. Use a full path.")?;
        return Ok(home.join(path[1..].trim_start_matches('/')));
    }
    if Path::new(path).is_absolute() {
        return Ok(path.into());
    }
    directory()
        .map(|dir| dir.join(path))
        .ok_or_else(|| format!("Can't tell which folder {path} is in. Use a full path."))
}

/// The text columns Leaf has for the view, when there is a terminal.
pub fn width() -> Option<usize> {
    let tty = std::fs::File::open("/dev/tty").ok()?;
    let mut size: libc::winsize = unsafe { std::mem::zeroed() };
    let result = unsafe { libc::ioctl(tty.as_raw_fd(), libc::TIOCGWINSZ, &raw mut size) };
    (result == 0 && size.ws_col > 0).then(|| (size.ws_col as usize).saturating_sub(CHROME).max(30))
}
