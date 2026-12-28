//! Internal scratch files and crash cleanup of named temporary files.
//!
//! Upstream `TempFile` creates its files with `mkstemp` and unlinks them at
//! once on POSIX, so a process killed by a signal (Ctrl-C, SIGTERM, a closed
//! output pipe) or ending through `exit()` leaves nothing behind.
//! [`ScratchFile`] does the same for the port's own spill files: the file is
//! opened read/write, unlinked immediately (unless `--no-unlink`), and read
//! back through the same descriptor with positional reads, so concurrent
//! readers need no independent reopen by name.
//!
//! A few temporary files must stay reachable by name because they are
//! reopened by path-based readers (the copy of a stream input). Those are
//! registered with [`register_named_temp`]; the executable enables
//! [`enable_process_cleanup`], which unlinks every registered file from an
//! `atexit` hook (all `std::process::exit` paths) and from SIGINT, SIGTERM,
//! SIGHUP and SIGPIPE handlers that then re-raise the signal with its
//! default action. Signals whose inherited disposition is not the default
//! (e.g. ignored under `nohup`) are left untouched.

use std::fs::File;
use std::io;
use std::path::{Path, PathBuf};

/// A read/write temporary file which (on POSIX, without `--no-unlink`) has
/// no name any more. Dropping it closes the descriptor; a named file
/// (Windows or `--no-unlink`) is removed on drop, i.e. once its contents have
/// been read back, as upstream's `InputFile::close_and_delete` removes its
/// named temporary files (round 13: `--no-unlink` used to leave them all).
/// A killed run leaves them, as upstream.
pub struct ScratchFile {
    file: File,
    path: PathBuf,
    unlinked: bool,
}

impl ScratchFile {
    /// Create a scratch file in `dir` (upstream `TempFile` naming).
    pub fn create(dir: impl AsRef<Path>, no_unlink: bool) -> io::Result<Self> {
        let dir = dir.as_ref();
        #[cfg(unix)]
        {
            let mut data =
                super::TempFileData::init_in(true, dir, no_unlink).map_err(io::Error::other)?;
            let file = data.take_file().map_err(io::Error::other)?;
            Ok(Self {
                file,
                path: data.name.clone(),
                unlinked: data.unlinked,
            })
        }
        #[cfg(not(unix))]
        {
            let data =
                super::TempFileData::init_in(true, dir, no_unlink).map_err(io::Error::other)?;
            let path = data.name.clone();
            drop(data);
            let file = std::fs::OpenOptions::new()
                .read(true)
                .write(true)
                .create(true)
                .truncate(true)
                .open(super::source_c_path(&path).as_ref())
                .map_err(|error| super::FileOpenError::into_io(&path, error))?;
            Ok(Self {
                file,
                path,
                unlinked: false,
            })
        }
    }

    pub fn file(&self) -> &File {
        &self.file
    }

    pub fn file_mut(&mut self) -> &mut File {
        &mut self.file
    }

    /// The name the file was created under (for diagnostics; it may no
    /// longer exist).
    pub fn path(&self) -> &Path {
        &self.path
    }

    /// Whether the name was removed at creation.
    pub fn unlinked(&self) -> bool {
        self.unlinked
    }

    /// A positional reader starting at `offset`; it does not move (or
    /// depend on) the descriptor's file offset.
    pub fn reader_at(&self, offset: u64) -> PositionalReader<'_> {
        PositionalReader::new(&self.file, offset)
    }
}

impl Drop for ScratchFile {
    fn drop(&mut self) {
        if !self.unlinked {
            let _ = std::fs::remove_file(super::source_c_path(&self.path).as_ref());
        }
    }
}

/// Read up to `buf.len()` bytes at `offset` without using the file offset.
pub fn read_at(file: &File, buf: &mut [u8], offset: u64) -> io::Result<usize> {
    #[cfg(unix)]
    {
        std::os::unix::fs::FileExt::read_at(file, buf, offset)
    }
    #[cfg(windows)]
    {
        std::os::windows::fs::FileExt::seek_read(file, buf, offset)
    }
    #[cfg(not(any(unix, windows)))]
    {
        use std::io::{Read, Seek, SeekFrom};
        let mut file = file;
        file.seek(SeekFrom::Start(offset))?;
        file.read(buf)
    }
}

/// Fill `buf` from `offset` (positional `read_exact`).
pub fn read_exact_at(file: &File, mut buf: &mut [u8], mut offset: u64) -> io::Result<()> {
    while !buf.is_empty() {
        match read_at(file, buf, offset) {
            Ok(0) => {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "failed to fill whole buffer",
                ))
            }
            Ok(n) => {
                buf = &mut buf[n..];
                offset += n as u64;
            }
            Err(error) if error.kind() == io::ErrorKind::Interrupted => {}
            Err(error) => return Err(error),
        }
    }
    Ok(())
}

/// `Read` over a shared descriptor with a private cursor.
pub struct PositionalReader<'a> {
    file: &'a File,
    offset: u64,
}

impl<'a> PositionalReader<'a> {
    pub fn new(file: &'a File, offset: u64) -> Self {
        Self { file, offset }
    }
}

impl io::Read for PositionalReader<'_> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = read_at(self.file, buf, self.offset)?;
        self.offset += n as u64;
        Ok(n)
    }
}

/// Registration of a named temporary file for crash cleanup; dropping it
/// deregisters the path (the owner removes the file itself).
pub struct NamedTempRegistration {
    #[cfg(unix)]
    slot: Option<usize>,
}

/// Register `path` so that it is unlinked if the process ends through
/// `exit()` or a terminating signal before its owner removes it.
pub fn register_named_temp(path: &Path) -> NamedTempRegistration {
    #[cfg(unix)]
    {
        NamedTempRegistration {
            slot: cleanup::register(path),
        }
    }
    #[cfg(not(unix))]
    {
        let _ = path;
        NamedTempRegistration {}
    }
}

impl Drop for NamedTempRegistration {
    fn drop(&mut self) {
        #[cfg(unix)]
        if let Some(slot) = self.slot {
            cleanup::unregister(slot);
        }
    }
}

/// Enable crash cleanup of registered named temporary files for this
/// process. Executable only: `install` (the binary's `source_signals`
/// module, which owns the process signal policy and the C-ABI handlers)
/// is called once, the first time a file is registered; its `atexit` and
/// signal handlers call [`unlink_registered_temporaries`].
pub fn enable_process_cleanup(install: fn()) {
    #[cfg(unix)]
    {
        let _ = cleanup::INSTALLER.set(install);
    }
    #[cfg(not(unix))]
    let _ = install;
}

/// Unlink every registered named temporary file. Async-signal-safe (atomic
/// loads and unlink(2) only), for use from `atexit` and signal handlers.
pub fn unlink_registered_temporaries() {
    #[cfg(unix)]
    cleanup::unlink_registered();
}

#[cfg(unix)]
mod cleanup {
    use std::ffi::CString;
    use std::path::Path;
    use std::ptr::null_mut;
    use std::sync::atomic::{AtomicPtr, Ordering};
    use std::sync::{Once, OnceLock};

    const SLOTS: usize = 64;
    pub(super) static INSTALLER: OnceLock<fn()> = OnceLock::new();
    static PATHS: [AtomicPtr<libc::c_char>; SLOTS] = [const { AtomicPtr::new(null_mut()) }; SLOTS];
    static INSTALL: Once = Once::new();

    pub(super) fn register(path: &Path) -> Option<usize> {
        use std::os::unix::ffi::OsStrExt;
        let install = *INSTALLER.get()?;
        INSTALL.call_once(install);
        let absolute = std::path::absolute(path).ok()?;
        let c_path = CString::new(
            crate::util::io::source_c_path(&absolute)
                .as_os_str()
                .as_bytes(),
        )
        .ok()?;
        // Registered strings are never freed: a signal handler may be
        // reading one while its owner deregisters it.
        let raw = c_path.into_raw();
        for (index, slot) in PATHS.iter().enumerate() {
            if slot
                .compare_exchange(null_mut(), raw, Ordering::AcqRel, Ordering::Acquire)
                .is_ok()
            {
                return Some(index);
            }
        }
        None
    }

    pub(super) fn unregister(slot: usize) {
        PATHS[slot].store(null_mut(), Ordering::Release);
    }

    /// Async-signal-safe: atomic loads and unlink(2) only.
    pub(super) fn unlink_registered() {
        for slot in &PATHS {
            let path = slot.load(Ordering::Acquire);
            if !path.is_null() {
                // SAFETY: registered pointers come from CString::into_raw and
                // are never freed.
                unsafe { libc::unlink(path) };
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::{Read, Write};

    #[test]
    fn scratch_file_is_unlinked_and_readable_through_its_descriptor() {
        let dir = std::env::temp_dir().join(format!(
            "diamond-scratch-{}-{}",
            std::process::id(),
            crate::util::test_path_component()
        ));
        std::fs::create_dir_all(&dir).unwrap();
        let mut scratch = ScratchFile::create(&dir, false).unwrap();
        scratch.file_mut().write_all(b"hello world").unwrap();
        #[cfg(unix)]
        {
            assert!(scratch.unlinked());
            assert!(!scratch.path().exists());
            assert_eq!(std::fs::read_dir(&dir).unwrap().count(), 0);
        }
        let mut text = String::new();
        scratch.reader_at(6).read_to_string(&mut text).unwrap();
        assert_eq!(text, "world");
        let mut five = [0u8; 5];
        read_exact_at(scratch.file(), &mut five, 0).unwrap();
        assert_eq!(&five, b"hello");
        drop(scratch);
        let kept = ScratchFile::create(&dir, true).unwrap();
        assert!(!kept.unlinked());
        assert!(kept.path().exists());
        let path = kept.path().to_path_buf();
        drop(kept);
        // Round 13: the named file is removed once dropped (read back), as
        // upstream's close_and_delete does.
        assert!(!path.exists());
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
