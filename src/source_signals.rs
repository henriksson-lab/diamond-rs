//! Preserve the executable's inherited SIGPIPE disposition across Rust's
//! runtime initialization. Source's C++ main leaves that disposition intact.
//! The same loader initializer records whether FD 1 was closed at start
//! (IO-3), which the runtime's descriptor sanitizing would otherwise hide.
//!
//! This module belongs only to the binary; linking the library installs no
//! initializer and changes no host-process signal policy.

use std::mem::MaybeUninit;
use std::sync::atomic::{AtomicBool, Ordering};

static mut INHERITED_SIGPIPE: MaybeUninit<libc::sigaction> = MaybeUninit::uninit();
static CAPTURED: AtomicBool = AtomicBool::new(false);

static STDOUT_CLOSED: AtomicBool = AtomicBool::new(false);

unsafe extern "C" fn capture_sigpipe() {
    // IO-3: Rust's runtime also reopens a closed FD 0/1/2 on /dev/null before
    // main, so record here whether FD 1 was closed at process start
    // (F_GETFD only queries the descriptor flags).
    if unsafe { libc::fcntl(libc::STDOUT_FILENO, libc::F_GETFD) } < 0 {
        STDOUT_CLOSED.store(true, Ordering::Release);
    }
    // Loader initializers run before Rust's runtime sets SIGPIPE to SIG_IGN.
    // Query only: do not install a handler, allocate, or invoke Rust I/O here.
    let mut action: libc::sigaction = unsafe { std::mem::zeroed() };
    if unsafe { libc::sigaction(libc::SIGPIPE, std::ptr::null(), &mut action) } == 0 {
        // The loader is the only writer. Publish the complete action so its
        // mask and flags are retained along with the handler disposition.
        unsafe {
            std::ptr::addr_of_mut!(INHERITED_SIGPIPE)
                .cast::<libc::sigaction>()
                .write(action);
        }
        CAPTURED.store(true, Ordering::Release);
    }
}

// Both supported Unix object formats invoke these C-ABI initializer entries
// before main. #[used] retains the entry through code generation and LTO.
#[used]
#[cfg_attr(
    target_vendor = "apple",
    unsafe(link_section = "__DATA,__mod_init_func")
)]
#[cfg_attr(not(target_vendor = "apple"), unsafe(link_section = ".init_array"))]
static CAPTURE_SIGPIPE: unsafe extern "C" fn() = capture_sigpipe;

/// True if FD 1 was closed when the process started (before Rust's runtime
/// substituted /dev/null for it).
pub(crate) fn stdout_closed_at_start() -> bool {
    STDOUT_CLOSED.load(Ordering::Acquire)
}

pub(crate) fn restore() {
    if CAPTURED.load(Ordering::Acquire) {
        // The initializer completed before main and never mutates this action
        // again. Borrow only its raw pointer; no mutable static reference escapes.
        unsafe {
            libc::sigaction(
                libc::SIGPIPE,
                std::ptr::addr_of!(INHERITED_SIGPIPE).cast::<libc::sigaction>(),
                std::ptr::null_mut(),
            );
        }
    } else {
        // Preserve the normal Source C-runtime default if querying the action
        // was denied during loader initialization.
        unsafe { libc::signal(libc::SIGPIPE, libc::SIG_DFL) };
    }
}

// Crash cleanup of named temporary files (EP-1). Installed lazily by the
// library the first time such a file is registered, and only where the
// inherited disposition is SIG_DFL (an ignored or handled signal keeps
// its policy).
extern "C" fn unlink_temporaries_at_exit() {
    diamond::util::io::scratch_file::unlink_registered_temporaries();
}

extern "C" fn unlink_temporaries_on_signal(signal: libc::c_int) {
    diamond::util::io::scratch_file::unlink_registered_temporaries();
    // SAFETY: signal(2) and raise(3) are async-signal-safe. The signal stays
    // blocked until this handler returns and is then delivered with its
    // default (terminating) action.
    unsafe {
        libc::signal(signal, libc::SIG_DFL);
        libc::raise(signal);
    }
}

pub(crate) fn install_temporary_cleanup() {
    // SAFETY: plain libc registration calls with valid function pointers.
    unsafe {
        libc::atexit(unlink_temporaries_at_exit);
        for signal in [libc::SIGINT, libc::SIGTERM, libc::SIGHUP, libc::SIGPIPE] {
            let mut current: libc::sigaction = std::mem::zeroed();
            if libc::sigaction(signal, std::ptr::null(), &mut current) != 0
                || current.sa_sigaction != libc::SIG_DFL
            {
                continue;
            }
            let mut action: libc::sigaction = std::mem::zeroed();
            action.sa_sigaction =
                unlink_temporaries_on_signal as extern "C" fn(libc::c_int) as usize;
            libc::sigemptyset(&mut action.sa_mask);
            action.sa_flags = libc::SA_RESTART;
            libc::sigaction(signal, &action, std::ptr::null_mut());
        }
    }
}
