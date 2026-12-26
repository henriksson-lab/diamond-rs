//! Panic containment helpers.
//!
//! Some translated library code (notably the ALP statistics port) signals
//! failure the way the C++ source threw exceptions: by panicking. Callers
//! that must turn such failures into ordinary errors use [`catch_silent`],
//! which suppresses the default panic message while the closure runs.
//!
//! The executable additionally installs [`install_process_hook`], so that a
//! panic escaping on any thread (a bug, never an intended control path)
//! terminates the process with a normal `Error:` diagnostic and exit code 1
//! instead of leaving other threads blocked on a result that never arrives.

use std::cell::Cell;
use std::sync::Once;

thread_local! {
    static SILENT_DEPTH: Cell<u32> = const { Cell::new(0) };
}

static HOOK_WRAPPED: Once = Once::new();
static PROCESS_EXIT: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

fn ensure_hook() {
    HOOK_WRAPPED.call_once(|| {
        let previous = std::panic::take_hook();
        std::panic::set_hook(Box::new(move |info| {
            if SILENT_DEPTH.with(Cell::get) > 0 {
                return;
            }
            if PROCESS_EXIT.load(std::sync::atomic::Ordering::Relaxed) {
                let message = payload_message(info.payload());
                crate::util::log_stream::flush_tied_stdout();
                if std::env::var_os("RUST_BACKTRACE").is_some() {
                    previous(info);
                }
                crate::util::log_stream::write_source_error_line(format_args!(
                    "Error: {message}"
                ));
                std::process::exit(1);
            }
            previous(info);
        }));
    });
}

/// Extract the human-readable message from a panic payload.
pub fn payload_message(payload: &(dyn std::any::Any + Send)) -> String {
    if let Some(s) = payload.downcast_ref::<&str>() {
        (*s).to_string()
    } else if let Some(s) = payload.downcast_ref::<String>() {
        s.clone()
    } else {
        "internal error".to_string()
    }
}

/// Run `f`, converting a panic into `Err(message)` without printing the
/// default panic report.
pub fn catch_silent<T>(f: impl FnOnce() -> T) -> Result<T, String> {
    ensure_hook();
    SILENT_DEPTH.with(|d| d.set(d.get() + 1));
    let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(f));
    SILENT_DEPTH.with(|d| d.set(d.get() - 1));
    result.map_err(|payload| payload_message(payload.as_ref()))
}

/// Executable-only policy: an uncaught panic on any thread prints
/// `Error: <message>` and exits with status 1.
pub fn install_process_hook() {
    PROCESS_EXIT.store(true, std::sync::atomic::Ordering::Relaxed);
    ensure_hook();
}
