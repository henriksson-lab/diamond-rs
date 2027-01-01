//! Round 22 audit regressions exercised through the executable.
//!
//! Fixtures in `tests/data/round22`:
//! - `cf1_q.faa`/`cf1_t.faa`/`cf1_pair.faa`: a query with two exact copies of
//!   a domain and a target matching both; their only shared sketch seed
//!   occurs at both copies (the copy extended is a tie-order choice).
//! - `cf2_pair.faa`: two identical sequences ending in a 32-residue poly-R run.

#[path = "support/source_startup.rs"]
mod source_startup;

use source_startup::source_file_stdout_text as stdout_text;
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Output, Stdio};
use std::time::{Duration, Instant};

struct WorkDir(PathBuf);

impl WorkDir {
    fn new(label: &str) -> Self {
        let directory =
            std::env::temp_dir().join(format!("diamond-round22-{label}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&directory);
        std::fs::create_dir_all(&directory).unwrap();
        WorkDir(directory)
    }
    fn path(&self) -> &Path {
        &self.0
    }
    fn str(&self, name: &str) -> String {
        self.0.join(name).to_str().unwrap().to_string()
    }
}

impl Drop for WorkDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn data(name: &str) -> String {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/round22")
        .join(name)
        .to_str()
        .unwrap()
        .to_string()
}

/// Run diamond with a deadline and return its stdout; fails on a non-zero
/// exit status or a hang.
fn run(dir: &WorkDir, args: &[&str]) -> String {
    let mut child: Child = Command::new(env!("CARGO_BIN_EXE_diamond"))
        .current_dir(dir.path())
        .args(args)
        .arg("--quiet")
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let deadline = Instant::now() + Duration::from_secs(120);
    let output: Output = loop {
        if child.try_wait().unwrap().is_some() {
            break child.wait_with_output().unwrap();
        }
        if Instant::now() > deadline {
            let _ = child.kill();
            panic!("diamond {args:?} did not finish (hang)");
        }
        std::thread::sleep(Duration::from_millis(20));
    };
    assert!(
        output.status.success(),
        "diamond {args:?} failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).unwrap()
}

/// CF-1: `--lin-stage1` extends only the first query location of a seed
/// bucket, so the sketch's order of equal-hash kmers picks the repeat copy.
/// Upstream's order is its C++ library's `std::sort` tie order (libc++ lists
/// the second copy first: 88-135, 86.3 bits). The port does not emulate it
/// (round 23 policy): ties keep sequence order, so the first copy is
/// extended, at every thread count.
#[test]
fn lin_stage1_sketch_tie_order_keeps_sequence_order() {
    let dir = WorkDir::new("cf1");
    let tmp = dir.str("");
    let (q, t) = (data("cf1_q.faa"), data("cf1_t.faa"));
    let pair = data("cf1_pair.faa");
    for threads in ["1", "2"] {
        let out = run(
            &dir,
            &[
                "blastp", "-q", &q, "-d", &t, "-t", &tmp, "--faster", "--lin-stage1", "-k", "0",
                "--ext", "banded-fast", "-p", threads, "-f", "6", "qseqid", "sseqid", "qstart",
                "qend", "sstart", "send", "bitscore",
            ],
        );
        assert_eq!(out, stdout_text("f1_m25\tf1_m18\t10\t70\t1\t61\t107\n"));
        let out = run(
            &dir,
            &[
                "cluster", "-d", &pair, "-t", &tmp, "--linclust-banded-ext", "--cluster-steps",
                "faster_lin", "-p", threads,
            ],
        );
        assert_eq!(out, stdout_text("f1_m25\tf1_m18\nf1_m25\tf1_m25\n"));
    }
}

/// CF-2 (deliberate divergence, UPSTREAM_BUGS.md DIAMOND-B152, round 22): in a clustering
/// self-search `--masking seg` keeps its hard mask; upstream restores the
/// pre-SEG letters of tantan soft-masked spans and clusters the pair.
#[test]
fn cluster_masking_seg_keeps_hard_mask_in_self_search() {
    let dir = WorkDir::new("cf2");
    let tmp = dir.str("");
    let pair = data("cf2_pair.faa");
    let out = run(&dir, &["cluster", "-d", &pair, "-t", &tmp, "--masking", "seg", "-p", "1"]);
    assert_eq!(out, stdout_text("f1_m12\tf1_m12\nf1_m12_dup\tf1_m12_dup\n"));
}
