//! Round 21 audit regressions exercised through the executable.
//!
//! Fixtures in `tests/data/round21`:
//! - `s3.faa`/`s3.tsv`: one representative/member pair whose SEG-masked
//!   residues carry the 0x80 bit in a .dmnd built by `makedb`.
//! - `long0.faa`/`long0.tsv`: one 34-member cluster whose 3078-letter
//!   representative needs the 32-bit traceback tier for several members;
//!   `long0_upstream.tsv` is the upstream (arm64) `realign` output.
//! - `tanq.faa`/`tant.faa`: a query/target pair whose only seeds touch
//!   tantan soft-masked letters.
//! - `selfpair.faa`: two sequences sharing a single sensitive-mode seed.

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
            std::env::temp_dir().join(format!("diamond-round21-{label}-{}", std::process::id()));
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
        .join("tests/data/round21")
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

/// OF2-1: realign/recluster/reassign load .dmnd sequences without the 0x80
/// SEG soft-mask bit (upstream `sequence_file.cpp:266-267`), so identities
/// from the statistics kernel equal those of the FASTA input.
#[test]
fn realign_on_dmnd_ignores_stored_seg_mask_bit() {
    let dir = WorkDir::new("of21");
    let tmp = dir.str("");
    let db = dir.str("s3");
    run(&dir, &["makedb", "--in", &data("s3.faa"), "-d", &db]);
    let fields = ["-f", "6", "qseqid", "sseqid", "nident", "mismatch", "pident", "length"];
    let mut outputs = Vec::new();
    for input in [dir.str("s3.dmnd"), data("s3.faa")] {
        let mut args = vec!["realign", "-d", &input, "--clusters"];
        let clusters = data("s3.tsv");
        args.extend([clusters.as_str(), "-p", "1", "-t", &tmp]);
        args.extend(fields);
        outputs.push(run(&dir, &args));
    }
    assert_eq!(outputs[0], stdout_text("qq\ttt\t1017\t77\t93.0\t1094\n"));
    assert_eq!(outputs[0], outputs[1]);
}

/// OF2-2: targets in the 32-bit tier are aligned one at a time in input
/// order (`ScoreTraits<int32_t>::CHANNELS == 1`), so realign rows needing
/// a 32-bit traceback come out in upstream order.
#[test]
fn realign_rows_with_int32_traceback_keep_upstream_order() {
    let dir = WorkDir::new("of22");
    let tmp = dir.str("");
    let (db, clusters) = (data("long0.faa"), data("long0.tsv"));
    let out = run(
        &dir,
        &[
            "realign", "-d", &db, "--clusters", &clusters, "-p", "1", "-t", &tmp, "-f", "6", "qseqid",
            "sseqid", "positive", "score",
        ],
    );
    assert_eq!(out, stdout_text(&std::fs::read_to_string(data("long0_upstream.tsv")).unwrap()));
}

/// OF2-3: the SEED_MASK extension left of soft-masked spans grows with each
/// shape's own length (upstream `enum_seeds` -> `remove_soft_masking(l, ..)`
/// per shape), not with the longest shape from the start. The results match
/// upstream at every chunk count, including its chunked left-most
/// dependence (AUDIT_DECISIONS.md, round 21, OF2-3).
#[test]
fn soft_tantan_seed_mask_extension_per_shape() {
    let dir = WorkDir::new("of23");
    let tmp = dir.str("");
    let (q, t) = (data("tanq.faa"), data("tant.faa"));
    let search = |extra: &[&str]| {
        let mut args = vec![
            "blastp", "-q", &q, "-d", &t, "-t", &tmp, "-f", "6", "qseqid", "sseqid", "bitscore", "-k", "0",
            "--masking", "none", "--soft-masking", "tantan", "--tantan-minMaskProb", "0.01", "-p", "1",
        ];
        args.extend_from_slice(extra);
        run(&dir, &args)
    };
    let hit = stdout_text("f5_m2\tf5_m0\t180\n");
    assert_eq!(search(&["-c", "1"]), hit);
    assert_eq!(search(&["-c", "1", "--shapes", "2"]), hit);
    assert_eq!(search(&["-c", "1", "--sensitive"]), hit);
    assert_eq!(search(&["-c", "2"]), "");
    assert_eq!(search(&["-c", "4"]), "");
    assert_eq!(search(&["-c", "4", "--sensitive"]), "");
}

/// OF2-4: in self-search clustering the ungapped filter scores masked
/// target letters by their residue (upstream SSE4.1/AVX2 `letter_mask`;
/// the upstream NEON kernel scores SEED_MASK-flagged target letters 0 and
/// keeps the two sequences apart, UPSTREAM_BUGS.md DIAMOND-B092, round 21).
#[test]
fn self_cluster_ungapped_filter_masks_target_letters() {
    let dir = WorkDir::new("of24");
    let tmp = dir.str("");
    let input = data("selfpair.faa");
    let out = run(
        &dir,
        &["cluster", "-d", &input, "-p", "1", "-t", &tmp, "--approx-id", "0", "--cluster-steps", "sensitive"],
    );
    assert_eq!(out, stdout_text("f2_m4\tf2_m2\nf2_m4\tf2_m4\n"));
}
