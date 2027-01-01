//! Round 18 audit regressions exercised through the executable.
//!
//! Fixtures in `tests/data/round18/`:
//! - `db.faa`: 20 proteins.
//! - `q.faa`: `rnd_a`, `hom3`, `rnd_b`, `hom7`, `rnd_c`; the `hom*` queries
//!   are copies of database proteins, the `rnd_*` queries random 28-32-mers
//!   without any seed hit (first, middle and last query).
//! - `reads.fna`: `rndread_a`, the round-17 `r6` read (which hits
//!   `tests/data/round17/r6_targets.faa`) and `rndread_b`; the random reads
//!   have no seed hit.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

struct WorkDir(PathBuf);

impl WorkDir {
    fn new(label: &str) -> Self {
        let directory =
            std::env::temp_dir().join(format!("diamond-round18-{label}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&directory);
        std::fs::create_dir_all(&directory).unwrap();
        WorkDir(directory)
    }
    fn path(&self) -> &Path {
        &self.0
    }
    fn join(&self, name: &str) -> PathBuf {
        self.0.join(name)
    }
}

impl Drop for WorkDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn run_ok(directory: &Path, args: &[&str]) -> Output {
    let output = Command::new(env!("CARGO_BIN_EXE_diamond"))
        .current_dir(directory)
        .args(args)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "diamond {:?} failed: {}",
        args,
        String::from_utf8_lossy(&output.stderr)
    );
    output
}

fn data(dir: &str, name: &str) -> String {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data")
        .join(dir)
        .join(name)
        .to_str()
        .unwrap()
        .to_string()
}

/// Run `args` with `--quiet -o <out>` and return the output, without the
/// SAM `@PG` line (it holds the command line).
fn search(dir: &WorkDir, out: &str, args: &[&str]) -> String {
    let path = dir.join(out);
    let mut all = args.to_vec();
    all.extend_from_slice(&["--quiet", "-o", path.to_str().unwrap()]);
    run_ok(dir.path(), &all);
    std::fs::read_to_string(path)
        .unwrap()
        .lines()
        .filter(|line| !line.starts_with("@PG"))
        .map(|line| format!("{line}\n"))
        .collect()
}

const FORMATS: &[&[&str]] = &[
    &["-f", "6", "qseqid", "sseqid", "evalue", "--unal", "1"],
    &["-f", "6", "qseqid", "sseqid", "evalue"],
    &["-f", "6", "qseqid", "sseqid", "--unal", "0"],
    &["-f", "0"],
    &["-f", "0", "--unal", "0"],
    &["-f", "5"],
    &["-f", "101"],
    &["-f", "103", "--unal", "1"],
];

/// Asserts that every format gives the same output in a single-block run
/// (at `-p 1` and `-p 2`) as in a blocked run, and returns the single-block
/// `-f 6 --unal 1` output.
fn args(owned: &[String]) -> Vec<&str> {
    owned.iter().map(String::as_str).collect()
}

fn single_block_matches_blocked(dir: &WorkDir, base: &[&str]) -> String {
    let tmp = dir.join("tmp");
    std::fs::create_dir_all(&tmp).unwrap();
    let tmp = tmp.to_str().unwrap().to_string();
    let mut unal = String::new();
    for format in FORMATS {
        let with = |extra: &[&str]| {
            let mut all = base.to_vec();
            all.extend_from_slice(format);
            all.extend_from_slice(&["-t", &tmp]);
            all.extend_from_slice(extra);
            all.into_iter().map(str::to_string).collect::<Vec<_>>()
        };
        let blocked = search(dir, "blocked", &args(&with(&["-p", "1", "-b", "0.000002", "-c", "1"])));
        for threads in ["1", "2"] {
            let single = search(dir, "single", &args(&with(&["-p", threads])));
            assert_eq!(single, blocked, "{base:?} {format:?} -p {threads}");
            if *format == FORMATS[0] {
                unal = single;
            }
        }
    }
    unal
}

/// D18-1 (UPSTREAM_BUGS.md DIAMOND-B139, "Single-block runs drop the unaligned records of
/// queries without seed hits"): queries with no seed hit at all (first,
/// middle and last query) get their unaligned records in single-block runs,
/// as in blocked runs.
#[test]
fn blastp_queries_without_seed_hits_are_reported_unaligned_in_single_block_runs() {
    let dir = WorkDir::new("blastp");
    let (q, d) = (data("round18", "q.faa"), data("round18", "db.faa"));
    let unal = single_block_matches_blocked(&dir, &["blastp", "-q", &q, "-d", &d, "-k", "1"]);
    let ids: Vec<&str> = unal.lines().map(|line| line.split('\t').next().unwrap()).collect();
    assert_eq!(ids, ["rnd_a", "hom3", "rnd_b", "hom7", "rnd_c"], "{unal}");
    for line in unal.lines().filter(|line| line.starts_with("rnd")) {
        assert!(line.ends_with("\t*\t-1"), "{line}");
    }
    // `--swipe` reports every query too.
    let swipe = search(
        &dir,
        "swipe",
        &["blastp", "-q", &q, "-d", &d, "-k", "1", "--swipe", "-p", "1", "--unal", "1", "-f", "6", "qseqid", "sseqid", "evalue"],
    );
    assert_eq!(swipe.lines().count(), 5, "{swipe}");
}

#[test]
fn blastx_queries_without_seed_hits_are_reported_unaligned_in_single_block_runs() {
    let dir = WorkDir::new("blastx");
    let (q, d) = (data("round18", "reads.fna"), data("round17", "r6_targets.faa"));
    for frameshift in [None, Some("15")] {
        let mut base = vec!["blastx", "-q", &q, "-d", &d, "-k", "1"];
        if let Some(penalty) = frameshift {
            base.extend_from_slice(&["-F", penalty]);
        }
        let unal = single_block_matches_blocked(&dir, &base);
        let ids: Vec<&str> = unal.lines().map(|line| line.split('\t').next().unwrap()).collect();
        assert_eq!(ids, ["rndread_a", "r6_p217", "rndread_b"], "-F {frameshift:?}: {unal}");
    }
}

/// DAA output stores no record for a query without hits, single-block or
/// blocked (unchanged by D18-1).
#[test]
fn daa_has_no_records_for_queries_without_seed_hits() {
    let dir = WorkDir::new("daa");
    let (q, d) = (data("round18", "q.faa"), data("round18", "db.faa"));
    let daa = dir.join("out.daa");
    let daa = daa.to_str().unwrap();
    run_ok(dir.path(), &["blastp", "-q", &q, "-d", &d, "-k", "1", "-p", "1", "--quiet", "-f", "100", "-o", daa]);
    let view = search(&dir, "view", &["view", "-a", daa, "-f", "6", "qseqid", "sseqid"]);
    let ids: Vec<&str> = view.lines().map(|line| line.split('\t').next().unwrap()).collect();
    assert_eq!(ids, ["hom3", "hom7"], "{view}");
}
