//! Round 15 audit regressions exercised through the executable.
//!
//! Fixture `tests/data/round15/`: the taxonomy audit's d1 set (40 reference
//! proteins, 31 protein and 15 DNA queries, nodes/names), with a taxonmap
//! that maps every reference (`map_full.tsv`) and one that leaves ACC033
//! unmapped (`map_partial.tsv`), plus the regression matrix's `read1.fna` /
//! `rep4.faa` pair. `upstream.*.tsv` were written by upstream 2.1.24:
//! `blastp|blastx -p 1 -b 0.000001 -c 1 -f 6 qseqid sseqid staxids evalue
//! bitscore --taxon-k 1 [-k 3]` on a `.dmnd` built from `map_full.tsv`, and
//! `blastx -q read1.fna -d rep4.faa -p 1 -F 15 --range-culling --top 10`.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

struct WorkDir(PathBuf);

impl WorkDir {
    fn new(label: &str) -> Self {
        let directory =
            std::env::temp_dir().join(format!("diamond-round15-{label}-{}", std::process::id()));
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

fn diamond(directory: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_diamond"))
        .current_dir(directory)
        .args(args)
        .output()
        .unwrap()
}

fn run_ok(directory: &Path, args: &[&str]) -> Output {
    let output = diamond(directory, args);
    assert!(
        output.status.success(),
        "diamond {:?} failed: {}",
        args,
        String::from_utf8_lossy(&output.stderr)
    );
    output
}

fn data(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data").join(name)
}

fn fixture(name: &str) -> String {
    data("round15").join(name).to_str().unwrap().to_string()
}

/// Build `<name>.dmnd` in `dir` from the round-15 references and `map`.
fn makedb(dir: &WorkDir, name: &str, map: &Path, nodes: &Path) -> String {
    let db = dir.join(name);
    run_ok(
        dir.path(),
        &[
            "makedb",
            "--in",
            &fixture("ref.faa"),
            "-d",
            db.to_str().unwrap(),
            "--taxonmap",
            map.to_str().unwrap(),
            "--taxonnodes",
            nodes.to_str().unwrap(),
            "--taxonnames",
            &fixture("names.dmp"),
            "--quiet",
        ],
    );
    format!("{}.dmnd", db.to_str().unwrap())
}

const FIELDS: [&str; 7] = ["-f", "6", "qseqid", "sseqid", "staxids", "evalue", "bitscore"];
const BLOCKED: [&str; 4] = ["-b", "0.000001", "-c", "1"];

/// Run a search and return its output file.
fn search(dir: &WorkDir, out: &str, args: &[&str]) -> String {
    let path = dir.join(out);
    let mut all = args.to_vec();
    all.extend_from_slice(&["-p", "1", "--quiet", "-o", path.to_str().unwrap()]);
    run_ok(dir.path(), &all);
    std::fs::read_to_string(path).unwrap()
}

/// R15-RV-1: `--swipe` never runs seeding (upstream run/double_indexed.cpp
/// :155/:317), so a trailing-0 `--shape-mask` is accepted and has no effect.
#[test]
fn swipe_accepts_trailing_zero_shape_mask() {
    let dir = WorkDir::new("rv1");
    let src = data("reassign/reference.faa");
    let src = src.to_str().unwrap();
    let base = ["blastp", "-q", src, "-d", src, "--swipe"];
    let plain = search(&dir, "plain.tsv", &base);
    for extra in [&[][..], &["--ext", "full"]] {
        let mut args = base.to_vec();
        args.extend_from_slice(&["--shape-mask", "11111111110"]);
        args.extend_from_slice(extra);
        let masked = search(&dir, "masked.tsv", &args);
        assert_eq!(masked.lines().count(), 36, "{extra:?}");
        if extra.is_empty() {
            assert_eq!(masked, plain);
        }
    }
    // Seeded modes keep refusing the mask (round 13/14 decision).
    let output = diamond(
        dir.path(),
        &["blastp", "-q", src, "-d", src, "-p", "1", "--shape-mask", "11111111110"],
    );
    assert!(!output.status.success());
}

/// RM-1: the 3-frame score-only query-range estimate can end before the
/// query start; inserting that reversed interval into the range-culling
/// partition panicked ("range start is greater than range end in
/// BTreeMap"). Upstream's loop skips it and reports one hit.
#[test]
fn range_culling_skips_reversed_score_only_ranges() {
    let dir = WorkDir::new("rm1");
    let expected = std::fs::read_to_string(fixture("upstream.rangecull.tsv")).unwrap();
    let base = [
        "blastx",
        "-q",
        &fixture("read1.fna"),
        "-d",
        &fixture("rep4.faa"),
        "-F",
        "15",
        "--range-culling",
    ];
    for extra in [&["--top", "10"][..], &["--top", "0"], &["--top", "10", "--max-hsps", "0"]] {
        let mut args = base.to_vec();
        args.extend_from_slice(extra);
        assert_eq!(search(&dir, "o.tsv", &args), expected, "{extra:?}");
    }
    let mut args = base[..5].to_vec();
    args.push("--long-reads");
    assert_eq!(search(&dir, "lr.tsv", &args).lines().count(), 1);
}

/// TX-2 (upstream bug, fixed): `--taxon-k` was ignored unless the database
/// was split into several blocks. A single-block run now equals the
/// one-sequence-per-block run, which equals upstream's blocked output.
#[test]
fn taxon_k_applies_to_single_block_runs() {
    let dir = WorkDir::new("tx2");
    let db = makedb(&dir, "full", &data("round15/map_full.tsv"), &data("round15/nodes.dmp"));
    let cases: [(&str, &str, &[&str], &str); 3] = [
        ("blastp", "q.faa", &["--taxon-k", "1"], "upstream.blastp.tk1.tsv"),
        ("blastp", "q.faa", &["--taxon-k", "1", "-k", "3"], "upstream.blastp.tk1.k3.tsv"),
        ("blastx", "q.fna", &["--taxon-k", "1"], "upstream.blastx.tk1.tsv"),
    ];
    for (command, query, extra, expected) in cases {
        let query = fixture(query);
        let mut args = vec![command, "-q", query.as_str(), "-d", db.as_str()];
        args.extend_from_slice(&FIELDS);
        let unculled = search(&dir, "unculled.tsv", &args);
        args.extend_from_slice(extra);
        let single = search(&dir, "single.tsv", &args);
        args.extend_from_slice(&BLOCKED);
        let blocked = search(&dir, "blocked.tsv", &args);
        let expected = std::fs::read_to_string(fixture(expected)).unwrap();
        assert_eq!(blocked, expected, "{command} {extra:?} blocked");
        assert_eq!(single, expected, "{command} {extra:?} single block");
        assert_ne!(single, unculled, "{command} {extra:?}");
    }
}

/// TX-3 (upstream bug, fixed; revised in round 16, R16-RV-2): targets
/// without taxonomy mapping form one group (species 0) capped at k. Upstream
/// dropped every such target except a query's first.
#[test]
fn taxon_k_keeps_unmapped_targets() {
    let dir = WorkDir::new("tx3");
    let db = makedb(&dir, "part", &data("round15/map_partial.tsv"), &data("round15/nodes.dmp"));
    let query = fixture("q.faa");
    let mut base = vec!["blastp", "-q", query.as_str(), "-d", db.as_str()];
    base.extend_from_slice(&FIELDS);
    let unculled = search(&dir, "unculled.tsv", &base);
    let q13 = "q13\tACC033.1\t\t1.86e-26\t84.0\n";
    assert!(unculled.contains(q13));
    let mut results = Vec::new();
    for blocked in [false, true] {
        let mut args = base.clone();
        if blocked {
            args.extend_from_slice(&BLOCKED);
        }
        args.extend_from_slice(&["--taxon-k", "1"]);
        let tk1 = search(&dir, "tk1.tsv", &args);
        for line in tk1.lines() {
            assert!(unculled.lines().any(|l| l == line), "blocked={blocked}: {line}");
        }
        results.push(tk1);
        let n = args.len();
        args[n - 1] = "18446744073709551615";
        assert_eq!(search(&dir, "tkmax.tsv", &args), unculled, "blocked={blocked}");
    }
    assert_eq!(results[0], results[1]);
}

/// TX-1: species are resolved only for targets that are used, so a taxid
/// missing from nodes.dmp, or a lineage deeper than 64 nodes, on a target no
/// query hits (ACC004) no longer fails `--taxon-k` runs.
#[test]
fn taxon_k_ignores_bad_taxonomy_of_unhit_targets() {
    let dir = WorkDir::new("tx1");
    let good = makedb(&dir, "good", &data("round15/map_full.tsv"), &data("round15/nodes.dmp"));
    let map = std::fs::read_to_string(data("round15/map_full.tsv")).unwrap();
    let nodes = std::fs::read_to_string(data("round15/nodes.dmp")).unwrap();
    let remap = |taxid: &str| {
        map.lines()
            .map(|line| {
                if line.starts_with("ACC004\t") {
                    format!("ACC004\tACC004.1\t{taxid}\t0\n")
                } else {
                    format!("{line}\n")
                }
            })
            .collect::<String>()
    };
    std::fs::write(dir.join("stale.tsv"), remap("9999999")).unwrap();
    let stale = makedb(&dir, "stale", &dir.join("stale.tsv"), &data("round15/nodes.dmp"));
    // A 70-node "no rank" chain below the root, ACC004 mapped to its leaf.
    let mut deep_nodes = nodes.clone();
    for i in 0..70u32 {
        let parent = if i == 0 { 1 } else { 900000 + i - 1 };
        deep_nodes.push_str(&format!(
            "{}\t|\t{parent}\t|\tno rank\t|\t\t|\t0\t|\t1\t|\t11\t|\t1\t|\t0\t|\t1\t|\t0\t|\t0\t|\t\t|\n",
            900000 + i
        ));
    }
    std::fs::write(dir.join("deep_nodes.dmp"), deep_nodes).unwrap();
    std::fs::write(dir.join("deep.tsv"), remap("900069")).unwrap();
    let deep = makedb(&dir, "deep", &dir.join("deep.tsv"), &dir.join("deep_nodes.dmp"));
    let protein = fixture("q.faa");
    let dna = fixture("q.fna");
    let cases: [(&str, &str, &[&str]); 5] = [
        ("blastp", protein.as_str(), &[]),
        ("blastp", protein.as_str(), &BLOCKED),
        ("blastp", protein.as_str(), &["--algo", "1"]),
        ("blastx", dna.as_str(), &BLOCKED),
        ("blastx", dna.as_str(), &["-F", "15"]),
    ];
    for (command, query, extra) in cases {
        let run = |db: &str, out: &str| {
            let mut args = vec![command, "-q", query, "-d", db];
            args.extend_from_slice(&FIELDS);
            args.extend_from_slice(&["--taxon-k", "1"]);
            args.extend_from_slice(extra);
            search(&dir, out, &args)
        };
        let expected = run(&good, "good.tsv");
        assert!(!expected.contains("ACC004.1"));
        assert_eq!(run(&stale, "stale.out"), expected, "{command} {extra:?} stale");
        assert_eq!(run(&deep, "deep.out"), expected, "{command} {extra:?} deep");
    }
}
