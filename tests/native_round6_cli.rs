//! Round 6 audit regressions exercised through the executable.

use std::path::{Path, PathBuf};
use std::process::Command;

fn work_dir(label: &str) -> PathBuf {
    let directory =
        std::env::temp_dir().join(format!("diamond-round6-{label}-{}", std::process::id()));
    std::fs::create_dir_all(&directory).unwrap();
    directory
}

fn search(directory: &Path, query: &Path, target: &Path, extra: &[&str]) -> Vec<u8> {
    let output = Command::new(env!("CARGO_BIN_EXE_diamond"))
        .current_dir(directory)
        .args(["blastp", "-q"])
        .arg(query)
        .arg("-d")
        .arg(target)
        .args(["-p1", "--quiet", "-o", "out.tsv"])
        .args(extra)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{extra:?}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    std::fs::read(directory.join("out.tsv")).unwrap()
}

/// OD-2 (deliberate divergence, UPSTREAM_BUGS.md DIAMOND-B099): `--swipe --iterate` used to
/// align and report every query again in each iteration round, so each hit
/// appeared once per round. Queries aligned in an earlier round are now
/// skipped in the full-matrix path as in the seed path, and the output equals
/// a plain `--swipe` run (up to the order of equal-score rows).
#[test]
fn swipe_iterate_reports_each_hit_once() {
    let directory = work_dir("swipe-iterate");
    let query = directory.join("q.faa");
    let target = directory.join("t.faa");
    let base = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ";
    let mut queries = String::new();
    let mut targets = String::new();
    for i in 0..6 {
        let mut sequence: Vec<u8> = base.bytes().collect();
        sequence[(i * 7) % base.len()] = b"ACDEFGHIKLMNPQRSTVWY"[i % 20];
        let sequence = String::from_utf8(sequence).unwrap();
        queries.push_str(&format!(">q{i}\n{sequence}\n"));
        targets.push_str(&format!(">t{i}\n{sequence}\n"));
    }
    // A query without hits stays unaligned through every round.
    queries.push_str(">none\nWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWW\n");
    std::fs::write(&query, queries).unwrap();
    std::fs::write(&target, targets).unwrap();
    // Rows with equal scores may come out in a different order: the
    // iterated run goes through the join, which breaks score ties
    // differently. Compare the sorted rows.
    let sorted_rows = |bytes: Vec<u8>| {
        let mut rows: Vec<String> = String::from_utf8(bytes)
            .unwrap()
            .lines()
            .map(str::to_owned)
            .collect();
        rows.sort();
        rows
    };
    let swipe = sorted_rows(search(&directory, &query, &target, &["--swipe"]));
    assert_eq!(swipe.len(), 36);
    for iterate in [&["--iterate"][..], &["--iterate", "fast"][..]] {
        let args = [&["--swipe"][..], iterate].concat();
        let rows = sorted_rows(search(&directory, &query, &target, &args));
        assert_eq!(rows, swipe, "{args:?}");
    }
    std::fs::remove_dir_all(directory).unwrap();
}
