//! Round 14 audit regressions exercised through the executable.

#[path = "support/source_startup.rs"]
mod source_startup;

use source_startup::source_file_stdout_text as stdout_text;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

struct WorkDir(PathBuf);

impl WorkDir {
    fn new(label: &str) -> Self {
        let directory =
            std::env::temp_dir().join(format!("diamond-round14-{label}-{}", std::process::id()));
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

const SEQ: &str = "FHPCQVVWQTHDQWQDDDVMCWERWCKWPCICCELQFVEWLSFEVWHNEDTWFTSSVWHFRNLIGDVDWFESSRLYCEHQHPQSQNDYWMMHSWRDVKSICLWNLPNARNGYESCHYLFIPNDFRPVKFVVKQNRIFDGFKIASWSKMAAQCNTWAQTYCRVHPPPESPCHPHRGEVYEEWEWYDSNYKDHYAFKNQNSEEMSSSKEFVFDSGIAHANFVAKLVK";

/// R14-RV-1: a `--shape-mask` ending in '0' is refused only where stage 2
/// runs the left-most filter (upstream search/stage2.h:98). Minimizer and
/// sketch modes (`--faster`, `--sketch-size`) and linearized stage 1
/// (`--linsearch`, `--lin-stage1`, `--lin-combo`) skip that filter and work
/// with such masks in upstream; an `--iterate` schedule is refused when any
/// of its rounds runs the filter.
#[test]
fn trailing_zero_shape_mask_refused_only_with_left_most_filter() {
    let dir = WorkDir::new("rv1");
    std::fs::write(dir.join("q.faa"), format!(">q\n{SEQ}\n")).unwrap();
    std::fs::write(dir.join("r.faa"), format!(">r\n{SEQ}\n")).unwrap();
    let base = ["blastp", "-q", "q.faa", "-d", "r.faa", "-p", "1", "--quiet", "--shape-mask"];
    for extra in [
        &["1110110", "--faster"][..],
        &["1110110", "--sketch-size", "20"],
        &["11111111110", "--linsearch"],
        &["11111111110", "--lin-stage1"],
        &["11111111110", "--lin-combo"],
    ] {
        let mut args = base.to_vec();
        args.extend_from_slice(extra);
        let out = run_ok(dir.path(), &args);
        assert!(
            String::from_utf8_lossy(&out.stdout).starts_with("q\tr\t100"),
            "{extra:?}: {}",
            String::from_utf8_lossy(&out.stdout)
        );
    }
    for extra in [
        &["11111111110"][..],
        &["1110110", "--fast"],
        &["11111111110", "--algo", "1"],
        &["11111111110", "--iterate"],
        &["11111111110", "--iterate", "faster_lin"],
    ] {
        let mut args = base.to_vec();
        args.extend_from_slice(extra);
        let output = diamond(dir.path(), &args);
        assert!(!output.status.success(), "{extra:?}");
        assert!(
            String::from_utf8_lossy(&output.stderr).contains(&format!(
                "Invalid shape mask '{}': the last position must be 1.",
                extra[0]
            )),
            "{extra:?}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
    }
}

/// R14-RV-2: realign on FASTA keeps the raw titles, as upstream does (its
/// FASTA path neither cleans nor warns, and an empty accession is a valid
/// key). Before, the round-13 cleanup turned "> b dup" into a second "b"
/// ("Accession is not unique") and printed a leading-space title's second
/// word. Expected rows from upstream 2.1.24.
#[test]
fn realign_fasta_keeps_raw_titles() {
    let dir = WorkDir::new("rv2");
    let source = std::fs::read_to_string(data("reassign/reference.faa")).unwrap();
    // reference.faa with its first title ("a full title") replaced.
    let with_title = |title: &str| {
        let rest = &source[source.find('\n').unwrap()..];
        format!(">{title}{rest}")
    };
    std::fs::write(dir.join("dup.faa"), with_title(" b dup")).unwrap();
    std::fs::write(dir.join("space.faa"), with_title(" x")).unwrap();
    std::fs::write(
        dir.join("cl.tsv"),
        "b\tb\nb\tmember_base\nb\tmember_a\nb\tfragment\nb\tduplicate_member\n",
    )
    .unwrap();
    std::fs::write(
        dir.join("cl_empty.tsv"),
        "b\tb\nb\t\nb\tmember_base\nb\tmember_a\nb\tfragment\nb\tduplicate_member\n",
    )
    .unwrap();
    let common = "b\tfragment\t92.7\t46\t205\t1\t160\t1.78e-111\t306\n\
                  b\tmember_base\t100\t36\t215\t1\t180\t2.16e-151\t408\n\
                  b\tduplicate_member\t100\t36\t215\t1\t180\t2.16e-151\t408\n";
    let tail = "b\tmember_a\t93.6\t37\t215\t2\t180\t7.40e-127\t346\n\
                b\tb\t100\t1\t250\t1\t250\t1.10e-208\t556\n";
    for (db, clusters, expected) in [
        ("dup.faa", "cl.tsv", format!("{common}{tail}")),
        (
            "space.faa",
            "cl_empty.tsv",
            format!("{common}b\t\t92.9\t37\t215\t2\t180\t8.62e-126\t343\n{tail}"),
        ),
    ] {
        let out = run_ok(
            dir.path(),
            &["realign", "-d", db, "--clusters", clusters, "-p", "1", "-o", "out.tsv"],
        );
        assert!(
            !String::from_utf8_lossy(&out.stderr).contains("Leading spaces"),
            "{db}: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        assert_eq!(std::fs::read_to_string(dir.join("out.tsv")).unwrap(), expected, "{db}");
    }
}

/// Deterministic protein families: 40 random targets and, for each, a query
/// with about 15% substitutions.
fn families() -> (String, String) {
    const AA: &[u8] = b"ACDEFGHIKLMNPQRSTVWY";
    let mut x: u64 = 14;
    let mut next = |n: u64| {
        x = x
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (x >> 33) % n
    };
    let (mut db, mut queries) = (String::new(), String::new());
    for f in 0..40 {
        let n = 120 + next(200);
        let target: Vec<u8> = (0..n).map(|_| AA[next(20) as usize]).collect();
        let mut query = target.clone();
        for letter in query.iter_mut() {
            if next(100) < 15 {
                *letter = AA[next(20) as usize];
            }
        }
        db.push_str(&format!(">t{f}\n{}\n", String::from_utf8(target).unwrap()));
        queries.push_str(&format!(">q{f}\n{}\n", String::from_utf8(query).unwrap()));
    }
    (db, queries)
}

/// IR-1: with `--target-indexed`, the query seed array is built by the
/// one-pass builder, which stored block id 0 for every seed (as upstream's
/// seed_array.cpp:206-216 does). Modes that keep query ids (`-g`,
/// `--lin-combo`) then panicked (upstream: silently wrong output). Now the
/// output equals the search without `--target-indexed`.
#[test]
fn target_indexed_global_ranking_and_lin_combo_match_plain_search() {
    let dir = WorkDir::new("ir1");
    let (db, queries) = families();
    std::fs::write(dir.join("db.faa"), db).unwrap();
    std::fs::write(dir.join("q.faa"), queries).unwrap();
    run_ok(dir.path(), &["makedb", "--in", "db.faa", "-d", "db", "--quiet"]);
    run_ok(dir.path(), &["makeidx", "-d", "db", "-p", "1", "--quiet"]);
    for mode in [&["-g", "10"][..], &["--lin-combo"], &["-g", "1", "-k", "1"]] {
        for threads in ["1", "2"] {
            let mut plain = vec!["blastp", "-q", "q.faa", "-d", "db", "-c1", "--quiet", "-p", threads];
            plain.extend_from_slice(mode);
            let expected = run_ok(dir.path(), &plain).stdout;
            assert_eq!(expected.iter().filter(|&&b| b == b'\n').count(), 40, "{mode:?}");
            let mut indexed = plain.clone();
            indexed.push("--target-indexed");
            let actual = run_ok(dir.path(), &indexed).stdout;
            assert_eq!(
                String::from_utf8_lossy(&actual),
                String::from_utf8_lossy(&expected),
                "{mode:?} -p {threads}"
            );
        }
    }
}

/// IR-3 follow-up: the length of a blastx `-F` HSP with frameshifts was 2
/// larger (and pident lower) in blocked, iterated and DAA-view output than
/// in a single-block run, because upstream's HspContext::parse counts
/// frameshift ops as columns while its traceback does not. Every path now
/// reports the traceback's length. Single-block row from upstream 2.1.24.
#[test]
fn frameshift_hsp_length_is_the_same_in_blocked_and_view_output() {
    let dir = WorkDir::new("fs");
    let read = data("round14/frameshift-read.fna");
    let targets = data("round14/frameshift-targets.faa");
    let (read, targets) = (read.to_str().unwrap(), targets.to_str().unwrap());
    let fields = [
        "-f", "6", "qseqid", "sseqid", "pident", "length", "mismatch", "gapopen", "qstart",
        "qend", "sstart", "send", "evalue", "bitscore",
    ];
    let base = ["blastx", "-q", read, "-d", targets, "-p", "1", "--quiet", "-F", "15"];
    let expected =
        stdout_text("read19_q9_0\tf9_m5\t43.4\t809\t431\t16\t2376\t7\t9\t809\t1.24e-130\t398\n");
    let mut single = base.to_vec();
    single.extend_from_slice(&fields);
    assert_eq!(String::from_utf8_lossy(&run_ok(dir.path(), &single).stdout), expected);
    let mut blocked = single.clone();
    blocked.extend_from_slice(&["-b", "0.0000001"]);
    assert_eq!(String::from_utf8_lossy(&run_ok(dir.path(), &blocked).stdout), expected);
    let mut daa = base.to_vec();
    daa.extend_from_slice(&["-f", "100", "-o", "out.daa"]);
    run_ok(dir.path(), &daa);
    let mut view = vec!["view", "-a", "out.daa", "--quiet"];
    view.extend_from_slice(&fields);
    assert_eq!(String::from_utf8_lossy(&run_ok(dir.path(), &view).stdout), expected);
}
