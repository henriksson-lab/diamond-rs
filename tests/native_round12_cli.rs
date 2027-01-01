//! Round 12 audit regressions exercised through the executable.

#[path = "support/source_startup.rs"]
mod source_startup;

use source_startup::{source_console_text, source_file_stdout_text as stdout_text};
use std::fs::{File, OpenOptions};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};

struct WorkDir(PathBuf);

impl WorkDir {
    fn new(label: &str) -> Self {
        let directory =
            std::env::temp_dir().join(format!("diamond-round12-{label}-{}", std::process::id()));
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

fn run_ok(directory: &Path, args: &[&str]) -> Vec<u8> {
    let output = diamond(directory, args);
    assert!(
        output.status.success(),
        "diamond {:?} failed: {}",
        args,
        String::from_utf8_lossy(&output.stderr)
    );
    output.stdout
}

/// Runs diamond with stdout redirected to `stdout`.
fn run_to(directory: &Path, args: &[&str], stdout: File) -> Output {
    Command::new(env!("CARGO_BIN_EXE_diamond"))
        .current_dir(directory)
        .args(args)
        .stdout(Stdio::from(stdout))
        .stderr(Stdio::piped())
        .output()
        .unwrap()
}

const SEQ: &str = "FHPCQVVWQTHDQWQDDDVMCWERWCKWPCICCELQFVEWLSFEVWHNEDTWFTSSVWHFRNLIGDVDWFESSRLYCEHQHPQSQNDYWMMHSWRDVKSICLWNLPNARNGYESCHYLFIPNDFRPVKFVVKQNRIFDGFKIASWSKMAAQCNTWAQTYCRVHPPPESPCHPHRGEVYEEWEWYDSNYKDHYAFKNQNSEEMSSSKEFVFDSGIAHANFVAKLVK";

fn search_inputs(dir: &WorkDir) {
    std::fs::write(dir.join("q.faa"), format!(">q\n{SEQ}\n")).unwrap();
    std::fs::write(
        dir.join("r.faa"),
        format!(">r1\n{}\n>r2\n{}\n", &SEQ[..120], &SEQ[30..]),
    )
    .unwrap();
}

const DAA_SEARCH: [&str; 10] =
    ["blastp", "-q", "q.faa", "-d", "r.faa", "-p", "1", "--quiet", "-f", "100"];

/// R12-RV-1: DAA to stdout patches its header at absolute offsets. Append
/// mode and a stdout already positioned after existing bytes are refused
/// before anything is written (upstream writes a corrupt file and exits 0).
#[test]
fn daa_stdout_refuses_append_mode_and_non_zero_offset() {
    let dir = WorkDir::new("daa-append");
    search_inputs(&dir);

    std::fs::write(dir.join("appended.daa"), b"").unwrap();
    let appended = OpenOptions::new().append(true).open(dir.join("appended.daa")).unwrap();
    let output = run_to(dir.path(), &DAA_SEARCH, appended);
    assert!(!output.status.success());
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("Error: DAA output to standard output cannot be appended"), "{stderr}");
    assert!(!stderr.contains("panicked"), "{stderr}");
    assert_eq!(std::fs::read(dir.join("appended.daa")).unwrap(), b"");

    let mut prefixed = File::create(dir.join("prefixed.daa")).unwrap();
    prefixed.write_all(b"PREFIX\n").unwrap();
    let output = run_to(dir.path(), &DAA_SEARCH, prefixed);
    assert!(!output.status.success());
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("Error: DAA output to standard output requires the output to start at the beginning"),
        "{stderr}"
    );
    assert_eq!(std::fs::read(dir.join("prefixed.daa")).unwrap(), b"PREFIX\n");
}

/// R12-RV-1: with -v the startup colour reset went to stdout ahead of the
/// DAA magic. It now goes to stderr, so the DAA equals the `-o` file.
#[test]
fn verbose_daa_to_stdout_matches_named_output() {
    let dir = WorkDir::new("daa-verbose");
    search_inputs(&dir);
    let mut named = DAA_SEARCH.to_vec();
    named.extend_from_slice(&["-o", "named.daa"]);
    run_ok(dir.path(), &named);
    let mut verbose: Vec<&str> =
        DAA_SEARCH.iter().copied().filter(|arg| *arg != "--quiet").collect();
    verbose.push("-v");
    let output = run_to(dir.path(), &verbose, File::create(dir.join("verbose.daa")).unwrap());
    assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
    assert_eq!(
        std::fs::read(dir.join("verbose.daa")).unwrap(),
        std::fs::read(dir.join("named.daa")).unwrap()
    );
    // Tabular stdout under -v carries no escape sequence either.
    let tabular: Vec<&str> = verbose
        .iter()
        .copied()
        .take_while(|arg| *arg != "-f")
        .chain(["-v"])
        .collect();
    let stdout = run_ok(dir.path(), &tabular);
    assert!(stdout.starts_with(b"q\tr"), "{:?}", String::from_utf8_lossy(&stdout));
}

/// R12-RV-2: a seekable character device such as /dev/null is accepted for
/// DAA output to stdout, as upstream (timing runs use `> /dev/null`).
#[cfg(unix)]
#[test]
fn daa_stdout_accepts_dev_null() {
    let dir = WorkDir::new("daa-devnull");
    search_inputs(&dir);
    let null = OpenOptions::new().write(true).open("/dev/null").unwrap();
    let output = run_to(dir.path(), &DAA_SEARCH, null);
    assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
}

/// R12-RV-3: JSON has no `inf`; a DAA stores no self scores, so every
/// normalized_bitscore of a view is non-finite and is written as `null`.
/// Tabular output keeps `inf`. `--header` lines are skipped in JSON.
#[test]
fn json_writes_null_for_non_finite_values_and_skips_headers() {
    let dir = WorkDir::new("json");
    search_inputs(&dir);
    let mut named = DAA_SEARCH.to_vec();
    named.extend_from_slice(&["-o", "d.daa"]);
    run_ok(dir.path(), &named);
    let json = run_ok(
        dir.path(),
        &["view", "-a", "d.daa", "--quiet", "-f", "104", "qseqid", "normalized_bitscore"],
    );
    let json = String::from_utf8(json).unwrap();
    assert!(json.contains("\"normalized_bitscore\":null"), "{json}");
    assert!(!json.contains("inf") && !json.contains("nan"), "{json}");
    let tabular = run_ok(
        dir.path(),
        &["view", "-a", "d.daa", "--quiet", "-f", "6", "qseqid", "normalized_bitscore"],
    );
    assert!(String::from_utf8(tabular).unwrap().starts_with(&stdout_text("q\tinf\n")));

    let base = [
        "blastp", "-q", "q.faa", "-d", "r.faa", "-p", "1", "--quiet", "-f", "104", "qseqid",
        "sseqid", "score",
    ];
    let plain = run_ok(dir.path(), &base);
    assert!(plain.starts_with(stdout_text("[\n").as_bytes()));
    for header in ["verbose", "simple"] {
        let mut args = base.to_vec();
        args.extend_from_slice(&["--header", header]);
        assert_eq!(run_ok(dir.path(), &args), plain, "--header {header}");
    }
    let mut tab = base.to_vec();
    tab[9] = "6";
    tab.extend_from_slice(&["--header", "simple"]);
    assert!(run_ok(dir.path(), &tab)
        .starts_with(stdout_text("qseqid\tsseqid\tscore\n").as_bytes()));
}

/// CP-1: the clustering workflows require --db (upstream
/// `config.database.require()`): no stdin read, the output file untouched.
/// `-d -` and `-d ""` still read stdin.
#[test]
fn clustering_without_db_fails_before_touching_output() {
    let dir = WorkDir::new("cluster-db");
    std::fs::write(
        dir.join("db.faa"),
        format!(">a\n{SEQ}\n>b\n{}\n>c\n{}\n", &SEQ[..150], &SEQ[20..]),
    )
    .unwrap();
    for command in ["cluster", "linclust", "deepclust"] {
        std::fs::write(dir.join("r.tsv"), b"keep\n").unwrap();
        let output = Command::new(env!("CARGO_BIN_EXE_diamond"))
            .current_dir(dir.path())
            .args([command, "-o", "r.tsv", "--quiet"])
            .stdin(Stdio::from(File::open(dir.join("db.faa")).unwrap()))
            .output()
            .unwrap();
        assert!(!output.status.success(), "{command}");
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(stderr.contains("Error: Missing parameter: --db/-d"), "{command}: {stderr}");
        assert_eq!(std::fs::read(dir.join("r.tsv")).unwrap(), b"keep\n", "{command}");
    }
    let named = run_ok(dir.path(), &["cluster", "-d", "db.faa", "--quiet"]);
    for db in ["-", ""] {
        let output = Command::new(env!("CARGO_BIN_EXE_diamond"))
            .current_dir(dir.path())
            .args(["cluster", "-d", db, "--quiet"])
            .stdin(Stdio::from(File::open(dir.join("db.faa")).unwrap()))
            .output()
            .unwrap();
        assert!(output.status.success(), "-d {db:?}: {}", String::from_utf8_lossy(&output.stderr));
        assert_eq!(output.stdout, named, "-d {db:?}");
    }
}

/// A NUL byte ends a FASTA title, as upstream (Block::push_back(id.c_str())).
/// DMND titles are NUL-terminated, so makedb writes the title up to the NUL:
/// the database is byte-identical to one built from the truncated title (and
/// to upstream's), and reads back cleanly.
#[test]
fn makedb_ends_title_at_nul_byte() {
    let dir = WorkDir::new("nul-title");
    let mut with_nul = b">A nul\0after\n".to_vec();
    with_nul.extend_from_slice(SEQ.as_bytes());
    with_nul.extend_from_slice(b"\n>B\0\n");
    with_nul.extend_from_slice(&SEQ.as_bytes()[10..]);
    with_nul.push(b'\n');
    std::fs::write(dir.join("nul.faa"), &with_nul).unwrap();
    std::fs::write(
        dir.join("cut.faa"),
        format!(">A nul\n{SEQ}\n>B\n{}\n", &SEQ[10..]),
    )
    .unwrap();
    run_ok(dir.path(), &["makedb", "--in", "nul.faa", "-d", "nul", "--quiet"]);
    run_ok(dir.path(), &["makedb", "--in", "cut.faa", "-d", "cut", "--quiet"]);
    assert_eq!(
        std::fs::read(dir.join("nul.dmnd")).unwrap(),
        std::fs::read(dir.join("cut.dmnd")).unwrap()
    );
    let getseq = run_ok(dir.path(), &["getseq", "-d", "nul.dmnd", "--quiet"]);
    assert!(
        getseq.starts_with(stdout_text(">A nul\n").as_bytes()),
        "{}",
        String::from_utf8_lossy(&getseq)
    );
}

/// The --ext help line lists upstream's text (config.cpp:261); `none` is
/// refused since CM-2 and was advertised.
#[test]
fn ext_help_line_matches_upstream() {
    let dir = WorkDir::new("ext-help");
    let output = diamond(dir.path(), &["blastp"]);
    let text = String::from_utf8_lossy(&output.stdout).into_owned()
        + &String::from_utf8_lossy(&output.stderr);
    assert!(
        text.contains(&source_console_text("Extension mode (banded-fast/banded-slow/full)\n")),
        "{text}"
    );
    assert!(!text.contains("global/none"), "{text}");
}

fn data(name: &str) -> String {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/round12")
        .join(name)
        .to_str()
        .unwrap()
        .to_string()
}

const BLOSUM62: &str = "\
A 4 -1 -2 -2 0 -1 -1 0 -2 -1 -1 -1 -1 -2 -1 1 0 -3 -2 0
R -1 5 0 -2 -3 1 0 -2 0 -3 -2 2 -1 -3 -2 -1 -1 -3 -2 -3
N -2 0 6 1 -3 0 0 0 1 -3 -3 0 -2 -3 -2 1 0 -4 -2 -3
D -2 -2 1 6 -3 0 2 -1 -1 -3 -4 -1 -3 -3 -1 0 -1 -4 -3 -3
C 0 -3 -3 -3 9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1
Q -1 1 0 0 -3 5 2 -2 0 -3 -2 1 0 -3 -1 0 -1 -2 -1 -2
E -1 0 0 2 -4 2 5 -2 0 -3 -3 1 -2 -3 -1 0 -1 -3 -2 -2
G 0 -2 0 -1 -3 -2 -2 6 -2 -4 -4 -2 -3 -3 -2 0 -2 -2 -3 -3
H -2 0 1 -1 -3 0 0 -2 8 -3 -3 -1 -2 -1 -2 -1 -2 -2 2 -3
I -1 -3 -3 -3 -1 -3 -3 -4 -3 4 2 -3 1 0 -3 -2 -1 -3 -1 3
L -1 -2 -3 -4 -1 -2 -3 -4 -3 2 4 -2 2 0 -3 -2 -1 -2 -1 1
K -1 2 0 -1 -3 1 1 -2 -1 -3 -2 5 -1 -3 -1 0 -1 -3 -2 -2
M -1 -1 -2 -3 -1 0 -2 -3 -2 1 2 -1 5 0 -2 -1 -1 -1 -1 1
F -2 -3 -3 -3 -2 -3 -3 -3 -1 0 0 -3 0 6 -4 -2 -2 1 3 -1
P -1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4 7 -1 -1 -4 -3 -2
S 1 -1 1 0 -1 0 0 0 -1 -2 -2 0 -1 -2 -1 4 1 -3 -2 -2
T 0 -1 0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1 1 5 -2 -2 0
W -3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1 1 -4 -3 -2 11 2 -3
Y -2 -2 -2 -3 -2 -1 -2 -3 2 -1 -1 -2 -1 3 -3 -2 -2 2 7 -1
V 0 -3 -3 -3 -1 -2 -2 -3 -3 3 1 -2 1 -1 -2 -2 0 -3 -1 4";

/// BLOSUM62 11/1 score of a printed (gapped) alignment.
fn rescore(query: &str, subject: &str) -> i32 {
    let rows: Vec<Vec<&str>> = BLOSUM62.lines().map(|l| l.split(' ').collect()).collect();
    let index = |c: char| rows.iter().position(|r| r[0].starts_with(c)).unwrap();
    let mut score = 0;
    let mut gap: Option<bool> = None;
    for (q, s) in query.chars().zip(subject.chars()) {
        if q == '-' || s == '-' {
            let in_query = q == '-';
            score -= if gap == Some(in_query) { 1 } else { 12 };
            gap = Some(in_query);
        } else {
            score += rows[index(q)][index(s) + 1].parse::<i32>().unwrap();
            gap = None;
        }
    }
    score
}

/// Runs `--ext global` with each field set and checks that every set
/// reports `expected` (score, qstart, qend, sstart, send) and that the printed
/// alignment rescores to the reported score.
fn check_ext_global_field_sets(
    label: &str,
    query: &str,
    target: &str,
    extra: &[&str],
    expected: [&str; 5],
) {
    let dir = WorkDir::new(label);
    let mut base = vec![
        "blastp", "-q", query, "-d", target, "-p", "1", "--quiet", "--ext", "global",
        "--comp-based-stats", "0", "--masking", "0",
    ];
    base.extend_from_slice(extra);
    base.extend_from_slice(&["-f", "6", "score"]);
    for fields in [
        &[][..],
        &["qstart", "qend", "sstart", "send"][..],
        &["qstart", "qend", "sstart", "send", "pident"][..],
        &["qstart", "qend", "sstart", "send", "qseq_gapped", "sseq_gapped"][..],
    ] {
        let mut args = base.clone();
        args.extend_from_slice(fields);
        let out = String::from_utf8(run_ok(dir.path(), &args)).unwrap();
        let row: Vec<&str> = out.trim_end().split('\t').collect();
        assert_eq!(row[0], expected[0], "{fields:?}: {out}");
        if row.len() >= 5 {
            assert_eq!(row[1..5], expected[1..], "{fields:?}");
        }
        if row.len() == 7 {
            assert_eq!(rescore(row[5], row[6]).to_string(), expected[0]);
        }
    }
}

/// R12-RV-4: upstream reports 5944 for this pair with every field set and
/// the port 5942. Both run the same semi-global DP, whose forward score is
/// 5942 (upstream's 16-bit kernel gives 5942 too, instrumented). Upstream's
/// 5944 comes from two other places: score-only and coordinate fields report
/// its reversed (start coordinate) pass, which is free at the alignment start,
/// and traceback fields take its 32-bit tier (DP above `max_swipe_dp`), which
/// is local and starts the alignment at 14/14, off the region boundary. They
/// agree here because the local optimum ends at the semi-global end point.
/// The port keeps the semi-global alignment (starting at subject position 1)
/// for every field set (UPSTREAM_BUGS.md DIAMOND-B112).
#[test]
fn ext_global_large_target_keeps_the_semi_global_alignment() {
    check_ext_global_field_sets(
        "sg-rv4",
        &data("q3.faa"),
        &data("t3_0.faa"),
        &[],
        ["5942", "9", "3715", "1", "3786"],
    );
}

/// R12-RV-5: the 32-bit semi-global traceback of a target above its cell
/// budget (here about 36M cells with `--band 6000`) is checkpointed. Every
/// field set gets the full trace's result (the round 11 binary gives the same
/// rows), including the leading boundary gap that starts the alignment at
/// 3/38.
#[test]
fn ext_global_checkpointed_trace_agrees_across_field_sets() {
    check_ext_global_field_sets(
        "sg-rv5",
        &data("big_q.faa"),
        &data("big_t.faa"),
        &["--band", "6000"],
        ["17403", "3", "6075", "38", "6231"],
    );
}
