//! Round 12 audit regressions exercised through the executable.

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
    assert!(String::from_utf8(tabular).unwrap().starts_with("q\tinf\n"));

    let base = [
        "blastp", "-q", "q.faa", "-d", "r.faa", "-p", "1", "--quiet", "-f", "104", "qseqid",
        "sseqid", "score",
    ];
    let plain = run_ok(dir.path(), &base);
    assert!(plain.starts_with(b"[\n"));
    for header in ["verbose", "simple"] {
        let mut args = base.to_vec();
        args.extend_from_slice(&["--header", header]);
        assert_eq!(run_ok(dir.path(), &args), plain, "--header {header}");
    }
    let mut tab = base.to_vec();
    tab[9] = "6";
    tab.extend_from_slice(&["--header", "simple"]);
    assert!(run_ok(dir.path(), &tab).starts_with(b"qseqid\tsseqid\tscore\n"));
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
    assert!(getseq.starts_with(b">A nul\n"), "{}", String::from_utf8_lossy(&getseq));
}

/// The --ext help line lists upstream's text (config.cpp:261); `none` is
/// refused since CM-2 and was advertised.
#[test]
fn ext_help_line_matches_upstream() {
    let dir = WorkDir::new("ext-help");
    let output = diamond(dir.path(), &["blastp"]);
    let text = String::from_utf8_lossy(&output.stdout).into_owned()
        + &String::from_utf8_lossy(&output.stderr);
    assert!(text.contains("Extension mode (banded-fast/banded-slow/full)\n"), "{text}");
    assert!(!text.contains("global/none"), "{text}");
}
