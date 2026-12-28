//! Round 19 audit regressions exercised through the executable.
//!
//! Uses the round-18 fixtures (`tests/data/round18/q.faa`, `db.faa`: the
//! `rnd_*` queries have no seed hit, `hom3`/`hom7` are database copies).

use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Output, Stdio};
use std::time::{Duration, Instant};

struct WorkDir(PathBuf);

impl WorkDir {
    fn new(label: &str) -> Self {
        let directory =
            std::env::temp_dir().join(format!("diamond-round19-{label}-{}", std::process::id()));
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
    fn str(&self, name: &str) -> String {
        self.join(name).to_str().unwrap().to_string()
    }
}

impl Drop for WorkDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn data(name: &str) -> String {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/round18")
        .join(name)
        .to_str()
        .unwrap()
        .to_string()
}

fn diamond(dir: &WorkDir, args: &[&str]) -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_diamond"));
    command.current_dir(dir.path()).args(args).arg("--quiet");
    command
}

/// Wait for `child` with a deadline, so that a regression to the upstream
/// hang fails the test instead of blocking the suite.
fn wait(mut child: Child, what: &str) -> Output {
    let deadline = Instant::now() + Duration::from_secs(120);
    loop {
        if child.try_wait().unwrap().is_some() {
            return child.wait_with_output().unwrap();
        }
        if Instant::now() > deadline {
            let _ = child.kill();
            panic!("{what}: diamond did not finish (hang)");
        }
        std::thread::sleep(Duration::from_millis(20));
    }
}

fn run_ok(dir: &WorkDir, args: &[&str]) {
    let output = wait(
        diamond(dir, args)
            .stdout(Stdio::null())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap(),
        &format!("{args:?}"),
    );
    assert!(
        output.status.success(),
        "diamond {args:?} failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
}

fn read(path: &str) -> String {
    std::fs::read_to_string(path).unwrap()
}

/// R19-RV-1: `--unal 1` with fields that upstream has no unaligned value for
/// prints `-1` in the unaligned records (upstream: "Invalid output field"),
/// in single-block and blocked runs alike.
#[test]
fn unaligned_records_print_minus_one_for_match_only_fields() {
    let dir = WorkDir::new("rv1");
    let (q, d) = (data("q.faa"), data("db.faa"));
    let tmp = dir.str("");
    for field in ["hspnum", "corrected_bitscore", "normalized_bitscore", "normalized_nident"] {
        let mut outputs = Vec::new();
        for block in [&["-p", "2"][..], &["-p", "1", "-b", "0.000002", "-c", "1"][..]] {
            let out = dir.str("out");
            let mut args = vec!["blastp", "-q", &q, "-d", &d, "-k", "1", "--unal", "1", "-t", &tmp, "-o", &out];
            args.extend_from_slice(block);
            args.extend_from_slice(&["-f", "6", "qseqid", "sseqid", field]);
            run_ok(&dir, &args);
            outputs.push(read(&out));
        }
        assert_eq!(outputs[0], outputs[1], "{field}");
        let ids: Vec<&str> = outputs[0].lines().map(|l| l.split('\t').next().unwrap()).collect();
        assert_eq!(ids, ["rnd_a", "hom3", "rnd_b", "hom7", "rnd_c"], "{field}");
        for line in outputs[0].lines().filter(|l| l.starts_with("rnd")) {
            assert!(line.ends_with("\t*\t-1"), "{field}: {line}");
        }
    }
}

#[cfg(unix)]
fn mkfifo(path: &Path) {
    let status = Command::new("mkfifo").arg(path).status().unwrap();
    assert!(status.success());
}

/// Feed `bytes` into the FIFO at `path` from a thread (the open blocks until
/// diamond opens the reading end).
#[cfg(unix)]
fn feed(path: PathBuf, bytes: Vec<u8>) -> std::thread::JoinHandle<()> {
    std::thread::spawn(move || {
        if let Ok(mut file) = std::fs::OpenOptions::new().write(true).open(path) {
            let _ = file.write_all(&bytes);
        }
    })
}

/// IO-1: a FASTA database given as a FIFO or `/dev/stdin` is read once
/// (upstream probes it for the .dmnd magic, then hangs or finds it empty).
#[cfg(unix)]
#[test]
fn fasta_database_from_fifo_and_dev_stdin() {
    let dir = WorkDir::new("io1");
    let (q, d) = (data("q.faa"), data("db.faa"));
    let tmp = dir.str("");
    let reference = dir.str("ref");
    run_ok(&dir, &["blastp", "-q", &q, "-d", &d, "-p", "1", "-t", &tmp, "-o", &reference]);
    let expected = read(&reference);
    assert!(expected.lines().count() >= 2);

    let fifo = dir.join("db.fifo");
    mkfifo(&fifo);
    let feeder = feed(fifo.clone(), std::fs::read(&d).unwrap());
    let out = dir.str("fifo.out");
    run_ok(&dir, &["blastp", "-q", &q, "-d", fifo.to_str().unwrap(), "-p", "1", "-t", &tmp, "-o", &out]);
    feeder.join().unwrap();
    assert_eq!(read(&out), expected);

    let out = dir.str("stdin.out");
    let output = wait(
        diamond(&dir, &["blastp", "-q", &q, "-d", "/dev/stdin", "-p", "1", "-t", &tmp, "-o", &out])
            .stdin(std::fs::File::open(&d).unwrap())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap(),
        "-d /dev/stdin",
    );
    assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
    assert_eq!(read(&out), expected);
}

/// IO-2: `--clusters` from a FIFO or `-` (stdin) is not counted in a first
/// pass (upstream hangs on the FIFO and fails on stdin).
#[cfg(unix)]
#[test]
fn clusters_file_from_fifo_and_stdin() {
    let dir = WorkDir::new("io2");
    let d = data("db.faa");
    let tmp = dir.str("");
    let clusters = dir.str("clusters.tsv");
    run_ok(&dir, &["cluster", "-d", &d, "-p", "1", "-t", &tmp, "-o", &clusters]);
    for command in ["realign", "recluster", "reassign"] {
        let file = dir.str(&format!("{command}.file"));
        run_ok(&dir, &[command, "-d", &d, "--clusters", &clusters, "-p", "1", "-t", &tmp, "-o", &file]);
        let expected = read(&file);

        let fifo = dir.join(&format!("{command}.fifo"));
        mkfifo(&fifo);
        let feeder = feed(fifo.clone(), std::fs::read(&clusters).unwrap());
        let out = dir.str(&format!("{command}.fifo.out"));
        run_ok(&dir, &[command, "-d", &d, "--clusters", fifo.to_str().unwrap(), "-p", "1", "-t", &tmp, "-o", &out]);
        feeder.join().unwrap();
        assert_eq!(read(&out), expected, "{command} fifo");

        let out = dir.str(&format!("{command}.stdin.out"));
        let output = wait(
            diamond(&dir, &[command, "-d", &d, "--clusters", "-", "-p", "1", "-t", &tmp, "-o", &out])
                .stdin(std::fs::File::open(&clusters).unwrap())
                .stderr(Stdio::piped())
                .spawn()
                .unwrap(),
            "--clusters -",
        );
        assert!(output.status.success(), "{command}: {}", String::from_utf8_lossy(&output.stderr));
        assert_eq!(read(&out), expected, "{command} stdin");
    }
}

/// IO-3: with stdout closed (`>&-`), results written to stdout fail like
/// upstream instead of being discarded on the /dev/null descriptor that
/// Rust's runtime substitutes; `-o` output is unaffected, and an explicit
/// `/dev/null` stdout (also read-write) still succeeds.
#[cfg(any(target_os = "linux", target_os = "macos"))]
#[test]
fn closed_stdout_is_an_error() {
    let dir = WorkDir::new("io3");
    let (q, d) = (data("q.faa"), data("db.faa"));
    let tmp = dir.str("");
    let binary = env!("CARGO_BIN_EXE_diamond");
    let shell = |redirect: &str, extra: &str| {
        Command::new("sh")
            .arg("-c")
            .arg(format!(
                "exec \"$0\" blastp -q \"$1\" -d \"$2\" -p 1 --quiet -t \"$3\" {extra} {redirect}"
            ))
            .args([binary, &q, &d, &tmp])
            .current_dir(dir.path())
            .stderr(Stdio::piped())
            .output()
            .unwrap()
    };
    let closed = shell(">&-", "");
    assert_eq!(closed.status.code(), Some(1));
    assert!(
        String::from_utf8_lossy(&closed.stderr).contains("Error opening file : Bad file descriptor"),
        "{}",
        String::from_utf8_lossy(&closed.stderr)
    );
    let out = dir.str("out");
    let with_output = shell(">&-", &format!("-o '{out}'"));
    assert!(with_output.status.success());
    assert!(read(&out).lines().count() >= 2);
    assert!(shell("1<>/dev/null", "").status.success());
    assert!(shell(">/dev/null", "").status.success());
}

/// IO-4: blank lines between and after FASTQ records are skipped, as in
/// FASTA (upstream: "Malformed FASTQ record on line N"), for queries,
/// makedb, FASTA-format databases and cluster.
#[test]
fn fastq_blank_lines_between_and_after_records() {
    let dir = WorkDir::new("io4");
    let tmp = dir.str("");
    let fasta = read(&data("db.faa"));
    let mut plain = String::new();
    let mut blank = String::new();
    for record in fasta.split('>').filter(|r| !r.is_empty()) {
        let (id, sequence) = record.split_once('\n').unwrap();
        let sequence: String = sequence.split_whitespace().collect();
        let entry = format!("@{id}\n{sequence}\n+\n{}\n", "I".repeat(sequence.len()));
        plain.push_str(&entry);
        blank.push_str(&entry.replace('\n', "\r\n"));
        blank.push_str("\n\r\n");
    }
    std::fs::write(dir.join("plain.fq"), &plain).unwrap();
    std::fs::write(dir.join("blank.fq"), &blank).unwrap();
    let q = data("q.faa");
    let mut results = Vec::new();
    for name in ["plain", "blank"] {
        let fq = dir.str(&format!("{name}.fq"));
        let query = dir.str(&format!("{name}.query"));
        run_ok(&dir, &["blastp", "-q", &fq, "-d", &data("db.faa"), "-p", "1", "-t", &tmp, "-o", &query]);
        let db = dir.str(&format!("{name}.db"));
        run_ok(&dir, &["makedb", "--in", &fq, "-d", &db]);
        let dmnd = dir.str(&format!("{name}.dmnd.out"));
        run_ok(&dir, &["blastp", "-q", &q, "-d", &db, "-p", "1", "-t", &tmp, "-o", &dmnd]);
        let fasta_db = dir.str(&format!("{name}.fastadb"));
        run_ok(&dir, &["blastp", "-q", &q, "-d", &fq, "-p", "1", "-t", &tmp, "-o", &fasta_db]);
        let clusters = dir.str(&format!("{name}.clusters"));
        run_ok(&dir, &["cluster", "-d", &fq, "-p", "1", "-t", &tmp, "-o", &clusters]);
        results.push([read(&query), read(&dmnd), read(&fasta_db), read(&clusters)]);
    }
    assert!(results[0][0].lines().count() >= 2);
    assert_eq!(results[0], results[1]);
}
