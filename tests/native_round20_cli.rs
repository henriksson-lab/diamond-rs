//! Round 20 audit regressions exercised through the executable.
//!
//! Uses the round-18 protein fixtures (`tests/data/round18`) and a small
//! blastx set (`tests/data/round20/reads.fna`, `db.faa`: five reads whose
//! translated frames are 61-85 letters long, each with one database hit).

use std::path::{Path, PathBuf};
use std::process::{Child, Command, Output, Stdio};
use std::time::{Duration, Instant};

struct WorkDir(PathBuf);

impl WorkDir {
    fn new(label: &str) -> Self {
        let directory =
            std::env::temp_dir().join(format!("diamond-round20-{label}-{}", std::process::id()));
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

fn data(set: &str, name: &str) -> String {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data")
        .join(set)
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

/// Wait for `child` with a deadline, so that a hang fails the test instead
/// of blocking the suite.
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

/// R20-RV-1: a .dmnd reached through `/dev/stdin` that is a regular file is
/// recognized (upstream on Linux; the magic is probed positionally, so on
/// macOS, where opening `/dev/stdin` shares the offset, it works as well),
/// while a FASTA through `/dev/stdin` keeps working and a .dmnd through a
/// pipe is not probed (it would be consumed) and fails instead of hanging.
#[cfg(unix)]
#[test]
fn dmnd_database_through_dev_stdin() {
    let dir = WorkDir::new("rv1");
    let (q, d) = (data("round18", "q.faa"), data("round18", "db.faa"));
    let tmp = dir.str("");
    let db = dir.str("db");
    run_ok(&dir, &["makedb", "--in", &d, "-d", &db]);
    let reference = dir.str("ref");
    run_ok(&dir, &["blastp", "-q", &q, "-d", &db, "-p", "1", "-t", &tmp, "-o", &reference]);
    let expected = read(&reference);
    assert!(expected.lines().count() >= 2);

    for (input, label) in [(dir.str("db.dmnd"), "dmnd"), (d.clone(), "faa")] {
        let out = dir.str(&format!("stdin.{label}"));
        let output = wait(
            diamond(&dir, &["blastp", "-q", &q, "-d", "/dev/stdin", "-p", "1", "-t", &tmp, "-o", &out])
                .stdin(std::fs::File::open(&input).unwrap())
                .stderr(Stdio::piped())
                .spawn()
                .unwrap(),
            label,
        );
        assert!(output.status.success(), "{label}: {}", String::from_utf8_lossy(&output.stderr));
        assert_eq!(read(&out), expected, "{label}");
    }

    let output = wait(
        diamond(&dir, &["dbinfo", "-d", "/dev/stdin"])
            .stdin(std::fs::File::open(dir.join("db.dmnd")).unwrap())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap(),
        "dbinfo",
    );
    assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
    assert!(String::from_utf8_lossy(&output.stdout).contains("Sequences"));

    let mut child = diamond(&dir, &["blastp", "-q", &q, "-d", "/dev/stdin", "-p", "1", "-t", &tmp, "-o", &dir.str("pipe")])
        .stdin(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = child.stdin.take().unwrap();
    let bytes = std::fs::read(dir.join("db.dmnd")).unwrap();
    let feeder = std::thread::spawn(move || {
        use std::io::Write;
        let _ = stdin.write_all(&bytes);
    });
    let output = wait(child, "piped dmnd");
    feeder.join().unwrap();
    assert!(!output.status.success());
}

/// IM-1: `--target-indexed` loads the index next to the database file it
/// opened: `<db>.dmnd.seed_idx` (as makeidx writes it) even when a FASTA
/// named `<db>` sits next to `<db>.dmnd` (upstream `db_file.file_name()`).
#[test]
fn target_indexed_index_next_to_resolved_dmnd() {
    let dir = WorkDir::new("im1");
    let q = data("round18", "q.faa");
    let tmp = dir.str("");
    let db = dir.str("db");
    std::fs::copy(data("round18", "db.faa"), &db).unwrap();
    run_ok(&dir, &["makedb", "--in", &db, "-d", &db]);
    run_ok(&dir, &["makeidx", "-d", &db]);
    assert!(dir.join("db.dmnd.seed_idx").is_file());
    assert!(!dir.join("db.seed_idx").exists());
    let mut outputs = Vec::new();
    for (database, name) in [(db.clone(), "a"), (dir.str("db.dmnd"), "b")] {
        let out = dir.str(name);
        run_ok(
            &dir,
            &["blastp", "-q", &q, "-d", &database, "-p", "2", "--target-indexed", "-c1", "-t", &tmp, "-o", &out],
        );
        outputs.push(read(&out));
    }
    let plain = dir.str("plain");
    run_ok(&dir, &["blastp", "-q", &q, "-d", &db, "-p", "2", "-c1", "-t", &tmp, "-o", &plain]);
    assert!(outputs[0].lines().count() >= 2);
    assert_eq!(outputs[0], outputs[1]);
    assert_eq!(outputs[0], read(&plain));
}

/// OF-1: with a short-query ungapped e-value of 0 (the `--fast` trait, or
/// explicit), blastx keeps the hits of translated queries of 61-85 letters
/// (upstream's float-to-int conversion of +inf accepts every hit; a
/// saturating conversion would reject all of them).
#[test]
fn blastx_short_queries_with_zero_short_ungapped_evalue() {
    let dir = WorkDir::new("of1");
    let (q, d) = (data("round20", "reads.fna"), data("round20", "db.faa"));
    let tmp = dir.str("");
    let run = |name: &str, extra: &[&str]| {
        let out = dir.str(name);
        let mut args = vec!["blastx", "-q", &q, "-d", &d, "-p", "1", "-t", &tmp, "-o", &out];
        args.extend_from_slice(extra);
        args.extend_from_slice(&["-f", "6", "qseqid", "sseqid", "bitscore"]);
        run_ok(&dir, &args);
        read(&out)
    };
    let expected = "read6\tfam15_m4\t103\nread7\tfam9_m1\t75.5\nread12\tfam12_m2\t108\n\
                    read25\tfam7_m1\t91.3\nread27\tfam8_m1\t116\n";
    assert_eq!(run("fast", &["--fast", "--ungapped-evalue", "1e-8"]), expected);
    // --faster seeds only two of the reads (as upstream).
    assert_eq!(
        run("faster", &["--faster", "--ungapped-evalue", "1e-8"]),
        "read25\tfam7_m1\t91.3\nread27\tfam8_m1\t116\n"
    );
    // The FAST round of --iterate already aligns every read, so no later
    // round adds hits.
    assert_eq!(run("iterate", &["--iterate", "--ungapped-evalue", "1e-3"]), expected);
    let explicit = run("explicit", &["--ungapped-evalue-short", "0"]);
    for read in ["read6", "read7", "read12", "read25", "read27"] {
        assert!(explicit.lines().any(|l| l.starts_with(&format!("{read}\t"))), "{read}: {explicit}");
    }
}
