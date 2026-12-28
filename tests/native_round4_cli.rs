//! Round 4 audit regressions exercised through the executable.

use std::fs::File;
use std::process::{Command, Stdio};

fn work_dir(label: &str) -> std::path::PathBuf {
    let directory =
        std::env::temp_dir().join(format!("diamond-round4-{label}-{}", std::process::id()));
    std::fs::create_dir_all(&directory).unwrap();
    directory
}

/// R4-1: `--ext global` used to abort the whole run with "Traceback error."
/// (upstream does too) when the semi-global path has a negative-sum prefix
/// or passes through cells saturated at the narrow tier's minimum.
#[test]
fn ext_global_traceback_does_not_abort() {
    let directory = work_dir("ext-global");
    let query = directory.join("q.faa");
    let target = directory.join("t.faa");
    std::fs::write(
        &query,
        ">q7_1\nNWEDCCVMQLFCKMDQGTEFMMYLDR**RNPDWWFCTSWKZZZZZZLRYMVTGAFKIWFVHQYC\n",
    )
    .unwrap();
    std::fs::write(
        &target,
        ">f7_m2\nNFWDYHVMKTKSFNLMNKDHTAPUUUUUUUUKSRNFWCFCTNCKIWQNNPMRYMVTGAFKIWFEXXXX\n",
    )
    .unwrap();
    for extra in [&[][..], &["--comp-based-stats", "0", "--masking", "0"][..]] {
        let output = directory.join("out.tsv");
        let run = Command::new(env!("CARGO_BIN_EXE_diamond"))
            .args(["blastp", "-q", query.to_str().unwrap(), "-d", target.to_str().unwrap()])
            .args(["--ext", "global", "-p1", "--quiet", "-o", output.to_str().unwrap()])
            .args(["-f", "6", "qseqid", "sseqid", "score", "btop"])
            .args(extra)
            .output()
            .unwrap();
        assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stderr));
        let text = std::fs::read_to_string(&output).unwrap();
        assert!(text.starts_with("q7_1\tf7_m2\t"), "{text}");
    }
    std::fs::remove_dir_all(directory).unwrap();
}

/// US-1: cluster/linclust/deepclust read `-d -` once (copied to a temporary
/// file) and give the same output as for the file itself.
#[test]
fn clustering_reads_stdin_database_once() {
    let directory = work_dir("cluster-stdin");
    let input = directory.join("db.faa");
    let mut fasta = String::new();
    let base = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ";
    for i in 0..12 {
        let mut sequence: Vec<u8> = base.bytes().collect();
        let k = (i * 7) % sequence.len();
        sequence[k] = b"ACDEFGHIKLMNPQRSTVWY"[i % 20];
        if i % 3 == 0 {
            sequence.reverse();
        }
        fasta.push_str(&format!(">s{i}\n{}\n", String::from_utf8(sequence).unwrap()));
    }
    std::fs::write(&input, fasta).unwrap();
    for command in ["cluster", "linclust", "deepclust"] {
        let from_file = Command::new(env!("CARGO_BIN_EXE_diamond"))
            .current_dir(&directory)
            .args([command, "-d", input.to_str().unwrap(), "-p1", "--quiet"])
            .output()
            .unwrap();
        assert!(from_file.status.success(), "{}", String::from_utf8_lossy(&from_file.stderr));
        let from_stdin = Command::new(env!("CARGO_BIN_EXE_diamond"))
            .current_dir(&directory)
            .args([command, "-d", "-", "-p1", "--quiet"])
            .stdin(Stdio::from(File::open(&input).unwrap()))
            .output()
            .unwrap();
        assert!(
            from_stdin.status.success(),
            "{command}: {}",
            String::from_utf8_lossy(&from_stdin.stderr)
        );
        assert_eq!(from_stdin.stdout, from_file.stdout, "{command}");
        assert!(!from_stdin.stdout.is_empty());
    }
    // The temporary copy is removed again.
    let leftovers: Vec<_> = std::fs::read_dir(&directory)
        .unwrap()
        .filter_map(|entry| entry.ok())
        .filter(|entry| is_diamond_temp_name(&entry.file_name().to_string_lossy()))
        .collect();
    assert!(leftovers.is_empty());
    std::fs::remove_dir_all(directory).unwrap();
}

/// Temporary file names of `TempFileData::init_in`: `diamond-tmp-XXXXXX`
/// (Unix `mkstemp`, and other non-Windows targets `diamond-tmp-{pid}-{n}.tmp`)
/// or `diamond-{hash}-{n}.tmp` (Windows). The test's own files are named
/// otherwise.
fn is_diamond_temp_name(name: &str) -> bool {
    name.starts_with("diamond-tmp") || (name.starts_with("diamond-") && name.ends_with(".tmp"))
}
