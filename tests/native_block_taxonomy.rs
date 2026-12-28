//! Block-local target IDs must retain real database taxonomy after merging.
use std::path::Path;
use std::process::Command;

#[test]
fn blocked_taxonomy_matches_upstream_for_mapped_unmapped_and_multi_accession_targets() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let fixture = root.join("tests/data/search_blocks/taxonomy");
    let data = root.join("tests/data/search_output");
    let directory = std::env::temp_dir().join(format!("diamond-tax-blocks-{}", std::process::id()));
    std::fs::create_dir_all(&directory).unwrap();
    let database = directory.join("database.dmnd");
    let result = Command::new(env!("CARGO_BIN_EXE_diamond"))
        .args(["makedb", "--in"])
        .arg(fixture.join("reference.faa"))
        .arg("-d")
        .arg(&database)
        .arg("--taxonmap")
        .arg(fixture.join("mapping.tsv"))
        .arg("--taxonnodes")
        .arg(fixture.join("nodes.dmp"))
        .arg("--taxonnames")
        .arg(fixture.join("names.dmp"))
        .arg("-p1")
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    for mode in ["blastp", "blastx"] {
        for budget in ["0.0000001", "0.00002"] {
            let expected = std::fs::read(fixture.join(format!("{mode}.b{budget}.tsv"))).unwrap();
            for (threads, memory) in [("1", "16G"), ("4", "0G")] {
                let output = directory.join("output.tsv");
                let result = Command::new(env!("CARGO_BIN_EXE_diamond"))
                    .arg(mode)
                    .arg("-q")
                    .arg(data.join(if mode == "blastp" {
                        "query.faa"
                    } else {
                        "query.fna"
                    }))
                    .arg("-d")
                    .arg(&database)
                    .args([
                        "-p",
                        threads,
                        "--memory-limit",
                        memory,
                        "-b",
                        budget,
                        "--masking",
                        "0",
                        "--max-hsps",
                        "0",
                        "--algo",
                        "0",
                        "-f",
                        "6",
                        "qseqid",
                        "sseqid",
                        "qstart",
                        "qend",
                        "evalue",
                        "bitscore",
                        "staxids",
                        "sscinames",
                        "sskingdoms",
                        "skingdoms",
                        "sphylums",
                        "slineages",
                        "-o",
                    ])
                    .arg(&output)
                    .output()
                    .unwrap();
                assert!(
                    result.status.success(),
                    "{mode}/b{budget}/p{threads}: {}",
                    String::from_utf8_lossy(&result.stderr)
                );
                assert_eq!(
                    std::fs::read(output).unwrap(),
                    expected,
                    "{mode}/b{budget}/p{threads}"
                );
            }
        }
    }
    std::fs::remove_dir_all(directory).unwrap();
}

/// Audit R6 OD-1: `--taxon-k` must load the rank table even when no output
/// field needs ranks. Without it, every target maps to no species and the
/// blocked join kept a single target per query. The expected files are the
/// unmodified output of upstream DIAMOND 2.1.24 for the same arguments
/// (`-p 1 -b 0.0000001 --masking 0 --algo 0 --taxon-k K -f 6 qseqid sseqid
/// qstart qend evalue bitscore`).
#[test]
fn blocked_taxon_k_without_rank_fields_matches_upstream() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let fixture = root.join("tests/data/search_blocks/taxonomy");
    let data = root.join("tests/data/search_output");
    let directory =
        std::env::temp_dir().join(format!("diamond-tax-k-blocks-{}", std::process::id()));
    std::fs::create_dir_all(&directory).unwrap();
    let database = directory.join("database.dmnd");
    let result = Command::new(env!("CARGO_BIN_EXE_diamond"))
        .args(["makedb", "--in"])
        .arg(fixture.join("reference.faa"))
        .arg("-d")
        .arg(&database)
        .arg("--taxonmap")
        .arg(fixture.join("mapping.tsv"))
        .arg("--taxonnodes")
        .arg(fixture.join("nodes.dmp"))
        .arg("--taxonnames")
        .arg(fixture.join("names.dmp"))
        .arg("-p1")
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    for mode in ["blastp", "blastx"] {
        for k in ["1", "2"] {
            let expected =
                std::fs::read(fixture.join(format!("taxon_k.{mode}.b0.0000001.tk{k}.tsv")))
                    .unwrap();
            let output = directory.join(format!("{mode}.tk{k}.tsv"));
            let result = Command::new(env!("CARGO_BIN_EXE_diamond"))
                .arg(mode)
                .arg("-q")
                .arg(data.join(if mode == "blastp" {
                    "query.faa"
                } else {
                    "query.fna"
                }))
                .arg("-d")
                .arg(&database)
                .args([
                    "-p",
                    "1",
                    "-b",
                    "0.0000001",
                    "--masking",
                    "0",
                    "--algo",
                    "0",
                    "--taxon-k",
                    k,
                    "-f",
                    "6",
                    "qseqid",
                    "sseqid",
                    "qstart",
                    "qend",
                    "evalue",
                    "bitscore",
                    "--quiet",
                    "-o",
                ])
                .arg(&output)
                .output()
                .unwrap();
            assert!(
                result.status.success(),
                "{mode}/tk{k}: {}",
                String::from_utf8_lossy(&result.stderr)
            );
            // Round 15 TX-3 (upstream bug, fixed): the target without a
            // taxonomy mapping ("unmapped") is no longer capped by
            // `--taxon-k`. Mapped rows must still equal upstream's frozen
            // output in order; every "unmapped" row must be one the same
            // search reports without `--taxon-k`.
            let actual = String::from_utf8(std::fs::read(&output).unwrap()).unwrap();
            let expected = String::from_utf8(expected).unwrap();
            let is_unmapped = |line: &&str| line.split('\t').nth(1) == Some("unmapped");
            let mapped = |text: &str| -> Vec<String> {
                text.lines().filter(|l| !is_unmapped(l)).map(str::to_string).collect()
            };
            assert_eq!(mapped(&actual), mapped(&expected), "{mode}/tk{k}");
            let unculled_path = directory.join(format!("{mode}.tk{k}.unculled.tsv"));
            let status = Command::new(env!("CARGO_BIN_EXE_diamond"))
                .arg(mode)
                .arg("-q")
                .arg(data.join(if mode == "blastp" {
                    "query.faa"
                } else {
                    "query.fna"
                }))
                .arg("-d")
                .arg(&database)
                .args([
                    "-p", "1", "-b", "0.0000001", "--masking", "0", "--algo", "0", "-f", "6",
                    "qseqid", "sseqid", "qstart", "qend", "evalue", "bitscore", "--quiet", "-o",
                ])
                .arg(&unculled_path)
                .status()
                .unwrap();
            assert!(status.success());
            let unculled = std::fs::read_to_string(&unculled_path).unwrap();
            for line in actual.lines().filter(is_unmapped) {
                assert!(unculled.lines().any(|l| l == line), "{mode}/tk{k}: {line}");
            }
        }
    }
    std::fs::remove_dir_all(directory).unwrap();
}
