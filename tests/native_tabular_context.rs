//! Concrete tabular callbacks against the immutable source's output files.
#[path = "support/source_startup.rs"]
mod source_startup;
#[path = "support/json_records.rs"]
mod json_records;

use std::path::Path;
use std::process::Command;

fn assert_wire(actual: Vec<u8>, expected: &[u8], label: &str) {
    let offset = actual
        .iter()
        .zip(expected)
        .position(|(a, b)| a != b)
        .unwrap_or(actual.len().min(expected.len()));
    assert!(
        actual == expected,
        "{label}: wire bytes first differ at {offset}; lengths {} and {}",
        actual.len(),
        expected.len()
    );
}

#[test]
fn tabular_fields_retain_real_context_across_native_block_merging() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let fixtures = root.join("tests/data/tabular_context");
    let temporary =
        std::env::temp_dir().join(format!("diamond-tabular-context-{}", std::process::id()));
    std::fs::create_dir_all(&temporary).unwrap();
    let database = temporary.join("reference.dmnd");
    let binary = env!("CARGO_BIN_EXE_diamond");
    let result = Command::new(binary)
        .arg("makedb")
        .arg("--in")
        .arg(fixtures.join("reference.faa"))
        .arg("-d")
        .arg(&database)
        .arg("-p1")
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let cases = std::fs::read_to_string(fixtures.join("cases.tsv")).unwrap();
    let mut checked = 0;
    for row in cases.lines() {
        let columns = row.split('\t').collect::<Vec<_>>();
        assert_eq!(columns.len(), 7);
        let expected = std::fs::read(fixtures.join(format!("{}.tsv", columns[0]))).unwrap();
        assert!(!expected.is_empty(), "{}", columns[0]);
        for (threads, memory) in [("1", "16G"), ("4", "0G")] {
            let output = temporary.join("output.tsv");
            let mut process = Command::new(binary);
            process.arg(columns[1]).arg("-q");
            for query in columns[2].split(',') {
                process.arg(fixtures.join(query));
            }
            process.arg("-d").arg(&database).args([
                "--masking",
                "0",
                "--comp-based-stats",
                columns[3],
                "--max-hsps",
                "0",
                "-b",
                columns[4],
                "-p",
                threads,
                "--memory-limit",
                memory,
            ]);
            if !columns[6].is_empty() {
                process.args(columns[6].split(','));
            }
            let result = process
                .arg("-o")
                .arg(&output)
                .args(["-f", "6"])
                .args(columns[5].split(','))
                .output()
                .unwrap();
            assert!(
                result.status.success(),
                "{}/p{threads}: {}",
                columns[0],
                String::from_utf8_lossy(&result.stderr)
            );
            let mut actual = std::fs::read(&output).unwrap();
            let mut expected = expected.clone();
            // blastx normalized_bitscore: upstream reads another frame's self
            // score (OUT-4); compare every other column byte for byte.
            if let (true, Some(column)) = (
                columns[1] == "blastx",
                columns[5].split(',').position(|f| f == "normalized_bitscore"),
            ) {
                actual = json_records::mask_tsv_column(&actual, column);
                expected = json_records::mask_tsv_column(&expected, column);
            }
            assert_eq!(actual, expected, "{}/p{threads}", columns[0]);
            checked += 1;
        }
    }
    assert_eq!(checked, 132);
    std::fs::remove_dir_all(temporary).unwrap();
}

#[test]
fn quality_and_field_validation_match_source_without_ffi() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let fixtures = root.join("tests/data/tabular_context");
    let temporary =
        std::env::temp_dir().join(format!("diamond-tabular-errors-{}", std::process::id()));
    std::fs::create_dir_all(&temporary).unwrap();
    let binary = env!("CARGO_BIN_EXE_diamond");
    for name in ["short-quality", "multiline-sequence"] {
        let output = temporary.join("output.tsv");
        let result = Command::new(binary)
            .arg("blastp")
            .arg("-q")
            .arg(fixtures.join(format!("{name}.fq")))
            .arg("-d")
            .arg(fixtures.join("reference.faa"))
            .args([
                "--masking",
                "0",
                "--max-hsps",
                "0",
                "-p1",
                "-f",
                "6",
                "qseqid",
                "full_qqual",
            ])
            .arg("-o")
            .arg(&output)
            .output()
            .unwrap();
        assert_eq!(result.status.code(), Some(1));
        // As upstream's for the multiline sequence; it accepts a short quality
        // (`short-quality.tsv`, DIAMOND-B025).
        assert!(std::fs::read(output).unwrap().is_empty());
        let message = if name == "multiline-sequence" {
            "Error: Malformed FASTQ record\n"
        } else {
            "Error: Malformed FASTQ record on line 1\n"
        };
        assert!(String::from_utf8_lossy(&result.stderr)
            .ends_with(&source_startup::source_console_text(message)));
        assert!(!String::from_utf8_lossy(&result.stderr).contains("C++ FFI"));
    }
    for (fields, extra, expected) in [
        ("qacc", vec![], "Invalid output field: qacc"),
        (
            "full_qseq_mate",
            vec![],
            "Output field only supported for translated search.",
        ),
        (
            "qseq_translated",
            vec![],
            "Output field only supported for translated search.",
        ),
        (
            "approx_pident",
            vec!["--matrix", "PAM30"],
            "Approximate identity is only supported for the BLOSUM62 scoring matrix.",
        ),
    ] {
        let result = Command::new(binary)
            .arg("blastp")
            .arg("-q")
            .arg(fixtures.join("query.faa"))
            .arg("-d")
            .arg(fixtures.join("reference.faa"))
            .args(extra)
            .args(["-f", "6", fields])
            .output()
            .unwrap();
        assert_eq!(result.status.code(), Some(1));
        assert!(String::from_utf8_lossy(&result.stderr).ends_with(
            &source_startup::source_console_text(&format!("Error: {expected}\n"))
        ));
        assert!(!String::from_utf8_lossy(&result.stderr).contains("C++ FFI"));
    }
    // R19-RV-1: upstream has no unaligned value for these four fields and
    // throws "Invalid output field" in blocked runs; the port prints `-1`
    // in unaligned records (the convention of the other numeric fields) and
    // leaves the aligned rows unchanged, in blocked and single-block runs.
    for field in [
        "hspnum",
        "normalized_bitscore",
        "normalized_nident",
        "corrected_bitscore",
    ] {
        let run = |unal: &str, block: &str| {
            let output = temporary.join(format!("unal-{field}-{unal}-{block}.tsv"));
            let result = Command::new(binary)
                .arg("blastp")
                .arg("-q")
                .arg(fixtures.join("query.faa"))
                .arg("-d")
                .arg(fixtures.join("reference.faa"))
                .args([
                    "--masking",
                    "0",
                    "--max-hsps",
                    "0",
                    "--unal",
                    unal,
                    "-p1",
                    block,
                    "-f",
                    "6",
                    "qseqid",
                    "qtitle",
                    field,
                ])
                .arg("-o")
                .arg(&output)
                .output()
                .unwrap();
            assert_eq!(
                result.status.code(),
                Some(0),
                "{field} {unal} {block}: {}",
                String::from_utf8_lossy(&result.stderr)
            );
            String::from_utf8(std::fs::read(output).unwrap()).unwrap()
        };
        let aligned = run("0", "-b0.0000001");
        for block in ["-b0.0000001", "-b2"] {
            let all = run("1", block);
            let aligned_ids: std::collections::HashSet<&str> = aligned
                .lines()
                .map(|line| line.split('\t').next().unwrap())
                .collect();
            let (unaligned, rest): (Vec<&str>, Vec<&str>) = all
                .lines()
                .partition(|line| !aligned_ids.contains(line.split('\t').next().unwrap()));
            assert!(!unaligned.is_empty(), "{field} {block}: no unaligned query");
            for line in &unaligned {
                assert!(line.ends_with("\t-1"), "{field} {block}: {line}");
            }
            assert_eq!(rest.join("\n") + "\n", aligned, "{field} {block}");
        }
    }
    std::fs::remove_dir_all(temporary).unwrap();
}

#[test]
fn all_dynamic_taxonomic_rank_fields_use_database_metadata() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let fixtures = root.join("tests/data/tabular_context");
    let taxonomy = root.join("tests/data/search_blocks/taxonomy");
    let temporary =
        std::env::temp_dir().join(format!("diamond-tabular-ranks-{}", std::process::id()));
    std::fs::create_dir_all(&temporary).unwrap();
    let database = temporary.join("taxonomy.dmnd");
    let binary = env!("CARGO_BIN_EXE_diamond");
    let result = Command::new(binary)
        .args(["makedb", "--in"])
        .arg(taxonomy.join("reference.faa"))
        .arg("-d")
        .arg(&database)
        .arg("--taxonmap")
        .arg(taxonomy.join("mapping.tsv"))
        .arg("--taxonnodes")
        .arg(taxonomy.join("nodes.dmp"))
        .arg("--taxonnames")
        .arg(taxonomy.join("names.dmp"))
        .arg("-p1")
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let ranks = diamond::data::taxonomy_nodes::Rank::NAMES
        .iter()
        .skip(1)
        .map(|name| format!("s{}", name.replace(' ', "_")))
        .collect::<Vec<_>>();
    assert_eq!(ranks.len(), 48);
    for (command, extension) in [("blastp", "faa"), ("blastx", "fna")] {
        for block in ["1", "0.0000001"] {
            let expected =
                std::fs::read(fixtures.join(format!("{command}.dynamic-ranks.b{block}.tsv")))
                    .unwrap();
            assert!(!expected.is_empty());
            for (threads, memory) in [("1", "16G"), ("4", "0G")] {
                let output = temporary.join("output.tsv");
                let result = Command::new(binary)
                    .arg(command)
                    .arg("-q")
                    .arg(fixtures.join(format!("query.{extension}")))
                    .arg("-d")
                    .arg(&database)
                    .args([
                        "--masking",
                        "0",
                        "-p",
                        threads,
                        "-b",
                        block,
                        "--memory-limit",
                        memory,
                        "-f",
                        "6",
                        "qseqid",
                        "sseqid",
                    ])
                    .args(&ranks)
                    .arg("-o")
                    .arg(&output)
                    .output()
                    .unwrap();
                assert!(
                    result.status.success(),
                    "{}",
                    String::from_utf8_lossy(&result.stderr)
                );
                assert_eq!(
                    std::fs::read(output).unwrap(),
                    expected,
                    "{command}/b{block}/p{threads}"
                );
            }
        }
    }
    std::fs::remove_dir_all(temporary).unwrap();
}

#[test]
fn flat_json_preserves_source_callbacks_and_separator_quirks() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let fixtures = root.join("tests/data/tabular_context");
    let taxonomy = root.join("tests/data/search_blocks/taxonomy");
    let temporary =
        std::env::temp_dir().join(format!("diamond-json-context-{}", std::process::id()));
    std::fs::create_dir_all(&temporary).unwrap();
    let binary = env!("CARGO_BIN_EXE_diamond");
    for (name, input) in [
        ("plain", fixtures.join("reference.faa")),
        ("single", fixtures.join("single-target.faa")),
        ("taxonomy", taxonomy.join("reference.faa")),
    ] {
        let mut process = Command::new(binary);
        process
            .args(["makedb", "--in"])
            .arg(input)
            .arg("-d")
            .arg(temporary.join(format!("{name}.dmnd")))
            .arg("-p1");
        if name == "taxonomy" {
            process
                .arg("--taxonmap")
                .arg(taxonomy.join("mapping.tsv"))
                .arg("--taxonnodes")
                .arg(taxonomy.join("nodes.dmp"))
                .arg("--taxonnames")
                .arg(taxonomy.join("names.dmp"));
        }
        let result = process.output().unwrap();
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
    }
    let cases = std::fs::read_to_string(fixtures.join("json-cases.tsv")).unwrap();
    let mut checked = 0;
    for row in cases.lines() {
        let columns = row.split('\t').collect::<Vec<_>>();
        assert_eq!(columns.len(), 8);
        // Upstream JSON lacks commas at query boundaries (OUT-3) and writes
        // values unescaped (round 11 OP-1); the helper maps both.
        let mut expected = json_records::upstream_json_to_port(
            &std::fs::read(fixtures.join(format!("{}.out", columns[0]))).unwrap(),
        );
        // blastx normalized_bitscore: upstream reads another frame's self
        // score (OUT-4).
        let mask = columns[1] == "blastx";
        if mask {
            expected = json_records::mask_json_key(&expected, "normalized_bitscore");
        }
        for (threads, memory) in [("1", "16G"), ("4", "0G")] {
            let output = temporary.join("output.json");
            let mut process = Command::new(binary);
            process.arg(columns[1]).arg("-q");
            for query in columns[2].split(',') {
                process.arg(fixtures.join(query));
            }
            let result = process
                .arg("-d")
                .arg(temporary.join(format!("{}.dmnd", columns[7])))
                .args([
                    "--masking",
                    "0",
                    "--comp-based-stats",
                    columns[3],
                    "--max-hsps",
                    "0",
                    "-b",
                    columns[4],
                    "-p",
                    threads,
                    "--memory-limit",
                    memory,
                    "-f",
                    columns[5],
                ])
                .args(columns[6].split(','))
                .arg("-o")
                .arg(&output)
                .output()
                .unwrap();
            assert!(
                result.status.success(),
                "{}/p{threads}: {}",
                columns[0],
                String::from_utf8_lossy(&result.stderr)
            );
            let mut actual = std::fs::read(output).unwrap();
            if mask {
                actual = json_records::mask_json_key(&actual, "normalized_bitscore");
            }
            assert_wire(actual, &expected, &format!("{}/p{threads}", columns[0]));
            checked += 1;
        }
    }
    assert_eq!(checked, 44);
    std::fs::remove_dir_all(temporary).unwrap();
}

#[test]
fn masked_search_reports_original_subject_sequences() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let fixtures = root.join("tests/data/tabular_context");
    let temporary =
        std::env::temp_dir().join(format!("diamond-tabular-mask-{}", std::process::id()));
    std::fs::create_dir_all(&temporary).unwrap();
    let database = temporary.join("reference.dmnd");
    let binary = env!("CARGO_BIN_EXE_diamond");
    let result = Command::new(binary)
        .args(["makedb", "--in"])
        .arg(fixtures.join("masked-reference.faa"))
        .arg("-d")
        .arg(&database)
        .arg("-p1")
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    for (command, extension) in [("blastp", "faa"), ("blastx", "fna")] {
        for mask in ["1", "seg"] {
            for block in ["1", "0.0000001"] {
                let label = format!("{command}.mask{mask}.b{block}");
                for algorithm in ["0", "1"] {
                    let suffix = if algorithm == "1" { ".algo1" } else { "" };
                    let mut expected =
                        std::fs::read(fixtures.join(format!("{label}{suffix}.tsv"))).unwrap();
                    // Column 7 is normalized_bitscore; upstream blastx reads
                    // another frame's self score (OUT-4).
                    if command == "blastx" {
                        expected = json_records::mask_tsv_column(&expected, 7);
                    }
                    for (threads, memory) in [("1", "16G"), ("4", "0G")] {
                        let output = temporary.join("output.tsv");
                        let result = Command::new(binary)
                            .arg(command)
                            .arg("-q")
                            .arg(fixtures.join(format!("query.{extension}")))
                            .arg("-d")
                            .arg(&database)
                            .args([
                                "--masking",
                                mask,
                                "--max-hsps",
                                "0",
                                "--algo",
                                algorithm,
                                "-b",
                                block,
                                "-p",
                                threads,
                                "--memory-limit",
                                memory,
                                "-f",
                                "6",
                                "qseqid",
                                "sseqid",
                                "qseq",
                                "sseq",
                                "full_sseq",
                                "full_qseq",
                                "cigar",
                                "normalized_bitscore",
                                "approx_pident",
                            ])
                            .arg("-o")
                            .arg(&output)
                            .output()
                            .unwrap();
                        assert!(
                            result.status.success(),
                            "{label}: {}",
                            String::from_utf8_lossy(&result.stderr)
                        );
                        let mut actual = std::fs::read(output).unwrap();
                        if command == "blastx" {
                            actual = json_records::mask_tsv_column(&actual, 7);
                        }
                        assert_wire(actual, &expected, &format!("{label}/a{algorithm}/p{threads}"));
                    }
                }
            }
        }
    }
    std::fs::remove_dir_all(temporary).unwrap();
}
