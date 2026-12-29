//! Round 11 audit regressions exercised through the executable.

#[path = "support/source_startup.rs"]
mod source_startup;

use source_startup::source_file_stdout_text as stdout_text;
use std::collections::BTreeMap;
use std::fs::File;
use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};

struct WorkDir(PathBuf);

impl WorkDir {
    fn new(label: &str) -> Self {
        let directory =
            std::env::temp_dir().join(format!("diamond-round11-{label}-{}", std::process::id()));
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

fn data(name: &str) -> String {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/round11")
        .join(name)
        .to_str()
        .unwrap()
        .to_string()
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

// ---------------------------------------------------------------------------
// Minimal RFC 8259 parser (no serde_json in the dependency tree).

#[derive(Debug, Clone, PartialEq)]
enum Json {
    Null,
    Bool(bool),
    Number(f64),
    String(String),
    Array(Vec<Json>),
    Object(BTreeMap<String, Json>),
}

struct Parser<'a> {
    s: &'a [u8],
    i: usize,
}

impl Parser<'_> {
    fn parse_document(text: &[u8]) -> Result<Json, String> {
        // JSON text is UTF-8.
        std::str::from_utf8(text).map_err(|e| format!("not UTF-8: {e}"))?;
        let mut p = Parser { s: text, i: 0 };
        let value = p.value()?;
        p.ws();
        if p.i != p.s.len() {
            return Err(format!("trailing bytes at {}", p.i));
        }
        Ok(value)
    }
    fn err<T>(&self, what: &str) -> Result<T, String> {
        let from = self.i.saturating_sub(20);
        let to = (self.i + 20).min(self.s.len());
        Err(format!(
            "{what} at byte {}: {:?}",
            self.i,
            String::from_utf8_lossy(&self.s[from..to])
        ))
    }
    fn ws(&mut self) {
        while self.i < self.s.len() && matches!(self.s[self.i], b' ' | b'\t' | b'\n' | b'\r') {
            self.i += 1;
        }
    }
    fn eat(&mut self, c: u8) -> Result<(), String> {
        self.ws();
        if self.s.get(self.i) == Some(&c) {
            self.i += 1;
            Ok(())
        } else {
            self.err(&format!("expected {:?}", c as char))
        }
    }
    fn value(&mut self) -> Result<Json, String> {
        self.ws();
        match self.s.get(self.i) {
            Some(b'{') => {
                self.i += 1;
                let mut map = BTreeMap::new();
                self.ws();
                if self.s.get(self.i) == Some(&b'}') {
                    self.i += 1;
                    return Ok(Json::Object(map));
                }
                loop {
                    self.ws();
                    let key = match self.value()? {
                        Json::String(key) => key,
                        _ => return self.err("object key is not a string"),
                    };
                    self.eat(b':')?;
                    let value = self.value()?;
                    map.insert(key, value);
                    self.ws();
                    match self.s.get(self.i) {
                        Some(b',') => self.i += 1,
                        Some(b'}') => {
                            self.i += 1;
                            return Ok(Json::Object(map));
                        }
                        _ => return self.err("expected ',' or '}'"),
                    }
                }
            }
            Some(b'[') => {
                self.i += 1;
                let mut items = Vec::new();
                self.ws();
                if self.s.get(self.i) == Some(&b']') {
                    self.i += 1;
                    return Ok(Json::Array(items));
                }
                loop {
                    items.push(self.value()?);
                    self.ws();
                    match self.s.get(self.i) {
                        Some(b',') => self.i += 1,
                        Some(b']') => {
                            self.i += 1;
                            return Ok(Json::Array(items));
                        }
                        _ => return self.err("expected ',' or ']'"),
                    }
                }
            }
            Some(b'"') => {
                self.i += 1;
                let mut out: Vec<u16> = Vec::new();
                let mut bytes = Vec::new();
                loop {
                    let Some(&c) = self.s.get(self.i) else {
                        return self.err("unterminated string");
                    };
                    self.i += 1;
                    match c {
                        b'"' => break,
                        0..=0x1f => return self.err("raw control character in string"),
                        b'\\' => {
                            let Some(&e) = self.s.get(self.i) else {
                                return self.err("unterminated escape");
                            };
                            self.i += 1;
                            let unit = match e {
                                b'"' => '"' as u16,
                                b'\\' => '\\' as u16,
                                b'/' => '/' as u16,
                                b'b' => 8,
                                b'f' => 12,
                                b'n' => 10,
                                b'r' => 13,
                                b't' => 9,
                                b'u' => {
                                    let hex = self
                                        .s
                                        .get(self.i..self.i + 4)
                                        .and_then(|h| std::str::from_utf8(h).ok())
                                        .and_then(|h| u16::from_str_radix(h, 16).ok());
                                    let Some(unit) = hex else {
                                        return self.err("bad \\u escape");
                                    };
                                    self.i += 4;
                                    unit
                                }
                                _ => return self.err("bad escape"),
                            };
                            out.extend(String::from_utf8(std::mem::take(&mut bytes)).unwrap().encode_utf16());
                            out.push(unit);
                        }
                        _ => bytes.push(c),
                    }
                }
                out.extend(String::from_utf8(bytes).unwrap().encode_utf16());
                match String::from_utf16(&out) {
                    Ok(text) => Ok(Json::String(text)),
                    Err(_) => self.err("unpaired surrogate"),
                }
            }
            Some(b't') if self.s[self.i..].starts_with(b"true") => {
                self.i += 4;
                Ok(Json::Bool(true))
            }
            Some(b'f') if self.s[self.i..].starts_with(b"false") => {
                self.i += 5;
                Ok(Json::Bool(false))
            }
            Some(b'n') if self.s[self.i..].starts_with(b"null") => {
                self.i += 4;
                Ok(Json::Null)
            }
            Some(b'-' | b'0'..=b'9') => {
                let start = self.i;
                if self.s[self.i] == b'-' {
                    self.i += 1;
                }
                match self.s.get(self.i) {
                    Some(b'0') => self.i += 1,
                    Some(b'1'..=b'9') => {
                        while self.s.get(self.i).is_some_and(u8::is_ascii_digit) {
                            self.i += 1;
                        }
                    }
                    _ => return self.err("bad number"),
                }
                if self.s.get(self.i) == Some(&b'.') {
                    self.i += 1;
                    if !self.s.get(self.i).is_some_and(u8::is_ascii_digit) {
                        return self.err("bad fraction");
                    }
                    while self.s.get(self.i).is_some_and(u8::is_ascii_digit) {
                        self.i += 1;
                    }
                }
                if matches!(self.s.get(self.i), Some(b'e' | b'E')) {
                    self.i += 1;
                    if matches!(self.s.get(self.i), Some(b'+' | b'-')) {
                        self.i += 1;
                    }
                    if !self.s.get(self.i).is_some_and(u8::is_ascii_digit) {
                        return self.err("bad exponent");
                    }
                    while self.s.get(self.i).is_some_and(u8::is_ascii_digit) {
                        self.i += 1;
                    }
                }
                let text = std::str::from_utf8(&self.s[start..self.i]).unwrap();
                Ok(Json::Number(text.parse().unwrap()))
            }
            _ => self.err("expected a value"),
        }
    }
}

fn parse_json(bytes: &[u8]) -> Json {
    Parser::parse_document(bytes).unwrap_or_else(|e| {
        panic!("invalid JSON: {e}\n{}", String::from_utf8_lossy(bytes))
    })
}

fn records(document: &Json) -> Vec<&BTreeMap<String, Json>> {
    let Json::Array(items) = document else {
        panic!("top level is not an array: {document:?}");
    };
    items
        .iter()
        .map(|item| match item {
            Json::Object(map) => map,
            other => panic!("record is not an object: {other:?}"),
        })
        .collect()
}

fn s(text: &str) -> Json {
    Json::String(text.to_string())
}

fn strings(items: &[&str]) -> Json {
    Json::Array(items.iter().map(|x| s(x)).collect())
}

const SEQ: &str = "FHPCQVVWQTHDQWQDDDVMCWERWCKWPCICCELQFVEWLSFEVWHNEDTWFTSSVWHFRNLIGDVDWFESSRLYCEHQHPQSQNDYWMMHSWRDVKSICLWNLPNARNGYESCHYLFIPNDFRPVKFVVKQNRIFDGFKIASWSKMAAQCNTWAQTYCRVHPPPESPCHPHRGEVYEEWEWYDSNYKDHYAFKNQNSEEMSSSKEFVFDSGIAHANFVAKLVK";

/// Database with taxonomy: A1/A2 (one sequence, two titles) mapped to two
/// species, A3 (title with `"` and `\`) unmapped.
fn taxonomy_db(dir: &WorkDir) -> String {
    let nodes = "1\t|\t1\t|\tno rank\t|\t\n2\t|\t1\t|\tsuperkingdom\t|\t\n3\t|\t2\t|\tkingdom\t|\t\n4\t|\t3\t|\tphylum\t|\t\n5\t|\t4\t|\tclass\t|\t\n6\t|\t5\t|\tgenus\t|\t\n7\t|\t6\t|\tspecies\t|\t\n9\t|\t4\t|\tclass\t|\t\n10\t|\t9\t|\tspecies\t|\t\n";
    let names = "1\t|\troot\t|\t\t|\tscientific name\t|\n2\t|\tBacteria\t|\t\t|\tscientific name\t|\n3\t|\tK \"one\"\t|\t\t|\tscientific name\t|\n4\t|\tPhylum A\t|\t\t|\tscientific name\t|\n5\t|\tClass A\t|\t\t|\tscientific name\t|\n6\t|\tGenus a\t|\t\t|\tscientific name\t|\n7\t|\tGenus a sp1\t|\t\t|\tscientific name\t|\n9\t|\tClass B\t|\t\t|\tscientific name\t|\n10\t|\tsp B\t|\t\t|\tscientific name\t|\n";
    std::fs::write(dir.join("nodes.dmp"), nodes).unwrap();
    std::fs::write(dir.join("names.dmp"), names).unwrap();
    std::fs::write(dir.join("tm.tsv"), "accession.version\ttaxid\nA1\t7\nA2\t10\n").unwrap();
    let mut fasta = Vec::new();
    fasta.extend_from_slice(b">A1 first\x01A2 second\n");
    fasta.extend_from_slice(&SEQ.as_bytes()[..100]);
    fasta.extend_from_slice(b"\n>A3 \"quoted\" back\\slash\n");
    fasta.extend_from_slice(&SEQ.as_bytes()[..100]);
    fasta.push(b'\n');
    std::fs::write(dir.join("r.faa"), fasta).unwrap();
    run_ok(
        dir.path(),
        &[
            "makedb", "--in", "r.faa", "-d", "db", "--taxonmap", "tm.tsv", "--taxonnodes",
            "nodes.dmp", "--taxonnames", "names.dmp", "--quiet",
        ],
    );
    dir.join("db.dmnd").to_str().unwrap().to_string()
}

const JSON_FIELDS: &[&str] = &[
    "qseqid", "qtitle", "sseqid", "stitle", "staxids", "sscinames", "sskingdoms", "skingdoms",
    "sphylums", "sallseqid", "salltitles", "slineages", "score",
];

/// OP-1: `-f 104` is valid JSON: string values are escaped (RFC 8259,
/// control characters as \u00XX, stray non-UTF-8 bytes as Latin-1), taxon
/// name lists are quoted string arrays, `staxids` is a numeric array and an
/// unmapped target gives empty arrays. Upstream writes all of these raw.
#[test]
fn json_output_is_valid_json() {
    let dir = WorkDir::new("json");
    let db = taxonomy_db(&dir);
    let mut query = Vec::new();
    query.extend_from_slice(b">q \"t\"\tx\x02y\xff\n");
    query.extend_from_slice(SEQ.as_bytes());
    query.push(b'\n');
    std::fs::write(dir.join("q.faa"), query).unwrap();
    let mut args = vec!["blastp", "-q", "q.faa", "-d", &db, "-p", "1", "--quiet", "-f", "104"];
    args.extend_from_slice(JSON_FIELDS);
    let out = run_ok(dir.path(), &args);
    let document = parse_json(&out);
    let records = records(&document);
    assert_eq!(records.len(), 2);
    let by_target = |id: &str| {
        *records
            .iter()
            .find(|r| r["sseqid"] == s(id))
            .unwrap_or_else(|| panic!("no record for {id}"))
    };
    let a1 = by_target("A1");
    assert_eq!(a1["qseqid"], s("q"));
    assert_eq!(a1["qtitle"], s("q \"t\"\tx\u{2}y\u{ff}"));
    assert_eq!(a1["stitle"], s("A1 first"));
    assert_eq!(a1["staxids"], Json::Array(vec![Json::Number(7.0), Json::Number(10.0)]));
    assert_eq!(a1["sscinames"], strings(&["Genus a sp1", "sp B"]));
    assert_eq!(a1["sskingdoms"], strings(&["Bacteria"]));
    assert_eq!(a1["skingdoms"], strings(&["K \"one\""]));
    assert_eq!(a1["sphylums"], strings(&["Phylum A"]));
    assert_eq!(a1["sallseqid"], strings(&["A1", "A2"]));
    assert_eq!(a1["salltitles"], strings(&["A1 first", "A2 second"]));
    assert_eq!(
        a1["slineages"],
        Json::Array(vec![
            strings(&["Bacteria", "K \"one\"", "Phylum A", "Class A", "Genus a", "Genus a sp1"]),
            strings(&["Bacteria", "K \"one\"", "Phylum A", "Class B", "sp B"]),
        ])
    );
    let a3 = by_target("A3");
    assert_eq!(a3["stitle"], s("A3 \"quoted\" back\\slash"));
    assert_eq!(a3["salltitles"], strings(&["A3 \"quoted\" back\\slash"]));
    for field in ["staxids", "sscinames", "sskingdoms", "skingdoms", "sphylums", "slineages"] {
        assert_eq!(a3[field], Json::Array(Vec::new()), "{field}");
    }
    // Values without special characters keep upstream's bytes.
    let text = String::from_utf8_lossy(&out);
    for line in [
        "\t\"sseqid\":\"A1\",\n",
        "\t\"stitle\":\"A1 first\",\n",
        "\t\"sskingdoms\":[\"Bacteria\"],\n",
        "\t\"sallseqid\":[\"A1\",\"A2\"],\n",
    ] {
        let line = stdout_text(line);
        assert!(text.contains(&line), "{line:?} missing in\n{text}");
    }
    assert!(
        text.contains(&stdout_text("\t\"qtitle\":\"q \\\"t\\\"\\u0009x\\u0002y\\u00ff\",\n")),
        "{text}"
    );
}

/// OP-1: blocked search with `--unal 1` wrote a tabular line for an
/// unaligned query inside the JSON (upstream does too); the record stream is
/// now valid JSON, as in the unblocked search.
#[test]
fn json_with_unaligned_queries_in_blocked_search_is_valid() {
    let dir = WorkDir::new("json-unal");
    // More than one 10k-letter reference block (`-b 0.00001`).
    let mut state = 0x2545_f491_u64;
    let mut fasta = String::new();
    for i in 0..100 {
        fasta.push_str(&format!(">r{i}\n"));
        for _ in 0..200 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            fasta.push(b"ACDEFGHIKLMNPQRSTVWY"[(state >> 33) as usize % 20] as char);
        }
        fasta.push('\n');
    }
    fasta.push_str(&format!(">hitref\n{SEQ}\n"));
    std::fs::write(dir.join("db.faa"), fasta).unwrap();
    let db = "db.faa".to_string();
    let mut query = String::new();
    query.push_str(">nohit\nWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWW\n");
    query.push_str(&format!(">hit\n{SEQ}\n"));
    std::fs::write(dir.join("q.faa"), query).unwrap();
    let blocked = run_ok(
        dir.path(),
        &[
            "blastp", "-q", "q.faa", "-d", &db, "-p", "1", "--quiet", "-f", "104", "qseqid",
            "sseqid", "--unal", "1", "-b", "0.00001",
        ],
    );
    let plain = run_ok(
        dir.path(),
        &[
            "blastp", "-q", "q.faa", "-d", &db, "-p", "1", "--quiet", "-f", "104", "qseqid",
            "sseqid", "--unal", "1",
        ],
    );
    let document = parse_json(&blocked);
    let records = records(&document);
    assert!(!records.is_empty());
    assert!(records.iter().all(|r| r["qseqid"] == s("hit")));
    assert!(!String::from_utf8_lossy(&blocked).contains("nohit"));
    assert_eq!(blocked, plain);
}

/// OP-2: `-f 100` without `-o` writes the DAA to standard output when that
/// is a regular file (upstream does the same); on a pipe it fails with a
/// clear error before writing (upstream: "Error calling ftell." at the end).
#[test]
fn daa_goes_to_seekable_stdout() {
    let dir = WorkDir::new("daa-stdout");
    std::fs::write(dir.join("q.faa"), format!(">q\n{SEQ}\n")).unwrap();
    std::fs::write(dir.join("r.faa"), format!(">r1\n{}\n>r2\n{}\n", &SEQ[..120], &SEQ[30..])).unwrap();
    let search = ["blastp", "-q", "q.faa", "-d", "r.faa", "-p", "1", "--quiet", "-f", "100"];
    let status = Command::new(env!("CARGO_BIN_EXE_diamond"))
        .current_dir(dir.path())
        .args(search)
        .stdout(Stdio::from(File::create(dir.join("stdout.daa")).unwrap()))
        .status()
        .unwrap();
    assert!(status.success());
    let mut named = search.to_vec();
    named.extend_from_slice(&["-o", "named.daa"]);
    run_ok(dir.path(), &named);
    assert_eq!(
        std::fs::read(dir.join("stdout.daa")).unwrap(),
        std::fs::read(dir.join("named.daa")).unwrap()
    );
    let view = run_ok(dir.path(), &["view", "-a", "stdout.daa", "--quiet"]);
    assert_eq!(view, run_ok(dir.path(), &["view", "-a", "named.daa", "--quiet"]));
    assert_eq!(String::from_utf8_lossy(&view).lines().count(), 2);

    let piped = diamond(dir.path(), &search);
    assert!(!piped.status.success());
    let stderr = String::from_utf8_lossy(&piped.stderr);
    assert!(stderr.contains("Error: DAA output to standard output requires"), "{stderr}");
    assert!(!stderr.contains("panicked"), "{stderr}");
}

/// R11-RV-1: an `--ext global` target whose DP exceeds `max_swipe_dp` (1M
/// cells) got the semi-global score with score-only/coordinate fields (626)
/// and a local alignment with traceback fields (688). Every field set now
/// reports the semi-global traceback (627, the score of the printed
/// alignment), as for smaller targets.
#[test]
fn semi_global_score_of_large_dp_target_does_not_depend_on_fields() {
    let dir = WorkDir::new("sg-big");
    let (query, target) = (data("q3.faa"), data("t3_2.faa"));
    let base = [
        "blastp", "-q", &query, "-d", &target, "-p", "1", "--quiet", "--ext", "global",
        "--very-sensitive", "--comp-based-stats", "0", "-f", "6", "qseqid", "sseqid", "score",
    ];
    let mut seen = Vec::new();
    for extra in [
        &[][..],
        &["qstart", "qend", "sstart", "send"][..],
        &["qstart", "qend", "sstart", "send", "pident"][..],
        &["qstart", "qend", "sstart", "send", "btop"][..],
    ] {
        let mut args = base.to_vec();
        args.extend_from_slice(extra);
        let out = String::from_utf8(run_ok(dir.path(), &args)).unwrap();
        let fields: Vec<String> = out.trim_end().split('\t').map(str::to_string).collect();
        assert_eq!(fields[..3], ["q3", "t3_2", "627"], "{extra:?}: {out}");
        if fields.len() >= 7 {
            seen.push(fields[3..7].to_vec());
        }
    }
    assert!(seen.windows(2).all(|w| w[0] == w[1]), "{seen:?}");
    assert_eq!(seen[0], ["1880", "3000", "5456", "8223"]);
}
