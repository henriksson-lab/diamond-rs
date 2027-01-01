//! Upstream `-f 104` fixtures are not valid JSON: upstream separates records
//! only when `hit_num != 0` (plus a ',' between some join tasks). The port
//! writes exactly one comma between consecutive records (OUT-3). Upstream
//! also writes string values and taxon name lists unescaped/malformed; the
//! port writes valid JSON values (round 11, OP-1). This maps an upstream
//! fixture to the port's bytes.

/// Rewrites every record boundary (`\t}` + commas + `\n\t{`) to `\t},\n\t{`,
/// drops commas before the first record (`[` + commas + `\n\t{`) and after the
/// last one (`\t}` + commas + `\n]`).
#[allow(dead_code)]
pub fn upstream_json_to_port(bytes: &[u8]) -> Vec<u8> {
    upstream_json_values_to_port(&upstream_json_commas_to_port(strip_upstream_json_header(bytes)))
}

/// Upstream writes `--header` lines before the JSON `[`; the port writes no
/// header in JSON mode (round 12, R12-RV-3). Drops everything before the
/// first line that starts with `[`.
fn strip_upstream_json_header(bytes: &[u8]) -> &[u8] {
    let start = (0..bytes.len())
        .find(|&i| bytes[i] == b'[' && (i == 0 || bytes[i - 1] == b'\n'))
        .unwrap_or(0);
    &bytes[start..]
}

fn upstream_json_commas_to_port(bytes: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(bytes.len() + 64);
    let mut i = 0;
    while i < bytes.len() {
        let at_record_end = bytes[i..].starts_with(b"\t}");
        let at_header_end = bytes[i] == b'[';
        if at_record_end || at_header_end {
            let head = if at_record_end { 2 } else { 1 };
            let mut j = i + head;
            while j < bytes.len() && bytes[j] == b',' {
                j += 1;
            }
            let rest = &bytes[j..];
            out.extend_from_slice(&bytes[i..i + head]);
            if rest.starts_with(b"\n\t{") {
                if at_record_end {
                    out.push(b',');
                }
                i = j;
                continue;
            }
            if at_record_end && rest.starts_with(b"\n]") {
                i = j;
                continue;
            }
            // Not a boundary: keep the original bytes.
            out.extend_from_slice(&bytes[i + head..j]);
            i = j;
            continue;
        }
        out.push(bytes[i]);
        i += 1;
    }
    out
}

/// RFC 8259 string body, as `diamond::output::format::json_escape_bytes`.
fn escape(bytes: &[u8], out: &mut Vec<u8>) {
    let mut rest = bytes;
    let hex = |byte: u8, out: &mut Vec<u8>| {
        out.extend_from_slice(format!("\\u{byte:04x}").as_bytes());
    };
    loop {
        let (valid, bad) = match std::str::from_utf8(rest) {
            Ok(_) => (rest, &b""[..]),
            Err(e) => {
                let (valid, after) = rest.split_at(e.valid_up_to());
                (valid, &after[..e.error_len().unwrap_or(after.len())])
            }
        };
        for &byte in valid {
            match byte {
                b'"' => out.extend_from_slice(b"\\\""),
                b'\\' => out.extend_from_slice(b"\\\\"),
                0..=0x1f => hex(byte, out),
                _ => out.push(byte),
            }
        }
        for &byte in bad {
            hex(byte, out);
        }
        rest = &rest[valid.len() + bad.len()..];
        if rest.is_empty() {
            return;
        }
    }
}

fn quoted_list(names: &[&[u8]], out: &mut Vec<u8>) {
    out.push(b'[');
    for (i, name) in names.iter().enumerate() {
        if i > 0 {
            out.push(b',');
        }
        out.push(b'"');
        escape(name, out);
        out.push(b'"');
    }
    out.push(b']');
}

fn split<'a>(bytes: &'a [u8], separator: &[u8]) -> Vec<&'a [u8]> {
    let mut parts = Vec::new();
    let mut rest = bytes;
    while let Some(at) = rest.windows(separator.len()).position(|w| w == separator) {
        parts.push(&rest[..at]);
        rest = &rest[at + separator.len()..];
    }
    parts.push(rest);
    parts
}

const STRING_KEYS: &[&str] = &[
    "qseqid", "sseqid", "qseq", "sseq", "btop", "stitle", "qtitle", "full_sseq", "qqual",
    "full_qqual", "full_qseq", "qseq_gapped", "sseq_gapped", "qstrand", "cigar",
    "full_qseq_mate", "qseq_translated",
];

/// Rewrites the record values upstream writes raw (one `\t"key":value`
/// line per field): string bodies are escaped; `staxids` uses `,`; taxon name
/// lists become quoted, escaped string arrays (`[N/A]` becomes `[]`);
/// `sallseqid`/`salltitles` elements and `slineages` names are escaped.
fn upstream_json_values_to_port(bytes: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(bytes.len() + 64);
    let mut in_lineages = false;
    for line in bytes.split_inclusive(|&b| b == b'\n') {
        let (body, newline) = match line.last() {
            Some(b'\n') => (&line[..line.len() - 1], &b"\n"[..]),
            _ => (line, &b""[..]),
        };
        if in_lineages {
            // `\t\t["A", "B"]` lines, then `\t]`.
            if body.starts_with(b"\t\t[\"") {
                let close = body.iter().rposition(|&b| b == b']').unwrap();
                let names = split(&body[4..close - 1], b"\", \"");
                out.extend_from_slice(b"\t\t[");
                for (i, name) in names.iter().enumerate() {
                    if i > 0 {
                        out.extend_from_slice(b", ");
                    }
                    out.push(b'"');
                    escape(name, &mut out);
                    out.push(b'"');
                }
                out.extend_from_slice(&body[close..]);
                out.extend_from_slice(newline);
                continue;
            }
            in_lineages = false;
        }
        let rewritten = body
            .strip_prefix(b"\t\"")
            .and_then(|rest| {
                let colon = rest.windows(2).position(|w| w == b"\":")?;
                Some((&rest[..colon], &rest[colon + 2..]))
            })
            .and_then(|(key, value)| {
                let key = std::str::from_utf8(key).ok()?;
                let (value, comma) = match value.strip_suffix(b",") {
                    Some(v) if !(STRING_KEYS.contains(&key) && !v.ends_with(b"\"")) => (v, &b","[..]),
                    _ => (value, &b""[..]),
                };
                let mut new = Vec::new();
                if key == "slineages" {
                    in_lineages = value == b" [";
                    return None;
                } else if STRING_KEYS.contains(&key) {
                    let inner = value.strip_prefix(b"\"")?.strip_suffix(b"\"")?;
                    new.push(b'"');
                    escape(inner, &mut new);
                    new.push(b'"');
                } else if key == "staxids" {
                    new = value.iter().map(|&b| if b == b';' { b',' } else { b }).collect();
                } else if key == "sallseqid" || key == "sallacc" || key == "salltitles" {
                    let inner = value.strip_prefix(b"[\"")?.strip_suffix(b"\"]")?;
                    quoted_list(&split(inner, b"\",\""), &mut new);
                } else if value.starts_with(b"[") && value.ends_with(b"]") && key.starts_with('s') {
                    // sscinames/sskingdoms (`"A"",B"`), skingdoms/sphylums and
                    // the dynamic rank fields (`A;B`), `N/A` when empty.
                    let inner = &value[1..value.len() - 1];
                    let names = if inner == b"N/A" || inner.is_empty() {
                        Vec::new()
                    } else if key == "sscinames" || key == "sskingdoms" {
                        split(inner.strip_prefix(b"\"")?.strip_suffix(b"\"")?, b"\"\",")
                    } else {
                        split(inner, b";")
                    };
                    quoted_list(&names, &mut new);
                } else {
                    return None;
                }
                let mut line = b"\t\"".to_vec();
                line.extend_from_slice(key.as_bytes());
                line.extend_from_slice(b"\":");
                line.extend_from_slice(&new);
                line.extend_from_slice(comma);
                Some(line)
            });
        match rewritten {
            Some(line) => out.extend_from_slice(&line),
            None => out.extend_from_slice(body),
        }
        out.extend_from_slice(newline);
    }
    out
}

/// Upstream blastx `normalized_bitscore` reads the self score of another
/// query/frame (OUT-4, see UPSTREAM_BUGS.md DIAMOND-B069); the port uses the HSP's own
/// frame. Fixtures recorded from upstream therefore pin wrong values for
/// blastx. These helpers blank that one field on both sides so every other
/// byte is still compared.
#[allow(dead_code)]
pub fn mask_tsv_column(bytes: &[u8], column: usize) -> Vec<u8> {
    let mut out = Vec::with_capacity(bytes.len());
    for line in bytes.split_inclusive(|&b| b == b'\n') {
        if line.starts_with(b"#") {
            out.extend_from_slice(line);
            continue;
        }
        let (body, newline) = match line.last() {
            Some(b'\n') => (&line[..line.len() - 1], &b"\n"[..]),
            _ => (line, &b""[..]),
        };
        for (index, cell) in body.split(|&b| b == b'\t').enumerate() {
            if index > 0 {
                out.push(b'\t');
            }
            out.extend_from_slice(if index == column { b"*" } else { cell });
        }
        out.extend_from_slice(newline);
    }
    out
}

/// JSON counterpart of `mask_tsv_column`: blanks the value of `"key":`.
#[allow(dead_code)]
pub fn mask_json_key(bytes: &[u8], key: &str) -> Vec<u8> {
    let needle = format!("\"{key}\":");
    let needle = needle.as_bytes();
    let mut out = Vec::with_capacity(bytes.len());
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i..].starts_with(needle) {
            out.extend_from_slice(needle);
            i += needle.len();
            while i < bytes.len() && !matches!(bytes[i], b',' | b'\n') {
                i += 1;
            }
            out.push(b'*');
            continue;
        }
        out.push(bytes[i]);
        i += 1;
    }
    out
}
