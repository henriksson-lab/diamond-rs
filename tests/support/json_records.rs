//! Upstream `-f 104` fixtures are not valid JSON: upstream separates records
//! only when `hit_num != 0` (plus a ',' between some join tasks). The port
//! writes exactly one comma between consecutive records (OUT-3). This maps an
//! upstream fixture to the port's bytes; record contents are left untouched.

/// Rewrites every record boundary (`\t}` + commas + `\n\t{`) to `\t},\n\t{`,
/// drops commas before the first record (`[` + commas + `\n\t{`) and after the
/// last one (`\t}` + commas + `\n]`).
#[allow(dead_code)]
pub fn upstream_json_to_port(bytes: &[u8]) -> Vec<u8> {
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

/// Upstream blastx `normalized_bitscore` reads the self score of another
/// query/frame (OUT-4, see UPSTREAM_BUGS.md); the port uses the HSP's own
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
