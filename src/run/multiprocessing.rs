//! Concrete file-stack lifecycle for `run/double_indexed.cpp` multiprocessing.
//! Work records and named block files remain on disk until their actual join
//! succeeds, permitting a later `--mp-recover` process to restore in-flight work.

use std::io;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use super::double_indexed::{
    get_ref_part_file_name, STACK_ALIGN_DONE, STACK_ALIGN_TODO, STACK_ALIGN_WIP, STACK_JOIN_DONE,
    STACK_JOIN_REDO, STACK_JOIN_TODO, STACK_JOIN_WIP,
};
use crate::data::dmnd::{to_chunk, Chunk};
use crate::util::parallel::{filestack::FileStack, parallelizer::Parallelizer};

pub struct MultiprocessingQueues {
    parallelizer: Parallelizer,
    directory: PathBuf,
    errors: crate::util::io::IoErrorOwner,
}
pub struct QueryQueues {
    query: usize,
    todo: Arc<FileStack>,
    wip: Arc<FileStack>,
    done: Arc<FileStack>,
    join_todo: Arc<FileStack>,
    join_wip: Arc<FileStack>,
    join_done: Arc<FileStack>,
}

impl MultiprocessingQueues {
    pub fn new(directory: &Path) -> io::Result<Self> {
        Self::new_owned(directory, Default::default())
    }

    pub fn new_owned(directory: &Path, errors: crate::util::io::IoErrorOwner) -> io::Result<Self> {
        let mut parallelizer = Parallelizer::new_owned(errors.clone());
        errors.finish(parallelizer.init(directory))?;
        Ok(Self {
            parallelizer,
            directory: directory.into(),
            errors,
        })
    }

    pub fn query(&mut self, query: usize) -> io::Result<QueryQueues> {
        let mut open = |tag| -> io::Result<Arc<FileStack>> {
            self.parallelizer
                .create_stack_from_file(
                    tag,
                    get_ref_part_file_name(&self.directory, tag, query, ""),
                )
                .map_err(|error| self.errors.finish::<()>(Err(error)).unwrap_err())?;
            self.parallelizer
                .get_stack(tag)
                .map_err(|error| self.errors.finish::<()>(Err(error)).unwrap_err())
        };
        Ok(QueryQueues {
            query,
            todo: open(STACK_ALIGN_TODO)?,
            wip: open(STACK_ALIGN_WIP)?,
            done: open(STACK_ALIGN_DONE)?,
            join_todo: open(STACK_JOIN_TODO)?,
            join_wip: open(STACK_JOIN_WIP)?,
            join_done: open(STACK_JOIN_DONE)?,
        })
    }

    pub fn claim_reference(&self, queues: &QueryQueues) -> io::Result<Option<(String, Chunk)>> {
        if stop_exists() {
            return Ok(None);
        }
        let Some(record) = queues
            .todo
            .pop_string()
            .map_err(|error| self.errors.finish::<()>(Err(error)).unwrap_err())?
        else {
            return Ok(None);
        };
        let chunk =
            to_chunk(&record).map_err(|error| self.errors.finish::<()>(Err(error)).unwrap_err())?;
        // Logged before the chunk is listed as in progress, so that
        // `interrupted_blocks` always finds the owner of a listed chunk.
        self.parallelizer
            .log(&format!("SEARCH BEGIN {} {}", queues.query, chunk.i))
            .map_err(|error| self.errors.finish::<()>(Err(error)).unwrap_err())?;
        queues
            .wip
            .push_string(&record)
            .map_err(|error| self.errors.finish::<()>(Err(error)).unwrap_err())?;
        Ok(Some((record, chunk)))
    }

    pub fn finish_reference(
        &self,
        queues: &QueryQueues,
        record: &str,
        chunk: Chunk,
        reference_count: usize,
    ) -> io::Result<()> {
        // Source pushes the join token when the done list's line count equals
        // the chunk count, so stale or repeated entries (a rerun in a used
        // directory, a chunk redone after --mp-recover) start the join early
        // or never (UPSTREAM_BUGS.md DIAMOND-B039, round 13 SS-1). The join starts when
        // this push completes the set of distinct chunk ids instead.
        let before = queues
            .done
            .push_bytes_lines_before(record.as_bytes())
            .map_err(|error| self.errors.finish::<()>(Err(error)).unwrap_err())?;
        if completes_chunk_set(&before, chunk.i, reference_count) {
            queues
                .join_todo
                .push_string("TOKEN")
                .map_err(|error| self.errors.finish::<()>(Err(error)).unwrap_err())?;
        }
        queues
            .wip
            .remove(record)
            .map_err(|error| self.errors.finish::<()>(Err(error)).unwrap_err())?;
        self.parallelizer
            .log(&format!("SEARCH END {} {}", queues.query, chunk.i))
            .map_err(|error| self.errors.finish::<()>(Err(error)).unwrap_err())
    }

    pub fn claim_join(&self, queues: &QueryQueues) -> io::Result<Option<String>> {
        if stop_exists() {
            return Ok(None);
        }
        let Some(token) = queues
            .join_todo
            .pop_string()
            .map_err(|error| self.errors.finish::<()>(Err(error)).unwrap_err())?
        else {
            return Ok(None);
        };
        self.parallelizer
            .log(&format!("JOIN BEGIN {}", queues.query))
            .map_err(|error| self.errors.finish::<()>(Err(error)).unwrap_err())?;
        queues
            .join_wip
            .clear()
            .map_err(|error| self.errors.finish::<()>(Err(error)).unwrap_err())?;
        queues
            .join_done
            .clear()
            .map_err(|error| self.errors.finish::<()>(Err(error)).unwrap_err())?;
        queues
            .join_wip
            .push_string(&token)
            .map_err(|error| self.errors.finish::<()>(Err(error)).unwrap_err())?;
        queues
            .join_todo
            .clear()
            .map_err(|error| self.errors.finish::<()>(Err(error)).unwrap_err())?;
        Ok(Some(token))
    }

    pub fn finish_join(&self, queues: &QueryQueues, token: &str) -> io::Result<()> {
        queues
            .join_done
            .push_string(token)
            .map_err(|error| self.errors.finish::<()>(Err(error)).unwrap_err())?;
        queues
            .join_wip
            .pop_string()
            .map_err(|error| self.errors.finish::<()>(Err(error)).unwrap_err())?;
        self.parallelizer
            .log(&format!("JOIN END {}", queues.query))
            .map_err(|error| self.errors.finish::<()>(Err(error)).unwrap_err())
    }
}

/// Whether adding chunk `added` to the done list holding `before` makes the
/// distinct chunk ids cover `0..reference_count` for the first time.
fn completes_chunk_set(before: &[Vec<u8>], added: i32, reference_count: usize) -> bool {
    let mut seen = vec![false; reference_count];
    let mut mark = |i: i32| match usize::try_from(i) {
        Ok(i) if i < reference_count && !seen[i] => {
            seen[i] = true;
            true
        }
        _ => false,
    };
    let mut distinct = 0usize;
    for line in before {
        if let Ok(chunk) = crate::data::dmnd::to_chunk_bytes(line) {
            distinct += usize::from(mark(chunk.i));
        }
    }
    mark(added) && distinct + 1 == reference_count
}

/// File in `--parallel-tmpdir` written by `--mp-init` (not in the source).
pub const MANIFEST_FILE: &str = "mp_manifest";

/// Identity of the run `--mp-init` set up in a `--parallel-tmpdir`: the
/// database, its reference chunks, every query block and the options that
/// shape the work files, as ordered `key=value` lines, plus a job id that
/// changes with every `--mp-init`. The source checks nothing, so a worker
/// with another `-b`, other queries or another database, or the workers of
/// two jobs sharing one directory, silently lose results (round 25 MP-3).
/// Values are content-based rather than paths, so workers on other hosts
/// may use their own copies of the inputs.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Manifest {
    pub job: String,
    pub entries: Vec<(String, String)>,
}

/// FNV-1a, a stable hash for identity checks between processes and hosts.
#[derive(Clone, Copy, Debug)]
pub struct StableHash(u64);

impl Default for StableHash {
    fn default() -> Self {
        Self(0xcbf2_9ce4_8422_2325)
    }
}

impl StableHash {
    pub fn bytes(&mut self, bytes: &[u8]) -> &mut Self {
        for &byte in bytes {
            self.0 = (self.0 ^ u64::from(byte)).wrapping_mul(0x0000_0100_0000_01b3);
        }
        self
    }
    /// A length-prefixed field, so adjacent fields cannot run together.
    pub fn field(&mut self, bytes: &[u8]) -> &mut Self {
        self.bytes(&(bytes.len() as u64).to_le_bytes()).bytes(bytes)
    }
    pub fn finish(&self) -> String {
        format!("{:016x}", self.0)
    }
}

impl Manifest {
    pub fn path(directory: &Path) -> PathBuf {
        directory.join(MANIFEST_FILE)
    }

    pub fn push(&mut self, key: impl Into<String>, value: impl Into<String>) {
        self.entries.push((key.into(), value.into()));
    }

    pub fn get(&self, key: &str) -> Option<&str> {
        self.entries
            .iter()
            .find(|(k, _)| k == key)
            .map(|(_, v)| v.as_str())
    }

    pub fn query_block_key(query: usize) -> String {
        format!("query_block_{query}")
    }

    pub fn query_blocks(&self) -> io::Result<usize> {
        self.get("query_blocks")
            .and_then(|value| value.parse().ok())
            .ok_or_else(|| io::Error::other(format!("Invalid {MANIFEST_FILE}: no query_blocks entry")))
    }

    pub fn read(directory: &Path) -> io::Result<Option<Self>> {
        let path = Self::path(directory);
        let text = match std::fs::read(&path) {
            Ok(text) => text,
            Err(error) if error.kind() == io::ErrorKind::NotFound => return Ok(None),
            Err(error) => {
                return Err(io::Error::other(format!(
                    "Error reading file {}: {error}",
                    path.display()
                )))
            }
        };
        let mut manifest = Self::default();
        for line in String::from_utf8_lossy(&text).lines() {
            let Some((key, value)) = line.split_once('=') else {
                return Err(io::Error::other(format!(
                    "Invalid multiprocessing manifest {}",
                    path.display()
                )));
            };
            if key == "job" {
                manifest.job = value.to_owned();
            } else {
                manifest.push(key, value);
            }
        }
        Ok(Some(manifest))
    }

    /// Writes the manifest with a new job id, replacing any earlier one
    /// atomically (rename).
    pub fn write_new_job(&mut self, directory: &Path) -> io::Result<()> {
        let nanos = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map_or(0, |time| time.as_nanos());
        self.job = format!(
            "{}_{}_{nanos}",
            local_host_name().unwrap_or_default(),
            std::process::id()
        );
        let mut text = format!("job={}\n", self.job);
        for (key, value) in &self.entries {
            text.push_str(&format!("{key}={value}\n"));
        }
        let path = Self::path(directory);
        let temporary = directory.join(format!("{MANIFEST_FILE}.{}", std::process::id()));
        std::fs::write(&temporary, text)
            .and_then(|()| std::fs::rename(&temporary, &path))
            .map_err(|error| {
                io::Error::other(format!("Error writing file {}: {error}", path.display()))
            })
    }

    /// The first entry of `self` whose value in `other` differs or is
    /// missing: (key, value in other, value in self).
    pub fn first_difference<'a>(&'a self, other: &'a Self) -> Option<(&'a str, &'a str, &'a str)> {
        self.entries.iter().find_map(|(key, value)| {
            let theirs = other.get(key).unwrap_or("(none)");
            (theirs != value).then_some((key.as_str(), theirs, value.as_str()))
        })
    }

    /// Checks a worker's own value against the manifest.
    pub fn check(&self, directory: &Path, key: &str, ours: &str) -> io::Result<()> {
        let theirs = self.get(key).unwrap_or("(none)");
        if theirs == ours {
            return Ok(());
        }
        Err(io::Error::other(format!(
            "The --parallel-tmpdir {} was set up by --mp-init for a different run: {key} is \
             {theirs} there but {ours} for this worker. Run every worker with the inputs and \
             options given to --mp-init, or use a separate --parallel-tmpdir.",
            directory.display()
        )))
    }

    /// The manifest of a worker's directory, which must exist.
    pub fn require(directory: &Path) -> io::Result<Self> {
        Self::read(directory)?.ok_or_else(|| {
            io::Error::other(format!(
                "No multiprocessing run is set up in --parallel-tmpdir {} ({MANIFEST_FILE} is \
                 missing): run with --mp-init first.",
                directory.display()
            ))
        })
    }

    /// Fails when another `--mp-init` replaced the manifest since `job`.
    pub fn check_job(directory: &Path, job: &str) -> io::Result<()> {
        let current = Self::require(directory)?;
        if current.job == job {
            return Ok(());
        }
        Err(io::Error::other(format!(
            "The --parallel-tmpdir {} was set up again by another --mp-init while this worker \
             was running; its results are incomplete.",
            directory.display()
        )))
    }

    /// Whether some query block of this run has not been joined.
    pub fn unfinished(&self, directory: &Path) -> io::Result<bool> {
        for query in 0..self.query_blocks()? {
            let done = get_ref_part_file_name(directory, STACK_JOIN_DONE, query, "");
            match std::fs::metadata(&done) {
                Ok(metadata) if metadata.len() != 0 => (),
                _ => return Ok(true),
            }
        }
        Ok(false)
    }
}

/// `--mp-init` in a directory that holds another run: refused while that
/// run is unfinished, since resetting it would destroy its work.
pub fn check_reinitialization(directory: &Path, new: &Manifest) -> io::Result<()> {
    let Some(old) = Manifest::read(directory)? else {
        return Ok(());
    };
    let Some((key, _, _)) = new
        .first_difference(&old)
        .or_else(|| old.first_difference(new))
    else {
        return Ok(());
    };
    if !old.unfinished(directory)? {
        return Ok(());
    }
    Err(io::Error::other(format!(
        "The --parallel-tmpdir {} holds an unfinished multiprocessing run of different inputs \
         or options ({key} differs). Use a separate --parallel-tmpdir for each run, or delete \
         {} to discard the other run.",
        directory.display(),
        Manifest::path(directory).display()
    )))
}

/// Per reference chunk: the queries of the block with an alignment and the
/// targets returned by extension, kept for the join when `--un`, `--al` or
/// `--unaligned-targets` is set (round 25 MP-2).
pub fn aligned_file_name(directory: &Path, query: usize, chunk: usize) -> PathBuf {
    directory.join(format!("ref_aligned_{query}_{chunk}"))
}

/// Per query block, written by its join: `aux_un_<q>` and `aux_al_<q>`
/// (formatted `--un`/`--al` records) and `aux_targets_<q>` (target OIDs).
pub fn aux_piece_file_name(directory: &Path, kind: &str, query: usize) -> PathBuf {
    directory.join(format!("aux_{kind}_{query}"))
}

/// Stack of the query blocks whose auxiliary pieces have been merged into
/// the final `--un`/`--al`/`--unaligned-targets` files.
pub const STACK_AUX_DONE: &str = "aux_done";

/// Line-oriented record `q <id>` / `t <oid>` lists of an aligned file.
pub fn write_aligned_file(path: &Path, queries: &[usize], targets: &[u64]) -> io::Result<()> {
    let mut text = String::new();
    for query in queries {
        text.push_str(&format!("q {query}\n"));
    }
    for target in targets {
        text.push_str(&format!("t {target}\n"));
    }
    std::fs::write(path, text)
        .map_err(|error| io::Error::other(format!("Error writing file {}: {error}", path.display())))
}

pub fn read_aligned_file(path: &Path) -> io::Result<(Vec<usize>, Vec<u64>)> {
    let text = std::fs::read_to_string(path)
        .map_err(|error| io::Error::other(format!("Error reading file {}: {error}", path.display())))?;
    let invalid = || io::Error::other(format!("Invalid multiprocessing work file {}", path.display()));
    let (mut queries, mut targets) = (Vec::new(), Vec::new());
    for line in text.lines() {
        match line.split_once(' ') {
            Some(("q", id)) => queries.push(id.parse().map_err(|_| invalid())?),
            Some(("t", oid)) => targets.push(oid.parse().map_err(|_| invalid())?),
            _ => return Err(invalid()),
        }
    }
    Ok((queries, targets))
}

/// Work-list and block files a multiprocessing run keeps in
/// `--parallel-tmpdir`: `<stack>_<query>` for the align/join stacks and
/// `ref_block_<query>_<chunk>` / `ref_dict_<query>_<chunk>`.
fn is_run_file(name: &str) -> bool {
    let digits = |s: &str| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit());
    for stack in [
        STACK_ALIGN_TODO,
        STACK_ALIGN_WIP,
        STACK_ALIGN_DONE,
        STACK_JOIN_TODO,
        STACK_JOIN_WIP,
        STACK_JOIN_REDO,
        STACK_JOIN_DONE,
    ] {
        if let Some(rest) = name.strip_prefix(stack).and_then(|r| r.strip_prefix('_')) {
            if digits(rest) {
                return true;
            }
        }
    }
    if let Some(rest) = name.strip_prefix(STACK_AUX_DONE) {
        if rest.is_empty() {
            return true;
        }
    }
    for kind in ["un", "al", "targets"] {
        if let Some(rest) = name.strip_prefix("aux_").and_then(|r| r.strip_prefix(kind)) {
            if rest.strip_prefix('_').is_some_and(digits) {
                return true;
            }
        }
    }
    for prefix in ["ref_block_", "ref_dict_", "ref_aligned_"] {
        if let Some((query, chunk)) = name.strip_prefix(prefix).and_then(|r| r.split_once('_')) {
            if digits(query) && digits(chunk) {
                return true;
            }
        }
    }
    false
}

/// `--mp-init`: removes the work lists and block files of an earlier run from
/// `--parallel-tmpdir` before the new `align_todo` lists are written. The
/// source leaves them, so the stale done lists make a rerun skip its join
/// (empty output) or start it before all chunks exist (round 13 SS-1). The
/// `parallelizer` subdirectory (worker logs) and any other file are kept.
/// Returns the number of files removed.
pub fn reset_work_directory(directory: &Path) -> io::Result<usize> {
    let entries = match std::fs::read_dir(directory) {
        Ok(entries) => entries,
        Err(error) if error.kind() == io::ErrorKind::NotFound => return Ok(0),
        Err(error) => return Err(error),
    };
    let mut removed = 0;
    for entry in entries {
        let entry = entry?;
        let Some(name) = entry.file_name().to_str().map(str::to_owned) else {
            continue;
        };
        if is_run_file(&name) && entry.file_type()?.is_file() {
            std::fs::remove_file(entry.path())?;
            removed += 1;
        }
    }
    Ok(removed)
}

/// Work of a query block that no running worker owns, found at the end of a
/// worker (`interrupted_blocks`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Interrupted {
    /// Reference chunks listed as in progress (`align_wip_<query>`).
    Chunks { query: usize, count: usize },
    /// A join listed as in progress (`join_wip_<query>`).
    Join { query: usize },
}

/// Parallelizer log records per (query, chunk), chunk `-1` for the join:
/// workers with an open BEGIN and the number of ENDs.
#[derive(Default)]
struct LogState {
    open: Vec<String>,
    ends: usize,
}

fn read_lines(path: &Path) -> io::Result<Vec<Vec<u8>>> {
    match std::fs::read(path) {
        Ok(data) => Ok(data
            .split(|&b| b == b'\n')
            .filter(|l| !l.is_empty())
            .map(<[u8]>::to_vec)
            .collect()),
        Err(error) if error.kind() == io::ErrorKind::NotFound => Ok(Vec::new()),
        Err(error) => Err(error),
    }
}

fn read_logs(directory: &Path) -> io::Result<std::collections::HashMap<(i64, i64), LogState>> {
    let mut state: std::collections::HashMap<(i64, i64), LogState> = Default::default();
    let Ok(entries) = std::fs::read_dir(directory.join("parallelizer")) else {
        return Ok(state);
    };
    for entry in entries.flatten() {
        let name = entry.file_name().to_string_lossy().into_owned();
        let Some(id) = name.strip_prefix("log_") else {
            continue;
        };
        for line in read_lines(&entry.path())? {
            let text = String::from_utf8_lossy(&line);
            let fields: Vec<&str> = text.split(' ').skip(1).collect();
            let (phase, key) = match fields.as_slice() {
                ["SEARCH", phase, q, c, ..] => match (q.parse(), c.parse()) {
                    (Ok(q), Ok(c)) => (*phase, (q, c)),
                    _ => continue,
                },
                ["JOIN", phase, q, ..] => match q.parse() {
                    Ok(q) => (*phase, (q, -1)),
                    _ => continue,
                },
                _ => continue,
            };
            let record = state.entry(key).or_default();
            match phase {
                "BEGIN" => record.open.push(id.to_owned()),
                "END" => {
                    record.open.retain(|owner| owner != id);
                    record.ends += 1;
                }
                _ => (),
            }
        }
    }
    Ok(state)
}

/// End of a worker: query blocks whose join has not run while reference
/// chunks listed as in progress (`align_wip_<query>`), or a join listed as
/// in progress (`join_wip_<query>`), belong to no running worker, so the
/// block's output will be missing until `--mp-recover` requeues them; the
/// source reports nothing (round 13 SS-1). The owner of a chunk is the
/// worker whose parallelizer log (`log_<host>_<pid>`) holds a
/// `SEARCH BEGIN <query> <chunk>` without the matching `SEARCH END`
/// (`JOIN BEGIN/END <query>` for a join). It counts as running when it is on
/// another host (not observable) or is a live process on this host.
///
/// Other workers keep working meanwhile: a chunk that one of them finishes
/// between the reads is gone from its log's open records but still in the
/// list read. The logs are therefore read before and after the lists, and a
/// chunk counts as interrupted only when neither read shows a running owner
/// and no END for it was logged between the two reads (round 25 MP-1). A
/// claimer logs BEGIN before it lists the chunk as in progress, so a listed
/// chunk's BEGIN is always in the second read.
pub fn interrupted_blocks(directory: &Path) -> io::Result<Vec<Interrupted>> {
    let before = read_logs(directory)?;
    let mut pending = Vec::new();
    for query in 0..65_536 {
        let todo = get_ref_part_file_name(directory, STACK_ALIGN_TODO, query, "");
        if !source_file_exists(&todo) {
            break;
        }
        if !read_lines(&get_ref_part_file_name(directory, STACK_JOIN_DONE, query, ""))?.is_empty() {
            continue;
        }
        let wip = read_lines(&get_ref_part_file_name(directory, STACK_ALIGN_WIP, query, ""))?;
        let mut keys: Vec<i64> = wip
            .iter()
            .filter_map(|line| crate::data::dmnd::to_chunk_bytes(line).ok())
            .map(|chunk| i64::from(chunk.i))
            .collect();
        if !read_lines(&get_ref_part_file_name(directory, STACK_JOIN_WIP, query, ""))?.is_empty() {
            keys.push(-1);
        }
        if !keys.is_empty() {
            pending.push((query, keys));
        }
    }
    if pending.is_empty() {
        return Ok(Vec::new());
    }
    let after = read_logs(directory)?;
    let host = local_host_name();
    let own_pid = std::process::id();
    let running = |id: &str| -> bool {
        let Some((owner_host, pid)) = id.rsplit_once('_') else {
            return false;
        };
        let Ok(pid) = pid.parse::<u32>() else {
            return false;
        };
        match &host {
            Some(host) if host == owner_host => pid != own_pid && process_alive(pid),
            _ => true,
        }
    };
    let owned = |key: (i64, i64)| -> bool {
        let open_running = |state: Option<&LogState>| {
            state.is_some_and(|state| state.open.iter().any(|id| running(id)))
        };
        let ends = |state: Option<&LogState>| state.map_or(0, |state| state.ends);
        open_running(before.get(&key))
            || open_running(after.get(&key))
            || ends(after.get(&key)) > ends(before.get(&key))
    };
    let mut interrupted = Vec::new();
    for (query, keys) in pending {
        let q = query as i64;
        let chunks = keys
            .iter()
            .filter(|&&chunk| chunk >= 0 && !owned((q, chunk)))
            .count();
        if chunks != 0 {
            interrupted.push(Interrupted::Chunks {
                query,
                count: chunks,
            });
        }
        if keys.contains(&-1) && !owned((q, -1)) {
            interrupted.push(Interrupted::Join { query });
        }
    }
    Ok(interrupted)
}

#[cfg(unix)]
fn local_host_name() -> Option<String> {
    let mut hostname = [0u8; 1024];
    if unsafe { libc::gethostname(hostname.as_mut_ptr().cast(), 1023) } != 0 {
        return None;
    }
    let end = hostname.iter().position(|b| *b == 0).unwrap_or(1023);
    Some(String::from_utf8_lossy(&hostname[..end]).into_owned())
}

#[cfg(unix)]
fn process_alive(pid: u32) -> bool {
    let Ok(pid) = libc::pid_t::try_from(pid) else {
        return true;
    };
    let alive = unsafe { libc::kill(pid, 0) } == 0;
    alive || io::Error::last_os_error().raw_os_error() == Some(libc::EPERM)
}

#[cfg(windows)]
fn local_host_name() -> Option<String> {
    Some(crate::util::parallel::parallelizer::native_host_name())
}

/// A process that cannot be opened for another reason than an invalid id
/// (e.g. access denied) counts as running.
#[cfg(windows)]
fn process_alive(pid: u32) -> bool {
    use windows_sys::Win32::Foundation::{
        CloseHandle, GetLastError, ERROR_INVALID_PARAMETER, STILL_ACTIVE,
    };
    use windows_sys::Win32::System::Threading::{
        GetExitCodeProcess, OpenProcess, PROCESS_QUERY_LIMITED_INFORMATION,
    };
    // SAFETY: plain Win32 calls; the opened handle is closed exactly once.
    unsafe {
        let process = OpenProcess(PROCESS_QUERY_LIMITED_INFORMATION, 0, pid);
        if process.is_null() {
            return GetLastError() != ERROR_INVALID_PARAMETER;
        }
        let mut code = 0u32;
        let queried = GetExitCodeProcess(process, &mut code) != 0;
        CloseHandle(process);
        !queried || code == STILL_ACTIVE as u32
    }
}

// Liveness is not probed elsewhere: every owner counts as running.
#[cfg(not(any(unix, windows)))]
fn local_host_name() -> Option<String> {
    None
}

#[cfg(not(any(unix, windows)))]
fn process_alive(_pid: u32) -> bool {
    true
}

fn source_file_exists(path: &Path) -> bool {
    // Source file_exists constructs ifstream and tests good(), not stat.
    crate::util::io::source_text::SourceTextInput::open_unchecked(path).good()
}

pub fn stop_exists() -> bool {
    source_file_exists(Path::new("stop"))
}

/// Restore source-compatible alignment and join work lists without replaying
/// any completed record or deleting its named intermediate/dictionary files.
pub fn recover(directory: &Path) -> io::Result<()> {
    recover_owned(directory, &Default::default())
}

pub fn recover_owned(directory: &Path, errors: &crate::util::io::IoErrorOwner) -> io::Result<()> {
    recover_with_stop(directory, errors, Path::new("stop"))
}

fn recover_with_stop(
    directory: &Path,
    errors: &crate::util::io::IoErrorOwner,
    stop: &Path,
) -> io::Result<()> {
    for query in 0..65_536 {
        let todo_path = get_ref_part_file_name(directory, STACK_ALIGN_TODO, query, "");
        if !source_file_exists(&todo_path) {
            break;
        }
        let todo = errors.finish(FileStack::try_new_owned(todo_path, errors.clone()))?;
        let wip = errors.finish(FileStack::try_new_owned(
            get_ref_part_file_name(directory, STACK_ALIGN_WIP, query, ""),
            errors.clone(),
        ))?;
        let mut count = 0;
        while let Some(record) = wip
            .pop_string()
            .map_err(|error| errors.finish::<()>(Err(error)).unwrap_err())?
        {
            todo.push_string(&record)
                .map_err(|error| errors.finish::<()>(Err(error)).unwrap_err())?;
            count += 1;
        }
        if count != 0 {
            crate::util::log_stream::message_stream()
                .lock()
                .unwrap_or_else(|error| error.into_inner())
                .write(format!("Restored {count} align chunks for query {query}\n"))?;
        }
        let wip = errors.finish(FileStack::try_new_owned(
            get_ref_part_file_name(directory, STACK_JOIN_WIP, query, ""),
            errors.clone(),
        ))?;
        if wip
            .size()
            .map_err(|error| errors.finish::<()>(Err(error)).unwrap_err())?
            != 0
        {
            let todo = errors.finish(FileStack::try_new_owned(
                get_ref_part_file_name(directory, STACK_JOIN_TODO, query, ""),
                errors.clone(),
            ))?;
            let mut count = 0;
            while let Some(record) = wip
                .pop_string()
                .map_err(|error| errors.finish::<()>(Err(error)).unwrap_err())?
            {
                todo.push_string(&record)
                    .map_err(|error| errors.finish::<()>(Err(error)).unwrap_err())?;
                count += 1;
            }
            if count != 0 {
                crate::util::log_stream::message_stream()
                    .lock()
                    .unwrap_or_else(|error| error.into_inner())
                    .write(format!("Restored join of query {query}\n"))?;
            }
        }
    }
    if source_file_exists(stop) {
        let _ = std::fs::remove_file(crate::util::io::source_c_path(stop).as_ref());
        crate::util::log_stream::message_stream()
            .lock()
            .unwrap_or_else(|error| error.into_inner())
            .write("Removed 'stop' file\n")?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    fn root(tag: &str) -> PathBuf {
        std::env::temp_dir().join(format!(
            "diamond-mpp-{tag}-{}-{}",
            std::process::id(),
            crate::util::test_path_component()
        ))
    }

    #[test]
    fn join_starts_when_distinct_chunks_complete() {
        let done = |ids: &[i32]| -> Vec<Vec<u8>> {
            ids.iter().map(|i| format!("{i} 0 1 # query_chunk=0").into_bytes()).collect()
        };
        assert!(completes_chunk_set(&done(&[0, 2]), 1, 3));
        assert!(!completes_chunk_set(&done(&[0]), 1, 3));
        // A repeated chunk neither completes the set nor counts twice.
        assert!(!completes_chunk_set(&done(&[0, 0]), 1, 3));
        assert!(!completes_chunk_set(&done(&[0, 1, 2]), 1, 3));
        // Stale ids outside the partition are ignored.
        assert!(!completes_chunk_set(&done(&[5, 7]), 0, 3));
        assert!(completes_chunk_set(&[], 0, 1));
    }

    #[test]
    fn reset_removes_only_run_files() {
        let root = root("reset");
        std::fs::create_dir_all(root.join("parallelizer")).unwrap();
        let run = [
            "align_todo_0",
            "align_wip_12",
            "align_done_3",
            "join_todo_0",
            "join_wip_0",
            "join_redo_1",
            "join_done_0",
            "ref_block_0_21",
            "ref_dict_4_0",
            "ref_aligned_1_2",
            "aux_un_0",
            "aux_al_3",
            "aux_targets_1",
            "aux_done",
        ];
        let keep = [
            "align_todo_",
            "align_todo_x",
            "ref_block_1",
            "aux_un_",
            "aux_done_1",
            "notes.txt",
            "mp_manifest",
            "parallelizer/log_h_1",
        ];
        for name in run.iter().chain(keep.iter()) {
            std::fs::write(root.join(name), b"x\n").unwrap();
        }
        assert_eq!(reset_work_directory(&root).unwrap(), run.len());
        for name in run {
            assert!(!root.join(name).exists(), "{name}");
        }
        for name in keep {
            assert!(root.join(name).exists(), "{name}");
        }
        assert_eq!(reset_work_directory(&root.join("missing")).unwrap(), 0);
        std::fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn interrupted_blocks_ignore_live_and_remote_owners() {
        let root = root("interrupted");
        std::fs::create_dir_all(root.join("parallelizer")).unwrap();
        let path = |tag, q| get_ref_part_file_name(&root, tag, q, "");
        for q in 0..3 {
            std::fs::write(path(STACK_ALIGN_TODO, q), b"").unwrap();
        }
        // Block 0: chunk 4 owned by a dead local pid, chunk 5 by nobody.
        std::fs::write(path(STACK_ALIGN_WIP, 0), b"4 0 1\n5 1 1\n").unwrap();
        // Block 1: chunk 2 owned by a live local process (pid 1 always
        // exists on Unix, pid 4 is the Windows System process) and chunk 3
        // by a worker on another host.
        let live = if cfg!(windows) { 4 } else { 1 };
        std::fs::write(path(STACK_ALIGN_WIP, 1), b"2 0 1\n3 1 1\n").unwrap();
        // Block 2: joined already.
        std::fs::write(path(STACK_ALIGN_WIP, 2), b"0 0 1\n").unwrap();
        std::fs::write(path(STACK_JOIN_DONE, 2), b"TOKEN\n").unwrap();
        let host = local_host_name().unwrap_or_default();
        let dead = u32::MAX / 2;
        std::fs::write(
            root.join("parallelizer").join(format!("log_{host}_{dead}")),
            "1 SEARCH BEGIN 0 4\n",
        )
        .unwrap();
        std::fs::write(
            root.join("parallelizer").join(format!("log_{host}_{live}")),
            "1 SEARCH BEGIN 1 1\n2 SEARCH END 1 1\n3 SEARCH BEGIN 1 2\n",
        )
        .unwrap();
        std::fs::write(
            root.join("parallelizer").join("log_otherhost.example_77"),
            "1 SEARCH BEGIN 1 3\n",
        )
        .unwrap();
        let blocks = interrupted_blocks(&root).unwrap();
        let chunks = |query, count| Interrupted::Chunks { query, count };
        if cfg!(any(unix, windows)) {
            assert_eq!(blocks, vec![chunks(0, 2)]);
        } else {
            assert_eq!(blocks, vec![chunks(0, 1)]);
        }
        std::fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn manifest_round_trip_and_reinitialization() {
        let root = root("manifest");
        std::fs::create_dir_all(&root).unwrap();
        let mut first = Manifest::default();
        first.push("database", "10 sequences");
        first.push("query_blocks", "1");
        first.write_new_job(&root).unwrap();
        let read = Manifest::require(&root).unwrap();
        assert_eq!(read, first);
        assert!(read.check(&root, "database", "10 sequences").is_ok());
        assert!(read.check(&root, "database", "11 sequences").is_err());
        assert!(Manifest::check_job(&root, &first.job).is_ok());
        let mut other = Manifest::default();
        other.push("database", "11 sequences");
        other.push("query_blocks", "1");
        // Unfinished (block 0 not joined): refused; identical: allowed.
        assert!(check_reinitialization(&root, &other).is_err());
        assert!(check_reinitialization(&root, &first).is_ok());
        std::fs::write(get_ref_part_file_name(&root, STACK_JOIN_DONE, 0, ""), b"TOKEN\n").unwrap();
        assert!(check_reinitialization(&root, &other).is_ok());
        other.write_new_job(&root).unwrap();
        assert!(Manifest::check_job(&root, &first.job).is_err());
        std::fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn recovery_of_absent_work_directory_creates_nothing() {
        let root = root("absent");
        recover_with_stop(
            &root.join("nested"),
            &Default::default(),
            &root.join("stop"),
        )
        .unwrap();
        assert!(!root.exists());
    }

    #[test]
    fn recovery_restores_only_inflight_reference_and_join_records() {
        let root = root("restore");
        std::fs::create_dir(&root).unwrap();
        let path = |tag| get_ref_part_file_name(&root, tag, 0, "");
        let todo = FileStack::try_new(path(STACK_ALIGN_TODO)).unwrap();
        todo.push_string("0 0 1").unwrap();
        let wip = FileStack::try_new(path(STACK_ALIGN_WIP)).unwrap();
        wip.push_string("1 1 1").unwrap();
        wip.push_string("2 2 1").unwrap();
        let join = FileStack::try_new(path(STACK_JOIN_WIP)).unwrap();
        join.push_string("TOKEN").unwrap();
        let done = path(STACK_ALIGN_DONE);
        std::fs::write(&done, b"already completed\n").unwrap();
        let stop = root.join("stop");
        std::fs::write(&stop, []).unwrap();
        recover_with_stop(&root, &Default::default(), &stop).unwrap();
        assert_eq!(todo.pop_string().unwrap().as_deref(), Some("1 1 1"));
        assert_eq!(todo.pop_string().unwrap().as_deref(), Some("2 2 1"));
        assert_eq!(todo.pop_string().unwrap().as_deref(), Some("0 0 1"));
        assert_eq!(todo.pop_string().unwrap(), None);
        assert_eq!(wip.size().unwrap(), 0);
        assert_eq!(join.size().unwrap(), 0);
        let restored_join = FileStack::try_new(path(STACK_JOIN_TODO)).unwrap();
        assert_eq!(
            restored_join.pop_string().unwrap().as_deref(),
            Some("TOKEN")
        );
        assert_eq!(std::fs::read(done).unwrap(), b"already completed\n");
        assert!(!stop.exists());
        assert!(!get_ref_part_file_name(&root, STACK_ALIGN_TODO, 1, "").exists());
        drop((todo, wip, join, restored_join));
        std::fs::remove_dir_all(root).unwrap();
    }
}
