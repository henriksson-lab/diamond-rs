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
        queues
            .wip
            .push_string(&record)
            .map_err(|error| self.errors.finish::<()>(Err(error)).unwrap_err())?;
        let chunk =
            to_chunk(&record).map_err(|error| self.errors.finish::<()>(Err(error)).unwrap_err())?;
        self.parallelizer
            .log(&format!("SEARCH BEGIN {} {}", queues.query, chunk.i))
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
        // or never (UPSTREAM_BUGS.md, round 13 SS-1). The join starts when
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
    for prefix in ["ref_block_", "ref_dict_"] {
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

/// End of a worker: query blocks whose join has not run while reference
/// chunks listed as in progress (`align_wip_<query>`) belong to no running
/// worker, so the block's output will be missing until `--mp-recover`
/// requeues them; the source reports nothing (round 13 SS-1). A chunk's
/// worker is the one whose parallelizer log (`log_<host>_<pid>`) holds a
/// `SEARCH BEGIN <query> <chunk>` without the matching `SEARCH END`. It
/// counts as running when it is on another host (not observable) or is a
/// live process on this host; a chunk without such a log entry counts as
/// interrupted. Returns (query block, interrupted chunk count).
pub fn interrupted_blocks(directory: &Path) -> io::Result<Vec<(usize, usize)>> {
    use std::collections::HashMap;
    let lines = |path: &Path| -> io::Result<Vec<Vec<u8>>> {
        match std::fs::read(path) {
            Ok(data) => Ok(data
                .split(|&b| b == b'\n')
                .filter(|l| !l.is_empty())
                .map(<[u8]>::to_vec)
                .collect()),
            Err(error) if error.kind() == io::ErrorKind::NotFound => Ok(Vec::new()),
            Err(error) => Err(error),
        }
    };
    let mut pending = Vec::new();
    for query in 0..65_536 {
        let todo = get_ref_part_file_name(directory, STACK_ALIGN_TODO, query, "");
        if !source_file_exists(&todo) {
            break;
        }
        let wip = lines(&get_ref_part_file_name(directory, STACK_ALIGN_WIP, query, ""))?;
        if wip.is_empty()
            || !lines(&get_ref_part_file_name(directory, STACK_JOIN_DONE, query, ""))?.is_empty()
        {
            continue;
        }
        let chunks: Vec<i64> = wip
            .iter()
            .filter_map(|line| crate::data::dmnd::to_chunk_bytes(line).ok())
            .map(|chunk| i64::from(chunk.i))
            .collect();
        pending.push((query, chunks));
    }
    if pending.is_empty() {
        return Ok(Vec::new());
    }
    // Open SEARCH BEGIN records per (query, chunk) -> worker ids.
    let mut owners: HashMap<(i64, i64), Vec<String>> = HashMap::new();
    if let Ok(entries) = std::fs::read_dir(directory.join("parallelizer")) {
        for entry in entries.flatten() {
            let name = entry.file_name().to_string_lossy().into_owned();
            let Some(id) = name.strip_prefix("log_") else {
                continue;
            };
            for line in lines(&entry.path())? {
                let text = String::from_utf8_lossy(&line);
                let mut fields = text.split(' ').skip(1);
                let (Some(kind), Some(phase), Some(q), Some(c)) =
                    (fields.next(), fields.next(), fields.next(), fields.next())
                else {
                    continue;
                };
                let (Ok(q), Ok(c)) = (q.parse::<i64>(), c.parse::<i64>()) else {
                    continue;
                };
                if kind != "SEARCH" {
                    continue;
                }
                let list = owners.entry((q, c)).or_default();
                match phase {
                    "BEGIN" => list.push(id.to_owned()),
                    "END" => list.retain(|owner| owner != id),
                    _ => (),
                }
            }
        }
    }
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
    Ok(pending
        .into_iter()
        .filter_map(|(query, chunks)| {
            let interrupted = chunks
                .iter()
                .filter(|&&chunk| {
                    !owners
                        .get(&(query as i64, chunk))
                        .is_some_and(|ids| ids.iter().any(|id| running(id)))
                })
                .count();
            (interrupted != 0).then_some((query, interrupted))
        })
        .collect())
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

// Liveness is not probed off Unix: every owner counts as running.
#[cfg(not(unix))]
fn local_host_name() -> Option<String> {
    None
}

#[cfg(not(unix))]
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
        ];
        let keep = ["align_todo_", "align_todo_x", "ref_block_1", "notes.txt", "parallelizer/log_h_1"];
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
        // exists) and chunk 3 by a worker on another host.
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
            root.join("parallelizer").join(format!("log_{host}_1")),
            "1 SEARCH BEGIN 1 1\n2 SEARCH END 1 1\n3 SEARCH BEGIN 1 2\n",
        )
        .unwrap();
        std::fs::write(
            root.join("parallelizer").join("log_otherhost.example_77"),
            "1 SEARCH BEGIN 1 3\n",
        )
        .unwrap();
        let blocks = interrupted_blocks(&root).unwrap();
        if cfg!(unix) {
            assert_eq!(blocks, vec![(0, 2)]);
        } else {
            assert_eq!(blocks, vec![(0, 1)]);
        }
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
