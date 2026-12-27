//! Random-access owner of a Source FASTA/FASTQ reference.
//! Only record offsets are retained in memory; sequences remain unmasked and
//! qualities survive random-access reloads. This is not a DIAMOND database.
//!
//! An uncompressed regular file is read in place, as upstream's
//! `FastaFile` does: the index holds each record's byte range in the
//! original file and a record is re-parsed from exactly those bytes (EP-2).
//! Compressed and stream inputs cannot be re-read that way; they are cached
//! in a temporary file which is unlinked at creation and read back through
//! its descriptor (EP-1).
use crate::util::io::scratch_file::read_exact_at;
use crate::util::io::source_c_path;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::PathBuf;
use std::sync::Arc;

use super::{BlastpConfig, FastaRecord, RecordStream};
use crate::basic::value::SequenceType;

enum Store {
    /// Record `i` is `offsets[i]..offsets[i + 1]` of the original file.
    Direct,
    /// Record `i` starts at `offsets[i]` of the cache (length-prefixed).
    Cache(#[allow(dead_code)] crate::util::io::ScratchFile),
}

struct Index {
    store: Store,
    original_path: PathBuf,
    sequence_type: SequenceType,
    /// Direct: `count + 1` boundaries; cache: `count` record starts.
    offsets: Vec<u64>,
    accessions: Option<Arc<crate::data::accession_spool::AccessionSpool>>,
    letters: u64,
}

impl Index {
    fn count(&self) -> usize {
        match self.store {
            Store::Direct => self.offsets.len().saturating_sub(1),
            Store::Cache(_) => self.offsets.len(),
        }
    }
}

pub(super) struct FastaReference {
    // Each owner has its own descriptor; all reads are positional.
    file: File,
    index: Arc<Index>,
    pub cursor: u64,
}

/// An uncompressed, seekable regular file (not a descriptor alias) whose
/// first byte starts a FASTA or FASTQ record.
fn direct_readable(path: &std::path::Path) -> bool {
    if crate::commands::cluster_database::is_stream_input(path) {
        return false;
    }
    let Ok(file) = File::open(source_c_path(path).as_ref()) else {
        return false;
    };
    if !file.metadata().is_ok_and(|metadata| metadata.is_file()) {
        return false;
    }
    let mut first = [0u8; 1];
    matches!(
        crate::util::io::scratch_file::read_at(&file, &mut first, 0),
        Ok(1) if matches!(first[0], b'>' | b'@')
    )
}

impl FastaReference {
    pub fn open(
        config: &BlastpConfig,
        path: PathBuf,
        sequence_type: SequenceType,
        errors: crate::util::io::IoErrorOwner,
    ) -> io::Result<Self> {
        let directory = crate::util::io::temp_file::source_temp_directory_path(
            &config.tmpdir,
            config.output.as_deref().unwrap_or(std::path::Path::new("")),
        );
        let accessions = if config.tuning.unaligned_targets.as_os_str().is_empty() {
            None
        } else {
            Some(Arc::new(
                crate::data::accession_spool::AccessionSpool::new_owned(
                    &directory,
                    config.tuning.no_unlink,
                    config.file_buffer_size,
                    errors.clone(),
                )?,
            ))
        };
        let result = if direct_readable(&path) {
            Self::open_direct(config, path, sequence_type, accessions)
        } else {
            Self::open_cached(config, &directory, path, sequence_type, accessions)
        };
        errors.capture_io(result)
    }

    fn open_direct(
        config: &BlastpConfig,
        path: PathBuf,
        sequence_type: SequenceType,
        accessions: Option<Arc<crate::data::accession_spool::AccessionSpool>>,
    ) -> io::Result<Self> {
        // The same decoded owner, format detection and parser as the stream
        // reader; the scan validates every record and records its range.
        let input = crate::data::fasta::prepare_source_sequence_reader(&path, config.file_buffer_size)?;
        let mut offsets = vec![0u64];
        let mut letters = 0u64;
        crate::data::fasta::for_each_prepared_sequence_reader_bytes_with_ranges(
            input,
            sequence_type,
            config.file_buffer_size,
            |_, end, record| {
                if let Some(spool) = &accessions {
                    spool.push_bytes(&crate::util::sequence::seqid_bytes(&record.id))?;
                }
                offsets.push(end);
                letters = letters
                    .checked_add(record.sequence.len() as u64)
                    .ok_or_else(|| io::Error::other("Reference letter count overflow"))?;
                Ok(())
            },
        )?;
        let file = File::open(source_c_path(&path).as_ref())
            .map_err(|error| crate::util::io::FileOpenError::into_io(&path, error))?;
        Ok(Self {
            index: Arc::new(Index {
                store: Store::Direct,
                original_path: path,
                sequence_type,
                offsets,
                accessions,
                letters,
            }),
            file,
            cursor: 0,
        })
    }

    fn open_cached(
        config: &BlastpConfig,
        directory: &std::path::Path,
        path: PathBuf,
        sequence_type: SequenceType,
        accessions: Option<Arc<crate::data::accession_spool::AccessionSpool>>,
    ) -> io::Result<Self> {
        let scratch = crate::util::io::ScratchFile::create(directory, config.tuning.no_unlink)?;
        let mut writer = BufWriter::with_capacity(
            config.file_buffer_size.clamp(1, 1 << 20),
            scratch
                .file()
                .try_clone()
                .map_err(|error| crate::util::io::FileOpenError::into_io(scratch.path(), error))?,
        );
        let mut input =
            RecordStream::open_ready(path.clone(), sequence_type, true, config.file_buffer_size)?;
        let mut offsets = Vec::new();
        let mut letters = 0u64;
        let mut position = 0u64;
        let mut write = |bytes: &[u8], position: &mut u64| -> io::Result<()> {
            writer.write_all(bytes)?;
            *position += bytes.len() as u64;
            Ok(())
        };
        while let Some(record) = input.next()? {
            if let Some(spool) = &accessions {
                spool.push_bytes(&crate::util::sequence::seqid_bytes(&record.id))?;
            }
            offsets.push(position);
            let quality = record.quality.as_deref();
            write(&(record.id.len() as u64).to_le_bytes(), &mut position)?;
            write(&(record.sequence.len() as u64).to_le_bytes(), &mut position)?;
            write(
                &quality
                    .map_or(u64::MAX, |quality| quality.len() as u64)
                    .to_le_bytes(),
                &mut position,
            )?;
            write(record.id.as_slice(), &mut position)?;
            // Letter is i8; the cache stores its complete byte representation,
            // including masking bits. Bound conversion memory independently of
            // the record length and avoid reinterpreting any other type.
            for letters in record.sequence.chunks(8192) {
                let mut bytes = [0u8; 8192];
                for (byte, &letter) in bytes.iter_mut().zip(letters) {
                    *byte = letter as u8;
                }
                write(&bytes[..letters.len()], &mut position)?;
            }
            if let Some(quality) = quality {
                write(quality, &mut position)?;
            }
            letters = letters
                .checked_add(record.sequence.len() as u64)
                .ok_or_else(|| io::Error::other("Reference letter count overflow"))?;
        }
        // Source init_read counts the real input and then seeks its owner to
        // OID zero. Preserve the failure of nonseekable stdin/FIFO references;
        // the internal cache must not silently widen that input domain.
        input.rewind_after_count()?;
        writer.flush()?;
        drop(writer);
        let file = scratch
            .file()
            .try_clone()
            .map_err(|error| crate::util::io::FileOpenError::into_io(scratch.path(), error))?;
        Ok(Self {
            index: Arc::new(Index {
                store: Store::Cache(scratch),
                original_path: path,
                sequence_type,
                offsets,
                accessions,
                letters,
            }),
            file,
            cursor: 0,
        })
    }

    pub fn duplicate(&self) -> io::Result<Self> {
        Ok(Self {
            file: self.file.try_clone()?,
            index: self.index.clone(),
            cursor: 0,
        })
    }
    pub fn accession_spool(&self) -> Option<Arc<crate::data::accession_spool::AccessionSpool>> {
        self.index.accessions.clone()
    }
    pub fn totals(&self) -> (u64, u64) {
        (self.index.count() as u64, self.index.letters)
    }
    pub fn file_name(&self) -> &std::path::Path {
        &self.index.original_path
    }

    fn offset(&self, oid: u64) -> io::Result<u64> {
        if oid as usize >= self.index.count() {
            return Err(io::Error::other(crate::util::io::IoError::path_message(
                b"FASTA reference OID outside database ",
                self.file_name(),
            )));
        }
        Ok(self.index.offsets[oid as usize])
    }

    fn read_bytes(&self, count: u64, offset: u64) -> io::Result<Vec<u8>> {
        let count = usize::try_from(count)
            .map_err(|_| io::Error::other("FASTA record exceeds address space"))?;
        let mut bytes = Vec::new();
        bytes.try_reserve_exact(count).map_err(io::Error::other)?;
        bytes.resize(count, 0);
        read_exact_at(&self.file, &mut bytes, offset)?;
        Ok(bytes)
    }

    /// Direct store: re-parse the record from its range of the original file.
    fn parse_direct(&self, oid: u64) -> io::Result<FastaRecord> {
        let begin = self.offset(oid)?;
        let end = self.index.offsets[oid as usize + 1];
        let bytes = self.read_bytes(end - begin, begin)?;
        crate::data::fasta::parse_sequence_record_bytes(&bytes, self.index.sequence_type)
    }

    /// Title-only access through the existing physical-record offset index.
    /// Final accession output must not decode or retain reference sequences.
    pub fn title(&mut self, oid: u64) -> io::Result<Vec<u8>> {
        if let Store::Direct = self.index.store {
            return Ok(self.parse_direct(oid)?.id);
        }
        let offset = self.offset(oid)?;
        let header = self.read_bytes(24, offset)?;
        let count = u64::from_le_bytes(header[0..8].try_into().unwrap());
        self.read_bytes(count, offset + 24)
    }

    pub fn record(&mut self, oid: u64) -> io::Result<FastaRecord> {
        if let Store::Direct = self.index.store {
            return self.parse_direct(oid);
        }
        let offset = self.offset(oid)?;
        let header = self.read_bytes(24, offset)?;
        let title_len = u64::from_le_bytes(header[0..8].try_into().unwrap());
        let seq_len = u64::from_le_bytes(header[8..16].try_into().unwrap());
        let qual_len = u64::from_le_bytes(header[16..24].try_into().unwrap());
        let mut position = offset + 24;
        let id = self.read_bytes(title_len, position)?;
        position += title_len;
        let sequence = self
            .read_bytes(seq_len, position)?
            .into_iter()
            .map(|byte| byte as crate::basic::value::Letter)
            .collect();
        position += seq_len;
        let quality = if qual_len == u64::MAX {
            None
        } else {
            Some(self.read_bytes(qual_len, position)?)
        };
        Ok(FastaRecord {
            id,
            sequence,
            quality,
        })
    }
}
