//! Fixed-size, zero-initialized byte buffer for file I/O staging.
//!
//! Source allocates its file buffers with `new char[size]`, so only the pages
//! a read or write touches become resident. `vec![0; n]` maps to `calloc`,
//! which is lazy only for fresh mappings: when the allocator hands back a
//! recycled large block (for example one released by a preflight probe or a
//! previous stream), it zeroes all of it and the whole default 64 MB buffer
//! becomes resident. Large buffers therefore use a private anonymous mapping,
//! which the kernel zero-fills page by page on first touch and which never
//! passes through the allocator's cache.

use std::ops::{Deref, DerefMut};

/// Buffers at least this large are mapped instead of heap-allocated.
const MAP_THRESHOLD: usize = 1 << 20;

pub(crate) enum IoBuf {
    Heap(Vec<u8>),
    Mapped(memmap2::MmapMut),
}

impl IoBuf {
    /// A zero-filled buffer of exactly `len` bytes.
    pub(crate) fn zeroed(len: usize) -> Self {
        if len >= MAP_THRESHOLD {
            if let Ok(map) = memmap2::MmapMut::map_anon(len) {
                return Self::Mapped(map);
            }
        }
        Self::Heap(vec![0; len])
    }
}

impl Deref for IoBuf {
    type Target = [u8];
    fn deref(&self) -> &[u8] {
        match self {
            Self::Heap(bytes) => bytes,
            Self::Mapped(map) => map,
        }
    }
}

impl DerefMut for IoBuf {
    fn deref_mut(&mut self) -> &mut [u8] {
        match self {
            Self::Heap(bytes) => bytes,
            Self::Mapped(map) => map,
        }
    }
}

impl Clone for IoBuf {
    fn clone(&self) -> Self {
        let mut copy = Self::zeroed(self.len());
        copy.copy_from_slice(self);
        copy
    }
}

impl std::fmt::Debug for IoBuf {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("IoBuf").field("len", &self.len()).finish()
    }
}

#[cfg(test)]
mod tests {
    use super::IoBuf;

    #[test]
    fn zeroed_buffers_have_exact_length_and_contents() {
        for len in [0, 1, 4096, (1 << 20) + 3] {
            let mut buf = IoBuf::zeroed(len);
            assert_eq!(buf.len(), len);
            assert!(buf.iter().all(|&b| b == 0));
            if len > 0 {
                buf[len - 1] = 7;
                let copy = buf.clone();
                assert_eq!(copy[len - 1], 7);
                assert_eq!(copy.len(), len);
            }
        }
    }
}
