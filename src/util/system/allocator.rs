//! Allocator-specific compatibility operations.
//!
//! DIAMOND releases several very large transient buffers between pipeline
//! stages. On glibc, explicitly trimming freed arenas materially lowers RSS
//! and makes the process-level memory limit useful. There is no portable
//! standard-library equivalent, so the native call is deliberately isolated
//! here and is a no-op on other allocators and platforms.

#[inline]
pub(crate) fn trim_freed_heap_pages() {
    #[cfg(all(
        target_os = "linux",
        target_env = "gnu",
        not(feature = "disable-malloc-trim")
    ))]
    unsafe {
        // libc owns the target-specific declaration; this calls the same
        // glibc extension as upstream without maintaining a local ABI block.
        let _ = libc::malloc_trim(0);
    }
}

/// Global allocator for the macOS executable that returns large blocks to the
/// kernel when they are freed.
///
/// The macOS allocator keeps freed large and small regions resident and dirty
/// ("Malloc Large/Small (empty)" in vmmap), and `malloc_zone_pressure_relief`
/// gives nothing back on current releases. The search pipeline frees seed
/// arrays, hash-join output and sequence buffers of different sizes after every
/// index chunk, shape and clustering round. Those freed regions stayed in the
/// footprint, so cascaded clustering peaked at about twice upstream, which
/// reuses fixed seed buffers instead (P6-3). Blocks of at least
/// [`ReleasingAllocator::THRESHOLD`] bytes are mapped directly and unmapped on
/// free. Smaller blocks use the system allocator unchanged. Allocation
/// addresses never influence output.
#[cfg(target_os = "macos")]
pub struct ReleasingAllocator;

#[cfg(target_os = "macos")]
impl ReleasingAllocator {
    pub const THRESHOLD: usize = 1 << 20;
    /// Mapping granule: a multiple of the 4 KiB (x86_64) and 16 KiB (arm64)
    /// page sizes.
    const PAGE: usize = 1 << 14;
    /// Alignment every mapping is guaranteed to have on both architectures.
    const MAX_ALIGN: usize = 1 << 12;

    #[inline]
    fn is_large(layout: std::alloc::Layout) -> bool {
        layout.size() >= Self::THRESHOLD && layout.align() <= Self::MAX_ALIGN
    }

    #[inline]
    fn mapped_len(size: usize) -> usize {
        (size + Self::PAGE - 1) & !(Self::PAGE - 1)
    }

    unsafe fn map(len: usize) -> *mut u8 {
        let p = unsafe {
            libc::mmap(
                std::ptr::null_mut(),
                len,
                libc::PROT_READ | libc::PROT_WRITE,
                libc::MAP_PRIVATE | libc::MAP_ANON,
                -1,
                0,
            )
        };
        if p == libc::MAP_FAILED {
            std::ptr::null_mut()
        } else {
            p.cast()
        }
    }
}

#[cfg(target_os = "macos")]
unsafe impl std::alloc::GlobalAlloc for ReleasingAllocator {
    #[inline]
    unsafe fn alloc(&self, layout: std::alloc::Layout) -> *mut u8 {
        if Self::is_large(layout) {
            // Fresh anonymous pages are zero; page alignment covers `align`.
            unsafe { Self::map(Self::mapped_len(layout.size())) }
        } else {
            unsafe { std::alloc::System.alloc(layout) }
        }
    }

    #[inline]
    unsafe fn alloc_zeroed(&self, layout: std::alloc::Layout) -> *mut u8 {
        if Self::is_large(layout) {
            unsafe { Self::map(Self::mapped_len(layout.size())) }
        } else {
            unsafe { std::alloc::System.alloc_zeroed(layout) }
        }
    }

    #[inline]
    unsafe fn dealloc(&self, ptr: *mut u8, layout: std::alloc::Layout) {
        if Self::is_large(layout) {
            unsafe {
                libc::munmap(ptr.cast(), Self::mapped_len(layout.size()));
            }
        } else {
            unsafe { std::alloc::System.dealloc(ptr, layout) }
        }
    }

    unsafe fn realloc(
        &self,
        ptr: *mut u8,
        layout: std::alloc::Layout,
        new_size: usize,
    ) -> *mut u8 {
        // SAFETY: the caller guarantees `new_size` forms a valid layout with
        // the old alignment.
        let new_layout =
            unsafe { std::alloc::Layout::from_size_align_unchecked(new_size, layout.align()) };
        let old_large = Self::is_large(layout);
        let new_large = Self::is_large(new_layout);
        if !old_large && !new_large {
            return unsafe { std::alloc::System.realloc(ptr, layout, new_size) };
        }
        if old_large && new_large {
            let old_len = Self::mapped_len(layout.size());
            let new_len = Self::mapped_len(new_size);
            if new_len == old_len {
                return ptr;
            }
            if new_len < old_len {
                unsafe {
                    libc::munmap(ptr.add(new_len).cast(), old_len - new_len);
                }
                return ptr;
            }
            // Try to extend in place: ask for the pages right after the block
            // (a hint, never MAP_FIXED, so no existing mapping is replaced).
            let hint = unsafe { ptr.add(old_len) };
            let extra = new_len - old_len;
            let p = unsafe {
                libc::mmap(
                    hint.cast(),
                    extra,
                    libc::PROT_READ | libc::PROT_WRITE,
                    libc::MAP_PRIVATE | libc::MAP_ANON,
                    -1,
                    0,
                )
            };
            if p != libc::MAP_FAILED {
                if p.cast::<u8>() == hint {
                    return ptr;
                }
                unsafe {
                    libc::munmap(p, extra);
                }
            }
        }
        let new_ptr = unsafe { self.alloc(new_layout) };
        if !new_ptr.is_null() {
            unsafe {
                std::ptr::copy_nonoverlapping(ptr, new_ptr, layout.size().min(new_size));
                self.dealloc(ptr, layout);
            }
        }
        new_ptr
    }
}

#[cfg(all(test, target_os = "macos"))]
mod tests {
    use super::ReleasingAllocator;
    use std::alloc::{GlobalAlloc, Layout};

    #[test]
    fn releasing_allocator_preserves_contents_across_size_classes() {
        let a = ReleasingAllocator;
        let sizes = [
            16usize,
            100_000,
            ReleasingAllocator::THRESHOLD - 1,
            ReleasingAllocator::THRESHOLD,
            ReleasingAllocator::THRESHOLD + 5,
            3 << 20,
            (3 << 20) + 20_000,
            9 << 20,
            50_000,
            8,
        ];
        unsafe {
            let layout = Layout::from_size_align(sizes[0], 8).unwrap();
            let mut p = a.alloc(layout);
            assert!(!p.is_null());
            let mut cur = layout;
            for i in 0..sizes[0] {
                *p.add(i) = i as u8;
            }
            for &next in &sizes[1..] {
                let keep = cur.size().min(next);
                p = a.realloc(p, cur, next);
                assert!(!p.is_null());
                for i in 0..keep {
                    assert_eq!(*p.add(i), i as u8);
                }
                for i in 0..next {
                    *p.add(i) = i as u8;
                }
                cur = Layout::from_size_align(next, 8).unwrap();
            }
            a.dealloc(p, cur);
            let z = Layout::from_size_align(5 << 20, 64).unwrap();
            let q = a.alloc_zeroed(z);
            assert!(!q.is_null());
            assert!((0..z.size()).step_by(4093).all(|i| *q.add(i) == 0));
            assert_eq!(q as usize % 64, 0);
            a.dealloc(q, z);
        }
    }
}
