//! Deterministic pseudo-random generators.
//!
//! [`Mt19937_64`] is the standard 64-bit Mersenne Twister (the engine C++
//! names `std::mt19937_64`), whose output sequence is fully specified.
//!
//! The process-global generator ([`seed`], [`next_i31`]) stands in for the
//! C `srand`/`rand` calls in upstream DIAMOND (tantan's `LambdaCalculator`,
//! the ALP error-sampling API, `random-seqs`, the SWIPE benchmark). C
//! `rand()` is implementation-defined: glibc, Apple libc and MSVC produce
//! different sequences and `RAND_MAX` values. The port does not reproduce any
//! of them (AUDIT_DECISIONS.md, "Round 23 policy: no C++ library
//! emulation"). It draws from an `Mt19937_64` instead, seeded with the
//! engine's standard default seed 5489 until [`seed`] is called, and returns
//! the top 31 bits of each draw, so values are in `0..=RAND_MAX` with
//! `RAND_MAX = i32::MAX` on every target.
//!
//! The state is process-global and serialized, as C's is. Callers that
//! reseed or draw concurrently still impose a shared ordering and should not
//! expect per-thread streams.

use std::sync::{Mutex, OnceLock};

pub const RAND_MAX: i32 = i32::MAX;

/// Default seed of the standard MT19937-64 engine.
pub const MT19937_64_DEFAULT_SEED: u64 = 5489;

/// Standard MT19937-64 engine.
#[derive(Clone)]
pub struct Mt19937_64 {
    state: [u64; 312],
    index: usize,
}

impl Mt19937_64 {
    pub fn new(seed: u64) -> Self {
        let mut state = [0; 312];
        state[0] = seed;
        for i in 1..312 {
            state[i] = 6_364_136_223_846_793_005u64
                .wrapping_mul(state[i - 1] ^ (state[i - 1] >> 62))
                .wrapping_add(i as u64);
        }
        Self { state, index: 312 }
    }

    pub fn next_u64(&mut self) -> u64 {
        if self.index >= 312 {
            for i in 0..312 {
                let x = (self.state[i] & 0xffff_ffff_8000_0000)
                    | (self.state[(i + 1) % 312] & 0x7fff_ffff);
                let mut xa = x >> 1;
                if x & 1 != 0 {
                    xa ^= 0xB502_6F5A_A966_19E9;
                }
                self.state[i] = self.state[(i + 156) % 312] ^ xa;
            }
            self.index = 0;
        }
        let mut x = self.state[self.index];
        self.index += 1;
        x ^= (x >> 29) & 0x5555_5555_5555_5555;
        x ^= (x << 17) & 0x71D6_7FFF_EDA6_0000;
        x ^= (x << 37) & 0xFFF7_EEE0_0000_0000;
        x ^ (x >> 43)
    }

    /// The top 31 bits of one draw: a value in `0..=RAND_MAX`.
    #[inline]
    pub fn next_i31(&mut self) -> i32 {
        (self.next_u64() >> 33) as i32
    }

    /// A value in `[lower, upper)` from one 64-bit draw scaled by `2^-64`.
    pub fn uniform(&mut self, lower: f64, upper: f64) -> f64 {
        let unit = (self.next_u64() as f64) / 18_446_744_073_709_551_616.0;
        lower + (upper - lower) * unit
    }
}

fn global() -> &'static Mutex<Mt19937_64> {
    static RNG: OnceLock<Mutex<Mt19937_64>> = OnceLock::new();
    RNG.get_or_init(|| Mutex::new(Mt19937_64::new(MT19937_64_DEFAULT_SEED)))
}

/// Next value of the process-global generator, in `0..=RAND_MAX`.
#[inline]
pub fn next_i31() -> i32 {
    global()
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner())
        .next_i31()
}

/// Reseed the process-global generator (the counterpart of `srand`).
#[inline]
pub fn seed(seed: u32) {
    *global()
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner()) = Mt19937_64::new(u64::from(seed));
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mt19937_64_matches_standard_engine_sequence() {
        // std::mt19937_64 with the default seed: the 10000th value is
        // specified by the C++ standard ([rand.predef]).
        let mut rng = Mt19937_64::new(MT19937_64_DEFAULT_SEED);
        let mut value = 0;
        for _ in 0..10_000 {
            value = rng.next_u64();
        }
        assert_eq!(value, 9_981_545_732_273_789_042);
        let mut rng = Mt19937_64::new(0xC001_D00D);
        assert_eq!(rng.next_u64(), 2_086_989_319_759_027_617);
        assert_eq!(rng.next_u64(), 12_351_143_575_849_470_403);
    }

    #[test]
    fn i31_draws_are_top_bits_and_in_range() {
        let mut a = Mt19937_64::new(12_345);
        let mut b = Mt19937_64::new(12_345);
        for _ in 0..1000 {
            let value = a.next_i31();
            assert!((0..=RAND_MAX).contains(&value));
            assert_eq!(value as u64, b.next_u64() >> 33);
        }
    }
}
