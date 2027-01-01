//! The tantan forward and backward steps (C++ `masking/tantan.cpp`
//! `forward_step` / `backward_step`), written once over the SIMD level.
//!
//! One arithmetic contract at every level (AUDIT_DECISIONS.md, "SIMD
//! migration round 7"): products and sums are separate IEEE operations (no
//! fused multiply-add), the 48 vector cells are summed in groups of four,
//! each group pairwise (`(v0 + v1) + (v2 + v3)`) and added to the running sum
//! in cell order, and the last two cells are scalar. This is the order of
//! upstream's four-float SSE4.1 build; upstream's AVX2 build (eight-float
//! sums), its NEON build (fused `vfmaq_f32`) and its generic build
//! (sequential sums) each round differently (UPSTREAM_BUGS.md DIAMOND-B161).

use crate::util::simd::level::SimdLevel;

/// The HMM's repeat window (`tantan.cpp` `WINDOW`).
pub(super) const WINDOW: usize = 50;
/// Cells handled by vector ops; 48 is a multiple of 4 and 8 lanes.
const VECTOR_CELLS: usize = 48;

/// One forward step: `f[k] = (f[k] * f2f + b_old * d[k]) * e[k]`; returns the
/// sum of the new `f` and sets `b = b_old * b2b + f_sum_prev * p_repeat_end`.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
pub(super) fn forward_step<L: SimdLevel>(
    l: L,
    f: &mut [f32; WINDOW],
    d: &[f32; WINDOW],
    e_seg: &[f32],
    b: &mut f32,
    f2f: f32,
    p_repeat_end: f32,
    b2b: f32,
    f_sum_prev: f32,
) -> f32 {
    let e = &e_seg[..WINDOW];
    let b_old = *b;
    let vf2f = l.splat_f32(f2f);
    let vb_old = l.splat_f32(b_old);
    let mut f_sum_new = 0.0f32;
    for off in (0..VECTOR_CELLS).step_by(L::I32_LANES) {
        let vf = l.load_f32(&f[off..]);
        let tmp = l.add_f32(l.mul_f32(vf, vf2f), l.mul_f32(vb_old, l.load_f32(&d[off..])));
        let vf_new = l.mul_f32(tmp, l.load_f32(&e[off..]));
        l.store_f32(&mut f[off..], vf_new);
        f_sum_new = l.add_quad_sums_f32(f_sum_new, vf_new);
    }
    for off in VECTOR_CELLS..WINDOW {
        let vf = (f[off] * f2f + b_old * d[off]) * e[off];
        f[off] = vf;
        f_sum_new += vf;
    }
    *b = b_old * b2b + f_sum_prev * p_repeat_end;
    f_sum_new
}

/// One backward step: with `t[k] = f[k] * e[k]`, `f[k] = t[k] * f2f +
/// p_repeat_end * b` and `b = b2b * b + sum(t[k] * d[k])`; returns that sum
/// (C++'s `tsum`).
#[inline(always)]
pub(super) fn backward_step<L: SimdLevel>(
    l: L,
    f: &mut [f32; WINDOW],
    d: &[f32; WINDOW],
    e_seg: &[f32],
    b: &mut f32,
    f2f: f32,
    p_repeat_end: f32,
    b2b: f32,
) -> f32 {
    let e = &e_seg[..WINDOW];
    let c = p_repeat_end * *b;
    let vf2f = l.splat_f32(f2f);
    let vc = l.splat_f32(c);
    let mut tsum = 0.0f32;
    for off in (0..VECTOR_CELLS).step_by(L::I32_LANES) {
        let vf = l.mul_f32(l.load_f32(&f[off..]), l.load_f32(&e[off..]));
        tsum = l.add_quad_sums_f32(tsum, l.mul_f32(vf, l.load_f32(&d[off..])));
        l.store_f32(&mut f[off..], l.add_f32(l.mul_f32(vf, vf2f), vc));
    }
    for off in VECTOR_CELLS..WINDOW {
        let vf = f[off] * e[off];
        tsum += vf * d[off];
        f[off] = vf * f2f + c;
    }
    *b = b2b * *b + tsum;
    tsum
}

/// `f[k] *= s` (exact per cell, so the level does not matter).
#[inline(always)]
pub(super) fn scale<L: SimdLevel>(l: L, f: &mut [f32; WINDOW], s: f32) {
    let vs = l.splat_f32(s);
    for off in (0..VECTOR_CELLS).step_by(L::I32_LANES) {
        let value = l.load_f32(&f[off..]);
        l.store_f32(&mut f[off..], l.mul_f32(value, vs));
    }
    for value in &mut f[VECTOR_CELLS..] {
        *value *= s;
    }
}

/// The sum of the 50 cells: four running lane sums over the 48 vector cells
/// (cell `k` into sum `k % 4`, in cell order), those summed pairwise, then
/// the last two cells. Upstream's SSE4.1 `SIMD::sum` order, at every level
/// (once per sequence, so plain scalar code).
#[inline(always)]
pub(super) fn sum(f: &[f32; WINDOW]) -> f32 {
    let mut acc = [0.0f32; 4];
    for quad in f[..VECTOR_CELLS].chunks_exact(4) {
        for (a, &v) in acc.iter_mut().zip(quad) {
            *a += v;
        }
    }
    (acc[0] + acc[1]) + (acc[2] + acc[3]) + f[48] + f[49]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::util::simd::level::testing::test_levels;
    use crate::util::simd::level::SimdKernel;

    /// The contract in scalar code: products and sums unfused, groups of four
    /// summed pairwise and added in order, the last two cells sequentially.
    fn quad_sum(values: &[f32; WINDOW]) -> f32 {
        let mut sum = 0.0f32;
        for q in values[..VECTOR_CELLS].chunks_exact(4) {
            sum += (q[0] + q[1]) + (q[2] + q[3]);
        }
        sum + values[48] + values[49]
    }

    struct Steps<'a> {
        f: [f32; WINDOW],
        d: &'a [f32; WINDOW],
        e: &'a [f32],
        b: f32,
    }

    /// Results: forward `f`, sum, `b`; backward `f`, tsum, `b`; scaled `f`.
    type StepResults = ([f32; WINDOW], f32, f32, [f32; WINDOW], f32, f32, [f32; WINDOW]);

    impl SimdKernel for Steps<'_> {
        type Output = StepResults;
        #[inline(always)]
        fn run<L: SimdLevel>(self, l: L) -> StepResults {
            let (f2f, p_repeat_end, b2b) = (0.951, 0.049, 0.993);
            let mut fwd = self.f;
            let mut fb = self.b;
            let fsum = forward_step(l, &mut fwd, self.d, self.e, &mut fb, f2f, p_repeat_end, b2b, 1.25);
            let mut bwd = self.f;
            let mut bb = self.b;
            let tsum = backward_step(l, &mut bwd, self.d, self.e, &mut bb, f2f, p_repeat_end, b2b);
            let mut scaled = self.f;
            scale(l, &mut scaled, 1.75);
            (fwd, fsum, fb, bwd, tsum, bb, scaled)
        }
    }

    #[test]
    fn every_level_matches_the_contract() {
        let mut state = 0x7a17_a400_u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((state >> 40) as f32) / (1u64 << 24) as f32
        };
        for case in 0..200 {
            let f: [f32; WINDOW] = std::array::from_fn(|_| next() * 3.0e-3);
            let d: [f32; WINDOW] = std::array::from_fn(|i| 1.0e-4 * 1.1f32.powi(i as i32));
            let e: Vec<f32> = (0..WINDOW + case % 7).map(|_| 0.2 + next() * 2.0).collect();
            let b = 0.5 + next();
            let (f2f, p_repeat_end, b2b) = (0.951f32, 0.049f32, 0.993f32);

            let fwd: [f32; WINDOW] = std::array::from_fn(|k| (f[k] * f2f + b * d[k]) * e[k]);
            let products: [f32; WINDOW] = std::array::from_fn(|k| f[k] * e[k] * d[k]);
            let tsum = quad_sum(&products);
            let c = p_repeat_end * b;
            let bwd: [f32; WINDOW] = std::array::from_fn(|k| f[k] * e[k] * f2f + c);
            let scaled: [f32; WINDOW] = std::array::from_fn(|k| f[k] * 1.75);
            let expected = (
                fwd,
                quad_sum(&fwd),
                b * b2b + 1.25 * p_repeat_end,
                bwd,
                tsum,
                b2b * b + tsum,
                scaled,
            );
            for level in test_levels() {
                let got = level.run(Steps { f, d: &d, e: &e, b });
                let bits = |r: &StepResults| {
                    let mut v: Vec<u32> = r.0.iter().map(|x| x.to_bits()).collect();
                    v.extend([r.1, r.2].map(f32::to_bits));
                    v.extend(r.3.iter().map(|x| x.to_bits()));
                    v.extend([r.4, r.5].map(f32::to_bits));
                    v.extend(r.6.iter().map(|x| x.to_bits()));
                    v
                };
                assert_eq!(bits(&got), bits(&expected), "{level:?} case {case}");
            }
        }
    }

    #[test]
    fn sum_uses_four_running_lane_sums() {
        let f: [f32; WINDOW] = std::array::from_fn(|i| 1.0 / (i as f32 + 3.0));
        let mut acc = [0.0f32; 4];
        for (i, &v) in f[..48].iter().enumerate() {
            acc[i % 4] += v;
        }
        let expected = (acc[0] + acc[1]) + (acc[2] + acc[3]) + f[48] + f[49];
        assert_eq!(sum(&f).to_bits(), expected.to_bits());
    }
}
