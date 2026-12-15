//! R's random number generator, so that code ported from R draws R's random numbers.
//!
//! `ELEFAN_GA` is matched to R draw for draw (#10, option C): `GA::ga()` and TropFishR's
//! resampling (`lfqResample`) draw from R's generator, through R's `sample()` and the Rcpp
//! `sample()` that GA's C++ operators call. This module ports them from R 4.6.1 and Rcpp 1.1.2
//! (the R reference image), with R's default `RNGkind()`: `"Mersenne-Twister"`,
//! `"Inversion"`, `"Rejection"`.
//!
//! | R | Rust |
//! | --- | --- |
//! | `set.seed(seed)`: `do_setseed`, `RNG_Init`, `FixupSeeds` (`src/main/RNG.c`) | [`RRng::set_seed`] |
//! | `.Random.seed[-1]` | [`RRng::state`] |
//! | `unif_rand()`: `MT_genrand`, `fixup` (`RNG.c`) | [`RRng::unif_rand`] |
//! | `runif(1, a, b)` (`src/nmath/runif.c`); Rcpp's `runif(n, a, b)` (`stats/random/runif.h`) | [`RRng::runif`] |
//! | `norm_rand()` with `"Inversion"` (`src/nmath/snorm.c`): its two draws | [`RRng::skip_norm_rand`] |
//! | `R_unif_index(dn)` with `"Rejection"`: `rbits` (`RNG.c`) | `RRng::unif_index` |
//! | `sample.int(n, size, replace)`: `do_sample` (`src/main/random.c`), and `do_sample2` (`src/main/unique.c`) when `sample.int`'s `useHash` is true | [`RRng::sample_int`] |
//! | `sample.int(length(prob), size, TRUE, prob)`: `do_sample`, `FixupProb`, `ProbSampleReplace`, `walker_ProbSampleReplace` | [`RRng::sample_int_prob`] |
//! | Rcpp's `sample(n, size, TRUE)` (Rcpp 1.1.2, `sugar/functions/sample.h`: `EmpiricalSample`) | [`RRng::rcpp_sample_index`] |
//! | Rcpp's `sample(n, size, TRUE, prob)` (`Normalize`, `SampleReplace`, `WalkerSample`) | [`RRng::rcpp_sample_prob`] |
//! | `revsort` (`src/main/sort.c`) | `revsort` |
//!
//! Rcpp's `sample()` is not R's: it picks an index as `(int)(n * unif_rand())` (R's old
//! `"Rounding"`) instead of with `R_unif_index`, and its Walker alias method draws once per
//! value where R's draws at least twice. The generator uses integer arithmetic, IEEE `+ - * /`
//! and `floor` only, apart from `R_unif_index`'s `ceil(log2(n))`.
//!
//! ```
//! use parrotfish_core::rrandom::RRng;
//!
//! // set.seed(1); runif(2); sample(10, 3)
//! let mut rng = RRng::set_seed(1)?;
//! assert_eq!(rng.runif(0.0, 1.0), 0.26550866314209998);
//! assert_eq!(rng.runif(0.0, 1.0), 0.37212389963679016);
//! assert_eq!(rng.sample_int(10, 3, false)?.len(), 3);
//! # Ok::<(), parrotfish_core::Error>(())
//! ```

use crate::rnum::CMath;
use std::collections::HashSet;

use crate::error::{Error, Result};

/// The length of the Mersenne-Twister state (`N` in `RNG.c`).
const N: usize = 624;
/// The Mersenne-Twister shift (`M` in `RNG.c`).
const M: usize = 397;
const MATRIX_A: u32 = 0x9908_b0df;
const UPPER_MASK: u32 = 0x8000_0000;
const LOWER_MASK: u32 = 0x7fff_ffff;
const TEMPERING_MASK_B: u32 = 0x9d2c_5680;
const TEMPERING_MASK_C: u32 = 0xefc6_0000;
/// `2.3283064365386963e-10` in `MT_genrand`, which is 2^-32 exactly.
const TWO_POW_M32: f64 = 1.0 / 4_294_967_296.0;
/// `i2_32m1` in `RNG.c`: 1 / (2^32 - 1), as R writes it.
#[allow(clippy::excessive_precision)] // R's literal, digit for digit
const I2_32M1: f64 = 2.328_306_437_080_797e-10;
/// `INT_MAX`: R's integers are 32-bit.
const INT_MAX: u64 = 2_147_483_647;

/// R's random number generator: Mersenne-Twister, seeded as `set.seed()` seeds it.
///
/// The state is R's `.Random.seed` without its first element (the kind code, 10403): the
/// position `mti` and the 624 words `mt`.
#[derive(Clone, PartialEq, Eq)]
pub struct RRng {
    mt: [u32; N],
    mti: usize,
}

impl std::fmt::Debug for RRng {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("RRng")
            .field("mti", &self.mti)
            .finish_non_exhaustive()
    }
}

impl RRng {
    /// R's `set.seed(seed)` (`do_setseed`, `RNG_Init`, `FixupSeeds` in `RNG.c`), with R's
    /// default kinds.
    ///
    /// # Errors
    /// [`Error::InvalidSeed`] for `i32::MIN`, which is R's `NA_integer_` (R: "supplied seed
    /// is not a valid integer").
    pub fn set_seed(seed: i32) -> Result<Self> {
        // do_setseed: seed = asInteger(CAR(args)); if (seed == NA_INTEGER) error(...)
        if seed == i32::MIN {
            return Err(Error::InvalidSeed(seed));
        }
        // RNG_Init(kind, (Int32) seed): Int32 is unsigned int.
        let mut seed = seed.cast_unsigned();
        // "Initial scrambling"
        for _ in 0..50 {
            seed = seed.wrapping_mul(69069).wrapping_add(1);
        }
        // "i_seed[0] is mti, *but* this is needed for historical consistency": R fills all 625
        // words, the first of which FixupSeeds then overwrites with 624.
        let mut i_seed = [0_u32; N + 1];
        for s in &mut i_seed {
            seed = seed.wrapping_mul(69069).wrapping_add(1);
            *s = seed;
        }
        let mut mt = [0_u32; N];
        mt.copy_from_slice(&i_seed[1..]);
        // FixupSeeds(MERSENNE_TWISTER, initial = 1): I1 (mti) = 624. R re-seeds from the clock
        // if all 624 words are 0, which the congruential generator above cannot produce
        // (consecutive values of a full-period generator differ).
        Ok(Self { mt, mti: N })
    }

    /// The state as R's `.Random.seed[-1]` holds it: `mti`, then the 624 words, as R's signed
    /// integers.
    #[must_use]
    pub fn state(&self) -> Vec<i32> {
        let mut s = Vec::with_capacity(N + 1);
        // mti <= 624
        s.push(i32::try_from(self.mti).unwrap_or(i32::MAX));
        s.extend(self.mt.iter().map(|w| w.cast_signed()));
        s
    }

    /// `MT_genrand` in `RNG.c`: a double in [0, 1).
    fn mt_genrand(&mut self) -> f64 {
        const MAG01: [u32; 2] = [0, MATRIX_A];
        // R calls MT_sgenrand(4357) when mti == N + 1, which set.seed never leaves.
        if self.mti >= N {
            // "generate N words at one time"
            let mt = &mut self.mt;
            let mut kk = 0;
            while kk < N - M {
                let y = (mt[kk] & UPPER_MASK) | (mt[kk + 1] & LOWER_MASK);
                mt[kk] = mt[kk + M] ^ (y >> 1) ^ MAG01[(y & 1) as usize];
                kk += 1;
            }
            while kk < N - 1 {
                let y = (mt[kk] & UPPER_MASK) | (mt[kk + 1] & LOWER_MASK);
                mt[kk] = mt[kk + M - N] ^ (y >> 1) ^ MAG01[(y & 1) as usize];
                kk += 1;
            }
            let y = (mt[N - 1] & UPPER_MASK) | (mt[0] & LOWER_MASK);
            mt[N - 1] = mt[M - 1] ^ (y >> 1) ^ MAG01[(y & 1) as usize];
            self.mti = 0;
        }
        let mut y = self.mt[self.mti];
        self.mti += 1;
        y ^= y >> 11;
        y ^= (y << 7) & TEMPERING_MASK_B;
        y ^= (y << 15) & TEMPERING_MASK_C;
        y ^= y >> 18;
        f64::from(y) * TWO_POW_M32 // "reals: [0,1)-interval"
    }

    /// R's `unif_rand()`: a uniform double in (0, 1). `fixup` moves 0 to `0.5 * i2_32m1`.
    pub fn unif_rand(&mut self) -> f64 {
        let x = self.mt_genrand();
        // fixup: "ensure 0 and 1 are never returned"
        if x <= 0.0 {
            return 0.5 * I2_32M1;
        }
        if 1.0 - x <= 0.0 {
            return 1.0 - 0.5 * I2_32M1;
        }
        x
    }

    /// R's `runif(1, a, b)` (`src/nmath/runif.c`), which is also what Rcpp's `runif(n, a, b)`
    /// computes for each value (`min + diff * u`, with `diff = max - min`).
    ///
    /// R behaviour kept: when `a == b` it returns `a` **without drawing**, so fixing a
    /// parameter (`low_par == up_par`) shifts every later draw. A non-finite bound or `b < a`
    /// gives NaN without drawing (R also warns "NAs produced").
    pub fn runif(&mut self, a: f64, b: f64) -> f64 {
        if !a.is_finite() || !b.is_finite() || b < a {
            return f64::NAN;
        }
        #[allow(clippy::float_cmp)] // R compares exactly
        if a == b {
            return a;
        }
        loop {
            let u = self.unif_rand();
            if u > 0.0 && u < 1.0 {
                return a + (b - a) * u;
            }
        }
    }

    /// Advances the stream as `n` calls of R's `norm_rand()` with `"Inversion"` do: each draws
    /// two uniforms (`u1 = unif_rand(); u1 = (int)(BIG*u1) + unif_rand()`). The normal values
    /// themselves (R's `qnorm`) are not computed: `ga()` only needs the draws its hidden
    /// `rnorm(10)` consumes.
    pub fn skip_norm_rand(&mut self, n: usize) {
        for _ in 0..2 * n {
            self.unif_rand();
        }
    }

    /// `rbits` in `RNG.c`: a random integer below 2^bits, from 16-bit chunks.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // (int) floor(u * 65536) is in [0, 65535]
    fn rbits(&mut self, bits: u32) -> u64 {
        let mut v: u64 = 0;
        let mut n = 0;
        while n <= bits {
            let v1 = (self.unif_rand() * 65536.0).floor() as u64;
            v = v.wrapping_mul(65536).wrapping_add(v1);
            n += 16;
        }
        // "mask out the bits in the result that are not needed"
        v & ((1_u64 << bits) - 1)
    }

    /// R's `R_unif_index(dn)` with `sample.kind = "Rejection"`: a uniform integer in `0..dn`,
    /// by rejection sampling from the integers below 2^bits, `bits = (int) ceil(log2(dn))`.
    /// Draws at least once, even for `dn = 1`; draws nothing for `dn = 0`.
    ///
    /// R behaviour kept: `log2` rounds to an integer for `dn` just above a large power of two
    /// (2^49 + 1, for example), so `bits` is one too few and the largest values are never drawn.
    /// Callers keep `dn <= 4.5e15`, as R's `sample()` does.
    #[allow(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        clippy::cast_precision_loss
    )] // dn <= 4.5e15 < 2^53, so bits is in 0..=52
    pub(crate) fn unif_index(&mut self, dn: u64) -> u64 {
        if dn == 0 {
            return 0;
        }
        let bits = (dn as f64).c_log2().ceil() as u32;
        loop {
            let dv = self.rbits(bits);
            if dv < dn {
                return dv;
            }
        }
    }

    /// R's `sample.int(n, size, replace)` without `prob`: 1-based, as R returns.
    ///
    /// `sample.int`'s default `useHash` (`n > 1e7 && !replace && size <= n/2`) chooses
    /// `do_sample2` (`unique.c`), which rejects duplicates through a hash table; otherwise
    /// `do_sample` (`random.c`), which draws a partial shuffle without replacement.
    ///
    /// # Errors
    /// Where R stops: [`Error::InvalidPopulationSize`] (R: "invalid first argument") for `n = 0`
    /// with `size > 0`, or `n > 4.5e15`; [`Error::SampleLargerThanPopulation`] for `size > n`
    /// without replacement; [`Error::InvalidSampleSize`] for `size > 2^31 - 1` when the hash
    /// is used (R: "invalid 'size' argument").
    #[allow(clippy::cast_precision_loss)] // R compares as doubles
    pub fn sample_int(&mut self, n: u64, size: usize, replace: bool) -> Result<Vec<u64>> {
        // useHash = (n > 1e7 && !replace && is.null(prob) && size <= n/2)
        if n as f64 > 1e7 && !replace && size as f64 <= n as f64 / 2.0 {
            self.sample2(n, size)
        } else {
            self.do_sample(n, size, replace)
        }
    }

    /// `do_sample` in `random.c`, uniform sampling.
    #[allow(clippy::cast_precision_loss)] // R compares as doubles
    fn do_sample(&mut self, n: u64, size: usize, replace: bool) -> Result<Vec<u64>> {
        let dn = n as f64;
        let k = size;
        // if (!R_FINITE(dn) || dn < 0 || dn > 4.5e15 || (k > 0 && dn == 0))
        if dn > 4.5e15 || (k > 0 && n == 0) {
            return Err(Error::InvalidPopulationSize { n, size });
        }
        // if (!replace && k > dn)
        if !replace && k as f64 > dn {
            return Err(Error::SampleLargerThanPopulation { n, size });
        }
        // "avoid allocation for a single sample"; the branch for dn > INT_MAX has no such
        // shortcut, but gives the same values for k = 1.
        if replace || k < 2 {
            return Ok((0..k).map(|_| self.unif_index(n) + 1).collect());
        }
        let mut x: Vec<u64> = (0..n).collect();
        let mut n = n;
        let mut y = Vec::with_capacity(k);
        for _ in 0..k {
            let j = index(self.unif_index(n));
            y.push(x[j] + 1);
            n -= 1;
            x[j] = x[index(n)];
        }
        Ok(y)
    }

    /// `do_sample2` in `unique.c`: draws `R_unif_index(dn) + 1` until it is not a duplicate,
    /// at most 100 times (R keeps the 100th draw even if it is a duplicate).
    #[allow(clippy::cast_precision_loss)] // R compares as doubles
    fn sample2(&mut self, n: u64, size: usize) -> Result<Vec<u64>> {
        let dn = n as f64;
        if dn > 4.5e15 || (size > 0 && n == 0) {
            return Err(Error::InvalidPopulationSize { n, size });
        }
        // int k = asInteger(sk): NA beyond INT_MAX, then "invalid 'size' argument"
        if u64::try_from(size).unwrap_or(u64::MAX) > INT_MAX {
            return Err(Error::InvalidSampleSize { size });
        }
        let mut seen = HashSet::with_capacity(size);
        let mut y = Vec::with_capacity(size);
        for _ in 0..size {
            let mut v = 0;
            for _ in 0..100 {
                // "average < 2"
                v = self.unif_index(n) + 1;
                if seen.insert(v) {
                    break;
                }
            }
            y.push(v);
        }
        Ok(y)
    }

    /// R's `sample.int(length(prob), size, replace = TRUE, prob)` (`do_sample`): 1-based.
    /// `FixupProb` scales `prob` to sum to 1; then Walker's alias method if more than 200
    /// values have `n * p > 0.1`, otherwise `ProbSampleReplace` (inversion over the
    /// probabilities sorted by `revsort`). Without replacement is not ported.
    ///
    /// # Errors
    /// Where R stops: [`Error::InvalidPopulationSize`] for an empty `prob` with `size > 0` (or
    /// more than 2^31 - 1 values); [`Error::InvalidSampleSize`] for `size > 2^31 - 1`; then
    /// `FixupProb`'s [`Error::NonFiniteProbability`], [`Error::NegativeProbability`] and
    /// [`Error::TooFewPositiveProbabilities`].
    pub fn sample_int_prob(&mut self, prob: &[f64], size: usize) -> Result<Vec<usize>> {
        let n = prob.len();
        let n_u64 = u64::try_from(n).unwrap_or(u64::MAX);
        // int n = asInteger(sn): NA beyond INT_MAX
        if n_u64 > INT_MAX || (size > 0 && n == 0) {
            return Err(Error::InvalidPopulationSize { n: n_u64, size });
        }
        if u64::try_from(size).unwrap_or(u64::MAX) > INT_MAX {
            return Err(Error::InvalidSampleSize { size });
        }
        let mut p = prob.to_vec();
        fixup_prob(&mut p)?;
        if count_large(&p) > 200 {
            let (q, a) = walker_tables(&p);
            Ok((0..size)
                .map(|_| {
                    // Sample_kind is REJECTION: k = (int) R_unif_index(n); rU = k + unif_rand()
                    let k = index(self.unif_index(n_u64));
                    #[allow(clippy::cast_precision_loss)] // k < n <= INT_MAX
                    let ru = k as f64 + self.unif_rand();
                    if ru < q[k] { k + 1 } else { a[k] + 1 }
                })
                .collect())
        } else {
            let (cum, perm) = sorted_cumulative(p);
            Ok((0..size)
                .map(|_| perm[invert(&cum, self.unif_rand())])
                .collect())
        }
    }

    /// Rcpp's `sample(x, size, replace = TRUE)` without `prob` (`EmpiricalSample`), as GA's
    /// `gareal_raMutation_Rcpp` calls it on `x = 0:(n-1)`: each index is `(int)(n *
    /// unif_rand())` (R's old `"Rounding"`). 0-based.
    ///
    /// # Errors
    /// [`Error::InvalidPopulationSize`] for `n = 0` with `size > 0`, where Rcpp would index an
    /// empty vector, and for `n > 2^31 - 1` (Rcpp's `int n`).
    #[allow(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        clippy::cast_precision_loss
    )] // C's (int) of a double in [0, n)
    pub fn rcpp_sample_index(&mut self, n: usize, size: usize) -> Result<Vec<usize>> {
        let n_u64 = u64::try_from(n).unwrap_or(u64::MAX);
        if n_u64 > INT_MAX || (size > 0 && n == 0) {
            return Err(Error::InvalidPopulationSize { n: n_u64, size });
        }
        Ok((0..size)
            .map(|_| (n as f64 * self.unif_rand()) as usize)
            .collect())
    }

    /// Rcpp's `sample(x, size, replace = TRUE, prob)`, as GA's `gareal_lsSelection_Rcpp` calls
    /// it on `x = 0:(n-1)`: `Normalize`, then `WalkerSample` if more than 200 values have `n *
    /// p > 0.1`, otherwise `SampleReplace` (R's `ProbSampleReplace`, with R's `revsort`).
    /// 0-based.
    ///
    /// # Errors
    /// Where Rcpp's `Normalize` stops: "Probabilities must be finite and non-negative!"
    /// ([`Error::NonFiniteProbability`] or [`Error::NegativeProbability`]) and "Too few
    /// positive probabilities!" ([`Error::TooFewPositiveProbabilities`]).
    #[allow(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        clippy::cast_precision_loss
    )] // C's (int) of a double in [0, n)
    pub fn rcpp_sample_prob(&mut self, prob: &[f64], size: usize) -> Result<Vec<usize>> {
        let n = prob.len();
        let mut p = prob.to_vec();
        normalize(&mut p)?;
        if count_large(&p) > 200 {
            let (q, a) = walker_tables(&p);
            Ok((0..size)
                .map(|_| {
                    // rU = unif_rand() * n; k = static_cast<int>(rU)
                    let ru = self.unif_rand() * n as f64;
                    let k = ru as usize;
                    if ru < q[k] { k } else { a[k] }
                })
                .collect())
        } else {
            let (cum, perm) = sorted_cumulative(p);
            Ok((0..size)
                .map(|_| perm[invert(&cum, self.unif_rand())] - 1)
                .collect())
        }
    }
}

/// A seed for [`RRng::set_seed`] from 32 random bits, for a run given no seed: R's `seed = NULL`
/// seeds from the clock and cannot be reproduced, so a caller without a seed draws one (from the
/// operating system, or `crypto.getRandomValues` in the browser), passes it through this, runs
/// with it and reports it. The seed is the top 31 bits, 0 to 2^31 - 1: never R's NA
/// (-2^31), and positive, as R users write seeds.
#[must_use]
#[allow(clippy::cast_possible_wrap)] // below 2^31
pub fn seed_from_random_bits(bits: u32) -> i32 {
    (bits >> 1) as i32
}

/// An index below a length that fits in memory.
fn index(i: u64) -> usize {
    usize::try_from(i).unwrap_or(usize::MAX)
}

/// `FixupProb` in `random.c` (with replacement): check `p`, then divide it by the sum of its
/// positive values (summed left to right in double).
fn fixup_prob(p: &mut [f64]) -> Result<()> {
    let mut sum = 0.0;
    let mut npos = 0;
    for (index, &x) in p.iter().enumerate() {
        if !x.is_finite() {
            return Err(Error::NonFiniteProbability { index });
        }
        if x < 0.0 {
            return Err(Error::NegativeProbability { index });
        }
        if x > 0.0 {
            npos += 1;
            sum += x;
        }
    }
    if npos == 0 {
        return Err(Error::TooFewPositiveProbabilities);
    }
    for x in p.iter_mut() {
        *x /= sum;
    }
    Ok(())
}

/// Rcpp's `Normalize` (with replacement): `FixupProb`'s checks with one message, and the sum
/// of every value, zeros included (which gives the same double).
fn normalize(p: &mut [f64]) -> Result<()> {
    let mut sum = 0.0;
    let mut npos = 0;
    for (index, &x) in p.iter().enumerate() {
        // if (!R_FINITE(p[i]) || (p[i] < 0)) stop(...)
        if !x.is_finite() {
            return Err(Error::NonFiniteProbability { index });
        }
        if x < 0.0 {
            return Err(Error::NegativeProbability { index });
        }
        npos += usize::from(x > 0.0);
        sum += x;
    }
    if npos == 0 {
        return Err(Error::TooFewPositiveProbabilities);
    }
    for x in p.iter_mut() {
        *x /= sum;
    }
    Ok(())
}

/// The count `nc` of `n * p[i] > 0.1` that chooses Walker's alias method (`nc > 200`).
#[allow(clippy::cast_precision_loss)] // n <= INT_MAX
fn count_large(p: &[f64]) -> usize {
    let n = p.len() as f64;
    p.iter().filter(|&&x| n * x > 0.1).count()
}

/// `ProbSampleReplace`'s set-up: `revsort` the probabilities into descending order, with the
/// 1-based identities `perm`, and accumulate them.
fn sorted_cumulative(mut p: Vec<f64>) -> (Vec<f64>, Vec<usize>) {
    let mut perm: Vec<usize> = (1..=p.len()).collect();
    revsort(&mut p, &mut perm);
    for i in 1..p.len() {
        p[i] += p[i - 1];
    }
    (p, perm)
}

/// `ProbSampleReplace`'s search: the first `j < n - 1` with `rU <= p[j]`, else `n - 1`.
fn invert(cum: &[f64], ru: f64) -> usize {
    let nm1 = cum.len() - 1;
    (0..nm1).find(|&j| ru <= cum[j]).unwrap_or(nm1)
}

/// The tables of Walker's alias method (`walker_ProbSampleReplace` in `random.c`; Rcpp's
/// `WalkerSample` builds the same): `q[i] + i` and the aliases `a`, 0-based.
#[allow(clippy::cast_precision_loss)] // n <= INT_MAX
fn walker_tables(p: &[f64]) -> (Vec<f64>, Vec<usize>) {
    let n = p.len();
    let mut hl = vec![0_usize; n];
    let mut q = vec![0.0; n];
    let mut a = vec![0_usize; n];
    // H counts up from the start of HL, L down from its end.
    let (mut h, mut l) = (0, n);
    for i in 0..n {
        q[i] = p[i] * n as f64;
        if q[i] < 1.0 {
            hl[h] = i;
            h += 1;
        } else {
            l -= 1;
            hl[l] = i;
        }
    }
    // "So some q[i] are >= 1 and some < 1"
    if h > 0 && l < n {
        for k in 0..n - 1 {
            let i = hl[k];
            let j = hl[l];
            a[i] = j;
            q[j] += q[i] - 1.0;
            if q[j] < 1.0 {
                l += 1;
            }
            if l >= n {
                break; // "now all are >= 1"
            }
        }
    }
    for (i, qi) in q.iter_mut().enumerate() {
        *qi += i as f64;
    }
    (q, a)
}

/// R's `revsort(a, ib, n)` (`src/main/sort.c`): sorts `a` into descending order by heapsort,
/// permuting `ib` alongside. Not stable: tied values come out in heapsort's order, which the
/// draws depend on, so this follows R's loop exactly (1-based indices, as in the C).
fn revsort(a: &mut [f64], ib: &mut [usize]) {
    let n = a.len();
    if n <= 1 {
        return;
    }
    let mut l = (n >> 1) + 1;
    let mut ir = n;
    loop {
        let (ra, ii);
        if l > 1 {
            l -= 1;
            ra = a[l - 1];
            ii = ib[l - 1];
        } else {
            ra = a[ir - 1];
            ii = ib[ir - 1];
            a[ir - 1] = a[0];
            ib[ir - 1] = ib[0];
            ir -= 1;
            if ir == 1 {
                a[0] = ra;
                ib[0] = ii;
                return;
            }
        }
        let mut i = l;
        let mut j = l << 1;
        while j <= ir {
            if j < ir && a[j - 1] > a[j] {
                j += 1;
            }
            if ra > a[j - 1] {
                a[i - 1] = a[j - 1];
                ib[i - 1] = ib[j - 1];
                i = j;
                j += i;
            } else {
                j = ir + 1;
            }
        }
        a[i - 1] = ra;
        ib[i - 1] = ii;
    }
}

#[cfg(test)]
#[allow(clippy::float_cmp)] // exact values are meant
mod tests {
    use super::*;

    fn rng(seed: i32) -> RRng {
        RRng::set_seed(seed).unwrap()
    }

    #[test]
    fn set_seed_rejects_na_integer() {
        assert_eq!(RRng::set_seed(i32::MIN), Err(Error::InvalidSeed(i32::MIN)));
        assert!(RRng::set_seed(i32::MIN + 1).is_ok());
    }

    #[test]
    fn set_seed_leaves_the_position_at_624() {
        let g = rng(1111);
        let s = g.state();
        assert_eq!(s.len(), 625);
        assert_eq!(s[0], 624);
        // R: set.seed(1111); .Random.seed[2:3]
        assert_eq!(&s[1..3], &[870_100_067, 1_759_121_992]);
    }

    #[test]
    fn runif_with_equal_bounds_draws_nothing() {
        let mut g = rng(5);
        let before = g.clone();
        assert_eq!(g.runif(2.0, 2.0), 2.0);
        assert_eq!(g, before);
        assert!(g.runif(1.0, 0.0).is_nan());
        assert!(g.runif(0.0, f64::INFINITY).is_nan());
        assert_eq!(g, before);
    }

    #[test]
    fn norm_rand_draws_twice() {
        let mut a = rng(1);
        let mut b = rng(1);
        a.skip_norm_rand(3);
        for _ in 0..6 {
            b.unif_rand();
        }
        assert_eq!(a, b);
    }

    #[test]
    fn unif_index_draws_at_least_once() {
        let mut g = rng(1);
        assert_eq!(g.unif_index(1), 0);
        assert_eq!(g.state()[0], 1);
        assert_eq!(g.unif_index(0), 0);
        assert_eq!(g.state()[0], 1);
    }

    #[test]
    fn sample_int_stops_where_r_stops() {
        let mut g = rng(1);
        assert_eq!(
            g.sample_int(5, 10, false),
            Err(Error::SampleLargerThanPopulation { n: 5, size: 10 })
        );
        assert_eq!(
            g.sample_int(0, 1, true),
            Err(Error::InvalidPopulationSize { n: 0, size: 1 })
        );
        assert_eq!(
            g.sample_int(4_500_000_000_000_001, 1, true),
            Err(Error::InvalidPopulationSize {
                n: 4_500_000_000_000_001,
                size: 1
            })
        );
        // Through the hash (n > 1e7, size <= n/2)
        assert_eq!(
            g.sample_int(4_500_000_000_000_001, 1, false),
            Err(Error::InvalidPopulationSize {
                n: 4_500_000_000_000_001,
                size: 1
            })
        );
        assert_eq!(g.sample_int(0, 0, false), Ok(vec![]));
        assert_eq!(g, rng(1), "no draws");
    }

    #[test]
    fn sample2_takes_size_as_an_int() {
        // 2^31 values, without replacement, from 2^33: R's asInteger(size) is NA.
        let mut g = rng(1);
        assert_eq!(
            g.sample_int(1 << 33, 1 << 31, false),
            Err(Error::InvalidSampleSize { size: 1 << 31 })
        );
    }

    #[test]
    fn sample_int_without_replacement_is_a_permutation() {
        let mut g = rng(7);
        let mut s = g.sample_int(30, 30, false).unwrap();
        s.sort_unstable();
        assert_eq!(s, (1..=30).collect::<Vec<u64>>());
    }

    #[test]
    fn sample_int_prob_stops_where_r_stops() {
        let mut g = rng(1);
        assert_eq!(
            g.sample_int_prob(&[1.0, f64::NAN], 1),
            Err(Error::NonFiniteProbability { index: 1 })
        );
        assert_eq!(
            g.sample_int_prob(&[1.0, f64::INFINITY], 1),
            Err(Error::NonFiniteProbability { index: 1 })
        );
        assert_eq!(
            g.sample_int_prob(&[1.0, -1.0], 1),
            Err(Error::NegativeProbability { index: 1 })
        );
        assert_eq!(
            g.sample_int_prob(&[0.0, 0.0], 1),
            Err(Error::TooFewPositiveProbabilities)
        );
        // sample.int(0, 1, TRUE, numeric(0)): the first argument is checked first
        assert_eq!(
            g.sample_int_prob(&[], 1),
            Err(Error::InvalidPopulationSize { n: 0, size: 1 })
        );
        assert_eq!(
            g.sample_int_prob(&[], 0),
            Err(Error::TooFewPositiveProbabilities)
        );
        assert_eq!(g, rng(1), "no draws");
    }

    #[test]
    fn rcpp_sample_stops_where_rcpp_stops() {
        let mut g = rng(1);
        assert_eq!(
            g.rcpp_sample_prob(&[1.0, f64::NAN], 1),
            Err(Error::NonFiniteProbability { index: 1 })
        );
        assert_eq!(
            g.rcpp_sample_prob(&[-1.0, 1.0], 1),
            Err(Error::NegativeProbability { index: 0 })
        );
        assert_eq!(
            g.rcpp_sample_prob(&[0.0], 1),
            Err(Error::TooFewPositiveProbabilities)
        );
        assert_eq!(
            g.rcpp_sample_index(0, 1),
            Err(Error::InvalidPopulationSize { n: 0, size: 1 })
        );
        assert_eq!(g.rcpp_sample_index(0, 0), Ok(vec![]));
        assert_eq!(g, rng(1), "no draws");
    }

    #[test]
    fn rcpp_index_rounds_where_r_rejects() {
        // Rcpp: (int)(n * u), one draw each; R: rejection sampling on 16-bit chunks.
        let mut a = rng(1111);
        let mut b = rng(1111);
        let rcpp = a.rcpp_sample_index(10, 1).unwrap()[0];
        let u = b.unif_rand();
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let expected = (10.0 * u) as usize;
        assert_eq!(rcpp, expected);
        assert_eq!(a, b);
    }

    #[test]
    fn rcpp_walker_draws_once_per_value_and_r_at_least_twice() {
        let p: Vec<f64> = (0..300).map(|i| f64::from(i % 3 + 1)).collect();
        let mut a = rng(3);
        a.rcpp_sample_prob(&p, 10).unwrap();
        assert_eq!(a.state()[0], 10);
        let mut b = rng(3);
        b.sample_int_prob(&p, 10).unwrap();
        assert!(b.state()[0] >= 20);
    }

    #[test]
    fn revsort_matches_r_on_ties() {
        // Worked through R's loop: ties come out in heapsort's order, not the input order.
        let mut a = [1.0, 3.0, 3.0, 2.0, 3.0];
        let mut ib = [1, 2, 3, 4, 5];
        revsort(&mut a, &mut ib);
        assert_eq!(a, [3.0, 3.0, 3.0, 2.0, 1.0]);
        assert_eq!(ib, [5, 3, 2, 4, 1]);
    }

    #[test]
    fn walker_tables_cover_each_value() {
        // p = (0.5, 0.25, 0.25), n = 3: q = (1.5, 0.75, 0.75). HL = [1, 2, 0]: entries 1 and
        // 2 alias 0, and q[0] = 1.5 - 0.25 - 0.25 = 1.
        let (q, a) = walker_tables(&[0.5, 0.25, 0.25]);
        assert_eq!(q, [1.0, 1.75, 2.75]);
        assert_eq!(a, [0, 0, 0]);
    }

    #[test]
    fn seeds_from_random_bits_are_valid_and_non_negative() {
        assert_eq!(seed_from_random_bits(0), 0);
        assert_eq!(seed_from_random_bits(1), 0);
        assert_eq!(seed_from_random_bits(2222), 1111);
        assert_eq!(seed_from_random_bits(u32::MAX), i32::MAX);
        assert_eq!(seed_from_random_bits(0x8000_0000), 1 << 30);
        assert!(RRng::set_seed(seed_from_random_bits(u32::MAX)).is_ok());
    }
}
