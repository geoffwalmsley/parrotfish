//! R's random number generator, so that code ported from R can draw R's random numbers.
//!
//! **Spike for #10** ("how to test the GA and SA optimisers against R"): it shows that R's
//! default generator and the `sample()` variants `GA::ga()` uses can be reproduced bit for bit.
//! It is not used by any ported function yet.
//!
//! Ported from R 4.6.1 (the R reference image), with R's default `RNGkind()`:
//! `"Mersenne-Twister"`, `"Inversion"`, `"Rejection"`.
//!
//! | R | Rust |
//! | --- | --- |
//! | `set.seed(seed)`: `RNG_Init`, `FixupSeeds` (`src/main/RNG.c`) | [`RRng::new`] |
//! | `unif_rand()`: `MT_genrand`, `fixup` (`RNG.c`) | [`RRng::unif_rand`] |
//! | `runif(1, a, b)` (`src/nmath/runif.c`); Rcpp's `runif(n, a, b)` | [`RRng::runif`] |
//! | `norm_rand()` with `"Inversion"` (`src/nmath/snorm.c`): two draws per value | [`RRng::skip_norm_rand`] |
//! | `R_unif_index(dn)` with `"Rejection"` (`RNG.c`) | [`RRng::unif_index`] |
//! | `sample.int(n, size, replace)` (`do_sample`, `src/main/random.c`) | [`RRng::sample_int`] |
//! | `sample.int(n, size, TRUE, prob)` (`do_sample`, `ProbSampleReplace`, `walker_ProbSampleReplace`) | [`RRng::sample_int_prob`] |
//! | Rcpp's `sample(x, size, TRUE)` (Rcpp 1.1.2, `sugar/functions/sample.h`, `EmpiricalSample`) | [`RRng::rcpp_sample_index`] |
//! | Rcpp's `sample(x, size, TRUE, prob)` (`Normalize`, `SampleReplace`, `WalkerSample`) | [`RRng::rcpp_sample_prob`] |
//! | `revsort` (`src/main/sort.c`) | `revsort` |
//!
//! GA's C++ operators call Rcpp's `sample()`, not R's: it picks an index with `(int)(n *
//! unif_rand())` (R's old `"Rounding"` method) instead of `R_unif_index`, and its Walker alias
//! method draws once per value where R's draws at least twice.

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

/// Why R's `sample()` with `prob` stops.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SampleError {
    /// `prob` has a value that is not finite (R: "NA in probability vector").
    NonFiniteProbability,
    /// `prob` has a negative value (R: "negative probability").
    NegativeProbability,
    /// No value of `prob` is positive (R: "too few positive probabilities").
    NoPositiveProbability,
}

/// R's random number generator: Mersenne-Twister, seeded as `set.seed()` seeds it.
///
/// The state is R's `.Random.seed` without its first element (the kind code, 10403): the
/// position `mti` and the 624 words `mt`.
#[derive(Clone)]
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
    /// R's `set.seed(seed)` (`do_setseed`, `RNG_Init`, `FixupSeeds` in `RNG.c`).
    #[must_use]
    pub fn new(seed: i32) -> Self {
        // RNG_Init(kind, (Int32) seed): Int32 is unsigned int.
        let mut seed = seed.cast_unsigned();
        // "Initial scrambling"
        for _ in 0..50 {
            seed = seed.wrapping_mul(69069).wrapping_add(1);
        }
        // i_seed[0] is mti, *but* this is needed for historical consistency: R fills all 625
        // words, the first of which FixupSeeds then overwrites with 624.
        let mut dummy = [0_u32; N + 1];
        for d in &mut dummy {
            seed = seed.wrapping_mul(69069).wrapping_add(1);
            *d = seed;
        }
        let mut mt = [0_u32; N];
        mt.copy_from_slice(&dummy[1..]);
        // FixupSeeds(MERSENNE_TWISTER, initial = 1): I1 (mti) = 624. R re-seeds from the clock if
        // all 624 words are 0, which the congruential generator above cannot produce.
        debug_assert!(mt.iter().any(|&w| w != 0));
        Self { mt, mti: N }
    }

    /// The state as R's `.Random.seed[-1]` holds it: `mti`, then the 624 words.
    #[must_use]
    pub fn state(&self) -> Vec<u32> {
        let mut s = Vec::with_capacity(N + 1);
        s.push(u32::try_from(self.mti).expect("mti <= 624"));
        s.extend_from_slice(&self.mt);
        s
    }

    /// `MT_genrand` in `RNG.c`: a double in [0, 1).
    fn mt_genrand(&mut self) -> f64 {
        const MAG01: [u32; 2] = [0, MATRIX_A];
        // R calls MT_sgenrand(4357) when mti == N + 1, which set.seed never leaves.
        if self.mti >= N {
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
        f64::from(y) * TWO_POW_M32
    }

    /// R's `unif_rand()`: a uniform double in (0, 1). `fixup` moves 0 to `0.5 * i2_32m1`.
    pub fn unif_rand(&mut self) -> f64 {
        let x = self.mt_genrand();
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
    /// Quirk kept: when `a == b` it returns `a` without drawing.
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
    /// two uniforms (`u = unif_rand(); u = (int)(BIG*u) + unif_rand()`). The normal values
    /// themselves (R's `qnorm`) are not computed: `ga()` only needs the draws consumed by its
    /// `rnorm(10)`.
    pub fn skip_norm_rand(&mut self, n: usize) {
        for _ in 0..2 * n {
            self.unif_rand();
        }
    }

    /// `rbits` in `RNG.c`: a random integer below 2^bits, from 16-bit chunks.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // (int) floor(u * 65536) in [0, 65535]
    fn rbits(&mut self, bits: u32) -> u64 {
        let mut v: u64 = 0;
        let mut n = 0;
        while n <= bits {
            let v1 = (self.unif_rand() * 65536.0).floor() as u64;
            v = v.wrapping_mul(65536).wrapping_add(v1);
            n += 16;
        }
        v & ((1_u64 << bits) - 1)
    }

    /// R's `R_unif_index(dn)` with `sample.kind = "Rejection"`: a uniform integer in `0..dn`,
    /// by rejection sampling from the integers below the next power of two.
    ///
    /// R computes `bits = (int) ceil(log2(dn))`; for an integer `dn >= 1` that is the number
    /// of bits of `dn - 1`, computed here without `log2`. Each call draws at least once, even
    /// for `dn = 1`.
    pub fn unif_index(&mut self, dn: u64) -> u64 {
        if dn == 0 {
            return 0;
        }
        let bits = u64::BITS - (dn - 1).leading_zeros();
        loop {
            let dv = self.rbits(bits);
            if dv < dn {
                return dv;
            }
        }
    }

    /// R's `sample.int(n, size, replace)` without `prob` (`do_sample`): 1-based, as R returns.
    ///
    /// # Panics
    /// If `!replace && size > n` (R stops: "cannot take a sample larger than the population").
    pub fn sample_int(&mut self, n: u64, size: usize, replace: bool) -> Vec<u64> {
        if replace || size < 2 {
            return (0..size).map(|_| self.unif_index(n) + 1).collect();
        }
        let size_u64 = u64::try_from(size).expect("size fits in u64");
        assert!(
            size_u64 <= n,
            "cannot take a sample larger than the population"
        );
        let mut x: Vec<u64> = (0..n).collect();
        let mut n = n;
        let mut y = Vec::with_capacity(size);
        for _ in 0..size {
            let j = usize::try_from(self.unif_index(n)).expect("index fits in usize");
            y.push(x[j] + 1);
            n -= 1;
            x[j] = x[usize::try_from(n).expect("index fits in usize")];
        }
        y
    }

    /// R's `sample.int(length(prob), size, replace = TRUE, prob)` (`do_sample`): 1-based.
    /// `FixupProb` scales `prob` to sum to 1; then Walker's alias method if more than 200
    /// values have `n * p > 0.1`, otherwise `ProbSampleReplace` (inversion over the
    /// probabilities sorted by `revsort`).
    ///
    /// # Errors
    /// R's `FixupProb` stops: see [`SampleError`].
    pub fn sample_int_prob(
        &mut self,
        prob: &[f64],
        size: usize,
    ) -> Result<Vec<usize>, SampleError> {
        let n = prob.len();
        let mut p = prob.to_vec();
        fixup_prob(&mut p)?;
        if count_large(&p) > 200 {
            let (q, a) = walker_tables(&p);
            let nn = u64::try_from(n).expect("n fits in u64");
            Ok((0..size)
                .map(|_| {
                    // Sample_kind is REJECTION: k = (int) R_unif_index(n); rU = k + unif_rand()
                    let k = usize::try_from(self.unif_index(nn)).expect("index fits in usize");
                    #[allow(clippy::cast_precision_loss)] // k < n < 2^53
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
    /// unif_rand())`. 0-based.
    #[allow(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        clippy::cast_precision_loss
    )] // C's (int) of a double in [0, n)
    pub fn rcpp_sample_index(&mut self, n: usize, size: usize) -> Vec<usize> {
        (0..size)
            .map(|_| (n as f64 * self.unif_rand()) as usize)
            .collect()
    }

    /// Rcpp's `sample(x, size, replace = TRUE, prob)`, as GA's `gareal_lsSelection_Rcpp` calls
    /// it on `x = 0:(n-1)`: `Normalize`, then `WalkerSample` if more than 200 values have `n *
    /// p > 0.1`, otherwise `SampleReplace` (R's `ProbSampleReplace`, with R's `revsort`).
    /// 0-based.
    ///
    /// # Errors
    /// Where Rcpp's `Normalize` stops: see [`SampleError`].
    #[allow(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        clippy::cast_precision_loss
    )] // C's (int) of a double in [0, n)
    pub fn rcpp_sample_prob(
        &mut self,
        prob: &[f64],
        size: usize,
    ) -> Result<Vec<usize>, SampleError> {
        let n = prob.len();
        let mut p = prob.to_vec();
        // Normalize: the same checks and sum as R's FixupProb (it also adds the zeros).
        fixup_prob(&mut p)?;
        if count_large(&p) > 200 {
            let (q, a) = walker_tables(&p);
            Ok((0..size)
                .map(|_| {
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

/// `FixupProb` in `random.c`: check `p`, then divide it by the sum of its positive values
/// (summed left to right in double).
fn fixup_prob(p: &mut [f64]) -> Result<(), SampleError> {
    let mut sum = 0.0;
    let mut npos = 0;
    for &x in p.iter() {
        if !x.is_finite() {
            return Err(SampleError::NonFiniteProbability);
        }
        if x < 0.0 {
            return Err(SampleError::NegativeProbability);
        }
        if x > 0.0 {
            npos += 1;
            sum += x;
        }
    }
    if npos == 0 {
        return Err(SampleError::NoPositiveProbability);
    }
    for x in p.iter_mut() {
        *x /= sum;
    }
    Ok(())
}

/// The count `nc` of `n * p[i] > 0.1` that chooses Walker's alias method (`nc > 200`).
#[allow(clippy::cast_precision_loss)] // n < 2^53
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
#[allow(clippy::cast_precision_loss)] // n < 2^53
fn walker_tables(p: &[f64]) -> (Vec<f64>, Vec<usize>) {
    let n = p.len();
    let mut hl = vec![0_usize; n];
    let mut q = vec![0.0; n];
    let mut a = vec![0_usize; n];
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
                break;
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
/// draws depend on, so this follows R's loop exactly (1-based indices as in the C).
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
mod ga_replay;

#[cfg(test)]
#[allow(clippy::float_cmp)] // exact values are meant: these check bit-for-bit results
mod tests {
    use super::*;
    use std::collections::HashMap;

    /// The values `r_values.R` wrote in the R reference image, by key.
    pub(super) fn r_values() -> HashMap<&'static str, Vec<f64>> {
        include_str!("rrandom/r_values.txt")
            .lines()
            .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
            .map(|l| {
                let mut it = l.split_whitespace();
                let key = it.next().expect("key");
                let vals = it
                    .map(|v| v.parse::<f64>().expect("a %.17g value"))
                    .collect();
                (key, vals)
            })
            .collect()
    }

    pub(super) fn r(values: &HashMap<&str, Vec<f64>>, key: &str) -> Vec<f64> {
        values
            .get(key)
            .unwrap_or_else(|| panic!("no R value {key}"))
            .clone()
    }

    #[allow(clippy::cast_precision_loss)]
    fn as_f64(v: impl IntoIterator<Item = impl TryInto<u64>>) -> Vec<f64> {
        v.into_iter()
            .map(|x| x.try_into().ok().expect("fits in u64") as f64)
            .collect()
    }

    /// R writes `.Random.seed` as signed ints.
    #[allow(clippy::cast_possible_truncation)]
    pub(super) fn r_state(values: &HashMap<&str, Vec<f64>>, key: &str) -> Vec<u32> {
        r(values, key)
            .iter()
            .map(|&x| (x as i32).cast_unsigned())
            .collect()
    }

    #[test]
    fn set_seed_runif_and_sample_match_r() {
        let v = r_values();
        let mut g = RRng::new(1);
        let u: Vec<f64> = (0..5).map(|_| g.runif(0.0, 1.0)).collect();
        assert_eq!(u, r(&v, "seed1_runif5"));
        assert_eq!(
            as_f64(g.sample_int(100, 10, false)),
            r(&v, "seed1_sample100_10")
        );
    }

    #[test]
    fn set_seed_scrambles_like_r() {
        let v = r_values();
        for seed in [
            1,
            1111,
            42,
            0,
            -1,
            123_456_789,
            2_147_483_647,
            -2_147_483_647,
        ] {
            let mut g = RRng::new(seed);
            let u: Vec<f64> = (0..3).map(|_| g.unif_rand()).collect();
            assert_eq!(u, r(&v, &format!("runif3_seed_{seed}")), "seed {seed}");
        }
        assert_eq!(RRng::new(1111).state(), r_state(&v, "state_seed_1111"));
    }

    #[test]
    fn long_stream_matches_r_across_state_regeneration() {
        let v = r_values();
        let mut g = RRng::new(1111);
        let u: Vec<f64> = (0..2000).map(|_| g.unif_rand()).collect();
        let at: Vec<f64> = [1, 623, 624, 625, 1248, 1249, 2000]
            .iter()
            .map(|&i| u[i - 1])
            .collect();
        assert_eq!(at, r(&v, "seed1111_runif2000_at"));
    }

    #[test]
    fn runif_bounds_and_rnorm_draws_match_r() {
        let v = r_values();
        let mut g = RRng::new(5);
        let mut u: Vec<f64> = (0..3).map(|_| g.runif(35.0, 105.0)).collect();
        u.extend((0..2).map(|_| g.runif(0.01, 1.0)));
        u.push(g.runif(2.0, 2.0)); // draws nothing
        u.push(g.runif(0.0, 1.0));
        assert_eq!(u, r(&v, "runif_bounds"));

        let mut g = RRng::new(1111);
        g.skip_norm_rand(10);
        assert_eq!(vec![g.unif_rand(), g.unif_rand()], r(&v, "after_rnorm10"));
    }

    #[test]
    fn sample_uniform_matches_r() {
        let v = r_values();
        let mut g = RRng::new(1111);
        assert_eq!(
            as_f64(g.sample_int(10, 20, true)),
            r(&v, "sample_replace_10")
        );
        assert_eq!(
            as_f64(g.sample_int(100, 20, true)),
            r(&v, "sample_replace_100")
        );
        assert_eq!(
            as_f64(g.sample_int(1_000_000, 10, true)),
            r(&v, "sample_replace_1e6")
        );
        assert_eq!(
            as_f64(g.sample_int(2_147_483_647, 5, true)),
            r(&v, "sample_replace_intmax")
        );
        assert_eq!(
            as_f64(g.sample_int(3_000_000_000, 5, true)),
            r(&v, "sample_replace_3e9")
        );
        assert_eq!(as_f64(g.sample_int(1, 3, true)), r(&v, "sample_replace_1"));
        assert_eq!(vec![g.unif_rand()], r(&v, "after_sample_replace"));

        let mut g = RRng::new(1111);
        assert_eq!(
            as_f64(g.sample_int(100, 100, false)),
            r(&v, "sample_perm_100")
        );
        assert_eq!(as_f64(g.sample_int(40, 40, false)), r(&v, "sample_perm_40"));
        assert_eq!(
            as_f64(g.sample_int(50, 7, false)),
            r(&v, "sample_noreplace_50_7")
        );
        assert_eq!(vec![g.unif_rand()], r(&v, "after_sample_noreplace"));
    }

    #[test]
    fn sample_with_prob_matches_r() {
        let v = r_values();
        let mut g = RRng::new(1111);
        for name in ["p5", "p40", "p100", "catch", "p300"] {
            let p = r(&v, &format!("prob_{name}_p"));
            let s = g.sample_int_prob(&p, 60).expect("valid prob");
            assert_eq!(
                as_f64(s),
                r(&v, &format!("prob_{name}_sample")),
                "prob {name}"
            );
        }
        assert_eq!(vec![g.unif_rand()], r(&v, "after_prob"));
    }

    #[test]
    fn sample_with_prob_stops_where_r_stops() {
        let mut g = RRng::new(1);
        assert_eq!(
            g.sample_int_prob(&[1.0, f64::NAN], 1),
            Err(SampleError::NonFiniteProbability)
        );
        assert_eq!(
            g.sample_int_prob(&[1.0, -1.0], 1),
            Err(SampleError::NegativeProbability)
        );
        assert_eq!(
            g.sample_int_prob(&[0.0, 0.0], 1),
            Err(SampleError::NoPositiveProbability)
        );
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
}
