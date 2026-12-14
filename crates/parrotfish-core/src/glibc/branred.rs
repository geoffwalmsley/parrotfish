//! glibc 2.39's `__branred` (`sysdeps/ieee754/dbl-64/branred.c` and `branred.h`, IBM Accurate
//! Mathematical Library): the range reduction of `sin` for |x| > 105414350. It is not one of the
//! multiarch functions, so x86_64 runs a plain SSE2 build of it, without fused operations.
//!
//! Ported from the GNU C Library: Copyright (C) 2001-2024 Free Software Foundation, Inc. (IBM
//! Accurate Mathematical Library, written by International Business Machines Corp.) Licensed under
//! the LGPL 2.1 or later; see the licence in [`super`].

// branred.h (little-endian mynumber words, as doubles)
const T576: f64 = f64::from_bits(0x63f0000000000000); // 2 ^ 576
const TM600: f64 = f64::from_bits(0x1a70000000000000); // 2 ^- 600
const TM24: f64 = f64::from_bits(0x3e70000000000000); // 2 ^- 24
const BIG: f64 = f64::from_bits(0x4338000000000000); // 6755399441055744
const BIG1: f64 = f64::from_bits(0x4358000000000000); // 27021597764222976
const HP0: f64 = f64::from_bits(0x3ff921fb54442d18); // 1.5707963267948966
const HP1: f64 = f64::from_bits(0x3c91a62633145c07); // 6.123233995736766e-17
const MP1: f64 = f64::from_bits(0x3ff921fb58000000); // 1.5707963407039642
const MP2: f64 = f64::from_bits(0xbe4dde9740000000); // -1.3909067675399456e-08
/// `split`: `CN` of `dla.h`, 2^27 + 1.
const SPLIT: f64 = 134217729.0;

/// `toverp`: 2/pi in base 2^24.
const TOVERP: [f64; 75] = [
    10680707.0, 7228996.0, 1387004.0, 2578385.0, 16069853.0, 12639074.0, 9804092.0, 4427841.0,
    16666979.0, 11263675.0, 12935607.0, 2387514.0, 4345298.0, 14681673.0, 3074569.0, 13734428.0,
    16653803.0, 1880361.0, 10960616.0, 8533493.0, 3062596.0, 8710556.0, 7349940.0, 6258241.0,
    3772886.0, 3769171.0, 3798172.0, 8675211.0, 12450088.0, 3874808.0, 9961438.0, 366607.0,
    15675153.0, 9132554.0, 7151469.0, 3571407.0, 2607881.0, 12013382.0, 4155038.0, 6285869.0,
    7677882.0, 13102053.0, 15825725.0, 473591.0, 9065106.0, 15363067.0, 6271263.0, 9264392.0,
    5636912.0, 4652155.0, 7056368.0, 13614112.0, 10155062.0, 1944035.0, 9527646.0, 15080200.0,
    6658437.0, 6231200.0, 6832269.0, 16767104.0, 5075751.0, 3212806.0, 1398474.0, 7579849.0,
    6349435.0, 12618859.0, 4703257.0, 12806093.0, 14477321.0, 2786137.0, 12875403.0, 9837734.0,
    14528324.0, 13719321.0, 343717.0,
];

/// One half of `__branred`'s reduction, for `x1` or `x2`: `(sum, b, bb)`, where `xi` times 2/pi
/// is `sum + b + bb`, `sum` a multiple of 4 and |b| <= 1/2 or so.
fn reduce_part(xi: f64) -> (f64, f64, f64) {
    let mut r = [0.0_f64; 6];
    let mut sum = 0.0;
    // k = (u.i[HIGH_HALF]>>20)&2047; k = (k-450)/24 (C's division truncates)
    let hi = (xi.to_bits() >> 32) as u32 as i32;
    let k = (((hi >> 20) & 2047) - 450) / 24;
    let k = k.max(0) as usize;
    // gor.x = t576.x; gor.i[HIGH_HALF] -= ((k*24)<<20)
    let mut gor = f64::from_bits(T576.to_bits() - (((k as u64) * 24) << 52));
    for (i, ri) in r.iter_mut().enumerate() {
        *ri = xi * TOVERP[k + i] * gor;
        gor *= TM24;
    }
    for ri in r.iter_mut().take(3) {
        let s = (*ri + BIG) - BIG;
        sum += s;
        *ri -= s;
    }
    let mut t = 0.0;
    for i in 0..6 {
        t += r[5 - i];
    }
    let bb = (((((r[0] - t) + r[1]) + r[2]) + r[3]) + r[4]) + r[5];
    let s = (t + BIG) - BIG;
    sum += s;
    t -= s;
    let b = t + bb;
    let bb = (t - b) + bb;
    let s = (sum + BIG1) - BIG1;
    sum -= s;
    (sum, b, bb)
}

/// `__branred(x, &a, &aa)`: `(n, a, aa)` with x = n pi/2 + (a + aa) (n mod 4), |a + aa| < pi/4.
pub(super) fn branred(x: f64) -> (u32, f64, f64) {
    let x = x * TM600;
    // split x to two numbers
    let t = x * SPLIT;
    let x1 = t - (t - x);
    let x2 = x - x1;
    let (sum1, b1, bb1) = reduce_part(x1);
    let (sum2, b2, bb2) = reduce_part(x2);

    let mut sum = sum1 + sum2;
    let mut b = b1 + b2;
    let bb = if b1.abs() > b2.abs() {
        (b1 - b) + b2
    } else {
        (b2 - b) + b1
    };
    if b > 0.5 {
        b -= 1.0;
        sum += 1.0;
    } else if b < -0.5 {
        b += 1.0;
        sum -= 1.0;
    }
    let s = b + (bb + bb1 + bb2);
    let t = ((b - s) + bb) + (bb1 + bb2);
    let b = s * SPLIT;
    let t1 = b - (b - s);
    let t2 = s - t1;
    let b = s * HP0;
    let bb = (((t1 * MP1 - b) + t1 * MP2) + t2 * MP1) + (t2 * MP2 + s * HP1 + t * HP0);
    let s = b + bb;
    let t = (b - s) + bb;
    // ((int) sum)&3: return quarter of unit circle
    (((sum as i32) & 3) as u32, s, t)
}
