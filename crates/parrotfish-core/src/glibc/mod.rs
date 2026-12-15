//! The C library's `exp`, `log`, `pow`, `sin`, `log10` (#68), `cos`, `tan`, `expm1`, `log1p` and
//! `log2` (#103) as R's reference platform computes them: glibc 2.39's libm (Ubuntu 24.04,
//! x86_64), ported to Rust so that every target rounds them as R does (TECHNICAL.md, "Maths
//! library").
//!
//! On x86_64, glibc picks each function's variant when it loads (an IFUNC): the reference
//! image, and any x86_64 machine with FMA and AVX2, runs the `-fma` builds of `e_exp.c`,
//! `e_log.c`, `e_pow.c` and `s_sin.c` (`sysdeps/x86_64/fpu/multiarch/`, compiled with `-mfma
//! -mavx2`). There GCC contracts `a * b + c` into one fused multiply-add wherever the product
//! has no other use, and `__FP_FAST_FMA` selects the source's own `__builtin_fma` paths, so
//! they round differently from the plain C builds that other targets of glibc compile. The
//! port follows those FMA builds operation for operation: each [`f64::mul_add`] stands for a
//! `vfmadd`/`vfnmadd`/`vfmsub` of the disassembled `libm.so.6` (2.39-0ubuntu8, the R reference
//! image's), and every other operation for one of the C source's, in the C source's order.
//! The same holds for `cos` (`__cos_fma`, `s_sin.c`), `tan` (`s_tan.c`), `expm1` (`s_expm1.c`),
//! `log1p` (`s_log1p.c`) and `log2` (`e_log2.c`), whose FMA builds IFUNC picks too.
//! `__branred` and `log10` are not multiarch: they are plain SSE2 builds without fused
//! operations (`log10` calls the FMA `log`).
//!
//! The tables are glibc's, checked against the bytes of the R image's `libm.so.6`.
//! [`f64::mul_add`] is a correctly rounded fused multiply-add on every target (in software where
//! the target has none, as wasm32), so the results are the same everywhere.
//!
//! Errors and exceptions: glibc sets `errno` and raises floating-point exceptions where a result
//! overflows, underflows or is undefined; the port returns the same values (infinities, zeros,
//! NaN) and sets nothing. Rounding modes other than to-nearest are not supported (R never
//! changes the mode).
//!
//! # Licence
//!
//! Ported from the GNU C Library 2.39, `sysdeps/ieee754/dbl-64/`: `e_exp.c`, `e_exp_data.c`,
//! `e_log.c`, `e_log_data.c`, `e_pow.c`, `e_pow_log_data.c`, `e_log2.c` and `e_log2_data.c`
//! (Copyright (C) 2018-2024 Free Software Foundation, Inc.), `s_sin.c`, `sincostab.c`,
//! `branred.c`, `branred.h`, `usncs.h`, `s_tan.c`, `utan.h`, `utan.tbl` and `dla.h` (IBM
//! Accurate Mathematical Library, written by International Business Machines Corp.; Copyright
//! (C) 2001-2024 Free Software Foundation, Inc.), and `e_log10.c`, `s_expm1.c` and `s_log1p.c`
//! (Copyright (C) 1993 by Sun Microsystems, Inc.; "Permission to use, copy, modify, and
//! distribute this software is freely granted, provided that this notice is preserved."). The
//! GNU C Library is free software, licensed under the GNU Lesser General Public License, version
//! 2.1 or later, which allows it to be combined into this GPL-3.0 work (LGPL-2.1, section 3).

#![allow(
    clippy::unreadable_literal,  // glibc's bit patterns, digit for digit
    clippy::excessive_precision, // and its decimal constants
    clippy::approx_constant,     // ivln10 is glibc's, not LOG10_E by name
    clippy::eq_op,               // (x - x) / (x - x) is glibc's NaN
    clippy::float_cmp,           // as glibc compares
    clippy::cast_possible_truncation,
    clippy::cast_possible_wrap,
    clippy::cast_sign_loss,
    clippy::many_single_char_names,
    clippy::similar_names,
)]

mod branred;
mod exp;
mod exp_data;
mod expm1;
mod log;
mod log10;
mod log1p;
mod log2;
mod log2_data;
mod log_data;
mod pow;
mod pow_log_data;
mod sin;
mod sincostab;
mod tan;
mod utan_tbl;

pub(crate) use exp::exp;
pub(crate) use expm1::expm1;
pub(crate) use log::log;
pub(crate) use log1p::log1p;
pub(crate) use log2::log2;
pub(crate) use log10::log10;
pub(crate) use pow::pow;
pub(crate) use sin::{cos, sin};
pub(crate) use tan::tan;

/// The top 12 bits of a double: its sign and exponent (`top12` of `e_exp.c` and `e_pow.c`).
#[inline]
fn top12(x: f64) -> u32 {
    (x.to_bits() >> 52) as u32
}

/// `__math_oflow(sign)` (`math_err.c`): an overflow, +-Inf.
#[inline]
fn oflow(sign: u32) -> f64 {
    if sign != 0 {
        f64::NEG_INFINITY
    } else {
        f64::INFINITY
    }
}

/// `__math_uflow(sign)` (`math_err.c`): an underflow to +-0.
#[inline]
fn uflow(sign: u32) -> f64 {
    if sign != 0 { -0.0 } else { 0.0 }
}

/// `__math_invalid(x)` (`math_err.c`): `(x - x) / (x - x)`, NaN.
#[inline]
fn invalid(x: f64) -> f64 {
    (x - x) / (x - x)
}

#[cfg(test)]
mod tests;
