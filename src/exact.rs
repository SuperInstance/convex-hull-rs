//! Exact signs, with no dependencies.
//!
//! An `f64` is an integer times a power of two, so a sum of products of `f64`s
//! can be added up exactly in a long fixed-size integer. That is only needed
//! when the ordinary rounded result is too close to zero to trust.

use std::cmp::Ordering;

/// Enough bits for any product of two finite `f64`s, plus carries.
const LIMBS: usize = 67;

/// Sign of `(a1 - a0) * (b1 - b0) - (c1 - c0) * (d1 - d0)`, exactly.
///
/// All inputs must be finite.
pub(crate) fn det_sign([a1, a0, b1, b0, c1, c0, d1, d0]: [f64; 8]) -> Ordering {
    let left = (a1 - a0) * (b1 - b0);
    let right = (c1 - c0) * (d1 - d0);
    let det = left - right;
    let size = left.abs() + right.abs();
    // Shewchuk's error bound, (3 + 16u)u with u = 2^-53. It does not hold near
    // underflow, and overflow makes `size` infinite.
    if size.is_finite() && size > 1e-280 && det.abs() > 3.330_669_073_875_472e-16 * size {
        return if det > 0.0 {
            Ordering::Greater
        } else {
            Ordering::Less
        };
    }
    sum_sign([
        (false, a1, b1),
        (true, a1, b0),
        (true, a0, b1),
        (false, a0, b0),
        (true, c1, d1),
        (false, c1, d0),
        (false, c0, d1),
        (true, c0, d0),
    ])
}

/// `x` as `(negative, mantissa, exponent)`.
fn split(x: f64) -> (bool, u64, i32) {
    let bits = x.to_bits();
    let exp = ((bits >> 52) & 0x7ff) as i32;
    let frac = bits & ((1 << 52) - 1);
    let mantissa = if exp == 0 { frac } else { frac | (1 << 52) };
    (bits >> 63 == 1, mantissa, exp.max(1) - 1075)
}

/// Sign of a sum of products. The flag subtracts that product.
fn sum_sign(terms: [(bool, f64, f64); 8]) -> Ordering {
    let mut positive = [0u64; LIMBS];
    let mut negative = [0u64; LIMBS];
    for (minus, x, y) in terms {
        let (sx, mx, ex) = split(x);
        let (sy, my, ey) = split(y);
        let product = u128::from(mx) * u128::from(my);
        // The smallest exponent of a product is 2 * -1074.
        let shift = (ex + ey + 2148) as usize;
        let (limb, offset) = (shift / 64, shift % 64);
        let low = product << offset;
        let high = if offset == 0 {
            0
        } else {
            (product >> (128 - offset)) as u64
        };
        let total = if minus ^ sx ^ sy {
            &mut negative
        } else {
            &mut positive
        };
        let mut carry = false;
        for (i, word) in [low as u64, (low >> 64) as u64, high]
            .into_iter()
            .chain(std::iter::repeat(0))
            .enumerate()
            .take(LIMBS - limb)
        {
            let (sum, c1) = total[limb + i].overflowing_add(word);
            let (sum, c2) = sum.overflowing_add(u64::from(carry));
            total[limb + i] = sum;
            carry = c1 || c2;
            if i >= 2 && !carry {
                break;
            }
        }
    }
    positive.iter().rev().cmp(negative.iter().rev())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Integers below 2^52 are exact as `f64`, and their determinants fit i128.
    #[test]
    fn matches_i128_near_zero() {
        let mut s = 7u64;
        let mut next = move |bits: u32| {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            (s >> (64 - bits)) as i64
        };
        for case in 0..100_000 {
            // det = a*(b*k + e) - b*(a*k), which is a*e: tiny beside the terms.
            let (a, b, k) = (next(25), next(25), next(25));
            let e = i64::from(case % 3) - 1;
            let v = [a, 0, b * k + e, 0, b, 0, a * k, 0];
            let want = (i128::from(a) * i128::from(e)).cmp(&0);
            assert_eq!(det_sign(v.map(|x| x as f64)), want, "{v:?}");
        }
    }

    #[test]
    fn extreme_exponents() {
        let (big, tiny) = (f64::MAX, f64::from_bits(1));
        for x in [big, tiny, 1.0] {
            assert_eq!(det_sign([x, 0., x, 0., x, 0., x, 0.]), Ordering::Equal);
            assert_eq!(det_sign([x, -x, x, -x, x, 0., x, 0.]), Ordering::Greater);
            assert_eq!(det_sign([x, 0., x, 0., x, -x, x, -x]), Ordering::Less);
        }
        assert_eq!(
            det_sign([big, -big, tiny, 0., big, -big, 0., 0.]),
            Ordering::Greater
        );
    }
}
