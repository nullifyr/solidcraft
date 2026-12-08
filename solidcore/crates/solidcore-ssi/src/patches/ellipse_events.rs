//! Directed trigonometric evaluations and angle events for conic clipping.
//!
//! These certify carrier events, not patch membership or surface incidence.
//! The open gaps between event brackets can be classified only after all
//! finite boundary carriers and seam ownership have been accounted for.

use super::piece::{add_dn, add_up, div_dn, div_up, mul_dn, mul_up, sub_dn, sub_up};
use solidcore::geom::expansion::{two_product as two_prod_exact, two_sum};
use solidcore::math::det;

/// Nearest representable lower bound on 2π.
pub const TAU_DN: f64 = f64::from_bits(0x4019_21fb_5444_2d18);
/// Nearest representable upper bound on 2π.
pub const TAU_UP: f64 = f64::from_bits(0x4019_21fb_5444_2d19);

/// 106-bit split of `π/2 = PI_HALF_HI + PI_HALF_LO + rem` with `|rem| < 2^-105`.
const PI_HALF_HI: f64 = f64::from_bits(0x3ff9_21fb_5444_2d18);
const PI_HALF_LO: f64 = f64::from_bits(0x3c91_a626_3314_5c07);
const PI_HALF_REM_ERR: f64 = f64::from_bits(0x3960_0000_0000_0000);

/// Self-contained, mathematically proved, bit-exact directed interval enclosure of
/// `(sin(t), cos(t))` for `|t| <= 64.0` using 106-bit quadrant reduction and alternating
/// degree-16/17 Taylor polynomials with directed remainder bounds (`r^19/19!` and `r^18/18!`).
/// Makes zero assumptions about platform `libm` ULP accuracy.
pub fn sin_cos_ivl(t: f64) -> Option<((f64, f64), (f64, f64))> {
    if !(t.is_finite() && t.abs() <= 64.0) {
        return None;
    }
    if t == 0.0 {
        return Some(((0.0, 0.0), (1.0, 1.0)));
    }
    let ivl_mul = |a: (f64, f64), b: (f64, f64)| -> (f64, f64) {
        (
            mul_dn(a.0, b.0)
                .min(mul_dn(a.0, b.1))
                .min(mul_dn(a.1, b.0))
                .min(mul_dn(a.1, b.1)),
            mul_up(a.0, b.0)
                .max(mul_up(a.0, b.1))
                .max(mul_up(a.1, b.0))
                .max(mul_up(a.1, b.1)),
        )
    };
    let ivl_div_pos = |a: (f64, f64), d: f64| -> (f64, f64) { (div_dn(a.0, d), div_up(a.1, d)) };
    let ivl_sub =
        |a: (f64, f64), b: (f64, f64)| -> (f64, f64) { (sub_dn(a.0, b.1), sub_up(a.1, b.0)) };

    let k = (t / PI_HALF_HI).round() as i64;
    let kf = k as f64;
    let (p_hi, p_lo) = two_prod_exact(kf, PI_HALF_HI)?;
    let (q_hi, q_lo) = two_prod_exact(kf, PI_HALF_LO)?;
    let err_k = mul_up(kf.abs(), PI_HALF_REM_ERR);
    let (d0, e0) = two_sum(t, -p_hi);
    let r0 = if e0 == 0.0 {
        (d0, d0)
    } else {
        (add_dn(d0, e0), add_up(d0, e0))
    };
    let r1 = if p_lo == 0.0 {
        r0
    } else {
        (sub_dn(r0.0, p_lo), sub_up(r0.1, p_lo))
    };
    let r2_red = if q_hi == 0.0 {
        r1
    } else {
        (sub_dn(r1.0, q_hi), sub_up(r1.1, q_hi))
    };
    let r3_red = if q_lo == 0.0 {
        r2_red
    } else {
        (sub_dn(r2_red.0, q_lo), sub_up(r2_red.1, q_lo))
    };
    let r = if err_k == 0.0 {
        r3_red
    } else {
        (sub_dn(r3_red.0, err_k), add_up(r3_red.1, err_k))
    };
    let r_abs = r.0.abs().max(r.1.abs());
    if !(r_abs.is_finite() && r_abs <= 0.8) {
        return None;
    }
    let r2 = if r.0 >= 0.0 {
        (mul_dn(r.0, r.0), mul_up(r.1, r.1))
    } else if r.1 <= 0.0 {
        (mul_dn(r.1, r.1), mul_up(r.0, r.0))
    } else {
        (0.0, mul_up(r_abs, r_abs))
    };

    let (c_ivl, s_ivl) = if r_abs <= 1e-3 {
        // Strictly alternating Taylor bounds for |r| <= 1e-3:
        // 1 - r^2/2 <= cos(r) <= 1 - r^2/2 + r^4/24, |sin(r) - r| <= |r|^3/6.
        let r2_hi = r2.1;
        let c_lo = if r2_hi == 0.0 {
            1.0
        } else {
            sub_dn(1.0, div_up(r2_hi, 2.0))
        };
        let c_base_hi = if r2.0 == 0.0 {
            1.0
        } else {
            sub_up(1.0, div_dn(r2.0, 2.0))
        };
        let c_hi = add_up(c_base_hi, div_up(mul_up(r2_hi, r2_hi), 24.0)).min(1.0);
        let s_rem = div_up(mul_up(r2_hi, r_abs), 6.0);
        let s_lo = sub_dn(r.0, s_rem).max(-1.0);
        let s_hi = add_up(r.1, s_rem).min(1.0);
        ((c_lo.max(-1.0), c_hi), (s_lo, s_hi))
    } else {
        // cos(r) = Σ_{m=0}^8 (-1)^m r^{2m}/(2m)! + R_18, |R_18| <= r_abs^18 / 18!
        let mut cos_r = (1.0, 1.0);
        for d in [240.0_f64, 182.0, 132.0, 90.0, 56.0, 30.0, 12.0, 2.0] {
            cos_r = ivl_sub((1.0, 1.0), ivl_mul(ivl_div_pos(r2, d), cos_r));
        }
        // sin(r) = r * Σ_{m=0}^8 (-1)^m r^{2m}/(2m+1)! + R_19, |R_19| <= r_abs^19 / 19!
        let mut sin_r = (1.0, 1.0);
        for d in [272.0_f64, 210.0, 156.0, 110.0, 72.0, 42.0, 20.0, 6.0] {
            sin_r = ivl_sub((1.0, 1.0), ivl_mul(ivl_div_pos(r2, d), sin_r));
        }
        sin_r = ivl_mul(r, sin_r);

        let r2_hi = mul_up(r_abs, r_abs);
        let r4_hi = mul_up(r2_hi, r2_hi);
        let r8_hi = mul_up(r4_hi, r4_hi);
        let r16_hi = mul_up(r8_hi, r8_hi);
        let r18_hi = mul_up(r16_hi, r2_hi);
        let r19_hi = mul_up(r18_hi, r_abs);
        // Both 18! and 19! are bit-exact in IEEE-754 `f64` (divisible by 2^16).
        let rem_cos = div_up(r18_hi, 6_402_373_705_728_000.0);
        let rem_sin = div_up(r19_hi, 121_645_100_408_832_000.0);
        (
            (
                sub_dn(cos_r.0, rem_cos).max(-1.0),
                add_up(cos_r.1, rem_cos).min(1.0),
            ),
            (
                sub_dn(sin_r.0, rem_sin).max(-1.0),
                add_up(sin_r.1, rem_sin).min(1.0),
            ),
        )
    };
    let neg = |a: (f64, f64)| (-a.1, -a.0);
    let out = match k.rem_euclid(4) {
        0 => (s_ivl, c_ivl),
        1 => (c_ivl, neg(s_ivl)),
        2 => (neg(s_ivl), neg(c_ivl)),
        _ => (neg(c_ivl), s_ivl),
    };
    (out.0 .0.is_finite() && out.0 .1.is_finite() && out.1 .0.is_finite() && out.1 .1.is_finite())
        .then_some(out)
}

/// Closed, finite lower and upper bounds on a scalar.
pub type Interval = (f64, f64);

/// Plane/ellipse event result on the lifted angle line, modulo 2π.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PlaneEvents {
    /// There is no event for any coefficient triple in the input intervals.
    None,
    /// Exactly two simple roots, one in each disjoint interval modulo 2π.
    /// Brackets need not lie in the canonical [0, 2π) interval.
    Two([Interval; 2]),
}

fn abs_upper((lo, hi): Interval) -> f64 {
    lo.abs().max(hi.abs())
}

fn abs_lower((lo, hi): Interval) -> f64 {
    lo.max(-hi).max(0.0)
}

fn mul(a: Interval, b: Interval) -> Interval {
    (
        mul_dn(a.0, b.0)
            .min(mul_dn(a.0, b.1))
            .min(mul_dn(a.1, b.0))
            .min(mul_dn(a.1, b.1)),
        mul_up(a.0, b.0)
            .max(mul_up(a.0, b.1))
            .max(mul_up(a.1, b.0))
            .max(mul_up(a.1, b.1)),
    )
}

fn sign_at(a: Interval, b: Interval, c: Interval, t: f64) -> Option<i8> {
    let (s, co) = sin_cos_ivl(t)?;
    let x = mul(a, co);
    let y = mul(b, s);
    let lo = sub_dn(add_dn(x.0, y.0), c.1);
    let hi = sub_up(add_up(x.1, y.1), c.0);
    Some(if lo > 0.0 {
        1
    } else if hi < 0.0 {
        -1
    } else {
        0
    })
}

/// Enclose the roots of A cos(t) + B sin(t) = C for exact coefficients within
/// the supplied intervals. Returns `None` if the proof is ambiguous (including
/// unresolved tangency or an identically zero carrier). No angle estimates or
/// zero-containing enclosures are used as proof.
///
/// Signed endpoint enclosures certify a root in each of two disjoint brackets
/// by IVT; a nonconstant sinusoid has at most two roots per period. A directed
/// comparison of squared magnitudes proves zero roots when possible.
#[must_use]
pub fn plane_events(a: Interval, b: Interval, c: Interval) -> Option<PlaneEvents> {
    if [a, b, c]
        .iter()
        .any(|&(lo, hi)| !lo.is_finite() || !hi.is_finite() || lo > hi)
    {
        return None;
    }
    let scale = abs_upper(a).max(abs_upper(b)).max(abs_upper(c));
    if scale == 0.0 {
        return None;
    }
    // Divide endpoints directly: 1/scale can overflow for subnormal inputs.
    let norm = |(lo, hi)| (div_dn(lo, scale), div_up(hi, scale));
    let a = norm(a);
    let b = norm(b);
    let c = norm(c);
    let cu = abs_lower(c);
    let aa = abs_upper(a);
    let bb = abs_upper(b);
    if mul_dn(cu, cu) > add_up(mul_up(aa, aa), mul_up(bb, bb)) {
        return Some(PlaneEvents::None);
    }
    let mid = |(lo, hi)| 0.5 * lo + 0.5 * hi;
    let (ac, bc, cc): (f64, f64, f64) = (mid(a), mid(b), mid(c));
    let r = det::hypot(ac, bc);
    if !(r > cc.abs()) {
        return None;
    }
    let phase = det::atan2(bc, ac);
    let offset = det::atan2(((r - cc.abs()) * (r + cc.abs())).sqrt(), cc);
    let mut rad = 32.0 * f64::EPSILON;
    for _ in 0..44 {
        let first = (sub_dn(phase - offset, rad), add_up(phase - offset, rad));
        let second = (sub_dn(phase + offset, rad), add_up(phase + offset, rad));
        if !(first.1 < second.0 && second.1 < add_dn(first.0, TAU_DN)) {
            return None;
        }
        let left_ok = sign_at(a, b, c, first.0)? * sign_at(a, b, c, first.1)? == -1;
        let right_ok = sign_at(a, b, c, second.0)? * sign_at(a, b, c, second.1)? == -1;
        if left_ok && right_ok {
            return Some(PlaneEvents::Two([first, second]));
        }
        rad *= 2.0;
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn uncertain_amplitude_must_not_be_treated_as_zero() {
        // A true coefficient A=2^-110 in this interval and C=A/2 would
        // give roots ±π/3. Nonzero C with an uncertain amplitude cannot
        // authorize a root-free result.
        let e = det::powi(2.0, -110);
        assert_eq!(
            plane_events((-8.0 * e, 10.0 * e), (0.0, 0.0), (e / 2.0, e / 2.0)),
            None
        );
        let Some(PlaneEvents::Two([left, right])) =
            plane_events((e, e), (0.0, 0.0), (e / 2.0, e / 2.0))
        else {
            panic!("two separated roots must be enclosed");
        };
        let t = std::f64::consts::PI / 3.0;
        assert!(left.0 < -t && -t < left.1 && right.0 < t && t < right.1);
    }

    #[test]
    fn subnormal_scale_does_not_overflow_its_reciprocal() {
        let s = f64::from_bits(1);
        assert_eq!(
            plane_events((0.0, 0.0), (0.0, 0.0), (s, s)),
            Some(PlaneEvents::None)
        );
        assert!(matches!(
            plane_events((2.0 * s, 2.0 * s), (0.0, 0.0), (s, s)),
            Some(PlaneEvents::Two(_))
        ));
    }

    #[test]
    fn nominal_ellipse_events_do_not_certify_a_nearby_ellipse() {
        let r = 1.0 + det::powi(2.0, -40);
        let c = 5.0 + det::powi(2.0, -39);
        // A dyadic threshold strictly between the two support values.
        assert!(5.0 < c && c < 5.0 * r);
        assert_eq!(
            plane_events((3.0, 3.0), (4.0, 4.0), (c, c)),
            Some(PlaneEvents::None)
        );
        assert!(matches!(
            plane_events((3.0 * r, 3.0 * r), (4.0 * r, 4.0 * r), (c, c)),
            Some(PlaneEvents::Two(_))
        ));
        // Even a full 4096-sample nominal placement pass cannot discover
        // the nearby actual ellipse's excluded cap, which lies between nodes.
        for i in 0..4096 {
            let t = TAU_DN * f64::from(i) / 4096.0;
            let e = (r, r);
            assert_eq!(
                sign_at(mul((3.0, 3.0), e), mul((4.0, 4.0), e), (c, c), t),
                Some(-1)
            );
        }
    }

    #[test]
    fn grazing_micro_arc_has_two_roots_not_one() {
        let c = 1.0 - det::powi(2.0, -50);
        assert!(matches!(
            plane_events((1.0, 1.0), (0.0, 0.0), (c, c)),
            Some(PlaneEvents::Two(_))
        ));
    }
}
