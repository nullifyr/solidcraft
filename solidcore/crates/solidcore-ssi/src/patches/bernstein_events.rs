//! Outward enclosures of possible simple roots of a Bernstein polynomial.

use super::piece::{add_dn, add_up, mul_dn, mul_up, sub_dn, sub_up};

type Interval = (f64, f64);

const MAX_DEPTH: usize = 52;
const BUDGET: usize = 20_000;

/// Contains at most one root of any consistent polynomial. If both
/// bracket endpoints have strictly opposite signs, a root is guaranteed.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RootBracket {
    /// Lower bound on the possible root.
    pub lo: f64,
    /// Upper bound on the possible root.
    pub hi: f64,
    /// Proved existence, not just localization of a possible root.
    pub exists: bool,
}

fn sign((lo, hi): Interval) -> i8 {
    if lo > 0.0 {
        1
    } else if hi < 0.0 {
        -1
    } else {
        0
    }
}

fn derivative_sign(b: &[Interval]) -> i8 {
    let strict = |p: &[Interval], sense| {
        p.windows(2).all(|w| {
            let [a, z] = w else { return false };
            sign((sub_dn(z.0, a.1), sub_up(z.1, a.0))) == sense
        })
    };
    if strict(b, 1) {
        1
    } else if strict(b, -1) {
        -1
    } else {
        0
    }
}

fn halve(b: &[Interval]) -> Option<(Vec<Interval>, Vec<Interval>)> {
    let mut work = b.to_vec();
    let mut l = Vec::with_capacity(work.len());
    let mut r = Vec::with_capacity(work.len());
    while !work.is_empty() {
        l.push(*work.first()?);
        r.push(*work.last()?);
        let n = work.len().saturating_sub(1);
        for i in 0..n {
            let a = *work.get(i)?;
            let z = *work.get(i + 1)?;
            let h = if a.0 == a.1 && a == z {
                // An identical exact constant is unchanged, even if it is subnormal.
                a
            } else {
                (
                    add_dn(mul_dn(0.5, a.0), mul_dn(0.5, z.0)),
                    add_up(mul_up(0.5, a.1), mul_up(0.5, z.1)),
                )
            };
            if !h.0.is_finite() || !h.1.is_finite() || h.0 > h.1 {
                return None;
            }
            *work.get_mut(i)? = h;
        }
        work.pop();
    }
    r.reverse();
    Some((l, r))
}

/// Isolate all possible simple roots of the polynomial with the given
/// Bernstein coefficient intervals on [0,1]. This API requires
/// **coefficient** enclosures, not merely a function-value error bound.
/// It may return brackets that contain no root; consumers may not treat
/// those as existence witnesses. An empty successful result proves no roots.
///
/// Both subdivision and derivative tests use outward arithmetic on the
/// uncertainties. Unresolved multiplicities or exhausted budgets return
/// `None`. Adjacent boxes may be consolidated only under a common
/// strict derivative sign, rather than by approximate root proximity.
#[must_use]
pub fn isolate_possible_roots(c: &[Interval], max_width: f64) -> Option<Vec<RootBracket>> {
    if c.is_empty()
        || c.iter()
            .any(|&(lo, hi)| !lo.is_finite() || !hi.is_finite() || lo > hi)
        || !(0.0..=1.0).contains(&max_width)
        || max_width == 0.0
    {
        return None;
    }
    let mut stack = vec![(c.to_vec(), 0.0, 1.0, 0)];
    let mut examined = 0;
    let mut found: Vec<(RootBracket, i8, i8, i8)> = Vec::new();
    while let Some((b, lo, hi, depth)) = stack.pop() {
        if examined >= BUDGET {
            return None;
        }
        examined += 1;
        if [1, -1].iter().any(|&s| b.iter().all(|&x| sign(x) == s)) {
            continue;
        }
        if b.len() == 1 || b.iter().all(|&x| x == (0.0, 0.0)) {
            return None;
        }
        if sub_up(hi, lo) <= 0.5 * max_width {
            let sense = derivative_sign(&b);
            if sense != 0 {
                let left = sign(*b.first()?);
                let right = sign(*b.last()?);
                if let Some((last, last_sense, start, end)) = found.last_mut() {
                    if last.hi == lo {
                        if *last_sense != sense || sub_up(hi, last.lo) > max_width {
                            return None;
                        }
                        last.hi = hi;
                        *end = right;
                        last.exists = *start * *end == -1;
                        continue;
                    }
                }
                found.push((
                    RootBracket {
                        lo,
                        hi,
                        exists: left * right == -1,
                    },
                    sense,
                    left,
                    right,
                ));
                continue;
            }
        }
        if depth >= MAX_DEPTH {
            return None;
        }
        // Parameters are dyadic split points, exact through depth 52.
        let mid = 0.5 * (lo + hi);
        let (l, r) = halve(&b)?;
        stack.push((r, mid, hi, depth + 1));
        stack.push((l, lo, mid, depth + 1));
    }
    Some(found.into_iter().map(|(b, _, _, _)| b).collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dyadic_split_root_is_preserved_once() {
        let out = isolate_possible_roots(&[(-1.0, -1.0), (1.0, 1.0)], 1e-9).unwrap();
        assert_eq!(out.len(), 1);
        assert!(out[0].exists && out[0].lo <= 0.5 && 0.5 <= out[0].hi);
    }

    #[test]
    fn endpoint_box_is_not_an_existence_witness() {
        let out = isolate_possible_roots(&[(-1e-12, 1e-12), (1.0, 1.0)], 1e-9).unwrap();
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].lo, 0.0);
        assert!(!out[0].exists);
    }

    #[test]
    fn subnormal_rounding_cannot_prune_negative_dip() {
        let m = f64::from_bits(1);
        let c = [11.0, 14.0, -5.0, 23.0, -28.0, 22.0].map(|x| (x * m, x * m));
        // The exact degree-five value at 3/4 is -13*m/1024, while
        // both endpoint coefficients are positive. Refusal is safe;
        // proving an empty root set would be false.
        assert!(!isolate_possible_roots(&c, 1e-9).is_some_and(|r| r.is_empty()));
    }

    #[test]
    fn double_root_refuses_instead_of_collapsing_the_cluster() {
        assert!(isolate_possible_roots(&[(1.0, 1.0), (-1.0, -1.0), (1.0, 1.0)], 1e-9).is_none());
    }
}
