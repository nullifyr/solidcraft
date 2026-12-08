//! Conservative assembly of an event partition on a certified sweep.
//!
//! The caller must supply a complete set of event brackets on the actual
//! intersection branch and certified gap labels. This module proves neither
//! of those geometric hypotheses.

use super::piece::{add_dn, add_up, mul_dn, mul_up, next_up_1ulp, sub_dn, sub_up};

/// Enclose an event with a nonnegative certified radius, in unit sweep space.
#[must_use]
pub fn bounded_event_at(center: f64, radius: f64) -> Option<[f64; 2]> {
    if !(0.0..=1.0).contains(&center) || !radius.is_finite() || radius < 0.0 {
        return None;
    }
    Some([
        sub_dn(center, radius).max(0.0),
        add_up(center, radius).min(1.0),
    ])
}

fn project([x0, x1]: [f64; 2], t: f64) -> [f64; 2] {
    if t == 0.0 {
        return [x0, x0];
    }
    if t == 1.0 {
        return [x1, x1];
    }
    let u0 = sub_dn(1.0, t);
    let u1 = sub_up(1.0, t);
    let a = if x0 >= 0.0 {
        [mul_dn(x0, u0), mul_up(x0, u1)]
    } else {
        [mul_dn(x0, u1), mul_up(x0, u0)]
    };
    [
        add_dn(a[0], mul_dn(t, x1)).max(x0),
        add_up(a[1], mul_up(t, x1)).min(x1),
    ]
}

/// Choose a representable sweep coordinate strictly between adjacent event
/// brackets, projected outward from unit parameter space into [x0,x1].
/// Returns no probe when rounding removes the true open gap.
#[must_use]
pub fn open_gap_probe(span: [f64; 2], left: [f64; 2], right: [f64; 2]) -> Option<f64> {
    if !(span[0].is_finite()
        && span[1].is_finite()
        && span[0] < span[1]
        && 0.0 <= left[0]
        && left[0] <= left[1]
        && left[1] < right[0]
        && right[0] <= right[1]
        && right[1] <= 1.0)
    {
        return None;
    }
    let lo = project(span, left[1])[1];
    let hi = project(span, right[0])[0];
    let guess = 0.5 * lo + 0.5 * hi;
    let probe = if lo < guess && guess < hi {
        guess
    } else {
        next_up_1ulp(lo)
    };
    (lo < probe && probe < hi).then_some(probe)
}

/// An independently certified gap label, not a numerical classification.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GapLabel {
    /// True intersection lies within the target trim.
    ExactInside,
    /// An intentional tolerance contact; never an exact crossing certificate.
    ToleranceContact,
    /// No eligible intersection in the gap.
    Outside,
    /// Classification has not been proved.
    Unresolved,
}

/// Independent event-cluster decision between adjacent gap labels.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Join {
    /// There is proved continuation across the intervening cluster.
    Continuous,
    /// This cluster ends the run; do not bridge it by proximity.
    Split,
    /// The transition count or ownership remains ambiguous.
    Unresolved,
}

/// A run of gap indices with one consistent contact provenance.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Run {
    /// Half-open run of adjacent gap indices.
    pub gaps: std::ops::Range<usize>,
    /// Either exact inside or intentional tolerance contact.
    pub kind: GapLabel,
}

/// Combine adjacent accepted gaps by their exact index and provenance.
/// Refuses any unresolved gap rather than omitting it and emitting partial
/// topology. The caller is responsible for the completeness of its partition,
/// transition decisions inside brackets, and endpoint placement.
#[must_use]
pub fn collect_runs(labels: &[GapLabel], joins: &[Join]) -> Option<Vec<Run>> {
    if joins.len() != labels.len().saturating_sub(1) || joins.contains(&Join::Unresolved) {
        return None;
    }
    let mut runs: Vec<Run> = Vec::new();
    for (i, &kind) in labels.iter().enumerate() {
        match kind {
            GapLabel::Outside => continue,
            GapLabel::Unresolved => return None,
            GapLabel::ExactInside | GapLabel::ToleranceContact => {}
        }
        if let Some(last) = runs.last_mut() {
            if last.kind == kind
                && last.gaps.end == i
                && i.checked_sub(1).and_then(|j| joins.get(j)) == Some(&Join::Continuous)
            {
                last.gaps.end = i + 1;
                continue;
            }
        }
        runs.push(Run {
            gaps: i..i + 1,
            kind,
        });
    }
    Some(runs)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn small_positive_event_radius_cannot_round_to_an_exact_point() {
        let [lo, hi] = bounded_event_at(0.5, solidcore::math::det::powi(2.0, -56)).unwrap();
        assert!(lo < 0.5 && hi > 0.5);
    }

    #[test]
    fn adjacent_physical_floats_have_no_interior_probe() {
        assert_eq!(
            open_gap_probe([0.5, next_up_1ulp(0.5)], [0.0, 0.0], [1.0, 1.0]),
            None
        );
        let right = next_up_1ulp(next_up_1ulp(0.5));
        assert_eq!(
            open_gap_probe([0.5, right], [0.0, 0.0], [1.0, 1.0]),
            Some(next_up_1ulp(0.5))
        );
    }

    #[test]
    fn runs_preserve_exact_and_tolerance_provenance() {
        let list = [
            GapLabel::ExactInside,
            GapLabel::ToleranceContact,
            GapLabel::ToleranceContact,
            GapLabel::Outside,
            GapLabel::ExactInside,
        ];
        let runs = collect_runs(
            &list,
            &[Join::Split, Join::Continuous, Join::Split, Join::Split],
        )
        .unwrap();
        assert_eq!(
            runs.iter().map(|r| r.gaps.clone()).collect::<Vec<_>>(),
            [0..1, 1..3, 4..5]
        );
        assert_eq!(runs[1].kind, GapLabel::ToleranceContact);
        assert!(collect_runs(
            &[GapLabel::ExactInside, GapLabel::Unresolved],
            &[Join::Split]
        )
        .is_none());
        let same = [GapLabel::ExactInside, GapLabel::ExactInside];
        assert!(collect_runs(&same, &[Join::Unresolved]).is_none());
        assert_eq!(collect_runs(&same, &[Join::Split]).unwrap().len(), 2);
    }
}
