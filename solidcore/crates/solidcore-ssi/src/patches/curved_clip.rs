//! Certified exact curved-branch clipping over a single proved transverse SSI branch.
//!
//! Given two authoritative rational B-spline/Bézier surfaces (`Side`, constructed via
//! exact homogeneous ingress or outward homogeneous error enclosures) and rectangular
//! face trims `T_A ⊆ D_A`, `T_B ⊆ D_B`, this module certifies:
//!
//! 1. **Actual SSI incidence, transversality, continuity, and single-branch ownership**
//!    over a monotone chart parameter `t ∈ [t_start, t_end]` via an adaptive 3×3
//!    parametric Krawczyk continuation tube on `G(y; t) = P_A - P_B = 0`, checking
//!    uniform contraction `||I - C [J_y]||_r < 1/2`, strict regularity and transversality
//!    `0 ∉ [N_A] × [N_B]`, and consecutive-segment branch gluing by uniqueness overlap.
//! 2. **Exhaustive trim-event brackets along the proved branch** by solving the actual
//!    3×3 boundary-curve × other-patch intersection system `E_A(τ) - P_B(u, v) = 0`
//!    (and reverse) inside each active tube box via positive-weight outward `HIvl`
//!    Bernstein hull/slab exclusion, MVT normal exclusion, 3×3 Krawczyk contraction,
//!    and uniqueness-box subtraction. Simple transverse trim crossings follow from
//!    `dw/dt = (-1)^(m+1) det(J_H) / det(J_y) != 0`; tangencies, double roots,
//!    coincident boundary segments, and budget exhaustion fail closed.
//! 3. **Exact open-gap classification and run assembly** via directed physical probes
//!    (`sweep_events::open_gap_probe`), point-slice and wall-centered 3×3 Krawczyk
//!    displacement sign certificates (resolving excursions below 1 ULP of a nonzero trim
//!    coordinate), cross-checked against adjacent wall crossing signs, and assembled
//!    with `sweep_events::collect_runs`.
//!
//! **Explicit scope limit:** Local uniqueness inside the continuation tube certifies
//! ONE continuous transverse branch (`BranchScope::SingleCertifiedBranchOnly`). It does
//! NOT claim that no other SSI component exists outside the tube. Nominal conics or
//! approximate curves may only seed initial numerical guesses and never certify
//! incidence, event completeness, or trim membership.

use std::collections::VecDeque;

use solidcore::geom::expansion::{self, two_product as two_prod_exact, two_sum as two_sum_exact};
use solidcore::geom::krawczyk::contraction_matrix;

use super::invert::Side;
use super::piece::{
    add_dn, add_up, cross, div_dn, div_up, dot, mul_dn, mul_up, next_dn_1ulp, next_up_1ulp, norm,
    scale, sub, sub_dn, sub_up, Bounds3, HIvl, Piece, V3,
};
use super::sweep_events::{collect_runs, open_gap_probe, GapLabel, Join};

/// Outward-rounded closed real interval `(lo, hi)`.
type Ivl = (f64, f64);
/// Three-dimensional closed real box.
type Box3 = [Ivl; 3];
/// Two-dimensional parameter rectangle `(u0, u1, v0, v1)`.
type Rect2 = (f64, f64, f64, f64);

/// Maximum outer-boundary collar extrapolation fraction of the boundary Bézier piece,
/// used only to contract Krawczyk boxes right at a non-closed domain edge. Every
/// emitted `ExactInside` gap is still proved strictly inside `T_A × T_B ⊆ D_A × D_B`.
const COLLAR_FRAC: f64 = 0.05;
/// Maximum number of continuation tube segments over `span`.
const MAX_TUBE_SEGMENTS: usize = 4_096;
/// Maximum subdivision depth in the 3×3 boundary-curve × other-patch solver
/// (total splits across all 3 coordinates; 156 allows 52 dyadic levels per axis).
const MAX_EVENT_DEPTH: usize = 156;
/// Maximum box visits per trim wall per tube segment before failing closed.
const MAX_EVENT_VISITS: usize = 4_096;
/// Maximum Newton iterations when proposing candidate roots (never trusted without Krawczyk).
const MAX_NEWTON_ITERS: usize = 16;
/// Maximum Krawczyk epsilon-inflation steps.
const MAX_KRAWCZYK_INFLATIONS: usize = 10;
/// Maximum uniqueness-box doubling steps around a certified simple root.
const MAX_UNIQ_EXPANSIONS: usize = 32;

/// Axis-aligned face trim rectangle `[u_min, u_max] × [v_min, v_max]` inside a patch's domain.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TrimRect {
    /// Minimum `u` trim bound.
    pub u_min: f64,
    /// Maximum `u` trim bound.
    pub u_max: f64,
    /// Minimum `v` trim bound.
    pub v_min: f64,
    /// Maximum `v` trim bound.
    pub v_max: f64,
}

impl TrimRect {
    /// Construct a trim rectangle covering a patch's full knot domain `[u0, u1, v0, v1]`.
    #[must_use]
    pub const fn from_domain(d: [f64; 4]) -> Self {
        Self {
            u_min: d[0],
            u_max: d[1],
            v_min: d[2],
            v_max: d[3],
        }
    }

    /// Construct a trim rectangle with explicit `[u_min, u_max, v_min, v_max]` bounds.
    #[must_use]
    pub const fn new(u_min: f64, u_max: f64, v_min: f64, v_max: f64) -> Self {
        Self {
            u_min,
            u_max,
            v_min,
            v_max,
        }
    }
}

/// Which surface parameter serves as the monotone chart coordinate `t` of the certified branch.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SweepAxis {
    /// Patch A's `u` parameter.
    SurfaceAU,
    /// Patch A's `v` parameter.
    SurfaceAV,
    /// Patch B's `u` parameter.
    SurfaceBU,
    /// Patch B's `v` parameter.
    SurfaceBV,
}

impl SweepAxis {
    const fn index(self) -> usize {
        match self {
            Self::SurfaceAU => 0,
            Self::SurfaceAV => 1,
            Self::SurfaceBU => 2,
            Self::SurfaceBV => 3,
        }
    }

    const fn other_indices(self) -> [usize; 3] {
        match self {
            Self::SurfaceAU => [1, 2, 3],
            Self::SurfaceAV => [0, 2, 3],
            Self::SurfaceBU => [0, 1, 3],
            Self::SurfaceBV => [0, 1, 2],
        }
    }
}

/// Unverified numerical seed proposing one curved SSI branch to certify.
///
/// Seeds (including points from a nominal conic/ellipse) propose initial numerical
/// guesses only; they never establish SSI incidence, event completeness, or trim signs.
#[derive(Clone, Debug)]
pub struct BranchSeed {
    /// Monotone sweep chart coordinate `t`.
    pub axis: SweepAxis,
    /// Sweep interval `[t_start, t_end]` in the chosen chart coordinate.
    pub span: [f64; 2],
    /// Initial approximate 4-parameter point `[u_a, v_a, u_b, v_b]` at `t = span[0]`.
    pub start_uv: [f64; 4],
    /// Optional 3D branch-ownership anchor `(anchor_3d, branch_tol)` at `t = span[0]`:
    /// verifies the entire contracted 3D box `P_A(uv*(span[0]))` lies within `branch_tol`
    /// (`L∞`) of `anchor_3d`.
    pub start_anchor: Option<(V3, f64)>,
    /// Optional nominal curve hints `(u_a, v_a, u_b, v_b)` used only as Newton initializers
    /// when advancing the continuation predictor.
    pub nominal_hints: Vec<[f64; 4]>,
}

/// Explicit statement of the branch-completeness scope proved by [`CertifiedBranchClip`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BranchScope {
    /// Certifies incidence, transversality, continuity, single-branch ownership,
    /// exhaustive trim events, and full in/out gap signs along THIS single proved
    /// transverse branch over `span`. Does NOT prove that no separate SSI component
    /// exists outside the certified continuation tube.
    SingleCertifiedBranchOnly,
}

/// Which face trim wall produced a certified event bracket.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum TrimWall {
    /// `u_A = trim_a.u_min`
    SurfaceAUMin,
    /// `u_A = trim_a.u_max`
    SurfaceAUMax,
    /// `v_A = trim_a.v_min`
    SurfaceAVMin,
    /// `v_A = trim_a.v_max`
    SurfaceAVMax,
    /// `u_B = trim_b.u_min`
    SurfaceBUMin,
    /// `u_B = trim_b.u_max`
    SurfaceBUMax,
    /// `v_B = trim_b.v_min`
    SurfaceBVMin,
    /// `v_B = trim_b.v_max`
    SurfaceBVMax,
}

impl TrimWall {
    const ALL: [Self; 8] = [
        Self::SurfaceAUMin,
        Self::SurfaceAUMax,
        Self::SurfaceAVMin,
        Self::SurfaceAVMax,
        Self::SurfaceBUMin,
        Self::SurfaceBUMax,
        Self::SurfaceBVMin,
        Self::SurfaceBVMax,
    ];

    const fn coord_index(self) -> usize {
        match self {
            Self::SurfaceAUMin | Self::SurfaceAUMax => 0,
            Self::SurfaceAVMin | Self::SurfaceAVMax => 1,
            Self::SurfaceBUMin | Self::SurfaceBUMax => 2,
            Self::SurfaceBVMin | Self::SurfaceBVMax => 3,
        }
    }

    const fn is_max(self) -> bool {
        matches!(
            self,
            Self::SurfaceAUMax | Self::SurfaceAVMax | Self::SurfaceBUMax | Self::SurfaceBVMax
        )
    }

    const fn surface_and_axis(self) -> (usize, usize) {
        match self {
            Self::SurfaceAUMin | Self::SurfaceAUMax => (0, 0),
            Self::SurfaceAVMin | Self::SurfaceAVMax => (0, 1),
            Self::SurfaceBUMin | Self::SurfaceBUMax => (1, 0),
            Self::SurfaceBVMin | Self::SurfaceBVMax => (1, 1),
        }
    }

    const fn value(self, trims: &[TrimRect; 2]) -> f64 {
        match self {
            Self::SurfaceAUMin => trims[0].u_min,
            Self::SurfaceAUMax => trims[0].u_max,
            Self::SurfaceAVMin => trims[0].v_min,
            Self::SurfaceAVMax => trims[0].v_max,
            Self::SurfaceBUMin => trims[1].u_min,
            Self::SurfaceBUMax => trims[1].u_max,
            Self::SurfaceBVMin => trims[1].v_min,
            Self::SurfaceBVMax => trims[1].v_max,
        }
    }

    /// Sign of `(coord - wall_val)` required for strict interior membership (`+1` for min wall, `-1` for max wall).
    const fn inside_sign(self) -> i8 {
        if self.is_max() {
            -1
        } else {
            1
        }
    }
}

/// A certified simple transverse crossing of one trim wall along the proved branch.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CertifiedTrimEvent {
    /// Which trim boundary wall was crossed.
    pub wall: TrimWall,
    /// Outward-enclosed parameter bracket `[t_lo, t_hi]` in physical sweep space,
    /// clamped to `span`, enclosing the unique simple root in its uniqueness box.
    pub t_bracket: [f64; 2],
    /// Unclamped outward-enclosed 4-parameter box containing the exact event.
    pub uv_box: [Ivl; 4],
    /// Certified sign of `d(wall_coord)/dt` at the crossing (`+1` increasing, `-1` decreasing).
    pub crossing_sign: i8,
}

/// A certified open gap strictly between adjacent event brackets (or sweep endpoints).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CertifiedGap {
    /// Physical sweep parameter bounds `[t_lo, t_hi]` of the open gap `(t_lo, t_hi)`.
    pub t_bounds: [f64; 2],
    /// Representable physical sweep probe strictly inside `(t_lo, t_hi)`.
    pub probe_t: f64,
    /// Certified membership label (`ExactInside` or `Outside`).
    pub label: GapLabel,
    /// Certified 4-parameter enclosure of the unique branch point `γ(probe_t)`.
    pub probe_uv_box: [Ivl; 4],
}

/// A retained clipped sub-branch proved strictly inside `T_A × T_B`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ClippedBranchRun {
    /// Half-open index range `(start, end)` into [`CertifiedBranchClip::gaps`].
    pub gap_indices: (usize, usize),
    /// Outward-enclosed start parameter bracket `[t_lo, t_hi]` in physical sweep space.
    pub start_t_bracket: [f64; 2],
    /// Outward-enclosed end parameter bracket `[t_lo, t_hi]` in physical sweep space.
    pub end_t_bracket: [f64; 2],
    /// Contact provenance (`GapLabel::ExactInside`; never coalesced with `ToleranceContact`).
    pub kind: GapLabel,
}

/// Summary statistics from a certified curved-branch clip run.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct ClipStats {
    /// Number of proved parametric Krawczyk continuation tube segments covering `span`.
    pub tube_segments: usize,
    /// Number of 3×3 boundary-curve × other-patch boxes visited across all active walls.
    pub event_boxes_visited: usize,
    /// Number of tube-segment wall pairs pruned immediately by the tube's own outer box.
    pub walls_pruned_by_tube: usize,
}

/// Certified clip of one proved transverse curved SSI branch against `[TrimRect; 2]`.
#[derive(Clone, Debug, PartialEq)]
pub struct CertifiedBranchClip {
    /// Explicit scope statement (`SingleCertifiedBranchOnly`).
    pub scope: BranchScope,
    /// Monotone sweep chart coordinate `t`.
    pub axis: SweepAxis,
    /// Physical sweep interval `[t_start, t_end]`.
    pub span: [f64; 2],
    /// Exhaustive sorted, strictly disjoint simple trim-event brackets along the branch.
    pub events: Vec<CertifiedTrimEvent>,
    /// All nonempty open gaps strictly between adjacent events (and sweep endpoints),
    /// each with a certified `ExactInside` or `Outside` label.
    pub gaps: Vec<CertifiedGap>,
    /// Retained clipped sub-branch runs assembled via `sweep_events::collect_runs`.
    pub runs: Vec<ClippedBranchRun>,
    /// Measured proof counts.
    pub stats: ClipStats,
}

/// Typed fail-closed refusal reasons when exact curved-branch clipping cannot be certified.
#[derive(Clone, Debug, PartialEq)]
pub enum ClipRefusal {
    /// Invalid domain, trim rectangle, non-finite inputs, or uncertified periodic seam slit.
    InvalidInput(&'static str),
    /// Could not establish actual SSI incidence or branch ownership at the seed.
    SeedNotCertified(&'static str),
    /// Parametric Krawczyk continuation failed (non-transverse contact, turning point,
    /// surface tangency, non-exact interior knot, or segment budget exhausted).
    TubeContinuationFailed {
        /// Sweep parameter interval where continuation failed.
        t_interval: [f64; 2],
        /// Human-readable reason.
        reason: &'static str,
    },
    /// Consecutive continuation tube segments could not be proved to share one SSI branch.
    BranchContinuityUnproved {
        /// Shared sweep parameter boundary between segments.
        at_t: f64,
    },
    /// Boundary-curve × other-patch intersection left an unresolved box (tangency to a trim
    /// wall, double root, boundary coincidence, or subdivision budget exhaustion).
    UnresolvedTrimEvent {
        /// Trim wall being solved.
        wall: TrimWall,
        /// Sweep parameter interval of the unresolved region.
        t_interval: [f64; 2],
        /// Human-readable reason.
        reason: &'static str,
    },
    /// Two trim-event brackets overlapped, touched, or left no representable open gap probe.
    OverlappingOrClusteredEvents {
        /// Sweep parameter interval spanning the cluster.
        t_interval: [f64; 2],
    },
    /// Open gap sign could not be certified as strictly `ExactInside` or `Outside`.
    UnresolvedGapSign {
        /// Physical sweep bounds of the open gap.
        t_bounds: [f64; 2],
        /// Human-readable reason.
        reason: &'static str,
    },
    /// Final partition assembly or cross-check refused an inconsistent or unresolved join.
    PartitionAssemblyRefused(&'static str),
}

/// One certified parametric Krawczyk tube segment over `t ∈ t_interval`.
#[derive(Clone, Debug)]
struct TubeSegment {
    t_interval: [f64; 2],
    t_mid: f64,
    y_mid: [f64; 3],
    y_dot: [f64; 3],
    rad: [f64; 3],
    outer_box: Box3,
    c_inv: [[f64; 3]; 3],
    det_jy_sign: i8,
}

impl TubeSegment {
    fn section_at(&self, t: f64) -> Box3 {
        let dt = (sub_dn(t, self.t_mid), sub_up(t, self.t_mid));
        let mut out = [(0.0, 0.0); 3];
        for (slot, ((&ym, &yd), &r)) in out
            .iter_mut()
            .zip(self.y_mid.iter().zip(&self.y_dot).zip(&self.rad))
        {
            let shift = ivl_scale(yd, dt);
            let center = ivl_add((ym, ym), shift);
            *slot = (sub_dn(center.0, r), add_up(center.1, r));
        }
        out
    }

    fn predict(&self, t: f64) -> [f64; 3] {
        let dt = t - self.t_mid;
        [
            self.y_mid[0] + self.y_dot[0] * dt,
            self.y_mid[1] + self.y_dot[1] * dt,
            self.y_mid[2] + self.y_dot[2] * dt,
        ]
    }
}

/// Internal certified 3D root of a boundary-curve × other-patch equation `H(q) = 0`.
#[derive(Clone, Copy, Debug)]
struct Certified3DRoot {
    /// Tight existence+uniqueness box `K_cert` in `(t, other_1, other_2)`.
    root_box: Box3,
    /// Larger uniqueness box `U_cert ⊇ K_cert` in which no second root exists.
    uniq_box: Box3,
    /// Certified sign of `d(wall_coord)/dt` across the simple root.
    crossing_sign: i8,
}

/// Certify and clip one curved transverse SSI branch of `sides = [A, B]` against face trim
/// rectangles `trims = [T_A, T_B]` over `seed.span` along `seed.axis`.
///
/// Fails closed with a typed [`ClipRefusal`] whenever incidence, transversality, branch
/// continuity, exhaustive trim-event coverage, or gap signs cannot be mathematically proved.
pub fn clip_curved_branch(
    sides: &[Side; 2],
    trims: &[TrimRect; 2],
    seed: &BranchSeed,
) -> Result<CertifiedBranchClip, ClipRefusal> {
    validate_inputs(sides, trims, seed)?;

    let mut stats = ClipStats::default();
    let tube = certify_tube(sides, seed)?;
    stats.tube_segments = tube.len();
    verify_no_periodic_partial_trim_wrap(sides, trims, seed.axis, &tube)?;

    let active_walls = active_trim_walls(sides, trims);
    let mut events = Vec::new();
    let sweep_idx = seed.axis.index();

    // 1. Exact sweep-coordinate trim walls strictly inside `(span[0], span[1])`.
    for &wall in &active_walls {
        if wall.coord_index() != sweep_idx {
            continue;
        }
        let wv = wall.value(trims);
        if wv > seed.span[0] && wv < seed.span[1] {
            let seg = find_segment_containing(&tube, wv).ok_or(
                ClipRefusal::PartitionAssemblyRefused("missing tube segment for sweep wall"),
            )?;
            let uv_box = certify_point_slice_uv(sides, seed.axis, seg, wv).ok_or(
                ClipRefusal::UnresolvedTrimEvent {
                    wall,
                    t_interval: [wv, wv],
                    reason: "could not certify branch point at sweep-axis trim wall",
                },
            )?;
            events.push(CertifiedTrimEvent {
                wall,
                t_bracket: [wv, wv],
                uv_box,
                crossing_sign: 1,
            });
        }
    }

    // 2. Non-sweep trim walls: solve actual 3×3 boundary-curve × other-patch systems
    //    `E_wall(τ) - P_other(u, v) = 0` over every tube segment whose outer box meets the wall.
    for &wall in &active_walls {
        if wall.coord_index() == sweep_idx {
            continue;
        }
        let wall_events = collect_non_sweep_wall_events(
            sides, trims, seed.axis, seed.span, &tube, wall, &mut stats,
        )?;
        events.extend(wall_events);
    }

    // 3. Sort all events deterministically by `(t_lo, t_hi, wall)` and verify strict
    //    disjointness (no overlapping or touching event clusters).
    events.sort_by(|a, b| {
        a.t_bracket[0]
            .total_cmp(&b.t_bracket[0])
            .then_with(|| a.t_bracket[1].total_cmp(&b.t_bracket[1]))
            .then_with(|| a.wall.cmp(&b.wall))
    });
    for pair in events.windows(2) {
        if let [left, right] = pair {
            if !(left.t_bracket[1] < right.t_bracket[0]) {
                return Err(ClipRefusal::OverlappingOrClusteredEvents {
                    t_interval: [
                        left.t_bracket[0].min(right.t_bracket[0]),
                        left.t_bracket[1].max(right.t_bracket[1]),
                    ],
                });
            }
        }
    }

    // 4. Build all nonempty open gaps strictly between adjacent events (and sweep endpoints),
    //    choosing directed physical probes via `sweep_events::open_gap_probe`, and certify
    //    every trim wall's strict sign at each probe.
    let mut raw_gaps: Vec<([f64; 2], Option<usize>, Option<usize>)> = Vec::new();
    let mut cursor = seed.span[0];
    let mut left_event: Option<usize> = None;
    for (idx, ev) in events.iter().enumerate() {
        if ev.t_bracket[0] > cursor {
            raw_gaps.push(([cursor, ev.t_bracket[0]], left_event, Some(idx)));
        }
        cursor = ev.t_bracket[1];
        left_event = Some(idx);
    }
    if cursor < seed.span[1] {
        raw_gaps.push(([cursor, seed.span[1]], left_event, None));
    }
    if raw_gaps.is_empty() {
        return Err(ClipRefusal::OverlappingOrClusteredEvents {
            t_interval: seed.span,
        });
    }

    let mut gaps = Vec::new();
    let mut gap_wall_signs: Vec<[i8; 8]> = Vec::new();
    for &(bounds, left_ev, right_ev) in &raw_gaps {
        let left_u = physical_to_unit_bracket(seed.span, [seed.span[0], bounds[0]])
            .ok_or(ClipRefusal::OverlappingOrClusteredEvents { t_interval: bounds })?;
        let right_u = physical_to_unit_bracket(seed.span, [bounds[1], seed.span[1]])
            .ok_or(ClipRefusal::OverlappingOrClusteredEvents { t_interval: bounds })?;
        let Some(probe_t) = open_gap_probe(seed.span, left_u, right_u) else {
            return Err(ClipRefusal::OverlappingOrClusteredEvents { t_interval: bounds });
        };
        if !(bounds[0] < probe_t && probe_t < bounds[1]) {
            return Err(ClipRefusal::OverlappingOrClusteredEvents { t_interval: bounds });
        }
        let seg =
            find_segment_containing(&tube, probe_t).ok_or(ClipRefusal::UnresolvedGapSign {
                t_bounds: bounds,
                reason: "gap probe did not fall in a certified tube segment",
            })?;
        let (label, probe_uv_box, signs) =
            certify_gap_at_probe(sides, trims, seed.axis, seg, probe_t, &active_walls, bounds)?;
        gaps.push(CertifiedGap {
            t_bounds: bounds,
            probe_t,
            label,
            probe_uv_box,
        });
        gap_wall_signs.push(signs);

        // Guard against hidden micro-arcs and verify crossing-sign consistency at sweep endpoints.
        if left_ev == Some(0) {
            if let Some(first_ev) = events.first() {
                if first_ev.t_bracket[0] == seed.span[0] {
                    check_start_endpoint_event(
                        first_ev,
                        label,
                        signs,
                        &active_walls,
                        seed.span[0],
                    )?;
                }
            }
        }
        if right_ev == events.len().checked_sub(1) {
            if let Some(last_ev) = events.last() {
                if last_ev.t_bracket[1] == seed.span[1] {
                    check_end_endpoint_event(last_ev, label, signs, &active_walls, seed.span[1])?;
                }
            }
        }
    }

    // 5. Cross-check every interior event between consecutive gaps against its certified
    //    crossing sign and all 7 other wall signs, then assemble runs via `sweep_events::collect_runs`.
    let mut joins = Vec::new();
    for pair_idx in 0..gaps.len().saturating_sub(1) {
        let Some(&(_, _, Some(ev_idx))) = raw_gaps.get(pair_idx) else {
            return Err(ClipRefusal::PartitionAssemblyRefused(
                "missing intervening event between adjacent gaps",
            ));
        };
        let Some(&(_, Some(next_left_idx), _)) = raw_gaps.get(pair_idx + 1) else {
            return Err(ClipRefusal::PartitionAssemblyRefused(
                "missing left event on subsequent gap",
            ));
        };
        if ev_idx != next_left_idx {
            return Err(ClipRefusal::OverlappingOrClusteredEvents {
                t_interval: [
                    gaps.get(pair_idx).map_or(seed.span[0], |g| g.t_bounds[1]),
                    gaps.get(pair_idx + 1)
                        .map_or(seed.span[1], |g| g.t_bounds[0]),
                ],
            });
        }
        let Some(ev) = events.get(ev_idx) else {
            return Err(ClipRefusal::PartitionAssemblyRefused(
                "event index out of bounds",
            ));
        };
        let (Some(s_left), Some(s_right)) = (
            gap_wall_signs.get(pair_idx),
            gap_wall_signs.get(pair_idx + 1),
        ) else {
            return Err(ClipRefusal::PartitionAssemblyRefused(
                "gap sign index out of bounds",
            ));
        };
        for &w in &active_walls {
            let w_idx = wall_index(w);
            let sl = s_left.get(w_idx).copied().unwrap_or(0);
            let sr = s_right.get(w_idx).copied().unwrap_or(0);
            if w == ev.wall {
                if sl != -ev.crossing_sign || sr != ev.crossing_sign {
                    return Err(ClipRefusal::PartitionAssemblyRefused(
                        "certified crossing sign disagreed with adjacent open-gap wall signs",
                    ));
                }
            } else if sl != sr {
                return Err(ClipRefusal::PartitionAssemblyRefused(
                    "another trim wall changed sign across an isolated event bracket",
                ));
            }
        }
        let (Some(gl), Some(gr)) = (gaps.get(pair_idx), gaps.get(pair_idx + 1)) else {
            return Err(ClipRefusal::PartitionAssemblyRefused(
                "gap index out of bounds",
            ));
        };
        if gl.label == GapLabel::ExactInside && gr.label == GapLabel::ExactInside {
            // Impossible across a simple trim-wall crossing of a rectangle; fail closed.
            joins.push(Join::Unresolved);
        } else {
            joins.push(Join::Split);
        }
    }

    let labels: Vec<GapLabel> = gaps.iter().map(|g| g.label).collect();
    let Some(assembled) = collect_runs(&labels, &joins) else {
        return Err(ClipRefusal::PartitionAssemblyRefused(
            "sweep_events::collect_runs refused unresolved gap or join",
        ));
    };

    let mut runs = Vec::new();
    for run in assembled {
        let Some(first_gap_meta) = raw_gaps.get(run.gaps.start) else {
            return Err(ClipRefusal::PartitionAssemblyRefused(
                "run start out of bounds",
            ));
        };
        let Some(last_gap_meta) = raw_gaps.get(run.gaps.end.saturating_sub(1)) else {
            return Err(ClipRefusal::PartitionAssemblyRefused(
                "run end out of bounds",
            ));
        };
        let start_t_bracket = match first_gap_meta.1 {
            Some(ev_idx) => events
                .get(ev_idx)
                .map_or([first_gap_meta.0[0], first_gap_meta.0[0]], |e| e.t_bracket),
            None => [seed.span[0], seed.span[0]],
        };
        let end_t_bracket = match last_gap_meta.2 {
            Some(ev_idx) => events
                .get(ev_idx)
                .map_or([last_gap_meta.0[1], last_gap_meta.0[1]], |e| e.t_bracket),
            None => [seed.span[1], seed.span[1]],
        };
        runs.push(ClippedBranchRun {
            gap_indices: (run.gaps.start, run.gaps.end),
            start_t_bracket,
            end_t_bracket,
            kind: run.kind,
        });
    }

    Ok(CertifiedBranchClip {
        scope: BranchScope::SingleCertifiedBranchOnly,
        axis: seed.axis,
        span: seed.span,
        events,
        gaps,
        runs,
        stats,
    })
}

fn wall_index(w: TrimWall) -> usize {
    match w {
        TrimWall::SurfaceAUMin => 0,
        TrimWall::SurfaceAUMax => 1,
        TrimWall::SurfaceAVMin => 2,
        TrimWall::SurfaceAVMax => 3,
        TrimWall::SurfaceBUMin => 4,
        TrimWall::SurfaceBUMax => 5,
        TrimWall::SurfaceBVMin => 6,
        TrimWall::SurfaceBVMax => 7,
    }
}

fn validate_inputs(
    sides: &[Side; 2],
    trims: &[TrimRect; 2],
    seed: &BranchSeed,
) -> Result<(), ClipRefusal> {
    for (side, trim) in sides.iter().zip(trims) {
        if !side.eligible_for_certified_ellipse_clip() {
            return Err(ClipRefusal::InvalidInput(
                "patch has an uncertified periodic seam slit",
            ));
        }
        let d = side.domain();
        if !(d.iter().all(|v| v.is_finite()) && d[0] < d[1] && d[2] < d[3]) {
            return Err(ClipRefusal::InvalidInput("invalid patch knot domain"));
        }
        if !(trim.u_min.is_finite()
            && trim.u_max.is_finite()
            && trim.v_min.is_finite()
            && trim.v_max.is_finite()
            && trim.u_min < trim.u_max
            && trim.v_min < trim.v_max
            && trim.u_min >= d[0]
            && trim.u_max <= d[1]
            && trim.v_min >= d[2]
            && trim.v_max <= d[3])
        {
            return Err(ClipRefusal::InvalidInput(
                "trim rectangle is invalid or exceeds patch knot domain",
            ));
        }
    }
    if !(seed.span[0].is_finite()
        && seed.span[1].is_finite()
        && seed.span[0] < seed.span[1]
        && seed.start_uv.iter().all(|v| v.is_finite()))
    {
        return Err(ClipRefusal::InvalidInput(
            "invalid branch seed span or coordinates",
        ));
    }
    let (s_surf, s_ax) = match seed.axis {
        SweepAxis::SurfaceAU => (0, 0),
        SweepAxis::SurfaceAV => (0, 1),
        SweepAxis::SurfaceBU => (1, 0),
        SweepAxis::SurfaceBV => (1, 1),
    };
    let sd = if s_surf == 0 {
        sides[0].domain()
    } else {
        sides[1].domain()
    };
    let (dom_lo, dom_hi) = if s_ax == 0 {
        (sd[0], sd[1])
    } else {
        (sd[2], sd[3])
    };
    if !(seed.span[0] >= dom_lo && seed.span[1] <= dom_hi) {
        return Err(ClipRefusal::InvalidInput(
            "sweep span exceeds patch domain along chosen sweep axis",
        ));
    }
    if let Some((anchor, tol)) = seed.start_anchor {
        if !(anchor.iter().all(|v| v.is_finite()) && tol.is_finite() && tol >= 0.0) {
            return Err(ClipRefusal::InvalidInput("invalid 3D seed branch anchor"));
        }
    }
    Ok(())
}

/// Fail closed if a tube segment on a closed periodic axis with a partial face trim
/// reaches into any shifted periodic image `[trim_lo + k*P, trim_hi + k*P]` (`k != 0`),
/// where unwrapped trim-wall comparisons would misclassify wrapped coordinates.
fn verify_no_periodic_partial_trim_wrap(
    sides: &[Side; 2],
    trims: &[TrimRect; 2],
    axis: SweepAxis,
    tube: &[TubeSegment],
) -> Result<(), ClipRefusal> {
    for (surf, (side, &tr)) in sides.iter().zip(trims).enumerate() {
        let d = side.domain();
        let closed = side.closed();
        for (ax, &is_closed) in closed.iter().enumerate() {
            if !is_closed {
                continue;
            }
            let (d_lo, d_hi, t_lo, t_hi) = if ax == 0 {
                (d[0], d[1], tr.u_min, tr.u_max)
            } else {
                (d[2], d[3], tr.v_min, tr.v_max)
            };
            if t_lo == d_lo && t_hi == d_hi {
                continue;
            }
            let period_dn = sub_dn(d_hi, d_lo);
            if !(period_dn > 0.0 && period_dn.is_finite()) {
                return Err(ClipRefusal::InvalidInput("invalid periodic axis period"));
            }
            let left_img_hi = sub_up(t_hi, period_dn);
            let right_img_lo = add_dn(t_lo, period_dn);
            let coord = 2 * surf + ax;
            for seg in tube {
                let uv_box =
                    pack_uv_box(axis, (seg.t_interval[0], seg.t_interval[1]), seg.outer_box);
                let Some(&b) = uv_box.get(coord) else {
                    return Err(ClipRefusal::InvalidInput(
                        "periodic coordinate index out of bounds",
                    ));
                };
                if !(b.0 > left_img_hi && b.1 < right_img_lo) {
                    return Err(ClipRefusal::TubeContinuationFailed {
                        t_interval: seg.t_interval,
                        reason: "branch reached periodic wrap image of partial face trim",
                    });
                }
            }
        }
    }
    Ok(())
}

/// Active non-seam trim walls: skips a closed periodic axis ONLY when its trim equals
/// the full certified exact-zero-jump periodic domain.
fn active_trim_walls(sides: &[Side; 2], trims: &[TrimRect; 2]) -> Vec<TrimWall> {
    let mut out = Vec::new();
    for &wall in &TrimWall::ALL {
        let (surf, ax) = wall.surface_and_axis();
        let (side, tr) = if surf == 0 {
            (&sides[0], trims[0])
        } else {
            (&sides[1], trims[1])
        };
        let d = side.domain();
        let full_periodic = side.can_wrap_axis(ax).is_some()
            && if ax == 0 {
                tr.u_min == d[0] && tr.u_max == d[1]
            } else {
                tr.v_min == d[2] && tr.v_max == d[3]
            };
        if !full_periodic {
            out.push(wall);
        }
    }
    out
}

/// Verify an event bracket touching `span[0]` cannot conceal an `ExactInside` micro-arc
/// between `span[0]` and `ev.t_bracket[1]`.
fn check_start_endpoint_event(
    ev: &CertifiedTrimEvent,
    first_gap_label: GapLabel,
    first_gap_signs: [i8; 8],
    active_walls: &[TrimWall],
    t_start: f64,
) -> Result<(), ClipRefusal> {
    let w_idx = wall_index(ev.wall);
    let post_sign = first_gap_signs.get(w_idx).copied().unwrap_or(0);
    if post_sign != ev.crossing_sign {
        return Err(ClipRefusal::PartitionAssemblyRefused(
            "start boundary event crossing sign disagreed with first open gap",
        ));
    }
    let entering_wall = ev.crossing_sign == ev.wall.inside_sign();
    if entering_wall {
        // Before the root (t < t*), this wall is strictly Outside, so no ExactInside
        // micro-arc can hide in [span[0], ev.hi] before the crossing.
        return Ok(());
    }
    // Exiting this wall at span[0]: if all other active walls are Inside on the first gap,
    // a micro-arc of ExactInside could exist on [span[0], t*) unless t* <= span[0] is proved.
    let all_other_inside = active_walls.iter().all(|&w| {
        w == ev.wall || first_gap_signs.get(wall_index(w)).copied().unwrap_or(0) == w.inside_sign()
    });
    if first_gap_label == GapLabel::Outside && all_other_inside && ev.t_bracket[1] > t_start {
        return Err(ClipRefusal::OverlappingOrClusteredEvents {
            t_interval: ev.t_bracket,
        });
    }
    Ok(())
}

/// Symmetric guard for an event bracket touching `span[1]`.
fn check_end_endpoint_event(
    ev: &CertifiedTrimEvent,
    last_gap_label: GapLabel,
    last_gap_signs: [i8; 8],
    active_walls: &[TrimWall],
    t_end: f64,
) -> Result<(), ClipRefusal> {
    let w_idx = wall_index(ev.wall);
    let pre_sign = last_gap_signs.get(w_idx).copied().unwrap_or(0);
    if pre_sign != -ev.crossing_sign {
        return Err(ClipRefusal::PartitionAssemblyRefused(
            "end boundary event crossing sign disagreed with last open gap",
        ));
    }
    let exiting_wall = ev.crossing_sign == -ev.wall.inside_sign();
    if exiting_wall {
        // After the root (t > t*), this wall is strictly Outside, so no ExactInside
        // micro-arc can hide in (t*, span[1]].
        return Ok(());
    }
    let all_other_inside = active_walls.iter().all(|&w| {
        w == ev.wall || last_gap_signs.get(wall_index(w)).copied().unwrap_or(0) == w.inside_sign()
    });
    if last_gap_label == GapLabel::Outside && all_other_inside && ev.t_bracket[0] < t_end {
        return Err(ClipRefusal::OverlappingOrClusteredEvents {
            t_interval: ev.t_bracket,
        });
    }
    Ok(())
}

fn find_segment_containing(tube: &[TubeSegment], t: f64) -> Option<&TubeSegment> {
    tube.iter()
        .find(|seg| seg.t_interval[0] <= t && t <= seg.t_interval[1])
}

#[inline]
fn clamp_unit(v: f64) -> Option<f64> {
    if !v.is_finite() {
        return None;
    }
    if v < 0.0 {
        return Some(0.0);
    }
    if v > 1.0 {
        return Some(1.0);
    }
    Some(v)
}

/// Outwardly convert a physical bracket `[lo, hi] ⊆ span` to unit `[0, 1]` space for `open_gap_probe`.
fn physical_to_unit_bracket(span: [f64; 2], phys: [f64; 2]) -> Option<[f64; 2]> {
    let den_lo = sub_dn(span[1], span[0]);
    let den_hi = sub_up(span[1], span[0]);
    if !(den_lo > 0.0 && den_hi.is_finite()) {
        return None;
    }
    let lo = if phys[0] <= span[0] {
        0.0
    } else if phys[0] >= span[1] {
        1.0
    } else {
        clamp_unit(div_dn(sub_dn(phys[0], span[0]).max(0.0), den_hi))?
    };
    let hi = if phys[1] <= span[0] {
        0.0
    } else if phys[1] >= span[1] {
        1.0
    } else {
        clamp_unit(div_up(sub_up(phys[1], span[0]).max(0.0), den_lo))?
    };
    (lo.is_finite() && hi.is_finite() && lo <= hi).then_some([lo, hi])
}

// ============================================================================
// Engine 1: Adaptive 3×3 Parametric Krawczyk Continuation Tube
// ============================================================================

fn pack_uv(axis: SweepAxis, t: f64, y: [f64; 3]) -> [f64; 4] {
    let mut uv = [0.0; 4];
    let s = axis.index();
    let o = axis.other_indices();
    if let Some(slot) = uv.get_mut(s) {
        *slot = t;
    }
    for (&idx, &val) in o.iter().zip(&y) {
        if let Some(slot) = uv.get_mut(idx) {
            *slot = val;
        }
    }
    uv
}

fn unpack_y(axis: SweepAxis, uv: [f64; 4]) -> [f64; 3] {
    let o = axis.other_indices();
    [
        uv.get(o[0]).copied().unwrap_or(0.0),
        uv.get(o[1]).copied().unwrap_or(0.0),
        uv.get(o[2]).copied().unwrap_or(0.0),
    ]
}

fn pack_uv_box(axis: SweepAxis, t_ivl: Ivl, y_box: Box3) -> [Ivl; 4] {
    let mut out = [(0.0, 0.0); 4];
    let s = axis.index();
    let o = axis.other_indices();
    if let Some(slot) = out.get_mut(s) {
        *slot = t_ivl;
    }
    for (&idx, &val) in o.iter().zip(&y_box) {
        if let Some(slot) = out.get_mut(idx) {
            *slot = val;
        }
    }
    out
}

/// Polish `y` for `P_A - P_B = 0` at fixed sweep parameter `t` (numerical guess only).
fn newton_slice_y(
    sides: &[Side; 2],
    axis: SweepAxis,
    t: f64,
    y_init: [f64; 3],
) -> Option<[f64; 3]> {
    let o = axis.other_indices();
    let mut y = y_init;
    for _ in 0..MAX_NEWTON_ITERS {
        let uv = pack_uv(axis, t, y);
        let (pa, jua, jva) = eval_approx_with_collar(&sides[0], uv[0], uv[1])?;
        let (pb, jub, jvb) = eval_approx_with_collar(&sides[1], uv[2], uv[3])?;
        let res = sub(pa, pb);
        let all_cols = [jua, jva, scale(jub, -1.0), scale(jvb, -1.0)];
        let j_cols = [
            all_cols.get(o[0]).copied()?,
            all_cols.get(o[1]).copied()?,
            all_cols.get(o[2]).copied()?,
        ];
        let c_inv = invert_3x3(j_cols)?;
        let mut max_step = 0.0_f64;
        for (slot, row) in y.iter_mut().zip(&c_inv) {
            let delta = dot(*row, res);
            if !delta.is_finite() {
                return None;
            }
            *slot -= delta;
            max_step = max_step.max(delta.abs());
        }
        if max_step <= 4.0 * f64::EPSILON {
            break;
        }
    }
    y.iter().all(|v| v.is_finite()).then_some(y)
}

/// Approximate tangent `dy/dt = -J_y^{-1} ∂_t G` and preconditioner `C ≈ J_y^{-1}`.
fn slice_preconditioner_and_tangent(
    sides: &[Side; 2],
    axis: SweepAxis,
    t: f64,
    y: [f64; 3],
) -> Option<([[f64; 3]; 3], [f64; 3])> {
    let s = axis.index();
    let o = axis.other_indices();
    let uv = pack_uv(axis, t, y);
    let (_, jua, jva) = eval_approx_with_collar(&sides[0], uv[0], uv[1])?;
    let (_, jub, jvb) = eval_approx_with_collar(&sides[1], uv[2], uv[3])?;
    let all_cols = [jua, jva, scale(jub, -1.0), scale(jvb, -1.0)];
    let j_cols = [
        all_cols.get(o[0]).copied()?,
        all_cols.get(o[1]).copied()?,
        all_cols.get(o[2]).copied()?,
    ];
    let ds = all_cols.get(s).copied()?;
    let c_inv = invert_3x3(j_cols)?;
    let y_dot = [-dot(c_inv[0], ds), -dot(c_inv[1], ds), -dot(c_inv[2], ds)];
    y_dot
        .iter()
        .all(|v| v.is_finite())
        .then_some((c_inv, y_dot))
}

fn hint_near_t(seed: &BranchSeed, t: f64, fallback: [f64; 3]) -> [f64; 3] {
    let s = seed.axis.index();
    let mut best: Option<(f64, [f64; 3])> = None;
    for &uv in &seed.nominal_hints {
        let Some(&ht) = uv.get(s) else {
            continue;
        };
        let dist = (ht - t).abs();
        if dist.is_finite() && best.is_none_or(|(bd, _)| dist < bd) {
            best = Some((dist, unpack_y(seed.axis, uv)));
        }
    }
    best.map_or(fallback, |(_, y)| y)
}

/// Certify a contiguous parametric Krawczyk tube over `seed.span`, verifying incidence,
/// transversality, seed branch ownership, and uniqueness gluing across every segment.
fn certify_tube(sides: &[Side; 2], seed: &BranchSeed) -> Result<Vec<TubeSegment>, ClipRefusal> {
    let [t_start, t_end] = seed.span;
    let total_span = t_end - t_start;
    if !(total_span > 0.0 && total_span.is_finite()) {
        return Err(ClipRefusal::InvalidInput("empty or non-finite sweep span"));
    }

    // Polish and certify initial point at `t_start` (plus optional 3D branch anchor).
    let y_seed0 = unpack_y(seed.axis, seed.start_uv);
    let y0_polished = newton_slice_y(sides, seed.axis, t_start, y_seed0).ok_or(
        ClipRefusal::SeedNotCertified("initial Newton polish failed at span start"),
    )?;
    let (start_box, _) = certify_point_slice_3d(sides, seed.axis, t_start, y0_polished, None)
        .ok_or(ClipRefusal::SeedNotCertified(
            "could not prove actual SSI incidence at span start",
        ))?;
    if let Some((anchor_3d, branch_tol)) = seed.start_anchor {
        let start_uv_box = pack_uv_box(seed.axis, (t_start, t_start), start_box);
        if !verify_3d_box_near(
            &sides[0],
            start_uv_box[0],
            start_uv_box[1],
            anchor_3d,
            branch_tol,
        ) {
            return Err(ClipRefusal::SeedNotCertified(
                "certified start SSI point lies outside seed branch ownership tolerance",
            ));
        }
    }

    let (_, mut y_dot_cur) =
        slice_preconditioner_and_tangent(sides, seed.axis, t_start, y0_polished).ok_or(
            ClipRefusal::SeedNotCertified("singular Jacobian at span start"),
        )?;

    let max_dt = total_span / 8.0;
    let min_dt = (total_span * 1e-12).max(16.0 * f64::EPSILON * t_start.abs().max(t_end.abs()));
    let mut dt = max_dt;
    let mut t_cur = t_start;
    let mut y_cur = y0_polished;
    let mut segments: Vec<TubeSegment> = Vec::new();

    while t_cur < t_end {
        if segments.len() >= MAX_TUBE_SEGMENTS {
            return Err(ClipRefusal::TubeContinuationFailed {
                t_interval: [t_cur, t_end],
                reason: "tube segment budget exhausted",
            });
        }
        let mut accepted: Option<TubeSegment> = None;
        let mut step_dt = dt.min(t_end - t_cur);
        for _ in 0..48 {
            let t_next = if t_cur + step_dt >= t_end || (t_end - (t_cur + step_dt)) <= 0.25 * min_dt
            {
                t_end
            } else {
                t_cur + step_dt
            };
            if !(t_next > t_cur) {
                break;
            }
            let t_mid = 0.5 * (t_cur + t_next);
            let pred_mid = [
                y_cur[0] + y_dot_cur[0] * (t_mid - t_cur),
                y_cur[1] + y_dot_cur[1] * (t_mid - t_cur),
                y_cur[2] + y_dot_cur[2] * (t_mid - t_cur),
            ];
            let guess_mid = if seed.nominal_hints.is_empty() {
                pred_mid
            } else {
                let h = hint_near_t(seed, t_mid, pred_mid);
                // Prefer continuation predictor unless nominal hint polishes cleanly and closer.
                if newton_slice_y(sides, seed.axis, t_mid, pred_mid).is_some() {
                    pred_mid
                } else {
                    h
                }
            };
            if let Some(seg) =
                try_certify_tube_segment(sides, seed.axis, [t_cur, t_next], guess_mid)
            {
                let glued = if let Some(prev) = segments.last() {
                    verify_segments_glued(sides, seed.axis, prev, &seg)
                } else {
                    // Glue first segment to the certified start seed box at `t_start`.
                    let sec0 = seg.section_at(t_start);
                    box3_contained(start_box, seg.outer_box)
                        || verify_slice_uniqueness_on_hull(
                            sides,
                            seed.axis,
                            t_start,
                            seg.t_interval,
                            box3_hull(start_box, sec0),
                            seg.c_inv,
                        )
                };
                if glued {
                    accepted = Some(seg);
                    break;
                }
            }
            step_dt *= 0.5;
            if step_dt < min_dt {
                break;
            }
        }
        let Some(seg) = accepted else {
            return Err(ClipRefusal::TubeContinuationFailed {
                t_interval: [t_cur, (t_cur + step_dt).min(t_end)],
                reason: "parametric Krawczyk contraction, transversality, or branch gluing failed",
            });
        };
        let next_t = seg.t_interval[1];
        let pred_end = seg.predict(next_t);
        y_cur = newton_slice_y(sides, seed.axis, next_t, pred_end).unwrap_or(pred_end);
        y_dot_cur = seg.y_dot;
        let accepted_dt = next_t - t_cur;
        segments.push(seg);
        t_cur = next_t;
        dt = (accepted_dt * 1.5).min(max_dt);
    }

    if segments.is_empty() {
        return Err(ClipRefusal::TubeContinuationFailed {
            t_interval: seed.span,
            reason: "no continuation segments produced",
        });
    }
    Ok(segments)
}

/// Attempt to certify one parametric Krawczyk tube segment over `t_interval = [t0, t1]`.
fn try_certify_tube_segment(
    sides: &[Side; 2],
    axis: SweepAxis,
    t_interval: [f64; 2],
    guess_mid: [f64; 3],
) -> Option<TubeSegment> {
    let [t0, t1] = t_interval;
    if !(t0.is_finite() && t1.is_finite() && t0 < t1) {
        return None;
    }
    let t_mid = 0.5 * (t0 + t1);
    let t_half = sub_up(t_mid, t0).max(sub_up(t1, t_mid));
    if !(t_half > 0.0 && t_half.is_finite()) {
        return None;
    }
    let y_mid = newton_slice_y(sides, axis, t_mid, guess_mid)?;
    let (c_inv, y_dot) = slice_preconditioner_and_tangent(sides, axis, t_mid, y_mid)?;
    let det_jy_sign = det_3x3_sign(c_inv)?;

    // Outward residual `[G(y_mid; t_mid)]` at the exact midpoint.
    let uv_mid = pack_uv(axis, t_mid, y_mid);
    let pa_mid = eval_ivl_with_collar(&sides[0], uv_mid[0], uv_mid[1])?;
    let pb_mid = eval_ivl_with_collar(&sides[1], uv_mid[2], uv_mid[3])?;
    let g_mid: Bounds3 = [
        ivl_sub(pa_mid[0], pb_mid[0]),
        ivl_sub(pa_mid[1], pb_mid[1]),
        ivl_sub(pa_mid[2], pb_mid[2]),
    ];
    let c_g_mid = mat3_mul_ivl3(c_inv, g_mid);

    // Initial anisotropic radius estimate from midpoint residual + tiny curvature seed.
    let mut rad = [0.0_f64; 3];
    for (slot, (&cg, &ym)) in rad.iter_mut().zip(c_g_mid.iter().zip(&y_mid)) {
        let floor = mul_up(4.0 * f64::EPSILON, ym.abs().max(1.0)).max(1e-16);
        let curv_seed = mul_up(0.25, mul_up(t_half, t_half));
        *slot = mul_up(4.0, ivl_mag(cg)).max(floor).max(curv_seed);
    }

    let s = axis.index();
    let o = axis.other_indices();

    for _ in 0..MAX_KRAWCZYK_INFLATIONS {
        if !rad.iter().all(|&r| r > 0.0 && r.is_finite()) {
            return None;
        }
        // Outer bounding box `B_k` enclosing `y_mid + (t - t_mid) * y_dot + [-rad, rad]` over `t_interval`.
        let mut outer_box = [(0.0, 0.0); 3];
        for (slot, ((&ym, &yd), &r)) in outer_box.iter_mut().zip(y_mid.iter().zip(&y_dot).zip(&rad))
        {
            let reach = add_up(mul_up(yd.abs(), t_half), r);
            let lo = sub_dn(ym, reach);
            let hi = add_up(ym, reach);
            if !(lo.is_finite() && hi.is_finite() && lo < hi) {
                return None;
            }
            *slot = (lo, hi);
        }
        let uv_box = pack_uv_box(axis, (t0, t1), outer_box);
        let (jua_b, jva_b) = deriv_bounds_with_collar(
            &sides[0],
            uv_box[0].0,
            uv_box[0].1,
            uv_box[1].0,
            uv_box[1].1,
        )?;
        let (jub_b, jvb_b) = deriv_bounds_with_collar(
            &sides[1],
            uv_box[2].0,
            uv_box[2].1,
            uv_box[3].0,
            uv_box[3].1,
        )?;

        // Check strict surface regularity AND transversality: `0 ∉ [N_A] × [N_B]`.
        let na_b = ivl_cross(jua_b, jva_b);
        let nb_b = ivl_cross(jub_b, jvb_b);
        let tan_b = ivl_cross(na_b, nb_b);
        let transverse = tan_b.iter().any(|&(lo, hi)| lo > 0.0 || hi < 0.0);
        if !transverse {
            return None;
        }

        let all_cols = [jua_b, jva_b, ivl_neg3(jub_b), ivl_neg3(jvb_b)];
        let j_cols = [
            all_cols.get(o[0]).copied()?,
            all_cols.get(o[1]).copied()?,
            all_cols.get(o[2]).copied()?,
        ];
        let ds_col = all_cols.get(s).copied()?;

        // Enclose `φ'(s) = ∂_s G + Σ_j y_dot[j] ∂_{y_j} G` over `I_k × B_k` (which contains the lift).
        let mut phi_prime = ds_col;
        for (&yd, col) in y_dot.iter().zip(&j_cols) {
            for (slot, &ck) in phi_prime.iter_mut().zip(col) {
                *slot = ivl_add(*slot, ivl_scale(yd, ck));
            }
        }
        let c_phi_prime = mat3_mul_ivl3(c_inv, phi_prime);
        let mut w0 = [0.0_f64; 3];
        for ((slot, &cm), &cp) in w0.iter_mut().zip(&c_g_mid).zip(&c_phi_prime) {
            let drift = ivl_mul((-t_half, t_half), cp);
            *slot = ivl_mag(ivl_add(cm, drift));
        }

        // Form contraction matrix `M = I - C [J_y]` via A1's `contraction_matrix`.
        let m = contraction_3x3(c_inv, j_cols)?;
        let mut step = [0.0_f64; 3];
        let mut contracted = true;
        for ((s_slot, row), (&w0_i, &r_i)) in step.iter_mut().zip(&m).zip(w0.iter().zip(&rad)) {
            let mut sum = 0.0_f64;
            for (&entry, &r_j) in row.iter().zip(&rad) {
                sum = add_up(sum, mul_up(ivl_mag(entry), r_j));
            }
            *s_slot = sum;
            if !(sum < mul_dn(0.5, r_i) && add_up(w0_i, sum) < r_i) {
                contracted = false;
            }
        }
        if contracted {
            return Some(TubeSegment {
                t_interval,
                t_mid,
                y_mid,
                y_dot,
                rad,
                outer_box,
                c_inv,
                det_jy_sign,
            });
        }
        // Inflate radii anisotropically toward `2 * (w0 + step)` and retry.
        for ((r_slot, &w0_i), &st_i) in rad.iter_mut().zip(&w0).zip(&step) {
            let need = add_up(w0_i, st_i);
            if !need.is_finite() {
                return None;
            }
            *r_slot = mul_up(2.0, need.max(*r_slot));
        }
    }
    None
}

/// Prove consecutive tube segments share the exact same SSI branch at `t_k = prev.t_interval[1]`.
fn verify_segments_glued(
    sides: &[Side; 2],
    axis: SweepAxis,
    prev: &TubeSegment,
    next: &TubeSegment,
) -> bool {
    let t_k = prev.t_interval[1];
    if t_k != next.t_interval[0] || prev.det_jy_sign != next.det_jy_sign {
        return false;
    }
    let sec_prev = prev.section_at(t_k);
    let sec_next = next.section_at(t_k);
    let hull = box3_hull(sec_prev, sec_next);
    // Refuse to glue across an uncertified (`C^-1`) interior knot interface sitting at `t_k`.
    let uv_k = pack_uv_box(axis, (t_k, t_k), hull);
    if !pieces_interface_continuous(&sides[0], uv_k[0], uv_k[1])
        || !pieces_interface_continuous(&sides[1], uv_k[2], uv_k[3])
    {
        return false;
    }
    if box3_contained(sec_prev, next.outer_box) || box3_contained(sec_next, prev.outer_box) {
        return true;
    }
    verify_slice_uniqueness_on_hull(sides, axis, t_k, next.t_interval, hull, next.c_inv)
        || verify_slice_uniqueness_on_hull(sides, axis, t_k, prev.t_interval, hull, prev.c_inv)
}

/// Returns `true` when at most one piece meets `u_ivl × v_ivl` or interior knot interfaces
/// were certified exact `C^0` continuous.
fn pieces_interface_continuous(side: &Side, u_ivl: Ivl, v_ivl: Ivl) -> bool {
    if side.interior_exact() {
        return true;
    }
    let mut count = 0usize;
    for pb in side.pieces() {
        let (eu0, eu1, ev0, ev1) = piece_extended_rect(side, pb);
        if u_ivl.1 >= eu0 && u_ivl.0 <= eu1 && v_ivl.1 >= ev0 && v_ivl.0 <= ev1 {
            count += 1;
            if count > 1 {
                return false;
            }
        }
    }
    true
}

/// Verify `G(·; t_k) = 0` has at most one root in `hull` by proving weighted contraction `< 1`.
fn verify_slice_uniqueness_on_hull(
    sides: &[Side; 2],
    axis: SweepAxis,
    t_k: f64,
    t_parent: [f64; 2],
    hull: Box3,
    c_inv: [[f64; 3]; 3],
) -> bool {
    let t_slab = tiny_t_slab(t_k, t_parent);
    let mut eval_hull = hull;
    let mut weights = [0.0_f64; 3];
    for (slot, w_slot) in eval_hull.iter_mut().zip(&mut weights) {
        if !(slot.0.is_finite() && slot.1.is_finite() && slot.0 <= slot.1) {
            return false;
        }
        let span = sub_up(slot.1, slot.0);
        if span == 0.0 {
            let eps = mul_up(1e-12, slot.0.abs().max(1.0));
            *slot = (sub_dn(slot.0, eps), add_up(slot.1, eps));
            *w_slot = eps;
        } else {
            *w_slot = span;
        }
    }
    let uv_box = pack_uv_box(axis, t_slab, eval_hull);
    let (Some((jua_b, jva_b)), Some((jub_b, jvb_b))) = (
        deriv_bounds_with_collar(
            &sides[0],
            uv_box[0].0,
            uv_box[0].1,
            uv_box[1].0,
            uv_box[1].1,
        ),
        deriv_bounds_with_collar(
            &sides[1],
            uv_box[2].0,
            uv_box[2].1,
            uv_box[3].0,
            uv_box[3].1,
        ),
    ) else {
        return false;
    };
    let o = axis.other_indices();
    let all_cols = [jua_b, jva_b, ivl_neg3(jub_b), ivl_neg3(jvb_b)];
    let (Some(&c0), Some(&c1), Some(&c2)) =
        (all_cols.get(o[0]), all_cols.get(o[1]), all_cols.get(o[2]))
    else {
        return false;
    };
    let Some(m) = contraction_3x3(c_inv, [c0, c1, c2]) else {
        return false;
    };
    m.iter().zip(&weights).all(|(row, &w_i)| {
        let sum = row
            .iter()
            .zip(&weights)
            .fold(0.0_f64, |acc, (&entry, &w_j)| {
                add_up(acc, mul_up(ivl_mag(entry), w_j))
            });
        sum < w_i
    })
}

fn tiny_t_slab(t: f64, parent: [f64; 2]) -> Ivl {
    let eps = mul_up(1e-12, t.abs().max(1.0));
    let mut lo = sub_dn(t, eps).max(parent[0]);
    let mut hi = add_up(t, eps).min(parent[1]);
    if !(lo < hi) {
        lo = parent[0];
        hi = parent[1];
    }
    (lo, hi)
}

/// Certify a tight 3D Krawczyk root box `Y_p` for `G(y; t) = 0` at a single fixed `t`.
/// If `parent_box` is provided, requires `Y_p ⊆ parent_box` (proving ownership on the tube branch).
fn certify_point_slice_3d(
    sides: &[Side; 2],
    axis: SweepAxis,
    t: f64,
    y_center: [f64; 3],
    parent_box: Option<(Box3, [f64; 2])>,
) -> Option<(Box3, Box3)> {
    let uv = pack_uv(axis, t, y_center);
    let pa = eval_ivl_with_collar(&sides[0], uv[0], uv[1])?;
    let pb = eval_ivl_with_collar(&sides[1], uv[2], uv[3])?;
    let g0: Bounds3 = [
        ivl_sub(pa[0], pb[0]),
        ivl_sub(pa[1], pb[1]),
        ivl_sub(pa[2], pb[2]),
    ];
    certify_point_slice_3d_with_g0(sides, axis, t, y_center, g0, parent_box)
}

/// Core 3×3 Krawczyk slice certification around `y_center` at fixed `t` using a caller-supplied
/// verified outward enclosure `g0 ⊇ {G(y_center; t)}` (standard interval or exact expansion).
fn certify_point_slice_3d_with_g0(
    sides: &[Side; 2],
    axis: SweepAxis,
    t: f64,
    y_center: [f64; 3],
    g0: Bounds3,
    parent_box: Option<(Box3, [f64; 2])>,
) -> Option<(Box3, Box3)> {
    let (c_inv, _) = slice_preconditioner_and_tangent(sides, axis, t, y_center)?;
    let neg_c_g0 = ivl_neg3(mat3_mul_ivl3(c_inv, g0));
    let r0 = [
        ivl_mag(neg_c_g0[0]),
        ivl_mag(neg_c_g0[1]),
        ivl_mag(neg_c_g0[2]),
    ];
    if !r0.iter().all(|v| v.is_finite()) {
        return None;
    }

    let s = axis.index();
    let o = axis.other_indices();
    let t_slab = if let Some((_, parent_t)) = parent_box {
        tiny_t_slab(t, parent_t)
    } else {
        let sd = if s >= 2 {
            sides[1].domain()
        } else {
            sides[0].domain()
        };
        let (dlo, dhi) = if s % 2 == 0 {
            (sd[0], sd[1])
        } else {
            (sd[2], sd[3])
        };
        tiny_t_slab(t, [dlo, dhi])
    };

    let mut rad = [0.0_f64; 3];
    for (slot, (&r0_i, &yc)) in rad.iter_mut().zip(r0.iter().zip(&y_center)) {
        // Allow deep sub-ULP radii around `y_center` (for wall-centered displacement proofs down
        // past `2^-60`); `deriv_bounds_projected_with_collar` evaluates on an enclosing box.
        let floor = mul_up(4.0 * f64::EPSILON, r0_i).max(1e-100 * yc.abs().max(1.0));
        *slot = mul_up(4.0, r0_i).max(floor);
    }

    for _ in 0..MAX_KRAWCZYK_INFLATIONS {
        let mut y_box = [(0.0, 0.0); 3];
        let mut eval_box = [(0.0, 0.0); 3];
        for ((yb, eb), (&yc, &r)) in y_box
            .iter_mut()
            .zip(&mut eval_box)
            .zip(y_center.iter().zip(&rad))
        {
            let lo = sub_dn(yc, r);
            let hi = add_up(yc, r);
            if !(lo.is_finite() && hi.is_finite()) {
                return None;
            }
            *yb = (lo, hi);
            *eb = if lo < hi {
                (lo, hi)
            } else {
                let eps = mul_up(1e-12, yc.abs().max(1.0));
                (sub_dn(yc, eps), add_up(yc, eps))
            };
        }
        if let Some((pbox, _)) = parent_box {
            if !box3_contained(y_box, pbox) {
                return None;
            }
        }
        let uv_box = pack_uv_box(axis, t_slab, eval_box);
        let (cjua_b, cjva_b) = deriv_bounds_projected_with_collar(
            &sides[0],
            uv_box[0].0,
            uv_box[0].1,
            uv_box[1].0,
            uv_box[1].1,
            Some(c_inv),
        )?;
        let (cjub_b, cjvb_b) = deriv_bounds_projected_with_collar(
            &sides[1],
            uv_box[2].0,
            uv_box[2].1,
            uv_box[3].0,
            uv_box[3].1,
            Some(c_inv),
        )?;
        let all_cols = [cjua_b, cjva_b, ivl_neg3(cjub_b), ivl_neg3(cjvb_b)];
        let cj_cols = [
            all_cols.get(o[0]).copied()?,
            all_cols.get(o[1]).copied()?,
            all_cols.get(o[2]).copied()?,
        ];
        let m = contraction_from_cj_3x3(cj_cols)?;
        let mut k_delta = [(0.0, 0.0); 3];
        let mut ok = true;
        let mut step = [0.0_f64; 3];
        for (((kd, st), row), ((&ncg, &r_i), &r0_i)) in k_delta
            .iter_mut()
            .zip(&mut step)
            .zip(&m)
            .zip(neg_c_g0.iter().zip(&rad).zip(&r0))
        {
            let mut sum = 0.0_f64;
            for (&entry, &r_j) in row.iter().zip(&rad) {
                sum = add_up(sum, mul_up(ivl_mag(entry), r_j));
            }
            *st = sum;
            let disp = ivl_add(ncg, (-sum, sum));
            *kd = disp;
            if !(sum < mul_dn(0.5, r_i) && add_up(r0_i, sum) < r_i && disp.0 > -r_i && disp.1 < r_i)
            {
                ok = false;
            }
        }
        if ok {
            let mut tight_box = [(0.0, 0.0); 3];
            for ((slot, &yc), &kd) in tight_box.iter_mut().zip(&y_center).zip(&k_delta) {
                *slot = (add_dn(yc, kd.0), add_up(yc, kd.1));
            }
            return Some((tight_box, k_delta));
        }
        // Only inflate components that failed contraction/self-mapping.
        for ((r_slot, &r0_i), &st_i) in rad.iter_mut().zip(&r0).zip(&step) {
            let need = add_up(r0_i, st_i);
            if !need.is_finite() {
                return None;
            }
            if !(st_i < mul_dn(0.5, *r_slot) && need < *r_slot) {
                let grown = mul_up(1.5, need).max(mul_up(2.0, st_i));
                *r_slot = if grown > *r_slot {
                    grown
                } else {
                    mul_up(2.0, *r_slot)
                };
            }
        }
    }
    None
}

fn certify_point_slice_uv(
    sides: &[Side; 2],
    axis: SweepAxis,
    seg: &TubeSegment,
    t: f64,
) -> Option<[Ivl; 4]> {
    let pred = seg.predict(t);
    let y_hat = newton_slice_y(sides, axis, t, pred).unwrap_or(pred);
    let (y_box, _) =
        certify_point_slice_3d(sides, axis, t, y_hat, Some((seg.outer_box, seg.t_interval)))?;
    Some(pack_uv_box(axis, (t, t), y_box))
}

/// Verify the entire 3D image of `side` over `u_ivl × v_ivl` lies within `branch_tol` (`L∞`) of `anchor`.
fn verify_3d_box_near(side: &Side, u_ivl: Ivl, v_ivl: Ivl, anchor: V3, branch_tol: f64) -> bool {
    let um = 0.5 * (u_ivl.0 + u_ivl.1);
    let vm = 0.5 * (v_ivl.0 + v_ivl.1);
    let Some(p_mid) = eval_ivl_with_collar(side, um, vm) else {
        return false;
    };
    let du = sub_up(um, u_ivl.0).max(sub_up(u_ivl.1, um));
    let dv = sub_up(vm, v_ivl.0).max(sub_up(v_ivl.1, vm));
    let mut p_box = p_mid;
    if du > 0.0 || dv > 0.0 {
        let u_eval = if u_ivl.0 < u_ivl.1 {
            u_ivl
        } else {
            let eps = mul_up(1e-12, um.abs().max(1.0));
            (sub_dn(um, eps), add_up(um, eps))
        };
        let v_eval = if v_ivl.0 < v_ivl.1 {
            v_ivl
        } else {
            let eps = mul_up(1e-12, vm.abs().max(1.0));
            (sub_dn(vm, eps), add_up(vm, eps))
        };
        let Some((ju, jv)) = deriv_bounds_with_collar(side, u_eval.0, u_eval.1, v_eval.0, v_eval.1)
        else {
            return false;
        };
        for ((slot, &juk), &jvk) in p_box.iter_mut().zip(&ju).zip(&jv) {
            let disp = ivl_add(ivl_mul(juk, (-du, du)), ivl_mul(jvk, (-dv, dv)));
            *slot = ivl_add(*slot, disp);
        }
    }
    p_box
        .iter()
        .zip(&anchor)
        .all(|(&pk, &ak)| ivl_mag(ivl_sub(pk, (ak, ak))) <= branch_tol)
}

// ============================================================================
// Engine 2: Exhaustive 3×3 Boundary-Curve × Other-Patch Event Solver
// ============================================================================

/// Mapping of the 3 unknowns `q = (q0, q1, q2)` of a fixed-wall boundary-curve × other-patch
/// system `H(q) = P_A - P_B = 0` back to the 4 surface parameters `(u_A, v_A, u_B, v_B)`:
/// - `q0` is ALWAYS the sweep coordinate `t = uv[sweep_idx]`.
/// - `q1, q2` are the remaining two non-wall coordinates in canonical order.
/// - `wall` fixes `uv[wall_coord_idx] = wall_val`.
#[derive(Clone, Copy)]
struct WallSystem {
    wall: TrimWall,
    wall_val: f64,
    /// Position `m ∈ {0, 1, 2}` of `wall.coord_index()` inside `axis.other_indices()`.
    wall_y_pos: usize,
    /// Indices into `[u_A, v_A, u_B, v_B]` for `[q0, q1, q2]`.
    q_to_uv: [usize; 3],
    /// Indices into `y = other_indices()` for `[q1, q2]`.
    q12_to_y: [usize; 2],
}

impl WallSystem {
    fn new(axis: SweepAxis, wall: TrimWall, wall_val: f64) -> Option<Self> {
        let s = axis.index();
        let o = axis.other_indices();
        let wc = wall.coord_index();
        let wall_y_pos = o.iter().position(|&idx| idx == wc)?;
        let mut rem_uv = [0usize; 2];
        let mut rem_y = [0usize; 2];
        let mut k = 0usize;
        for (y_pos, &uv_idx) in o.iter().enumerate() {
            if y_pos != wall_y_pos {
                if let (Some(ru), Some(ry)) = (rem_uv.get_mut(k), rem_y.get_mut(k)) {
                    *ru = uv_idx;
                    *ry = y_pos;
                }
                k += 1;
            }
        }
        Some(Self {
            wall,
            wall_val,
            wall_y_pos,
            q_to_uv: [s, rem_uv[0], rem_uv[1]],
            q12_to_y: rem_y,
        })
    }

    fn unpack_uv(&self, q: [f64; 3]) -> [f64; 4] {
        let mut uv = [0.0; 4];
        if let Some(slot) = uv.get_mut(self.wall.coord_index()) {
            *slot = self.wall_val;
        }
        for (&uv_idx, &val) in self.q_to_uv.iter().zip(&q) {
            if let Some(slot) = uv.get_mut(uv_idx) {
                *slot = val;
            }
        }
        uv
    }

    fn unpack_uv_box(&self, q: Box3) -> [Ivl; 4] {
        let mut uv = [(0.0, 0.0); 4];
        if let Some(slot) = uv.get_mut(self.wall.coord_index()) {
            *slot = (self.wall_val, self.wall_val);
        }
        for (&uv_idx, &val) in self.q_to_uv.iter().zip(&q) {
            if let Some(slot) = uv.get_mut(uv_idx) {
                *slot = val;
            }
        }
        uv
    }

    fn initial_q_box(&self, seg: &TubeSegment) -> Option<Box3> {
        Some([
            (seg.t_interval[0], seg.t_interval[1]),
            *seg.outer_box.get(self.q12_to_y[0])?,
            *seg.outer_box.get(self.q12_to_y[1])?,
        ])
    }
}

/// Collect all certified simple trim-crossing events for one non-sweep wall across the whole tube.
fn collect_non_sweep_wall_events(
    sides: &[Side; 2],
    trims: &[TrimRect; 2],
    axis: SweepAxis,
    span: [f64; 2],
    tube: &[TubeSegment],
    wall: TrimWall,
    stats: &mut ClipStats,
) -> Result<Vec<CertifiedTrimEvent>, ClipRefusal> {
    let wall_val = wall.value(trims);
    let Some(wsys) = WallSystem::new(axis, wall, wall_val) else {
        return Err(ClipRefusal::InvalidInput(
            "non-sweep wall matched sweep coordinate",
        ));
    };

    let mut all_roots: Vec<Certified3DRoot> = Vec::new();
    for seg in tube {
        let Some(&wall_ivl) = seg.outer_box.get(wsys.wall_y_pos) else {
            return Err(ClipRefusal::InvalidInput(
                "wall coordinate index out of bounds",
            ));
        };
        if wall_ivl.1 < wall_val || wall_ivl.0 > wall_val {
            stats.walls_pruned_by_tube += 1;
            continue;
        }
        let seg_roots = solve_wall_on_segment(sides, wsys, seg, tube, stats)?;
        for root in seg_roots {
            merge_or_push_root(sides, wsys, &mut all_roots, root)?;
        }
    }

    let mut out = Vec::new();
    for root in all_roots {
        let raw_t = root.root_box[0];
        // 1. Disjoint from `span`: root is proved strictly outside `span` => omit.
        if raw_t.1 < span[0] || raw_t.0 > span[1] {
            continue;
        }
        // 2. Entire exact root enclosure lies inside `span`: proved in-span => emit unclamped.
        if raw_t.0 >= span[0] && raw_t.1 <= span[1] {
            out.push(CertifiedTrimEvent {
                wall,
                t_bracket: [raw_t.0, raw_t.1],
                uv_box: wsys.unpack_uv_box(root.root_box),
                crossing_sign: root.crossing_sign,
            });
            continue;
        }
        // 3. Straddles BOTH endpoints of `span` => fail closed.
        if raw_t.0 < span[0] && raw_t.1 > span[1] {
            return Err(ClipRefusal::UnresolvedTrimEvent {
                wall,
                t_interval: [raw_t.0, raw_t.1],
                reason: "trim-event bracket spans beyond both sweep endpoints",
            });
        }
        // 4. Straddles ONE endpoint (`span[0]` or `span[1]`): never clamp without proof;
        //    independently prove monotonicity on the extended branch plus exact endpoint sign,
        //    or refuse fail-closed.
        let is_start = raw_t.0 < span[0];
        if let Some(ev) =
            resolve_straddling_endpoint_root(sides, axis, span, tube, wsys, root, is_start)?
        {
            out.push(ev);
        }
    }
    Ok(out)
}

/// Certified sign of `w(t_e) = y*_m(t_e) - wall_val` on our branch at a sweep endpoint `t_e`.
#[derive(Clone, Copy, Debug)]
enum EndpointWallSign {
    /// Proved exact `G(y_wall; t_e) == 0` with `y_wall` inside the uniqueness box (`t* == t_e`).
    ExactZero([f64; 3]),
    /// Proved strict nonzero sign (`-1` or `+1`) of `y*_m(t_e) - wall_val`.
    Strict(i8),
    /// Could not prove strict sign or exact zero at `t_e`.
    Unresolved,
}

/// Independently decide whether a root `root` whose outward enclosure `raw_t = [t_lo, t_hi]`
/// straddles a single endpoint `t_e ∈ {span[0], span[1]}` lies strictly outside `span` (`Ok(None)`),
/// inside `span` (`Ok(Some(ev))`), or is unproved (`Err(UnresolvedTrimEvent)`).
fn resolve_straddling_endpoint_root(
    sides: &[Side; 2],
    axis: SweepAxis,
    span: [f64; 2],
    tube: &[TubeSegment],
    wsys: WallSystem,
    root: Certified3DRoot,
    is_start: bool,
) -> Result<Option<CertifiedTrimEvent>, ClipRefusal> {
    let raw_t = root.root_box[0];
    let t_e = if is_start { span[0] } else { span[1] };
    let refuse_unproved = |reason: &'static str| -> ClipRefusal {
        ClipRefusal::UnresolvedTrimEvent {
            wall: wsys.wall,
            t_interval: [raw_t.0, raw_t.1],
            reason,
        }
    };
    if !(raw_t.0 < raw_t.1) {
        return Err(refuse_unproved(
            "degenerate endpoint-straddling trim-event bracket",
        ));
    }
    let Some(seg_e) = (if is_start { tube.first() } else { tube.last() }) else {
        return Err(ClipRefusal::PartitionAssemblyRefused(
            "missing endpoint tube segment",
        ));
    };

    // 1. Certify an extended parametric Krawczyk tube segment `ext_seg` over `I_ext = [raw_t.0, raw_t.1]`
    //    covering BOTH `t_e` and `t*`, glue it to `seg_e` at `t_e`, verify `ext_seg` owns `root`,
    //    and certify strict monotonicity of `w(t) = y*_m(t) - wall_val` over all of `I_ext`.
    let guess_mid = seg_e.predict(0.5 * (raw_t.0 + raw_t.1));
    let Some(ext_seg) = try_certify_tube_segment(sides, axis, [raw_t.0, raw_t.1], guess_mid) else {
        return Err(refuse_unproved(
            "trim-event bracket straddles sweep endpoint and branch continuation across endpoint failed",
        ));
    };
    if ext_seg.det_jy_sign != seg_e.det_jy_sign {
        return Err(refuse_unproved(
            "extended endpoint tube segment disagreed on Jacobian orientation",
        ));
    }
    let sec_e = seg_e.section_at(t_e);
    let sec_ext = ext_seg.section_at(t_e);
    let hull_e = box3_hull(sec_e, sec_ext);
    let uv_e = pack_uv_box(axis, (t_e, t_e), hull_e);
    if !pieces_interface_continuous(&sides[0], uv_e[0], uv_e[1])
        || !pieces_interface_continuous(&sides[1], uv_e[2], uv_e[3])
    {
        return Err(refuse_unproved(
            "endpoint-straddling trim event meets an uncertified interior knot interface",
        ));
    }
    let glued = box3_contained(sec_e, ext_seg.outer_box)
        || box3_contained(sec_ext, seg_e.outer_box)
        || verify_slice_uniqueness_on_hull(
            sides,
            axis,
            t_e,
            ext_seg.t_interval,
            hull_e,
            ext_seg.c_inv,
        )
        || verify_slice_uniqueness_on_hull(sides, axis, t_e, seg_e.t_interval, hull_e, seg_e.c_inv);
    if !glued {
        return Err(refuse_unproved(
            "could not prove branch gluing across sweep endpoint for straddling trim event",
        ));
    }

    // Confirm `ext_seg` owns the certified root `q*`, tying `w(t*) = 0` strictly to `ext_seg`'s branch.
    let (Some(&bw), Some(&b1), Some(&b2)) = (
        ext_seg.outer_box.get(wsys.wall_y_pos),
        ext_seg.outer_box.get(wsys.q12_to_y[0]),
        ext_seg.outer_box.get(wsys.q12_to_y[1]),
    ) else {
        return Err(ClipRefusal::InvalidInput(
            "wall coordinate index out of bounds",
        ));
    };
    if !(ivl_contained((wsys.wall_val, wsys.wall_val), bw)
        && ivl_contained(root.root_box[1], b1)
        && ivl_contained(root.root_box[2], b2))
    {
        return Err(refuse_unproved(
            "straddling trim event could not be tied to the extended endpoint branch",
        ));
    }

    // Certify strict monotonicity `dw/dt` over ALL of `I_ext = [raw_t.0, raw_t.1]`.
    let Some(slope_bounds) = certify_segment_slope_bounds(sides, axis, &ext_seg) else {
        return Err(refuse_unproved(
            "could not certify branch derivative bounds across straddling endpoint bracket",
        ));
    };
    let Some(&w_slope) = slope_bounds.get(wsys.wall_y_pos) else {
        return Err(ClipRefusal::InvalidInput(
            "wall slope coordinate index out of bounds",
        ));
    };
    let s_mono: i8 = if w_slope.0 > 0.0 {
        1
    } else if w_slope.1 < 0.0 {
        -1
    } else {
        return Err(refuse_unproved(
            "trim coordinate not proved strictly monotone across straddling endpoint bracket",
        ));
    };
    if s_mono != root.crossing_sign {
        return Err(ClipRefusal::PartitionAssemblyRefused(
            "extended endpoint monotonicity sign disagreed with certified crossing sign",
        ));
    }

    // 2. Certify exact sign (or exact zero) of `w(t_e) = y*_m(t_e) - wall_val` at `t_e`.
    let Some(shared_outer) = box3_intersect(ext_seg.outer_box, seg_e.outer_box) else {
        return Err(refuse_unproved(
            "extended and span endpoint tube boxes did not intersect",
        ));
    };
    let ep_sign = certify_endpoint_wall_sign(sides, axis, &ext_seg, shared_outer, t_e, wsys);

    // 3. Deduce exact in-span vs out-of-span existence from monotonicity + endpoint sign.
    match ep_sign {
        EndpointWallSign::ExactZero(y_exact) => {
            // Proved `w(t_e) == 0` on the monotone branch => `t* == t_e` exactly (in `span`).
            let y_box = [
                (y_exact[0], y_exact[0]),
                (y_exact[1], y_exact[1]),
                (y_exact[2], y_exact[2]),
            ];
            Ok(Some(CertifiedTrimEvent {
                wall: wsys.wall,
                t_bracket: [t_e, t_e],
                uv_box: pack_uv_box(axis, (t_e, t_e), y_box),
                crossing_sign: s_mono,
            }))
        }
        EndpointWallSign::Strict(s_e) => {
            if is_start {
                if s_e == s_mono {
                    // `w` monotone with sign `s_mono`, `w(t*) = 0`, `sign(w(t_start)) == s_mono`
                    // => `t* < t_start` strictly outside `span`!
                    Ok(None)
                } else {
                    // `sign(w(t_start)) == -s_mono` => `t* > t_start` strictly inside `span`!
                    if !(raw_t.1 > t_e && raw_t.1 <= span[1]) {
                        return Err(ClipRefusal::PartitionAssemblyRefused(
                            "endpoint sign contradicted root bracket bounds at sweep start",
                        ));
                    }
                    let mut tightened = root.root_box;
                    tightened[0] = (t_e, raw_t.1);
                    Ok(Some(CertifiedTrimEvent {
                        wall: wsys.wall,
                        t_bracket: [t_e, raw_t.1],
                        uv_box: wsys.unpack_uv_box(tightened),
                        crossing_sign: s_mono,
                    }))
                }
            } else if s_e == -s_mono {
                // `w` monotone with sign `s_mono`, `w(t*) = 0`, `sign(w(t_end)) == -s_mono`
                // => `t* > t_end` strictly outside `span`!
                Ok(None)
            } else {
                // `sign(w(t_end)) == s_mono` => `t* < t_end` strictly inside `span`!
                if !(raw_t.0 < t_e && raw_t.0 >= span[0]) {
                    return Err(ClipRefusal::PartitionAssemblyRefused(
                        "endpoint sign contradicted root bracket bounds at sweep end",
                    ));
                }
                let mut tightened = root.root_box;
                tightened[0] = (raw_t.0, t_e);
                Ok(Some(CertifiedTrimEvent {
                    wall: wsys.wall,
                    t_bracket: [raw_t.0, t_e],
                    uv_box: wsys.unpack_uv_box(tightened),
                    crossing_sign: s_mono,
                }))
            }
        }
        EndpointWallSign::Unresolved => Err(refuse_unproved(
            "trim-event bracket straddles sweep endpoint; in-span existence unproved",
        )),
    }
}

/// Certify an outward enclosure `[y'_0, y'_1, y'_2]` of `dy*/dt = -J_y^{-1} ∂_t G`
/// holding at every smooth point of `seg.t_interval` along the branch inside `seg.outer_box`.
fn certify_segment_slope_bounds(
    sides: &[Side; 2],
    axis: SweepAxis,
    seg: &TubeSegment,
) -> Option<Bounds3> {
    let s = axis.index();
    let o = axis.other_indices();
    let uv_box = pack_uv_box(axis, (seg.t_interval[0], seg.t_interval[1]), seg.outer_box);
    let (cjua_b, cjva_b) = deriv_bounds_projected_with_collar(
        &sides[0],
        uv_box[0].0,
        uv_box[0].1,
        uv_box[1].0,
        uv_box[1].1,
        Some(seg.c_inv),
    )?;
    let (cjub_b, cjvb_b) = deriv_bounds_projected_with_collar(
        &sides[1],
        uv_box[2].0,
        uv_box[2].1,
        uv_box[3].0,
        uv_box[3].1,
        Some(seg.c_inv),
    )?;
    let all_cols = [cjua_b, cjva_b, ivl_neg3(cjub_b), ivl_neg3(cjvb_b)];
    let cj_cols = [
        all_cols.get(o[0]).copied()?,
        all_cols.get(o[1]).copied()?,
        all_cols.get(o[2]).copied()?,
    ];
    let c_ds = all_cols.get(s).copied()?;

    let mut c_phi = c_ds;
    for (&yd, col) in seg.y_dot.iter().zip(&cj_cols) {
        for (slot, &ck) in c_phi.iter_mut().zip(col) {
            *slot = ivl_add(*slot, ivl_scale(yd, ck));
        }
    }
    let b = [ivl_mag(c_phi[0]), ivl_mag(c_phi[1]), ivl_mag(c_phi[2])];
    if !b.iter().all(|v| v.is_finite()) {
        return None;
    }
    let m = contraction_from_cj_3x3(cj_cols)?;

    let mut dv = [
        mul_up(2.0, b[0]).max(1e-30),
        mul_up(2.0, b[1]).max(1e-30),
        mul_up(2.0, b[2]).max(1e-30),
    ];
    for _ in 0..MAX_KRAWCZYK_INFLATIONS {
        let mut step = [0.0_f64; 3];
        let mut ok = true;
        for ((st, row), (&b_i, &dv_i)) in step.iter_mut().zip(&m).zip(b.iter().zip(&dv)) {
            let mut sum = 0.0_f64;
            for (&entry, &dv_j) in row.iter().zip(&dv) {
                sum = add_up(sum, mul_up(ivl_mag(entry), dv_j));
            }
            *st = sum;
            if !(sum < mul_dn(0.5, dv_i) && add_up(b_i, sum) < dv_i) {
                ok = false;
            }
        }
        if ok {
            return Some([
                (sub_dn(seg.y_dot[0], dv[0]), add_up(seg.y_dot[0], dv[0])),
                (sub_dn(seg.y_dot[1], dv[1]), add_up(seg.y_dot[1], dv[1])),
                (sub_dn(seg.y_dot[2], dv[2]), add_up(seg.y_dot[2], dv[2])),
            ]);
        }
        for ((slot, &b_i), &st_i) in dv.iter_mut().zip(&b).zip(&step) {
            let need = add_up(b_i, st_i);
            if !need.is_finite() {
                return None;
            }
            if !(st_i < mul_dn(0.5, *slot) && need < *slot) {
                let grown = mul_up(2.0, need).max(mul_up(2.0, st_i));
                if grown > *slot {
                    *slot = grown;
                } else {
                    *slot = mul_up(2.0, *slot);
                }
            }
        }
    }
    None
}

/// Certify the exact sign (or exact zero) of `y*_m(t_e) - wall_val` at `t_e` inside `shared_outer`,
/// using exact Shewchuk-expansion cross-multiplied residuals `W_B X_A - W_A X_B` when available
/// so sub-ULP catastrophic cancellation (e.g. `[-1/2, -2*2^-60, +1/2]` at `t = 1/2`) is resolved
/// without rounding loss.
fn certify_endpoint_wall_sign(
    sides: &[Side; 2],
    axis: SweepAxis,
    ext_seg: &TubeSegment,
    shared_outer: Box3,
    t_e: f64,
    wsys: WallSystem,
) -> EndpointWallSign {
    let pred = ext_seg.predict(t_e);
    let mut y_hat = newton_slice_y(sides, axis, t_e, pred).unwrap_or(pred);

    // Refine `y_hat` by up to 4 Newton steps using exact-expansion residual midpoints (guess only,
    // never trusted without exact zero or Krawczyk certification) so exact rational `f64` roots on
    // rotated non-dyadic weights (e.g. weight 432) snap to 0 ULPs.
    for _ in 0..4 {
        let Some(g_exp) = exact_g_ivl_expansion(sides, axis, t_e, y_hat) else {
            break;
        };
        if g_exp == [(0.0, 0.0); 3] {
            break;
        }
        let Some((c_inv, _)) = slice_preconditioner_and_tangent(sides, axis, t_e, y_hat) else {
            break;
        };
        let g_mid = [
            0.5 * (g_exp[0].0 + g_exp[0].1),
            0.5 * (g_exp[1].0 + g_exp[1].1),
            0.5 * (g_exp[2].0 + g_exp[2].1),
        ];
        let mut next = y_hat;
        let mut max_step = 0.0_f64;
        for (slot, row) in next.iter_mut().zip(&c_inv) {
            let d = dot(*row, g_mid);
            if !d.is_finite() {
                max_step = f64::NAN;
                break;
            }
            *slot -= d;
            max_step = max_step.max(d.abs());
        }
        if !max_step.is_finite() {
            break;
        }
        y_hat = next;
        if max_step == 0.0 {
            break;
        }
    }

    let mut y_wall = y_hat;
    if let Some(slot) = y_wall.get_mut(wsys.wall_y_pos) {
        *slot = wsys.wall_val;
    }

    let g0 = exact_g_ivl_expansion(sides, axis, t_e, y_wall).or_else(|| {
        let uv = pack_uv(axis, t_e, y_wall);
        let pa = eval_ivl_with_collar(&sides[0], uv[0], uv[1])?;
        let pb = eval_ivl_with_collar(&sides[1], uv[2], uv[3])?;
        Some([
            ivl_sub(pa[0], pb[0]),
            ivl_sub(pa[1], pb[1]),
            ivl_sub(pa[2], pb[2]),
        ])
    });
    let Some(g0) = g0 else {
        return EndpointWallSign::Unresolved;
    };

    // Exact algebraic root right at `t_e`: `G(y_wall; t_e) == 0` AND `y_wall ∈ shared_outer`
    // (uniqueness box of our branch) proves `y*(t_e) == y_wall`, hence `w(t_e) == 0` exactly.
    let y_wall_box = [
        (y_wall[0], y_wall[0]),
        (y_wall[1], y_wall[1]),
        (y_wall[2], y_wall[2]),
    ];
    if g0 == [(0.0, 0.0); 3] && box3_contained(y_wall_box, shared_outer) {
        return EndpointWallSign::ExactZero(y_wall);
    }

    // Wall-centered 3×3 Krawczyk displacement proof inside `shared_outer`.
    if let Some((_, k_delta)) = certify_point_slice_3d_with_g0(
        sides,
        axis,
        t_e,
        y_wall,
        g0,
        Some((shared_outer, ext_seg.t_interval)),
    ) {
        if let Some(&kd) = k_delta.get(wsys.wall_y_pos) {
            if kd.0 > 0.0 {
                return EndpointWallSign::Strict(1);
            }
            if kd.1 < 0.0 {
                return EndpointWallSign::Strict(-1);
            }
        }
    }
    EndpointWallSign::Unresolved
}

/// Deduplicate two certified roots of the SAME wall ONLY by mathematical uniqueness proof
/// (`root_a ⊆ uniq_b`, `root_b ⊆ uniq_a`, or verified contraction on `hull(root_a, root_b)`).
fn merge_or_push_root(
    sides: &[Side; 2],
    wsys: WallSystem,
    roots: &mut Vec<Certified3DRoot>,
    cand: Certified3DRoot,
) -> Result<(), ClipRefusal> {
    for existing in roots.iter_mut() {
        let proved_same = box3_contained(cand.root_box, existing.uniq_box)
            || box3_contained(existing.root_box, cand.uniq_box)
            || verify_wall_uniqueness_on_box(
                sides,
                wsys,
                box3_hull(existing.root_box, cand.root_box),
            );
        if proved_same {
            if existing.crossing_sign != cand.crossing_sign {
                return Err(ClipRefusal::PartitionAssemblyRefused(
                    "deduplicated roots disagreed on crossing sign",
                ));
            }
            let Some(inter) = box3_intersect(existing.root_box, cand.root_box) else {
                return Err(ClipRefusal::PartitionAssemblyRefused(
                    "uniquely identified roots had disjoint enclosures",
                ));
            };
            existing.root_box = inter;
            // Retain whichever uniqueness box is larger (both validly hold the unique root).
            if box3_volume_proxy(cand.uniq_box) > box3_volume_proxy(existing.uniq_box) {
                existing.uniq_box = cand.uniq_box;
            }
            return Ok(());
        }
    }
    roots.push(cand);
    Ok(())
}

/// Exhaustively find every root of `H(q) = 0` inside `Q_0 = wsys.initial_q_box(seg)`.
fn solve_wall_on_segment(
    sides: &[Side; 2],
    wsys: WallSystem,
    seg: &TubeSegment,
    tube: &[TubeSegment],
    stats: &mut ClipStats,
) -> Result<Vec<Certified3DRoot>, ClipRefusal> {
    let Some(q0) = wsys.initial_q_box(seg) else {
        return Err(ClipRefusal::InvalidInput(
            "wall system box coordinate index out of bounds",
        ));
    };
    let q_dom_spans = [
        coord_domain_span(sides, wsys.q_to_uv[0]),
        coord_domain_span(sides, wsys.q_to_uv[1]),
        coord_domain_span(sides, wsys.q_to_uv[2]),
    ];

    // Pre-split `q0` at any interior knots of either surface so each initial cell sits on one piece.
    // Use BFS (`VecDeque`) so coarse levels discover simple roots and subtract their uniqueness
    // boxes `U_cert` before fine subdivisions ever spend budget on near-root rounding bands.
    let initial_boxes = split_box3_at_knots(sides, wsys, q0);
    let mut queue: VecDeque<(Box3, usize)> = initial_boxes.into_iter().map(|b| (b, 0)).collect();
    let mut roots: Vec<Certified3DRoot> = Vec::new();
    let mut visits = 0usize;

    let unresolved_t_hull = |current: Box3,
                             remaining: &VecDeque<(Box3, usize)>,
                             found: &[Certified3DRoot]|
     -> [f64; 2] {
        let mut lo = current[0].0;
        let mut hi = current[0].1;
        for (b, _) in remaining {
            if !found.iter().any(|r| box3_contained(*b, r.uniq_box)) {
                lo = lo.min(b[0].0);
                hi = hi.max(b[0].1);
            }
        }
        [lo, hi]
    };

    while let Some((q_box, depth)) = queue.pop_front() {
        if roots.iter().any(|r| box3_contained(q_box, r.uniq_box)) {
            continue;
        }
        if visits >= MAX_EVENT_VISITS {
            return Err(ClipRefusal::UnresolvedTrimEvent {
                wall: wsys.wall,
                t_interval: unresolved_t_hull(q_box, &queue, &roots),
                reason: "subdivision budget exhausted; trim-event coverage unknown",
            });
        }
        visits += 1;
        stats.event_boxes_visited += 1;

        // Tier 1: Exact positive-weight `HIvl` Bernstein per-axis & directional slab exclusion.
        if bernstein_hull_excludes_wall_box(sides, wsys, q_box) {
            continue;
        }

        // Tier 2: Outward MVT normal/residual exclusion & 3×3 Krawczyk exclusion/certification.
        let q_mid = [
            0.5 * (q_box[0].0 + q_box[0].1),
            0.5 * (q_box[1].0 + q_box[1].1),
            0.5 * (q_box[2].0 + q_box[2].1),
        ];
        let q_rad = [
            sub_up(q_mid[0], q_box[0].0).max(sub_up(q_box[0].1, q_mid[0])),
            sub_up(q_mid[1], q_box[1].0).max(sub_up(q_box[1].1, q_mid[1])),
            sub_up(q_mid[2], q_box[2].0).max(sub_up(q_box[2].1, q_mid[2])),
        ];

        let mut handled_by_krawczyk = false;
        let mut sub_remainders: Vec<Box3> = Vec::new();

        if let (Some(h_mid), Some(j_box)) = (
            eval_wall_h_ivl(sides, wsys, q_mid),
            eval_wall_jacobian_ivl(sides, wsys, q_box),
        ) {
            // 2a. Outward MVT exclusion along coordinate axes, residual direction, and surface normals
            //     (handles extrema like `t = c` where `J_H` is singular!).
            if mvt_excludes_wall_box(sides, wsys, q_mid, q_rad, h_mid, j_box) {
                continue;
            }

            // 2b. 3×3 Krawczyk exclusion & root discovery when `J_H(q_mid)` is invertible.
            if let Some(c_mid) = eval_wall_preconditioner(sides, wsys, q_mid) {
                let m_opt = eval_wall_c_jacobian_ivl(sides, wsys, c_mid, q_box)
                    .and_then(contraction_from_cj_3x3)
                    .or_else(|| contraction_3x3(c_mid, j_box));
                if let Some(m) = m_opt {
                    let neg_c_h = ivl_neg3(mat3_mul_ivl3(c_mid, h_mid));
                    let mut k_box = [(0.0, 0.0); 3];
                    let mut disjoint = false;
                    for ((((kb, row), &nc), &qm), &qb) in k_box
                        .iter_mut()
                        .zip(&m)
                        .zip(&neg_c_h)
                        .zip(&q_mid)
                        .zip(&q_box)
                    {
                        let mut sum = 0.0_f64;
                        for (&entry, &rj) in row.iter().zip(&q_rad) {
                            sum = add_up(sum, mul_up(ivl_mag(entry), rj));
                        }
                        let disp = ivl_add(nc, (-sum, sum));
                        *kb = (add_dn(qm, disp.0), add_up(qm, disp.1));
                        if kb.1 < qb.0 || kb.0 > qb.1 {
                            disjoint = true;
                            break;
                        }
                    }
                    if disjoint {
                        continue;
                    }
                }

                // Attempt Newton polish + tight 3×3 Krawczyk root certification + uniqueness-box expansion.
                if let Some(q_star) = newton_wall_3d(sides, wsys, q_mid, q_box, q0) {
                    if let Some(cert) =
                        certify_wall_root_3d(sides, wsys, seg.det_jy_sign, q_star, q0)
                    {
                        let hits_q0 = !box3_disjoint(cert.root_box, q0);
                        // Verify branch ownership across EVERY tube segment overlapping `cert.root_box[0]`:
                        // whatever exact `t* ∈ cert.root_box[0] ∩ span` the root takes, all 3 non-t coords
                        // `(wall_val, q1*, q2*)` lie inside that segment's uniqueness box `outer_box`,
                        // tying the root strictly to our proved branch `γ`.
                        let owned = !hits_q0
                            || tube
                                .iter()
                                .filter(|s| {
                                    !(cert.root_box[0].1 < s.t_interval[0]
                                        || s.t_interval[1] < cert.root_box[0].0)
                                })
                                .all(|s| {
                                    let (Some(&bw), Some(&b1), Some(&b2)) = (
                                        s.outer_box.get(wsys.wall_y_pos),
                                        s.outer_box.get(wsys.q12_to_y[0]),
                                        s.outer_box.get(wsys.q12_to_y[1]),
                                    ) else {
                                        return false;
                                    };
                                    ivl_contained((wsys.wall_val, wsys.wall_val), bw)
                                        && ivl_contained(cert.root_box[1], b1)
                                        && ivl_contained(cert.root_box[2], b2)
                                });
                        if owned {
                            if hits_q0 {
                                merge_or_push_root(sides, wsys, &mut roots, cert)?;
                            }
                            if box3_contained(q_box, cert.uniq_box) {
                                handled_by_krawczyk = true;
                            } else if box3_strict_overlap(q_box, cert.uniq_box) {
                                // Subtract the proved uniqueness box `U_cert` from `q_box` ONLY when
                                // `int(q_box) ∩ int(U_cert) ≠ ∅` (guarantees strict volume reduction
                                // and non-degenerate remainders, never looping on touching faces).
                                sub_remainders = box3_subtract(q_box, cert.uniq_box);
                                handled_by_krawczyk = true;
                            }
                        }
                    }
                }
            }
        }

        if handled_by_krawczyk {
            for rem in sub_remainders {
                if !roots.iter().any(|r| box3_contained(rem, r.uniq_box)) {
                    queue.push_back((rem, depth));
                }
            }
            continue;
        }

        // Tier 3: Subdivide along largest normalized axis, or fail closed at max depth.
        if depth >= MAX_EVENT_DEPTH {
            let reason = if eval_wall_preconditioner(sides, wsys, q_mid).is_none() {
                "tangency or singular boundary-incidence Jacobian"
            } else {
                "unresolved tangency, double root, or precision limit in boundary incidence"
            };
            return Err(ClipRefusal::UnresolvedTrimEvent {
                wall: wsys.wall,
                t_interval: unresolved_t_hull(q_box, &queue, &roots),
                reason,
            });
        }
        let mut best_ax = 0usize;
        let mut best_rel = -1.0_f64;
        for (ax, (&qb, &span_ax)) in q_box.iter().zip(&q_dom_spans).enumerate() {
            let w = sub_up(qb.1, qb.0);
            let rel = w / span_ax;
            if rel > best_rel {
                best_rel = rel;
                best_ax = ax;
            }
        }
        let Some(&(lo, hi)) = q_box.get(best_ax) else {
            return Err(ClipRefusal::UnresolvedTrimEvent {
                wall: wsys.wall,
                t_interval: unresolved_t_hull(q_box, &queue, &roots),
                reason: "subdivision axis index out of bounds",
            });
        };
        let mid = 0.5 * (lo + hi);
        if !(lo < mid && mid < hi) {
            return Err(ClipRefusal::UnresolvedTrimEvent {
                wall: wsys.wall,
                t_interval: unresolved_t_hull(q_box, &queue, &roots),
                reason: "unresolved event reached floating-point resolution limit",
            });
        }
        let mut left = q_box;
        if let Some(slot) = left.get_mut(best_ax) {
            slot.1 = mid;
        }
        let mut right = q_box;
        if let Some(slot) = right.get_mut(best_ax) {
            slot.0 = mid;
        }
        queue.push_back((left, depth + 1));
        queue.push_back((right, depth + 1));
    }

    Ok(roots)
}

/// Split `q0` along any interior knot lines of `sides[0]` and `sides[1]` that fall strictly inside `q0`.
fn split_box3_at_knots(sides: &[Side; 2], wsys: WallSystem, q0: Box3) -> Vec<Box3> {
    let mut boxes = vec![q0];
    for (q_ax, &uv_idx) in wsys.q_to_uv.iter().enumerate() {
        let side = if uv_idx >= 2 { &sides[1] } else { &sides[0] };
        let is_v = uv_idx % 2 == 1;
        let Some(&(q0_lo, q0_hi)) = q0.get(q_ax) else {
            continue;
        };
        let mut knots: Vec<f64> = Vec::new();
        for p in side.pieces() {
            let (k0, k1) = if is_v { (p.v0, p.v1) } else { (p.u0, p.u1) };
            for k in [k0, k1] {
                if k > q0_lo && k < q0_hi {
                    knots.push(k);
                }
            }
        }
        knots.sort_by(f64::total_cmp);
        knots.dedup();
        for k in knots {
            let mut next = Vec::new();
            for b in boxes {
                if let Some(&(b_lo, b_hi)) = b.get(q_ax) {
                    if b_lo < k && k < b_hi {
                        let mut left = b;
                        if let Some(slot) = left.get_mut(q_ax) {
                            slot.1 = k;
                        }
                        let mut right = b;
                        if let Some(slot) = right.get_mut(q_ax) {
                            slot.0 = k;
                        }
                        next.push(left);
                        next.push(right);
                        continue;
                    }
                }
                next.push(b);
            }
            boxes = next;
        }
    }
    boxes
}

/// Exact positive-weight `HIvl` Bernstein per-axis and directional slab hull exclusion
/// for the boundary curve `E(τ)` against the other patch `P(u, v)` on `q_box`.
fn bernstein_hull_excludes_wall_box(sides: &[Side; 2], wsys: WallSystem, q_box: Box3) -> bool {
    let uv_box = wsys.unpack_uv_box(q_box);
    let (wall_surf, wall_axis) = wsys.wall.surface_and_axis();
    let (wall_side, other_side, wall_u, wall_v, other_u, other_v) = if wall_surf == 0 {
        (
            &sides[0], &sides[1], uv_box[0], uv_box[1], uv_box[2], uv_box[3],
        )
    } else {
        (
            &sides[1], &sides[0], uv_box[2], uv_box[3], uv_box[0], uv_box[1],
        )
    };

    // Locate the single owning piece (with collar if applicable) for each side.
    let Some(wall_piece) = single_piece_covering(wall_side, wall_u, wall_v) else {
        return false;
    };
    let Some(other_piece) = single_piece_covering(other_side, other_u, other_v) else {
        return false;
    };

    // Extract exact `HIvl` boundary curve on `wall_piece` at `wall_val` restricted to the free axis.
    let Some(curve_sub) = restrict_piece_slice_hivl(
        wall_piece,
        wall_axis,
        wsys.wall_val,
        if wall_axis == 0 { wall_v } else { wall_u },
    ) else {
        return false;
    };

    // Restrict `other_piece` to its 2D sub-rectangle in exact `HIvl`.
    let Some(patch_sub) = restrict_piece_rect_hivl(other_piece, other_u, other_v) else {
        return false;
    };

    // Per-axis exact outward Cartesian boxes (zero cross-axis error smearing).
    let (Some(box_c), Some(box_p)) = (
        hivl_cartesian_box(&curve_sub),
        hivl_cartesian_box(&patch_sub),
    ) else {
        return false;
    };
    for (&bc, &bp) in box_c.iter().zip(&box_p) {
        if bc.1 < bp.0 || bp.1 < bc.0 {
            return true;
        }
    }

    // Directional slab hull separation (handles arbitrarily rotated/tilted curved surfaces).
    let q_mid = [
        0.5 * (q_box[0].0 + q_box[0].1),
        0.5 * (q_box[1].0 + q_box[1].1),
        0.5 * (q_box[2].0 + q_box[2].1),
    ];
    let uv_mid = wsys.unpack_uv(q_mid);
    let (w_mu, w_mv, o_mu, o_mv) = if wall_surf == 0 {
        (uv_mid[0], uv_mid[1], uv_mid[2], uv_mid[3])
    } else {
        (uv_mid[2], uv_mid[3], uv_mid[0], uv_mid[1])
    };
    let (Some((p_w, ju_w, jv_w)), Some((p_o, ju_o, jv_o))) = (
        eval_approx_with_collar(wall_side, w_mu, w_mv),
        eval_approx_with_collar(other_side, o_mu, o_mv),
    ) else {
        return false;
    };
    let e_tan = if wall_axis == 0 { jv_w } else { ju_w };
    let dirs = [
        cross(ju_o, jv_o),
        cross(ju_w, jv_w),
        cross(e_tan, ju_o),
        cross(e_tan, jv_o),
        sub(p_w, p_o),
    ];
    for d in dirs {
        let len = norm(d);
        if !(len > f64::MIN_POSITIVE && len.is_finite()) {
            continue;
        }
        let dir_u = scale(d, 1.0 / len);
        if !dir_u.iter().all(|v| v.is_finite()) {
            continue;
        }
        if let (Some(sc), Some(sp)) = (
            hivl_slab_range(&curve_sub, dir_u, p_w),
            hivl_slab_range(&patch_sub, dir_u, p_w),
        ) {
            if sc.1 < sp.0 || sp.1 < sc.0 {
                return true;
            }
        }
    }
    false
}

/// Outward MVT exclusion for `H(q_box) = 0` along coordinate axes, residual, and surface normals.
fn mvt_excludes_wall_box(
    sides: &[Side; 2],
    wsys: WallSystem,
    q_mid: [f64; 3],
    q_rad: [f64; 3],
    h_mid: Bounds3,
    j_box: [Bounds3; 3],
) -> bool {
    // Check each coordinate axis first.
    for (k, &hk) in h_mid.iter().enumerate() {
        let mut range = hk;
        for (col, &rj) in j_box.iter().zip(&q_rad) {
            if let Some(&ck) = col.get(k) {
                range = ivl_add(range, ivl_mul(ck, (-rj, rj)));
            }
        }
        if range.0 > 0.0 || range.1 < 0.0 {
            return true;
        }
    }
    let uv_mid = wsys.unpack_uv(q_mid);
    let (Some((pa, jua, jva)), Some((pb, jub, jvb))) = (
        eval_approx_with_collar(&sides[0], uv_mid[0], uv_mid[1]),
        eval_approx_with_collar(&sides[1], uv_mid[2], uv_mid[3]),
    ) else {
        return false;
    };
    let (wall_surf, wall_axis) = wsys.wall.surface_and_axis();
    let (e_tan, other_ju, other_jv) = if wall_surf == 0 {
        (if wall_axis == 0 { jva } else { jua }, jub, jvb)
    } else {
        (if wall_axis == 0 { jvb } else { jub }, jua, jva)
    };
    let raw_dirs = [
        cross(jub, jvb),
        cross(jua, jva),
        cross(e_tan, other_ju),
        cross(e_tan, other_jv),
        sub(pa, pb),
    ];
    for d in raw_dirs {
        let len = norm(d);
        if !(len > f64::MIN_POSITIVE && len.is_finite()) {
            continue;
        }
        let u = scale(d, 1.0 / len);
        let mut range = ivl_dot(u, h_mid);
        for (col, &rj) in j_box.iter().zip(&q_rad) {
            let proj = ivl_dot(u, *col);
            range = ivl_add(range, ivl_mul(proj, (-rj, rj)));
        }
        if range.0 > 0.0 || range.1 < 0.0 {
            return true;
        }
    }
    false
}

fn eval_wall_h_ivl(sides: &[Side; 2], wsys: WallSystem, q: [f64; 3]) -> Option<Bounds3> {
    let uv = wsys.unpack_uv(q);
    let pa = eval_ivl_with_collar(&sides[0], uv[0], uv[1])?;
    let pb = eval_ivl_with_collar(&sides[1], uv[2], uv[3])?;
    Some([
        ivl_sub(pa[0], pb[0]),
        ivl_sub(pa[1], pb[1]),
        ivl_sub(pa[2], pb[2]),
    ])
}

fn coord_domain_span(sides: &[Side; 2], uv_idx: usize) -> f64 {
    let d = if uv_idx >= 2 {
        sides[1].domain()
    } else {
        sides[0].domain()
    };
    let span = if uv_idx % 2 == 0 {
        d[1] - d[0]
    } else {
        d[3] - d[2]
    };
    if span > 0.0 && span.is_finite() {
        span
    } else {
        1.0
    }
}

fn eval_wall_jacobian_ivl(
    sides: &[Side; 2],
    wsys: WallSystem,
    q_box: Box3,
) -> Option<[Bounds3; 3]> {
    eval_wall_projected_jacobian_ivl(sides, wsys, None, q_box)
}

/// Outward enclosure of `C · [J_H(q_box)]` computed by projecting the homogeneous control nets
/// by `c_rows` BEFORE differentiating and taking Bernstein hulls — eliminating coordinate-axis
/// wrapping error on arbitrarily rotated 3D rational surfaces.
fn eval_wall_c_jacobian_ivl(
    sides: &[Side; 2],
    wsys: WallSystem,
    c_rows: [[f64; 3]; 3],
    q_box: Box3,
) -> Option<[Bounds3; 3]> {
    eval_wall_projected_jacobian_ivl(sides, wsys, Some(c_rows), q_box)
}

fn eval_wall_projected_jacobian_ivl(
    sides: &[Side; 2],
    wsys: WallSystem,
    rows: Option<[[f64; 3]; 3]>,
    q_box: Box3,
) -> Option<[Bounds3; 3]> {
    let uv = wsys.unpack_uv_box(q_box);
    let (wall_surf, wall_axis) = wsys.wall.surface_and_axis();
    let (wall_side, other_side, wall_u, wall_v, other_u, other_v) = if wall_surf == 0 {
        (&sides[0], &sides[1], uv[0], uv[1], uv[2], uv[3])
    } else {
        (&sides[1], &sides[0], uv[2], uv[3], uv[0], uv[1])
    };

    // Exact 1D derivative enclosure along the fixed-wall boundary curve `E(τ)` with ZERO
    // artificial widening of the fixed wall coordinate!
    let free_ivl = if wall_axis == 0 { wall_v } else { wall_u };
    let e_deriv = slice_curve_deriv_bounds_projected_with_collar(
        wall_side,
        wall_axis,
        wsys.wall_val,
        free_ivl,
        rows,
    )?;

    // 2D derivative enclosure of the other surface over its box in `q_box`.
    let (other_ju, other_jv) = deriv_bounds_projected_with_collar(
        other_side, other_u.0, other_u.1, other_v.0, other_v.1, rows,
    )?;

    // Assemble the 4 columns `[∂uA P_A, ∂vA P_A, -∂uB P_B, -∂vB P_B]` (optionally left-multiplied by `rows`).
    let zero_b: Bounds3 = [(0.0, 0.0); 3];
    let mut all_cols = [zero_b; 4];
    if wall_surf == 0 {
        let free_idx = usize::from(wall_axis == 0);
        *all_cols.get_mut(free_idx)? = e_deriv;
        all_cols[2] = ivl_neg3(other_ju);
        all_cols[3] = ivl_neg3(other_jv);
    } else {
        let free_idx = if wall_axis == 0 { 3 } else { 2 };
        all_cols[0] = other_ju;
        all_cols[1] = other_jv;
        *all_cols.get_mut(free_idx)? = ivl_neg3(e_deriv);
    }
    Some([
        all_cols.get(wsys.q_to_uv[0]).copied()?,
        all_cols.get(wsys.q_to_uv[1]).copied()?,
        all_cols.get(wsys.q_to_uv[2]).copied()?,
    ])
}

/// Exact outward derivative enclosure `d/dτ P(fixed_val, τ)` (or `C · d/dτ P`) over `free_ivl`,
/// tiling across pieces (with verified `C^0` interior knots and open-boundary collar) and
/// differentiating the exact 1D homogeneous slice curve without widening `fixed_val`.
fn slice_curve_deriv_bounds_projected_with_collar(
    side: &Side,
    fixed_axis: usize,
    fixed_val: f64,
    free_ivl: Ivl,
    rows: Option<[[f64; 3]; 3]>,
) -> Option<Bounds3> {
    if !(fixed_val.is_finite() && ivl_valid(free_ivl) && free_ivl.0 < free_ivl.1) {
        return None;
    }
    let mut uncovered: Vec<Ivl> = vec![free_ivl];
    let mut overlap_count = 0usize;
    let mut out: Bounds3 = [(f64::INFINITY, f64::NEG_INFINITY); 3];

    for pb in side.pieces() {
        let (eu0, eu1, ev0, ev1) = piece_extended_rect(side, pb);
        let (fixed_ok, pe0, pe1, p0, p1) = if fixed_axis == 0 {
            (fixed_val >= eu0 && fixed_val <= eu1, ev0, ev1, pb.v0, pb.v1)
        } else {
            (fixed_val >= ev0 && fixed_val <= ev1, eu0, eu1, pb.u0, pb.u1)
        };
        if !fixed_ok {
            continue;
        }
        let ov0 = free_ivl.0.max(pe0);
        let ov1 = free_ivl.1.min(pe1);
        if !(ov1 > ov0) {
            continue;
        }
        overlap_count += 1;
        if overlap_count > 1 && !side.interior_exact() {
            return None;
        }
        let d_dn = sub_dn(p1, p0);
        let d_up = sub_up(p1, p0);
        if !(d_dn > 0.0 && d_up.is_finite()) {
            return None;
        }
        let inv_d = (div_dn(1.0, d_up), div_up(1.0, d_dn));
        let full_slice = piece_slice_full_hivl(pb, fixed_axis, fixed_val)?;
        let (s0, _) = unclamped_local_param_ivl(ov0, p0, p1)?;
        let (_, s1) = unclamped_local_param_ivl(ov1, p0, p1)?;
        let ds_b = curve_hivl_deriv_bounds_projected(&full_slice, s0, s1, rows)?;
        for (slot, &dsk) in out.iter_mut().zip(&ds_b) {
            let scaled = ivl_mul(inv_d, dsk);
            slot.0 = slot.0.min(scaled.0);
            slot.1 = slot.1.max(scaled.1);
        }
        uncovered = subtract_ivl_1d(&uncovered, (ov0, ov1));
    }
    if overlap_count == 0 || !uncovered.is_empty() {
        return None;
    }
    out.iter().all(|&iv| ivl_valid(iv)).then_some(out)
}

fn subtract_ivl_1d(ivls: &[Ivl], cut: Ivl) -> Vec<Ivl> {
    let mut out = Vec::new();
    for &(a, b) in ivls {
        let lo = a.max(cut.0);
        let hi = b.min(cut.1);
        if !(hi > lo) {
            out.push((a, b));
            continue;
        }
        if a < lo {
            out.push((a, lo));
        }
        if hi < b {
            out.push((hi, b));
        }
    }
    out
}

/// Extract the full `[0, 1]` 1D `HIvl` rational Bézier curve of `piece` at `fixed_axis = fixed_val`.
fn piece_slice_full_hivl(piece: &Piece, fixed_axis: usize, fixed_val: f64) -> Option<Vec<HIvl>> {
    let net = piece_hom_ivls(piece)?;
    let nu = piece.du + 1;
    let nv = piece.dv + 1;
    let fixed_tau = if fixed_axis == 0 {
        unclamped_local_param_ivl(fixed_val, piece.u0, piece.u1)?
    } else {
        unclamped_local_param_ivl(fixed_val, piece.v0, piece.v1)?
    };
    let mut curve = Vec::new();
    if fixed_axis == 0 {
        let mut col = Vec::new();
        for j in 0..nv {
            col.clear();
            for i in 0..nu {
                col.push(*net.get(i * nv + j)?);
            }
            curve.push(casteljau_eval_hivl(&col, fixed_tau)?);
        }
    } else {
        let mut row = Vec::new();
        for i in 0..nu {
            row.clear();
            for j in 0..nv {
                row.push(*net.get(i * nv + j)?);
            }
            curve.push(casteljau_eval_hivl(&row, fixed_tau)?);
        }
    }
    Some(curve)
}

/// Exact degree-elevation by 1 of a 1D interval Bernstein polynomial of length `n` (`degree = n - 1`)
/// to length `n + 1` (`degree = n`), using outward directed arithmetic:
/// `e_i = (i / n) * c_{i-1} + ((n - i) / n) * c_i`.
fn elevate1_scalar_ivl(c: &[Ivl]) -> Option<Vec<Ivl>> {
    let n = c.len();
    if n == 0 {
        return None;
    }
    let nf = n as f64;
    let mut out = Vec::new();
    out.push(*c.first()?);
    for i in 1..n {
        let a = ivl_div((i as f64, i as f64), (nf, nf))?;
        let b = ivl_div(((n - i) as f64, (n - i) as f64), (nf, nf))?;
        let v = ivl_add(ivl_mul(a, *c.get(i - 1)?), ivl_mul(b, *c.get(i)?));
        if !ivl_valid(v) {
            return None;
        }
        out.push(v);
    }
    out.push(*c.last()?);
    Some(out)
}

/// Outward derivative bounds `(∂P/∂s, ∂P/∂t)` (or `(C · ∂P/∂s, C · ∂P/∂t)` when `rows` is `Some(C)`)
/// of rational Bézier `piece` over `[s0, s1] × [t0, t1]`, recentered in BOTH position (`p0`) AND
/// projected derivative (`cd0 = C · d0`):
///
/// ```text
///   C · ∂(X/W) = cd0 + (W * (∂(C · (X - p0*W)) - cd0*W) - (C · (X - p0*W)) * ∂W) / W^2
/// ```
///
/// When `rows` is `Some(C)`, projecting the homogeneous control net BEFORE taking Bernstein
/// bounds eliminates both first-order `O(W' * r)` rational dependency bloat AND coordinate-axis
/// wrapping error on arbitrarily rotated 3D rational surfaces.
fn piece_deriv_bounds_projected(
    piece: &Piece,
    s0: f64,
    s1: f64,
    t0: f64,
    t1: f64,
    rows: Option<[[f64; 3]; 3]>,
) -> Option<(Bounds3, Bounds3)> {
    if !(s0.is_finite() && s1.is_finite() && t0.is_finite() && t1.is_finite() && s1 > s0 && t1 > t0)
    {
        return None;
    }
    let e_mid = piece.evaluate(0.5 * (s0 + s1), 0.5 * (t0 + t1));
    let p0 = e_mid.point;
    let d0_s = match rows {
        Some(c) => [
            dot(c[0], e_mid.ds),
            dot(c[1], e_mid.ds),
            dot(c[2], e_mid.ds),
        ],
        None => e_mid.ds,
    };
    let d0_t = match rows {
        Some(c) => [
            dot(c[0], e_mid.dt),
            dot(c[1], e_mid.dt),
            dot(c[2], e_mid.dt),
        ],
        None => e_mid.dt,
    };
    if !(p0.iter().all(|v| v.is_finite())
        && d0_s.iter().all(|v| v.is_finite())
        && d0_t.iter().all(|v| v.is_finite()))
    {
        return None;
    }

    let raw = piece_hom_ivls(piece)?;
    let nu = piece.du + 1;
    let nv = piece.dv + 1;

    // Recenter homogeneous position `H_rec = (X - p0 * W, W)`, and optionally left-multiply by `rows`.
    let mut rec: Vec<HIvl> = Vec::new();
    for pt in &raw {
        let w = pt[3];
        let mut xyz = [(0.0, 0.0); 3];
        for ((slot, &hk), &pk) in xyz.iter_mut().zip(pt.iter().take(3)).zip(&p0) {
            let shifted = if hk.0 == hk.1 && w.0 == w.1 {
                exact_hom_recenter(hk.0, pk, w.0).unwrap_or_else(|| ivl_sub(hk, ivl_scale(pk, w)))
            } else {
                ivl_sub(hk, ivl_scale(pk, w))
            };
            if !ivl_valid(shifted) {
                return None;
            }
            *slot = shifted;
        }
        let proj = match rows {
            Some(c) => mat3_mul_ivl3(c, xyz),
            None => xyz,
        };
        if !proj.iter().all(|&iv| ivl_valid(iv)) {
            return None;
        }
        rec.push([proj[0], proj[1], proj[2], w]);
    }

    let sub_h = restrict2_hivl(&rec, nu, nv, s0, s1, t0, t1)?;
    let mut w_lo = f64::INFINITY;
    let mut w_hi = f64::NEG_INFINITY;
    let mut x_rng = [(f64::INFINITY, f64::NEG_INFINITY); 3];
    for pt in &sub_h {
        w_lo = w_lo.min(pt[3].0);
        w_hi = w_hi.max(pt[3].1);
        for (slot, &iv) in x_rng.iter_mut().zip(pt.iter().take(3)) {
            slot.0 = slot.0.min(iv.0);
            slot.1 = slot.1.max(iv.1);
        }
    }
    if !(w_lo > 0.0 && w_hi.is_finite()) {
        return None;
    }
    let w_ivl = (w_lo, w_hi);
    let w2_ivl = ivl_mul(w_ivl, w_ivl);
    if !(w2_ivl.0 > 0.0 && w2_ivl.1.is_finite()) {
        return None;
    }

    // Compute ∂P/∂s (`dir = 0`) and ∂P/∂t (`dir = 1`) using derivative recentering.
    let deriv_dir = |dir: usize, d0: V3| -> Option<Bounds3> {
        let deg_u = if dir == 0 { piece.du } else { piece.dv };
        if deg_u == 0 {
            return Some([(0.0, 0.0); 3]);
        }
        let deg = deg_u as f64;
        // Build `R = elev(∂(X - p0*W)) - d0 * W` of size `nu × nv`, and `∂W` of degree `deg - 1`.
        let mut r_net = vec![[(0.0, 0.0); 4]; nu * nv];
        let dw_rng = if dir == 0 {
            let mut dw_net = vec![[(0.0, 0.0); 4]; piece.du * nv];
            for j in 0..nv {
                for c in 0..3 {
                    let mut diff_col = Vec::new();
                    for i in 0..piece.du {
                        let a = *rec.get(i * nv + j)?.get(c)?;
                        let b = *rec.get((i + 1) * nv + j)?.get(c)?;
                        diff_col.push(ivl_scale(deg, ivl_sub(b, a)));
                    }
                    let elev = elevate1_scalar_ivl(&diff_col)?;
                    for (i, &ev) in elev.iter().enumerate() {
                        let w_ij = rec.get(i * nv + j)?[3];
                        let residual = ivl_sub(ev, ivl_scale(*d0.get(c)?, w_ij));
                        if !ivl_valid(residual) {
                            return None;
                        }
                        *r_net.get_mut(i * nv + j)?.get_mut(c)? = residual;
                    }
                }
                for i in 0..piece.du {
                    let wa = rec.get(i * nv + j)?[3];
                    let wb = rec.get((i + 1) * nv + j)?[3];
                    dw_net.get_mut(i * nv + j)?[3] = ivl_scale(deg, ivl_sub(wb, wa));
                }
            }
            let sub_dw = restrict2_hivl(&dw_net, piece.du, nv, s0, s1, t0, t1)?;
            let mut rng = (f64::INFINITY, f64::NEG_INFINITY);
            for pt in &sub_dw {
                rng.0 = rng.0.min(pt[3].0);
                rng.1 = rng.1.max(pt[3].1);
            }
            rng
        } else {
            let mut dw_net = vec![[(0.0, 0.0); 4]; nu * piece.dv];
            for i in 0..nu {
                for c in 0..3 {
                    let mut diff_row = Vec::new();
                    for j in 0..piece.dv {
                        let a = *rec.get(i * nv + j)?.get(c)?;
                        let b = *rec.get(i * nv + j + 1)?.get(c)?;
                        diff_row.push(ivl_scale(deg, ivl_sub(b, a)));
                    }
                    let elev = elevate1_scalar_ivl(&diff_row)?;
                    for (j, &ev) in elev.iter().enumerate() {
                        let w_ij = rec.get(i * nv + j)?[3];
                        let residual = ivl_sub(ev, ivl_scale(*d0.get(c)?, w_ij));
                        if !ivl_valid(residual) {
                            return None;
                        }
                        *r_net.get_mut(i * nv + j)?.get_mut(c)? = residual;
                    }
                }
                for j in 0..piece.dv {
                    let wa = rec.get(i * nv + j)?[3];
                    let wb = rec.get(i * nv + j + 1)?[3];
                    dw_net.get_mut(i * piece.dv + j)?[3] = ivl_scale(deg, ivl_sub(wb, wa));
                }
            }
            let sub_dw = restrict2_hivl(&dw_net, nu, piece.dv, s0, s1, t0, t1)?;
            let mut rng = (f64::INFINITY, f64::NEG_INFINITY);
            for pt in &sub_dw {
                rng.0 = rng.0.min(pt[3].0);
                rng.1 = rng.1.max(pt[3].1);
            }
            rng
        };

        let sub_r = restrict2_hivl(&r_net, nu, nv, s0, s1, t0, t1)?;
        let mut r_rng = [(f64::INFINITY, f64::NEG_INFINITY); 3];
        for pt in &sub_r {
            for (slot, &iv) in r_rng.iter_mut().zip(pt.iter().take(3)) {
                slot.0 = slot.0.min(iv.0);
                slot.1 = slot.1.max(iv.1);
            }
        }
        let mut out = [(0.0, 0.0); 3];
        for (((slot, &rk), &xk), &d0k) in out.iter_mut().zip(&r_rng).zip(&x_rng).zip(&d0) {
            let num = ivl_sub(ivl_mul(rk, w_ivl), ivl_mul(xk, dw_rng));
            let delta = ivl_div(num, w2_ivl)?;
            let val = ivl_add((d0k, d0k), delta);
            if !ivl_valid(val) {
                return None;
            }
            *slot = val;
        }
        Some(out)
    };

    Some((deriv_dir(0, d0_s)?, deriv_dir(1, d0_t)?))
}

/// Outward derivative bounds `d/ds (X(s)/W(s))` (or `C · d/ds (X/W)` when `rows` is `Some(C)`)
/// of a 1D `HIvl` rational Bézier curve over `[s0, s1]`, recentered in BOTH position `p0` and
/// projected derivative `cd0` to eliminate `O(W' * r)` dependency bloat and 3D rotation wrapping.
fn curve_hivl_deriv_bounds_projected(
    curve: &[HIvl],
    s0: f64,
    s1: f64,
    rows: Option<[[f64; 3]; 3]>,
) -> Option<Bounds3> {
    let n = curve.len().checked_sub(1)?;
    if n == 0 {
        return Some([(0.0, 0.0); 3]);
    }
    let s_mid = 0.5 * (s0 + s1);
    let h_mid = casteljau_eval_hivl(curve, (s_mid, s_mid))?;
    if !(h_mid[3].0 > 0.0 && h_mid[3].1.is_finite()) {
        return None;
    }
    let w_mid = 0.5 * (h_mid[3].0 + h_mid[3].1);
    let p0: V3 = [
        0.5 * (h_mid[0].0 + h_mid[0].1) / w_mid,
        0.5 * (h_mid[1].0 + h_mid[1].1) / w_mid,
        0.5 * (h_mid[2].0 + h_mid[2].1) / w_mid,
    ];
    if !p0.iter().all(|v| v.is_finite()) {
        return None;
    }

    // Recenter homogeneous coordinates at `p0`, and optionally left-multiply by `rows`.
    let mut rec_net: Vec<HIvl> = Vec::new();
    for pt in curve {
        let w = pt[3];
        let mut xyz = [(0.0, 0.0); 3];
        for ((slot, &hk), &pk) in xyz.iter_mut().zip(pt.iter().take(3)).zip(&p0) {
            let shifted = if hk.0 == hk.1 && w.0 == w.1 {
                exact_hom_recenter(hk.0, pk, w.0).unwrap_or_else(|| ivl_sub(hk, ivl_scale(pk, w)))
            } else {
                ivl_sub(hk, ivl_scale(pk, w))
            };
            if !ivl_valid(shifted) {
                return None;
            }
            *slot = shifted;
        }
        let proj = match rows {
            Some(c) => mat3_mul_ivl3(c, xyz),
            None => xyz,
        };
        if !proj.iter().all(|&iv| ivl_valid(iv)) {
            return None;
        }
        rec_net.push([proj[0], proj[1], proj[2], w]);
    }

    let sub_h = restrict1_hivl(&rec_net, s0, s1)?;
    let mut w_lo = f64::INFINITY;
    let mut w_hi = f64::NEG_INFINITY;
    let mut x_rng = [(f64::INFINITY, f64::NEG_INFINITY); 3];
    for pt in &sub_h {
        w_lo = w_lo.min(pt[3].0);
        w_hi = w_hi.max(pt[3].1);
        for (slot, &iv) in x_rng.iter_mut().zip(pt.iter().take(3)) {
            slot.0 = slot.0.min(iv.0);
            slot.1 = slot.1.max(iv.1);
        }
    }
    if !(w_lo > 0.0 && w_hi.is_finite()) {
        return None;
    }
    let w_ivl = (w_lo, w_hi);
    let w2_ivl = ivl_mul(w_ivl, w_ivl);
    if !(w2_ivl.0 > 0.0 && w2_ivl.1.is_finite()) {
        return None;
    }

    // Form exact homogeneous derivative net `d_net` and evaluate approximate midpoint derivative `d0`.
    let deg = n as f64;
    let mut d_net: Vec<HIvl> = Vec::new();
    for pair in rec_net.windows(2) {
        let [a, b] = pair else { continue };
        d_net.push([
            ivl_scale(deg, ivl_sub(b[0], a[0])),
            ivl_scale(deg, ivl_sub(b[1], a[1])),
            ivl_scale(deg, ivl_sub(b[2], a[2])),
            ivl_scale(deg, ivl_sub(b[3], a[3])),
        ]);
    }
    let d_mid = casteljau_eval_hivl(&d_net, (s_mid, s_mid))?;
    let d0: V3 = [
        0.5 * (d_mid[0].0 + d_mid[0].1) / w_mid,
        0.5 * (d_mid[1].0 + d_mid[1].1) / w_mid,
        0.5 * (d_mid[2].0 + d_mid[2].1) / w_mid,
    ];
    if !d0.iter().all(|v| v.is_finite()) {
        return None;
    }

    // Build recentered derivative residual `R = elev(d_net_xyz) - d0 * W` of degree `n`.
    let mut r_net = vec![[(0.0, 0.0); 4]; n + 1];
    for c in 0..3 {
        let mut d_col = Vec::new();
        for pt in &d_net {
            d_col.push(*pt.get(c)?);
        }
        let elev = elevate1_scalar_ivl(&d_col)?;
        for (i, &ev) in elev.iter().enumerate() {
            let w_i = rec_net.get(i)?[3];
            let residual = ivl_sub(ev, ivl_scale(*d0.get(c)?, w_i));
            if !ivl_valid(residual) {
                return None;
            }
            *r_net.get_mut(i)?.get_mut(c)? = residual;
        }
    }
    let sub_r = restrict1_hivl(&r_net, s0, s1)?;
    let sub_d = restrict1_hivl(&d_net, s0, s1)?;
    let mut r_rng = [(f64::INFINITY, f64::NEG_INFINITY); 3];
    for pt in &sub_r {
        for (slot, &iv) in r_rng.iter_mut().zip(pt.iter().take(3)) {
            slot.0 = slot.0.min(iv.0);
            slot.1 = slot.1.max(iv.1);
        }
    }
    let mut dw_rng = (f64::INFINITY, f64::NEG_INFINITY);
    for pt in &sub_d {
        dw_rng = (dw_rng.0.min(pt[3].0), dw_rng.1.max(pt[3].1));
    }
    let mut out = [(0.0, 0.0); 3];
    for (((slot, &rk), &xk), &d0k) in out.iter_mut().zip(&r_rng).zip(&x_rng).zip(&d0) {
        let num = ivl_sub(ivl_mul(rk, w_ivl), ivl_mul(xk, dw_rng));
        let delta = ivl_div(num, w2_ivl)?;
        let val = ivl_add((d0k, d0k), delta);
        if !ivl_valid(val) {
            return None;
        }
        *slot = val;
    }
    Some(out)
}

fn eval_wall_preconditioner(
    sides: &[Side; 2],
    wsys: WallSystem,
    q: [f64; 3],
) -> Option<[[f64; 3]; 3]> {
    let uv = wsys.unpack_uv(q);
    let (_, jua, jva) = eval_approx_with_collar(&sides[0], uv[0], uv[1])?;
    let (_, jub, jvb) = eval_approx_with_collar(&sides[1], uv[2], uv[3])?;
    let all_cols = [jua, jva, scale(jub, -1.0), scale(jvb, -1.0)];
    let cols = [
        all_cols.get(wsys.q_to_uv[0]).copied()?,
        all_cols.get(wsys.q_to_uv[1]).copied()?,
        all_cols.get(wsys.q_to_uv[2]).copied()?,
    ];
    invert_3x3(cols)
}

/// Numerical 3×3 Newton polish for `H(q) = 0` from `q_init` (guess only; never trusted).
fn newton_wall_3d(
    sides: &[Side; 2],
    wsys: WallSystem,
    q_init: [f64; 3],
    q_box: Box3,
    q0: Box3,
) -> Option<[f64; 3]> {
    let mut q = q_init;
    // Allow Newton to move slightly past `q_box` (to catch roots right on a dyadic split face),
    // staying within a modest padded margin around `q0`.
    let pad = [
        0.5 * (q_box[0].1 - q_box[0].0).max(1e-9),
        0.5 * (q_box[1].1 - q_box[1].0).max(1e-9),
        0.5 * (q_box[2].1 - q_box[2].0).max(1e-9),
    ];
    let lim = [
        (q0[0].0 - pad[0], q0[0].1 + pad[0]),
        (q0[1].0 - pad[1], q0[1].1 + pad[1]),
        (q0[2].0 - pad[2], q0[2].1 + pad[2]),
    ];
    for _ in 0..MAX_NEWTON_ITERS {
        let uv = wsys.unpack_uv(q);
        let (pa, jua, jva) = eval_approx_with_collar(&sides[0], uv[0], uv[1])?;
        let (pb, jub, jvb) = eval_approx_with_collar(&sides[1], uv[2], uv[3])?;
        let res = sub(pa, pb);
        let all_cols = [jua, jva, scale(jub, -1.0), scale(jvb, -1.0)];
        let cols = [
            all_cols.get(wsys.q_to_uv[0]).copied()?,
            all_cols.get(wsys.q_to_uv[1]).copied()?,
            all_cols.get(wsys.q_to_uv[2]).copied()?,
        ];
        let c_inv = invert_3x3(cols)?;
        let mut max_step = 0.0_f64;
        for ((slot, row), &lim_i) in q.iter_mut().zip(&c_inv).zip(&lim) {
            let delta = dot(*row, res);
            if !delta.is_finite() {
                return None;
            }
            let nv = *slot - delta;
            if !(nv.is_finite() && nv >= lim_i.0 && nv <= lim_i.1) {
                return None;
            }
            *slot = nv;
            max_step = max_step.max(delta.abs());
        }
        if max_step <= 4.0 * f64::EPSILON {
            break;
        }
    }
    Some(q)
}

/// Certify a simple root `K_cert` around `q_star` via 3×3 Krawczyk contraction, prove its
/// crossing sign via `(-1)^(m+1) * sign(det C_H) * sign(det J_y)`, and expand a certified
/// uniqueness box `U_cert ⊇ K_cert`.
fn certify_wall_root_3d(
    sides: &[Side; 2],
    wsys: WallSystem,
    det_jy_sign: i8,
    q_star: [f64; 3],
    q0: Box3,
) -> Option<Certified3DRoot> {
    let c_inv = eval_wall_preconditioner(sides, wsys, q_star)?;
    let det_jh_sign = det_3x3_sign(c_inv)?;
    let h0 = eval_wall_h_ivl(sides, wsys, q_star)?;
    let neg_c_h0 = ivl_neg3(mat3_mul_ivl3(c_inv, h0));
    let r0 = [
        ivl_mag(neg_c_h0[0]),
        ivl_mag(neg_c_h0[1]),
        ivl_mag(neg_c_h0[2]),
    ];
    if !r0.iter().all(|v| v.is_finite()) {
        return None;
    }

    let mut rad = [0.0_f64; 3];
    for (slot, (&r0_i, &qs)) in rad.iter_mut().zip(r0.iter().zip(&q_star)) {
        let floor = mul_up(4.0 * f64::EPSILON, qs.abs().max(1.0)).max(1e-16);
        *slot = mul_up(1.5, r0_i).max(floor);
    }

    let mut certified: Option<(Box3, [f64; 3])> = None;
    for _ in 0..MAX_KRAWCZYK_INFLATIONS {
        let mut box_q = [(0.0, 0.0); 3];
        for (slot, (&qs, &r)) in box_q.iter_mut().zip(q_star.iter().zip(&rad)) {
            let lo = sub_dn(qs, r);
            let hi = add_up(qs, r);
            if !(lo.is_finite() && hi.is_finite() && lo < hi) {
                return None;
            }
            *slot = (lo, hi);
        }
        let cj_box = eval_wall_c_jacobian_ivl(sides, wsys, c_inv, box_q)?;
        let m = contraction_from_cj_3x3(cj_box)?;
        let mut step = [0.0_f64; 3];
        let mut ok = true;
        let mut tight = [(0.0, 0.0); 3];
        for (((((st, tb), row), (&rad_i, &r0_i)), (&nch_i, &qs_i)), &bq_i) in step
            .iter_mut()
            .zip(&mut tight)
            .zip(&m)
            .zip(rad.iter().zip(&r0))
            .zip(neg_c_h0.iter().zip(&q_star))
            .zip(&box_q)
        {
            let mut sum = 0.0_f64;
            for (&entry, &rj) in row.iter().zip(&rad) {
                sum = add_up(sum, mul_up(ivl_mag(entry), rj));
            }
            *st = sum;
            if !(sum < mul_dn(0.5, rad_i) && add_up(r0_i, sum) < rad_i) {
                ok = false;
            }
            let disp = ivl_add(nch_i, (-sum, sum));
            *tb = (
                add_dn(qs_i, disp.0).max(bq_i.0),
                add_up(qs_i, disp.1).min(bq_i.1),
            );
        }
        if ok {
            certified = Some((tight, rad));
            break;
        }
        // Only inflate components that failed contraction/self-mapping; keep already-tight axes
        // untouched so anisotropic systems (e.g. `rad[0] ~ 1e-6, rad[2] ~ 1e-12`) do not blow up.
        for ((r_slot, &r0_i), &st_i) in rad.iter_mut().zip(&r0).zip(&step) {
            let need = add_up(r0_i, st_i);
            if !need.is_finite() {
                return None;
            }
            if !(st_i < mul_dn(0.5, *r_slot) && need < *r_slot) {
                let grown = mul_up(1.5, need).max(mul_up(2.0, st_i));
                if grown > *r_slot {
                    *r_slot = grown;
                } else {
                    *r_slot = mul_up(2.0, *r_slot);
                }
            }
        }
    }

    let (root_box, cert_rad) = certified?;

    // Expand a certified uniqueness box `U_cert ⊇ K_cert` around `q_star` where
    // `||I - C [J_H(U_cert)]||_u < 0.85` (proving at most one root anywhere in `U_cert`).
    let mut u_rad = cert_rad;
    let mut uniq_box = [
        (sub_dn(q_star[0], u_rad[0]), add_up(q_star[0], u_rad[0])),
        (sub_dn(q_star[1], u_rad[1]), add_up(q_star[1], u_rad[1])),
        (sub_dn(q_star[2], u_rad[2]), add_up(q_star[2], u_rad[2])),
    ];
    let max_u_rad = [
        sub_up(q0[0].1, q0[0].0).max(cert_rad[0]),
        sub_up(q0[1].1, q0[1].0).max(cert_rad[1]),
        sub_up(q0[2].1, q0[2].0).max(cert_rad[2]),
    ];

    // Grow uniformly first, then per-axis.
    for _ in 0..MAX_UNIQ_EXPANSIONS {
        let trial = [
            mul_up(2.0, u_rad[0]).min(max_u_rad[0]),
            mul_up(2.0, u_rad[1]).min(max_u_rad[1]),
            mul_up(2.0, u_rad[2]).min(max_u_rad[2]),
        ];
        if trial == u_rad {
            break;
        }
        let trial_box = [
            (sub_dn(q_star[0], trial[0]), add_up(q_star[0], trial[0])),
            (sub_dn(q_star[1], trial[1]), add_up(q_star[1], trial[1])),
            (sub_dn(q_star[2], trial[2]), add_up(q_star[2], trial[2])),
        ];
        if check_wall_contraction_on_box(sides, wsys, c_inv, trial_box, trial, 0.85) {
            u_rad = trial;
            uniq_box = trial_box;
        } else {
            break;
        }
    }
    for ax in 0..3 {
        for _ in 0..16 {
            let mut trial = u_rad;
            let (Some(&cur_r), Some(&max_r)) = (trial.get(ax), max_u_rad.get(ax)) else {
                break;
            };
            let next_r = mul_up(2.0, cur_r).min(max_r);
            if !(next_r > cur_r) {
                break;
            }
            if let Some(slot) = trial.get_mut(ax) {
                *slot = next_r;
            }
            let trial_box = [
                (sub_dn(q_star[0], trial[0]), add_up(q_star[0], trial[0])),
                (sub_dn(q_star[1], trial[1]), add_up(q_star[1], trial[1])),
                (sub_dn(q_star[2], trial[2]), add_up(q_star[2], trial[2])),
            ];
            if check_wall_contraction_on_box(sides, wsys, c_inv, trial_box, trial, 0.85) {
                u_rad = trial;
                uniq_box = trial_box;
            } else {
                break;
            }
        }
    }

    // Crossing sign: `dw/dt = (-1)^(m+1) * det(J_H) / det(J_y)`.
    let parity: i8 = if (wsys.wall_y_pos + 1) % 2 == 0 {
        1
    } else {
        -1
    };
    let crossing_sign = parity * det_jh_sign * det_jy_sign;
    Some(Certified3DRoot {
        root_box,
        uniq_box,
        crossing_sign,
    })
}

fn check_wall_contraction_on_box(
    sides: &[Side; 2],
    wsys: WallSystem,
    c_inv: [[f64; 3]; 3],
    box_q: Box3,
    weights: [f64; 3],
    limit: f64,
) -> bool {
    let Some(cj_box) = eval_wall_c_jacobian_ivl(sides, wsys, c_inv, box_q) else {
        return false;
    };
    let Some(m) = contraction_from_cj_3x3(cj_box) else {
        return false;
    };
    m.iter().zip(&weights).all(|(row, &w_i)| {
        let sum = row
            .iter()
            .zip(&weights)
            .fold(0.0_f64, |acc, (&entry, &w_j)| {
                add_up(acc, mul_up(ivl_mag(entry), w_j))
            });
        sum < mul_dn(limit, w_i)
    })
}

fn verify_wall_uniqueness_on_box(sides: &[Side; 2], wsys: WallSystem, box_q: Box3) -> bool {
    let q_mid = [
        0.5 * (box_q[0].0 + box_q[0].1),
        0.5 * (box_q[1].0 + box_q[1].1),
        0.5 * (box_q[2].0 + box_q[2].1),
    ];
    let Some(c_inv) = eval_wall_preconditioner(sides, wsys, q_mid) else {
        return false;
    };
    let weights = [
        sub_up(box_q[0].1, box_q[0].0).max(1e-18),
        sub_up(box_q[1].1, box_q[1].0).max(1e-18),
        sub_up(box_q[2].1, box_q[2].0).max(1e-18),
    ];
    check_wall_contraction_on_box(sides, wsys, c_inv, box_q, weights, 0.95)
}

// ============================================================================
// Engine 3: Certified Open-Gap Signs (Point-Slice + Wall-Centered Displacement)
// ============================================================================

/// Certify every active trim wall's strict sign (`-1` or `+1`) at `probe_t` and classify the gap.
fn certify_gap_at_probe(
    sides: &[Side; 2],
    trims: &[TrimRect; 2],
    axis: SweepAxis,
    seg: &TubeSegment,
    probe_t: f64,
    active_walls: &[TrimWall],
    t_bounds: [f64; 2],
) -> Result<(GapLabel, [Ivl; 4], [i8; 8]), ClipRefusal> {
    let pred = seg.predict(probe_t);
    let y_hat = newton_slice_y(sides, axis, probe_t, pred).unwrap_or(pred);
    let (y_box, _) = certify_point_slice_3d(
        sides,
        axis,
        probe_t,
        y_hat,
        Some((seg.outer_box, seg.t_interval)),
    )
    .ok_or(ClipRefusal::UnresolvedGapSign {
        t_bounds,
        reason: "point-slice Krawczyk failed to certify branch point at gap probe",
    })?;
    let uv_box = pack_uv_box(axis, (probe_t, probe_t), y_box);
    let o = axis.other_indices();

    let mut signs = [0i8; 8];
    let mut all_inside = true;

    for &wall in active_walls {
        let coord = wall.coord_index();
        let wv = wall.value(trims);
        let Some(&ivl) = uv_box.get(coord) else {
            return Err(ClipRefusal::UnresolvedGapSign {
                t_bounds,
                reason: "wall coordinate index out of bounds",
            });
        };
        let mut s = if ivl.0 > wv {
            1
        } else if ivl.1 < wv {
            -1
        } else {
            0
        };

        // Wall-centered 3×3 Krawczyk displacement proof when `uv_box[coord]` straddles `wv`
        // (eliminates `0.5 + tiny` binary64 ULP loss by centering displacement `Δ` at `0.0`,
        // falling back to exact-expansion cross-multiplied `W_B X_A - W_A X_B` on cancellation).
        if s == 0 {
            if let Some(y_pos) = o.iter().position(|&idx| idx == coord) {
                let mut y_wall = y_hat;
                if let Some(slot) = y_wall.get_mut(y_pos) {
                    *slot = wv;
                }
                let kd_opt = certify_point_slice_3d(
                    sides,
                    axis,
                    probe_t,
                    y_wall,
                    Some((seg.outer_box, seg.t_interval)),
                )
                .and_then(|(_, kd)| kd.get(y_pos).copied());
                let resolved_std = kd_opt.filter(|kd| kd.0 > 0.0 || kd.1 < 0.0);
                let resolved = resolved_std.or_else(|| {
                    let g_exp = exact_g_ivl_expansion(sides, axis, probe_t, y_wall)?;
                    certify_point_slice_3d_with_g0(
                        sides,
                        axis,
                        probe_t,
                        y_wall,
                        g_exp,
                        Some((seg.outer_box, seg.t_interval)),
                    )
                    .and_then(|(_, kd)| kd.get(y_pos).copied())
                });
                if let Some(kd) = resolved {
                    if kd.0 > 0.0 {
                        s = 1;
                    } else if kd.1 < 0.0 {
                        s = -1;
                    }
                }
            }
        }

        if s == 0 {
            return Err(ClipRefusal::UnresolvedGapSign {
                t_bounds,
                reason: "could not certify strict trim sign at open-gap probe",
            });
        }
        if let Some(slot) = signs.get_mut(wall_index(wall)) {
            *slot = s;
        }
        if s != wall.inside_sign() {
            all_inside = false;
        }
    }

    let label = if all_inside {
        GapLabel::ExactInside
    } else {
        GapLabel::Outside
    };
    Ok((label, uv_box, signs))
}

// ============================================================================
// Collar-Aware Exact Evaluations, Derivatives, and `HIvl` Bernstein Helpers
// ============================================================================

fn piece_extended_rect(side: &Side, pb: &Piece) -> Rect2 {
    let d = side.domain();
    let closed = side.closed();
    let cu = COLLAR_FRAC * (pb.u1 - pb.u0);
    let cv = COLLAR_FRAC * (pb.v1 - pb.v0);
    let u0 = if !closed[0] && pb.u0 == d[0] {
        sub_dn(pb.u0, cu)
    } else {
        pb.u0
    };
    let u1 = if !closed[0] && pb.u1 == d[1] {
        add_up(pb.u1, cu)
    } else {
        pb.u1
    };
    let v0 = if !closed[1] && pb.v0 == d[2] {
        sub_dn(pb.v0, cv)
    } else {
        pb.v0
    };
    let v1 = if !closed[1] && pb.v1 == d[3] {
        add_up(pb.v1, cv)
    } else {
        pb.v1
    };
    (u0, u1, v0, v1)
}

fn single_piece_covering(side: &Side, u_ivl: Ivl, v_ivl: Ivl) -> Option<&Piece> {
    let mut found: Option<&Piece> = None;
    let mut count = 0usize;
    for pb in side.pieces() {
        let (eu0, eu1, ev0, ev1) = piece_extended_rect(side, pb);
        if u_ivl.0 >= eu0 && u_ivl.1 <= eu1 && v_ivl.0 >= ev0 && v_ivl.1 <= ev1 {
            if found.is_none() {
                found = Some(pb);
            }
            count += 1;
        }
    }
    if count > 1 && !side.interior_exact() {
        return None;
    }
    found
}

/// Approximate evaluation with boundary collar support (for Newton / preconditioners only).
fn eval_approx_with_collar(side: &Side, u: f64, v: f64) -> Option<(V3, V3, V3)> {
    if !(u.is_finite() && v.is_finite()) {
        return None;
    }
    let d = side.domain();
    let mut uw = u;
    let mut vw = v;
    if let Some(su) = side.can_wrap_axis(0) {
        if uw < d[0] {
            uw += su;
        } else if uw > d[1] {
            uw -= su;
        }
    }
    if let Some(sv) = side.can_wrap_axis(1) {
        if vw < d[2] {
            vw += sv;
        } else if vw > d[3] {
            vw -= sv;
        }
    }
    for pb in side.pieces() {
        let (eu0, eu1, ev0, ev1) = piece_extended_rect(side, pb);
        if uw >= eu0 && uw <= eu1 && vw >= ev0 && vw <= ev1 {
            let du = pb.u1 - pb.u0;
            let dv = pb.v1 - pb.v0;
            if !(du > 0.0 && dv > 0.0 && du.is_finite() && dv.is_finite()) {
                return None;
            }
            let e = pb.evaluate((uw - pb.u0) / du, (vw - pb.v0) / dv);
            let ju = scale(e.ds, 1.0 / du);
            let jv = scale(e.dt, 1.0 / dv);
            if e.point.iter().all(|x| x.is_finite())
                && ju.iter().all(|x| x.is_finite())
                && jv.iter().all(|x| x.is_finite())
            {
                return Some((e.point, ju, jv));
            }
        }
    }
    None
}

/// Outward directed interval evaluation of `P(u, v)` at exact `(u, v)`, supporting verified
/// periodic wrapping and small analytic collars on open boundary pieces.
fn eval_ivl_with_collar(side: &Side, u: f64, v: f64) -> Option<Bounds3> {
    if !(u.is_finite() && v.is_finite()) {
        return None;
    }
    let d = side.domain();
    let uw = if u >= d[0] && u <= d[1] {
        (u, u)
    } else if let Some(su) = side.can_wrap_axis(0) {
        if u < d[0] {
            (add_dn(u, su), add_up(u, su))
        } else {
            (sub_dn(u, su), sub_up(u, su))
        }
    } else {
        (u, u)
    };
    let vw = if v >= d[2] && v <= d[3] {
        (v, v)
    } else if let Some(sv) = side.can_wrap_axis(1) {
        if v < d[2] {
            (add_dn(v, sv), add_up(v, sv))
        } else {
            (sub_dn(v, sv), sub_up(v, sv))
        }
    } else {
        (v, v)
    };
    let mut covering_count = 0usize;
    let mut chosen: Option<&Piece> = None;
    for pb in side.pieces() {
        let (eu0, eu1, ev0, ev1) = piece_extended_rect(side, pb);
        if uw.0 >= eu0 && uw.1 <= eu1 && vw.0 >= ev0 && vw.1 <= ev1 {
            covering_count += 1;
            if chosen.is_none() {
                chosen = Some(pb);
            }
        }
    }
    if covering_count > 1 && !side.interior_exact() {
        return None;
    }
    let pb = chosen?;
    {
        let (bu_lo, _) = unclamped_local_param_ivl(uw.0, pb.u0, pb.u1)?;
        let (_, bu_hi) = unclamped_local_param_ivl(uw.1, pb.u0, pb.u1)?;
        let (bv_lo, _) = unclamped_local_param_ivl(vw.0, pb.v0, pb.v1)?;
        let (_, bv_hi) = unclamped_local_param_ivl(vw.1, pb.v0, pb.v1)?;
        let bu_mid = (0.5 * (bu_lo + bu_hi)).max(bu_lo).min(bu_hi);
        let bv_mid = (0.5 * (bv_lo + bv_hi)).max(bv_lo).min(bv_hi);
        let mut ivl = exact_piece_eval_ivl(pb, bu_mid, bv_mid)?;
        if bu_lo < bu_hi || bv_lo < bv_hi {
            let du_loc = sub_up(bu_mid, bu_lo).max(sub_up(bu_hi, bu_mid));
            let dv_loc = sub_up(bv_mid, bv_lo).max(sub_up(bv_hi, bv_mid));
            let (s0, s1) = if bu_lo < bu_hi {
                (bu_lo, bu_hi)
            } else {
                (sub_dn(bu_mid, 1e-12), add_up(bu_mid, 1e-12))
            };
            let (t0, t1) = if bv_lo < bv_hi {
                (bv_lo, bv_hi)
            } else {
                (sub_dn(bv_mid, 1e-12), add_up(bv_mid, 1e-12))
            };
            let (ds_b, dt_b) = piece_deriv_bounds_projected(pb, s0, s1, t0, t1, None)?;
            for ((slot, &dsk), &dtk) in ivl.iter_mut().zip(&ds_b).zip(&dt_b) {
                let delta = ivl_add(
                    ivl_mul(dsk, (-du_loc, du_loc)),
                    ivl_mul(dtk, (-dv_loc, dv_loc)),
                );
                *slot = ivl_add(*slot, delta);
            }
        }
        if ivl.iter().all(|&iv| ivl_valid(iv)) {
            return Some(ivl);
        }
    }
    None
}

/// Outward Clarke generalized Jacobian enclosure `(∂P/∂u, ∂P/∂v)` over `[u_lo, u_hi] × [v_lo, v_hi]`,
/// requiring exact gap-free tiling, exact `C^0` interior knots when crossing knot lines, and
/// positive weights over any open-boundary collar extension.
fn deriv_bounds_with_collar(
    side: &Side,
    u_lo: f64,
    u_hi: f64,
    v_lo: f64,
    v_hi: f64,
) -> Option<(Bounds3, Bounds3)> {
    deriv_bounds_projected_with_collar(side, u_lo, u_hi, v_lo, v_hi, None)
}

/// Outward Clarke generalized Jacobian enclosure `(C · ∂P/∂u, C · ∂P/∂v)` (or unprojected when
/// `rows` is `None`) over `[u_lo, u_hi] × [v_lo, v_hi]`.
fn deriv_bounds_projected_with_collar(
    side: &Side,
    u_lo: f64,
    u_hi: f64,
    v_lo: f64,
    v_hi: f64,
    rows: Option<[[f64; 3]; 3]>,
) -> Option<(Bounds3, Bounds3)> {
    if !(u_lo.is_finite()
        && u_hi.is_finite()
        && v_lo.is_finite()
        && v_hi.is_finite()
        && u_hi > u_lo
        && v_hi > v_lo)
    {
        return None;
    }
    let u_shifts_buf: [f64; 3];
    let u_shifts: &[f64] = if let Some(su) = side.can_wrap_axis(0) {
        u_shifts_buf = [0.0, -su, su];
        &u_shifts_buf
    } else {
        &[0.0]
    };
    let v_shifts_buf: [f64; 3];
    let v_shifts: &[f64] = if let Some(sv) = side.can_wrap_axis(1) {
        v_shifts_buf = [0.0, -sv, sv];
        &v_shifts_buf
    } else {
        &[0.0]
    };
    let mut uncovered: Vec<Rect2> = vec![(u_lo, u_hi, v_lo, v_hi)];
    let mut overlap_count = 0usize;
    let mut ju_hull: Bounds3 = [(f64::INFINITY, f64::NEG_INFINITY); 3];
    let mut jv_hull: Bounds3 = [(f64::INFINITY, f64::NEG_INFINITY); 3];

    for pb in side.pieces() {
        let du_dn = sub_dn(pb.u1, pb.u0);
        let du_up = sub_up(pb.u1, pb.u0);
        let dv_dn = sub_dn(pb.v1, pb.v0);
        let dv_up = sub_up(pb.v1, pb.v0);
        if !(du_dn > 0.0 && du_up.is_finite() && dv_dn > 0.0 && dv_up.is_finite()) {
            return None;
        }
        let inv_du = (div_dn(1.0, du_up), div_up(1.0, du_dn));
        let inv_dv = (div_dn(1.0, dv_up), div_up(1.0, dv_dn));
        if !(inv_du.0 > 0.0 && inv_du.1.is_finite() && inv_dv.0 > 0.0 && inv_dv.1.is_finite()) {
            return None;
        }
        let (eu0, eu1, ev0, ev1) = piece_extended_rect(side, pb);
        for &du_s in u_shifts {
            if du_s != 0.0
                && (two_sum_exact(pb.u0, du_s).1 != 0.0 || two_sum_exact(pb.u1, du_s).1 != 0.0)
            {
                continue;
            }
            let (pu0, pu1) = (pb.u0 + du_s, pb.u1 + du_s);
            let (peu0, peu1) = if du_s == 0.0 { (eu0, eu1) } else { (pu0, pu1) };
            for &dv_s in v_shifts {
                if dv_s != 0.0
                    && (two_sum_exact(pb.v0, dv_s).1 != 0.0 || two_sum_exact(pb.v1, dv_s).1 != 0.0)
                {
                    continue;
                }
                let (pv0, pv1) = (pb.v0 + dv_s, pb.v1 + dv_s);
                let (pev0, pev1) = if dv_s == 0.0 { (ev0, ev1) } else { (pv0, pv1) };
                let ou0 = u_lo.max(peu0);
                let ou1 = u_hi.min(peu1);
                let ov0 = v_lo.max(pev0);
                let ov1 = v_hi.min(pev1);
                if !(ou1 > ou0 && ov1 > ov0) {
                    continue;
                }
                overlap_count += 1;
                if overlap_count > 1 && !side.interior_exact() {
                    return None;
                }
                let (s0_raw, _) = unclamped_local_param_ivl(ou0, pu0, pu1)?;
                let (_, s1_raw) = unclamped_local_param_ivl(ou1, pu0, pu1)?;
                let (t0_raw, _) = unclamped_local_param_ivl(ov0, pv0, pv1)?;
                let (_, t1_raw) = unclamped_local_param_ivl(ov1, pv0, pv1)?;
                let (s0, s1) = if s1_raw > s0_raw {
                    (s0_raw, s1_raw)
                } else {
                    (sub_dn(s0_raw, 1e-12), add_up(s1_raw, 1e-12))
                };
                let (t0, t1) = if t1_raw > t0_raw {
                    (t0_raw, t1_raw)
                } else {
                    (sub_dn(t0_raw, 1e-12), add_up(t1_raw, 1e-12))
                };
                let (ds_b, dt_b) = piece_deriv_bounds_projected(pb, s0, s1, t0, t1, rows)?;
                for ((ju_slot, jv_slot), (&dsk, &dtk)) in ju_hull
                    .iter_mut()
                    .zip(&mut jv_hull)
                    .zip(ds_b.iter().zip(&dt_b))
                {
                    let juk = ivl_mul(inv_du, dsk);
                    let jvk = ivl_mul(inv_dv, dtk);
                    ju_slot.0 = ju_slot.0.min(juk.0);
                    ju_slot.1 = ju_slot.1.max(juk.1);
                    jv_slot.0 = jv_slot.0.min(jvk.0);
                    jv_slot.1 = jv_slot.1.max(jvk.1);
                }
                uncovered = subtract_rect_2d(&uncovered, (ou0, ou1, ov0, ov1));
            }
        }
    }
    if overlap_count == 0 || !uncovered.is_empty() {
        return None;
    }
    let ok = ju_hull.iter().chain(&jv_hull).all(|&iv| ivl_valid(iv));
    ok.then_some((ju_hull, jv_hull))
}

fn subtract_rect_2d(rects: &[Rect2], cut: Rect2) -> Vec<Rect2> {
    let mut out = Vec::new();
    for &(a0, a1, b0, b1) in rects {
        let ix0 = a0.max(cut.0);
        let ix1 = a1.min(cut.1);
        let iy0 = b0.max(cut.2);
        let iy1 = b1.min(cut.3);
        if !(ix1 > ix0 && iy1 > iy0) {
            out.push((a0, a1, b0, b1));
            continue;
        }
        if a0 < ix0 {
            out.push((a0, ix0, b0, b1));
        }
        if ix1 < a1 {
            out.push((ix1, a1, b0, b1));
        }
        if b0 < iy0 {
            out.push((ix0, ix1, b0, iy0));
        }
        if iy1 < b1 {
            out.push((ix0, ix1, iy1, b1));
        }
    }
    out
}

/// Exact local parameter `(x - p0) / (p1 - p0)` ONLY when representable with zero rounding error
/// in binary64 (`p0 + q * (p1 - p0) == x` exactly in ℝ). Returns `None` otherwise.
fn unclamped_local_param_exact(x: f64, p0: f64, p1: f64) -> Option<f64> {
    if !(x.is_finite() && p0.is_finite() && p1.is_finite() && p1 > p0) {
        return None;
    }
    if x == p0 {
        return Some(0.0);
    }
    if x == p1 {
        return Some(1.0);
    }
    let (num, num_err) = two_sum_exact(x, -p0);
    let (den, den_err) = two_sum_exact(p1, -p0);
    if !(num.is_finite() && den > 0.0 && den.is_finite() && num_err == 0.0 && den_err == 0.0) {
        return None;
    }
    let q = num / den;
    if !q.is_finite() {
        return None;
    }
    let (prod, prod_err) = two_prod_exact(q, den)?;
    (prod == num && prod_err == 0.0).then_some(q)
}

/// Multiply two Shewchuk expansions with length and finiteness guards.
fn expansion_mul(a: &[f64], b: &[f64]) -> Option<Vec<f64>> {
    let mut acc: Vec<f64> = Vec::new();
    for &bj in b {
        if bj == 0.0 {
            continue;
        }
        let term = expansion::scale(a, bj)?;
        acc = expansion::add(&acc, &term);
        if acc.len() > 128 || acc.iter().any(|v| !v.is_finite()) {
            return None;
        }
    }
    Some(acc)
}

/// Convert a Shewchuk non-overlapping expansion into a tight outward-rounded interval,
/// preserving exact `0.0`, exact singletons, and exact strict nonzero signs (`>= 2^-1074`).
fn expansion_to_ivl(e: &[f64]) -> Option<Ivl> {
    if e.iter().any(|v| !v.is_finite()) {
        return None;
    }
    if expansion::is_zero(e) {
        return Some((0.0, 0.0));
    }
    let mut lo = 0.0_f64;
    let mut hi = 0.0_f64;
    let mut initialized = false;
    for &c in e.iter().rev() {
        if c == 0.0 {
            continue;
        }
        if initialized {
            lo = add_dn(lo, c);
            hi = add_up(hi, c);
        } else {
            lo = c;
            hi = c;
            initialized = true;
        }
    }
    let s = expansion::sign(e);
    let tiny = f64::from_bits(1);
    if s > 0 && lo <= 0.0 {
        lo = tiny;
    } else if s < 0 && hi >= 0.0 {
        hi = -tiny;
    }
    (lo.is_finite() && hi.is_finite() && lo <= hi).then_some((lo, hi))
}

/// Exact Shewchuk-expansion 1D de Casteljau evaluation at exact `u`.
fn casteljau_eval_expansion(net: &[Vec<f64>], u: f64) -> Option<Vec<f64>> {
    let n = net.len();
    if n == 0 || !u.is_finite() {
        return None;
    }
    if u == 0.0 {
        return net.first().cloned();
    }
    if u == 1.0 {
        return net.last().cloned();
    }
    let omt = expansion::sub(&[1.0], &[u]);
    if omt.iter().any(|v| !v.is_finite()) {
        return None;
    }
    let mut work = net.to_vec();
    for r in 1..n {
        for i in 0..(n - r) {
            let a = work.get(i)?;
            let b = work.get(i + 1)?;
            let left = expansion_mul(a, &omt)?;
            let right = expansion::scale(b, u)?;
            let sum = expansion::add(&left, &right);
            if sum.len() > 128 || sum.iter().any(|v| !v.is_finite()) {
                return None;
            }
            if let Some(slot) = work.get_mut(i) {
                *slot = sum;
            }
        }
    }
    work.first().cloned()
}

/// Exact homogeneous 2D Bernstein evaluation `(X_0, X_1, X_2, W)` as Shewchuk expansions
/// for an exact low-degree piece at exact local parameters `(s, t)`.
fn eval_piece_hom_expansions(piece: &Piece, s: f64, t: f64) -> Option<[Vec<f64>; 4]> {
    if !(piece.is_exact_from_patch()
        && piece.du <= 8
        && piece.dv <= 8
        && s.is_finite()
        && t.is_finite())
    {
        return None;
    }
    let nu = piece.du + 1;
    let nv = piece.dv + 1;
    let mut out: [Vec<f64>; 4] = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
    for (c_idx, out_slot) in out.iter_mut().enumerate() {
        let mut col: Vec<Vec<f64>> = Vec::new();
        for i in 0..nu {
            let mut row: Vec<Vec<f64>> = Vec::new();
            for j in 0..nv {
                let val = *piece.c.get(i * nv + j)?.get(c_idx)?;
                if !val.is_finite() {
                    return None;
                }
                row.push(if val == 0.0 { Vec::new() } else { vec![val] });
            }
            col.push(casteljau_eval_expansion(&row, t)?);
        }
        *out_slot = casteljau_eval_expansion(&col, s)?;
    }
    Some(out)
}

/// Evaluate `side` at exact `(u, v)` into exact homogeneous Shewchuk expansions when `(u, v)`
/// maps to an exact local parameter on an exact piece (respecting `interior_exact` and wraps).
fn eval_side_hom_expansions_with_collar(side: &Side, u: f64, v: f64) -> Option<[Vec<f64>; 4]> {
    if !(u.is_finite() && v.is_finite()) {
        return None;
    }
    let d = side.domain();
    let uw = if u >= d[0] && u <= d[1] {
        u
    } else if let Some(su) = side.can_wrap_axis(0) {
        let (shifted, err) = if u < d[0] {
            two_sum_exact(u, su)
        } else {
            two_sum_exact(u, -su)
        };
        if !(shifted.is_finite() && err == 0.0) {
            return None;
        }
        shifted
    } else {
        u
    };
    let vw = if v >= d[2] && v <= d[3] {
        v
    } else if let Some(sv) = side.can_wrap_axis(1) {
        let (shifted, err) = if v < d[2] {
            two_sum_exact(v, sv)
        } else {
            two_sum_exact(v, -sv)
        };
        if !(shifted.is_finite() && err == 0.0) {
            return None;
        }
        shifted
    } else {
        v
    };
    let mut covering_count = 0usize;
    let mut chosen: Option<&Piece> = None;
    for pb in side.pieces() {
        let (eu0, eu1, ev0, ev1) = piece_extended_rect(side, pb);
        if uw >= eu0 && uw <= eu1 && vw >= ev0 && vw <= ev1 {
            covering_count += 1;
            if chosen.is_none() {
                chosen = Some(pb);
            }
        }
    }
    if covering_count > 1 && !side.interior_exact() {
        return None;
    }
    let pb = chosen?;
    let s_ex = unclamped_local_param_exact(uw, pb.u0, pb.u1)?;
    let t_ex = unclamped_local_param_exact(vw, pb.v0, pb.v1)?;
    eval_piece_hom_expansions(pb, s_ex, t_ex)
}

/// Outward enclosure of `G(y; t) = P_A - P_B = (W_B X_A - W_A X_B) / (W_A W_B)` evaluated in
/// exact Shewchuk expansion arithmetic so arbitrary rational weights and sub-ULP cancellations
/// (e.g. `[-1/2, -2*2^-60, +1/2]` at `t = 1/2`) never suffer intermediate `f64` rounding loss.
fn exact_g_ivl_expansion(
    sides: &[Side; 2],
    axis: SweepAxis,
    t: f64,
    y: [f64; 3],
) -> Option<Bounds3> {
    let uv = pack_uv(axis, t, y);
    let ha = eval_side_hom_expansions_with_collar(&sides[0], uv[0], uv[1])?;
    let hb = eval_side_hom_expansions_with_collar(&sides[1], uv[2], uv[3])?;
    let wa_ivl = expansion_to_ivl(&ha[3])?;
    let wb_ivl = expansion_to_ivl(&hb[3])?;
    if !(expansion::sign(&ha[3]) > 0
        && wa_ivl.0 > 0.0
        && expansion::sign(&hb[3]) > 0
        && wb_ivl.0 > 0.0)
    {
        return None;
    }
    let denom = ivl_mul(wa_ivl, wb_ivl);
    if !(denom.0 > 0.0 && denom.1.is_finite()) {
        return None;
    }
    let mut out = [(0.0, 0.0); 3];
    for ((slot, xak), xbk) in out.iter_mut().zip(ha.iter().take(3)).zip(hb.iter().take(3)) {
        let lhs = expansion_mul(&hb[3], xak)?;
        let rhs = expansion_mul(&ha[3], xbk)?;
        let diff = expansion::sub(&lhs, &rhs);
        if diff.iter().any(|v| !v.is_finite()) {
            return None;
        }
        *slot = if expansion::is_zero(&diff) {
            (0.0, 0.0)
        } else {
            ivl_div(expansion_to_ivl(&diff)?, denom)?
        };
    }
    out.iter().all(|&iv| ivl_valid(iv)).then_some(out)
}

fn unclamped_local_param_ivl(x: f64, p0: f64, p1: f64) -> Option<Ivl> {
    if !(x.is_finite() && p0.is_finite() && p1.is_finite() && p1 > p0) {
        return None;
    }
    if x == p0 {
        return Some((0.0, 0.0));
    }
    if x == p1 {
        return Some((1.0, 1.0));
    }
    let num = (sub_dn(x, p0), sub_up(x, p0));
    let den = (sub_dn(p1, p0), sub_up(p1, p0));
    if !(den.0 > 0.0 && den.1.is_finite() && num.0.is_finite() && num.1.is_finite()) {
        return None;
    }
    ivl_div(num, den)
}

/// Tight directed outward interval evaluation of `P(s, t)` via recentered homogeneous
/// de Casteljau using error-free `two_product` (`exact_mul_bounds`) and exact dyadic
/// halving at `0.5`, avoiding spurious `±1 ULP` bloat on exact products like `0.5 * 96`.
fn exact_piece_eval_ivl(piece: &Piece, s: f64, t: f64) -> Option<Bounds3> {
    if !(s.is_finite() && t.is_finite()) {
        return None;
    }
    let p_ref = piece.evaluate(s, t).point;
    if !p_ref.iter().all(|v| v.is_finite()) {
        return None;
    }
    let net = piece_hom_ivls(piece)?;
    let nu = piece.du + 1;
    let nv = piece.dv + 1;

    // Evaluate weight `W(s, t)` first and confirm strictly positive.
    let mut row = Vec::new();
    let mut col = Vec::new();
    for i in 0..nu {
        row.clear();
        for j in 0..nv {
            row.push(net.get(i * nv + j)?[3]);
        }
        col.push(casteljau_eval_scalar(&row, t)?);
    }
    let w_ivl = casteljau_eval_scalar(&col, s)?;
    if !(w_ivl.0 > 0.0 && w_ivl.1.is_finite()) {
        return None;
    }

    // Recenter each Cartesian axis `X_k - p_ref[k] * W` before de Casteljau so rational
    // denominator dependency does not inflate the enclosure.
    let mut out = [(0.0, 0.0); 3];
    for (c_idx, (slot, &pk)) in out.iter_mut().zip(&p_ref).enumerate() {
        col.clear();
        for i in 0..nu {
            row.clear();
            for j in 0..nv {
                let pt = *net.get(i * nv + j)?;
                let hk = *pt.get(c_idx)?;
                let w = pt[3];
                let shifted = if hk.0 == hk.1 && w.0 == w.1 {
                    exact_hom_recenter(hk.0, pk, w.0)
                        .unwrap_or_else(|| ivl_sub(hk, ivl_scale(pk, w)))
                } else {
                    ivl_sub(hk, ivl_scale(pk, w))
                };
                if !ivl_valid(shifted) {
                    return None;
                }
                row.push(shifted);
            }
            col.push(casteljau_eval_scalar(&row, t)?);
        }
        let num = casteljau_eval_scalar(&col, s)?;
        let delta = ivl_div(num, w_ivl)?;
        *slot = if delta == (0.0, 0.0) {
            (pk, pk)
        } else {
            (add_dn(pk, delta.0), add_up(pk, delta.1))
        };
        if !ivl_valid(*slot) {
            return None;
        }
    }
    Some(out)
}

fn casteljau_eval_scalar(net: &[Ivl], t: f64) -> Option<Ivl> {
    let n = net.len();
    if n == 0 || !t.is_finite() {
        return None;
    }
    if t == 0.0 {
        return net.first().copied();
    }
    if t == 1.0 {
        return net.last().copied();
    }
    let mut work = net.to_vec();
    let t_ivl = (t, t);
    for r in 1..n {
        for i in 0..(n - r) {
            let a = *work.get(i)?;
            let b = *work.get(i + 1)?;
            let v = ivl_lerp(a, b, t_ivl);
            if !ivl_valid(v) {
                return None;
            }
            *work.get_mut(i)? = v;
        }
    }
    work.first().copied()
}

fn piece_hom_ivls(piece: &Piece) -> Option<Vec<HIvl>> {
    let mut out = Vec::new();
    for (idx, &h) in piece.c.iter().enumerate() {
        let e = piece.ctrl_err(idx);
        let mut row = [(0.0, 0.0); 4];
        for ((slot, &v), &ek) in row.iter_mut().zip(&h).zip(&e) {
            if !(v.is_finite() && ek.is_finite() && ek >= 0.0) {
                return None;
            }
            *slot = if ek == 0.0 {
                (v, v)
            } else {
                (sub_dn(v, ek), add_up(v, ek))
            };
        }
        if !(row[3].0 > 0.0 && row[3].1.is_finite()) {
            return None;
        }
        out.push(row);
    }
    Some(out)
}

/// Extract the exact homogeneous interval Bézier curve of `piece` with `fixed_axis` (`0`=`u`, `1`=`v`)
/// fixed to `fixed_val`, restricted to `free_dom_ivl` along the other axis.
fn restrict_piece_slice_hivl(
    piece: &Piece,
    fixed_axis: usize,
    fixed_val: f64,
    free_dom_ivl: Ivl,
) -> Option<Vec<HIvl>> {
    let net = piece_hom_ivls(piece)?;
    let nu = piece.du + 1;
    let nv = piece.dv + 1;
    let (fixed_tau, free_s0, free_s1) = if fixed_axis == 0 {
        let ft = unclamped_local_param_ivl(fixed_val, piece.u0, piece.u1)?;
        let (f0, _) = unclamped_local_param_ivl(free_dom_ivl.0, piece.v0, piece.v1)?;
        let (_, f1) = unclamped_local_param_ivl(free_dom_ivl.1, piece.v0, piece.v1)?;
        (ft, f0, f1)
    } else {
        let ft = unclamped_local_param_ivl(fixed_val, piece.v0, piece.v1)?;
        let (f0, _) = unclamped_local_param_ivl(free_dom_ivl.0, piece.u0, piece.u1)?;
        let (_, f1) = unclamped_local_param_ivl(free_dom_ivl.1, piece.u0, piece.u1)?;
        (ft, f0, f1)
    };
    let mut curve = Vec::new();
    if fixed_axis == 0 {
        let mut col = Vec::new();
        for j in 0..nv {
            col.clear();
            for i in 0..nu {
                col.push(*net.get(i * nv + j)?);
            }
            curve.push(casteljau_eval_hivl(&col, fixed_tau)?);
        }
    } else {
        let mut row = Vec::new();
        for i in 0..nu {
            row.clear();
            for j in 0..nv {
                row.push(*net.get(i * nv + j)?);
            }
            curve.push(casteljau_eval_hivl(&row, fixed_tau)?);
        }
    }
    restrict1_hivl(&curve, free_s0, free_s1)
}

fn restrict_piece_rect_hivl(piece: &Piece, u_dom: Ivl, v_dom: Ivl) -> Option<Vec<HIvl>> {
    let net = piece_hom_ivls(piece)?;
    let (s0, _) = unclamped_local_param_ivl(u_dom.0, piece.u0, piece.u1)?;
    let (_, s1) = unclamped_local_param_ivl(u_dom.1, piece.u0, piece.u1)?;
    let (t0, _) = unclamped_local_param_ivl(v_dom.0, piece.v0, piece.v1)?;
    let (_, t1) = unclamped_local_param_ivl(v_dom.1, piece.v0, piece.v1)?;
    restrict2_hivl(&net, piece.du + 1, piece.dv + 1, s0, s1, t0, t1)
}

fn ivl_lerp(a: Ivl, b: Ivl, t: Ivl) -> Ivl {
    if a == b && (0.0..=1.0).contains(&t.0) && (0.0..=1.0).contains(&t.1) {
        return a;
    }
    if t == (0.0, 0.0) {
        return a;
    }
    if t == (1.0, 1.0) {
        return b;
    }
    if t == (0.5, 0.5) {
        let s = ivl_add(a, b);
        if ivl_valid(s) {
            return ivl_scale(0.5, s);
        }
    }
    let omt = ivl_sub((1.0, 1.0), t);
    ivl_add(ivl_mul(omt, a), ivl_mul(t, b))
}

fn casteljau_eval_hivl(curve: &[HIvl], t: Ivl) -> Option<HIvl> {
    let n = curve.len();
    if n == 0 || !ivl_valid(t) {
        return None;
    }
    let mut work = curve.to_vec();
    for r in 1..n {
        for i in 0..(n - r) {
            let a = *work.get(i)?;
            let b = *work.get(i + 1)?;
            let mut next = [(0.0, 0.0); 4];
            for (slot, (&ak, &bk)) in next.iter_mut().zip(a.iter().zip(&b)) {
                let v = ivl_lerp(ak, bk, t);
                if !ivl_valid(v) {
                    return None;
                }
                *slot = v;
            }
            if let Some(dst) = work.get_mut(i) {
                *dst = next;
            }
        }
    }
    work.first().copied()
}

fn casteljau_split_1d(net: &[Ivl], t: Ivl, take_left: bool) -> Option<Vec<Ivl>> {
    let n = net.len();
    if n == 0 || !ivl_valid(t) {
        return None;
    }
    let mut work = net.to_vec();
    let mut out = vec![(0.0, 0.0); n];
    for r in 0..n {
        if take_left {
            *out.get_mut(r)? = *work.first()?;
        } else {
            *out.get_mut(n - 1 - r)? = *work.get(n - 1 - r)?;
        }
        for i in 0..n.saturating_sub(1 + r) {
            let a = *work.get(i)?;
            let b = *work.get(i + 1)?;
            let v = ivl_lerp(a, b, t);
            if !ivl_valid(v) {
                return None;
            }
            *work.get_mut(i)? = v;
        }
    }
    Some(out)
}

fn restrict1_scalar_ivl(net: &[Ivl], a: f64, b: f64) -> Option<Vec<Ivl>> {
    if !(a.is_finite() && b.is_finite() && a <= b) {
        return None;
    }
    if a == 0.0 && b == 1.0 {
        return Some(net.to_vec());
    }
    if a == b {
        let mut work = net.to_vec();
        let n = work.len();
        for r in 1..n {
            for i in 0..(n - r) {
                let x = *work.get(i)?;
                let y = *work.get(i + 1)?;
                let v = ivl_lerp(x, y, (a, a));
                if !ivl_valid(v) {
                    return None;
                }
                *work.get_mut(i)? = v;
            }
        }
        return Some(vec![*work.first()?; n]);
    }
    if a < 0.5 {
        let right = casteljau_split_1d(net, (a, a), false)?;
        let u = ivl_div(ivl_sub((b, b), (a, a)), ivl_sub((1.0, 1.0), (a, a)))?;
        casteljau_split_1d(&right, u, true)
    } else {
        let left = casteljau_split_1d(net, (b, b), true)?;
        let u = ivl_div((a, a), (b, b))?;
        casteljau_split_1d(&left, u, false)
    }
}

fn restrict1_hivl(net: &[HIvl], a: f64, b: f64) -> Option<Vec<HIvl>> {
    let n = net.len();
    let mut out = vec![[(0.0, 0.0); 4]; n];
    let mut buf = Vec::new();
    for c in 0..4 {
        buf.clear();
        for pt in net {
            buf.push(*pt.get(c)?);
        }
        let r = restrict1_scalar_ivl(&buf, a, b)?;
        for (slot, &iv) in out.iter_mut().zip(&r) {
            *slot.get_mut(c)? = iv;
        }
    }
    Some(out)
}

fn restrict2_hivl(
    net: &[HIvl],
    nu: usize,
    nv: usize,
    s0: f64,
    s1: f64,
    t0: f64,
    t1: f64,
) -> Option<Vec<HIvl>> {
    let mut mid = vec![[(0.0, 0.0); 4]; nu * nv];
    let mut row = Vec::new();
    for i in 0..nu {
        for c in 0..4 {
            row.clear();
            for j in 0..nv {
                row.push(*net.get(i * nv + j)?.get(c)?);
            }
            let r = restrict1_scalar_ivl(&row, t0, t1)?;
            for (j, &iv) in r.iter().enumerate() {
                *mid.get_mut(i * nv + j)?.get_mut(c)? = iv;
            }
        }
    }
    let mut out = vec![[(0.0, 0.0); 4]; nu * nv];
    let mut col = Vec::new();
    for j in 0..nv {
        for c in 0..4 {
            col.clear();
            for i in 0..nu {
                col.push(*mid.get(i * nv + j)?.get(c)?);
            }
            let r = restrict1_scalar_ivl(&col, s0, s1)?;
            for (i, &iv) in r.iter().enumerate() {
                *out.get_mut(i * nv + j)?.get_mut(c)? = iv;
            }
        }
    }
    Some(out)
}

fn hivl_cartesian_box(net: &[HIvl]) -> Option<Bounds3> {
    if net.is_empty() {
        return None;
    }
    let mut out = [(f64::INFINITY, f64::NEG_INFINITY); 3];
    for pt in net {
        let w = pt[3];
        if !(w.0 > 0.0 && w.1.is_finite()) {
            return None;
        }
        for (slot, &hk) in out.iter_mut().zip(pt.iter().take(3)) {
            let q = ivl_div(hk, w)?;
            slot.0 = slot.0.min(q.0);
            slot.1 = slot.1.max(q.1);
        }
    }
    out.iter().all(|&iv| ivl_valid(iv)).then_some(out)
}

fn hivl_slab_range(net: &[HIvl], dir: V3, p_ref: V3) -> Option<Ivl> {
    if net.is_empty() {
        return None;
    }
    let mut out = (f64::INFINITY, f64::NEG_INFINITY);
    for pt in net {
        let w = pt[3];
        if !(w.0 > 0.0 && w.1.is_finite()) {
            return None;
        }
        let mut num = (0.0, 0.0);
        for ((&dk, &pk), &hk) in dir.iter().zip(&p_ref).zip(pt.iter().take(3)) {
            let shifted = if hk.0 == hk.1 && w.0 == w.1 {
                exact_hom_recenter(hk.0, pk, w.0).unwrap_or_else(|| ivl_sub(hk, ivl_scale(pk, w)))
            } else {
                ivl_sub(hk, ivl_scale(pk, w))
            };
            num = ivl_add(num, ivl_scale(dk, shifted));
        }
        let val = ivl_div(num, w)?;
        out.0 = out.0.min(val.0);
        out.1 = out.1.max(val.1);
    }
    ivl_valid(out).then_some(out)
}

fn exact_hom_recenter(hk: f64, pk: f64, w: f64) -> Option<Ivl> {
    let (p_hi, p_lo) = two_prod_exact(pk, w)?;
    let (s_hi, s_lo) = two_sum_exact(hk, -p_hi);
    if !(s_hi.is_finite() && s_lo.is_finite()) {
        return None;
    }
    let (rem_hi, rem_lo) = two_sum_exact(s_lo, -p_lo);
    let (d_hi, d_lo) = two_sum_exact(s_hi, rem_hi);
    if !(d_hi.is_finite() && d_lo.is_finite() && rem_lo.is_finite()) {
        return None;
    }
    if d_lo == 0.0 && rem_lo == 0.0 {
        return Some((d_hi, d_hi));
    }
    let err = add_up(d_lo.abs(), rem_lo.abs());
    Some((sub_dn(d_hi, err), add_up(d_hi, err)))
}

// ============================================================================
// Interval, Box3, and 3×3 Linear Algebra Primitives
// ============================================================================

#[inline]
fn ivl_valid((lo, hi): Ivl) -> bool {
    lo.is_finite() && hi.is_finite() && lo <= hi
}

#[inline]
fn ivl_add(a: Ivl, b: Ivl) -> Ivl {
    (add_dn(a.0, b.0), add_up(a.1, b.1))
}

#[inline]
fn ivl_sub(a: Ivl, b: Ivl) -> Ivl {
    (sub_dn(a.0, b.1), sub_up(a.1, b.0))
}

/// Tight directed outward bounds on `a * b`: uses error-free `two_product` when in range
/// so exact products (such as dyadic halving `0.5 * x` or integer scaling) remain point
/// intervals, falling back to `mul_dn`/`mul_up` on underflow, subnormals, or overflow.
#[inline]
fn exact_mul_bounds(a: f64, b: f64) -> Ivl {
    if let Some((p, err)) = two_prod_exact(a, b) {
        let lo = if err < 0.0 { next_dn_1ulp(p) } else { p };
        let hi = if err > 0.0 { next_up_1ulp(p) } else { p };
        (lo, hi)
    } else {
        (mul_dn(a, b), mul_up(a, b))
    }
}

#[inline]
fn ivl_scale(k: f64, a: Ivl) -> Ivl {
    let p0 = exact_mul_bounds(k, a.0);
    let p1 = exact_mul_bounds(k, a.1);
    (p0.0.min(p1.0), p0.1.max(p1.1))
}

#[inline]
fn ivl_mul(a: Ivl, b: Ivl) -> Ivl {
    let p00 = exact_mul_bounds(a.0, b.0);
    let p01 = exact_mul_bounds(a.0, b.1);
    let p10 = exact_mul_bounds(a.1, b.0);
    let p11 = exact_mul_bounds(a.1, b.1);
    (
        p00.0.min(p01.0).min(p10.0).min(p11.0),
        p00.1.max(p01.1).max(p10.1).max(p11.1),
    )
}

#[inline]
fn ivl_div(a: Ivl, b: Ivl) -> Option<Ivl> {
    if !(b.0.is_finite() && b.1.is_finite()) || (b.0 <= 0.0 && b.1 >= 0.0) {
        return None;
    }
    let lo = div_dn(a.0, b.0)
        .min(div_dn(a.0, b.1))
        .min(div_dn(a.1, b.0))
        .min(div_dn(a.1, b.1));
    let hi = div_up(a.0, b.0)
        .max(div_up(a.0, b.1))
        .max(div_up(a.1, b.0))
        .max(div_up(a.1, b.1));
    (lo.is_finite() && hi.is_finite() && lo <= hi).then_some((lo, hi))
}

#[inline]
fn ivl_mag(a: Ivl) -> f64 {
    if ivl_valid(a) {
        a.0.abs().max(a.1.abs())
    } else {
        f64::INFINITY
    }
}

#[inline]
fn ivl_neg3(a: Bounds3) -> Bounds3 {
    [(-a[0].1, -a[0].0), (-a[1].1, -a[1].0), (-a[2].1, -a[2].0)]
}

#[inline]
fn ivl_dot(v: V3, b: Bounds3) -> Ivl {
    ivl_add(
        ivl_add(ivl_scale(v[0], b[0]), ivl_scale(v[1], b[1])),
        ivl_scale(v[2], b[2]),
    )
}

#[inline]
fn ivl_cross(a: Bounds3, b: Bounds3) -> Bounds3 {
    [
        ivl_sub(ivl_mul(a[1], b[2]), ivl_mul(a[2], b[1])),
        ivl_sub(ivl_mul(a[2], b[0]), ivl_mul(a[0], b[2])),
        ivl_sub(ivl_mul(a[0], b[1]), ivl_mul(a[1], b[0])),
    ]
}

fn mat3_mul_ivl3(rows: [[f64; 3]; 3], v: Bounds3) -> Bounds3 {
    [
        ivl_dot(rows[0], v),
        ivl_dot(rows[1], v),
        ivl_dot(rows[2], v),
    ]
}

/// Outward `3×3` contraction matrix `M = I - [C J]` from pre-projected columns `cj_cols`,
/// assembled through A1's `contraction_matrix`.
fn contraction_from_cj_3x3(cj_cols: [Bounds3; 3]) -> Option<[[Ivl; 3]; 3]> {
    let (m, upper_norm) = contraction_matrix::<_, 3>(
        |i, j| {
            let Some(col) = cj_cols.get(j) else {
                return (f64::NAN, f64::NAN);
            };
            let Some(&entry) = col.get(i) else {
                return (f64::NAN, f64::NAN);
            };
            if i == j {
                ivl_sub((1.0, 1.0), entry)
            } else {
                (-entry.1, -entry.0)
            }
        },
        ivl_mag,
        add_up,
    );
    upper_norm.is_finite().then_some(m)
}

/// Outward `3×3` contraction matrix `M = I - C [J]` assembled through A1's `contraction_matrix`.
fn contraction_3x3(c_rows: [[f64; 3]; 3], j_cols: [Bounds3; 3]) -> Option<[[Ivl; 3]; 3]> {
    let (m, upper_norm) = contraction_matrix::<_, 3>(
        |i, j| {
            let Some((row, col)) = c_rows.get(i).zip(j_cols.get(j)) else {
                return (f64::NAN, f64::NAN);
            };
            let sum = ivl_dot(*row, *col);
            if i == j {
                ivl_sub((1.0, 1.0), sum)
            } else {
                (-sum.1, -sum.0)
            }
        },
        ivl_mag,
        add_up,
    );
    upper_norm.is_finite().then_some(m)
}

/// Numerical 3×3 inverse (rows) from columns via partial pivoting; never trusted without Krawczyk.
fn invert_3x3(cols: [[f64; 3]; 3]) -> Option<[[f64; 3]; 3]> {
    let mut a = [[0.0_f64; 6]; 3];
    for (r, row) in a.iter_mut().enumerate() {
        for (c, col) in cols.iter().enumerate() {
            if let (Some(slot), Some(&val)) = (row.get_mut(c), col.get(r)) {
                *slot = val;
            }
        }
        if let Some(slot) = row.get_mut(3 + r) {
            *slot = 1.0;
        }
    }
    for piv in 0..3 {
        let mut best_r = piv;
        let mut best_v = 0.0_f64;
        for (r, row) in a.iter().enumerate().skip(piv) {
            let v = row.get(piv).copied().unwrap_or(0.0).abs();
            if v > best_v {
                best_v = v;
                best_r = r;
            }
        }
        if !(best_v > 0.0 && best_v.is_finite()) {
            return None;
        }
        if best_r != piv {
            let tmp = a.get(piv).copied()?;
            let other = a.get(best_r).copied()?;
            *a.get_mut(piv)? = other;
            *a.get_mut(best_r)? = tmp;
        }
        let pivot_val = a.get(piv).and_then(|row| row.get(piv)).copied()?;
        let inv_p = 1.0 / pivot_val;
        if !inv_p.is_finite() {
            return None;
        }
        if let Some(piv_row) = a.get_mut(piv) {
            for val in piv_row.iter_mut() {
                *val *= inv_p;
            }
        }
        let piv_copy = a.get(piv).copied()?;
        for (r, row) in a.iter_mut().enumerate() {
            if r == piv {
                continue;
            }
            let fac = row.get(piv).copied().unwrap_or(0.0);
            if fac == 0.0 {
                continue;
            }
            for (slot, &pv) in row.iter_mut().zip(&piv_copy) {
                *slot -= fac * pv;
            }
        }
    }
    let mut out = [[0.0_f64; 3]; 3];
    for (out_row, a_row) in out.iter_mut().zip(&a) {
        for (slot, &val) in out_row.iter_mut().zip(a_row.iter().skip(3)) {
            if !val.is_finite() {
                return None;
            }
            *slot = val;
        }
    }
    Some(out)
}

/// Certified sign of `det(mat)` in outward directed interval arithmetic.
fn det_3x3_sign(m: [[f64; 3]; 3]) -> Option<i8> {
    let p = |x: f64| (x, x);
    let c0 = ivl_sub(
        ivl_mul(p(m[1][1]), p(m[2][2])),
        ivl_mul(p(m[1][2]), p(m[2][1])),
    );
    let c1 = ivl_sub(
        ivl_mul(p(m[1][2]), p(m[2][0])),
        ivl_mul(p(m[1][0]), p(m[2][2])),
    );
    let c2 = ivl_sub(
        ivl_mul(p(m[1][0]), p(m[2][1])),
        ivl_mul(p(m[1][1]), p(m[2][0])),
    );
    let det = ivl_add(
        ivl_add(ivl_mul(p(m[0][0]), c0), ivl_mul(p(m[0][1]), c1)),
        ivl_mul(p(m[0][2]), c2),
    );
    if !ivl_valid(det) {
        return None;
    }
    if det.0 > 0.0 {
        Some(1)
    } else if det.1 < 0.0 {
        Some(-1)
    } else {
        None
    }
}

#[inline]
fn ivl_contained(inner: Ivl, outer: Ivl) -> bool {
    inner.0 >= outer.0 && inner.1 <= outer.1
}

#[inline]
fn box3_contained(inner: Box3, outer: Box3) -> bool {
    ivl_contained(inner[0], outer[0])
        && ivl_contained(inner[1], outer[1])
        && ivl_contained(inner[2], outer[2])
}

#[inline]
fn box3_disjoint(a: Box3, b: Box3) -> bool {
    a[0].1 < b[0].0
        || b[0].1 < a[0].0
        || a[1].1 < b[1].0
        || b[1].1 < a[1].0
        || a[2].1 < b[2].0
        || b[2].1 < a[2].0
}

fn box3_hull(a: Box3, b: Box3) -> Box3 {
    [
        (a[0].0.min(b[0].0), a[0].1.max(b[0].1)),
        (a[1].0.min(b[1].0), a[1].1.max(b[1].1)),
        (a[2].0.min(b[2].0), a[2].1.max(b[2].1)),
    ]
}

fn box3_intersect(a: Box3, b: Box3) -> Option<Box3> {
    let out = [
        (a[0].0.max(b[0].0), a[0].1.min(b[0].1)),
        (a[1].0.max(b[1].0), a[1].1.min(b[1].1)),
        (a[2].0.max(b[2].0), a[2].1.min(b[2].1)),
    ];
    out.iter().all(|&(lo, hi)| lo <= hi).then_some(out)
}

fn box3_volume_proxy(b: Box3) -> f64 {
    (b[0].1 - b[0].0).max(0.0) + (b[1].1 - b[1].0).max(0.0) + (b[2].1 - b[2].0).max(0.0)
}

#[inline]
fn box3_strict_overlap(a: Box3, b: Box3) -> bool {
    a[0].0 < b[0].1
        && b[0].0 < a[0].1
        && a[1].0 < b[1].1
        && b[1].0 < a[1].1
        && a[2].0 < b[2].1
        && b[2].0 < a[2].1
}

/// Partition `q \ int(u)` into up to 6 strictly non-degenerate closed axis-aligned boxes
/// whenever `int(q) ∩ int(u) ≠ ∅`. Returns `[q]` unchanged when `q` and `u` only touch on a face.
fn box3_subtract(q: Box3, u: Box3) -> Vec<Box3> {
    if !box3_strict_overlap(q, u) {
        return vec![q];
    }
    let mut out = Vec::new();
    let mut rem = q;
    for (ax, &u_ax) in u.iter().enumerate() {
        let Some(&rem_ax) = rem.get(ax) else {
            continue;
        };
        if rem_ax.0 < u_ax.0 {
            let mut slab = rem;
            if let Some(slot) = slab.get_mut(ax) {
                slot.1 = u_ax.0;
                if slot.0 < slot.1 {
                    out.push(slab);
                }
            }
            if let Some(slot) = rem.get_mut(ax) {
                slot.0 = u_ax.0;
            }
        }
        let Some(&rem_ax2) = rem.get(ax) else {
            continue;
        };
        if rem_ax2.1 > u_ax.1 {
            let mut slab = rem;
            if let Some(slot) = slab.get_mut(ax) {
                slot.0 = u_ax.1;
                if slot.0 < slot.1 {
                    out.push(slab);
                }
            }
            if let Some(slot) = rem.get_mut(ax) {
                slot.1 = u_ax.1;
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::patch::side_from_nurb;
    use crate::patches::piece::H;
    use solidcore::math::det;
    use solidcore::nurbs::math::CPoint;
    use solidcore::nurbs::srf_basic::Surface as NurbSurface;

    /// Build exact homogeneous degree-(4,1) Bézier nets matching `.doot-a-curved-activation-oracle.py`
    /// parameterized by `rho` and `height_scale` (the exact oracle uses `rho = 2^-30`,
    /// `height_scale = 2^-18`; `rho = 0` is exact tangency; `rho = -2^-30` is strict no-window).
    fn oracle_homogeneous_nets_scaled(
        rho: f64,
        height_scale: f64,
    ) -> (Vec<H>, Vec<H>, Vec<f64>, Vec<f64>) {
        // Exact dyadic rationals in binary64:
        let c = 4097.0 / 8192.0;
        let u_knots = vec![0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0];
        let v_knots = vec![0.0, 0.0, 1.0, 1.0];

        // Power-to-degree-4-Bernstein elevation multiplied by 12 (all entries exact in f64 for
        // dyadic `rho = k * 2^-30`, matching `.doot-a-curved-activation-oracle.py`).
        let binom = |n: usize, k: usize| -> f64 {
            let mut r = 1.0;
            for i in 1..=k {
                r = r * (n - k + i) as f64 / i as f64;
            }
            r
        };
        let elevate = |poly: &[f64]| -> [f64; 5] {
            let mut out = [0.0; 5];
            for (j, slot) in out.iter_mut().enumerate() {
                let mut acc = 0.0;
                for (i, &pi) in poly.iter().enumerate().take(j + 1) {
                    acc += pi * (12.0 * binom(j, i) / binom(4, i));
                }
                *slot = acc;
            }
            out
        };

        let w = [4.0, 0.0, 1.0];
        let g = [
            height_scale * (rho - c * c),
            2.0 * height_scale * c,
            -height_scale,
        ];
        let mut wg = [0.0; 5];
        for k in 0..5 {
            let mut s = 0.0;
            for j in 0..3 {
                if k >= j && k - j < 3 {
                    s += w[j] * g[k - j];
                }
            }
            wg[k] = s;
        }

        let build = |is_a: bool| -> Vec<H> {
            let mut cols: [[H; 5]; 2] = [[[0.0; 4]; 5]; 2];
            for (col_idx, &h) in [-1.0_f64, 1.0_f64].iter().enumerate() {
                let xs = if is_a {
                    elevate(&[4.0, 0.0, -1.0])
                } else {
                    elevate(&[4.0 + 4.0 * h, 0.0, -1.0 + h])
                };
                let ys = elevate(&[0.0, 4.0]);
                let zs = if is_a {
                    elevate(&[h * w[0], h * w[1], h * w[2]])
                } else {
                    elevate(&wg)
                };
                let ws = elevate(&w);
                for j in 0..5 {
                    cols[col_idx][j] = [xs[j], ys[j], zs[j], ws[j]];
                }
            }
            let mut net = Vec::with_capacity(10);
            for j in 0..5 {
                net.push(cols[0][j]);
                net.push(cols[1][j]);
            }
            net
        };

        (build(true), build(false), u_knots, v_knots)
    }

    fn oracle_homogeneous_nets(rho: f64) -> (Vec<H>, Vec<H>, Vec<f64>, Vec<f64>) {
        oracle_homogeneous_nets_scaled(rho, det::powi(2.0, -18))
    }

    fn oracle_sides(rho: f64) -> [Side; 2] {
        let (a_h, b_h, uk, vk) = oracle_homogeneous_nets(rho);
        let side_a = Side::from_homogeneous(4, 1, 5, 2, &a_h, &uk, &vk, 0).unwrap();
        let side_b = Side::from_homogeneous(4, 1, 5, 2, &b_h, &uk, &vk, 1).unwrap();
        [side_a, side_b]
    }

    fn oracle_seed() -> BranchSeed {
        BranchSeed {
            axis: SweepAxis::SurfaceAU,
            span: [0.0, 1.0],
            start_uv: [0.0, 0.5, 0.0, 0.5],
            start_anchor: Some(([1.0, 0.0, 0.0], 1e-4)),
            nominal_hints: Vec::new(),
        }
    }

    /// Exact `.doot-a-curved-activation-oracle` fixture:
    /// - Verifies the generated homogeneous controls match `.doot-a-curved-activation-oracle.json`
    ///   bit-for-bit, and that all 4097 dyadic probes `i/4096` miss the outside gap.
    /// - Certifies actual SSI incidence, transversality, single-branch ownership, the two
    ///   exact simple trim roots `16387/32768` and `16389/32768`, all three open-gap labels
    ///   `[ExactInside, Outside, ExactInside]`, and both retained runs `[0, 16387/32768]` and
    ///   `[16389/32768, 1]`.
    #[test]
    fn oracle_exact_rational_curved_branch_clip_captures_sub_probe_outside_gap() {
        let rho = det::powi(2.0, -30);
        let (a_h, b_h, uk, vk) = oracle_homogeneous_nets(rho);

        // Cross-check ALL 20 homogeneous control points bit-for-bit against `.doot-a-curved-activation-oracle.json`.
        let expected_a: [H; 10] = [
            [48.0, 0.0, -48.0, 48.0],
            [48.0, 0.0, 48.0, 48.0],
            [48.0, 12.0, -48.0, 48.0],
            [48.0, 12.0, 48.0, 48.0],
            [46.0, 24.0, -50.0, 50.0],
            [46.0, 24.0, 50.0, 50.0],
            [42.0, 36.0, -54.0, 54.0],
            [42.0, 36.0, 54.0, 54.0],
            [36.0, 48.0, -60.0, 60.0],
            [36.0, 48.0, 60.0, 60.0],
        ];
        let expected_b: [H; 10] = [
            [0.0, 0.0, -4.579872148724462e-05, 48.0],
            [96.0, 0.0, -4.579872148724462e-05, 48.0],
            [0.0, 12.0, -1.1178428849234479e-08, 48.0],
            [96.0, 12.0, -1.1178428849234479e-08, 48.0],
            [-4.0, 24.0, 1.3350506442577625e-05, 50.0],
            [96.0, 24.0, 1.3350506442577625e-05, 50.0],
            [-12.0, 36.0, 5.733218891634806e-06, 54.0],
            [96.0, 36.0, 5.733218891634806e-06, 54.0],
            [-24.0, 48.0, -5.7192522504578847e-05, 60.0],
            [96.0, 48.0, -5.7192522504578847e-05, 60.0],
        ];
        assert_eq!(a_h.as_slice(), &expected_a);
        assert_eq!(b_h.as_slice(), &expected_b);

        // Precondition: all 4097 dyadic probes i/4096 fall strictly inside (z < 0), missing the gap.
        let c = 4097.0 / 8192.0;
        let hs = det::powi(2.0, -18);
        for i in 0..=4096 {
            let t = f64::from(i) / 4096.0;
            let z = hs * (rho - (t - c) * (t - c));
            assert!(
                z < 0.0,
                "dyadic probe {i}/4096 unexpectedly non-negative: {z:e}"
            );
        }

        // Feed exact homogeneous controls via `solidcore`'s `NurbSurface` ingress (zero P=H/W rounding).
        let to_nurb = |net: &[H]| -> NurbSurface {
            let rows: Vec<Vec<CPoint>> = net
                .chunks_exact(2)
                .map(|pair| {
                    pair.iter()
                        .map(|h| CPoint::new(h[0], h[1], h[2], h[3]))
                        .collect()
                })
                .collect();
            NurbSurface::new(rows, 4, 1, uk.clone(), vk.clone()).unwrap()
        };
        let nurb_a = to_nurb(&a_h);
        let nurb_b = to_nurb(&b_h);
        let sides = [
            side_from_nurb(&nurb_a, 0).unwrap(),
            side_from_nurb(&nurb_b, 1).unwrap(),
        ];
        assert!(sides[0].pieces().iter().all(Piece::is_exact_from_patch));
        assert!(sides[1].pieces().iter().all(Piece::is_exact_from_patch));

        let trims = [
            TrimRect::new(0.0, 1.0, 0.0, 0.5),
            TrimRect::new(0.0, 1.0, 0.0, 1.0),
        ];
        let cert = clip_curved_branch(&sides, &trims, &oracle_seed()).unwrap();

        assert_eq!(cert.scope, BranchScope::SingleCertifiedBranchOnly);
        assert_eq!(cert.axis, SweepAxis::SurfaceAU);
        assert_eq!(cert.span, [0.0, 1.0]);

        let lo_exact = 16387.0 / 32768.0;
        let hi_exact = 16389.0 / 32768.0;

        // Check the two exact trim-wall `v_A = 0.5` crossing brackets.
        let v_events: Vec<&CertifiedTrimEvent> = cert
            .events
            .iter()
            .filter(|e| e.wall == TrimWall::SurfaceAVMax)
            .collect();
        assert_eq!(v_events.len(), 2, "expected 2 v_A=0.5 events: {v_events:?}");
        assert!(
            v_events[0].t_bracket[0] <= lo_exact && lo_exact <= v_events[0].t_bracket[1],
            "left event {:?} missed 16387/32768",
            v_events[0].t_bracket
        );
        assert_eq!(v_events[0].crossing_sign, 1);
        assert!(
            v_events[1].t_bracket[0] <= hi_exact && hi_exact <= v_events[1].t_bracket[1],
            "right event {:?} missed 16389/32768",
            v_events[1].t_bracket
        );
        assert_eq!(v_events[1].crossing_sign, -1);
        assert!(v_events[0].t_bracket[1] < v_events[1].t_bracket[0]);

        // Full in/out gap signs: ExactInside, Outside, ExactInside.
        assert_eq!(cert.gaps.len(), 3, "gaps: {:?}", cert.gaps);
        assert_eq!(cert.gaps[0].label, GapLabel::ExactInside);
        assert_eq!(cert.gaps[1].label, GapLabel::Outside);
        assert_eq!(cert.gaps[2].label, GapLabel::ExactInside);
        assert!(
            lo_exact < cert.gaps[1].probe_t && cert.gaps[1].probe_t < hi_exact,
            "outside gap probe {} not in (16387/32768, 16389/32768)",
            cert.gaps[1].probe_t
        );

        // Two retained clipped runs matching [[0, 16387/32768], [16389/32768, 1]].
        assert_eq!(cert.runs.len(), 2, "runs: {:?}", cert.runs);
        assert_eq!(cert.runs[0].kind, GapLabel::ExactInside);
        assert_eq!(cert.runs[1].kind, GapLabel::ExactInside);
        assert!(cert.runs[0].start_t_bracket[0] == 0.0 && cert.runs[0].start_t_bracket[1] < 1e-12);
        assert!(
            cert.runs[0].end_t_bracket[0] <= lo_exact && lo_exact <= cert.runs[0].end_t_bracket[1]
        );
        assert!(
            cert.runs[1].start_t_bracket[0] <= hi_exact
                && hi_exact <= cert.runs[1].start_t_bracket[1]
        );
        assert!(
            cert.runs[1].end_t_bracket[0] > 1.0 - 1e-12 && cert.runs[1].end_t_bracket[1] == 1.0
        );
    }

    /// The same oracle when patch A is already cut to `v ∈ [0, 0.5]` as its own knot domain
    /// (`T_A = D_A = [0, 1] × [0, 0.5]`): collar continuation proves the exact same two
    /// retained runs and outside gap without ever claiming a collar point as `ExactInside`.
    #[test]
    fn oracle_pre_trimmed_domain_patch_matches_face_trim_certificate() {
        let rho = det::powi(2.0, -30);
        let (a_full, b_h, uk, _) = oracle_homogeneous_nets(rho);
        // Restrict A's linear v-column from [0, 1] (h in [-1, 1]) to [0, 0.5] (h in [-1, 0]):
        // v = 0.5 is exact midpoint 0.5 * (col0 + col1) -> Z = 0 bit-exactly.
        let mut a_half = Vec::with_capacity(10);
        for pair in a_full.chunks_exact(2) {
            let p0 = pair[0];
            let p1 = pair[1];
            let mid = [
                0.5 * (p0[0] + p1[0]),
                0.5 * (p0[1] + p1[1]),
                0.5 * (p0[2] + p1[2]),
                0.5 * (p0[3] + p1[3]),
            ];
            a_half.push(p0);
            a_half.push(mid);
        }
        let vk_a = vec![0.0, 0.0, 0.5, 0.5];
        let vk_b = vec![0.0, 0.0, 1.0, 1.0];
        let sides = [
            Side::from_homogeneous(4, 1, 5, 2, &a_half, &uk, &vk_a, 0).unwrap(),
            Side::from_homogeneous(4, 1, 5, 2, &b_h, &uk, &vk_b, 1).unwrap(),
        ];
        let trims = [
            TrimRect::from_domain(sides[0].domain()),
            TrimRect::from_domain(sides[1].domain()),
        ];
        let cert = clip_curved_branch(&sides, &trims, &oracle_seed()).unwrap();
        assert_eq!(cert.runs.len(), 2);
        assert_eq!(
            cert.gaps.iter().map(|g| g.label).collect::<Vec<_>>(),
            vec![
                GapLabel::ExactInside,
                GapLabel::Outside,
                GapLabel::ExactInside
            ]
        );
        let lo_exact = 16387.0 / 32768.0;
        let hi_exact = 16389.0 / 32768.0;
        assert!(
            cert.runs[0].end_t_bracket[0] <= lo_exact && lo_exact <= cert.runs[0].end_t_bracket[1]
        );
        assert!(
            cert.runs[1].start_t_bracket[0] <= hi_exact
                && hi_exact <= cert.runs[1].start_t_bracket[1]
        );
    }

    /// Exact tangency control (`rho = 0`): `g(t) = -2^-18 (t - 4097/8192)^2` touches `v_A = 0.5`
    /// tangentially at `t = 4097/8192` with zero derivative. Must fail closed with a distinct
    /// `UnresolvedTrimEvent` refusal bracketing `4097/8192` — NEVER claiming zero events or
    /// coalescing `ExactInside | Tangency | ExactInside` into one unbroken run.
    #[test]
    fn exact_trim_tangency_control_fails_closed_as_distinct_unresolved_event() {
        let sides = oracle_sides(0.0);
        let trims = [
            TrimRect::new(0.0, 1.0, 0.0, 0.5),
            TrimRect::new(0.0, 1.0, 0.0, 1.0),
        ];
        let err = clip_curved_branch(&sides, &trims, &oracle_seed()).unwrap_err();
        let c = 4097.0 / 8192.0;
        match err {
            ClipRefusal::UnresolvedTrimEvent {
                wall, t_interval, ..
            } => {
                assert_eq!(wall, TrimWall::SurfaceAVMax);
                assert!(
                    t_interval[0] <= c && c <= t_interval[1],
                    "unresolved tangency bracket {t_interval:?} did not enclose 4097/8192"
                );
            }
            other => panic!("expected UnresolvedTrimEvent refusal for tangency, got {other:?}"),
        }
    }

    /// Strict no-window control (`rho = -2^-30`): `g(t) <= -2^-48 < 0` everywhere on `[0, 1]`.
    /// Must prove ZERO crossings of `v_A = 0.5` and retain the single unbroken `ExactInside` run `[0, 1]`.
    #[test]
    fn strict_no_window_control_proves_zero_trim_crossings_and_single_run() {
        let sides = oracle_sides(-det::powi(2.0, -30));
        let trims = [
            TrimRect::new(0.0, 1.0, 0.0, 0.5),
            TrimRect::new(0.0, 1.0, 0.0, 1.0),
        ];
        let cert = clip_curved_branch(&sides, &trims, &oracle_seed()).unwrap();
        assert!(
            !cert.events.iter().any(|e| e.wall == TrimWall::SurfaceAVMax),
            "unexpected v_A=0.5 events: {:?}",
            cert.events
        );
        assert_eq!(cert.gaps.len(), 1);
        assert_eq!(cert.gaps[0].label, GapLabel::ExactInside);
        assert_eq!(cert.runs.len(), 1);
        assert!(cert.runs[0].start_t_bracket[0] == 0.0 && cert.runs[0].start_t_bracket[1] < 1e-12);
        assert!(
            cert.runs[0].end_t_bracket[0] > 1.0 - 1e-12 && cert.runs[0].end_t_bracket[1] == 1.0
        );
    }

    /// Sub-ULP outside-window test (`rho = 2^-36`, peak `g(c) = 2^-54`, so `v_A*(c) = 0.5 + 2^-55`,
    /// 8× smaller than 1 ULP of `0.5`!): the wall-centered Krawczyk displacement proof still
    /// resolves the outside gap OR fails closed cleanly — never falsely claiming all-inside!
    #[test]
    fn sub_ulp_outside_window_resolves_or_refuses_never_claims_all_inside() {
        let rho = det::powi(2.0, -36); // sqrt(rho) = 2^-18, g(c) = 2^-54, v_A - 0.5 = 2^-55 < ulp(0.5)
        let sides = oracle_sides(rho);
        let trims = [
            TrimRect::new(0.0, 1.0, 0.0, 0.5),
            TrimRect::new(0.0, 1.0, 0.0, 1.0),
        ];
        let res = clip_curved_branch(&sides, &trims, &oracle_seed());
        match res {
            Ok(cert) => {
                // Wall-centered displacement actually certifies even this 2^-55 excursion!
                let c = 4097.0 / 8192.0;
                let half = det::powi(2.0, -18);
                assert_eq!(cert.runs.len(), 2);
                assert_eq!(cert.gaps[1].label, GapLabel::Outside);
                assert!(
                    cert.runs[0].end_t_bracket[0] <= c - half
                        && c - half <= cert.runs[0].end_t_bracket[1]
                );
                assert!(
                    cert.runs[1].start_t_bracket[0] <= c + half
                        && c + half <= cert.runs[1].start_t_bracket[1]
                );
            }
            Err(
                ClipRefusal::UnresolvedTrimEvent { .. } | ClipRefusal::UnresolvedGapSign { .. },
            ) => {
                // Fail-closed refusal is also safe; falsely claiming 1 run is forbidden.
            }
            Err(other) => panic!("unexpected refusal kind: {other:?}"),
        }
    }

    /// Coverage-unknown control: inflating `hom_err[2]` on surface B past the `2^-48` excursion
    /// makes the trim sign genuinely unknown; the clipper MUST refuse fail-closed.
    #[test]
    fn uncertain_homogeneous_error_spanning_trim_refuses_fail_closed() {
        let rho = det::powi(2.0, -30);
        let (a_h, b_h, uk, vk) = oracle_homogeneous_nets(rho);
        let side_a = Side::from_homogeneous(4, 1, 5, 2, &a_h, &uk, &vk, 0).unwrap();
        let b_errs = vec![[0.0, 0.0, det::powi(2.0, -38), 0.0]; b_h.len()];
        let side_b =
            Side::from_homogeneous_with_err(4, 1, 5, 2, &b_h, Some(&b_errs), &uk, &vk, 1).unwrap();
        let trims = [
            TrimRect::new(0.0, 1.0, 0.0, 0.5),
            TrimRect::new(0.0, 1.0, 0.0, 1.0),
        ];
        let err = clip_curved_branch(&[side_a, side_b], &trims, &oracle_seed()).unwrap_err();
        assert!(
            matches!(
                err,
                ClipRefusal::UnresolvedTrimEvent { .. } | ClipRefusal::UnresolvedGapSign { .. }
            ),
            "expected fail-closed refusal under unknown trim coverage, got {err:?}"
        );
    }

    /// Nominal conic / approximate hint seeds ONLY: passing wrong nominal hints that suggest
    /// `v_A = 0.4` everywhere (missing the outside gap) cannot override the actual surfaces'
    /// certified events and gap signs.
    #[test]
    fn nominal_hints_seed_only_and_cannot_override_actual_events() {
        let sides = oracle_sides(det::powi(2.0, -30));
        let trims = [
            TrimRect::new(0.0, 1.0, 0.0, 0.5),
            TrimRect::new(0.0, 1.0, 0.0, 1.0),
        ];
        let mut seed = oracle_seed();
        // Deliberately biased nominal conic hints lying strictly inside `v_A = 0.4 < 0.5`.
        seed.nominal_hints = (0..=16)
            .map(|i| {
                let t = f64::from(i) / 16.0;
                [t, 0.4, t, 0.5]
            })
            .collect();
        let cert = clip_curved_branch(&sides, &trims, &seed).unwrap();
        assert_eq!(cert.runs.len(), 2);
        assert_eq!(cert.gaps[1].label, GapLabel::Outside);
    }

    /// Surface-tangency control: two tangent cylinders (`x^2 + y^2 = 1` and `(x - 2)^2 + y^2 = 1`
    /// tangent along `(1, 0, z)`) have singular SSI Jacobian everywhere; tube continuation MUST
    /// refuse fail-closed rather than emitting a bogus transverse branch.
    #[test]
    fn tangent_surfaces_refuse_tube_continuation() {
        let uk = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let vk = vec![0.0, 0.0, 1.0, 1.0];
        // Rational quadratic arc on x^2 + y^2 = 1 near (1, 0): t in [-1/2, 1/2] mapped to u in [0, 1]:
        // Better: simple polynomial parabolic cylinders x = 1 - y^2 and x = 1 + y^2, tangent along (1, 0, z).
        // P_A(u, v) = (1 - (u - 0.5)^2, u - 0.5, v), P_B(u, v) = (1 + (u - 0.5)^2, u - 0.5, v).
        // Quadratic Bernstein of (u - 0.5)^2 on [0, 1]: [0.25, -0.25, 0.25].
        let a_h: Vec<H> = [(0.75, -0.5), (1.25, 0.0), (0.75, 0.5)]
            .into_iter()
            .flat_map(|(x, y)| [[x, y, 0.0, 1.0], [x, y, 1.0, 1.0]])
            .collect();
        let b_h: Vec<H> = [(1.25, -0.5), (0.75, 0.0), (1.25, 0.5)]
            .into_iter()
            .flat_map(|(x, y)| [[x, y, 0.0, 1.0], [x, y, 1.0, 1.0]])
            .collect();
        let sides = [
            Side::from_homogeneous(2, 1, 3, 2, &a_h, &uk, &vk, 0).unwrap(),
            Side::from_homogeneous(2, 1, 3, 2, &b_h, &uk, &vk, 1).unwrap(),
        ];
        let trims = [
            TrimRect::from_domain(sides[0].domain()),
            TrimRect::from_domain(sides[1].domain()),
        ];
        let seed = BranchSeed {
            axis: SweepAxis::SurfaceAV,
            span: [0.0, 1.0],
            start_uv: [0.5, 0.0, 0.5, 0.0],
            start_anchor: None,
            nominal_hints: Vec::new(),
        };
        let err = clip_curved_branch(&sides, &trims, &seed).unwrap_err();
        assert!(
            matches!(
                err,
                ClipRefusal::SeedNotCertified(_) | ClipRefusal::TubeContinuationFailed { .. }
            ),
            "expected fail-closed refusal on tangent surfaces, got {err:?}"
        );
    }

    /// Uncertified periodic seam slit (`2^-45` gap on a legacy-closed tube) MUST be refused
    /// before clipping rather than hiding its slit carriers.
    #[test]
    fn uncertified_periodic_seam_slit_is_refused() {
        let gap = det::powi(2.0, -45);
        let uk = vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0];
        let vk = vec![0.0, 0.0, 1.0, 1.0];
        let a_h: Vec<H> = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (0.0, gap)]
            .into_iter()
            .flat_map(|(x, y)| [[x, y, 0.0, 1.0], [x, y, 1.0, 1.0]])
            .collect();
        let b_h: Vec<H> = vec![
            [-1.0, -1.0, 0.5, 1.0],
            [-1.0, 2.0, 0.5, 1.0],
            [2.0, -1.0, 0.5, 1.0],
            [2.0, 2.0, 0.5, 1.0],
        ];
        let sides = [
            Side::from_homogeneous(1, 1, 5, 2, &a_h, &uk, &vk, 0).unwrap(),
            Side::from_homogeneous(1, 1, 2, 2, &b_h, &vk, &vk, 1).unwrap(),
        ];
        let trims = [
            TrimRect::from_domain(sides[0].domain()),
            TrimRect::from_domain(sides[1].domain()),
        ];
        let seed = BranchSeed {
            axis: SweepAxis::SurfaceAU,
            span: [0.0, 0.25],
            start_uv: [0.0, 0.5, 0.33, 0.33],
            start_anchor: None,
            nominal_hints: Vec::new(),
        };
        assert!(matches!(
            clip_curved_branch(&sides, &trims, &seed),
            Err(ClipRefusal::InvalidInput(_))
        ));
    }

    /// 3D-rotated exact rational pair (no coordinate axis aligns with the separation normal):
    /// applies the exact rational orthogonal matrix `R = (1/9) * [[1, -8, 4], [4, 4, 7], [-8, 1, 4]]`
    /// (`R^T R = I`, exact in binary64 at `height_scale = 2^-10` with the same exact simple trim
    /// roots `16387/32768` and `16389/32768`, still missed by all 4097 dyadic probes), confirming
    /// our certificate relies on NO axis-aligned coordinate assumptions.
    #[test]
    fn rotated_3d_rational_curved_pair_certifies_exact_trim_events() {
        let rho = det::powi(2.0, -30);
        let height_scale = det::powi(2.0, -10);
        let (a_raw, b_raw, uk, vk) = oracle_homogeneous_nets_scaled(rho, height_scale);
        let exact_lin = |a: f64, x: f64, b: f64, y: f64, c: f64, z: f64| -> f64 {
            let ax = a * x;
            let by = b * y;
            let cz = c * z;
            let (s1, e1) = two_sum_exact(ax, by);
            let (s2, e2) = two_sum_exact(s1, cz);
            assert_eq!(e1, 0.0, "rotation term rounded");
            assert_eq!(e2, 0.0, "rotation term rounded");
            s2
        };
        let rot = |net: &[H]| -> Vec<H> {
            net.iter()
                .map(|&[x, y, z, w]| {
                    [
                        exact_lin(1.0, x, -8.0, y, 4.0, z),
                        exact_lin(4.0, x, 4.0, y, 7.0, z),
                        exact_lin(-8.0, x, 1.0, y, 4.0, z),
                        9.0 * w,
                    ]
                })
                .collect()
        };
        let sides = [
            Side::from_homogeneous(4, 1, 5, 2, &rot(&a_raw), &uk, &vk, 0).unwrap(),
            Side::from_homogeneous(4, 1, 5, 2, &rot(&b_raw), &uk, &vk, 1).unwrap(),
        ];
        let trims = [
            TrimRect::new(0.0, 1.0, 0.0, 0.5),
            TrimRect::new(0.0, 1.0, 0.0, 1.0),
        ];
        let c = 4097.0 / 8192.0;
        let g0 = height_scale * (rho - c * c);
        let anchor0 = [
            (1.0 + 4.0 * g0) / 9.0,
            (4.0 + 7.0 * g0) / 9.0,
            (-8.0 + 4.0 * g0) / 9.0,
        ];
        let seed = BranchSeed {
            axis: SweepAxis::SurfaceAU,
            span: [0.0, 1.0],
            start_uv: [0.0, 0.5, 0.0, 0.5],
            start_anchor: Some((anchor0, 1e-12)),
            nominal_hints: Vec::new(),
        };
        let cert = clip_curved_branch(&sides, &trims, &seed).unwrap();
        let lo_exact = 16387.0 / 32768.0;
        let hi_exact = 16389.0 / 32768.0;
        assert_eq!(cert.runs.len(), 2);
        assert_eq!(
            cert.gaps.iter().map(|g| g.label).collect::<Vec<_>>(),
            vec![
                GapLabel::ExactInside,
                GapLabel::Outside,
                GapLabel::ExactInside
            ]
        );
        assert!(
            cert.runs[0].end_t_bracket[0] <= lo_exact && lo_exact <= cert.runs[0].end_t_bracket[1]
        );
        assert!(
            cert.runs[1].start_t_bracket[0] <= hi_exact
                && hi_exact <= cert.runs[1].start_t_bracket[1]
        );
    }

    /// Multi-span exact rational B-spline oracle (with interior knots `u = 0.5, 0.25, 0.75`
    /// inserted in exact dyadic order via Boehm knot insertion so the interior knot `u = 0.5`
    /// sits right beside the sub-probe outside gap `(16387/32768, 16389/32768)`): proves exact
    /// clipping works seamlessly across verified `C^0` interior knots!
    #[test]
    fn multi_span_bspline_oracle_certifies_across_interior_knots() {
        let rho = det::powi(2.0, -30);
        let (a_h, b_h, uk, vk) = oracle_homogeneous_nets(rho);
        let refine_u = |net: &[H]| -> (Vec<H>, Vec<f64>) {
            // Insert `0.5` first to multiplicity 4 (exact dyadic `alpha = 0.5`), then `0.25` and
            // `0.75` to multiplicity 4 (exact dyadic `alpha = 0.5` on `[0, 0.5]` and `[0.5, 1]`),
            // yielding a 4-span exact clamped B-spline with zero preprocessing rounding error.
            let mut cols: [Vec<H>; 2] = [Vec::new(), Vec::new()];
            for pair in net.chunks_exact(2) {
                cols[0].push(pair[0]);
                cols[1].push(pair[1]);
            }
            let mut knots = uk.clone();
            for &t in &[
                0.5_f64, 0.5, 0.5, 0.5, 0.25, 0.25, 0.25, 0.25, 0.75, 0.75, 0.75, 0.75,
            ] {
                let mut next_knots = knots.clone();
                for col in &mut cols {
                    let ivls: Vec<HIvl> = col
                        .iter()
                        .map(|h| [(h[0], h[0]), (h[1], h[1]), (h[2], h[2]), (h[3], h[3])])
                        .collect();
                    let (nk, np, _) =
                        crate::patches::patch::insert_knot(&knots, 4, col, &ivls, t).unwrap();
                    next_knots = nk;
                    *col = np;
                }
                knots = next_knots;
            }
            let mut out = Vec::with_capacity(cols[0].len() * 2);
            for (c0, c1) in cols[0].iter().zip(&cols[1]) {
                out.push(*c0);
                out.push(*c1);
            }
            (out, knots)
        };
        let (a_ref, uk_a) = refine_u(&a_h);
        let (b_ref, uk_b) = refine_u(&b_h);
        let u_count = a_ref.len() / 2;
        assert_eq!(u_count, 17);
        let sides = [
            Side::from_homogeneous(4, 1, u_count, 2, &a_ref, &uk_a, &vk, 0).unwrap(),
            Side::from_homogeneous(4, 1, u_count, 2, &b_ref, &uk_b, &vk, 1).unwrap(),
        ];
        assert_eq!(sides[0].pieces().len(), 4);
        assert_eq!(sides[1].pieces().len(), 4);
        assert!(sides[0].pieces().iter().all(Piece::is_exact_from_patch));
        assert!(sides[1].pieces().iter().all(Piece::is_exact_from_patch));
        let trims = [
            TrimRect::new(0.0, 1.0, 0.0, 0.5),
            TrimRect::new(0.0, 1.0, 0.0, 1.0),
        ];
        let cert = clip_curved_branch(&sides, &trims, &oracle_seed()).unwrap();
        let lo_exact = 16387.0 / 32768.0;
        let hi_exact = 16389.0 / 32768.0;
        assert_eq!(cert.runs.len(), 2);
        assert_eq!(
            cert.gaps.iter().map(|g| g.label).collect::<Vec<_>>(),
            vec![
                GapLabel::ExactInside,
                GapLabel::Outside,
                GapLabel::ExactInside
            ]
        );
        assert!(
            cert.runs[0].end_t_bracket[0] <= lo_exact && lo_exact <= cert.runs[0].end_t_bracket[1]
        );
        assert!(
            cert.runs[1].start_t_bracket[0] <= hi_exact
                && hi_exact <= cert.runs[1].start_t_bracket[1]
        );
    }

    /// Simultaneous trim-corner crossing (two distinct trim walls cross at exact `t = 0.5`):
    /// overlapping event brackets MUST refuse fail-closed rather than guessing crossing order.
    #[test]
    fn simultaneous_corner_trim_crossing_refuses_fail_closed() {
        // P_A(u, v) = (u, v, 0), P_B(u, v) = (u, u, v - 0.5) => SSI is u_A = t, v_A = t, u_B = t, v_B = 0.5.
        // Trim A to u <= 0.5 AND v <= 0.5 -> sweep wall u_A = 0.5 and non-sweep wall v_A = 0.5
        // both cross at exact t = 0.5!
        let k = vec![0.0, 0.0, 1.0, 1.0];
        let a_h: Vec<H> = vec![
            [0.0, 0.0, 0.0, 1.0],
            [0.0, 1.0, 0.0, 1.0],
            [1.0, 0.0, 0.0, 1.0],
            [1.0, 1.0, 0.0, 1.0],
        ];
        let b_h: Vec<H> = vec![
            [0.0, 0.0, -0.5, 1.0],
            [0.0, 0.0, 0.5, 1.0],
            [1.0, 1.0, -0.5, 1.0],
            [1.0, 1.0, 0.5, 1.0],
        ];
        let sides = [
            Side::from_homogeneous(1, 1, 2, 2, &a_h, &k, &k, 0).unwrap(),
            Side::from_homogeneous(1, 1, 2, 2, &b_h, &k, &k, 1).unwrap(),
        ];
        let trims = [
            TrimRect::new(0.0, 0.5, 0.0, 0.5),
            TrimRect::new(0.0, 1.0, 0.0, 1.0),
        ];
        let seed = BranchSeed {
            axis: SweepAxis::SurfaceAU,
            span: [0.0, 1.0],
            start_uv: [0.0, 0.0, 0.0, 0.5],
            start_anchor: None,
            nominal_hints: Vec::new(),
        };
        assert!(matches!(
            clip_curved_branch(&sides, &trims, &seed),
            Err(ClipRefusal::OverlappingOrClusteredEvents { .. })
        ));
    }

    /// Turning point in chosen sweep axis: parabolic intersection `y = 4 (u - 0.5)^2` is
    /// non-monotone in `y` (`SurfaceBV`) with turning point at `u = 0.5`, so sweeping along
    /// `SurfaceBV` MUST fail closed (`TubeContinuationFailed`); sweeping along the monotone axis
    /// `SurfaceAU` refuses when a trim wall touches the parabola's vertex tangentially (`v_B >= 0`)
    /// and certifies cleanly when the vertex lies strictly inside the trim (`v_B ∈ [-0.25, 0.25]`).
    #[test]
    fn turning_point_in_sweep_axis_refuses_while_monotone_axis_certifies() {
        // P_A(u, v) = (u, 4 (u - 0.5)^2, v), P_B(u, v) = (u, v, 0.5) on v_B ∈ [-0.5, 1.0].
        // SSI: u_A = t, v_A = 0.5, u_B = t, v_B = 4 (t - 0.5)^2 (turns around in v_B at t = 0.5!).
        let uk_a = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let k1 = vec![0.0, 0.0, 1.0, 1.0];
        let kv_b = vec![-0.5, -0.5, 1.0, 1.0];
        let a_h: Vec<H> = [(0.0, 1.0), (0.5, -1.0), (1.0, 1.0)]
            .into_iter()
            .flat_map(|(x, y)| [[x, y, 0.0, 1.0], [x, y, 1.0, 1.0]])
            .collect();
        let b_h: Vec<H> = vec![
            [0.0, -0.5, 0.5, 1.0],
            [0.0, 1.0, 0.5, 1.0],
            [1.0, -0.5, 0.5, 1.0],
            [1.0, 1.0, 0.5, 1.0],
        ];
        let sides = [
            Side::from_homogeneous(2, 1, 3, 2, &a_h, &uk_a, &k1, 0).unwrap(),
            Side::from_homogeneous(1, 1, 2, 2, &b_h, &k1, &kv_b, 1).unwrap(),
        ];

        // 1. Non-monotone sweep along `SurfaceBV` hits turning point at `v_B = 0` -> fails closed!
        let trims_interior = [
            TrimRect::new(0.0, 1.0, 0.0, 1.0),
            TrimRect::new(0.0, 1.0, -0.25, 0.25),
        ];
        let bad_seed = BranchSeed {
            axis: SweepAxis::SurfaceBV,
            span: [0.0, 0.5],
            start_uv: [0.5, 0.5, 0.5, 0.0],
            start_anchor: None,
            nominal_hints: Vec::new(),
        };
        assert!(matches!(
            clip_curved_branch(&sides, &trims_interior, &bad_seed),
            Err(ClipRefusal::SeedNotCertified(_) | ClipRefusal::TubeContinuationFailed { .. })
        ));

        // 2. Monotone sweep along `SurfaceAU` with trim wall `v_B = 0` tangent to vertex at `t = 0.5`
        //    MUST refuse fail-closed with `UnresolvedTrimEvent` on `SurfaceBVMin`!
        let trims_tangent = [
            TrimRect::new(0.0, 1.0, 0.0, 1.0),
            TrimRect::new(0.0, 1.0, 0.0, 0.25),
        ];
        let good_seed = BranchSeed {
            axis: SweepAxis::SurfaceAU,
            span: [0.0, 1.0],
            start_uv: [0.0, 0.5, 0.0, 1.0],
            start_anchor: None,
            nominal_hints: Vec::new(),
        };
        assert!(matches!(
            clip_curved_branch(&sides, &trims_tangent, &good_seed),
            Err(ClipRefusal::UnresolvedTrimEvent {
                wall: TrimWall::SurfaceBVMin,
                ..
            })
        ));

        // 3. Monotone sweep along `SurfaceAU` with vertex strictly inside `v_B ∈ [-0.25, 0.25]`
        //    certifies the exact parabola clipped to `4(t - 0.5)^2 <= 0.25` <=> `t ∈ [0.25, 0.75]`!
        let cert = clip_curved_branch(&sides, &trims_interior, &good_seed).unwrap();
        assert_eq!(cert.runs.len(), 1);
        assert_eq!(
            cert.gaps.iter().map(|g| g.label).collect::<Vec<_>>(),
            vec![GapLabel::Outside, GapLabel::ExactInside, GapLabel::Outside]
        );
        assert!(cert.runs[0].start_t_bracket[0] <= 0.25 && 0.25 <= cert.runs[0].start_t_bracket[1]);
        assert!(cert.runs[0].end_t_bracket[0] <= 0.75 && 0.75 <= cert.runs[0].end_t_bracket[1]);
    }

    /// Wrong-branch 3D anchor MUST be rejected (`SeedNotCertified`) rather than silently
    /// snapping onto a different SSI sheet.
    #[test]
    fn wrong_branch_anchor_refuses_ownership() {
        let sides = oracle_sides(det::powi(2.0, -30));
        let trims = [
            TrimRect::new(0.0, 1.0, 0.0, 0.5),
            TrimRect::new(0.0, 1.0, 0.0, 1.0),
        ];
        let mut seed = oracle_seed();
        seed.start_anchor = Some(([0.0, 1.0, 0.0], 1e-3));
        assert!(matches!(
            clip_curved_branch(&sides, &trims, &seed),
            Err(ClipRefusal::SeedNotCertified(_))
        ));
    }

    /// Endpoint micro-arc guard: with exact homogeneous weight `w = 3` and bit-exact binary64
    /// control poles (`1.5 - eps` at `u = 0` and `1.875 - eps` at `u = 0.125`, both in `[1, 2)`
    /// where `ulp = f64::EPSILON`), `P_B(u, v) = (u, 0.5 - eps/3 + u, v - 0.5)` is strictly
    /// `ExactInside` at `t = 0`, exits `v_A = 0.5` at exact `t* = 2^-52 / 3 ≈ 7.401e-17 > 0`,
    /// and is `Outside` for all `t > t*`. Either the clipper must explicitly retain that micro-arc
    /// or refuse fail-closed — it MUST NEVER silently report zero runs!
    #[test]
    fn endpoint_exiting_micro_arc_never_silently_drops_the_micro_arc() {
        let k_a = vec![0.0, 0.0, 1.0, 1.0];
        let ku_b = vec![0.0, 0.0, 0.125, 0.125];
        let a_h: Vec<H> = vec![
            [0.0, 0.0, 0.0, 1.0],
            [0.0, 1.0, 0.0, 1.0],
            [1.0, 0.0, 0.0, 1.0],
            [1.0, 1.0, 0.0, 1.0],
        ];
        // P_B(u, v) = (u, (1.5 - eps)/3 + u, v - 0.5) on u ∈ [0, 0.125], weight = 3:
        // at u = 0: 3*y = 1.5 - eps (exact); at u = 0.125: 3*y = 1.875 - eps (exact).
        let eps = f64::EPSILON;
        let (y0, e0) = two_sum_exact(1.5, -eps);
        let (y1, e1) = two_sum_exact(1.875, -eps);
        assert_eq!(e0, 0.0, "1.5 - eps must be bit-exact in binary64");
        assert_eq!(e1, 0.0, "1.875 - eps must be bit-exact in binary64");
        let b_h: Vec<H> = vec![
            [0.0, y0, -1.5, 3.0],
            [0.0, y0, 1.5, 3.0],
            [0.375, y1, -1.5, 3.0],
            [0.375, y1, 1.5, 3.0],
        ];
        let sides = [
            Side::from_homogeneous(1, 1, 2, 2, &a_h, &k_a, &k_a, 0).unwrap(),
            Side::from_homogeneous(1, 1, 2, 2, &b_h, &ku_b, &k_a, 1).unwrap(),
        ];
        let trims = [
            TrimRect::new(0.0, 1.0, 0.0, 0.5),
            TrimRect::new(0.0, 0.125, 0.0, 1.0),
        ];
        let seed = BranchSeed {
            axis: SweepAxis::SurfaceAU,
            span: [0.0, 0.125],
            start_uv: [0.0, 0.5, 0.0, 0.5],
            start_anchor: None,
            nominal_hints: Vec::new(),
        };
        match clip_curved_branch(&sides, &trims, &seed) {
            Ok(cert) => {
                assert_eq!(
                    cert.runs.len(),
                    1,
                    "must not drop the 2^-52/3 ≈ 7.401e-17 endpoint micro-arc"
                );
                assert_eq!(cert.runs[0].kind, GapLabel::ExactInside);
            }
            Err(ClipRefusal::OverlappingOrClusteredEvents { .. }) => {
                // Fail-closed refusal when micro-arc sits inside the start event bracket.
            }
            Err(other) => panic!("unexpected refusal: {other:?}"),
        }
    }

    /// Multi-branch honesty test: two parallel sheets of an SSI (`x = ±0.5` on a quadratic
    /// folded patch against a plane `x = 0.25`) — certifying the branch seeded at `u_A = 0.75`
    /// explicitly reports `BranchScope::SingleCertifiedBranchOnly` and never jumps onto the
    /// symmetric branch at `u_A = 0.25` (nor claims that no second branch exists).
    #[test]
    fn two_branch_pair_certifies_only_seeded_branch_without_claiming_all_branches() {
        // P_A(u, v) = (4 (u - 0.5)^2, v, u), quadratic Bernstein of 4(u - 0.5)^2 = [1, -1, 1].
        // P_B(u, v) = (0.25, v, u).
        // Exact SSI has TWO distinct branches: u_A = 0.25 (left) and u_A = 0.75 (right),
        // both transverse over v ∈ [0, 1]. Trim A to u_A ∈ [0.6, 1.0], v_A ∈ [0.2, 0.8].
        let uk_a = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let vk = vec![0.0, 0.0, 1.0, 1.0];
        let a_h: Vec<H> = [(1.0, 0.0), (-1.0, 0.5), (1.0, 1.0)]
            .into_iter()
            .flat_map(|(x, z)| [[x, 0.0, z, 1.0], [x, 1.0, z, 1.0]])
            .collect();
        let b_h: Vec<H> = vec![
            [0.25, 0.0, 0.0, 1.0],
            [0.25, 1.0, 0.0, 1.0],
            [0.25, 0.0, 1.0, 1.0],
            [0.25, 1.0, 1.0, 1.0],
        ];
        let sides = [
            Side::from_homogeneous(2, 1, 3, 2, &a_h, &uk_a, &vk, 0).unwrap(),
            Side::from_homogeneous(1, 1, 2, 2, &b_h, &vk, &vk, 1).unwrap(),
        ];
        let trims = [
            TrimRect::new(0.6, 1.0, 0.2, 0.8),
            TrimRect::new(0.0, 1.0, 0.0, 1.0),
        ];
        let seed_right = BranchSeed {
            axis: SweepAxis::SurfaceAV,
            span: [0.0, 1.0],
            start_uv: [0.75, 0.0, 0.75, 0.0],
            start_anchor: Some(([0.25, 0.0, 0.75], 1e-6)),
            nominal_hints: Vec::new(),
        };
        let cert = clip_curved_branch(&sides, &trims, &seed_right).unwrap();
        assert_eq!(cert.scope, BranchScope::SingleCertifiedBranchOnly);
        assert_eq!(cert.runs.len(), 1);
        assert_eq!(cert.runs[0].start_t_bracket, [0.2, 0.2]);
        assert_eq!(cert.runs[0].end_t_bracket, [0.8, 0.8]);
        // Probe on the certified run stays strictly on the right branch (u_A = 0.75).
        let inside_gap = cert
            .gaps
            .iter()
            .find(|g| g.label == GapLabel::ExactInside)
            .unwrap();
        assert!(inside_gap.probe_uv_box[0].0 > 0.74 && inside_gap.probe_uv_box[0].1 < 0.76);
    }

    /// Discontinuous (`C^-1`) interior knot control: two bilinear spans with knot multiplicity
    /// `degree + 1` at `u = 0.5` and a tiny `1e-6` 3D step jump across `u = 0.5` MUST fail
    /// closed during continuation rather than gluing across a broken seam.
    #[test]
    fn discontinuous_interior_knot_refuses_fail_closed() {
        // Degree-1 B-spline on u ∈ [0, 1] with interior knot 0.5 of multiplicity 2 (C^-1 jump!):
        // span [0, 0.5]: P_A(u, v) = (u, v, 0); span [0.5, 1.0]: P_A(u, v) = (u, v + 1e-6, 0).
        let uk_a = vec![0.0, 0.0, 0.5, 0.5, 1.0, 1.0];
        let k1 = vec![0.0, 0.0, 1.0, 1.0];
        let jump = 1e-6;
        let a_h: Vec<H> = vec![
            [0.0, 0.0, 0.0, 1.0],
            [0.0, 1.0, 0.0, 1.0],
            [0.5, 0.0, 0.0, 1.0],
            [0.5, 1.0, 0.0, 1.0],
            [0.5, jump, 0.0, 1.0],
            [0.5, 1.0 + jump, 0.0, 1.0],
            [1.0, jump, 0.0, 1.0],
            [1.0, 1.0 + jump, 0.0, 1.0],
        ];
        let b_h: Vec<H> = vec![
            [0.0, 0.5, -0.5, 1.0],
            [0.0, 0.5, 0.5, 1.0],
            [1.0, 0.5, -0.5, 1.0],
            [1.0, 0.5, 0.5, 1.0],
        ];
        let sides = [
            Side::from_homogeneous(1, 1, 4, 2, &a_h, &uk_a, &k1, 0).unwrap(),
            Side::from_homogeneous(1, 1, 2, 2, &b_h, &k1, &k1, 1).unwrap(),
        ];
        assert!(
            !sides[0].interior_exact(),
            "test patch must have uncertified C^-1 interior knot"
        );
        let trims = [
            TrimRect::from_domain(sides[0].domain()),
            TrimRect::from_domain(sides[1].domain()),
        ];
        let seed = BranchSeed {
            axis: SweepAxis::SurfaceAU,
            span: [0.0, 1.0],
            start_uv: [0.0, 0.5, 0.0, 0.5],
            start_anchor: None,
            nominal_hints: Vec::new(),
        };
        assert!(matches!(
            clip_curved_branch(&sides, &trims, &seed),
            Err(ClipRefusal::TubeContinuationFailed { .. }
                | ClipRefusal::BranchContinuityUnproved { .. })
        ));
    }

    /// Helper building Doot's adversarial endpoint pair:
    /// `A(t, v) = (t, v, 0)` on `[0, 1] × [-1, 1]` and `B(s, w) = (s, g(s), w)` on `[0, 1] × [-1, 1]`,
    /// where `g` has exact quadratic Bernstein coefficients `[-0.5, b1, +0.5]` (`g(0.5) = b1 / 2`).
    fn endpoint_adversarial_sides(b1: f64, b_y_err: Option<f64>) -> [Side; 2] {
        let ku_a = vec![0.0, 0.0, 1.0, 1.0];
        let kv = vec![-1.0, -1.0, 1.0, 1.0];
        let ku_b = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let a_h: Vec<H> = vec![
            [0.0, -1.0, 0.0, 1.0],
            [0.0, 1.0, 0.0, 1.0],
            [1.0, -1.0, 0.0, 1.0],
            [1.0, 1.0, 0.0, 1.0],
        ];
        // Degree-2 in s: x = s has quadratic Bernstein [0, 0.5, 1]; y = g(s) has [-0.5, b1, +0.5].
        let b_h: Vec<H> = [(0.0, -0.5), (0.5, b1), (1.0, 0.5)]
            .into_iter()
            .flat_map(|(x, y)| [[x, y, -1.0, 1.0], [x, y, 1.0, 1.0]])
            .collect();
        let side_a = Side::from_homogeneous(1, 1, 2, 2, &a_h, &ku_a, &kv, 0).unwrap();
        let errs = b_y_err.map(|e| vec![[0.0, e, 0.0, 0.0]; b_h.len()]);
        let side_b =
            Side::from_homogeneous_with_err(2, 1, 3, 2, &b_h, errs.as_deref(), &ku_b, &kv, 1)
                .unwrap();
        [side_a, side_b]
    }

    /// Doot's adversarial endpoint fixture: `g` has quadratic Bernstein `[-1/2, -2*d, +1/2]`
    /// with `d = 2^-60`, so `g(1/2) = -d < 0` and `g` is strictly increasing with sole root
    /// `s* ≈ 1/2 + 2^-60` strictly OUTSIDE requested sweep `[0, 1/2]`. Must NEVER claim an
    /// in-span exit: certifies one unbroken `ExactInside` run to `[0.5, 0.5]` with ZERO
    /// `SurfaceAVMax` crossings. Also verifies the symmetric start-endpoint mirror (`[1/2, 1]`,
    /// `v >= 0`, `b1 = +2*d`).
    #[test]
    fn adversarial_endpoint_just_outside_never_claims_in_span_exit() {
        let d = det::powi(2.0, -60);
        // Right-endpoint case: `g(0.5) = -2^-60 < 0`, root strictly above 0.5.
        let sides = endpoint_adversarial_sides(-2.0 * d, None);
        let trims = [
            TrimRect::new(0.0, 1.0, -1.0, 0.0),
            TrimRect::new(0.0, 1.0, -1.0, 1.0),
        ];
        let seed = BranchSeed {
            axis: SweepAxis::SurfaceAU,
            span: [0.0, 0.5],
            start_uv: [0.0, -0.5, 0.0, 0.0],
            start_anchor: None,
            nominal_hints: Vec::new(),
        };
        let cert = clip_curved_branch(&sides, &trims, &seed).unwrap();
        assert!(
            !cert.events.iter().any(|e| e.wall == TrimWall::SurfaceAVMax),
            "false in-span exit claimed for root outside [0, 0.5]: {:?}",
            cert.events
        );
        assert_eq!(cert.gaps.len(), 1);
        assert_eq!(cert.gaps[0].label, GapLabel::ExactInside);
        assert_eq!(cert.runs.len(), 1);
        assert_eq!(cert.runs[0].kind, GapLabel::ExactInside);
        assert_eq!(cert.runs[0].end_t_bracket, [0.5, 0.5]);

        // Symmetric left-endpoint mirror: `g(0.5) = +2^-60 > 0`, root strictly below 0.5,
        // `A` keeps `v >= 0`, sweep `[0.5, 1.0]`. Must emit zero `SurfaceAVMin` crossings.
        let sides_l = endpoint_adversarial_sides(2.0 * d, None);
        let trims_l = [
            TrimRect::new(0.0, 1.0, 0.0, 1.0),
            TrimRect::new(0.0, 1.0, -1.0, 1.0),
        ];
        let seed_l = BranchSeed {
            axis: SweepAxis::SurfaceAU,
            span: [0.5, 1.0],
            start_uv: [0.5, 0.0, 0.5, 0.0],
            start_anchor: None,
            nominal_hints: Vec::new(),
        };
        let cert_l = clip_curved_branch(&sides_l, &trims_l, &seed_l).unwrap();
        assert!(
            !cert_l
                .events
                .iter()
                .any(|e| e.wall == TrimWall::SurfaceAVMin),
            "false in-span entry claimed for root below [0.5, 1.0]: {:?}",
            cert_l.events
        );
        assert_eq!(cert_l.gaps.len(), 1);
        assert_eq!(cert_l.gaps[0].label, GapLabel::ExactInside);
        assert_eq!(cert_l.runs.len(), 1);
        assert_eq!(cert_l.runs[0].start_t_bracket, [0.5, 0.5]);
    }

    /// Symmetric just-inside control: `g` has quadratic Bernstein `[-1/2, +2*d, +1/2]`
    /// (`d = 2^-60`), so `g(1/2) = +d > 0` and the sole root `s* ≈ 1/2 - 2^-60` lies strictly
    /// INSIDE `[0, 1/2)`:
    /// - When `A` keeps `v <= 0` (exiting at `s*`), independently proves the in-span exit event
    ///   and retains one `ExactInside` run ending at `t_bracket` (`[t_lo, 0.5]`, `t_lo < 0.5`).
    /// - When `A` keeps `v >= 0` (entering at `s*`, leaving a `2^-60` kept micro-arc in `(s*, 0.5]`),
    ///   refuses fail-closed rather than dropping the micro-arc.
    #[test]
    fn endpoint_just_inside_control_proves_in_span_exit_and_guards_entry_micro_arc() {
        let d = det::powi(2.0, -60);
        let sides = endpoint_adversarial_sides(2.0 * d, None);
        let seed = BranchSeed {
            axis: SweepAxis::SurfaceAU,
            span: [0.0, 0.5],
            start_uv: [0.0, -0.5, 0.0, 0.0],
            start_anchor: None,
            nominal_hints: Vec::new(),
        };

        // 1. Exiting `v <= 0` just inside `[0, 0.5)`: proves real in-span exit crossing!
        let trims_exit = [
            TrimRect::new(0.0, 1.0, -1.0, 0.0),
            TrimRect::new(0.0, 1.0, -1.0, 1.0),
        ];
        let cert = clip_curved_branch(&sides, &trims_exit, &seed).unwrap();
        let v_events: Vec<&CertifiedTrimEvent> = cert
            .events
            .iter()
            .filter(|e| e.wall == TrimWall::SurfaceAVMax)
            .collect();
        assert_eq!(
            v_events.len(),
            1,
            "expected 1 proved in-span exit: {v_events:?}"
        );
        assert_eq!(v_events[0].crossing_sign, 1);
        assert!(v_events[0].t_bracket[0] < 0.5 && v_events[0].t_bracket[1] == 0.5);
        assert_eq!(cert.runs.len(), 1);
        assert_eq!(cert.runs[0].kind, GapLabel::ExactInside);
        assert_eq!(cert.runs[0].end_t_bracket, v_events[0].t_bracket);

        // 2. Entering `v >= 0` just inside `[0, 0.5)`: must refuse (or retain), never drop micro-arc!
        let trims_enter = [
            TrimRect::new(0.0, 1.0, 0.0, 1.0),
            TrimRect::new(0.0, 1.0, -1.0, 1.0),
        ];
        match clip_curved_branch(&sides, &trims_enter, &seed) {
            Err(ClipRefusal::OverlappingOrClusteredEvents { .. }) => {}
            Ok(c) => assert_eq!(c.runs.len(), 1, "must never drop the (s*, 0.5] micro-arc"),
            Err(other) => panic!("unexpected refusal: {other:?}"),
        }
    }

    /// True exact endpoint root control: `g` has quadratic Bernstein `[-1/2, 0, +1/2]`
    /// (`g(s) = s - 0.5`), so `g(0.5) = 0` EXACTLY at `span[1] = 0.5`. Independently proves
    /// `t* == 0.5` via exact expansion `G == 0` in the uniqueness box and emits exact point
    /// bracket `[0.5, 0.5]` with one kept run `[0, 0.5]`.
    #[test]
    fn endpoint_exact_root_control_proves_point_event_at_span_end() {
        let sides = endpoint_adversarial_sides(0.0, None);
        let trims = [
            TrimRect::new(0.0, 1.0, -1.0, 0.0),
            TrimRect::new(0.0, 1.0, -1.0, 1.0),
        ];
        let seed = BranchSeed {
            axis: SweepAxis::SurfaceAU,
            span: [0.0, 0.5],
            start_uv: [0.0, -0.5, 0.0, 0.0],
            start_anchor: None,
            nominal_hints: Vec::new(),
        };
        let cert = clip_curved_branch(&sides, &trims, &seed).unwrap();
        let v_events: Vec<&CertifiedTrimEvent> = cert
            .events
            .iter()
            .filter(|e| e.wall == TrimWall::SurfaceAVMax)
            .collect();
        assert_eq!(
            v_events.len(),
            1,
            "expected 1 exact endpoint event: {v_events:?}"
        );
        assert_eq!(v_events[0].t_bracket, [0.5, 0.5]);
        assert_eq!(v_events[0].crossing_sign, 1);
        assert_eq!(cert.gaps.len(), 1);
        assert_eq!(cert.gaps[0].label, GapLabel::ExactInside);
        assert_eq!(cert.runs.len(), 1);
        assert_eq!(cert.runs[0].end_t_bracket, [0.5, 0.5]);
    }

    /// Unresolvable straddling endpoint root: same `b1 = -2*d` (`d = 2^-60`) with `hom_err[1] = 2^-50`
    /// on surface B so the sign at `t = 0.5` is genuinely unknown; MUST fail closed with
    /// `UnresolvedTrimEvent` rather than silently clamping or omitting the straddling root.
    #[test]
    fn unresolvable_endpoint_straddling_root_refuses_fail_closed() {
        let d = det::powi(2.0, -60);
        let sides = endpoint_adversarial_sides(-2.0 * d, Some(det::powi(2.0, -50)));
        let trims = [
            TrimRect::new(0.0, 1.0, -1.0, 0.0),
            TrimRect::new(0.0, 1.0, -1.0, 1.0),
        ];
        let seed = BranchSeed {
            axis: SweepAxis::SurfaceAU,
            span: [0.0, 0.5],
            start_uv: [0.0, -0.5, 0.0, 0.0],
            start_anchor: None,
            nominal_hints: Vec::new(),
        };
        assert!(matches!(
            clip_curved_branch(&sides, &trims, &seed),
            Err(ClipRefusal::UnresolvedTrimEvent {
                wall: TrimWall::SurfaceAVMax,
                ..
            })
        ));
    }
}
