# Carrier events on a closed ellipse

Fix an exact parametrized ellipse p(t)=O+E cos t+F sin t. Intersection
with a plane n·(x−Q)=0 reduces to A cos t+B sin t=C, where A=n·E,
B=n·F and C=n·(Q−O). This stage accepts outward bounds on A, B and C.
It does not infer those bounds from arbitrary fitted CAD geometry.

The carrier is root-free if lower |C|² > upper (A²+B²), by
Cauchy–Schwarz. Otherwise two candidate angular intervals receive a sign
enclosure at each endpoint. Strict opposite signs prove a root in each by
continuity. If the intervals are disjoint even modulo 2π, those are all the
roots: a nonconstant scalar sinusoid has at most two roots per period.
Computed atan2 and square roots propose the intervals but prove nothing.
The enclosure reduces t=k·π/2+r with directed range reduction; Taylor
remainders for |r|≤0.8 then bound both trig functions.

An uncertain amplitude is not zero. For example A∈[−8e,10e], B=0 and
C=e/2 with e=2⁻¹¹⁰ admits A=e and two roots at ±π/3. A parallel-plane
shortcut based only on C excluding zero would silently delete both. The
regression tests that this uncertainty refuses rather than reporting no
roots, and confirms the two roots for exact coefficients. Additional
regressions cover a 2⁻¹⁰⁷⁴ scale and a near-grazing micro-arc.

This is carrier-event mathematics only. A carrier is an infinite plane,
not the finite edge; extra plane events are possible and safe only with
later classification. Inconclusive tangencies and the all-zero carrier
refuse via the Option boundary. The next stage activates the clip
only after it has certified complete boundary coverage, incidence and
branch/domain ownership. This stage does not change emitted SSI curves.

We apply standard power-series expansions and IEEE directed enclosures
to a geometric carrier predicate; the adjacent-float guards are tested
separately from the approximate angle search. References:
- [NIST DLMF §4.19, Maclaurin Series and Laurent Series](https://dlmf.nist.gov/4.19).
- [IEEE 754-2019, Standard for Floating-Point Arithmetic](https://doi.org/10.1109/IEEESTD.2019.8766229).

## Finite rational Bézier carriers

A rational edge is described by homogeneous Bernstein coefficients. Its
ellipse-plane or ellipse-conic residual is a polynomial after multiplying
out strictly positive denominators. The helper takes **coefficient**
intervals: interval de Casteljau subdivision preserves their enclosure,
and the derivative coefficients are n(bᵢ₊₁−bᵢ). A strict common derivative
sign proves at most one root in any retained interval; a strict sign
change proves existence. Intervals touching a dyadic split merge only
when both derivative signs agree. Ambiguity refuses, rather than replacing
a cluster with an approximate root. These possible-root intervals are
not proof of a common root between two different residual polynomials.

See [Farouki and Rajan, Algorithms for polynomials in Bernstein form (1988)](https://doi.org/10.1016/0167-8396(88)90016-7).

The encoded π/2 split and 2π bounds can be verified without a trigonometric
library. In Machin's identity π/2=8 arctan(1/5)−2 arctan(1/239), take the
consecutive 40- and 41-term alternating rational sums for each arctangent
and then combine bounds with their signs. This confirms the stored
split's remainder is smaller than 2⁻¹⁰⁵ and the two directed 2π constants
strictly contain the exact period.
