# Certified sweep partitions

Let x↦γ(x) be a certified continuous branch of the **actual** SSI with
known ownership on each side. Suppose a finite set of closed parameter
brackets contains every boundary event, all periodic/collapsed charts
have been accounted for, and interval classifications are certified.
Then membership of each nonempty open gap is constant: changing side
would force a boundary event by continuity. Continuation across a cluster
is a separate proof. In particular, Inside/Inside probes do not rule
out two transitions hidden in the cluster.

This stage provides the checked partition operations, not the
continuation proof. Event center r with radius δ gets
[sub_down(r,δ), add_up(r,δ)] intersected with [0,1]. A probe is strictly
between an upper bound on the left event and a lower bound on the right
event in the **physical** sweep coordinate x, not just unit space.
The finite affine coordinate transform is outward evaluated. Exact runs
and tolerance-contact runs never coalesce; joining adjacent gaps requires
an independent continuation certificate. An unresolved gap or join
refuses, never silently cuts out part of the topology.

Regressions:
- r=0.5 and δ=2⁻⁵⁶ round to the same binary64 at both endpoints with
  round-to-nearest, destroying a nonzero event bracket.
- [x₀,x₁]=[0.5,next_up(0.5)] contains no representable interior x even
  though the corresponding unit gap does.
- Adjacent Inside labels cannot bridge an unresolved event cluster, and
  ExactInside must remain distinct from ToleranceContact.

The underlying root coverage proof for a future production integration
must use the authority appropriate to the problem. With Bernstein
coefficient intervals dᵢ, derivative intervals follow from
n(dᵢ₊₁−dᵢ); with an error in function values only, derivative error is
not bounded by that relation. Krawczyk contraction or finite boundary
geometry has to be applied to the actual branch or a certified
continuation between it and a surrogate. This does not activate the
original monolithic sweep code; the published output cannot use the
partition until those hypotheses are enforced.

Sources and scope: [Farouki–Rajan, Algorithms for polynomials in Bernstein
form (1988)](https://doi.org/10.1016/0167-8396(88)90016-7) for the
coefficient and derivative representation; [Krawczyk (1969)](https://doi.org/10.1007/BF02234767)
for the interval contraction underlying the required existence/uniqueness
witness; [IEEE 754-2019](https://doi.org/10.1109/IEEESTD.2019.8766229)
for directed representability checks. The patch applies those principles
to preserving event topology rather than distance-based sample merging.

## Follow-on activation, in order

1. Start with lossless affine planar pieces only. Certify an affine
   chart of the second patch: P_B=o+a u+b v, independent a,b, positive
   weights and a proved domain rectangle. The separation polynomial
   g=(a×b)·(P_A−o) is then the actual incidence field. Prove
   a nonsingular monotone graph of g=0. Compute the four carrier events as
   levels of the affine U(P_A), V(P_A) coordinate functionals, with
   outward event brackets and explicit boundary overlap or tangent
   handling. There is no fitted-path transfer to justify. Other geometry
   remains on the existing path until its coverage is proved.
2. For curved boundaries, enumerate actual solutions of
   E_A(τ)−P_B(u,v)=0 (and the reverse) using positive-weight Bernstein
   hull exclusion and interval/Krawczyk uniqueness where applicable.
   This is a three-variable boundary-incidence problem, not projection
   of a fitted intersection curve. Retain unresolved tangencies,
   coincidences and genuine seams as distinct strata; budget exhaustion
   is an unresolved result, not an empty event set.
3. Attach every event and gap to one true intersection branch. For a
   smooth direct clip, one may use a continuation family with a
   four-variable system P_A−P_B=0 and tangent slice equation along a
   parameter interval, proving uniform contraction and a positive
   domain margin on each complete gap. Consecutive boxes require a
   common-root witness on the overlap, or uniqueness over their hull.
   Local uniqueness is not a proof that there is no separate component.
   Nominal conic events can seed the search, but cannot establish event
   completeness or replace actual incidence at the boundaries.
4. Keep both emitted topology and approximate curve fitting honest:
   validate endpoints/ownership before emitting and quarantine
   explicit tolerance contacts. Measure baseline and enabled path on a
   pinned corpus in the same release profile, then add narrow affine,
   near-seam, tangency/refusal and separately identified tolerance tests.

First production fixture for step 1: A(s,t)=(s,t,s−t) on [0,1]² and
B(u,v)=(½+2⁻⁴⁶u,½+2⁻⁴⁶v,0). The unique clipped arc has s=t and
½≤s≤½+2⁻⁴⁶; an event bracket or fitting tolerance must not erase either
endpoint or claim an empty intersection. The simpler prerequisite
utilities in this stack do not yet emit that arc or replace the original
clipping algorithm.
