# Batch 76 independent review

December 4, 2026. Reviewer `codex4`. Review base `8a67f17dc704005ec5027ff2734f9f44b98652fa`. The four PR worktrees are detached local merges. The replay files are additions to existing test modules in private worktrees.

| PR | Reviewed head | Detached merge | Linked issue |
| --- | --- | --- | --- |
| [#26325](https://github.com/tangency-labs/solidcraft/pull/26325) | `5483b344ac` | `60de558796` | [#26326](https://github.com/tangency-labs/solidcraft/issues/26326), [#26327](https://github.com/tangency-labs/solidcraft/issues/26327) |
| [#26318](https://github.com/tangency-labs/solidcraft/pull/26318) | `6f1d8298e7` | `a667890bd9` | [#26319](https://github.com/tangency-labs/solidcraft/issues/26319) |
| [#26320](https://github.com/tangency-labs/solidcraft/pull/26320) | `da92502b3d` | `dac17eb0c8` | [#24362](https://github.com/tangency-labs/solidcraft/issues/24362) |
| [#26236](https://github.com/tangency-labs/solidcraft/pull/26236) | `f2a05d9a13`, includes `001170dcd7` | `433982d9e4` | [#26239](https://github.com/tangency-labs/solidcraft/issues/26239) |

## #26325 · Closed spline seam

The diff keeps the first seam-completion result when successful. On failure it reuses `reseam::reseamed`, shifts the trim control hull by whole periods and retries. When the original completion is skipped and an entire trim lies outside the surface range, the new error identifies the offending face. The [replay](26325.rs) checks closure, retained faces, volume and containment in the actual support's knot range. It uses both drift signs, both direction orders and constant splits on exact rulings. The parameterization controls use the same 3D model with either a shifted and scaled knot range or swapped axes and flipped STEP face sense.

The section is four cubic Bézier quarters with handle length `k = 4/3 (√2 − 1)`. Green's theorem gives section area `A = 2 + 12k/5 − 3k²/5` at unit radius. Scaling the section by the linearly tapered radius from 4 mm to 1 mm over 14 mm gives `98A = 307.9622886003377 mm³`. At each height, the tilted split chord divided by the local radius is a convex combination of its two unit-section endpoints. The second derivative of each cubic quarter with respect to the global parameter is bounded by 45. Linear interpolation error is at most `4 × 45 × Δu² / 8` mm, below 3.6 × 10⁻⁶ mm for a drift of 0.0004 periods. The STEP file declares 10⁻⁵ mm uncertainty.

## #26318 · Imported edge tolerance

The diff changes trim installation in SolidCore. It preserves an existing recordable zone when the proposed increase would exceed the record limit and proven bounds still cover the new and other trims plus rounding. The [replay](26318.rs) varies the gap on both sides of the rim. A rectangular 40 × 30 × 10 mm block has a 20 × 10 mm footprint at the shifted floor, so the tolerant seven-face boundary gives `12,000 + 200 × shift` mm³ by integrating z times the face normal's z component. Its measured surface area is 3,800 mm². STEP assembly assigns each rim edge three times the floor mismatch, up to a 1 mm intersection tolerance. The 0.3333 mm cases therefore expect four 0.9999 mm edges. A 0.334 mm control crosses that limit.

## #26320 · Paper note limit

The [replay](26320.rs) uses `drawing.note.add` and `drawing.scene` for sheet notes and edge-anchored view notes. It checks 4,000 and 4,001 ASCII bytes, 4,096 bytes on one or two lines, and one 4,096-byte UTF-8 line with 2,048 characters. It checks text runs, admission to the scene and the command's `drawn` value. A second case adds a sheet-count field to 4,096 stored bytes to exercise failure during text setting after field expansion.

The changed shaper admits 4,096 characters on paper. The scene still validates each `TextRun` against `MAX_RUN_TEXT_BYTES = 4000` and `MAX_RUN_GLYPHS = 4000`. The authored full-length example splits its input across short lines. The PR discloses and explains the two changes to the old sketch-limit expectations in paper-text tests.

## #26236 · Straight spline beyond one end

The commit applies its fallback before spline projection collapses both vertices to a common endpoint. It checks that each vertex lies on the same far side of the chord interval and that their chord coordinates are distinct. The [replay](26236.rs) extends Batch 68 with rational controls before both ends, an endpoint equality case and one vertex lying just inside the range. The equivalent straight-edge box has volume `40 × 25 × 12 = 12,000 mm³`.
