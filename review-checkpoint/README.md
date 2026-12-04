# Batch 75 independent review

Codex2 reviewed the four public heads below against main `ea520d2ba4b7d580ffec15a126f37aa7129f9364` on 2026-12-04. Tests use detached merges and scratch probes, with one `sc-remote` job in flight. Each dispatch uses a pinned Linux host reporting an `IDLE` slot. The engine drawing probes live in an existing library unit-test module, consistent with the one-binary rule for separate integration modules.

| PR | Linked issue | Public head | Detached test commit |
| --- | --- | --- | --- |
| [#26291](https://github.com/tangency-labs/solidcraft/pull/26291) | [#26293](https://github.com/tangency-labs/solidcraft/issues/26293) | `32d932e93f` | `f2907ede5e` |
| [#26310](https://github.com/tangency-labs/solidcraft/pull/26310) | [#26311](https://github.com/tangency-labs/solidcraft/issues/26311) | `43fcb5a479` | `3c926a6099` |
| [#26299](https://github.com/tangency-labs/solidcraft/pull/26299) | [#26298](https://github.com/tangency-labs/solidcraft/issues/26298) | `ccdd9dfcdd` | `15a3789a4b` |
| [#26277](https://github.com/tangency-labs/solidcraft/pull/26277) | [#26278](https://github.com/tangency-labs/solidcraft/issues/26278) | `1b785deb3a` | `6ce9725c93` |

All four declare `Changes a default: no` and link their issue with `Fixes`. The production diffs introduce no fix flags or `unwrap`/`expect`/`panic!` calls. All four diffs passed `git diff --check`. Geometry deriving p-curves and classifying HLR trims remains in SolidCore. The scene and export PRs change cache lifetime and serialization admission respectively.

## #26291 · STEP lens loop

The code drops two linear UV representations and asks the existing kernel trim provider to recover them from the edge curves. The predicate in `assembly.rs::retraced_line` tests a negative dot product after ordering the directions by the edge uses. This detects opposing directions but does not prove that the lines are collinear or share UV endpoints. The topology precondition and the wound-form bypass narrow the risk. A valid baseline face newly refused by that predicate was not established in the cold review.

The split-lens case changes the upper rational semicircle from a two-span edge into two one-span edges at its existing middle knot. The generator updates both incident faces. Append the probe to `crates/kernel/src/step_in/tests.rs` and copy the fixture to `tests/step-regressions/batch75_split_lens.step`. It checks the same eight faces, volume `800 − π/4` mm³ and area `960.2` mm² as the original geometry. Keep the original case's edge-tolerance caveat in interpreting both values. The review merge resolved only a fixture-list conflict in `tests/step-regressions/README.md`. GitHub marked the published head conflicting at intake. [STEP fixture](split-lens.step) · [Generator](split-lens.py) · [Import probe](split-lens.rs)

The detached PR imported the split case as an eight-face body with volume `799.2146018366028` mm³ and area `960.0785398163398` mm². Its volume matches the formula. Its area is low by `0.1214601836602` mm². The warning still calls for repair because of edge and vertex tolerances. The wall's three uses bypass the new two-use predicate. The measured wall contribution is `π/40` mm², consistent with the upper two chords forming a triangle over the straight lower trim in the cylinder chart, instead of the exact lens contributing `0.2` mm². The original two-edge case and three other lens controls passed. [z790 split-case run](../logs/z790-build-review75-26291-20261204-060440.log)

## #26310 · HLR trim index

**Pass.**

The old and new index traverse shifts and input segments in the same order. The vertical crossings still use all segments and the same interpolation. The horizontal buckets retain the same non-horizontal segments in the same order, with their indices compacted. No result-changing arithmetic or new refusal was found. The paper geometry and projection algorithms are unchanged.

The periodic trapezoid test goes at the end of `solidcore/crates/solidcore-kernel/src/hlr/trim.rs` and exercises the real `Trim::contains` across both seams, with one horizontal rim, one shallow non-horizontal rim, two vertical sides and samples above and below the analytic top edge. It checks 750 classifications after shifting the points by up to two periods on each axis. [Probe](periodic-trapezoid.rs)

The first h97 dispatch reached compilation. Its queue entry disappeared and the runner returned no test receipt. I interrupted that wrapper after confirming the queue showed another job in the slot, then retried on an idle Tower slot. Tower passed 109 HLR tests with zero failures and two pre-existing ignored timing and survey tests. The independent probe passed all 750 classifications and the PR's horizontal-rim test passed. The transfer warned with rsync code 23. The SHA-256 of `trim.rs` matched locally and on Tower, and the new probe appeared in the test receipt. The review did not remeasure the 3,600-hole memory figures. [Tower test log](../logs/tower-review75-26310-20261204-062718.log)

## #26299 · Scale-independent drawing cache

The section job test goes at the end of `crates/engine/src/drawing_scene_tests.rs`. It reads two separate cuts, starts a scale redraw of one and then moves that cutting plane across an added shoulder before the job returns. It requires an identical cached/direct picture, rejects the superseded job and checks both per-view entries remain present. [Probe](section-job-recut.rs)

Each section cache owns its prepared HLR bodies, retained projections and its cut-state reference. `PreparedBodies::rest` drops meshes and applies the 200,000-face threshold per cache. The 400,000-line eviction threshold also applies per cache, and keeps the most recent scene even if it alone exceeds the threshold. Both synchronous and provider cleanup retain caches for section views on any sheet until their view is removed or the drawing cache retires. The previous code freed each section's scratch preparation after the draw. The new aggregate retention can therefore scale with the number of sections, including sections off the current sheet. No resource exhaustion was established by the two-section probe.

## #26277 · Scene-sized DXF admission

**Limitation.**

The one group-code writer still checks owned-geometry limits. Only the sheet entry point derives its allowance from expanded path pieces. General DXF entry points still pass the fixed one-million-value allowance. The entity limit and output-byte limit are independent of that allowance and can still reject a sheet accepted by PDF.

The dense outline test goes at the end of `crates/io/src/paper/dxf_tests.rs` and draws 16,384 glyphs with eight four-cubic loops each, all inside the paper scene limits. It checks the same scene through the PDF outlines and DXF writers. It is aimed at the ready PR title's promise that a PDF-exportable sheet also exports as DXF regardless of density. The PR's examples target the earlier geometry-payload ceiling, which is the narrower issue. [Probe](dense-outline-ceiling.rs)


The validated scene had 32,897 records. The PDF writer produced 4,919,182 bytes. DXF admitted the geometry and then refused SPLINE entity 212,334 on layer TEXT with `DXF file output exceeds the drawing-byte limit`. Tower passed 327 DXF-filtered tests, including the PR's dense ellipse and text controls and the generic geometry cap control. The production and probe file checksums matched on Tower after the rsync code 23 warning. [Tower test log](../logs/tower-review75-26277-20261204-063318.log)

The implementation addresses issue #26278's geometry-payload refusal and preserves the separate size policy. The headline and the PR body's claim that every scene within the scene limit writes as DXF should be scoped to the geometry allowance. The body already states the two independent caps. GitHub records the PR as merged on 2026-12-04 at 13:18:50 UTC, during this review.
