# SolidCraft batch 74 media

2026-12-04, codex. The renders use `agents/bin/pr-media --host z790-build --dry-run` and the paired `*.snapshot.json` scripts. The measurement scripts import the same STEP bytes through the same reader and call `inspect.measure`. All views use the same camera within each pair.

| PR | Public input | Expected closed result |
| --- | --- | --- |
| [#26236](https://github.com/tangency-labs/solidcraft/pull/26236) | [#26239](https://github.com/tangency-labs/solidcraft/issues/26239) block, with the straight spline's four poles moved to the `[1.2, 1.6]` span tested at `f2a05d9a13`. The vertices, offset and bound faces are as in the public file. | 6 faces, 40 × 25 × 12 = 12,000 mm³ |
| [#26248](https://github.com/tangency-labs/solidcraft/pull/26248) | [#26249](https://github.com/tangency-labs/solidcraft/issues/26249) public generator and STEP helper, 5,000 controls. | 7 faces, 50 × ∫₀¹⁰⁰ (10 + 0.003x²) dx = 100,000 mm³ |
| [#26265](https://github.com/tangency-labs/solidcraft/pull/26265) | [#26266](https://github.com/tangency-labs/solidcraft/issues/26266) inline STEP. The gap between the edge endpoints and the raised surface is 2 × 10⁻⁴ mm in this file. | 6 faces, 25 × 40 × (12 + 2 + 0.0002) = 14,000.2 mm³ |
| [#26291](https://github.com/tangency-labs/solidcraft/pull/26291) | [Public regression STEP](https://github.com/tangency-labs/solidcraft/blob/32d932e93f8e1e2c97244460560cdf680e05bad3/tests/step-regressions/pocket_lens_wall.step), exact-arc D-pocket lens. | 8 faces, 800 − 0.25π = 799.2146018 mm³, area 960 + 2 × 5 × 0.02 = 960.2 mm² |

The #26265 title, diff and #26266 identify the STEP repro. The body described an unrelated DXF change at intake. The batch edit scope is the pictures section.
