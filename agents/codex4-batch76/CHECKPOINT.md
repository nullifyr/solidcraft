# Batch 76 checkpoint

December 4, 2026 at 06:51 MST. Reviewer `codex4`. Batch started at 06:33 MST. Three-hour time box ends at 09:33 MST. Cold review and case creation are complete. Runtime verdicts are pending.

- Review base is `8a67f17dc704005ec5027ff2734f9f44b98652fa`. The four exact heads and local merge IDs are recorded in [README.md](README.md). Worktrees on the Mac are `~/solidcraft/wt/review76-{26325,26318,26320,26236,baseline}`.
- #26325 was the only submitted Batch 76 job. It was running on z97, already compiling SMLib at checkpoint. There were zero queued Batch 76 jobs to stop. Start by recovering the receipt from `/srv/solidcraft/logs-codex4/review76-26325-20261204-134218.log` on z97. Read the test result and `SEAM_FAILURE` lines. The existing runner had the full test files mirrored. If it completed while the Mac disconnected, copy the receipt into the new orchestration workspace's `agents/logs/`.
- For #26325, run the baseline from the exact base with `git apply agents/codex4-batch76/baseline.patch`. The patch supplies the authored seam and B19 fixtures and both independent replays against the base production code. Use it to distinguish new refusals from pre-existing failures. **Critical check:** a valid-volume baseline case that newly refuses on the PR head is a regression.
- #26318, #26320 and #26236 have cold reviews and independently written cases. No runtime runs were submitted for them. The drawing branch still has a 4,000-byte per-run cap, so the 4,001 and 4,096 single-line scene cases are the most likely confirmed limitation. #26236 may still refuse a vertex just inside one endpoint because the chord fails the same-end test but projected parameters differ by less than `1e-9` of the domain.
- Append `26325.rs` and `26318.rs` to `crates/kernel/src/step_in/tests.rs` in their respective worktrees. Append `26320.rs` to `crates/engine/src/drawing_scene_tests.rs` and `26236.rs` to `solidcore/crates/solidcore-step/src/topology_tests.rs`. For fresh worktrees, fetch the named PR heads, merge each pinned head into a detached checkout of the base, then append its case. All these are library unit-test modules. An engine integration test, if needed, must use `--test integration` and a module filter.

## Cargo arguments

Run via `sc-remote` after `queue-check` reports an idle Linux host. Preserve the original review-only scope. The checkpoint branch is `fork/wip/codex4-batch76-checkpoint`.

| Case | Command after `sc-remote … --` |
| --- | --- |
| #26325 | `cargo test --locked --profile ci -p solidcraft-kernel --lib -- --nocapture a_closed_spline_tube_split_on_or_near_its_seam review76_seam_drift` |
| #26318 | `cargo test --locked --profile ci -p solidcraft-kernel --lib -- --nocapture an_imported_pocket_within_its_edge_tolerance review76_pocket_floor` |
| #26320 engine | `cargo test --locked --profile ci -p solidcraft-engine --lib -- --nocapture a_long_note_is_drawn_every_line a_note_whose_text_cant_be_set only_an_empty_group_that_says_why review76_note` |
| #26320 sketch | `cargo test --locked --profile ci -p solidcraft-sketch --lib -- --nocapture text_on_paper_is_set_past_a_sketch_texts_length hostile_numbers_and_sizes_are_refused measuring_refuses_what_setting_would` |
| #26236 | `cargo test --manifest-path solidcore/Cargo.toml --locked --profile goldens -p solidcore-step --lib -- --nocapture a_straight_spline_edge_whose_vertices_lie_off_it review76_straight_spline` |

Next, finish all four verdicts in README.md, record one ledger row per PR, update the handoff and report to Claude. The local ledger has a Batch 76 start row and the checkpoint row. No PR branches or GitHub discussions were changed.
