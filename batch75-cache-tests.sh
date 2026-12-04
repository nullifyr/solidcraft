#!/usr/bin/env bash
set -eu
cargo test --profile ci -p solidcraft-engine --lib reuses_prepared_and_projected_lines_across_scale_changes -- --nocapture
cargo test --profile ci -p solidcraft-engine --lib batch75_inflight_section_cache -- --nocapture
