#!/usr/bin/env bash
set -euo pipefail

pr=$1
batch=$PWD/agents/codex-batch74
worktree=${2:-$PWD/wt/media-b74-$pr}
[[ "$(git -C "$worktree" rev-parse HEAD)" == "$(jq -r '.headRefOid' "$batch/$pr.pr.json")" ]]
remote_path=/srv/solidcraft/media/$pr/b74-head-measure.json
before_path=/srv/solidcraft/media/$pr/b74-base-measure.json
export SC_PIN=1
fixture=$(jq -r '.[0].params.path' "$batch/$pr.snapshot.json")
[[ "$fixture" =~ ^\.pr-media/b74-[a-z-]+\.step$ ]]

main_check=
if [[ -s "$batch/$pr/before-cli.identity" ]]; then
    main_cli=$(sed -n '2p' "$batch/$pr/before-cli.identity")
    main_sha=$(awk 'NR == 3 {print $1}' "$batch/$pr/before-cli.identity")
    if [[ "$main_cli" =~ ^/srv/solidcraft/target-media/ci/deps/solidcraft_cli-[a-f0-9]+$ && "$main_sha" =~ ^[a-f0-9]{64}$ ]]; then
        main_check=" && if printf '%s  %s\\n' '$main_sha' '$main_cli' | sha256sum -c -; then $main_cli run .pr-media/b74-$pr-measure.json --allow-errors --results --json-out $before_path; fi"
    fi
fi

# Reuse the exact worktree and agent the snapshot runner used. Cargo checks
# freshness in the same mirror before running the measurement.
agents/bin/sc-remote "$worktree" media --host z790-build -- \
    "cargo build --profile ci -p solidcraft-cli --bin solidcraft-cli -q && sha256sum $fixture \$CARGO_TARGET_DIR/ci/solidcraft-cli && \$CARGO_TARGET_DIR/ci/solidcraft-cli run .pr-media/b74-$pr-measure.json --allow-errors --results --json-out $remote_path$main_check" \
    > "$batch/$pr.measure.log" 2>&1
mkdir -p "$batch/$pr"
scp -q "z790-build:$remote_path" "$batch/$pr/after.measure.json"
if [[ -n "$main_check" ]] && grep -Fq "$main_cli: OK" "$batch/$pr.measure.log"; then
    scp -q "z790-build:$before_path" "$batch/$pr/before.measure.json"
fi
python3 "$batch/verify-measurement.py" "$pr" "$batch/$pr/after.measure.json" | tee "$batch/$pr/verified.json"
