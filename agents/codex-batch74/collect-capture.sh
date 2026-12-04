#!/usr/bin/env bash
set -euo pipefail

pr=$1
batch=$PWD/agents/codex-batch74
capture="$batch/$pr"
worktree=${2:-$PWD/wt/media-b74-$pr}
[[ "$(git -C "$worktree" rev-parse HEAD)" == "$(jq -r '.headRefOid' "$batch/$pr.pr.json")" ]]
mkdir -p "$capture"
grep -Fq 'rendering before on z790-build' "$batch/$pr.render.log"
grep -Fq "rendering after on z790-build from $worktree" "$batch/$pr.render.log"
git -C media-base rev-parse HEAD > "$capture/main.sha"
git -C "$worktree" rev-parse HEAD > "$capture/head.sha"
for side in before after; do
    log="$PWD/agents/media/$pr/$side.sc.log"
    grep -qx 'SNAPRC=0' "$log"
    grep -Fq 'sc-remote: z790-build ' "$log"
    cp "$PWD/agents/media/$pr/$side.png" "$capture/$side.png"
    cp "$log" "$capture/$side.render.log"
    sips -g pixelWidth -g pixelHeight "$capture/$side.png"
done
