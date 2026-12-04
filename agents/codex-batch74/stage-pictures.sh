#!/usr/bin/env bash
set -euo pipefail
pr=$1
batch=$PWD/agents/codex-batch74
capture="$batch/$pr"
publisher="$batch/publish"
test -s "$capture/verified.json"
test -s "$capture/before.png"
test -s "$capture/after.png"

if [[ ! -d "$publisher/.git" ]]; then
    git init --quiet "$publisher"
    git -C "$publisher" remote add fork https://github.com/nullifyr/solidcraft.git
fi

git -C "$publisher" fetch --quiet --depth=1 --filter=blob:none fork refs/heads/pr-media
git -C "$publisher" checkout --quiet --detach FETCH_HEAD
media="pr-media/$pr"
mkdir -p "$publisher/$media"
for side in before after; do
    cp "$capture/$side.png" "$publisher/$media/$pr-$side.png"
    git -C "$publisher" add -- "$media/$pr-$side.png"
done
if ! git -C "$publisher" diff --cached --quiet; then
    git -C "$publisher" commit --quiet -m "Media for SolidCraft PR #$pr"
    git -C "$publisher" push -q fork HEAD:refs/heads/pr-media
fi
git -C "$publisher" rev-parse HEAD
