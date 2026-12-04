"""Attach reviewed, already published media and verify the exact body edit."""
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile

pr, media, base, head, before_caption, after_caption = sys.argv[1:]
batch = Path(__file__).resolve().parent
endpoint = f"repos/tangency-labs/solidcraft/pulls/{pr}"

def pull():
    data = json.loads(subprocess.check_output(["gh", "api", endpoint]))
    if data["state"] != "open" or not data["draft"] or data["head"]["sha"] != head:
        raise SystemExit(f"#{pr} is no longer open as a draft at {head}")
    return data["body"]

def digest(data):
    return hashlib.sha256(data).hexdigest()

body = pull()
urls = {
    side: f"https://raw.githubusercontent.com/nullifyr/solidcraft/{media}/pr-media/{pr}/{pr}-{side}.png"
    for side in ("before", "after")
}
hashes = {}
for side, url in urls.items():
    remote = subprocess.check_output([
        "curl", "--fail", "--silent", "--show-error", "--retry", "4",
        "--retry-all-errors", "--retry-delay", "2", "--max-time", "20", url,
    ])
    local = (batch / pr / f"{side}.png").read_bytes()
    if remote != local:
        raise SystemExit(f"#{pr} {side} PNG differs from the reviewed capture")
    hashes[side] = digest(local)

leading = ""
heading = re.search(r"(?m)^## (Pictures|Before and after)[ \t]*$", body)
if heading:
    title = heading[1]
    start = heading.start()
    markers = title == "Before and after" and "<!-- pr-media:start -->" in body[:start]
    if markers:
        end = body.index("<!-- pr-media:end -->", heading.end())
    else:
        following = re.search(r"(?m)^(?:#{1,2} +|🤖 Generated with )", body[heading.end():])
        end = heading.end() + following.start() if following else len(body)
    spacing = "\n" if markers else "\n\n"
else:
    title = "Pictures"
    footer = re.search(r"(?m)^🤖 Generated with ", body)
    start = end = footer.start() if footer else len(body)
    spacing = "\n\n"
    if start and not body[:start].endswith("\n\n"):
        leading = "\n" if body[:start].endswith("\n") else "\n\n"

prefix, suffix = body[:start], body[end:]
pictures = (
    f"{leading}## {title}\n\n"
    "Same public STEP example and camera in both 1280 × 720 SolidCraft snapshots.\n\n"
    f"**Before** (main `{base[:10]}`). {before_caption}\n\n"
    f"![Before import on main]({urls['before']})\n\n"
    f"**After** (PR head `{head[:10]}`). {after_caption}\n\n"
    f"![After import with this change]({urls['after']})"
)
expected = prefix + pictures + spacing + suffix
if body != pull():
    raise SystemExit(f"#{pr} body changed during the attachment preflight")
with tempfile.NamedTemporaryFile() as updated:
    updated.write(expected.encode())
    updated.flush()
    subprocess.run(["gh", "api", "--method", "PATCH", endpoint, "-F", f"body=@{updated.name}", "--silent"], check=True)
if pull() != expected:
    raise SystemExit(f"#{pr} GitHub body differs from the verified text")
print(json.dumps({
    "pr": pr, "main": base, "head": head, "draft": True, "body_verified": True,
    "outside_pictures_sha256": digest((prefix + suffix).encode()),
    "media_commit": media, "urls": urls, "png_sha256": hashes,
}, indent=2))
