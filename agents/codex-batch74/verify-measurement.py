"""Check the body measured from the STEP replay against the public formula."""
import json
import math
from pathlib import Path
import sys

pr, receipt = sys.argv[1:]
faces, volume, tolerance = {
    "26236": (6, 40 * 25 * 12, 0.000001),
    "26248": (7, 50 * (10 * 100 + 0.003 * 100**3 / 3), 0.0001),
    "26265": (6, 25 * 40 * (12 + 12 / 6 + 0.0002), 0.00015),
    "26291": (8, 20 * 20 * 2 - 0.02 * math.pi * 5**2 / 2, 0.000001),
}[pr]
report = json.loads(Path(receipt).read_text())[-1]
if report["body_count"] != 1 or len(report["bodies"]) != 1:
    raise SystemExit(f"Expected one body, saw {report['body_count']}")
body = report["bodies"][0]
if not body["closed"] or body["faces"] != faces:
    raise SystemExit(f"Expected one closed body with {faces} faces. Measured {body}")
if not math.isclose(body["volume_mm3"], volume, rel_tol=0, abs_tol=tolerance):
    raise SystemExit(f"Expected volume {volume:.10f} mm³. Measured {body['volume_mm3']}")
if pr == "26291" and not math.isclose(body["area_mm2"], 960 + 2 * 5 * 0.02, rel_tol=0, abs_tol=0.0001):
    raise SystemExit(f"Expected area 960.2 mm². Measured {body['area_mm2']}")
print(json.dumps({key: body[key] for key in ("closed", "faces", "volume_mm3", "area_mm2")}))
