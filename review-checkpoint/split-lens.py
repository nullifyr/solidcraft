"""Split the upper rational arc at its existing knot, preserving its exact shape."""
from pathlib import Path
import sys

source = Path(sys.argv[1]).read_text()
source = source.replace("#99=EDGE_LOOP('',(#97,#98));", "#99=EDGE_LOOP('',(#204,#97,#98));")
source = source.replace("#188=EDGE_LOOP('',(#186,#187));", "#188=EDGE_LOOP('',(#186,#205,#187));")
source = source.replace("#18=EDGE_CURVE('',#2,#4,#17,.T.);", "#18=EDGE_CURVE('',#2,#203,#206,.T.);")
extra = ["#203=VERTEX_POINT('',#14);",
         "#204=ORIENTED_EDGE('',*,*,#208,.F.);",
         "#205=ORIENTED_EDGE('',*,*,#208,.T.);"]
for number, points in [(206, "#12,#13,#14"), (207, "#14,#15,#16")]:
    extra.append(
        f"#{number}=(BOUNDED_CURVE()B_SPLINE_CURVE(2,({points}),.UNSPECIFIED.,.F.,.F.)"
        "B_SPLINE_CURVE_WITH_KNOTS((3,3),(0.,1.),.UNSPECIFIED.)CURVE()"
        "GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE((1.,0.7071067811865476,1.))"
        "REPRESENTATION_ITEM(''));"
    )
extra.append("#208=EDGE_CURVE('',#203,#4,#207,.T.);")
extra_text = "\n".join(extra)
Path(sys.argv[2]).write_text(source.replace("ENDSEC;\nEND-ISO", extra_text + "\nENDSEC;\nEND-ISO"))
