#!/usr/bin/env python3
"""Clean-room repro for the bucket "left out: face: p-curves failed: p-curve of loop 0 use 1: not
supported yet: no exact p-curve of a B-spline on a spline surface", on a long B-spline edge across
a B-spline face (such edges are admitted since the record's control-point cap went from 4096 to
131072).

A block 100 x 50 mm whose top is the parabolic cylinder z = 10 + 0.003 x^2, written as a B-spline
surface (degree 2 in x, 1 in y, 3 x 2 control points). The top is split into two faces by one
wavy edge running from x = 0 to x = 100 across it: a cubic B-spline of N_POLES control points
(5000 by default) with x(t) = t, z(t) = 10 + 0.003 t^2 exactly (so it lies on the top surface to
rounding) and y(t) the B-spline whose control values are 25 + 10 sin(2 pi WAVES xi / 100) at
the Greville abscissae xi. Its 2D boundary curve on the top is therefore not a straight line in
the surface's parameters. The other faces are planes (bottom z = 0, walls x = 0, x = 100, y = 0,
y = 50).

Expected after a fix: one closed solid (the two top faces may be kept apart or merged).
Volume, since the split of the top does not change the solid:
V = integral over 0..100 of 50 * (10 + 0.003 x^2) dx
  = 50 * (10 * 100 + 0.003 * 100^3 / 3) = 50 * (1000 + 1000) = 100000 mm^3 exactly.
An optional argument sets N_POLES (default 5000), for the variants in the README.
Every number below is chosen here; nothing comes from any other file."""
import math
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from stepbuild import Step  # noqa: E402

NAME = "cr_longedge_0001"
L, W, H = 100.0, 50.0, 10.0   # block: x 0..L, y 0..W, top z = H + C x^2
C = 0.003                     # top curvature: z = H + C x^2 (40 at x = L)
N_POLES = int(sys.argv[1]) if len(sys.argv) > 1 else 5000   # the wavy edge's control points
WAVES, AMP, MID = 2, 10.0, 25.0   # y of the wavy edge: MID + AMP sin(2 pi WAVES x / L)
DEG = 3


def top(x):
    return H + C * x * x


# The wavy edge's knots: clamped, uniform on [0, L], N_POLES - DEG spans.
spans = N_POLES - DEG
interior = [L * i / spans for i in range(1, spans)]
knots = [0.0] * (DEG + 1) + interior + [L] * (DEG + 1)
poles = []
for i in range(N_POLES):
    a, b, c = knots[i + 1], knots[i + 2], knots[i + 3]
    xi = (a + b + c) / 3.0                          # Greville abscissa: the control x of x(t) = t
    x2 = (a * b + a * c + b * c) / 3.0              # blossom of t^2: the control value of t^2
    y = MID + AMP * math.sin(2.0 * math.pi * WAVES * xi / L)
    poles.append((xi, y, H + C * x2))
y0, y1 = poles[0][1], poles[-1][1]

s = Step()
# Corners: bottom A0 B0 C0 D0, top A B C D (A at x = 0, y = 0, counter-clockwise from above),
# P and Q the wavy edge's ends on the walls x = 0 and x = L.
A0, B0, C0, D0 = (0, 0, 0), (L, 0, 0), (L, W, 0), (0, W, 0)
A, B, Cc, D = (0, 0, top(0)), (L, 0, top(L)), (L, W, top(L)), (0, W, top(0))
P, Q = (0.0, y0, top(0)), (L, y1, top(L))
v = {k: s.vertex(p) for k, p in dict(A0=A0, B0=B0, C0=C0, D0=D0, A=A, B=B, C=Cc, D=D, P=P, Q=Q).items()}
pts = dict(A0=A0, B0=B0, C0=C0, D0=D0, A=A, B=B, C=Cc, D=D, P=P, Q=Q)


def parabola(y):
    # z = H + C x^2 at height y, x from 0 to L, as a quadratic Bezier (control z H, H, H + C L^2).
    return s.bspline_curve(2, [(0, y, H), (L / 2, y, H), (L, y, H + C * L * L)], (3, 3), (0.0, L))


edges = {}


def line(a, b):
    edges[(a, b)] = s.edge(v[a], v[b], s.line(pts[a], pts[b]))


for a, b in [("A0", "B0"), ("B0", "C0"), ("C0", "D0"), ("D0", "A0"),
             ("A0", "A"), ("B0", "B"), ("C0", "C"), ("D0", "D"),
             ("B", "Q"), ("Q", "C"), ("D", "P"), ("P", "A")]:
    line(a, b)
edges[("A", "B")] = s.edge(v["A"], v["B"], parabola(0.0))
edges[("D", "C")] = s.edge(v["D"], v["C"], parabola(W))
mults = [DEG + 1] + [1] * (spans - 1) + [DEG + 1]
edges[("P", "Q")] = s.edge(v["P"], v["Q"], s.bspline_curve(DEG, poles, mults, [0.0] + interior + [L]))


def use(a, b):
    return (edges[(a, b)], True) if (a, b) in edges else (edges[(b, a)], False)


def loop(*corners):
    return s.loop([use(corners[i], corners[(i + 1) % len(corners)]) for i in range(len(corners))])


surf = s.bspline_surface(2, 1, [[(0, 0, H), (0, W, H)], [(L / 2, 0, H), (L / 2, W, H)],
                                [(L, 0, H + C * L * L), (L, W, H + C * L * L)]],
                         (3, 3), (2, 2), (0.0, 1.0), (0.0, 1.0))
faces = [
    s.face([(loop("B", "Q", "P", "A"), True)], surf),          # top, y below the wavy edge
    s.face([(loop("D", "P", "Q", "C"), True)], surf),          # top, y above it
    s.face([(loop("A0", "D0", "C0", "B0"), True)], s.plane(A0, (0, 0, -1), (1, 0, 0))),
    s.face([(loop("A0", "B0", "B", "A"), True)], s.plane(A0, (0, -1, 0), (1, 0, 0))),
    s.face([(loop("D0", "D", "C", "C0"), True)], s.plane(D0, (0, 1, 0), (-1, 0, 0))),
    s.face([(loop("A0", "A", "P", "D", "D0"), True)], s.plane(A0, (-1, 0, 0), (0, -1, 0))),
    s.face([(loop("B0", "C0", "C", "Q", "B"), True)], s.plane(B0, (1, 0, 0), (0, 1, 0))),
]
sys.stdout.write(s.finish(faces, uncertainty=1e-5, name=NAME))
