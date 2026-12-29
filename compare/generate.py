#!/usr/bin/env python3
"""Writes constraint problems for comparing cinch with the original ezpz.

    generate.py random COUNT SEED     random sketches
    generate.py chain SEGMENTS        one connected outline, to measure speed
    generate.py original DIRECTORY    the original's own test_cases/

The format, one item per line:

    problem NAME
    values V0 V1 ...
    KIND PRIORITY WEIGHT SIDE VALUE VARIABLE...      once per constraint
    solve

Kinds, and the order of their variables, are those of cinch_kind in cinch.h.
"""
import math
import pathlib
import random
import re
import sys

PI = math.pi


def emit(name, values, constraints):
    print("problem", name)
    print("values", *(repr(float(v)) for v in values))
    for kind, value, ids, *rest in constraints:
        side, priority, weight = (list(rest) + ["auto", 0, 1.0][len(rest):])
        print(kind, priority, repr(float(weight)), side, repr(float(value)), *ids)
    print("solve")


# ---- Random sketches --------------------------------------------------------
# Draw a sketch, measure it, use the measurements as constraints, then disturb the
# drawing. So a solution exists, unless a measurement is falsified on purpose.

class Sketch:
    def __init__(self, r):
        self.r, self.v, self.points, self.circles, self.arcs = r, [], [], [], []

    def var(self, x):
        self.v.append(x)
        return len(self.v) - 1

    def at(self, p):
        return self.v[p[0]], self.v[p[1]]

    def point(self, x=None, y=None):
        r = self.r
        p = (self.var(r.uniform(-10, 10) if x is None else x),
             self.var(r.uniform(-10, 10) if y is None else y))
        self.points.append(p)
        return p

    def circle(self):
        c = self.point()
        self.circles.append((c, self.var(self.r.uniform(0.5, 5))))

    def arc(self):
        r = self.r
        c = self.point()
        cx, cy = self.at(c)
        rad, a, b = r.uniform(1, 6), r.uniform(0, 2 * PI), r.uniform(0.4, 5.5)
        s = self.point(cx + rad * math.cos(a), cy + rad * math.sin(a))
        e = self.point(cx + rad * math.cos(a + b), cy + rad * math.sin(a + b))
        self.arcs.append((c, s, e, rad, b))

    def dist(self, p, q):
        (a, b), (c, d) = self.at(p), self.at(q)
        return math.hypot(a - c, b - d)

    def random_constraint(self):
        r, at = self.r, self.at
        pick = lambda k: r.sample(self.points, k)
        kind = r.choice(["fixed", "distance", "distance", "horizontal_distance",
                         "vertical_distance", "point_line_distance", "lines_at_angle",
                         "points_at_angle", "midpoint", "symmetric", "distance_var",
                         "vertical_point_line_distance", "horizontal_point_line_distance",
                         "circle_radius", "line_tangent_to_circle", "circle_tangent_to_circle",
                         "arc", "arc_radius", "arc_length", "arc_angle",
                         "point_arc_coincident", "points_coincident", "scalar_equal",
                         "lines_equal_length", "horizontal", "vertical"])
        if kind == "fixed":
            i = r.randrange(len(self.v))
            return kind, self.v[i], (i,)
        if kind == "scalar_equal":
            i = r.randrange(len(self.v))
            return kind, 0, (i, self.var(self.v[i]))
        if kind in ("circle_radius", "line_tangent_to_circle", "circle_tangent_to_circle"):
            if not self.circles:
                return None
            c, rad = r.choice(self.circles)
            if kind == "circle_radius":
                return kind, self.v[rad], (rad,)
            cx, cy = at(c)
            t, u = r.uniform(0, 2 * PI), r.uniform(1, 6)
            if kind == "line_tangent_to_circle":
                x, y = cx + self.v[rad] * math.cos(t), cy + self.v[rad] * math.sin(t)
                p = self.point(x - u * math.sin(t), y + u * math.cos(t))
                w = r.choice([-3, 2, 4])
                q = self.point(x - (u + w) * math.sin(t), y + (u + w) * math.cos(t))
                return kind, 0, (*p, *q, *c, rad)
            other = r.uniform(0.5, 4)
            d = r.choice([self.v[rad] + other, abs(self.v[rad] - other)])
            q = self.point(cx + d * math.cos(t), cy + d * math.sin(t))
            ro = self.var(other)
            self.circles.append((q, ro))
            return kind, 0, (*c, rad, *q, ro)
        if kind in ("arc", "arc_radius", "arc_length", "arc_angle", "point_arc_coincident"):
            if not self.arcs:
                return None
            c, s, e, rad, turn = r.choice(self.arcs)
            ids = (*c, *s, *e)
            if kind == "point_arc_coincident":
                (cx, cy), (sx, sy) = at(c), at(s)
                a = math.atan2(sy - cy, sx - cx) + turn * r.uniform(0.1, 0.9)
                return kind, 0, (*ids, *self.point(cx + rad * math.cos(a), cy + rad * math.sin(a)))
            return kind, {"arc": 0, "arc_radius": rad, "arc_length": rad * turn,
                          "arc_angle": turn}[kind], ids
        if kind in ("horizontal", "vertical", "horizontal_distance", "vertical_distance"):
            p, q = pick(2)
            i = 0 if kind in ("vertical", "horizontal_distance") else 1
            if "distance" in kind:
                return kind, self.v[p[i]] - self.v[q[i]], (p[i], q[i])
            new = [None, None]
            new[i] = self.v[p[i]]
            return kind, 0, (p[i], self.point(*new)[i])
        if kind == "distance":
            p, q = pick(2)
            return kind, self.dist(p, q), (*p, *q)
        if kind == "distance_var":
            p, q = pick(2)
            return kind, 0, (*p, *q, self.var(self.dist(p, q)))
        if kind == "points_coincident":
            p, = pick(1)
            return kind, 0, (*p, *self.point(*at(p)))
        if kind == "midpoint":
            p, q = pick(2)
            (a, b), (c, d) = at(p), at(q)
            return kind, 0, (*p, *q, *self.point((a + c) / 2, (b + d) / 2))
        p, q, s = pick(3)
        (px, py), (qx, qy), (sx, sy) = at(p), at(q), at(s)
        dx, dy = qx - px, qy - py
        if kind == "point_line_distance":
            return kind, (dx * (sy - py) - dy * (sx - px)) / math.hypot(dx, dy), (*s, *p, *q)
        if kind == "vertical_point_line_distance":
            return kind, sy - py - dy / dx * (sx - px), (*s, *p, *q)
        if kind == "horizontal_point_line_distance":
            return kind, sx - px - dx / dy * (sy - py), (*s, *p, *q)
        if kind == "points_at_angle":
            a = math.atan2(sy - py, sx - px) - math.atan2(dy, dx)
            return kind, a, (*p, *q, *s)
        if kind == "symmetric":
            f = ((sx - px) * dx + (sy - py) * dy) / (dx * dx + dy * dy)
            m = self.point(2 * (px + f * dx) - sx, 2 * (py + f * dy) - sy)
            return kind, 0, (*p, *q, *s, *m)
        if kind == "lines_at_angle":
            w, a = r.uniform(2, 9), r.choice([0, PI / 2, r.uniform(-3, 3)])
            t = math.atan2(dy, dx) + a
            return kind, a, (*p, *q, *s, *self.point(sx + w * math.cos(t), sy + w * math.sin(t)))
        if kind == "lines_equal_length":
            w, t = math.hypot(dx, dy), r.uniform(0, 2 * PI)
            return kind, 0, (*p, *q, *s, *self.point(sx + w * math.cos(t), sy + w * math.sin(t)))


def random_problem(name, r):
    s = Sketch(r)
    for _ in range(r.randint(3, 5)):
        s.point()
    for _ in range(r.randint(0, 2)):
        s.circle()
    for _ in range(r.randint(0, 2)):
        s.arc()
    constraints = [("arc", 0, (*a[0], *a[1], *a[2])) for a in s.arcs]
    for _ in range(r.choice([3, 6, 10, 20, 40])):
        try:
            c = s.random_constraint()
        except ZeroDivisionError:  # it picked two points in the same place
            continue
        if c:
            constraints.append(c)
    mode = r.choice(["plain", "plain", "plain", "false", "priority", "weight"])
    if mode != "plain":
        for i in range(len(constraints)):
            kind, value, ids = constraints[i]
            side, priority, weight = "auto", 0, 1.0
            measured = value != 0 or kind == "fixed"
            if measured and r.random() < (0.1 if mode == "false" else 0.05):
                value += r.choice([-1, 1]) * r.uniform(0.2, 1)
            if mode == "priority":
                priority = r.choice([0, 0, 1, 2])
            if mode == "weight":
                weight = r.choice([0.1, 1.0, 1.0, 10.0])
            constraints[i] = (kind, value, ids, side, priority, weight)
    noise = r.choice([0.001, 0.03, 0.2])
    emit(f"{name}-{mode}-{noise}", [v + r.gauss(0, noise) for v in s.v], constraints)


# ---- One big outline ----------------------------------------------------------

def chain(n):
    r = random.Random(n)
    s = Sketch(r)
    x = y = 0.0
    t = 0.0
    pts = []
    for i in range(n):
        pts.append(s.point(x, y))
        t += r.uniform(-1, 1) + 2 * PI / n
        x, y = x + 5 * math.cos(t), y + 5 * math.sin(t)
    c = [("fixed", 0, (pts[0][0],)), ("fixed", 0, (pts[0][1],))]
    for i in range(1, n):
        c.append(("distance", s.dist(pts[i - 1], pts[i]), (*pts[i - 1], *pts[i])))
        if i > 1:
            p, q, o = s.at(pts[i - 2]), s.at(pts[i]), s.at(pts[i - 1])
            a = math.atan2(q[1] - o[1], q[0] - o[0]) - math.atan2(p[1] - o[1], p[0] - o[0])
            c.append(("points_at_angle", a, (*pts[i - 1], *pts[i - 2], *pts[i])))
    c.append(("horizontal_distance", s.v[pts[1][0]] - s.v[pts[0][0]], (pts[1][0], pts[0][0])))
    # Ties across the outline, so that it is not just a narrow band.
    for i in range(0, n // 2, 10):
        mid = s.point((s.v[pts[i][0]] + s.v[pts[-1 - i][0]]) / 2,
                      (s.v[pts[i][1]] + s.v[pts[-1 - i][1]]) / 2)
        c.append(("midpoint", 0, (*pts[i], *pts[-1 - i], *mid)))
    emit(f"chain-{n}", [v + r.gauss(0, 1e-3) for v in s.v], c)


# ---- The original's test cases ------------------------------------------------

def number(text):
    m = re.fullmatch(r"sqrt\((.*)\)", text.strip())
    return math.sqrt(number(m[1])) if m else float(text)


def convert(name, text):
    head, guesses = text.split("# guesses")
    guess = {}
    for label, value in re.findall(r"([\w.]+) roughly (.+)", guesses):
        guess[label] = [float(x) for x in value.strip("() ").split(",")]
    ids, values = {}, []

    def add(label):
        ids[label] = tuple(range(len(values), len(values) + len(guess[label])))
        values.extend(guess[label])

    lines = [l.strip() for l in head.splitlines()[1:] if l.strip()]
    declared = [l.split() for l in lines if re.match(r"(point|circle|arc) ", l)]
    for what, parts in ("point", [""]), ("circle", [".center", ".radius"]), ("arc", [".a", ".b", ".center"]):
        for w, label in declared:
            if w == what:
                for part in parts:
                    add(label + part)
    out = []
    arc = lambda a: ids[a + ".center"] + ids[a + ".a"] + ids[a + ".b"]
    for l in lines:
        if re.match(r"(point|circle|arc|line) |line\(", l):
            continue
        if m := re.fullmatch(r"([\w.]+?)\.([xy]) *= *(.+)", l):
            out.append(("fixed", number(m[3]), (ids[m[1]]["xy".index(m[2])],)))
            continue
        if m := re.fullmatch(r"([\w.]+) *= *\((.+),(.+)\)", l):
            out += [("fixed", number(m[2 + i]), (ids[m[1]][i],)) for i in (0, 1)]
            continue
        what, rest = re.fullmatch(r"(\w+) *\((.*)\)", l).groups()
        a = [x.strip() for x in rest.split(",")]
        pts = lambda *k: sum((ids[a[i]] for i in k), ())
        if what in ("vertical", "horizontal"):
            i = what == "horizontal"
            out.append((what, 0, (ids[a[0]][i], ids[a[1]][i])))
        elif what == "distance":
            out.append((what, number(a[2]), pts(0, 1)))
        elif what == "coincident":
            out.append(("points_coincident", 0, pts(0, 1)))
        elif what in ("lines_equal_length", "symmetric", "midpoint"):
            out.append((what, 0, pts(*range(len(a)))))
        elif what in ("parallel", "perpendicular"):
            out.append(("lines_at_angle", PI / 2 if what[1] == "e" else 0, pts(0, 1, 2, 3)))
        elif what == "lines_at_angle":
            unit = PI / 180 if a[4].endswith("deg") else 1
            out.append((what, float(a[4][:-3]) * unit, pts(0, 1, 2, 3)))
        elif what == "radius":
            out.append(("circle_radius", number(a[1]), ids[a[0] + ".radius"]))
        elif what == "tangent":
            out.append(("line_tangent_to_circle", 0,
                        pts(0, 1) + ids[a[2] + ".center"] + ids[a[2] + ".radius"]))
        elif what == "is_arc":
            out.append(("arc", 0, arc(a[0])))
        elif what in ("arc_radius", "arc_length"):
            out.append((what, number(a[1]), arc(a[0])))
        elif what == "point_line_distance":
            out.append((what, number(a[3]), pts(0, 1, 2)))
        elif what == "point_arc_coincident":
            out.append((what, 0, arc(a[1]) + ids[a[0]]))
        else:
            raise SystemExit(f"{name}: cannot convert {l}")
    emit(name, values, out)


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "random":
        rng = random.Random(int(sys.argv[3]))
        for i in range(int(sys.argv[2])):
            random_problem(f"random{i}", rng)
    elif mode == "chain":
        chain(int(sys.argv[2]))
    else:
        for f in sorted(pathlib.Path(sys.argv[2]).glob("*/*.md")):
            name = f.parent.name + ("" if f.stem == "problem" else "-" + f.stem.removeprefix("problem_"))
            convert(name, f.read_text())
