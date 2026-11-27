#!/usr/bin/env python3
"""Rebuild the connected body and check its gain over the released double screw."""
import ast
import csv
from decimal import Decimal, getcontext
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import atan2, sin, sqrt
from pathlib import Path
import re
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
BASELINE_SHA256 = "87a0dc6e364b7638bec4d6f11560e38722049eadd42bd895d284f8b829e8fc03"
getcontext().prec = 70
D = Decimal
PI = D("3.1415926535897932384626433832795028841971693993751058209749445923078164")
DELTA = D(2) ** -40
SCALE = 1 - DELTA
BODY_CENTER = (D(0), D("0.5"), D("0.5"))
WITNESS = tuple(map(D, ("-.01601243421412", ".80268421052632", ".21240458015267")))
EDGES = tuple(tuple(map(D, row)) for row in (
    (".00000102170763", "0", "0"),
    (".00029934517951", ".002", "0"),
    ("-.00019923673802", "0", ".01"),
))
ANCHOR = (WITNESS[0] - D(".025"), *WITNESS[1:])


def normsquared(v):
    return sum(x * x for x in v)


def normalize(v, root=sqrt):
    n = root(normsquared(v))
    return tuple(x / n for x in v)


def matrix(q):
    x, y, z, w = q
    return (
        (1 - 2*(y*y + z*z), 2*(x*y - z*w), 2*(x*z + y*w)),
        (2*(x*y + z*w), 1 - 2*(x*x + z*z), 2*(y*z - x*w)),
        (2*(x*z - y*w), 2*(y*z + x*w), 1 - 2*(x*x + y*y)),
    )


def apply(matrix, point):
    return tuple(sum(x*y for x, y in zip(row, point)) for row in matrix)


def sincos(x):
    """Taylor series for the half angles, all of magnitude below pi."""
    a, b = x, D(1)
    s, c = a, b
    for k in range(1, 80):
        a *= -x*x / ((2*k)*(2*k+1))
        b *= -x*x / ((2*k-1)*(2*k))
        s, c = s+a, c+b
    return s, c


def source_quaternion(angles):
    (sz, cz), (sy, cy), (sx, cx) = (sincos(a*PI/360) for a in angles)
    return (
        sx*cy*cz + cx*sy*sz,
        cx*sy*cz - sx*cy*sz,
        cx*cy*sz + sx*sy*cz,
        cx*cy*cz - sx*sy*sz,
    )


def baseline():
    data = (ROOT / "baseline.npy").read_bytes()
    assert sha256(data).hexdigest() == BASELINE_SHA256
    assert data[:8] == b"\x93NUMPY\x01\x00"
    end = 10 + int.from_bytes(data[8:10], "little")
    header = ast.literal_eval(data[10:end].decode("ascii"))
    assert header == {"descr": "<f8", "fortran_order": False, "shape": (2223, 6)}
    return [tuple(map(D.from_float, row)) for row in struct.iter_unpack("<6d", data[end:])]


def midpoint(a, b):
    qa, qb = map(source_quaternion, (a[3:], b[3:]))
    assert sum(x*y for x, y in zip(qa, qb)) > 0
    q = normalize(tuple(x+y for x, y in zip(qa, qb)), D.sqrt)
    return tuple((x+y)/2 for x, y in zip(a[:3], b[:3])), q


def check_retied_path(knots):
    p = baseline()
    original = [
        midpoint(p[299], p[300]),
        *((row[:3], source_quaternion(row[3:])) for row in p[300:872]),
        midpoint(p[871], p[872]),
    ]
    assert len(original) == len(knots)
    rotation_error = D(0)
    translation_error = D(0)
    last = None
    for (t, q), (t0, q0) in zip(knots, original):
        q = normalize(tuple(map(D, q)), D.sqrt)
        if sum(a*b for a, b in zip(q, q0)) < 0:
            q = tuple(-x for x in q)
        tq = apply(matrix(q0), BODY_CENTER)
        target = tuple(SCALE*x + DELTA*(D(".5")-y) for x, y in zip(t0, tq))
        rotation_error = max(rotation_error, normsquared(a-b for a, b in zip(q, q0)).sqrt())
        translation_error = max(translation_error, normsquared(a-b for a, b in zip(t, target)).sqrt())
        assert t0[0] >= D("-.01") and t0[1] < D("3.22")
        assert matrix(q0)[1][0] > D("-.01")
        if last is not None:
            assert normsquared(x-y for x, y in zip(last, q0)) < D(".01")**2
        last = q0
    assert rotation_error < D("5e-15")
    assert translation_error < D("4e-15")
    # The SLERP and translation deviations jointly fit inside the shrink margin.
    assert 17*D("5e-15") + D("4e-15") + DELTA*D(".041")**2/8 < DELTA/2

    points = [
        tuple(c + sum(sign*edge[i] for sign, edge in zip(signs, EDGES))
              for i, c in enumerate(WITNESS))
        for signs in product((-1, 1), repeat=3)
    ]
    for point in [*points, ANCHOR]:
        assert -4 < point[0] < 0 and 0 < point[1] < 1 and 0 < point[2] < 1
    original_rotation = matrix(source_quaternion(p[1202][3:]))
    min_y = min(
        apply(original_rotation, tuple((x - DELTA*b)/SCALE for x, b in zip(v, BODY_CENTER)))[1]
        + p[1202][1] for v in points
    )
    assert min_y > D("6.000001")
    witness_vol = 8 * EDGES[0][0] * EDGES[1][1] * EDGES[2][2]
    gain = witness_vol - 4*(1-SCALE**3)
    assert gain > D("1.52e-10")
    print(f"Witness volume {witness_vol:.12e}. Guaranteed gain over the released path {gain:.12e}.",
          flush=True)
    return [tuple(map(float, point)) for point in [*points, ANCHOR]]


def prepare(knots, divisions):
    for (t0, q0), (t1, q1) in zip(knots, knots[1:]):
        qa, qb = (normalize(tuple(map(float, q))) for q in (q0, q1))
        if sum(a*b for a, b in zip(qa, qb)) < 0:
            qb = tuple(-x for x in qb)
        angle = 2*atan2(sqrt(normsquared(a-b for a, b in zip(qa, qb))),
                        sqrt(normsquared(a+b for a, b in zip(qa, qb))))
        rotation_step = (2*angle+1e-12)/divisions
        sag = 4.25*rotation_step**2/8 + 1e-12
        for k in range(divisions):
            u = k/divisions
            if k == 0 or angle == 0:
                q = qa
            else:
                weight_a, weight_b = sin((1-u)*angle)/sin(angle), sin(u*angle)/sin(angle)
                q = normalize(tuple(weight_a*a + weight_b*b for a, b in zip(qa, qb)))
            translation = tuple(float(x)+u*float(y-x) for x, y in zip(t0, t1))
            yield matrix(q), translation, sag
    t, q = knots[-1]
    yield matrix(normalize(tuple(map(float, q)))), tuple(map(float, t)), 0.0


def check_bridge_motion(knots, points, label="Witness and bridge"):
    def margins(r, t):
        images = [tuple(a+b for a, b in zip(apply(r, point), t)) for point in points]
        x, y, z = zip(*images)
        common = min(min(x)+5, 1-max(x), min(y), 5-max(y), min(z), 1-max(z))
        return min(common, 1-max(y)), min(common, min(x))

    old = None
    slack = float("inf")
    for r, t, sag in prepare(knots, 12):
        current = margins(r, t)
        if old is not None:
            a, b, s = old
            slack = min(slack, max(min(a, current[0]), min(b, current[1]))-s)
        old = (*current, sag)
    assert slack > 1e-6
    print(f"{label} clearance at least {slack:.12e}.", flush=True)


def check_boundary_prisms(knots):
    # Integer footprint coordinates in cyclic order, scaled by 4096.
    faces = {name: [] for name in ("y0", "y1", "z0", "z1")}
    with (ROOT / "boundary.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            faces[row["face"]].append((int(row["x"]), int(row["transverse"])))
    # Inward distances from the four walls in units of 2^-20.
    depths = {"y0": 5, "y1": 11, "z0": 20, "z1": 24}
    prisms = []
    for face, polygon in faces.items():
        assert len(set(polygon)) == len(polygon) and len(polygon) >= 3
        depth = Fraction(depths[face], 2**20)
        area = Fraction(0)
        vertices = []
        for i, (x, b) in enumerate(polygon):
            # The transverse buffer keeps prisms on different faces disjoint.
            assert -4*4096 <= x <= 0 and 1 < b < 4095
            u, v = polygon[(i+1) % len(polygon)]
            assert all((u-x)*(t-b) > (v-b)*(s-x) for s, t in polygon
                       if (s, t) not in ((x, b), (u, v)))
            area += Fraction(x*v-b*u, 2*4096**2)
            for distance in (float(depth), 1/4096):
                coordinate = distance if face[1] == "0" else 1-distance
                yz = (coordinate, b/4096) if face[0] == "y" else (b/4096, coordinate)
                vertices.append((x/4096, *yz))
        vertices.append(tuple(map(float, ANCHOR)))
        check_bridge_motion(knots, vertices, f"Boundary prism {face} and bridge")
        prisms.append((area, depth))
    return prisms


def boundary_gain(prisms, grid):
    limit = min(Fraction(1, grid), Fraction(1, 4096))
    return sum(area * max(0, limit-depth) for area, depth in prisms)


def check_connected_body(knots, grid, mode=None):
    with TemporaryDirectory(prefix="retied-screw-") as directory:
        work = Path(directory)
        segment_path = work / "segments.txt"
        with segment_path.open("w") as stream:
            for divisions in (3, 24):
                poses = list(prepare(knots, divisions))
                print(len(poses), file=stream)
                for r, t, sag in poses:
                    print(*(a for row, bias in zip(r, t) for a in (*row, bias)), sag, file=stream)

        program = work / "enclose"
        subprocess.run(["c++", "-std=c++17", "-O3", "-pthread", str(ROOT / "enclose.cpp"),
                        "-o", str(program)], check=True)
        args = [str(program), str(grid), str(segment_path), *map(str, ANCHOR)]
        if mode == "--fixed-upper":
            result = subprocess.check_output([*args, mode], text=True)
            print(result, end="", flush=True)
            match = re.search(r"FIXED UPPER (\d+)/(\d+)", result)
            assert match
            return Fraction(*map(int, match.groups()))
        if grid == 16384 and mode != "--strips-only":
            result = subprocess.check_output([*args, "--refinement"], text=True)
            print(result, end="", flush=True)
            refined = re.search(r"REFINEMENT (\d+)/(\d+)", result)
            assert refined
            refinement = Fraction(*map(int, refined.groups()))
            if mode == "--refinement-only":
                return refinement
        else:
            refinement = Fraction(0)
        strips = subprocess.check_output([*args, "--strips"], text=True)
        print(strips, end="", flush=True)
        match = re.search(r"STRIPS (\d+)/(\d+)", strips)
        assert match
        added = Fraction(*map(int, match.groups()))
        if mode == "--strips-only":
            return added
        result = subprocess.check_output(args, text=True)
        print(result, end="")
        match = re.search(r"CONNECTED [\d.]+ = (\d+)/(\d+)", result)
        assert match
        volume = Fraction(*map(int, match.groups()))
        # The extra checks can attach to any regular prism. Add their volumes
        # when every regular prism belongs to the anchor component.
        counts = re.search(r"\((\d+) of (\d+) prisms\)", result)
        assert counts
        if counts.group(1) != counts.group(2):
            added = Fraction(0)
            refinement = Fraction(0)
        assert volume > Fraction("1.9239755")
        # The entire swept set lies in [-beta,0] x [0,1]^2 by the terminal pose.
        # This forces the certified component to meet every near-record shrunken body.
        beta = Fraction(knots[-1][0][1])
        assert volume + Fraction(SCALE)**3 * Fraction("1.9189") > beta
        return volume, added, refinement


def main():
    with (ROOT / "turn.csv").open(newline="") as stream:
        rows = list(csv.reader(stream))
    knots = [(tuple(D(x)/D(2)**51 for x in row[:3]), tuple(map(int, row[3:])))
             for row in rows[1:]]
    assert knots[0][1] == (0, 0, 0, 1) and knots[-1][1] == (1, 1, 1, 1)
    assert -1 < knots[0][0][0] < 1 and knots[0][0][1:] == (0, 0)
    assert knots[-1][0][0] == knots[-1][0][2] == 0
    assert 0 < knots[-1][0][1] < 5
    if sys.argv[1:] == ["--fixed-upper"]:
        check_connected_body(knots, 1024, mode="--fixed-upper")
        return
    if sys.argv[1:] in (["--strips-only"], ["--refinement-only"]):
        check_connected_body(knots, 16384, mode=sys.argv[1])
        return
    prisms = check_boundary_prisms(knots)
    if sys.argv[1:] == ["--boundary-only"]:
        for grid in (4096, 8192):
            print(f"Additional disjoint prism volume on the {grid} grid: {boundary_gain(prisms, grid)}")
        return
    points = check_retied_path(knots)
    check_bridge_motion(knots, points)
    grid = int(sys.argv[1]) if len(sys.argv) == 2 else 4096
    volume, strip_gain, refinement = check_connected_body(knots, grid)
    # The entry and terminal z walls exclude the outer z and y rows, respectively.
    total = volume + max(strip_gain, boundary_gain(prisms, grid)) + refinement
    print(f"Enlarged connected body, volume at least {total} = "
          f"{D(total.numerator)/D(total.denominator):.18f} (rounded).")


if __name__ == "__main__":
    main()
