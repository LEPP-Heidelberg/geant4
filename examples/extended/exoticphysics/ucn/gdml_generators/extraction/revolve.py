"""Exact (r, z) profile + hole extraction for turned (axisymmetric) parts, straight from the STEP faces.

For a part with a main axis (point p0, direction a) every face coaxial with that axis gives one piece of
the meridian contour:
    PLANE  (normal || a)          -> radial segment at z = const, r between its coaxial edge circles
    CYLINDRICAL (coaxial)         -> axial segment at r = const, z between its edge circles
    CONICAL (coaxial)             -> straight segment between its two edge circles
    TOROIDAL (coaxial, fillet)    -> circular arc (centre, radius, convex/concave from the face sense)
The pieces are chained into one closed contour.  Fillet arcs are NOT approximated by chords: in the
polygon a convex fillet arc A->B is replaced by A->C->B (C = arc centre) and the full torus is UNIONED;
a concave fillet arc is replaced by A->K->B (K = intersection of the end tangents) and the torus is
SUBTRACTED.  In both cases the rest of the torus disc lies where the polygon already has the right
material state, so the result is the exact solid of revolution.

Non-coaxial small cylinders (sense '-') are holes; drill-point cones and flat bottoms are detected.
"""
import math
import numpy as np

TOL = 1e-6


def _frame(a):
    a = np.asarray(a, float); a = a / np.linalg.norm(a)
    return a


def coax(face, p0, a, tol=1e-7):
    M = face["M"]
    if M is None: return False
    z = M[:3, 2]; o = M[:3, 3]
    if face["type"] == "PLANE":
        return abs(abs(np.dot(z, a)) - 1) < tol
    if abs(abs(np.dot(z, a)) - 1) > tol: return False
    d = o - p0
    return np.linalg.norm(d - np.dot(d, a) * a) < 1e-6


def rz(p, p0, a):
    d = p - p0; z = float(np.dot(d, a)); r = float(np.linalg.norm(d - z * a)); return r, z


def coax_circles(face, p0, a):
    """(r, z) of every boundary CIRCLE coaxial with the main axis"""
    out = []
    for kind, M, R in face["curves"]:
        if kind != "CIRCLE": continue
        z = M[:3, 2]; o = M[:3, 3]
        if abs(abs(np.dot(z, a)) - 1) > 1e-7: continue
        d = o - p0
        if np.linalg.norm(d - np.dot(d, a) * a) > 1e-6: continue
        out.append((R, float(np.dot(d, a))))
    return out


def _uniq(vals, tol=1e-7):
    vals = sorted(vals); out = []
    for v in vals:
        if not out or abs(v - out[-1]) > tol: out.append(v)
    return out


def segments(faces, p0, a):
    """returns list of segments: ('L', P, Q) or ('ARC', P, Q, C, rad, convex)"""
    segs = []; seen_tor = {}
    for fc in faces:
        if not coax(fc, p0, a): continue
        circ = coax_circles(fc, p0, a); t = fc["type"]
        if t == "PLANE":
            if not circ: continue
            z = circ[0][1]; rs = _uniq([c[0] for c in circ])
            if len(rs) == 1: rs = [0.0] + rs
            segs.append(("L", (min(rs), z), (max(rs), z), fc["id"]))
        elif t == "CYLINDRICAL":
            zs = _uniq([c[1] for c in circ]); r = fc["r"]
            assert len(zs) >= 2, ("cyl without two coaxial circles", fc["id"], zs)
            segs.append(("L", (r, min(zs)), (r, max(zs)), fc["id"]))
        elif t == "CONICAL":
            pts = sorted(set((round(c[0], 9), round(c[1], 9)) for c in circ))
            assert len(pts) == 2, ("cone", fc["id"], pts)
            segs.append(("L", pts[0], pts[1], fc["id"]))
        elif t == "TOROIDAL":
            M = fc["M"]; cz = float(np.dot(M[:3, 3] - p0, a))
            key = (round(fc["R"], 9), round(fc["r"], 9), round(cz, 9))
            pts = [(round(c[0], 9), round(c[1], 9)) for c in circ]
            seen_tor.setdefault(key, {"pts": set(), "convex": fc["same_sense"], "ids": []})
            seen_tor[key]["pts"].update(pts); seen_tor[key]["ids"].append(fc["id"])
        else:
            raise ValueError(t)
    # split faces (SolidWorks seam halves) give the same segment twice: keep one; round to 1e-9 mm
    rd = lambda p: (round(p[0], 9) + 0.0, round(p[1], 9) + 0.0)
    uniq = {}
    for sg in segs:
        P, Q = rd(sg[1]), rd(sg[2])
        k = tuple(sorted([P, Q]))
        if k not in uniq: uniq[k] = ("L", P, Q, sg[3])
    segs = list(uniq.values())
    for (R, rr, cz), d in seen_tor.items():
        pts = sorted(d["pts"])
        # a fillet split in two faces has 3 circles: the two extreme points are the arc ends
        C = (R, cz)
        if len(pts) > 2:
            # pick the pair with the largest angular separation
            best = None
            for i in range(len(pts)):
                for j in range(i + 1, len(pts)):
                    v1 = np.subtract(pts[i], C); v2 = np.subtract(pts[j], C)
                    ang = math.acos(max(-1, min(1, np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2)))))
                    if best is None or ang > best[0] - 1e-9: best = (ang, pts[i], pts[j])
            pts = [best[1], best[2]]
        segs.append(("ARC", pts[0], pts[1], C, rr, d["convex"], d["ids"]))
    return segs


def chain(segs):
    """order segments into one closed loop; open ends on the axis (r=0) are joined along the axis"""
    pts = lambda s: (s[1], s[2])
    key = lambda p: (round(p[0], 6), round(p[1], 6))
    remaining = list(segs)
    # add axis closure if needed
    deg = {}
    for s in remaining:
        for p in pts(s): deg[key(p)] = deg.get(key(p), 0) + 1
    odd = [k for k, v in deg.items() if v % 2]
    if odd:
        assert len(odd) == 2 and all(abs(k[0]) < 1e-9 for k in odd), ("open contour", odd)
        remaining.append(("L", odd[0], odd[1], "axis"))
    loop = [remaining.pop(0)]
    cur = key(loop[0][2])
    while remaining:
        for i, s in enumerate(remaining):
            if key(s[1]) == cur:
                loop.append(s); cur = key(s[2]); remaining.pop(i); break
            if key(s[2]) == cur:
                s2 = (s[0], s[2], s[1]) + tuple(s[3:]); loop.append(s2); cur = key(s2[2]); remaining.pop(i); break
        else:
            raise ValueError(f"cannot continue contour at {cur}; left: {remaining}")
    assert cur == key(loop[0][1]), "contour not closed"
    return loop


def _tangent_corner(P, Q, C):
    """intersection of the circle tangents at P and Q (circle centre C)"""
    P, Q, C = map(np.asarray, (P, Q, C))
    nP = P - C; nQ = Q - C
    # tangent line at P: (X - P).nP = 0 ; at Q: (X - Q).nQ = 0
    A = np.array([nP, nQ]); b = np.array([np.dot(P, nP), np.dot(Q, nQ)])
    if abs(np.linalg.det(A)) < 1e-12:
        raise ValueError("parallel tangents (semicircular concave arc) - not supported")
    return tuple(np.linalg.solve(A, b))


SAGITTA = 1e-4   # mm: max distance between a fillet arc and its inscribed chords


def arc_points(P, C, rr, sweep, sagitta=SAGITTA):
    """points strictly between P and the arc end (excl. both ends), inscribed chords, max sagitta"""
    half = math.acos(max(-1.0, 1.0 - sagitta / rr))           # half angle of one chord
    n = max(1, int(math.ceil(abs(sweep) / (2 * half))))
    a0 = math.atan2(P[1] - C[1], P[0] - C[0])
    return [(C[0] + rr * math.cos(a0 + sweep * k / n), C[1] + rr * math.sin(a0 + sweep * k / n)) for k in range(1, n)]


def polygon(loop, fillets="chords", sagitta=SAGITTA):
    """polygon points (r, z) + torus list [(R, zc, r, convex)].
    fillets="chords": fillet arcs become inscribed chords (max sagitta) in the polygon, no tori.
       (default: G4Torus in Geant4 11.3.2 gives false boundaries/hits for rays within ~0.1 rad of its
        axis at these R/r ratios (27..49) -- see extraction/README.md -- so it is not used.)
    fillets="torus": exact arcs via G4Torus booleans (A->C->B + union for convex, A->K->B + subtraction
       for concave)."""
    poly = []; tori = []
    for s in loop:
        if s[0] == "L":
            poly.append(tuple(s[1]))
        else:
            P, Q, C, rr, convex = s[1], s[2], s[3], s[4], s[5]
            poly.append(tuple(P))
            if fillets == "chords":
                poly += arc_points(P, C, rr, s[7], sagitta)
            else:
                poly.append(tuple(C) if convex else _tangent_corner(P, Q, C))
                tori.append((C[0], C[1], rr, convex))
    # drop consecutive duplicates and collinear points
    out = []
    for p in poly:
        if out and abs(out[-1][0] - p[0]) < 1e-9 and abs(out[-1][1] - p[1]) < 1e-9: continue
        out.append(p)
    if abs(out[0][0] - out[-1][0]) < 1e-9 and abs(out[0][1] - out[-1][1]) < 1e-9: out.pop()
    changed = True
    while changed:
        changed = False
        for i in range(len(out)):
            a_, b_, c_ = np.array(out[i - 1]), np.array(out[i]), np.array(out[(i + 1) % len(out)])
            cr = (b_[0] - a_[0]) * (c_[1] - a_[1]) - (b_[1] - a_[1]) * (c_[0] - a_[0])
            if abs(cr) < 1e-14 and np.dot(b_ - a_, c_ - b_) > 0:
                out.pop(i); changed = True; break
    # counter-clockwise in (r, z), start at a square corner (see GDML_ENCLOSURE_INTEGRATION.md 1.6 item 2:
    # G4GenericPolycone's self-crossing test is round-off sensitive)
    area = 0.5 * sum(out[i - 1][0] * out[i][1] - out[i][0] * out[i - 1][1] for i in range(len(out)))
    if area < 0: out = out[::-1]
    def square(i):
        a_, b_, c_ = out[i - 1], out[i], out[(i + 1) % len(out)]
        u = (b_[0] - a_[0], b_[1] - a_[1]); v = (c_[0] - b_[0], c_[1] - b_[1])
        axis_u = abs(u[0]) < 1e-12 or abs(u[1]) < 1e-12; axis_v = abs(v[0]) < 1e-12 or abs(v[1]) < 1e-12
        return axis_u and axis_v and abs(u[0] * v[0] + u[1] * v[1]) < 1e-12
    for i in range(len(out)):
        if square(i): out = out[i:] + out[:i]; break
    return out, tori


def profile_volume(loop, n_arc=2000):
    """exact volume of the TRUE solid of revolution (arcs integrated, not the polygon):
    V = pi * | closed integral of r^2 dz |"""
    s = 0.0
    for seg in loop:
        if seg[0] == "L":
            (r1, z1), (r2, z2) = seg[1], seg[2]
            # integral of r^2 dz along a line: (z2-z1) * (r1^2 + r1 r2 + r2^2) / 3
            s += (z2 - z1) * (r1 * r1 + r1 * r2 + r2 * r2) / 3.0
        else:
            P, Q, C, rr, convex = seg[1], seg[2], seg[3], seg[4], seg[5]
            a0 = math.atan2(P[1] - C[1], P[0] - C[0]); a1 = math.atan2(Q[1] - C[1], Q[0] - C[0])
            d = seg[7]  # signed sweep, set by resolve_semicircles()
            # Simpson on the parametrisation
            n = n_arc
            ts = np.linspace(0, d, n + 1)
            r = C[0] + rr * np.cos(a0 + ts); z = C[1] + rr * np.sin(a0 + ts)
            dz = rr * np.cos(a0 + ts) * 1.0
            fvals = r * r * dz
            h = d / n
            s += h / 3 * (fvals[0] + fvals[-1] + 4 * fvals[1:-1:2].sum() + 2 * fvals[2:-1:2].sum())
    return math.pi * abs(s)


def resolve_semicircles(loop):
    """attach the sweep (signed angle) to each ARC so that profile_volume integrates the right side.
    Convex: the arc bulges OUT of the polygon (away from the loop interior). Concave: INTO it."""
    # orientation of the loop (polygon through the arc end points)
    P = [s[1] for s in loop]
    area = 0.5 * sum(P[i - 1][0] * P[i][1] - P[i][0] * P[i - 1][1] for i in range(len(P)))
    ccw = area > 0
    out = []
    for s in loop:
        if s[0] != "ARC": out.append(s); continue
        Pp, Q, C, rr, convex = s[1], s[2], s[3], s[4], s[5]
        a0 = math.atan2(Pp[1] - C[1], Pp[0] - C[0]); a1 = math.atan2(Q[1] - C[1], Q[0] - C[0])
        da = (a1 - a0) % (2 * math.pi)
        best = None
        for d in (da, da - 2 * math.pi):
            m = np.array([C[0] + rr * math.cos(a0 + d / 2), C[1] + rr * math.sin(a0 + d / 2)])
            chord = np.subtract(Q, Pp)
            # left of the travel direction = interior for a CCW loop
            left = chord[0] * (m[1] - Pp[1]) - chord[1] * (m[0] - Pp[0]) > 0
            outward = (not left) if ccw else left
            if outward == convex:
                if best is None or abs(d) < abs(best): best = d
        out.append(tuple(s[:7]) + (best,) if len(s) >= 7 else tuple(s) + (None, best))
    return out


# ------------------------------------------------------------------ holes
def holes(faces, p0=None, a=None, rmax=5.0):
    """Small cylindrical holes (sense '-') not coaxial with the main axis.
    returns list of dict(r, axis_point, dir (pointing from the open end into the material), t_open, t_bottom,
    tip (bool: drill point), open_both (through))."""
    cyl = {}
    for fc in faces:
        if fc["type"] != "CYLINDRICAL" or fc["same_sense"] or fc["r"] > rmax: continue
        if a is not None and coax(fc, p0, a): continue
        M = fc["M"]; z = M[:3, 2]; o = M[:3, 3]
        k = int(np.argmax(np.abs(z))); z = z if z[k] > 0 else -z
        # canonical point on the axis: projection of origin onto axis line
        c = o - np.dot(o, z) * z
        key = (round(fc["r"], 6),) + tuple(np.round(z, 6)) + tuple(np.round(c, 4))
        ts = [float(np.dot(v, z)) for v in fc["verts"]]
        d = cyl.setdefault(key, {"r": fc["r"], "dir": z, "c": c, "ts": [], "ids": []})
        d["ts"] += ts; d["ids"].append(fc["id"])
    out = []
    for key, d in cyl.items():
        t0, t1 = min(d["ts"]), max(d["ts"])
        closed = {t0: None, t1: None}
        # drill point cones / flat bottoms sharing the axis
        for fc in faces:
            if fc["M"] is None: continue
            z = fc["M"][:3, 2]; o = fc["M"][:3, 3]
            if abs(abs(np.dot(z, d["dir"])) - 1) > 1e-7: continue
            dd = o - d["c"]
            if fc["type"] == "CONICAL":
                if np.linalg.norm(dd - np.dot(dd, d["dir"]) * d["dir"]) > 1e-6: continue
                ts = [float(np.dot(v, d["dir"])) for v in fc["verts"]]
                tb = float(np.dot(o, d["dir"]))  # cone base plane (r = hole radius)
                apex = [t for t in ts if abs(t - tb) > 1e-6]
                for end in (t0, t1):
                    if abs(tb - end) < 1e-6:
                        closed[end] = ("tip", apex[0] if apex else tb)
            elif fc["type"] == "PLANE":
                vs = fc["verts"]
                if len(vs) == 0: continue
                # small disc face exactly closing the hole end
                cen = vs.mean(0); rr = np.linalg.norm((vs - cen) - np.outer((vs - cen) @ d["dir"], d["dir"]), axis=1)
                cd = cen - d["c"]
                if np.linalg.norm(cd - np.dot(cd, d["dir"]) * d["dir"]) < 1e-6 and np.all(rr <= d["r"] + 1e-6) and fc["nloops"] == 1:
                    tp = float(np.dot(vs[0], d["dir"]))
                    for end in (t0, t1):
                        if abs(tp - end) < 1e-6: closed[end] = ("flat", tp)
        out.append({"r": d["r"], "dir": d["dir"], "c": d["c"], "t0": t0, "t1": t1,
                    "end0": closed[t0], "end1": closed[t1], "ids": d["ids"]})
    return out


def hole_volume(h):
    v = math.pi * h["r"] ** 2 * (h["t1"] - h["t0"])
    for e in ("end0", "end1"):
        if h[e] and h[e][0] == "tip":
            end = h["t0"] if e == "end0" else h["t1"]
            v += math.pi * h["r"] ** 2 * abs(h[e][1] - end) / 3
    return v


def polygon_volume(poly):
    """volume of revolution of a closed polygon (r, z): pi * |sum (z2-z1)(r1^2+r1 r2+r2^2)/3|"""
    s = 0.0
    for i in range(len(poly)):
        (r1, z1), (r2, z2) = poly[i - 1], poly[i]
        s += (z2 - z1) * (r1 * r1 + r1 * r2 + r2 * r2) / 3.0
    return math.pi * abs(s)
