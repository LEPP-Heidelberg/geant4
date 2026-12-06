"""Per-part CSG generators for the UCN extraction conduit (Hepworth_Extraction_Box_Converter.STEP).

Every generator works in the STEP PART frame (mm) and returns a g4csg.Solid whose F maps the GDML
solid frame to that part frame, so the instance placement is simply  T_step_instance @ F.

  revolved(...)  turned parts: profile, fillet tori and holes are all read from the STEP faces
                 (revolve.py) -- no hand-typed numbers.
  elbow(...)     the two elbow blocks: hand-built CSG (block, lugs, chamfers, crossing bores, spigots).
                 The block constants below are the STEP values (planes/cylinders listed by dump_faces.py);
                 holes are read from the STEP. Checked by validate_surfaces.py (every Geant4 surface
                 point must lie on a STEP surface with the same outward normal).
"""
import math
import numpy as np
import revolve as rv
from g4csg import Solid, T4, rot_z_to, place_in

EPS = 0.1   # mm: cutters pushed past open faces (no coplanar faces in subtractions)
FILLETS = "chords"   # fillet arcs as inscribed chords (rv.SAGITTA); "torus" = exact G4Torus (not robust, see README)


# ------------------------------------------------------------------ holes (shared)
def hole_cutter(g, h, base="hole"):
    """polycone cutter for a STEP hole, in a frame with z along h['dir'] through h['c'].
    Returns (solid name, 4x4 frame in part coordinates)."""
    r = h["r"]; t0, t1 = h["t0"], h["t1"]
    # z of the cutter = t (coordinate along dir); open ends are pushed out by EPS
    lo = t0 - EPS if h["end0"] is None else t0
    hi = t1 + EPS if h["end1"] is None else t1
    pts = []
    # build the contour from lo to hi along r = hole radius, closing on the axis
    if h["end0"] and h["end0"][0] == "tip":
        pts.append((0.0, h["end0"][1]))
    else:
        pts.append((0.0, lo))
    pts.append((r, lo))
    pts.append((r, hi))
    if h["end1"] and h["end1"][0] == "tip":
        pts.append((0.0, h["end1"][1]))
    else:
        pts.append((0.0, hi))
    # CCW in (r,z): (0,lo) -> (r,lo) -> (r,hi) -> (0,hi) is CCW
    name = g.generic_polycone(base, pts)
    F = T4(rot_z_to(h["dir"]), h["c"])
    return name, F


# ------------------------------------------------------------------ turned parts
def main_axis(faces):
    cyls = [f for f in faces if f["type"] == "CYLINDRICAL"]
    big = max(cyls, key=lambda f: f["r"])
    a = big["M"][:3, 2].copy(); k = int(np.argmax(np.abs(a))); a = a if a[k] > 0 else -a
    o = big["M"][:3, 3]; p0 = o - np.dot(o, a) * a
    a = np.round(a, 12); a /= np.linalg.norm(a); p0 = np.round(p0, 9)
    return p0, a


def revolved(g, faces, base):
    p0, a = main_axis(faces)
    loop = rv.resolve_semicircles(rv.chain(rv.segments(faces, p0, a)))
    poly, tori = rv.polygon(loop, fillets=FILLETS)
    hs = rv.holes(faces, p0, a)
    F = T4(rot_z_to(a), p0)              # solid frame: z = part axis, origin on the axis
    pc = g.generic_polycone(f"{base}_profile", poly)
    body = Solid(pc, F)
    add = [(t, g.torus(f"{base}_filletCvx", t[0], t[2])) for t in tori if t[3]]
    sub = [(t, g.torus(f"{base}_filletCcv", t[0], t[2])) for t in tori if not t[3]]
    if add:
        nodes = [(pc, (0, 0, 0), None)] + [(nm, (0, 0, t[1]), None) for t, nm in add]
        body = Solid(g.multiunion(f"{base}_withBeads", nodes), F)
    cut_nodes = [(nm, (0, 0, t[1]), None) for t, nm in sub]
    for i, h in enumerate(hs):
        hn, HF = hole_cutter(g, h, f"{base}_hole")
        pos, R = place_in(body, HF)
        cut_nodes.append((hn, pos, R))
    if len(cut_nodes) == 1:
        nm, pos, R = cut_nodes[0]
        body = Solid(g.boolean("subtraction", base, body.name, nm, pos, R), F)
    elif cut_nodes:
        cu = g.multiunion(f"{base}_cutters", cut_nodes)
        body = Solid(g.boolean("subtraction", base, body.name, cu), F)
    Vh = sum(rv.hole_volume(h) for h in hs)
    info = {"poly": poly, "tori": tori, "holes": hs, "axis": a, "p0": p0,
            "V_analytic": rv.profile_volume(loop) - Vh,                     # true STEP solid
            "V_model": (rv.polygon_volume(poly) if not tori else float("nan")) - Vh}  # chorded fillets
    return body, info


# ------------------------------------------------------------------ elbows
# Block constants (part frame, mm), from the STEP planes:
B = 35.0            # cube half size: planes x=+-35, y=+-35, z=+-35 (lugs)
ZW = 27.5           # main body half thickness in z (planes z=+-27.5)
X_PLATE = -30.0     # x-plate (window/flange side, x in [-35,-30]) inner face: plane x=-30
Y_PLATE = 30.0      # y-plate (window/flange side, y in [30,35]) inner face: plane y=30
CORNER_SUM = 85.0   # corner chamfers  -x +- y +- z = 85  (planes n=(-1,+-1,+-1)/sqrt3, d=49.07477=85/sqrt3)
CH15_X, CH15_Z = 35.0, 28.0   # 15 deg lug chamfers pass through (x=35, |z|=28): n=(-sin15,0,-+cos15)
CH15 = math.radians(15.0)


def elbow(g, faces, base, variant):
    """variant 'Elbow1' (spigot to x=78.2) or 'ExitElbow' (stepped spigot to x=62.55)."""
    # ---- block: 70^3 cube minus lug notches, corner chamfers, 15 deg chamfers (one multiUnion cutter)
    cube = g.box(f"{base}_cube", 2 * B, 2 * B, 2 * B)
    body = Solid(cube, T4())
    big = 40.0
    cuts = []
    # notches: x > -30, y < 30, |z| > 27.5   (the main body is 55 mm thick; plates keep 70)
    nx0, nx1 = X_PLATE, B + 5; ny0, ny1 = -B - 5, Y_PLATE; nz0, nz1 = ZW, B + 5
    nb = g.box(f"{base}_notch", nx1 - nx0, ny1 - ny0, nz1 - nz0)
    for s in (+1, -1):
        cuts.append((nb, ((nx0 + nx1) / 2, (ny0 + ny1) / 2, s * (nz0 + nz1) / 2), None))
    # corner chamfers at the four x=-35 corners: half-space n.p > 85/sqrt3, n = (-1, sy, sz)/sqrt3
    T = 30.0
    cb = g.box(f"{base}_cornercut", 2 * big, 2 * big, T)
    for sy in (+1, -1):
        for sz in (+1, -1):
            n = np.array([-1.0, sy, sz]) / math.sqrt(3)
            d = CORNER_SUM / math.sqrt(3)
            c = n * (d + T / 2)                       # box centre beyond the plane, face on the plane
            cuts.append((cb, tuple(c), rot_z_to(n)))
    # 15 deg chamfers on the y-plate lugs: half-space n.p > d with n = (-sin15, 0, +-cos15)... outward
    # normal of the face is (sin15, 0, +-cos15) (pointing to +x and away from the body in z)
    lb = g.box(f"{base}_lugcut", 2 * big, 2 * big, T)
    for sz in (+1, -1):
        n = np.array([math.sin(CH15), 0.0, sz * math.cos(CH15)])
        d = float(np.dot(n, [CH15_X, 0.0, sz * CH15_Z]))
        c = n * (d + T / 2)
        cuts.append((lb, tuple(c), rot_z_to(n)))
    # applied as a CHAIN of subtractions, not one multiUnion: the same solid, but with the multiUnion
    # Geant4's polyhedron builder (vis only) returns nullptr; with the chain it meshes (at 24 seg/circle)
    for k, (sol, pos, R) in enumerate(cuts):
        body = Solid(g.boolean("subtraction", f"{base}_blockcut", body.name, sol, pos, R), body.F)

    # ---- +x outer revolve (neck, bolted flange, spigot), axis +x, z_solid = x_part
    # neck R26.5 -> concave fillet r1 (STEP torus R27.5 r1 centred at x=51) -> flange back face x=52
    if FILLETS == "chords":
        neck = [(26.5, 51.0)] + rv.arc_points((26.5, 51.0), (27.5, 51.0), 1.0, -math.pi / 2) + [(27.5, 52.0)]
    else:
        neck = [(26.5, 52.0)]
    if variant == "Elbow1":
        x_end = 78.2
        prof = [(0, 34.0), (26.5, 34.0)] + neck + [(40.0, 52.0), (40.0, 56.0), (27.5, 56.0), (27.5, x_end), (0, x_end)]
    else:
        x_end = 62.55
        prof = [(0, 34.0), (26.5, 34.0)] + neck + [(40.0, 52.0), (40.0, 56.0), (27.5, 56.0), (27.5, 57.5),
                (26.5, 57.5), (26.5, x_end), (0, x_end)]
    Fx = T4(rot_z_to([1, 0, 0]), (0, 0, 0))
    px = g.generic_polycone(f"{base}_xOuter", prof)
    pos, R = place_in(body, Fx)
    body = Solid(g.boolean("union", f"{base}_u1", body.name, px, pos, R), body.F)
    # ---- -y outer spigot (socket for Tube2 / exit tube), axis -y
    Fy = T4(rot_z_to([0, 1, 0]), (0, 0, 0))   # z_solid = y_part
    py = g.generic_polycone(f"{base}_ySpigot", [(0, -43.0), (27.5, -43.0), (27.5, -34.0), (0, -34.0)])
    pos, R = place_in(body, Fy)
    body = Solid(g.boolean("union", f"{base}_u2", body.name, py, pos, R), body.F)

    # ---- inner cutters (one multiUnion): x bore + window seat, y bore + window seat + socket,
    #      concave fillet torus behind the bolted flange, all STEP holes
    nodes = []
    xin = [(0, -B - EPS), (27.5, -B - EPS), (27.5, -33.5), (26.0, -33.5), (26.0, -27.0), (25.0, -27.0),
           (25.0, x_end + EPS), (0, x_end + EPS)]
    xc = g.generic_polycone(f"{base}_xBore", xin)
    nodes.append((xc,) + tuple(place_in(body, Fx)))
    # y: window seat at +y, bore R25 down to the socket bottom y=-33, socket R26.5 to y=-42.8,
    # 45 deg chamfer R26.5 -> R26.7 at y=-43 (continued by EPS)
    yin = [(0, -43.0 - EPS), (26.7 + EPS, -43.0 - EPS), (26.5, -42.8), (26.5, -33.0), (25.0, -33.0),
           (25.0, 27.0), (26.0, 27.0), (26.0, 33.5), (27.5, 33.5), (27.5, B + EPS), (0, B + EPS)]
    yc = g.generic_polycone(f"{base}_yBore", yin)
    nodes.append((yc,) + tuple(place_in(body, Fy)))
    if FILLETS != "chords":
        # concave fillet r1 between the neck (R26.5) and the flange back face (x=52): torus R27.5 r1 at x=51
        tor = g.torus(f"{base}_neckFillet", 27.5, 1.0)
        nodes.append((tor,) + tuple(place_in(body, T4(rot_z_to([1, 0, 0]), (51.0, 0, 0)))))
    hs = rv.holes(faces)
    for h in hs:
        hn, HF = hole_cutter(g, h, f"{base}_hole")
        nodes.append((hn,) + tuple(place_in(body, HF)))
    cu = g.multiunion(f"{base}_cutters", nodes)
    body = Solid(g.boolean("subtraction", base, body.name, cu), body.F)
    return body, {"holes": hs}
