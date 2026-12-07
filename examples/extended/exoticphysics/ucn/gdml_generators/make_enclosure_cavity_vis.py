#!/usr/bin/env python3
"""
Generate a fast-to-draw, vis-only stand-in for the converter
end-unit enclosure's INNER cavity -- the surface UCN actually bounce off
(bore cone + pocket box + the 56 mm vertical bore). The real `Enclosure`
solid from make_gdml.py has ~30-40 nested boolean operations (including a
65-piece multiUnion for small bolt/tap holes) and is NOT practical for
Geant4's visualizer to mesh -- GetPolyhedron() on it did not finish within
120 s in testing (confirmed in isolation, outside the vis manager too).
None of that outer detail (wall thickness, bolt holes) matters for UCN
physics or for a human sanity-checking the placement in the viewer, so this
script builds just the hollow region neutrons occupy.

IMPORTANT: this intentionally DROPS the 8 small R10 corner-blend pieces
(corner tubes/spheres) that make_gdml.py's enclosure() unions into the
cavity. Bisection testing showed GetPolyhedron() stays fast (<1 ms) for the
bore cone + 3 pocket boxes + 56 mm bore (4 boolean ops total), but starts
throwing "BooleanProcessor: corrupted input polyhedron" / "too many edges"
and then hanging once a second rounded corner piece is unioned in -- this is
a Geant4 HepPolyhedronProcessor robustness limitation with this kind of
tangent corner-blend geometry, not something fixable from the GDML side. The
rounded corners are a few-mm cosmetic detail, irrelevant for confirming
position/orientation in the viewer.

This is NOT used for physics/tracking -- only as a visualization aid. The
real `Enclosure` logical volume (GuideMaterial4, full CAD fidelity) remains
the one used for navigation; see ExUCNDetectorConstruction.cc.

Reuses the G/Chain helpers and copies the cone/pocket-box/bore56 numbers
verbatim from make_gdml.py's enclosure() so they can't drift from the source
of truth. If that block changes there, mirror the change here (minus the
corner-blend pieces).
"""
from make_gdml import G, Chain, ROT_Y_AXIS, TAN4, R_BORE56, write

def enclosure_cavity_vis(g):
    # --- copied from make_gdml.py enclosure(), corner blends omitted ---
    # (Changed 2026-11-17: make_gdml.py pads these cutters past the part's faces
    # (z0=-59.5, z1=50.5, zf=50) so they cut cleanly. Used here as a placed
    # volume, that padding made the proxy overlap the Be window (z 49..50, ~90%
    # of its volume) and the new pressure flange's bore lip (z<-58). Trimmed to
    # the real cavity: back-boss face z=-58 .. window back face z=49.)
    z0, z1 = -58.0, 49.0
    r = lambda z: 46.5 + (z-49)*TAN4
    cb = g.cone("bore_cone", r(z0), r(z1), z1-z0)
    cav = Chain(g, cb, (0, 0, (z0+z1)/2))
    zf = 49.0
    def cbox(base, x0, x1, y0, y1, za, zb):
        cav.union(g.box(base, x1-x0, y1-y0, zb-za), ((x0+x1)/2, (y0+y1)/2, (za+zb)/2), base="u_cav")
    cbox("pk_a", -46, 46, 10, 80, -39, zf)
    cbox("pk_b", -36, 36, 0, 90, -39, zf)
    cbox("pk_c", -36, 36, 10, 80, -49, -39)
    # --- end verbatim copy (omitted: 4x R10 corner tube+sphere, 2x R10 rail tubes) ---

    # 56 mm vertical bore (same tube/position/rotation enclosure() uses to
    # SUBTRACT it from the body -- here we UNION it into the cavity, since
    # this solid represents the hollow space, not the body).
    # (Fixed 2026-11-17: this previously used ROT_X_AXIS, which laid the bore
    # along x instead of y, and the old 28.0 radius.)
    # Trimmed 2026-11-17 to y = 85..106 (was 85..115): stops at the port's top
    # (part y=106, where DownwardTube starts) instead of running 9 mm into it.
    bore = g.tube("bore56", R_BORE56, 106 - 85)
    cav.union(bore, (0, (85 + 106) / 2, 0), ROT_Y_AXIS, base="u_cav_bore56")

    return cav.s, cav.a

if __name__ == "__main__":
    g = G()
    cs, ca = enclosure_cavity_vis(g)
    write("enclosure_cavity_visonly.gdml", g,
          [("EnclosureCavityVisOnly", cs, "Vacuum", ca, "EnclosureCavityVisOnly_pv")], 300)
    print("done")
