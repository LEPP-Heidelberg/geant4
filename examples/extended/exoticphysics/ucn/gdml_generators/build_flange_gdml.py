#!/usr/bin/env python3
"""
GDML generator for the "Bride Pression Tube Quartz-Converter"
pressure flange (STEP: "Bride Pression Tube Quartz-Converter_Skyler_final_radius_enlarged_2021-07 (1)_Defaut.STEP").

Replaces the build_flange_gdml.py / flange_polycone.gdml that came in ucn_gdml_package.zip,
which had three defects (see GDML_ENCLOSURE_INTEGRATION.md):
  * the conical bore lip (between Cone A and Cone B) was missing for z in [-1.10, +1.40], and the
    groove between Cone B and R40.41 was filled with material instead -- i.e. the UCN-facing lip
    was inverted there (~+7% volume);
  * bolt holes were placed in the x-z plane (STEP frame) while the body's bore axis is z, so they
    ran sideways and mostly missed the part;
  * 17 bolt holes at 360/17 deg; the STEP has 16 at 22.5 deg (matching the 16 tapped holes on the
    enclosure's back face).

Every number below is taken from the analytic surfaces in the STEP file (mm; exact values in the code):
  CYLINDRICAL_SURFACE R35.7700  (bore below the lip fillets)
  CONICAL_SURFACE     Cone A: r = 35.7700 at y = -2.1026, 20 deg, opening toward +y  (lip inner wall)
  CONICAL_SURFACE     Cone B: r = 38.4099 at y = +1.3974, 20 deg, opening toward +y  (lip outer wall,
                                                                   where the quartz converter tube seats)
  CYLINDRICAL_SURFACE R40.4099, R47.5000
  PLANE y = -1.1026 (shoulder), y = +1.3974 (groove bottom), y = +2.8974 (face against enclosure)
  TOROIDAL_SURFACE T1 R36.7700 r1.00 @ y=-2.2789  (bore cylinder -> Cone A)
  TOROIDAL_SURFACE T2 R36.3500 r0.58 @ y=-2.4230  (lip nose; lowest point y=-3.003)
  TOROIDAL_SURFACE T3 R36.0859 r0.98 @ y=-2.1226  (nose -> Cone B)
  16 x bolt hole R1.70 through y=-1.1026..+2.8974 at PCD R44, 22.5 deg pitch starting on +x,
     45 deg countersink R3.15 opening on the shoulder face y=-1.1026.

Frame of the GDML: the STEP part frame rotated so the bore axis (STEP +y) becomes GDML +z:
  GDML (x, y, z) = STEP (x, -z, y).
Placed in the enclosure part frame (make_gdml.py) with identity rotation at (0, 0, -60.8973798987) mm,
from Hepworth_UCNbox_flange_window.STEP (assembly is in inches): the flange's +z face (z=+2.8974)
then lies exactly on the enclosure's back-boss face (z=-58), coaxial with the bore.

The whole cross-section, including all three fillets, is one closed (r,z) contour written as a
<genericPolycone> (G4GenericPolycone). Fillet arcs are approximated by inscribed chords with a
maximum sagitta of SAGITTA mm.

Usage:  python3 build_flange_gdml.py            -> flange_polycone.gdml
"""
import math

SAGITTA = 1e-3          # mm, max chord-to-arc deviation for the fillets
EPS = 0.1               # mm, how far hole cutters are pushed past faces (avoid coplanar faces)
T20 = math.tan(math.radians(20.0))
S20, C20 = math.sin(math.radians(20.0)), math.cos(math.radians(20.0))

R_BORE = 35.7700
R_GROOVE = 40.4099255857
R_OUT = 47.5000
Z_SHOULDER = -1.1026201013
Z_GROOVE = 1.3973798987
Z_FACE = 2.8973798987
rA = lambda z: 35.7700 + (z + 2.1026201013) * T20      # Cone A (lip inner wall)
rB = lambda z: 38.4099255857 + (z - Z_GROOVE) * T20    # Cone B (lip outer wall / converter seat)
zB = lambda r: Z_GROOVE + (r - 38.4099255857) / T20    # inverse of rB

T1 = (36.7700, -2.2789470820, 1.00)    # (r_centre, z_centre, radius)
T2 = (36.3500, -2.4229998998, 0.58)
T3 = (36.0858561440, -2.1226201013, 0.98)

N_BOLTS, BOLT_PCD, BOLT_R, CS_R = 16, 44.0, 1.70, 3.15

FLANGE_OFFSET_IN_ENCLOSURE_FRAME = (0.0, 0.0, -60.8973798987)  # (1.29062856715-3.68816320883) in * 25.4   # documented here; applied in C++


def arc(c, a0, a1):
    """Points on circle c=(rc,zc,R) from angle a0 to a1 (deg, inclusive), chords <= SAGITTA."""
    rc, zc, R = c
    dmax = 2 * math.degrees(math.acos(1 - SAGITTA / R))
    n = max(1, math.ceil(abs(a1 - a0) / dmax))
    return [(rc + R * math.cos(math.radians(a0 + (a1 - a0) * i / n)),
             zc + R * math.sin(math.radians(a0 + (a1 - a0) * i / n))) for i in range(n + 1)]


def profile():
    """Closed (r, z) contour of the flange cross-section, counter-clockwise in the (r, z) plane."""
    # T3 <-> T2 tangency direction (internally tangent circles)
    d = (T2[0] - T3[0], T2[1] - T3[1]); L = math.hypot(*d)
    a_t23 = math.degrees(math.atan2(d[1] / L, d[0] / L))           # ~ -48.7 deg
    pts = []
    # nose: T2 from the T3 tangency, round the bottom (z=-3.003), up to the bore cylinder (180 deg)
    pts += arc(T2, a_t23, -180.0)
    # bore cylinder R35.77 up to T1 (z=-2.2789), T1 to its tangency with Cone A (180 -> 160 deg)
    pts += arc(T1, 180.0, 160.0)
    # Cone A up to the face against the enclosure
    pts += [(rA(Z_FACE), Z_FACE), (R_OUT, Z_FACE), (R_OUT, Z_SHOULDER),
            (R_GROOVE, Z_SHOULDER), (R_GROOVE, Z_GROOVE), (rB(Z_GROOVE), Z_GROOVE)]
    # Cone B down to T3 (tangent point at T3 angle -20 deg), then T3 to the T2 tangency
    pts += arc(T3, -20.0, a_t23)[:-1]   # last point == first point of the T2 arc
    # sanity: contour joins up and is tangent-continuous where expected
    assert abs(pts[0][0] - (T3[0] + T3[2] * math.cos(math.radians(a_t23)))) < 1e-3
    assert abs(rA(T1[1] + T1[2] * S20) - (T1[0] - T1[2] * C20)) < 2e-4, "T1 not tangent to Cone A"
    assert abs(rB(T3[1] - T3[2] * S20) - (T3[0] + T3[2] * C20)) < 2e-4, "T3 not tangent to Cone B"
    assert abs(T2[0] - T2[2] - R_BORE) < 1e-4 and abs(T1[0] - T1[2] - R_BORE) < 1e-4
    # drop consecutive duplicates
    out = [pts[0]]
    for p in pts[1:]:
        if math.hypot(p[0] - out[-1][0], p[1] - out[-1][1]) > 1e-9: out.append(p)
    # Orientation and start vertex matter for G4GenericPolycone::Create():
    #  - a negative (r,z) area makes Geant4 reverse the list, so emit it counter-clockwise;
    #  - G4ReduciblePolygon::CrossesItself(1e-100) also tests the FIRST segment against the
    #    CLOSING segment, although they share the start vertex. At a smooth fillet tangency
    #    (two short, nearly collinear chords) round-off decides whether s1 comes out as 0 or as a
    #    tiny positive number, i.e. "R/Z segments cross !" depending on how Geant4 was compiled
    #    (seen with the LEPP 11.3.2 container, not with the plain 11.3.2 one). Starting at the
    #    square corner (R_OUT, Z_FACE), with an exactly vertical and an exactly horizontal
    #    neighbour, makes that test evaluate to exactly 0 on any build.
    area = sum(r0 * z1 - r1 * z0 for (r0, z0), (r1, z1) in zip(out, out[1:] + out[:1]))
    if area < 0: out.reverse()
    k = out.index((R_OUT, Z_FACE))
    out = out[k:] + out[:k]
    assert out[1] == (rA(Z_FACE), Z_FACE) and out[-1] == (R_OUT, Z_SHOULDER), (out[1], out[-1])
    return out


def revolved_volume(pts):
    """Pappus: V = 2*pi * sum over polygon of (signed area * centroid r)."""
    A = Cr = 0.0
    for (r0, z0), (r1, z1) in zip(pts, pts[1:] + pts[:1]):
        cr = r0 * z1 - r1 * z0
        A += cr; Cr += (r0 + r1) * cr
    return abs(2 * math.pi * Cr / 6.0)


def hole_volume():
    through = math.pi * BOLT_R**2 * (Z_FACE - Z_SHOULDER)
    h = CS_R - BOLT_R                                      # 45 deg countersink depth
    cs = math.pi * h / 3 * (CS_R**2 + CS_R * BOLT_R + BOLT_R**2) - math.pi * BOLT_R**2 * h
    return N_BOLTS * (through + cs)


def write(fname="flange_polycone.gdml"):
    pts = profile()
    v_body = revolved_volume(pts)
    v = v_body - hole_volume()
    ref = 9487.32   # OCC B-rep volume quoted in INTEGRATION_HANDOFF.md
    # bolt cutter: through tube + countersink cone, both pushed EPS past the faces
    z_lo, z_hi = Z_SHOULDER - EPS, Z_FACE + EPS
    cs_top = Z_SHOULDER + (CS_R - BOLT_R)                  # countersink ends (r=1.70) here
    r_cs_lo = CS_R + EPS                                   # 45 deg: r grows 1:1 with depth
    s = []
    s.append(f'''<?xml version="1.0" encoding="UTF-8"?>
<!-- Generated by build_flange_gdml.py; edit that, not this file.
     Bride Pression Tube Quartz-Converter (pressure flange), exact STEP cross-section as one
     G4GenericPolycone ({len(pts)} rz points, fillet chords <= {SAGITTA} mm) minus 16 countersunk bolt holes.
     Frame: bore axis = +z; z=+{Z_FACE} is the face against the enclosure back boss.
     Place in the enclosure part frame at (0,0,{FLANGE_OFFSET_IN_ENCLOSURE_FRAME[2]}) mm, no rotation.
     Volume (analytic): {v:.2f} mm^3   (OCC B-rep reference {ref} mm^3, {100*(v-ref)/ref:+.3f}%)
-->
<gdml xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance"
      xsi:noNamespaceSchemaLocation="http://cern.ch/2001/Schemas/GDML/gdml.xsd">
<define/>
<materials>
  <!-- placeholder; overridden with SetMaterial() in ExUCNDetectorConstruction -->
  <element name="Flange_Fe" formula="Fe" Z="26"><atom value="55.845"/></element>
  <element name="Flange_Cr" formula="Cr" Z="24"><atom value="51.996"/></element>
  <element name="Flange_Ni" formula="Ni" Z="28"><atom value="58.693"/></element>
  <material name="FlangeSteel_GDML" state="solid">
    <D value="8.0" unit="g/cm3"/>
    <fraction n="0.71" ref="Flange_Fe"/><fraction n="0.17" ref="Flange_Cr"/><fraction n="0.12" ref="Flange_Ni"/>
  </material>
</materials>
<solids>
  <genericPolycone name="flange_body" startphi="0" deltaphi="360" aunit="deg" lunit="mm">''')
    for r, z in pts:
        s.append(f'    <rzpoint r="{r:.10f}" z="{z:.10f}"/>')
    s.append('  </genericPolycone>')
    # Bolt cutter = ONE G4Polycone (countersink cone + through bore), not a union of a tube and a
    # cone: G4MultiUnion::CreatePolyhedron cannot mesh boolean nodes ("No G4Polyhedron for
    # displaced solid"), which left the flange undrawable and crashed the Qt viewer.
    s.append(f'''  <polycone name="bolt_cutter" startphi="0" deltaphi="360" aunit="deg" lunit="mm">
    <zplane z="{z_lo:.10f}" rmin="0" rmax="{r_cs_lo:.6f}"/>
    <zplane z="{cs_top:.10f}" rmin="0" rmax="{BOLT_R}"/>
    <zplane z="{z_hi:.10f}" rmin="0" rmax="{BOLT_R}"/>
  </polycone>''')
    s.append('  <multiUnion name="bolt_holes">')
    for i in range(N_BOLTS):
        a = math.radians(360.0 / N_BOLTS * i)
        s.append(f'    <multiUnionNode name="bolt_n{i:02d}"><solid ref="bolt_cutter"/>'
                 f'<position name="bolt_n{i:02d}_p" x="{BOLT_PCD*math.cos(a):.6f}" y="{BOLT_PCD*math.sin(a):.6f}" z="0" unit="mm"/></multiUnionNode>')
    s.append('  </multiUnion>')
    s.append('''  <subtraction name="flange_solid"><first ref="flange_body"/><second ref="bolt_holes"/></subtraction>
</solids>
<structure>
  <volume name="Flange"><materialref ref="FlangeSteel_GDML"/><solidref ref="flange_solid"/></volume>
</structure>
<setup name="Default" version="1.0"><world ref="Flange"/></setup>
</gdml>
''')
    open(fname, "w").write("\n".join(s))
    print(f"wrote {fname}: {len(pts)} rz points; body {v_body:.2f} - holes {hole_volume():.2f} "
          f"= {v:.2f} mm^3 (ref {ref}, {100*(v-ref)/ref:+.3f}%)")
    zs = [p[1] for p in pts]; rs = [p[0] for p in pts]
    print(f"  z {min(zs):.4f} .. {max(zs):.4f}   r {min(rs):.4f} .. {max(rs):.4f}")


if __name__ == "__main__":
    write()
