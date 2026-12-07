#!/usr/bin/env python3
"""
Generate helium.gdml: the liquid-helium fill of the converter tube and the converter end unit
(flange bore + UCN-box cavity), as CSG (no tessellated solids). Run in ucn/.

Two volumes (named ...Shape: ExUCNDetectorConstruction only takes their solids and placements and
builds its own HeliumConverter / HeliumEndUnit volumes, because a re-read after
/run/reinitializeGeometry would otherwise return the first read's, already level-clipped, volumes),
both in the enclosure PART FRAME (z = beam axis, y = up, origin = axis of the conical
bore; placed in the world at enclosurePartOrigin like the enclosure, window and flange):

  HeliumConverter  G4Tubs r = converter inner radius, from the converter's closed end (inner face of
                   Converterplug1, world z -3050) up to the split plane SPLIT_LOCAL_Z (flange-local),
                   0.5 mm before the flange's lip nose. A plain tube: ~92 % of the neutron path is here.
  HeliumEndUnit    union of
                   (a) a G4GenericPolycone (flange frame) filling the converter tube from the split plane
                       to the converter end, around the flange's lip nose (which reaches 1.08 mm into
                       the tube), and the flange bore up to the back-boss face (z = -58), extended
                       0.5 mm into the cavity so the union has no coplanar seam. Its flange-facing
                       outline uses the flange's own rz points (flange_polycone.gdml, read here), so the
                       surfaces coincide exactly;
                   (b) the enclosure's cavity cutter (make_gdml.cavity: bore cone + R10-rounded pocket,
                       the very same primitives and numbers the enclosure is cut with), intersected with
                       a box z -58 .. 49 (back-boss face .. window face).
                   NOT clipped at the helium level: ExUCNDetectorConstruction intersects it with a box
                   whose top is the fill level (/det/heliumBelowRoof, default 36 mm below the cavity's
                   flat roof at part y = 90), so the level can be changed from a macro.

Converter geometry (must match ExUCNDetectorConstruction; it checks and aborts otherwise):
  --conv-radius 37.2   inner radius of the converter tube [mm]
  --conv-end -50       world z of the tube's open end (seated on the flange)
  --conv-length 3000   tube length [mm] (closed end at conv-end - length)
"""
import argparse
import math
import re

import make_gdml as mg

FLANGE_GDML = "flange_polycone.gdml"
FLANGE_OFFSET_Z = -60.8973798987      # flange origin in the part frame (ExUCNDetectorConstruction)
CONE_B_R0, CONE_B_Z0 = 38.4099255857, 1.3973798987   # flange Cone B (lip outer side), flange frame
TAN20 = math.tan(math.radians(20.0))
SPLIT_LOCAL_Z = -3.5                   # flange-local z of the HeliumConverter / HeliumEndUnit split
LIP_NOSE_Z = None                      # read from the flange outline
TOP_EXT_LOCAL_Z = 3.4                  # polycone top, 0.5 mm past the back-boss face (local 2.897)
BACK_FACE_Z, FRONT_FACE_Z = -58.0, 49.0  # part frame: back-boss face, window face


class G(mg.G):
    """make_gdml.G with prefixed names, so nothing clashes with the enclosure GDML's solid names."""
    def name(self, base):
        self.n += 1
        return f"He_{base}_{self.n}"


def flange_outline():
    s = open(FLANGE_GDML).read()
    body = s[s.index('<genericPolycone name="flange_body"'):]
    body = body[:body.index('</genericPolycone>')]
    return [(r, z) for r, z in re.findall(r'<rzpoint r="([-0-9.]+)" z="([-0-9.]+)"/>', body)]


def helium_polycone_points(conv_r):
    """(r, z) strings, flange frame, counter-clockwise, starting at a square corner (axis, split)."""
    pts = flange_outline()
    vals = [(float(r), float(z)) for r, z in pts]
    # flange outline: (47.5, top) -> (37.5899, top) -> inner bore down -> nose -> (37.0068, -2.4578)
    # -> Cone B up -> groove -> ... ; the helium-facing part is index 1 .. last point before Cone B rises
    i_top = 1
    assert abs(vals[0][0] - 47.5) < 1e-9 and abs(vals[1][1] - vals[0][1]) < 1e-12, "unexpected flange outline"
    i_coneb = next(i for i in range(2, len(vals)) if abs(vals[i][0] - CONE_B_R0) < 1e-9)  # (38.4099, 1.3974)
    inner = pts[i_top:i_coneb]          # (37.5899, 2.897) ... (37.0068, -2.4578)
    nose_z = min(z for _, z in vals[i_top:i_coneb])
    seat_z = CONE_B_Z0 + (conv_r - CONE_B_R0) / TAN20   # where Cone B meets the tube's inner radius
    r_last, z_last = vals[i_coneb - 1]
    assert r_last < conv_r < CONE_B_R0, "converter radius outside the straight part of Cone B"
    assert SPLIT_LOCAL_Z < nose_z, "split plane must be below the lip nose"
    f = lambda x: f"{x:.10f}"
    out = [(f(0), f(SPLIT_LOCAL_Z)), (f(conv_r), f(SPLIT_LOCAL_Z)), (f(conv_r), f(seat_z))]
    out += list(reversed(inner))        # down Cone B to (37.0068,-2.4578), round the nose, up the bore
    top_r = inner[0][0]                 # bore radius at the back-boss face
    out += [(top_r, f(TOP_EXT_LOCAL_Z)), (f(0), f(TOP_EXT_LOCAL_Z))]
    # orientation check (shoelace in (r, z)); G4GenericPolycone wants a simple polygon
    P = [(float(r), float(z)) for r, z in out]
    area = 0.5 * sum(P[k][0] * P[(k + 1) % len(P)][1] - P[(k + 1) % len(P)][0] * P[k][1] for k in range(len(P)))
    assert area > 0, "outline is not counter-clockwise"
    return out, nose_z, seat_z


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--conv-radius", type=float, default=37.2)
    ap.add_argument("--conv-end", type=float, default=-50.0)
    ap.add_argument("--conv-length", type=float, default=3000.0)
    ap.add_argument("-o", "--output", default="helium.gdml")
    a = ap.parse_args()

    g = G()
    rz, nose_z, seat_z = helium_polycone_points(a.conv_radius)
    # part origin z, exactly as ExUCNDetectorConstruction computes it (seat on the converter end)
    origin_z = a.conv_end - FLANGE_OFFSET_Z - seat_z

    # (b) cavity part: the enclosure's own cavity cutter, cut to the back-boss face .. window face
    cav = mg.cavity(g)                               # Chain, anchor (0, 0, -4.5)
    zc = 0.5 * (BACK_FACE_Z + FRONT_FACE_Z)
    clip = g.box("cavity_zclip", 200, 300, FRONT_FACE_Z - BACK_FACE_Z)
    cav.inter(clip, (0, 0, zc), base="cavity_clipped")
    # (a) converter-end / flange-bore polycone, placed at the flange origin
    pn = g.name("flange_zone")
    g.add(f'<genericPolycone name="{pn}" startphi="0" deltaphi="360" aunit="deg" lunit="mm">'
          + "".join(f'<rzpoint r="{r}" z="{z}"/>' for r, z in rz) + '</genericPolycone>')
    end_unit = g.boolean("union", "HeliumEndUnit_solid", cav.s, pn,
                         (0, 0, FLANGE_OFFSET_Z - cav.a[2]), fmt=".15g")
    # converter tube helium, part frame
    z_close = a.conv_end - a.conv_length - origin_z
    z_split = FLANGE_OFFSET_Z + SPLIT_LOCAL_Z
    tn = g.name("converter_tube")
    g.add(f'<tube name="{tn}" rmin="0" rmax="{a.conv_radius:.15g}" z="{z_split - z_close:.15g}" '
          f'startphi="0" deltaphi="360" aunit="deg" lunit="mm"/>')

    vols = [("HeliumEndUnitShape", end_unit, cav.a),
            ("HeliumConverterShape", tn, (0, 0, 0.5 * (z_close + z_split)))]
    out = ['<?xml version="1.0" encoding="UTF-8"?>',
           '<!-- Generated by make_helium_gdml.py; edit that, not this file.',
           f'     Liquid-helium fill, part frame. Converter r {a.conv_radius} mm, open end at world z {a.conv_end},'
           f' length {a.conv_length} mm',
           f'     -> part origin z {origin_z:.10f}, Cone B seat at flange-local z {seat_z:.10f},'
           f' lip nose {nose_z:.10f}, split {SPLIT_LOCAL_Z}.',
           '     HeliumEndUnit is NOT level-clipped: ExUCNDetectorConstruction intersects it with the fill level. -->',
           '<gdml xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance" '
           'xsi:noNamespaceSchemaLocation="http://service-spi.web.cern.ch/service-spi/app/releases/GDML/schema/gdml.xsd">',
           ' <define/>',
           ' <materials>',
           '  <element name="He_GDML_He" formula="He" Z="2"><atom value="4.0026"/></element>',
           '  <element name="He_GDML_H" formula="H" Z="1"><atom value="1.008"/></element>',
           '  <material name="He_GDML_LHe" state="liquid"><D value="0.145" unit="g/cm3"/>'
           '<fraction n="1" ref="He_GDML_He"/></material>',
           '  <material name="He_GDML_Vacuum" state="gas"><D value="1e-25" unit="g/cm3"/>'
           '<fraction n="1" ref="He_GDML_H"/></material>',
           ' </materials>',
           ' <solids>']
    out += ['  ' + s for s in g.solids]
    out.append('  <box name="He_world_box" x="8000" y="8000" z="8000" lunit="mm"/>')
    out.append(' </solids>\n <structure>')
    for lv, sol, _ in vols:
        out.append(f'  <volume name="{lv}"><materialref ref="He_GDML_LHe"/><solidref ref="{sol}"/></volume>')
    out.append('  <volume name="helium_World"><materialref ref="He_GDML_Vacuum"/><solidref ref="He_world_box"/>')
    for lv, _, pos in vols:
        out.append(f'   <physvol name="{lv}_pv"><volumeref ref="{lv}"/><position name="{lv}_pv_pos" '
                   f'x="{pos[0]:.15g}" y="{pos[1]:.15g}" z="{pos[2]:.15g}" unit="mm"/></physvol>')
    out.append('  </volume>\n </structure>\n <setup name="Default" version="1.0"><world ref="helium_World"/></setup>\n</gdml>\n')
    open(a.output, "w").write("\n".join(out))
    print(f"wrote {a.output}: part origin z {origin_z:.10f}, seat {seat_z:.10f}, nose {nose_z:.10f}, "
          f"converter helium part z {z_close:.6f} .. {z_split:.6f} (world {z_close + origin_z:.6f} .. "
          f"{z_split + origin_z:.6f}), {len(rz)} polycone points, {len(g.solids)} solids")


if __name__ == "__main__":
    main()
