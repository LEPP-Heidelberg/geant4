#!/usr/bin/env python3
"""STEP -> exact-CSG GDML for the UCN extraction conduit (no tessellated solids).

    python3 build_extraction_gdml.py [path/to/Hepworth_Extraction_Box_Converter.STEP] [outdir]

Writes (default outdir = ucn/):
  extraction.gdml          all 13 instances in the '250-06-00-000-UCN extraction' sub-assembly frame
                           (axis aligned; the CAD tilt of the sub-assembly is ignored, as agreed)
  extraction_tilted.gdml   same, with the sub-assembly's top-level placement (tilt) applied
  extraction_materials.yaml, extraction_instances.md

Everything is read from the STEP (lengths converted to mm per representation context): instance
transforms, turned-part profiles/fillets/holes, elbow holes. Only the elbow block layout is hand-built
(parts.elbow). One logical volume per instance; names come from the part identity, never its position.
"""
import os, sys, re
import numpy as np
from step_reader import Step
from g4csg import G, write_gdml
import parts

HERE = os.path.dirname(os.path.abspath(__file__))
UCN_DIR = os.path.join(HERE, "..", "..")   # the ucn/ example directory (where the sim reads the GDML)
STEP_DEFAULT = os.path.join(UCN_DIR, "Hepworth_Extraction_Box_Converter.STEP")

# STEP part-name pattern -> (generator, LV base name).  Instances of a part get _1, _2, ... in STEP order.
CONFIG = [
    ("250-06-00-002-1-Coude-fenetre_",        ("elbow:Elbow1",    "Elbow1_250-06-00-002-1")),
    ("250-06-00-002-2-Tube2",                 ("revolved",        "Tube2_250-06-00-002-2")),
    ("250-06-00-002-3-Coude-fenetre sortie",  ("elbow:ExitElbow", "ExitElbow_250-06-00-002-3")),
    ("250-06-00-003-Tube sortie",             ("revolved",        "ExitTube_250-06-00-003")),
    ("250-06-00-004-fenetre germanium_",      ("revolved",        "GeWindow_250-06-00-004")),
    ("250-06-00-005-fenetre germanium percee",("revolved",        "PerforatedWindow_250-06-00-005")),
    ("250-06-00-006-Bride pleine",            ("revolved",        "BlindFlange_250-06-00-006")),
    ("250-06-00-007-Bride perc",              ("revolved",        "DrilledFlange_250-06-00-007")),
    ("250-06-00-015-Chambre d",               ("revolved",        "EntranceChamber_250-06-00-015")),
]
# OCC volumes from the task description (mm^3), validation targets
TARGET_VOLUME = {
    "Elbow1_250-06-00-002-1": 104197, "Tube2_250-06-00-002-2": 56782, "ExitElbow_250-06-00-002-3": 96888,
    "ExitTube_250-06-00-003": 165497, "GeWindow_250-06-00-004": 6365, "PerforatedWindow_250-06-00-005": 6354,
    "BlindFlange_250-06-00-006": 25162, "DrilledFlange_250-06-00-007": 24912,
    "EntranceChamber_250-06-00-015": 21027,
}

SUBASSEMBLY = "250-06-00-000-UCN extraction"


def materials_xml(lvnames):
    """one placeholder material per LV (clearly named; reassigned in Geant4), plus vacuum for the mother"""
    s = [' <materials>',
         '  <element name="PH_Al" formula="Al" Z="13"><atom value="26.98"/></element>',
         '  <element name="PH_H" formula="H" Z="1"><atom value="1.008"/></element>',
         '  <material name="Extraction_Vacuum" state="gas"><D value="1e-25" unit="g/cm3"/><fraction n="1" ref="PH_H"/></material>']
    for lv in lvnames:
        s.append(f'  <material name="PLACEHOLDER_{lv}" state="solid"><D value="2.7" unit="g/cm3"/><fraction n="1" ref="PH_Al"/></material>')
    s.append(' </materials>')
    return "\n".join(s)


def load(step_path):
    st = Step(step_path)
    roots, ch, reps = st.assembly()
    # locate the sub-assembly and collect leaf instances in its frame (STEP order)
    def find(pd, T):
        for c, n, Tc in ch.get(pd, []):
            if SUBASSEMBLY in st.pd_name(c): return c, T @ Tc
            r = find(c, T @ Tc)
            if r: return r
    sa, Tsa = find(roots[0], np.eye(4))
    insts = []
    def walk(pd, T):
        for c, n, Tc in ch.get(pd, []):
            if c in ch: walk(c, T @ Tc)
            else: insts.append((st.pd_name(c), c, T @ Tc))
    walk(sa, np.eye(4))
    return st, reps, Tsa, insts


def clean_T(T):
    """rotations inside the sub-assembly are exact multiples of 90 deg or 15 deg: remove the
    ~1e-14 round-off of the inch->mm transforms (entries snapped only if within 1e-9)"""
    M = T.copy()
    for v in (0.0, 1.0, -1.0, 0.5, -0.5, np.sqrt(3) / 2, -np.sqrt(3) / 2,
              np.sin(np.radians(15)), -np.sin(np.radians(15)), np.cos(np.radians(15)), -np.cos(np.radians(15))):
        M[:3, :3][np.abs(M[:3, :3] - v) < 1e-9] = v
    M[:3, 3] = np.round(M[:3, 3], 9)
    return M


def build(step_path, outdir):
    st, reps, Tsa, insts = load(step_path)
    g = G()
    solids = {}      # STEP part name -> (Solid, info, lvbase, generator)
    counts = {}
    lvs, placements, table = [], [], []
    for nm, pd, T in insts:
        cfg = next((v for k, v in CONFIG if k in nm), None)
        if cfg is None: raise SystemExit(f"no generator configured for STEP part {nm!r}")
        gen, lvbase = cfg
        if nm not in solids:
            faces, sc = st.faces_of_brep(st.brep_reps(reps[pd])[0])
            prefix = lvbase.split("_")[0]
            if gen == "revolved":
                sol, info = parts.revolved(g, faces, prefix)
            else:
                sol, info = parts.elbow(g, faces, prefix, gen.split(":")[1])
            solids[nm] = (sol, info, lvbase, gen, len(faces))
        sol, info, lvbase, gen, nf = solids[nm]
        n_inst = sum(1 for x in insts if x[0] == nm)
        counts[nm] = counts.get(nm, 0) + 1
        lv = lvbase if n_inst == 1 else f"{lvbase}_{counts[nm]}"
        lvs.append((lv, sol.name, f"PLACEHOLDER_{lv}"))
        Tc = clean_T(T)
        placements.append((f"{lv}_pv", lv, Tc @ sol.F))
        table.append((lv, nm, Tc, gen, nf, info))
    mats = materials_xml([l[0] for l in lvs])
    half = (450.0, 350.0, 650.0)   # mother box half sizes: parts span x -41..341, y -30..200, z -532..41
    write_gdml(os.path.join(outdir, "extraction.gdml"), g, mats, lvs, "Extraction_World", half,
               "Extraction_Vacuum", placements)
    Tsa_c = Tsa.copy()
    write_gdml(os.path.join(outdir, "extraction_tilted.gdml"), g, mats, lvs, "ExtractionTilted_World", (800, 800, 800),
               "Extraction_Vacuum", [(p, l, Tsa_c @ M) for p, l, M in placements])
    # instance table / materials
    with open(os.path.join(outdir, "extraction_instances.md"), "w") as fo:
        fo.write("# Extraction conduit: instances (sub-assembly frame, mm)\n\n"
                 "Generated by `extraction/build_extraction_gdml.py`. LV names come from the part identity "
                 "and an instance index in STEP order; the table says where each index sits *now*.\n\n"
                 "| LV / PV (`<LV>_pv`) | STEP part | position (x, y, z) | part axes in sub-assembly frame (x', y', z') | generator | STEP faces |\n|---|---|---|---|---|---|\n")
        for lv, nm, T, gen, nf, info in table:
            t = T[:3, 3]
            ax = ", ".join("(" + " ".join(f"{v:g}" for v in np.round(T[:3, k], 6)) + ")" for k in range(3))
            fo.write(f"| `{lv}` | {nm.split('.STEP')[0]} | ({t[0]:g}, {t[1]:g}, {t[2]:g}) | {ax} | {gen} | {nf} |\n")
    with open(os.path.join(outdir, "extraction_materials.yaml"), "w") as fo:
        fo.write("# One placeholder material per logical volume. Real materials and their UCN\n"
                 "# G4UCNMaterialPropertiesTable are assigned in ExUCNDetectorConstruction (fExtractionMaterials).\n"
                 "mother: {lv: Extraction_World, material: Extraction_Vacuum}\n"
                 "volumes:\n")
        for lv, nm, T, gen, nf, info in table:
            fo.write(f"  {lv}: {{gdml_material: PLACEHOLDER_{lv}, real_material: TBD, ucn_mpt: TBD}}\n")
    print(f"wrote extraction.gdml / extraction_tilted.gdml ({len(g.solids)} solids, {len(lvs)} LVs)")
    for lv, nm, T, gen, nf, info in table:
        va = info.get("V_analytic"); vm = info.get("V_model")
        tv = TARGET_VOLUME.get(re.sub(r"_\d+$", "", lv))
        extra = (f"  V(STEP profile) = {va:10.3f} (OCC {tv}, {va - tv:+.3f});  V(GDML, chorded fillets) = {vm:10.3f} ({vm - va:+.4f})"
                 if va else "")
        print(f"  {lv:34s} holes={len(info['holes']):2d}{extra}")
    return table


if __name__ == "__main__":
    step = sys.argv[1] if len(sys.argv) > 1 else STEP_DEFAULT
    out = sys.argv[2] if len(sys.argv) > 2 else UCN_DIR
    build(step, out)
