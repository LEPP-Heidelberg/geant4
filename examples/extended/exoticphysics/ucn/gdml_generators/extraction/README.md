# UCN extraction conduit: STEP → exact-CSG GDML

> **Layout (2026-12-06).** The generator (`build_extraction_gdml.py`, `parts.py`, `g4csg.py`, `revolve.py`,
> `step_reader.py`) is in `ucn/gdml_generators/extraction/` and is committed. By default it reads
> `ucn/Hepworth_Extraction_Box_Converter.STEP` (not in git) and writes `extraction.gdml` etc. into `ucn/`.
> The validation and plotting tools named below (`validate_*`, `section_*`, `fillet_plots.py`,
> `step_section.py`, `dump_faces.py`, `vis_extraction.mac`) and their figures stay in the local, uncommitted
> `ucn/extraction/` folder. Paths like `../extraction.gdml` below refer to the old layout, where everything
> was in `ucn/extraction/`.

Source: `ucn/Hepworth_Extraction_Box_Converter.STEP` (SolidWorks 2024, AP214), sub-assembly
`250-06-00-000-UCN extraction`, 13 instances of 9 parts. Task description:
`extraction_no_VAT.zip` → `TASK_extraction_conduit_GDML.md`.

## Regenerate

```bash
cd ucn/extraction
python3 build_extraction_gdml.py            # -> ucn/extraction.gdml, ../extraction_tilted.gdml,
                                            #    ../extraction_materials.yaml, ../extraction_instances.md
```
Host Python 3 + numpy only. **No OpenCascade**: `step_reader.py` parses the STEP text directly
(entities, per-representation length units — this file mixes INCH and METRE contexts —, assembly
transforms, analytic faces). The sim reads `../ucn/extraction.gdml` at run time: no rebuild needed
after regenerating.

## Files

| file | what |
|---|---|
| `step_reader.py` | STEP parser: units → mm, assembly tree + 4×4 transforms, faces (plane/cyl/cone/torus) with edges |
| `dump_faces.py` | per-part list of unique surfaces (part frame) + instance transforms — for reading the CAD |
| `revolve.py` | turned parts: (r,z) profile chained from the coaxial STEP faces, fillet arcs, holes (cyl + drill tip / flat bottom), exact profile volume |
| `g4csg.py` | GDML writer helpers (from `ucn/make_gdml.py`'s `G`), 12 significant digits, `genericPolycone`, general rotations, solid frames |
| `parts.py` | generators: `revolved()` (all from the STEP) and `elbow()` (hand-built block, STEP holes) |
| `build_extraction_gdml.py` | config (STEP part → generator, LV name), writes GDML / yaml / instance table |
| `validate_extraction.cc` | Geant4 side: placements, ray-cast volumes (x, y, z), surface hits + normals, overlap check |
| `validate_surfaces.py` | compares every Geant4 surface hit with the STEP surfaces; rod-hole report |
| `step_section.py` | STEP B-rep cut by a plane: each face's analytic surface ∩ plane, trimmed by the face's own edges (lines, arcs, NURBS) in its parameter space |
| `section_gdml.cc` | Geant4 side of the section plots: material map (`Inside`) + surface points (in-plane ray crossings) |
| `section_plots.py` | GDML-vs-STEP cross-section figures → `section_plots/*.png` (generated, not committed) |
| `fillet_plots.py` | where the 8 chorded fillets are + their residual from the exact STEP tori → `section_plots/F*.png` |
| `vis_extraction.mac` | headless TSG picture of the extraction in the sim |

## Structure

- One logical volume per instance; names from the part identity + STEP-order index
  (`Elbow1_250-06-00-002-1`, `Tube2_250-06-00-002-2`, `ExitElbow_250-06-00-002-3`,
  `ExitTube_250-06-00-003`, `GeWindow_250-06-00-004_1..3`, `PerforatedWindow_250-06-00-005`,
  `BlindFlange_250-06-00-006_1..3`, `DrilledFlange_250-06-00-007`, `EntranceChamber_250-06-00-015`).
  `../extraction_instances.md` says where each index sits now. Instances share solids.
- GDML: all LVs placed in a vacuum mother `Extraction_World` with the STEP transforms, in the
  **sub-assembly frame** (axis aligned). `extraction_tilted.gdml` additionally applies the
  sub-assembly's top-level placement (the ~2.4° CAD tilt that is to be ignored).
- Each LV has its own placeholder material `PLACEHOLDER_<LV>` in the GDML. No skin/border surfaces,
  no vacuum volumes inside parts.
- In the sim (`src/ExUCNDetectorConstruction.cc`, `ConstructExtraction()`), only the
  LVs are used; the mother is not placed. Each part is placed directly in `World` at
  `rotY(-90°) × its GDML placement + fExtractionOrigin`: on the enclosure's top port since 2026-11-30
  (was `(2000, 0, 0) mm`, off to the side). Placement, overlaps and the removal of the old C++ extraction:
  `../extraction_placement/README.md`.

### Materials in the sim

Current material and UCN tag of every volume in the sim (extraction parts included):
`../MATERIALS_TABLE.md` and `../materials_table.csv`.

`fExtractionMaterials` (map LV name → `G4Material*`) is filled in `DefineMaterials()` with one
**separate** placeholder `G4Material` per LV (`Extr_<LV>_PLACEHOLDER`), following the pattern of
`FlangeSteel_PLACEHOLDER` (own material, so one part's MPT can never leak into another). **No UCN
MPT is attached**, so `UCNMaterialBoundary2` (which takes the wall values from the `SCATCS` tag)
treats the parts as transparent; a banner says so at start-up. To make a part real:

```cpp
// in DefineMaterials(), after the extraction loop:
G4Material* elbowMat = new G4Material("ExtrElbowSteel", 8.0*g/cm3, 3);   // real composition
...
G4UCNMaterialPropertiesTable* mptElbow = new G4UCNMaterialPropertiesTable();
mptElbow->AddConstProperty("FERMIPOT", ...);  mptElbow->AddConstProperty("LOSS", ...);
mptElbow->AddConstProperty("DIFFUSION", ...); mptElbow->AddConstProperty("LOSSCS", 0.);
mptElbow->AddConstProperty("SPINFLIP", 0.);   mptElbow->AddConstProperty("ABSCS", ...);
mptElbow->AddConstProperty("SCATCS", 8);      // a tag that UCNMaterialBoundary2 maps (add 'tab == 8')
elbowMat->SetMaterialPropertiesTable(mptElbow);
fExtractionMaterials["Elbow1_250-06-00-002-1"]    = elbowMat;
fExtractionMaterials["ExitElbow_250-06-00-002-3"] = elbowMat;   // or its own copy
```

Loading the GDML and fetching each LV by name (as done in `Construct()`):

```cpp
G4GDMLParser parser;
parser.Read("../ucn/extraction.gdml", false);
G4LogicalVolume* gdmlWorld = parser.GetWorldVolume()->GetLogicalVolume();
for (const auto& name : kExtractionVolumes) {
  G4LogicalVolume* lv = parser.GetVolume(name);
  G4VPhysicalVolume* src = nullptr;                     // its placement in the GDML mother
  for (G4int i = 0; i < (G4int)gdmlWorld->GetNoDaughters(); ++i)
    if (gdmlWorld->GetDaughter(i)->GetLogicalVolume() == lv) src = gdmlWorld->GetDaughter(i);
  lv->SetMaterial(fExtractionMaterials.at(name));
  G4Transform3D tr(extrRot * src->GetObjectRotationValue(),            // extrRot = rotateY(-90 deg)
                   extrRot * src->GetObjectTranslation() + fExtractionOrigin);
  new G4PVPlacement(tr, lv, name, logicWorld, false, 0, true);
}
```

## How each part is modelled

- **Turned parts** (Tube2, exit tube, entrance chamber, 3 Ge windows, perforated window, 3 blind
  flanges, drilled flange): every coaxial face of the STEP (plane, cylinder, cone, torus) becomes a
  piece of the (r,z) contour, chained automatically into one `genericPolycone`; holes off the axis
  (bolt holes, blind holes with flat bottoms) are read from their cylinder faces and subtracted as one
  `multiUnion`. No number is typed by hand.
- **Elbows**: 70 mm cube − lug notches − 4 corner chamfers (−x ± y ± z = 85) − 2 × 15° lug chamfers
  (chain of subtractions), ∪ the +x neck/bolted flange/spigot (polycone about x) ∪ the −y spigot,
  − one `multiUnion` of: x bore + window seat, y bore + window seat + socket + 45° chamfer, all 38
  holes (12 tapped holes per window face with 118° drill points or through into the lug notch, 12+2
  through holes in the bolted flange) read from the STEP.

### Fillets: inscribed chords, not `G4Torus` (deviation from the task text)

The task asks for fillets as exact tori. `G4Torus` was implemented and tested first; in this
Geant4 11.3.2 build, at these major/minor radius ratios (24.5/0.5 … 27.5/1, i.e. 27–49), it is
**not robust**: for rays within ~0.1 rad of its axis `DistanceToOut` stops at a false boundary in
the middle of the tube (e.g. at its mid-plane, exactly half the chord for axis-parallel rays), and
`DistanceToIn` reports hits for rays that miss (measured against `Inside()` + bisection; 3000 random
rays: wrong sequence for ~99 % of rays at tilt ≤ 0.01 rad, 37 % at 0.1 rad, 8–44 % at 0.5–1 rad).
UCN in these tubes travel mostly along the axis, so this would corrupt tracking at the fillets.
The fillet arcs are therefore written into the polycones as **inscribed chords with ≤ 0.1 µm
sagitta** (`revolve.SAGITTA`); normals on the fillets are off by ≤ ~1.1° (r = 0.5 mm) / 0.8°
(r = 1 mm), every other surface is exact. Fillets in this assembly: chamber R24.5/r0.5 bead and
R27.375/r1 rim bead (convex), chamber R25/r0.5 groove, exit tube 3 × R26.5/r0.5, elbows R27.5/r1
(concave). `parts.FILLETS = "torus"` switches back to tori.

### Vis

The two elbows only mesh for the viewer at ≤ 24 segments per circle (at 100, as set by `vis.mac`,
Geant4's polyhedron builder times out): their vis attributes force 24
(`SetForceLineSegmentsPerCircle`, vis only). With the block cuts as one `multiUnion` they did not mesh
at all, hence the chain of subtractions. Everything else meshes in milliseconds.

## What "exact" means here

Every surface bounding the UCN channel (R23.5 chamber bore, R25 bores, window faces and seats R26 /
R27.5, sockets R26.5, 45°/60° chamfer cones, plane steps) is a Geant4 cylinder, cone or plane
**with the STEP's own parameters** — not a mesh, not a fit. Measured: all Geant4 surface points lie
within 2 nm of the STEP surface (round-off), normals within 0.05°. The only approximated surfaces are
the 8 fillets (8 distinct STEP tori; chords, ≤ 0.1 µm, normals ≤ ~1.1°). Where they are: see
"Fillet plots" below.

| part | fillet | where | UCN-facing? |
|---|---|---|---|
| EntranceChamber | R24.5 / r0.5 convex bead | top end of the tube, outer edge (OD 24.5 → 25) | partly: sits ~4 mm inside elbow 1's R25 bore, at the mouth of the 0.5 mm chamber–elbow gap |
| EntranceChamber | R25 / r0.5 concave groove | outside, between the 60° cones (axial −108.8) | no |
| EntranceChamber | R27.375 / r1 convex rim | end flange rim (axial −118 … −120) | no |
| ExitTube | 3 × R26.5 / r0.5 concave | behind the bolted flange (−8.5) and both shoulders of the R32 section (−203.5, −267.5) | no (outside) |
| Elbow1, ExitElbow | R27.5 / r1 concave | neck R26.5 → back of the bolted flange (x 51–52) | no (outside) |

Tube2, the windows and all flanges have no fillets.

## Cross-section plots (GDML vs STEP)

```bash
g4run bash -c 'g++ -std=c++17 -O2 section_gdml.cc -o /tmp/section_gdml $(geant4-config --cflags) $(geant4-config --libs) -lxerces-c'
python3 section_plots.py --tool /tmp/section_gdml            # [--only Z1] for one view
```
Run from the `/home/...` path (the container does not see `/misc/home`; the script maps it).
Two independent computations are overlaid:
- **GDML** (blue): Geant4 itself — `G4VSolid::Inside` on a pixel grid (fill) and `DistanceToIn/Out`
  ray crossings along lines in the plane (surface points, drawn as a blue halo).
- **STEP** (thin orange): every B-rep face's surface cut by the plane and trimmed by that face's own
  boundary edges (even-odd test in the surface's parameter space; points on a face edge count as on the
  face). Nothing from the GDML generator is used.

Each figure's title gives the largest distance from a Geant4 surface point to the STEP section;
points farther than 1 µm (or the STEP sampling half-step, if coarser) are marked red.

| view | plane / window | max distance GDML → STEP |
|---|---|---|
| A overview | z = 0: chamber, elbow 1, Tube2, exit elbow | 4.3 µm at 5 µm STEP sampling; the 14 points > 3 µm are all on the chamber's outer 60° groove and are ≤ 0.34 µm when re-sampled at 0.5 µm |
| B overview | y = 164.7: Tube2, exit elbow, exit tube | 2.8 µm (STEP sampled every 5 µm) |
| C | x = 0 through elbow 1: windows, flanges, chamber end | 2.5 µm (STEP sampled every 5 µm) |
| Z1 rod hole | perforated window + drilled flange, Ø2.10 + Ø5.40 counterbore | 0.008 µm |
| Z2 chamber end | R24.5/r0.5 bead in the elbow-1 spigot bore | 0.27 µm |
| Z3 Tube2 socket | Tube2 end in the exit-elbow socket | 0.000 µm |
| Z4 window seat | Ge window + blind flange on elbow 1, tapped-hole drill point | 0.48 µm |
| Z5 exit-tube shoulder | chorded fillet R26.5/r0.5 | 0.27 µm |

(zooms: STEP sampled every 0.5 µm, so ≤ 0.25–0.5 µm is the resolution of the comparison.)

So no Geant4 surface point is farther from the STEP section than the sampling resolution of the
comparison, anywhere in the eight views.

Things the plotting tools had to get right (all were bugs in the *plotting* code, found by these
plots, not in the GDML): `G4AffineTransform(rot, t)` applies the inverse of `rot` (the section tool
now transforms explicitly); rays starting inside material need `DistanceToOut` first; an exit
immediately followed by re-entry at the same point is an internal face of a boolean union (block +
spigot), not a surface; SolidWorks splits every cylinder into two half-faces whose seam lies exactly in
the axial section planes, so points on a face edge must be accepted and the even-odd test needs a tiny
offset to avoid grazing seam vertices; a cone apex (drill points) has no defined angle.

## Fillet plots (where the approximation is)

```bash
python3 fillet_plots.py --tool /tmp/section_gdml          # [--only F3 | overview]
```
Everything is taken from the STEP: every `TOROIDAL` face, merged per torus (SolidWorks splits each
into two faces), gives centre, axis, R, r, convex/concave; the arc it spans is taken from the face's own
section points. Outputs in `section_plots/`:
- `F0_overview_z0.png`, `F0_overview_y164.7.png`: the overview sections with every fillet ringed (aqua,
  both sides of the axis) and numbered F1–F8.
- `F<n>_<part>_R<R>_r<r>.png`: left, a zoom with the STEP torus faces in aqua under the Geant4 surface
  points (blue) and the STEP section of all parts (orange); right, the distance of every Geant4 surface
  point on the fillet (filtered to that part's PV) from the exact torus, against the angle along the arc.
  The saw-tooth is the chords: one tooth per chord, from 0 at the chord ends to −0.1 µm (the sagitta)
  in the middle; negative = inside the tube circle, as expected for inscribed chords.

| id | part | torus R / r | type | arc | chords | Geant4 points on arc | residual | where |
|---|---|---|---|---|---|---|---|---|
| F1 | EntranceChamber | 24.5 / 0.5 | convex half-round bead | 180° | 79 | 7996 | −0.099 … 0 µm | outer edge of the tube's top end (y = 90), touches elbow 1's R25 bore; upper half faces the channel |
| F2 | EntranceChamber | 25 / 0.5 | concave groove | 120° | 53 | 5460 | −0.098 … 0 µm | outside, between the 60° cones (y = −18.3) |
| F3 | EntranceChamber | 27.375 / 1 | convex half-round rim | 180° | 112 | 7998 | −0.098 … 0 µm | end-flange rim (y = −28.5), outside |
| F4 | Elbow1 | 27.5 / 1 | concave | 90° | 56 | 3999 | −0.098 … 0 µm | neck → back of the bolted flange (y = 113.7), outside |
| F5 | ExitElbow | 27.5 / 1 | concave | 90° | 56 | 3999 | −0.098 … 0 µm | neck → back of the bolted flange (z = −51), outside |
| F6 | ExitTube | 26.5 / 0.5 | concave | 90° | 40 | 3998 | −0.096 … 0 µm | behind the bolted flange (z = −64.65), outside |
| F7 | ExitTube | 26.5 / 0.5 | concave | 90° | 40 | 3998 | −0.096 … 0 µm | upper shoulder of the R32 section (z = −259.65), outside |
| F8 | ExitTube | 26.5 / 0.5 | concave | 90° | 40 | 3998 | −0.096 … 0 µm | lower shoulder of the R32 section (z = −323.65), outside |

(positions in the sub-assembly frame.) In every zoom window the rest of the surfaces (exact) are within
the 0.5 µm STEP sampling of the comparison. Only F1 is in contact with the UCN channel.

Evidence for the `G4Torus` problem (the numbers in "Fillets" above): the test program was a scratch file
of 2026-11-23 and was **not kept**; only the numbers in this README remain.

## GDML rotation convention (measured, Geant4 11.3.2)

For the same `<rotation x y z>`, `G4GDMLReadStructure` gives a `<physvol>` the **inverse** of the
rotation that `G4GDMLReadSolids` gives the second solid of a boolean or a `multiUnionNode`
(a +30° `y` angle tilts a boolean cutter's z axis towards +x, a physvol's towards −x).
`g4csg.rot_to_gdml_angles(A, physvol=...)` handles both; getting this wrong cost 30 % of the elbow
volume in the first build.

## Validation (2026-11-23, LEPP Geant4 11.3.2 container)

Run:
```bash
g4run bash -c 'g++ -std=c++17 -O2 validate_extraction.cc -o /tmp/ve $(geant4-config --cflags) $(geant4-config --libs) -lxerces-c'
cd ..   # ucn/
g4run /tmp/ve extraction.gdml /tmp/xt 0.1 1000000 1e-6 0.12     # grid 0.1 mm, 1e6 overlap points, 1 nm
cd extraction && python3 validate_surfaces.py ../Hepworth_Extraction_Box_Converter.STEP /tmp/xt
```

- No `<tessellated>` (or any mesh solid) in either GDML file.
- Read by Geant4 without errors; `CheckOverlaps` (10⁶ points, 1 nm tolerance) clean for all 13
  placements inside the GDML mother, and (1000 points, at construction) against everything else in
  the sim `World`.
- **Surfaces** (stands in for the OCC inside/outside comparison): rays on a jittered 0.1 mm grid along
  x, y, z through every solid; 6.5 M Geant4 surface points written (12 % sample), each transformed
  into the STEP part frame with the STEP instance transform. **0 points off the CAD** (|distance| to
  a STEP surface < 2 nm inside that face's extent; chorded fillets < 0.12 µm), **0 normals disagreeing**
  (> 0.05°; fillets > 1.5°), **every STEP face hit**. A planted 0.05 mm error (window seat R26 → R26.05)
  gives ~5400 off-CAD points per elbow and two un-hit STEP faces, i.e. the test is sensitive.
  This also checks the placements: hits only land on STEP faces if the GDML transform equals the STEP one.
- **Volumes** (ray-cast, mean of x/y/z; statistical error a few mm³, larger for axial rays in thin walls):

| part | GDML (ray cast) | STEP profile (exact, turned parts) | OCC (task) |
|---|---|---|---|
| Elbow1 | 104205.4 | – | 104197 |
| Tube2 | 56779.7 | 56782.356 | 56782 |
| ExitElbow | 96887.1 | – | 96888 |
| ExitTube | 165481.8 (x/y: 165496.0 / 165497.4) | 165496.842 | 165497 |
| GeWindow ×3 | 6364.9 / 6364.6 / 6364.5 | 6364.632 | 6365 |
| PerforatedWindow | 6354.4 | 6354.241 | 6354 |
| BlindFlange ×3 | 25162.5 / 25162.2 / 25162.3 | 25162.356 | 25162 |
| DrilledFlange | 24912.1 | 24911.903 | 24912 |
| EntranceChamber | 21038.9 (x/y: 21027.6 / 21029.3) | 21027.466 | 21027 |

  Chorded fillets change volumes by ≤ 0.04 mm³ (chamber −0.042, exit tube +0.025).
- **Rod path** (centred Ø2.10 hole): STEP r = 1.050000 mm in both the perforated window and the
  drilled flange, axis along the sub-assembly y axis through x = z = 0 (coaxial). GDML: all wall
  hits (291 / 666) at 1.0500000 mm from the STEP axis; free circle fits on each half of each hole
  give r = 1.0500000 and centres ≤ 2e-13 mm off the axis. The Ø5.40 counterbore (R2.700, z −5.8 …
  −5.0 in the flange frame, 0.8 deep) is in the profile and among the hit faces.
- **Simplifications: none.** All holes (incl. tapped holes with 118° drill points, blind Ø3.15 holes
  with flat bottoms, Ø4.4 / Ø3.3 bolt holes) are kept; the only approximation is the fillet chords.
- **Not done**: the CAD-side UCN channel void (`check_ucn_void.py`) needs OpenCascade; the
  per-part volume + surface checks above cover the same surfaces.
- Picture: `TSG_OFFSCREEN` render of the sim geometry at the extraction position (not committed;
  regenerate with `g4run ./ExUCN -m ../ucn/extraction/vis_extraction.mac` in `build_new_box`).
