# Geometry checks: converter end unit, STEP extraction, helium fill, TOF line

Status on 2026-12-06, branch `UCNbox_new_geometry`. This report collects every geometry check made on the
new geometry (2026-11-06 .. 2026-12-06). It says what was checked, how, what came out, and what is still
open. Details and history: `GDML_ENCLOSURE_INTEGRATION.md` (Part 1 = current state, Part 2 = dated log).
All checks used Geant4 11.3.2. The recent ones ran in the LEPP container (`g4run`); some early ones
(2026-11-06 .. 11-17) ran in `/data0/husain/geant4/geant4-11.3.2-ubuntu24.04.sif`.

The GDML generators are in `gdml_generators/` (committed). The check tools and their evidence files (`endunit_check/`, `extraction/` validation scripts,
`extraction_placement/`, `helium_check/`, `inspect_*.cc`, `plot_*.py`) are **not** in the repository. They
stay in the local working copy (`examples/extended/exoticphysics/ucn/`) of the author. The "Evidence"
column below refers to that copy.

## Summary

| Area | Status |
|---|---|
| Part shapes vs their STEP files (Enclosure, ExitWindow, PressureFlange, 13 extraction parts) | **Verified**: exact to ≤ 1 µm; known chord approximations listed below |
| Solid integrity of the Enclosure (normals, double surfaces, split) | **Verified** |
| Assembly: converter seat, flange, window, valve, extraction, rod, TOF joint | **Verified**, except the Be window's y (3 mm question, open) |
| Liquid-helium fill (shape only, no helium physics) | **Verified**: 0 overlaps, 0 gaps, at 36 and 60 mm |
| `/geometry/test/run` on the whole World | **Clean except 2 pre-existing overlaps** (EtchingFoil/GuidePV, Det/GuideLarge2) |
| Tracking consistency (storage run, valve-open vTOF run) | **No geometric leaks found**; energy conserved |
| Code reorganisation of 2026-12-06 | **Placement identical to the previous version** (17 digits) |

To go forward: fix the two overlaps (items 1, 2 under "Open"), then commit and start the baselines
(`GDML_ENCLOSURE_INTEGRATION.md` 1.0, "Then").

## 1. Part shapes vs STEP

| Part(s) | Method | Result | Date | Evidence |
|---|---|---|---|---|
| Enclosure (`enclosure_plus_window.gdml`) | (a) **surface check**: rays on a jittered 0.1 mm grid in x, y, z; every Geant4 entry/exit point must lie on an analytic STEP face (inside that face's extent) with the same outward normal; every STEP face must be hit. (b) **thickness per ray**: 125 280 rays, Geant4 path length vs the STEP solid's own (faces trimmed by their edges, parameter-space even-odd test, no OpenCascade) | 1.30 M points: **0 off the STEP faces, 0 wrong normals, 187/187 faces hit** (tol 0.5 µm). **0 rays differ by > 1 µm** (max 0.58 µm). Volume **409 393 mm³** = STEP. All 51 hole/blend cylinders, 46 drill-point cones, 4 R10 spheres present; none missing, none extra | 11-24 | `endunit_check/README.md`, `evidence/surface_check.txt`, `evidence/raymap_check.txt`, `plots/endunit_raymap.png` |
| ExitWindow (same file) | same | 0.26 M points: 0 off, 0 wrong normals, 8/8 faces (tol 1.2 µm). 4 of 246 272 rays differ, at the 1 µm outline chords. 12 812.8 mm³ | 11-24 | same |
| PressureFlange (`flange_polycone.gdml`) | same | 0.61 M points: 0 off, 0 wrong normals, 83/83 faces (tol 1.2 µm). Differences only at the 1 µm fillet chords. 9 487.1 mm³ (OCC 9 487.32) | 11-24 | same |
| Sensitivity of the method | Enclosure copy with the top port at R28 instead of R28.375 | 3 268 rays light up, +885 mm³ = the volume difference (+886 mm³): the test sees a 0.375 mm change | 11-24 | `evidence/g4_raycast_enclosure_R28port.log` |
| "891 mm³ vs SolidWorks" discrepancy | R28-port copy of the GDML | 410 279 mm³ = the old reference 410 284 to 5 mm³. The reference is for the first-handoff model (R28 port), **not a geometry error** | 11-24 | same |
| 13 extraction parts (`extraction.gdml`, from `Hepworth_Extraction_Box_Converter.STEP`) | same surface check (`validate_extraction.cc` + `validate_surfaces.py`); ray-cast volumes vs OCC; `CheckOverlaps` 10⁶ points at 1 nm between the parts | **0 off-CAD surface points, 0 wrong normals**; volumes within statistics of OCC; no overlaps between the parts. Sensitivity: a deliberately wrong elbow gives ~5400 off-CAD points. Hits landing on STEP faces also confirm the per-part placements | 11-23 | `gdml_generators/extraction/README.md` ("Validation") |
| Extraction cross-sections | GDML vs STEP sections, 3 overviews + 5 zooms | zooms agree to ≤ 0.5 µm (= the STEP sampling step) | 11-23 | `extraction/section_plots/` |
| Extraction fillets (8 tori, F1–F8) | residual of every Geant4 surface point on a fillet from the exact torus | −0.099 … 0 µm (chords, sagitta 0.1 µm, normals ≤ ~1.1°). Only F1 (chamber bead under elbow 1) faces the UCN channel | 11-23 | `extraction/section_plots/F*.png` |
| Why the fillets are not `G4Torus` | 3000 random rays vs `Inside()` + bisection | `G4Torus` (11.3.2) gives wrong distances for near-axial rays at these radius ratios: ~99 % wrong at tilt ≤ 0.01 rad. Chords used instead. Test program not kept | 11-23 | `GDML_ENCLOSURE_INTEGRATION.md` 1.8 |

**Approximations that remain (all ≤ 1 µm in position):** ExitWindow outline arcs (1 µm chords, normals
≤ 0.71°); PressureFlange fillets (1 µm chords, **normals off by up to ~3.4° on the UCN-facing lip/bore of
the converter seat**); Enclosure positions printed with 6 significant digits (≤ 0.39 µm); extraction fillets
(0.1 µm chords).

## 2. Solid integrity (Enclosure)

| Check | Method | Result | Evidence |
|---|---|---|---|
| Inverted normals, double surfaces at boolean seams | `inspect_enclosure_normals.cc`: rays on a ~1 mm grid in x, y, z; push test p ± ε·n at every crossing; crossings < 0.02 mm apart flagged | 326 014 crossings (Enclosure), 91 972 (ExitWindow): **0 inconsistent normals, 0 double surfaces** | log ("Surface normal / boolean-seam sanity check"), `overlay_normals.py` figures |
| Two-material split (`make_gdml.py --split`) | `inspect_enclosure_split.cc`, 2 M points per plane, z=0, y=24, x=0 + 3 oblique planes | 0 points in both halves or in neither: exactly complementary | log, "Splitting the Enclosure" |
| Exact cross-sections | `inspect_enclosure_sections.cc` (`Inside()` on the real solid) | sections as designed | `enclosure_sections_report.html` |
| Viewer meshing | `inspect_vis_mesh.cc` | Enclosure cannot be meshed (> 120 s): invisible on purpose; tracking unaffected. Window, flange, extraction (elbows at 24 seg.) mesh | 1.5, 1.6 |

## 3. Assembly and placement

| Interface | Check | Result | Date |
|---|---|---|---|
| Converter tube on the flange's Cone B | analytic seat (`ComputeEndUnitAnchor()`); `plot_converter_seat.py` (exact 2D section, flange outline from the GDML) | tube inner edge on the straight part of Cone B, 0.19 mm above fillet T3, 0.82 mm outside the groove mouth; **0 tube points inside the flange**; required z shift printed at startup = 0 | 11-22 |
| Flange on the back boss | from `Hepworth_UCNbox_flange_window.STEP` (assembly) | flange +z face exactly on part z = −58; flange offset agrees with the assembly | 11-17, 11-22 |
| Be window on the front face | same assembly file | z agrees exactly (outer face, part z 49..50, no gap, no overlap). **y: model (0, 0, 49), assembly (0, −3, 49): open**, see item 3 below | 11-22 |
| End unit, overlap | MC interior + Geant4 surface sampling; `/geometry/test/run` | no overlap between Enclosure, ExitWindow, flange, converter tube (only nm-level coincident-surface contacts) | 11-17, 11-22 |
| Valve against the cavity roof | startup check on the real solid at 4 rim points; `plot_valve.py` (its enclosure description checked against `Inside()` at 0.5 mm, 0 mismatches) | 1 µm above the roof = solid, 1 µm below = cavity: **contact, no gap, no overlap** | 11-22 (printed every run) |
| Extraction on the top port | `place_check.cc`: real World, 4·10⁶ MC points per part, 9 section maps | **0 overlap** with Enclosure, Valve (0.8 mm gap closed), PressureFlange, ExitWindow, EtchingFoil. Chamber rim R28.375 touches the R28.375 port bore. After the rebuild: overlap with every remaining volume 0 | 11-30 |
| Extraction height (0.8 mm) | independent: drawing (chamber face 11.2 mm, port bottom 12 mm below the radial screw hole) vs the enclosure model (screw hole 12 mm above the roof) | consistent; the chamber's 60° V-groove lands exactly on the screw axis | 11-30 |
| Tube2 / exit axis height | startup line | world y = 0 (chain raised 1 mm, `kTiefe` = 285) | 12-02 |
| Valve rod in the Ø2.10 holes | rod R1.05 = hole radius; top read from the drilled flange; `/geometry/test/run` | touches, no overlap, for any valve position | 11-30 |
| Exit tube → GuidePV joint | navigator probes at 72 azimuths at x = 181.95 ± 1 µm / 1 mm; ray at r 24.9999 | World at r 24.999, wall at r 25.001 on both sides; **no boundary along the bore** across the joint | 12-03 |
| TOF interface | fatal startup check `UCNTOF002` | exit-tube axis along +x on y = 0, r 25 bore at its end (checked every run) | 12-03 |

## 4. Liquid-helium fill (`helium.gdml`; shape only, no UCN properties)

Run on the real simulation geometry, at the default level (36 mm below the roof, world y −231) and at 60 mm.

| Test | Result (36 mm and 60 mm) |
|---|---|
| T1 `CheckOverlaps`, tolerance 0, 1 M points | **0 overlaps** |
| T2 probes 0.1 µm and 1 nm outside 125 k helium surface points | **0 gaps** (every probe in a wall, on the split plane, or on the free surface) |
| T3 125 k rays from inside | **0 gaps** |
| T4 2 M points vs an independent description of the fill | 0 missing, 0 excess (838.83 cm³ both) |
| Volume overlap test (`vol_overlap.cc`, independent of T1–T4), up to 4 M points per pair incl. a ~0.1 mm grid on the flange's lip nose | **0 points inside both** helium and PressureFlange / Enclosure / converter |
| Viewer | HeliumConverter meshes; HeliumEndUnit cannot (> 60 s), invisible; blue vis-only copy with `-visbody 1` |
| Level command, limits | works after `/run/reinitializeGeometry`; 3 mm rejected (`UCNHE004`); `UCNHE003` aborts if `helium.gdml` does not match the converter |

Evidence: `helium_check/README.md`, `helium_check/evidence/`, `helium_check/plots/`.

## 5. Whole-World overlap test

`/run/initialize`, `/geometry/test/resolution 20000`, `/geometry/test/tolerance 0.0001 mm`,
`/geometry/test/run` (2026-12-06, LEPP container, the current code): **58 volumes OK**; reports only for the
two pre-existing overlaps:

| Volumes | Size | Cause |
|---|---|---|
| EtchingFoil ↔ GuidePV | rim 6.5 mm into the guide wall | foil frame r 31.5 sits inside the r 25..40 guide (since the frame was added, 2026-04-01) |
| Det ↔ GuideLarge2 | 5 mm | `Det` half-length is `Dheight` = 10 mm but it is placed as if it were 5 mm; Det r 50 also cuts the guide wall r 40..55 |

Earlier runs (11-22 .. 12-03, resolution 10⁵, tolerance 0.1 µm; valve at 0 and −20 mm) gave the same.

## 6. Tracking consistency

| Run | What it shows about the geometry | Date |
|---|---|---|
| Storage test, valve closed, tA 30 s, ~4700 tracks, 67 k snapshots (`check_snapshot.py`) | no point above the closed valve; **no point inside a wall** (converter points ≤ 0.64 µm off the inner surface, all moving inward; box points ≤ 0.5 µm off the cavity surface); energy conserved to ≤ 0.21 neV per snapshot, no drift; the 82 tracks reaching the World all have E 93..103 neV (above the 96.5 neV converter wall): **no geometric leak** (flange gap, port, window); converter population flat in z and in gravity equilibrium in height | 12-01 |
| Stored spectrum vs analytical (partial, 1869 of 5000) | agreement below 92 neV; excess at 92..104 neV, attributed to specular reflection (diff2 = 0.02), not to geometry. Rerun with `/mat/diff2 1.0` is pending | 11-30 |
| Valve-open vTOF, 2000 n, valve −20 mm | neutrons reach `Det` through extraction + TOF line; chopper kills all at the blade height, foil kills all at x ≈ 250; energy and free-fall consistency to 0.1 % | 12-03 |
| Gravity with the vis-only world | registering any parallel world switches to CoupledTransportation **without gravity**. The vis-only world is only registered with `-visbody 1`; default runs are bit-identical to a build without it | 11-22 (A/B test) |

## 7. Code reorganisation (2026-12-06)

`ExUCNDetectorConstruction::Construct()` was split into one method per section (`ConstructWorld`,
`ComputeEndUnitAnchor`, `ConstructOldExtraction`, `ConstructConverter`, `ConstructEndUnit`,
`ConstructHelium`, `ConstructExtraction`, `ConstructTOFLine`, `ConstructEtchingFoil`). Check: both versions
were built with a temporary dump of every placed volume (PV and LV name, material, solid name and type,
global translation and rotation to 17 digits, bounding box, step limit, visibility) and run twice: default
settings, and after `/run/reinitializeGeometry` with `/det/valveheight -20`, `/det/heliumBelowRoof 60`.
**The dumps are identical** (41 placed volumes per build). `/geometry/test/run` gives the same result
(section 5). Only the chopper-blade printout changed: one line per blade, all 10 (the old printout
skipped one).

## 8. Final simulations (2026-12-06)

Macros `test_storage_tA30.mac` and `test_vtof_open.mac` (unchanged, from `build_new_box`), run with the code
from before the reorganisation and with the current code, same seed, LEPP container.

**Old vs new code:** `output.txt` and `snapshot.txt` of the storage run and `output.txt` of the vTOF run are
**byte-identical**. No G4Exception in any log. (Exit code 139 = the known segfault at exit, after the output.)

**Storage, valve closed, tA = 30 s, 5000 n** (`check_snapshot.py`, `benchmark_stored_spectrum.py`):
- 71 774 snapshots: 0 points in the port above the closed valve; converter-wall points ≤ 0.67 µm past
  r 37.2, none moving outward; points outside the box cavity ≤ 0.5 µm from its surface.
- Energy: |ΔE| ≤ 0.205 neV between snapshots, 0 jumps > 0.5 neV, fitted m g = 0.10258 neV/mm, no drift.
- 91 tracks reached the World, all with E 93.6..103.2 neV, i.e. above the 96.5 neV converter wall:
  **no geometric leak**.
- Converter z flat (χ² 19.8/29), height in gravity equilibrium (χ² 8.2/14), radial uniform; box share
  7.58 ± 0.10 % vs 7.71 % predicted.
- Spectrum vs analytical: χ² 455/50, almost all from the 95..99 neV bins (the known excess above the
  converter wall potential, specular reflection with diff2 = 0.02); same as on 2026-12-01 (442/50).
  Not a geometry effect; `/mat/diff2 1.0` rerun still pending.

**vTOF, valve open (−20 mm), 2000 n** (`analyse_vtof.py`): 38 reach `Det`, all with a chopper start time;
E at Det 153.7..~200 neV (all above the 63.2 neV drop from the chopper); TOF / free-fall time 1.000 / 1.001 /
1.012 (5 / 50 / 95 %). 169 chopper-blade kills, 117 foil kills at the foil plane.
**53 further "foil" kills (code 1000) happen inside the converter** (12 in the storage run): the known
`foil`-not-reset-per-track bug in `UCNMaterialBoundary2` (fix tried 2026-12-03 and reverted; to hand over).
Not a geometry effect.

## Open (geometry), in order

1. **EtchingFoil ↔ GuidePV overlap**: split GuidePV at the frame (the real foil is clamped between two flanges).
2. **Det ↔ GuideLarge2 overlap** (5 mm): place `Det` with its real half-length.
3. **Be window y**: model (0, 0, 49) vs assembly STEP (0, −3, 49) in the part frame; confirm on the real part.
   If it is −3, change the window offset in `make_gdml.py` and regenerate (no rebuild needed).
4. **Valve open position**: −20 mm is a choice (the side opening exceeds the port area beyond 14.2 mm).
5. **Navigation cost** through the real Enclosure: ~800× a box per `DistanceToIn`; profile before long runs. Explanation,
   solid inventory, possible `G4MultiUnion` restructuring (not done) and diagnosis recipe:
   `GDML_ENCLOSURE_INTEGRATION.md` 1.11.
6. **Flange fillets**: decide whether to regenerate with `SAGITTA = 1e-4` (normals ≤ ~1.1° instead of ~3.4°
   on the UCN-facing lip); rerun the end-unit check at tol 0.12 µm afterwards.
7. **Converter seat**: helium and vacuum meet along a line at the tube end (geometrically correct, never
   exercised by tracking). Needs the dedicated simulations listed in `GDML_ENCLOSURE_INTEGRATION.md` 1.7,
   and a decision whether the space outside the converter tube is helium or vacuum.
8. Modelling decisions: where `Det` should count (entry vs exit); shared slots (extraction steel = TOF
   guides; Ge windows = Enclosure; Be window gets the in-helium value on its vacuum side too).
9. Minor: memory growth on `/run/reinitializeGeometry` (old helium solids/LVs stay in the stores).

## Not checked

- Physics at the new boundaries with helium physics on (helium has no UCN properties yet).
- The segfault at program exit (static teardown, pre-existing, also in the original code).
