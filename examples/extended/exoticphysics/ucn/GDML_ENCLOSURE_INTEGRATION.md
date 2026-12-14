# Converter end-unit (UCN box, Be window, pressure flange) — GDML integration

> **Start here: section 1.0 is the snapshot of where things stand (2026-12-03).**
> Part 1 is the current state (last updated 2026-11-30: STEP extraction on the port,
> old C++ extraction removed, see 1.8 and `extraction_placement/README.md`; materials reorganised into
> slots 1-6, see 1.1b; converter chain raised 1 mm so Tube2's axis is at y = 0, gun spawns from the
> converter's closed end to the box front, see 1.3 E; 2026-12-01: liquid-helium fill volumes, see 1.10;
> 2026-12-02: blue vis-only helium (1.5), open items converter-seat line contact and reinit leak (1.7);
> 2026-12-03: TOF line attached to the STEP exit tube, valve-open vTOF test (Part 2)),
> and how to continue. Part 2 is the dated work log. Where the two disagree, Part 1 is
> correct; the log keeps earlier statements that were later found wrong, with the
> corrections added below them.

# Part 1 — Current state and how to continue

> **The vis-only enclosure body is OFF by default; turn it on with `ExUCN -visbody 1`, and only
> for looking at the geometry: it switches gravity off** (found and fixed 2026-11-22).
> Registering any parallel world makes Geant4 use `CoupledTransportation`
> (`G4RunManagerKernel.cc:577`, `G4PhysicsListHelper.cc:208`), and with it neutrons in this
> application are transported **without gravity** (straight lines, constant kinetic energy).
> The parallel world is now registered only with `-visbody 1` (`ExUCN.cc`), which prints a warning
> banner. Default runs use plain `Transportation` and are bit-for-bit identical to a build without
> the parallel world. **Runs made between 2026-11-17 and this fix had no gravity.** Details:
> Part 2, "2026-11-22 (later): vis-only world breaks gravity" and "... -visbody switch".

## 1.0 Where we stand (snapshot 2026-12-03, end of day)

Read this first; sections 1.1-1.10 have the details, Part 2 the history.

### The geometry chain, source to detector (world mm, y up, all checked)

| Stage | Volumes | Key numbers | Code (`src/ExUCNDetectorConstruction.cc`, method) |
|---|---|---|---|
| Converter | `Convertre` (CYTOP, slot 2), `Converterplug1` (Be, slot 4) | axis (x -350, y -285), r 37.2, z -3050 .. -50; `tiefe` = 285 | `kTiefe` (constants), `ConstructConverter()` |
| End unit | `PressureFlange`, `Enclosure` (dDLC, slot 3), `ExitWindow` (Be, slot 4) | part origin (-350, -285, 12.824), from the converter seat | `ComputeEndUnitAnchor()`, `ConstructEndUnit()` |
| Liquid helium | `HeliumConverter`, `HeliumEndUnit` (`LiquidHelium`, **no UCN properties yet**) | free surface y -231 (36 mm below the cavity roof, `/det/heliumBelowRoof`) | `ConstructHelium()` |
| Valve + rod | `Valve` (R30 × 5, slot 3), `Rod` (R1.05, slot 1) | closed: top face on the roof (y -195); `/det/valveheight -20` = open | `ConstructEndUnit()` (valve), `ConstructExtraction()` (rod) |
| Extraction (STEP) | 13 parts from `extraction.gdml` (slots 1, 3) | up the port, Tube2 / exit axis at y 0; exit tube end x 181.95, z 312.824 | `ConstructExtraction()` (incl. TOF interface) |
| TOF line | `GuidePV` (x 181.95..320), `GuideTorus`, `GuideLargec`, 10 chopper blades (slot 5), `GuideCone`, `GuideLarge`, `GuideLarge2`, `EtchingFoil` frame (slot 6) | all on z = `fTofLineZ` 312.824 (read from the exit tube); bore r 25 continuous at the joint; drop at x 390, chopper y -771.5 | `ConstructTOFLine()`, `ConstructEtchingFoil()` |
| Detector | `Det` (G4_Ni, no MPT; found by name) | y -1408 .. -1388; detection fires when the neutron **leaves** `Det` (bottom face) | end of the TOF block |

Gravity is a global field (`ConstructSDandField()`), so it acts everywhere, helium included (not with `-visbody 1`).

### Verified
- Fit of every new part against its STEP: `endunit_check/`, `extraction/`, `extraction_placement/` (1.8, 1.9).
- Helium: 0 overlaps / 0 gaps (surface probes, rays, volume sampling incl. a 0.1 mm-grid zoom on the flange
  nose), at 36 and 60 mm (`helium_check/README.md`).
- Tube2 / exit axis on world y = 0 (startup line, 2026-12-02 log).
- TOF joint: same volume pattern on both sides of x 181.95 at r 24.999 / 25.001, no boundary along the wall (2026-12-03).
- Valve-open vTOF run (2000 n): neutrons reach `Det`; energy and free-fall consistency to 0.1 % (2026-12-03 log).
- `/geometry/test/run`: clean except the two pre-existing overlaps below.

### Not yet right (geometry; ours to fix, in this order)
1. **EtchingFoil ↔ GuidePV overlap** (frame r 31.5 in the r 25 bore, 6.5 mm into the wall): split GuidePV at the frame.
2. **Det ↔ GuideLarge2 overlap** (5 mm).
3. Be window y: model 0 vs assembly STEP −3 mm (part frame); check on the real part.
4. Real valve open position (−20 mm is a choice: the side opening exceeds the port area beyond 14.2 mm).
5. Navigation cost through the real Enclosure (~800× a box): profile before long (tA ~1000 s) runs. How queries
   scale, the solid inventory, a possible restructuring (not done) and how to diagnose: 1.11.
6. Modelling decisions: helium or vacuum outside the converter tube (converter-seat line contact, 1.7); where
   `Det` should count (entry vs exit, 636 mm flight path now); whether shared slots are acceptable (extraction
   steel = TOF guides in slot 1; Ge windows = Enclosure in slot 3; Be exit window gets the in-helium value on its
   vacuum side too).

### Physics: not ours to edit
`src/UCNMaterialBoundary2.cc` (and its header/messenger) is being changed by someone else; it is kept
**unmodified** for a clean merge (a `foil` reset was tried 2026-12-03 and reverted). Known issues to hand over:
`foil`, `just_reflected`, `remember_random` not reset per track; helium-lifetime timer compares τ + birth time
with the local time; reflectivity uses the wall's absolute potential while transmit/reflect uses the difference;
the lHe step is hard-coded to the dead `DownwardTubeempty`; "above vc transmit" printed at every helium-surface
crossing; `snapshot.txt` header says s but values are ms. Details: 1.7 and Part 2 (2026-11-30, 12-02).

### Then: baseline physics, then helium physics
1. Commit the geometry (see "Git state" below).
2. Baselines on the committed geometry: stored spectrum vs analytical (and the `/mat/diff2 1.0` test), vTOF
   with real statistics (`build_new_box/test_vtof_open.mac`, `vtof_spectrum_sim.py`), snapshot checks.
3. Helium physics: `LiquidHelium` gets its own slot (18.5 neV); slots 2 and 4 back to bare values;
   reflectivity on the potential difference; helium loss per step in the helium volumes
   (1 − exp(−Δt/τ_He)); gun energies relative to the helium potential; validate against the baselines.
   Step "own slot" is in `DefineMaterials()` (ours); the rest touches `UCNMaterialBoundary2` (coordinate).

### Git state (nothing from 2026-11-23 on is committed)
- Branch `UCNbox_new_geometry`, last commit `10bc025799`. Modified, uncommitted: `ExUCNDetectorConstruction.{hh,cc}`,
  `ExUCNDetectorConstructionMessenger.{hh,cc}` (`/det/heliumBelowRoof`), `ExUCNPrimaryGeneratorAction.{hh,cc}`
  (gun region from the detector, births in helium accepted), `ExUCNVisOnlyWorld.{hh,cc}` (blue vis-only helium).
  2026-12-06: `ExUCNDetectorConstruction.{hh,cc}` reorganised (1.0, "Code layout"); marker comments removed
  (also in `ExUCN.cc`); all geometry checks collected in `GEOMETRY_CHECKS.md`.
- **Read at run time but untracked: `extraction.gdml`, `helium.gdml`** (and `enclosure_cavity_visonly.gdml` only if
  the cavity proxy is switched on). A fresh checkout does not run without them; commit them with the code.
- Generators: in `gdml_generators/` since 2026-12-06 (`make_gdml.py`, `build_flange_gdml.py`, `make_helium_gdml.py`,
  `make_enclosure_cavity_vis.py`, `extraction/build_extraction_gdml.py` + its modules and README); moved scripts
  checked to give byte-identical GDML. The STEP files are not committed. Check tools and reports: `endunit_check/`, `extraction_placement/`,
  `helium_check/`, `inspect_*.cc`. Test macros/scripts: `../build_new_box/` (untracked).

### Code layout (reorganised 2026-12-06)
- `Construct()` calls, in order: `ConstructWorld()`, `ComputeEndUnitAnchor()` (part origin from the
  converter seat, valve offset), `ConstructOldExtraction()` (built, not placed), `ConstructConverter()`,
  `ConstructEndUnit()` (Enclosure, ExitWindow, Valve, optional cavity proxy, PressureFlange),
  `ConstructHelium()`, `ConstructExtraction()` (13 parts, TOF interface, Rod), `ConstructTOFLine()`,
  `ConstructEtchingFoil()`. Values shared between steps are members (`fWorldLV`, `fStepLimit`,
  `fEnclosurePartOrigin`, `fFlangeOrigin`, `fValveTopOffset`, `fTofLineZ`, `fExitEndX`, ...).
- Verified against the previous version: every placed volume (name, LV, material, solid, global
  translation and rotation to 17 digits, step limit, visibility) identical, at the default settings and
  after `/run/reinitializeGeometry` with `/det/valveheight -20`, `/det/heliumBelowRoof 60`;
  `/geometry/test/run` unchanged (the two overlaps below). Only the chopper-blade printout changed
  (one line per blade; the old printout skipped one of the 10 blades).
- Commented-out legacy blocks (old valve and rod, `DownwardTubeempty`, `CubeConvertre`, `Converterplug2`,
  vacuum foil) were removed; they are in commit `10bc025799`.
- `k` prefix = file-level constant in an anonymous namespace (`kTiefe`, `kCavityRoofPartY`,
  `kPlaceOldExtraction`, `kPlaceEnclosureVisProxy`, `kExtractionVolumes`, ...); `f` prefix = class data
  member. The macro-controlled globals (`converterRadius`, `valveheight`, `optpotN`, ...) keep their names.
- Fatal checks at startup have codes: `UCNGDML00x` (GDML reads), `UCNHE00x` (helium), `UCNTOF00x` (TOF interface).
- Startup prints (`*** ...`) give every placed position; compare them with this section after a change.

## 1.1 What is in the model now

All parts are in the **mass world** (tracked) unless noted. All world coordinates are in mm.

| Volume (PV name) | Source | Material / UCN MPT | World position now |
|---|---|---|---|
| `Enclosure` (the UCN box) | `enclosure_plus_window.gdml` ← `make_gdml.py` | `GuideMaterial3` (dDLC, slot 3) | solid centre (-350,-261,11.3242) = part origin + GDML offset (0,24,-1.5) |
| `ExitWindow` (1 mm Be) | same file; one `xtru` | `GuideMaterial4` (beryllium, slot 4) | (-350,-285,62.3242) = part origin + (0,0,49.5) |
| `PressureFlange` | `flange_polycone.gdml` ← `build_flange_gdml.py` | `GuideMaterial3` (dDLC, slot 3) | (-350,-285,-48.0731) = part origin + (0,0,-60.8974) |
| `Convertre` (converter tube) | C++ `G4Tubs` | `GuideMaterial2` (CYTOP, slot 2) | r 37.2..37.4, axis (x -350, y -285 = −`tiefe`), z -3050..-50. Raised 1 mm on 2026-11-30 (`tiefe` 286 → 285); the gun reads its axis and z range from the detector, so moving it no longer breaks the gun (1.3 E). |
| `Converterplug1` | C++ | `GuideMaterial4` (beryllium, slot 4) | unchanged |
| `DownwardTube`, `Cube2`, `ConnectingTube`, `Cube1`, `GuideIntoSource` (old C++ extraction) | C++ | — | **not placed since 2026-11-30** (`kPlaceOldExtraction = false`; code kept in `ConstructOldExtraction()`): replaced by the STEP extraction, see 1.8 |
| `GuidePV` (first TOF guide) | C++ `G4Tubs` R25–40 | `GuideMaterial1` (stainless, slot 1) | **on the STEP exit axis since 2026-12-03:** x from the exit tube's end (181.95, read from the placed ExitTube) to the bend start (320), length 138.05, y 0, z = `tofLineZ` 312.824; bore r 25 continues the exit tube's r 25 bore (butt joint, checked to 1 µm). The whole TOF line (torus, vertical guides, chopper blades, cone, Det) and the EtchingFoil frame moved from z 350 to `tofLineZ`; x and y unchanged. (Parked at z+3000 2026-11-30 .. 12-03.) |
| 13 STEP extraction parts (`extraction.gdml`) | GDML, exact CSG | per part, set in `kExtractionVolumes`: slot 1 stainless (chamber, flanges, elbows, tubes), slot 3 dDLC (Ge windows, perforated window); see 1.1b | on the top port since 2026-11-30: p_world = rotY(-90°) p_sub + (-350, -164.7, 12.82424); chamber bottom face at world y -194.2, 0.8 mm above the port bottom; Tube2 / exit axis at world **y 0** |
| `Valve` (UCN valve) | C++ `G4Tubs` R30 × 5 mm, axis along y | `GuideMaterial3` (dDLC, slot 3) | inside the cavity, concentric with the top port: centre = part origin + (0, 90 + valveheight − 2.5, 0) = (-350,-197.5,12.82424) closed; top face on the cavity roof (part y 90). `/det/valveheight` = offset of the top face from the roof (0 closed, < 0 open, > 0 clamped to 0); `vis.mac` sets 0. |
| `Rod` (valve actuating rod) | C++ `G4Tubs` R1.05 mm (= hole radius, no gap), axis along y | `GuideMaterial1` (stainless, slot 1) | on the port axis (x -350, z 12.82424); top fixed flush with the drilled flange's top face (world y 41.0, read from the GDML), bottom on the valve top face (world y -195 + valveheight), so it lengthens as the valve opens (236 mm closed). Fills the Ø2.10 holes of the perforated window and drilled flange for any valve position. |
| `HeliumConverter` (liquid helium) | `helium.gdml` ← `make_helium_gdml.py`, `G4Tubs` r 37.2 | `LiquidHelium`, **no UCN MPT** (transparent for now) | converter interior, world z -3050 .. -51.573 (0.5 mm before the flange lip nose); clipped at the level only if the level is below the tube top |
| `HeliumEndUnit` (liquid helium) | `helium.gdml` (cavity cutter ∪ flange-bore polycone) ∩ level box (C++) | `LiquidHelium`, **no UCN MPT** | tube end around the lip nose, flange bore, box cavity up to the free surface, world y -231 (`/det/heliumBelowRoof 36`); invisible (cannot be meshed); see 1.10 |
| `CubeConvertre`, `Converterplug2` | — | — | **removed** (old UCN-box placeholders; in commit `10bc025799`) |
| `EnclosureCavityVisOnly` | `enclosure_cavity_visonly.gdml` | vacuum | **not placed** (`kPlaceEnclosureVisProxy = false`) |
| `EnclosureBodyVisOnly_0..7` | `enclosure_body_visonly.gdml` | — | parallel world `EnclosureVisOnlyWorld`, **only with `ExUCN -visbody 1`** (disables gravity, geometry viewing only); follows the part origin |

"Part origin" = `enclosurePartOrigin` = **(-350, -285, 12.82424)** (y = −`tiefe`): the enclosure's CAD part frame
(z = beam axis, y = up, origin = axis of the conical bore) placed in the world with **no rotation**.
Its z is **computed** from the converter seat (1.3 A), not typed in; it was 8 until 2026-11-22.

## 1.1b UCN materials: slots 1-6 (reorganised 2026-11-30)

**How the wall values reach the physics.** `UCNMaterialBoundary2` is the only UCN process
registered for neutrons (`G4UCNLoss`, `G4UCNAbsorption`, `G4UCNMultiScattering` are commented out in
`ExUCNExtraPhysics::ConstructUCN()`). It does **not** read FERMIPOT/LOSS/DIFFUSION from a material's
MPT (that code is commented out, `src/UCNMaterialBoundary2.cc` ~lines 935-970). It reads the MPT's
`SCATCS` value as a **slot tag** and takes the wall values from the run macro:
tag N -> `/mat/optpotN`, `/mat/etaN`, `/mat/diffN` (N = 1..6). Any other tag, or no MPT, gives Fermi
potential 0, loss 0, diffusion 0, i.e. **the same as vacuum**. Spin flip is always 0.

So the rule is: **assign the right `GuideMaterialN` in `ExUCNDetectorConstruction`, and the macro
supplies the values.** Each slot is exactly one G4Material with one MPT (`DefineMaterials()`,
helper `MakeSlotMPT(N, ...)` sets `SCATCS = N`); no other G4Material carries a UCN MPT.

| Slot | Variable | Material (G4 name) | Volumes |
|---|---|---|---|
| 1 | `GuideMaterial1` | stainless steel (`StainlessSteel`) | guides, torus, cone, large guides; extraction: `EntranceChamber`, `DrilledFlange`, `BlindFlange_1..3`, `Elbow1`, `ExitElbow`, `Tube2`, `ExitTube` |
| 2 | `GuideMaterial2` | CYTOP (`Cytop`) | `Convertre` (converter tube) |
| 3 | `GuideMaterial3` | dDLC (`dDLC`) | `Enclosure`, `Valve`, `PressureFlange`; extraction: `GeWindow_1..3`, `PerforatedWindow` |
| 4 | `GuideMaterial4` | beryllium (`Beryllium`) | `Converterplug1`, `ExitWindow` |
| 5 | `GuideMaterial5` | titanium (`Titanium`) | chopper blades |
| 6 | `FrameMaterial` | frame (`FrameIron`) | foil frame |

Not UCN walls: `World` and the foil envelope (`G4_Galactic`), `Det` (`G4_Ni`, no MPT).

Notes:
- The compositions/densities (316L-like steel, CYTOP C6F10O, dDLC as carbon only, Be, Ti, Fe) and
  the MPT entries other than `SCATCS` (FERMIPOT, LOSS, DIFFUSION, ABSCS, LOSSCS) are **not used**
  by the current physics. They become relevant only if bulk processes are switched on
  (`G4UCNAbsorption` uses ABSCS × atom density, `G4UCNLoss` LOSSCS, `G4UCNMultiScattering` SCATCS
  as a cross section in barns -- which would then wrongly read the slot number; give the slot its
  own property first).
- The FERMIPOT/LOSS/DIFFUSION entries are filled from the `optpotN/etaN/diffN` globals in
  `ExUCNDetectorConstruction.cc`, at construction time, before any macro runs; the
  detector messenger's `SetProperty1..12` change those globals only after that. Both are dead code.
- lHe: the slot value is used for every volume in the slot. `vis.mac` gives slots 2 and 4 the
  in-helium values (bulk potential − 18.5 neV); the exit window (slot 4) gets the same value.
- `MATERIALS_TABLE.md` / `materials_table.csv` (2026-11-23) predate this reorganisation and are stale.

## 1.2 Frames and how the parts fit together (from the STEP files)

- **Enclosure part frame** = the SolidWorks/STEP part frame of
  `Converter end unit UCN enclosure2_02.18_Skyler2.STEP`: bore axis at x=y=0 along z, body cylinder
  R82 about (0,24), front face z=+49, back-boss face z=-58 (R47.5), top port R28.375 along +y at
  x=z=0. The port is Ø56.75 mm; the old 56 mm (R28) was a mistake.
- **Window**: lies flat on the **outside** of the front face, z 49..50 in the part frame (world z
  61.82..62.82, against the box face at world z 61.82; no gap, no overlap). This matches the real part,
  which is pressed against the outer front face. Its outline (R49 semicircle about the bore axis,
  x = ±49, R13 top corners, flat top at y = 93) covers the front opening (R46.5 bore + pocket
  x ±46, y 0..90) with a 2.5–3 mm overlap all round.
  - **Unresolved 3 mm in y.** `Hepworth_UCNbox_flange_window.STEP` places the window at part frame
    **(0, -3, 49)**; the model uses **(0, 0, 49)**. (Assembly offsets, inches → mm: window − box =
    (0, 1.929134, 0.118110) in = (0, 49.000, 3.000) mm in assembly axes; the box's placement maps
    assembly +z to part −y.) The z agrees exactly, and the flange offset from the same file
    agrees, but the y does not. We keep (0,0,49): with −3 the window's flat top would land at
    y = 90, exactly the pocket's top edge, leaving nothing to seal on there (~0.7 mm at the top
    corners). Probably a loose mate in the CAD assembly. **Confirm on the real part** whether the
    window is centred on the bore. If not, change the `+49.0` window offset in `make_gdml.py`
    (the two `("ExitWindow", ...)` lines) and regenerate the GDML; no rebuild needed.
- **Flange** (`Bride Pression ... .STEP`): coaxial with the bore. Its GDML frame has the bore on +z.
  From `Hepworth_UCNbox_flange_window.STEP` (that assembly file is in **inches**), the flange origin is at
  part frame (0,0,**-60.8973798987**) with no rotation. Its +z face (local z=+2.8973798987) then lies
  exactly on the back-boss face z=-58.
- **Flange groove** (flange-local): annulus between Cone B (inner wall, the lip) and the R40.4099
  cylinder (outer wall), bottom at z=+1.3974, mouth at the shoulder plane z=-1.1026. At the mouth
  Cone B has r = 37.50.
- **Converter seat**: the quartz tube slides over the flange's conical lip (Cone B:
  r = 38.4099255857 + (z - 1.3973798987)·tan20°, flange-local). Its end sits where Cone B's radius
  equals the tube's inner radius. For r=37.2 that is flange-local z = **-1.92686**, i.e. part frame
  z = **-62.8242**. This is only valid for inner radii 37.0068..38.4099 (straight part of Cone B).
  The tube and flange are concentric; the tube's **inner diameter** presses on Cone B. At the seat
  only the inner edge touches the cone; the rest of the end face (r 37.2..37.4) is clear of it, so
  the overlap is zero. With r = 37.2 the seat is 0.82 mm below the groove mouth, so the tube end does
  **not** enter the groove (it would sit exactly at the mouth for r = 37.5, the old radius, and inside
  the groove for larger r). The tube's outer wall (37.4) never reaches the groove's outer wall (40.41).

## 1.3 Alignment status and what to do next

**A. End unit vs converter tube: DONE (2026-11-22).** The converter tube stays where it was (near end
at world z = -50; the gun's spawn volume is tied to it). The end unit's z is computed in
`src/ExUCNDetectorConstruction.cc` (block `converter end-unit enclosure (GDML) placement anchor`):

```cpp
flangeSeatLocalZ     = 1.3973798987 + (converterRadius - 38.4099255857) / tan(20 deg);  // -1.92686 for r=37.2
converterNearEndZ    = longzero - convcubesize;                                          // -50
enclosurePartOriginZ = converterNearEndZ - flangeOffsetInPartFrame.z() - flangeSeatLocalZ; // 12.82424
```

So it follows `/det/converterRadius` automatically (within 37.0068..38.4099; a warning is printed
outside that range). Everything belonging to the end unit is derived from `enclosurePartOrigin`
(enclosure, window, flange, vis-only body, `DownwardTube`'s bottom y), so all of it moved
+4.82424 mm in z. Startup prints `*** End unit: part origin (-350,-286,12.8242) ...` and the
`near end z = ...` line reports a required shift of **0 mm**. `/geometry/test/run`: `Convertre`,
`PressureFlange`, `Enclosure`, `ExitWindow`, `Converterplug1` all **OK**; the flange/tube overlap is
gone. (The remaining reports are nm-scale, between upstream volumes not touched by this change:
Cube1/ConnectingTube, Cube2/DownwardTube top end, GuideIntoSource/Cube1, EtchingFoil/GuidePV.)

**B. Top port vs DownwardTube: superseded 2026-11-30** (DownwardTube removed; the STEP entrance chamber sits on the port axis). Old text: The port axis is at world z = part origin z
(12.82 since A), but `DownwardTube` is at z = `longzero` = 0, i.e. **12.8 mm off-axis**. Either move `DownwardTube` (and the extraction above it) to the port
axis, or accept the offset.

**C. Gap between `DownwardTube` and the enclosure: superseded 2026-11-30** (the entrance chamber's rim sits in the port bore, R28.375 in R28.375). Old text:
`DownwardTube` starts flat at part y = 106 (`enclosurePortHeight`, the body's top at x = 0), but
the body's outer surface is the R82 cylinder about y = 24 (axis along z), so it drops away
sideways: at |x| = 28.375 (the tube's/port's side) it is at y = 24 + sqrt(82² − 28.375²) =
**100.934**. The vertical gap between the tube's bottom face and the enclosure is therefore

    gap(x) = 106 − 24 − sqrt(82² − x²)   (independent of z)
           = 0 at x = 0 (touching)  …  **5.066 mm** at |x| = 28.375

(checked numerically over the tube's whole footprint with the verified `plot_valve.py`
geometry: min 0.000, max 5.07 mm). Through this gap the port bore (part y 90 … 106) is open
sideways to the world. In addition, because of item B the tube is 12.82 mm off the port axis:
on the window side the port opening between part z = **15.551** (tube edge) and **28.375** (port
edge) is not covered by the tube at all, and on the back side the tube overhangs the body down to
part z = −41.2. Neutrons above the closed valve can leave through both. Accepted for now.
Fix options: start the tube at y <= 100.9 (R28.375 stays inside the bore, no overlap) and/or
put it on the port axis (B).

**D. x and y** are not in question: the part origin x,y = (-350, −`tiefe`) put the bore axis on the converter tube
axis.

**E. Height of the whole chain: Tube2 on y = 0 (2026-11-30).** The old horizontal guides
(`GuideIntoSource`, `GuidePV`) had their **axis** at world y = 0. With `tiefe` = 286 the STEP
extraction, seated in the port, put Tube2's axis at y = -1.0 exactly (chamber bottom y' -29.5,
`fExtractionOrigin.y` = -286 + 90 + 0.8 + 29.5 = -165.7; Tube2 axis y' 164.7). To keep the extraction
seated exactly as it is in the enclosure, the whole chain is raised 1.0 mm: **`tiefe` = 285**. That moves
the converter tube, `Converterplug1`, `enclosurePartOrigin` and with it the enclosure, window, flange,
valve, rod and extraction, all together; nothing moves relative to anything else. z is unchanged.
- The gun no longer hard-codes the converter position (it had `-270 - 80` and `-286`). It reads from
  the detector: `GetConverterAxis()` (x, y of the converter axis), `GetGunZMin()` (the converter's
  closed end, inner face of `Converterplug1`, world z -3050) and `GetGunZMax()` (the UCN box's inner
  front face = the Be window's inner face, part z 49, world z 61.82). Births are uniform in a cylinder
  of radius `converterRadius` − 1.5 mm (35.7) about the converter axis over that z range, i.e. through
  the converter tube and on through the box along the bore axis. A point that falls inside a solid
  (e.g. the pressure-flange lip) is rejected and resampled, so every birth is in vacuum.
  (Before: z ∈ [-3000, -10], i.e. the first 50 mm of the tube were never used, and the last 40 mm were
  already in the enclosure bore.) The box's cavity outside that cylinder (the pocket up to the roof,
  part y 90) is not a birth region.
- `DownwardTubeempty` (helium surface, own hard-coded `hetiefe` = 280) is not placed: its block was
  commented out and has been removed (in commit `10bc025799`), see 1.7.

After changing positions:
1. rebuild,
2. run a macro containing `/run/beamOn 0` then `/geometry/test/run` and read the
   `Checking overlaps ...` lines,
3. look at the startup prints (`Enclosure placed at`, `Pressure flange (GDML) placed at`, `near end z`).
Geometry is built twice (`/run/reinitializeGeometry` in `vis.mac`); the second build is what runs use,
and both must print the same positions.

## 1.4 Files

The GDML generators are in **`gdml_generators/`** (moved there 2026-12-06; the file names below without a
folder are in it, `extraction/build_extraction_gdml.py` is `gdml_generators/extraction/`). The check tools
stay in `ucn/` and are not committed.

| File | What it is | Edit this? |
|---|---|---|
| `make_gdml.py` | generator of `enclosure_plus_window.gdml` (+ `--split`, `--no-multiunion`) and `enclosure_body_visonly.gdml` | **yes** (source of truth for the box and window) |
| `make_enclosure_cavity_vis.py` | generator of `enclosure_cavity_visonly.gdml` (unused proxy) | if needed |
| `build_flange_gdml.py` | generator of `flange_polycone.gdml` (exact STEP profile, 16 holes) | **yes** (source of truth for the flange) |
| `make_helium_gdml.py` | generator of `helium.gdml` (liquid-helium fill; reuses `make_gdml.cavity()` and the flange's rz points). Rerun after changing the box, the flange or the converter (`--conv-radius/--conv-end/--conv-length`; the C++ aborts with `UCNHE003` on a mismatch) | **yes** |
| `helium_check/` | fit checks of the helium fill on the real geometry (`check_helium`, `slice_helium`, `plot_slices.py`), results in its README | tool |
| `*.gdml` | generated; read at run time from `../ucn/` (no rebuild needed after regenerating) | no, regenerate |
| `src/ExUCNDetectorConstruction.cc` | placement, materials, MPTs; one `Construct...()` method per section (1.0, "Code layout") | yes |
| `include/ExUCNVisOnlyWorld.hh`, `src/ExUCNVisOnlyWorld.cc` | vis-only parallel world for the box body | rarely |
| `ExUCN.cc` | `-visbody 0|1` switch: registers the parallel world only with 1 (default 0); interactive mode = no `-m` macro | — |
| `vis.mac` | `/vis/drawVolume worlds`, `/det/converterRadius 37.2` | — |
| `plot_converter_seat.py` | exact 2D half-section of the converter tube on the flange lip (flange outline from `flange_polycone.gdml`, radius from `vis.mac`, wall from the C++), with zoom on the contact and an overlap check; host Python + matplotlib (`python3 plot_converter_seat.py [--radius R] [-o file.png]`) | tool |
| `plot_valve.py` | sections of the valve in the port (x=0, z=0, zoom on the rim, top view under the roof), enclosure drawn from inside/outside tests on `make_gdml.py`'s numbers (verified against the real solid); host Python + matplotlib (`python3 plot_valve.py [--valveheight H] [-o file.png]`) | tool |
| `MATERIALS_TABLE.md`, `materials_table.csv` | every volume in the sim with its material, `SCATCS` tag and the wall values actually used (see 1.1b) | update when materials change |
| `vis_endunit.mac` | close-up view of the end unit + printed part extents (see 1.5); not in CMake's copy list, run as `../ucn/vis_endunit.mac` | as needed |
| `inspect_flange_assembly.cc` | overlap/contact/profile checks in the **part frame** (box, window, proxy, flange, tube at the seat) | tool |
| `inspect_vis_mesh.cc` | "can the viewer mesh this volume?" check (fork + timeout, `NSEG`) | tool |
| other `inspect_*.cc`, `overlay_*.py`, `raw_to_png.py` | cross-sections, normals, mesh granularity, split checks | tools |

Regenerate the GDML. Run from `ucn/`: the scripts write into the current directory, and
`make_helium_gdml.py` reads `flange_polycone.gdml` from it, so keep this order. They also write standalone
files you do not need:

```bash
python3 gdml_generators/make_gdml.py && python3 gdml_generators/make_enclosure_cavity_vis.py
python3 gdml_generators/build_flange_gdml.py && python3 gdml_generators/make_helium_gdml.py
python3 gdml_generators/extraction/build_extraction_gdml.py   # needs Hepworth_Extraction_Box_Converter.STEP in ucn/ (not in git)
rm -f enclosure_UCN_2018_56mm_hole.gdml exit_window_Be_1mm.gdml   # standalone outputs, unused
```

Build the tools in the container you run with, e.g.
`g4run bash -c 'g++ -std=c++17 -O2 inspect_flange_assembly.cc -o /tmp/ifa $(geant4-config --cflags) $(geant4-config --libs) -lxerces-c'`.
Note that `inspect_flange_assembly.cc` hard-codes the tube at the flange seat (r 37.2..37.4) in the part
frame, i.e. where the tube *should* be relative to the flange.

## 1.5 Visualization

- The helium fill (`HeliumConverter`, `HeliumEndUnit`, 1.10) is **invisible** too: `HeliumEndUnit` cannot be meshed
  (> 60 s). Checked 2026-12-01: the Qt session with `vis.mac` draws and runs normally with it.
- **Blue vis-only helium (2026-12-02):** with `ExUCN -visbody 1` the parallel world also holds
  `HeliumVisOnly_*` (`ExUCNVisOnlyWorld::ConstructHeliumVis`), drawn solid blue at 24 segments/circle:
  - `Converter`: the converter tube shape from `helium.gdml`; `FlangeBore`: the flange-zone polycone taken
    out of the `HeliumEndUnitShape` union (exact shapes);
  - `BoreCone` (4° cone, part z -58..49) and `Pocket`, `PocketLeft`, `PocketRight`, `PocketBack` (the pocket
    boxes of `make_gdml.cavity()` minus the cone, so the pieces do not overlap): the cavity **simplified like
    the grey body** (no R10 blends);
  - every piece cut at the current level, rebuilt on `/run/reinitializeGeometry` (checked at 36 and 60 mm).
  Same caveat as the grey body: only with `-visbody 1`, which has **no gravity**. In a normal session the
  converter part alone can still be shown with `/vis/geometry/set/visibility HeliumConverter 0 true`
  (do not do this for `HeliumEndUnit`). To see the helium inside the box, hide the body:
  `/vis/geometry/set/visibility EnclosureBodyVisOnly_<k> 0 false` for k = 0..7. Render:
  `helium_check/plots/helium_visonly.png`.
- The real `Enclosure` is **invisible** on purpose. Geant4 cannot mesh it: it does not finish in 120 s in either
  container. Tracking is unaffected.
- The grey box (only when started with `ExUCN -visbody 1`; that session has **no gravity**, so use it
  only to look) is `EnclosureBodyVisOnly_0..7` in the parallel world: the same body without the R10
  pocket blends and small holes, split into 8 pieces. As a single union it hangs. It is drawn at
  24 segments/circle (`SetForceLineSegmentsPerCircle`), because at 100 the boolean mesher failed or
  returned partial meshes. You need `/vis/drawVolume worlds` (not plain `/vis/drawVolume`).
- `ExitWindow` is a single extruded solid and `PressureFlange` uses single-polycone hole cutters.
  Both were changed so they can be drawn.
- The old cavity proxy `EnclosureCavityVisOnly` must **not** be placed for physics runs. It is a real
  volume that neutrons enter, and `UCNMaterialBoundary2` keys logic on volume names such as `"World"`.

### Viewing the end unit up close (`vis_endunit.mac`)

After the normal startup (`vis.mac`), at the Qt prompt in the build directory:

```
/control/execute ../ucn/vis_endunit.mac
```

It does three things:
1. **Prints world bounding boxes** of `ExitWindow`, `Enclosure`, `PressureFlange` from the tracking
   geometry (real solids, not the display copies), via `/vis/touchable/showExtent`. Current values:
   ```
   ExitWindow      x -399..-301    y -335..-193    z  61.82..62.82
   Enclosure       x -411..-289    y -347..-177    z -45.18..61.82
   PressureFlange  x -397.5..-302.5 y -333.5..-238.5 z -51.07..-45.18
   ```
   I.e. window on the front face (61.82), flange on the back boss (-45.18). (Values after the
   2026-11-22 z alignment; before it, everything was 4.82 mm lower in z.)
2. **Colours**: window orange, flange blue, converter tube (`SolidConverter`) green, port tube
   (`SolidTubeD`) purple, box (`EnclosureBodyVisOnly_*`) translucent grey; surface style.
3. **Camera**: orthogonal side view from −x, beam axis left→right, y up, centred on the end unit.

Notes:
- **Do not use `/vis/touchable/dump` on `Enclosure`.** It also prints the mesh, which never finishes
  for that solid (it hung the test run). `showExtent` only reads the bounding box.
- **Cut through the beam axis** (plane x = -350): three lines at the end of the macro, commented out.
  Only use them with an **OpenGL** viewer (`/vis/open OGL` instead of plain `/vis/open` in `vis.mac`),
  which cuts with clip planes. Plain `/vis/open` gives a TSG viewer in this install; TSG cuts by
  subtracting a box from each mesh (`cutaway_solid`), which fails on the box pieces ("Polyhedron not
  available for cutaway_solid", drawn as a speckled point cloud). The OpenGL cut is **untested** (no
  display available when this was written); if the wrong half disappears, flip the normal to `1 0 0`.
- **RayTracer** (which would draw the real `Enclosure`, by tracking) segfaults inside ExUCN during
  `/vis/rayTracer/trace`. Not investigated.
- For an exact cross-section of the real `Enclosure`, use the offline `inspect_enclosure_sections.cc`
  (samples `Inside()` on the real solid).
- Tested headless with `/vis/open TSG_OFFSCREEN 1400x1000` + `/vis/tsg/offscreen/set/file <png>`
  in the LEPP container: no command errors; the image shows the window on the outer front face,
  the flange between tube and box, and the port gap of item C (1.3).

## 1.6 Things that bit us (read before changing GDML or placement code)

1. **GDML names are global.** Geant4 resolves GDML volumes by name (first match in the stores):
   - A GDML world called `"World"` resolved to the sim's own world. The offsets came out as (0,0,0), and after
     `/run/reinitializeGeometry` the parts landed at 2× the part origin. GDML worlds are now named
     `<file>_World`, and missing offsets abort with `UCNGDML001/002`.
   - When testing several files in one process, a same-named volume from a later file is silently
     ignored.
2. **`G4GenericPolycone` self-crossing check is round-off sensitive.** It also tests the first
   segment against the closing one. Write the (r,z) outline counter-clockwise and start at a square
   corner (as `build_flange_gdml.py` does). The LEPP container failed where the plain 11.3.2 one passed.
3. **Boolean solids and the viewer.** Coplanar faces, deep union chains, and boolean nodes inside a
   `G4MultiUnion` all break `GetPolyhedron()`. Check with `inspect_vis_mesh.cc` before trusting a new
   solid in Qt. A `nullptr` is a failure, not a fast success.
4. **Two containers.** The sim is run with
   `~/git_repos/apptainers/geant4-11.3-release-lepp-root-...sif` (via `g4run`); some earlier checks
   used `/data0/husain/geant4/geant4-11.3.2-ubuntu24.04.sif`. Both are 11.3.2 but behave differently
   (item 2), so test in the one you run with. `build_new_box` is currently built with the LEPP one.
5. The segfault at program exit (static teardown, after `Deleted UImanager`) is pre-existing and
   unrelated.

## 1.7 Open items

- [x] **A** above (z alignment), done 2026-11-22.
- [x] **B, C** above: superseded 2026-11-30 (DownwardTube removed; the STEP chamber sits in the port on its axis).
- [x] **Valve actuating rod: placed 2026-11-30** (see 1.1 and Part 2). Text below is history. **Valve actuating rod: not placed (deferred, 2026-11-22).** *2026-11-30: DownwardTube is gone; the
      perforated window and drilled flange have the Ø2.10 rod hole on the port axis, so the rod can run
      from the valve top straight up through the chamber and elbow 1. The plan below is superseded.* The old rod (R0.7 mm, from the
      valve's top face up to a fixed world y = 25) is still only in the commented-out old-valve block
      (`src/ExUCNDetectorConstruction.cc`, ~lines 660-678); no `Rod` volume exists. On the valve's
      new axis (world x = -350, z = 12.82) it would run up through the port into `DownwardTube`,
      which is a solid (rMin = 0) volume -> overlap. Plan when picked up: do item B first (tube on
      the port axis), then either make `DownwardTube` hollow or place the rod as its daughter above
      part y = 106 (a world volume from the valve top, part y 90 + valveheight, up to 106), with its
      bottom tied to the valve's top face so it follows `/det/valveheight`.
- [x] Valve material: dDLC, slot 3 (2026-11-30).
- [ ] Window y position: model (0,0,49) vs assembly STEP (0,-3,49) in the part frame. Confirm on the
      real part (see 1.2).
- [ ] Try the beam-axis cut in `vis_endunit.mac` with `/vis/open OGL` (untested).
- [x] Flange and Be window: now on slots 3 (dDLC) and 4 (Be); values come from the macro (2026-11-30).
- [x] Enclosure inner coating: dDLC, slot 3 (decided 2026-11-30).
- [x] Gun: births span z ∈ [-L, -10] (hard-coded, world). With the box placeholders gone, the last
      40 mm (-50..-10) are inside the enclosure bore, beyond the tube end. Check that this is intended.
      *2026-11-30: replaced; births from the converter's closed end to the box front, read from the
      detector (1.3 E).*
- [ ] **NEXT: helium boundaries.** *2026-12-01: the helium VOLUMES exist now (1.10), without physics; next is
      giving `LiquidHelium` a slot (optpot 18.5 neV) and bare wall values, and keying helium loss on the volume.* `UCNMaterialBoundary2` applies the ±18.5 neV lHe step only at the top
      face of a volume named exactly `DownwardTubeempty` (`src/UCNMaterialBoundary2.cc` ~448, ~497).
      That legacy volume (R24, 20 mm tall, hard-coded `hetiefe` = 280) is **not built** (its commented-out
      block was removed 2026-12-06; it is in commit `10bc025799`), so **the helium step is never
      applied** in the current geometry; lHe enters only through the −18.5 neV already in the slot
      values of slots 2 and 4 (1.1b). Decide where the lHe level is in the new geometry and how the step
      is applied (a dedicated helium-surface volume, or a lHe volume with its own potential).
      Also: helium-loss timer bug (Part 2, storage test macro).
      *Note (2026-12-02):* slots 2 (converter) and 4 (Be window) already contain the −18.5 neV lHe shift;
      once `LiquidHelium` carries its own potential, set them back to bare values or the shift is counted twice.
- [ ] **Converter seat: line contact between helium and vacuum -- needs dedicated simulations (2026-12-02).**
      The converter tube's inner corner (world z = −50, r = 37.2, wall r 37.2..37.4) rests on the
      flange's Cone B. Four volumes meet along that circle: `HeliumEndUnit` (inside the tube, under the
      lip nose), `Convertre` (tube wall), `PressureFlange` (Cone B / nose) and the `World` vacuum (outside
      the tube wall and above the nose). Helium and vacuum touch **only along a line** (zero-width
      contact), not across a surface; there is no overlap and no gap (1.10, `helium_check/`), so it is
      geometrically correct, but it was never exercised by tracking. What to simulate:
      1. *Navigation at the edge:* a gun aimed at the seat ring (births within ~1 mm of the corner,
         isotropic, and rays aimed at the circle at grazing angles). Count tracks that go from helium
         into the `World` outside the tube, stuck/zero-step tracks (G4 "track stuck" warnings), and
         tracks killed at the corner. Repeat with the tube end moved ±1 µm (small gap / small overlap)
         to see how sensitive the result is.
      2. *Leak path in the real part:* the CAD seat is a line; the real seat has tolerances. Simulate a
         small annular gap (e.g. 10-100 µm) between the tube end and Cone B and measure the UCN loss
         through it into the outer vacuum.
      3. *With helium physics on* (after the slot above): the corner then becomes an 18.5 neV step next
         to two walls; check energy conservation and reflection there.
      4. *Physics question to settle first:* is the space outside the converter tube (between tube and
         flange, and around the tube) liquid helium or vacuum in the real cryostat? If helium, the
         `World` region there should be helium too and the line contact disappears.
- [ ] **Memory growth on `/run/reinitializeGeometry` (2026-12-02, minor).** Every `Construct()` builds new
      helium solids (two level boxes, two `G4IntersectionSolid`), two new LVs and new vis attributes,
      and re-reads `helium.gdml`; the old ones stay in the solid / logical / physical volume stores
      (the stores are not cleared, see 1.10). The vis-only parallel world (`-visbody 1`) deletes its old
      placements but likewise keeps the old helium solids/LVs. Harmless for normal runs (one or a few
      reinitialisations); matters only for long level scans in one process. Side effect: tools that look
      volumes up **by name in the stores** can find a stale copy -- look them up as daughters of the
      current World (as `helium_check/` does). Fix if needed: keep the LVs as members and only swap
      their solids (`G4LogicalVolume::SetSolid`), deleting the previous clipped solids.
- [ ] Physics note: neutrons above the tube's Fermi potential now pass through a 0.2 mm wall into the
      world, instead of entering the old 112 mm shell.
- [x] **UCN properties of the new parts (1.1b): flange is transparent (tag 7 unmapped), Be window
      uses optpot1 (tag 1). Fix in `UCNMaterialBoundary2`.** *Fixed 2026-11-30 by moving them to slots 3 and 4.* (Supersedes "Be window MPT uses SCATCS 1 ... only
      matters if the tag is read again": the tag *is* what is read.)
- [ ] Navigation cost through the real Enclosure: about 800× a box per `DistanceToIn` call (see Part 2). Profile before
      long production runs. *2026-12-14:* explanation, inventory of all tracked solids, proposed flattening into
      `G4MultiUnion`s (not done; separate branch) and diagnosis recipe in **1.11**.
- [ ] Optional: expose `enclosurePartOrigin` as a `/det/...` UI command once alignment is settled.
- [ ] **Git (2026-11-22): only what is needed to build and run is staged, not committed.**
      *Superseded 2026-12-03: see 1.0, "Git state" (the 2026-11-22 set was committed in `10bc025799`; everything since,
      incl. the runtime files `extraction.gdml` and `helium.gdml`, is uncommitted).*
      Staged (`git add`), all in `examples/extended/exoticphysics/ucn/`:
      - code: `ExUCN.cc`, `include/ExUCNDetectorConstruction.hh`, `src/ExUCNDetectorConstruction.cc`,
        `src/ExUCNDetectorConstructionMessenger.cc` (valveheight guidance), `include/ExUCNVisOnlyWorld.hh`,
        `src/ExUCNVisOnlyWorld.cc`; `vis.mac`;
      - GDML read at run time from `../ucn/` (the sim aborts or fails without them):
        `enclosure_plus_window.gdml`, `flange_polycone.gdml`, `enclosure_body_visonly.gdml`.
        Checked identical to fresh output of `make_gdml.py` / `build_flange_gdml.py` before staging.
      **Not** staged (local only, by decision): this document, the generators (`make_gdml.py`,
      `build_flange_gdml.py`, `make_enclosure_cavity_vis.py`), `enclosure_cavity_visonly.gdml` (only read
      if `kPlaceEnclosureVisProxy` is turned on), `vis_endunit.mac`, all checking tools (`inspect_*.cc`,
      `plot_*.py`, `overlay_*.py`, `raw_to_png.py`, `enclosure_sections_report.html`), images, `STEP.zip`,
      the package zips. Without the generators in git, the GDML can only be regenerated from a local
      copy; consider committing them (and this file) later.

## 1.8 UCN extraction conduit (added 2026-11-23; on the port since 2026-11-30)

> **2026-11-30:** placed on the enclosure's top port, the old C++ extraction removed, GuidePV parked.
> Placement study, overlaps, figures and PDF: `extraction_placement/` (`report.html`,
> `extraction_placement_sections.pdf`). The text below about the position "off to the side" is superseded.

Separate model, documented in **`gdml_generators/extraction/README.md`**: exact CSG of the 13 parts of
`Hepworth_Extraction_Box_Converter.STEP` (`extraction.gdml`, generated by
`gdml_generators/extraction/build_extraction_gdml.py`, STEP read without OpenCascade), one LV per instance, each with
its own placeholder material (`fExtractionMaterials`, **no UCN MPT → transparent**). *Superseded
2026-11-30: each part uses a slot material, listed in `kExtractionVolumes`, see 1.1b.* Placed directly in
`World`, off to the side at `fExtractionOrigin = (2000, 0, 0) mm` (sub-assembly frame, CAD tilt
ignored); not yet aligned with the UCN box. Validated against the STEP surfaces and volumes
(0 off-CAD surface points, volumes within statistics of the OCC values). Open items:
- [x] Real materials per part: done 2026-11-30 (slots 1 and 3, see 1.1b).
- [x] Alignment with the UCN box: done 2026-11-30 (rotY(-90°), chamber 0.8 mm above the port bottom).
- [x] GuidePV parked (`kParkGuidePV`): shorten it, and move the TOF line to the new exit axis. *Done 2026-12-03*: GuidePV
      x 181.95..320, the whole TOF line and the EtchingFoil frame on z = 312.824 (read from the ExitTube); flag removed. See Part 2.
- [ ] **EtchingFoil frame overlaps GuidePV** (r 31.5 frame vs r 25 bore: rim 6.5 mm into the guide wall, 0.15 mm thick).
      Pre-existing (since the frame was added 2026-04-01 inside the old GuidePV), unchanged by the move. Real part:
      the foil is clamped between two flanges. Fix: split GuidePV at the frame (two tubes, frame between them).
- [ ] **Det overlaps GuideLarge2 by 5 mm** (pre-existing; Det r 50 also cuts into the guide wall r 40..55).
- [x] **Fillets: the only approximated surfaces.** The STEP has 8 fillets (8 tori, F1–F8); in the GDML
      each is written as inscribed chords (sagitta ≤ 0.1 µm, normals off by ≤ ~1.1°), every other
      surface is exact. Only **F1** (EntranceChamber R24.5/r0.5 half-round bead at the tube's top end,
      touching elbow 1's R25 bore) faces the UCN channel (its upper half); the other 7 are on outer
      surfaces. Where they are, and the measured residual of every Geant4 surface point on them from the
      exact torus (−0.099 … 0 µm for all 8): `python3 extraction/fillet_plots.py` →
      `extraction/section_plots/F0_overview_*.png` (all fillets ringed) and `F1…F8_*.png` (zoom +
      residual vs arc angle); table in `gdml_generators/extraction/README.md`, "Fillet plots".
      **Why not `G4Torus`:** at these ring/tube radius ratios (27–49), Geant4 11.3.2's `G4Torus` gives
      wrong distances for rays nearly parallel to its axis — `DistanceToOut` stops at a non-existent
      boundary inside the tube (for axis-parallel rays at the tube's mid-plane, i.e. half the true
      chord), and `DistanceToIn` reports hits for rays that miss. Against `Inside()` + bisection, 3000
      random rays: wrong for ~99 % at tilt ≤ 0.01 rad, 37 % at 0.1 rad, 8–44 % at 0.5–1 rad. UCN in
      these tubes travel mostly along the axis, so tori would give false reflections and wall
      leaks at the fillets. The internal cause in `G4Torus` was not pinned down. The test program was a
      scratch file and was **not kept** (only these numbers); `parts.FILLETS = "torus"` rebuilds the
      torus version if the test needs repeating.
- [ ] Surrounding vacuum box (not in this STEP): add later?
- GDML-vs-STEP cross-section figures: `python3 extraction/section_plots.py` (see `gdml_generators/extraction/README.md`,
  "Cross-section plots"); zooms agree to ≤ 0.5 µm (the STEP sampling step).

## 1.9 End unit checked against its STEP files (2026-11-24)

Details, method, evidence and how to rerun: **`endunit_check/README.md`** (`./run_all.sh <workdir>`).
- **Enclosure, ExitWindow and PressureFlange are their STEP solids.**
  - Surface check: 0 Geant4 surface points off the STEP faces, 0 wrong normals, every STEP face hit
    (187 / 8 / 83).
  - Thickness compared ray by ray (STEP faces trimmed by their own edges): Enclosure 0 of 125 280 rays
    differ by > 1 µm.
  - All outer holes are present and exact: 51 hole/blend cylinders, 46 drill-point cones, 4 R10 spheres.
- **The 891 mm³ "Enclosure vs SolidWorks" gap is not in the geometry.** The reference 410284 mm³ is for the
  first-handoff model with the top port at R28 (Ø56). The STEP and the current GDML have R28.375 (Ø56.75).
  Copying the GDML with R28 gives 410279 mm³. The volume of the STEP solid is **409393 mm³**. The sim's
  startup print was updated to say so (`ExUCNDetectorConstruction.cc`; takes effect after a rebuild).
- **Approximations (all ≤ 1 µm):**
  - ExitWindow outline arcs are 1 µm chords.
  - **PressureFlange fillets are 1 µm chords, with normals off by up to ~3.4°. These are on the UCN-facing
    lip/bore of the converter seat.** Setting `SAGITTA = 1e-4` in `build_flange_gdml.py` would match the
    extraction (≤ ~1.1°).
  - Enclosure positions are printed with 6 significant digits (≤ 0.39 µm).
- Still open: the relative placement of the window (3 mm in y, see 1.2). This check compares each part
  only with its own part file.
- [ ] Decide whether to regenerate the flange with `SAGITTA = 1e-4`.

---

## 1.10 Liquid-helium fill (2026-12-01)

- Volumes `HeliumConverter` (plain tube) and `HeliumEndUnit` (boolean), siblings of the walls in the World,
  material `LiquidHelium` (0.145 g/cm³) **without a UCN MPT**: for `UCNMaterialBoundary2` they are like
  the World vacuum (a crossing between two MPT-less materials has reflection 0 and leaves the momentum
  unchanged), so the physics is unchanged; only extra boundary steps (random sequence differs).
- Free surface: flat, `fHeliumBelowRoof` = **36 mm below the cavity's flat roof** (part y 90 -> y 54,
  world y **-231**). `/det/heliumBelowRoof <mm>` + `/run/reinitializeGeometry`; aborts (`UCNHE004`) if the
  surface would reach the valve's bottom face or lie below the converter bottom.
- Shape: `make_helium_gdml.py` -> `helium.gdml` (`HeliumEndUnitShape`, `HeliumConverterShape`, part frame).
  The cavity part is `make_gdml.cavity()` (the Enclosure's own cutter) cut to z -58..49; the flange-bore
  part is a `G4GenericPolycone` with the flange's own rz points around the lip nose (which reaches
  1.08 mm into the tube) and the tube wall below the seat. The C++ clips the end unit (and the tube,
  if needed) with a box whose top is the level, sized to the shape (a huge box breaks
  `G4BooleanSolid::GetPointOnSurface`, so the overlap check would test nothing).
- New LVs are built from the GDML shapes on every `Construct()`: `/run/reinitializeGeometry` re-reads the
  GDML but keeps the volume stores, so the GDML volumes found by name are the first read's.
- Verified on the real geometry (`helium_check/README.md`): 0 overlaps, 0 gaps (250 k surface probes at
  0.1 µm and 1 nm, 125 k rays), 2 M fill points identical to an independent description, also at a
  60 mm level; figure `helium_check/plots/helium_slices.png`.
- Gun: births in `HeliumConverter` / `HeliumEndUnit` accepted (as in the World).
- Helium physics (18.5 neV potential at the surface and walls, helium loss by volume) is not attached yet.
- Default without `/det/heliumBelowRoof`: 36 mm (header default `fHeliumBelowRoof`), world y = −231, converter
  tube completely full. The helium is always placed; there is no "no helium" setting.
- 2026-12-02: independent **volume** overlap test (`helium_check/vol_overlap.cc`): 0 points inside both
  helium and PressureFlange / Enclosure / converter, including a ~0.1 mm-grid zoom on the lip nose, at 36
  and 60 mm (`helium_check/README.md`). No code path keys on the name `"World"` except the dead
  `DownwardTubeempty` block; gravity is the global field, so it acts in the helium.
- Open: converter-seat line contact (needs dedicated sims) and reinit memory growth, both in 1.7.
  Blue vis-only copy: 1.5.

## 1.11 Navigation cost: how Geant4 finds the walls, and a possible restructuring (2026-12-14, NOT done)

**Status: notes only. Nothing below is implemented; geometry, generators and GDML are unchanged.** The
restructuring is to be done on a separate branch. It changes run time only, not geometry (argued below).

### How Geant4 handles "collisions"

Geant4 has no collision mesh and no collision detection in the game-engine sense. Every step works like this:

1. The **navigator** knows the *current volume*: the deepest volume that contains the point.
2. **Transportation** asks it how far the particle can go along its direction before it hits a boundary.
   The navigator asks the solids:
   - the current volume's solid: `DistanceToOut(p, v)`;
   - each **candidate daughter** of the current volume: `DistanceToIn(p, v)`;
   - plus the isotropic "safety" variants `DistanceToIn(p)` / `DistanceToOut(p)` to skip work far from walls.
   Candidates come from the mother's **smart voxels** (built at `/run/initialize`): only daughters
   whose bounding box overlaps the point's voxel are asked. Adding separate volumes therefore costs
   almost nothing per step.
3. The step ends at the nearest boundary or at the physics/user step limit, whichever is shorter. At a
   boundary the post-step point lies on the surface, `SurfaceNormal()` is called, and
   `UCNMaterialBoundary2::PostStepDoIt` decides reflection, transmission or loss from the materials on
   either side (no action if they are the same material, `UCNMaterialBoundary2.cc:1275`).
4. **Gravity** is a global field (`G4UniformGravityField`), so the path is a parabola. `G4PropagatorInField`
   cuts it into straight **chords** (`deltaChord` = 10 nm, `deltaOneStep` = 10 nm in `ConstructSDandField()`)
   and runs the queries of step 2 for every chord. Near a wall it iterates to locate the intersection,
   which costs more queries. `/det/stepsize` (1 mm in the test macros) caps the step in World and helium,
   so even far from walls there is at least one round of queries per mm of flight.

So **total time ≈ (number of steps and chords) × (cost of one query on each solid involved)**. The first
factor is set by physics, step limits and field accuracy. The second depends only on how each solid is built:

| Solid type | Cost of one query |
|---|---|
| Primitive (`G4Box`, `G4Tubs`, `G4Cons`, polycone, `xtru`, ...) | closed form, ~10 ns |
| `G4UnionSolid` / `G4SubtractionSolid` / `G4IntersectionSolid` | asks **both** children, recursively: at least linear in the number of leaves. `DistanceToIn` of a subtraction walks the ray in and out of the subtracted part, so a ray crossing several internal sub-surfaces pays the subtree cost several times. Unions keep a cached bounding box for a quick reject, which helps only when the point is *outside* the part. |
| `G4MultiUnion` | voxelized internally (`G4Voxelizer`; the GDML reader calls `Voxelize()`, `G4GDMLReadSolids.cc:942`): only the components near the point are asked. Roughly independent of the number of components. |
| `G4TessellatedSolid` | also voxelized: thousands of facets are fine (`EtchingFoil`, 7660 facets). |

### Why it matters here

- The box cavity is **subtracted** from `Enclosure`. A neutron in the cavity is therefore in **World**
  (in the headspace above the helium) or in **`HeliumEndUnit`** (below the level), not inside a
  "cavity volume". In World inside the box's bounding box, `Enclosure` is a candidate in every query,
  and every query runs through its whole 97-leaf, 18-deep tree. Measured: `DistanceToIn` ~788× and
  `Inside` ~19× a plain box (Part 2, "Is tracking (not just vis) meaningfully slower ...").
- Below the helium level the current volume is `HeliumEndUnit`. `Enclosure` is then *not* queried, but
  `HeliumEndUnit`'s own `DistanceToOut` is: a 17-deep union chain (the same cavity cutter) intersected
  with the level box. Stored neutrons spend most of their time there, so **this is probably the
  dominant cost in the box** (not measured yet).
- In the extraction, `Elbow1` and `ExitElbow` are queried by every neutron passing through the conduit.
- Accuracy is not affected: deep trees are slow, not wrong. They are also harder to debug and cannot
  be meshed for vis (1.5).

### Inventory of the tracked solids (from the GDML files, 2026-12-14)

"Leaves" = primitives evaluated per query of the whole solid (reused primitives counted each time); "depth"
= longest chain of nested Boolean nodes.

| Volume | Leaves | Depth | Structure now | Possible flatter structure (same surfaces) |
|---|---|---|---|---|
| `Enclosure` | 97 (59 tube, 24 cone, 10 box, 4 sphere) | 18 | (body: 15 leaves, 7 nested unions) − (cavity: 16 leaves, 15 nested unions) − `bore56` − holes (`G4MultiUnion`, 65) | body as one `G4MultiUnion` (8 pieces) − **one** `G4MultiUnion` of all cutters (16 cavity pieces + `bore56` + 65 holes): depth 2 |
| `HeliumEndUnit` | 18 | 17 | (cavity chain ∩ z-clip box) ∪ flange-bore polycone, then ∩ level box (C++) | `G4MultiUnion` of the cavity pieces and the polycone, then the two box intersections: depth ~3 |
| `Elbow1`, `ExitElbow` | 51 each | 11 | cube − 8 nested box cuts (notch ×2, corner cut ×4, lug cut ×2; same solids reused) ∪ 2 polycones − `G4MultiUnion` (40 cutters) | move the 8 box cuts into the existing cutter `G4MultiUnion`: (cube ∪ 2 polycones) − `G4MultiUnion`(48): depth 2 |
| `ExitTube`, `BlindFlange_1..3`, `DrilledFlange` | 13–19 | 2 | polycone − `G4MultiUnion` | already fine |
| `PressureFlange` | 17 | 2 | polycone − `G4MultiUnion` (16 holes) | already fine |
| `ExitWindow`, `GeWindow_1..3`, `PerforatedWindow`, `Tube2`, `EntranceChamber`, `HeliumConverter`, C++ guides | 1 | 0 | single primitive | optimal |
| `EtchingFoil` | 1 (7660 facets) | 0 | tessellated, voxelized | fine |

### The possible restructuring and why accuracy would not change

**A. Flatten the Boolean chains into `G4MultiUnion`s (preferred).** A union is the same set of points
however it is grouped, so every surface keeps the same primitive and the same numbers. Overlapping
components (the R10 blends overlap the pocket boxes on purpose) are allowed in a `G4MultiUnion`. Where:
`make_gdml.cavity()` (shared by `make_gdml.py` and `make_helium_gdml.py`, so one change fixes both
`Enclosure` and `HeliumEndUnit`), `make_gdml.enclosure()` for the body and the cutters, and
`gdml_generators/extraction/` (`g4csg.py`, `parts.py`) for the elbows. `UCNMaterialBoundary2` is not touched.

**B. A vacuum "headspace" volume in the cavity above the helium (only if profiling says so).** Same
idea as `HeliumEndUnit`: cavity cutter ∩ (above the level), placed in World next to `Enclosure`. Then a
neutron in the headspace queries only that solid, not the `Enclosure` tree. Notes:
- It cannot be a daughter *of* `Enclosure`: the cavity opens through the back boss, the front face and
  the top port, and a daughter must lie inside its mother.
- Accuracy: same surfaces. With World's material (`fVacuum`) on both sides, its own boundaries are
  ignored by the physics (`UCNMaterialBoundary2.cc:1275`, `Material1 == Material2`); the only name
  checks there are for `DownwardTubeempty` (not placed).
- `Valve` and the lower part of `Rod` sit in that space today (World daughters). They would have to
  become daughters of the headspace volume (`Rod` split at the cavity roof), for every `/det/valveheight`.
- Gain is limited to the ~36 mm headspace, so do A first and measure.

**C. Tessellated mesh: not recommended.** Fast, but the R10 blends and the 4° cone would become
faceted, which changes UCN reflection angles (same concern as the flange fillets, 1.7).

**Checks after A or B (before any production run):**
1. Same points: sample ~10⁶ random points in the bounding box and compare `Inside()` of the old and
   new solids. They must agree everywhere except within tolerance of a surface. Also compare
   `DistanceToIn/Out` on random rays (as in the `G4Torus` test, 1.8).
2. Speed: repeat the 200k-call `Inside`/`DistanceToIn` timing (Part 2) on old and new solids, plus a
   test with points *inside the cavity* (the case that matters, not covered by that table).
3. Overlaps: `/geometry/test/run` and `helium_check/vol_overlap.cc` (1.10).
4. Physics: the same macro on old and new geometry, compared **statistically**: end-code fractions and
   stored spectrum (as in the storage benchmark, Part 2). Not track by track: tiny floating-point
   differences change individual trajectories even with the same seed.

### How to diagnose with a simulation

Start from the storage macro (`build_new_box/test_storage_tA30.mac`) and shorten it. Copy it, change
the output paths to a new directory (create it first), and use `/run/beamOn 50` and `/mat/maxGlobalTime 2`
(and `/gun/tA 2`).

**1. Is it slow, and how slow?** `time ./ExUCN short.mac > short.log`. With `/run/verbose 1` in the
macro, the end of the run also prints ` Run terminated.` / `Run Summary` with the user and real time. Divide by the number of neutrons and the simulated
time to get CPU time per neutron per second of storage. Scale that to a production run (e.g. tA ~1000 s)
before deciding anything.

**2. Where does the time go?** A call-graph profile:
```
valgrind --tool=callgrind --callgrind-out-file=cg.out ./ExUCN short.mac
callgrind_annotate --inclusive=yes cg.out | head -60
```
callgrind runs ~50× slower, so use ~10–20 neutrons and 1–2 s. Look at the inclusive share of
`G4Navigator::ComputeStep`, `G4PropagatorInField::ComputeStep` / `G4ChordFinder`,
`G4UnionSolid::*`, `G4SubtractionSolid::DistanceToIn`, `G4IntersectionSolid::*`, `G4MultiUnion::*`,
against `UCNMaterialBoundary2::PostStepDoIt` and the output writing. If the Boolean solid functions
dominate, A is worth doing. If the chord finder dominates, the cost is mainly the 10 nm field accuracy,
and restructuring the solids will not help much. Function names show up in a release build; line-level
detail needs a `RelWithDebInfo` build of Geant4 and ExUCN. `perf record -g` is ~100× cheaper, but
needs `kernel.perf_event_paranoid` ≤ 2 (it is 4 on this machine, so an admin has to change it).

**3. Where do the neutrons spend their steps?** Add `/tracking/verbose 1` to the short macro, with
**only ~5 neutrons and ~1 s** (it prints every step), and count steps by post-step volume (the
second-to-last column, `NextVolu`; the last is the process):
```
./ExUCN verbose.mac > verbose.log
awk '$1 ~ /^[0-9]+$/ && NF > 8 {print $(NF-1)}' verbose.log | sort | uniq -c | sort -rn | head
```
Many steps in `HeliumEndUnit` → its union chain is the cost. Many steps in `World` while the neutron is
inside the box → the `Enclosure` tree is the cost.

**4. Is the navigation correct?** Check the log of every run (not just the short one):
```
grep -c "GeomNav1002" run.log    # stuck track / no progress in field: geometry or tolerance problem
grep -c "GeomNav0003" run.log    # fatal propagation error
grep -A3 "looping particles" run.log   # Transportation statistics at the end of the run
```
`GeomNav1002` near Boolean seams or coincident surfaces (helium ↔ walls) are the warning sign.
Physics checks: energy conservation `KE + U + m g y` along a track, from the helium log
(`HeLogLine`, START line); and the end-code mix in `output.txt` (13000 stored, wall losses, decays, ...).

# Part 2 — Work log (chronological; superseded statements kept, corrections follow them)

This tracks the work to bring the CAD-accurate converter end-unit
enclosure + exit window (`ucn_gdml_integration.zip`, task spec in
`GDML_INTEGRATION_TASK.md` after unzipping) into `ExUCNDetectorConstruction`,
as a replacement candidate for the old `CubeConverter`/`Converterplug2`
placeholder box. (The `// --- NEW ...` marker comments mentioned in this log were removed when the
code was reorganised on 2026-12-06; see 1.0, "Code layout".)

## What's been done

- Added `enclosure_plus_window.gdml` to the `ucn/` source directory (same
  convention as the existing `etching_foil.gdml`; read at runtime via
  `../ucn/enclosure_plus_window.gdml`, no CMake changes needed).
- `include/ExUCNDetectorConstruction.hh`: added `EnclosureMaterial` /
  `WindowMaterial` members.
- `src/ExUCNDetectorConstruction.cc`:
  - `EnclosureMaterial = GuideMaterial4` — the enclosure is DLC-coated
    hardware (per instruction), so it reuses GuideMaterial4's existing UCN
    MPT as-is, same as Cube1/Cube2. **We deliberately do not create or attach
    a separate MPT for it** — doing so would have overwritten GuideMaterial4's
    table for Cube1/Cube2 too, since they share the same material pointer.
  - `WindowMaterial` = the (previously unused) `Beryllium` material already
    defined in `DefineMaterials()`. Given a **placeholder** UCN MPT
    (FERMIPOT=252 neV literature value, LOSS/DIFFUSION placeholders) —
    printed to `G4cout` at startup as a reminder.
  - Parses `enclosure_plus_window.gdml`, reads the `Enclosure`/`ExitWindow`
    daughter offsets programmatically from the GDML world (not hardcoded),
    and places both with **identity rotation** — the part frame (z=beam
    axis, y=up) already matches this world location, so no rotation is
    needed — at `partOrigin = (-sideoffset-2*cubesizehalf, -tiefe, 8)`.
    That origin was derived so the back boss meets the converter tube's near
    face and the window ends up where `Converterplug2` sits, facing the same
    way as the converter plugs.
  - Added **alongside** the existing `CubeConverter`/`Converterplug2` —
    nothing removed yet (overlaps against those two are expected and show up
    in the overlap check).
  - Resized/repositioned `DownwardTube` (70 mm → 28 mm radius, bottom end
    only) so it now meets the enclosure's 56 mm port instead of dead-ending
    at the old cube's top face.
- Added `make_gdml.py` itself to the repo (the generator script / source of
  truth from the task zip) so the GDML can be regenerated rather than
  hand-edited, per its own instructions.

## Visualizer went black: root cause and fix

Symptom: the interactive viewer ran the sim fine but showed nothing (black)
once the Enclosure was added. Root cause, confirmed by direct measurement
(isolated `GetPolyhedron()` calls, i.e. the triangulated mesh Geant4's
viewer needs before it can draw a solid -- outside the vis manager/Qt
entirely, so this isn't a display/X11/driver issue):

- `ExitWindow` solid: **0.037 s** to mesh. Fine.
- `Enclosure` solid: **did not finish in 60 s, 90 s, or 120 s** of dedicated
  testing. The real Enclosure is a chain of ~30-40 nested boolean operations
  (intersections for the outer body, unions for flanges/tabs/pocket, a final
  subtraction of a 65-piece `G4MultiUnion` for the small bolt/tap holes).
  Geant4's boolean-polyhedron algorithm (`HepPolyhedronProcessor`) combines
  these by clipping polygon meshes together step by step and blows up badly
  at this depth. Navigation (tracking, overlap checks) uses a completely
  different, much cheaper code path (`Inside()`/`DistanceToIn()` directly on
  the analytic solid tree), which is why the simulation itself runs and
  overlap-checks worked despite this.
- Bisection (building the cavity shape up one boolean op at a time and timing
  each stage) pinned the failure down further: the bore cone + 3 stepped
  pocket boxes + 56 mm bore (4 ops, no rounded corners) mesh in **0.65 ms**.
  Adding the small R10 corner-blend pieces (corner tubes/spheres that round
  off the pocket's edges) is what triggers it -- starting around the second
  such piece, `GetPolyhedron()` logs `BooleanProcessor: corrupted input
  polyhedron` / `BooleanProcessor::createPolyhedron : too many edges` and
  then hangs. This looks like a `HepPolyhedronProcessor` robustness
  limitation with tangent corner-blend geometry, not something fixable from
  the GDML side.

Fix applied (`src/ExUCNDetectorConstruction.cc`):
- The real `Enclosure` logical volume is marked `SetVisibility(false)`.
  Geant4's default view parameters have `fCulling = fCullInvisible = true`
  (`G4ViewParameters.cc`), so the standard traversal skips drawing it
  entirely -- confirmed by reading `G4PhysicalVolumeModel::DescribeAndDescend`
  -- which means it never attempts the expensive mesh. This has **no effect
  on navigation/tracking**, only on what the viewer tries to draw.
- A new, fast, vis-only stand-in is shown instead:
  `make_enclosure_cavity_vis.py` generates `enclosure_cavity_visonly.gdml` --
  the bore cone + 3 pocket boxes + 56 mm bore (the 4-op shape above),
  re-using make_gdml.py's own numbers (literally copied from its
  `enclosure()` function, not retyped) so they can't drift. It's placed at
  the same `enclosurePartOrigin` as the real Enclosure/Window. Material is
  `fVacuum` (that volume genuinely is empty space in the real design), and
  since the omitted corner-blend pieces only ever *add* hollow space, this
  proxy is a strict subset of the real cavity and cannot stick out into real
  Enclosure wall material.
- One new (expected, minor) overlap: `EnclosureCavityVisOnly` vs.
  `DownwardTube`, by about 9 mm. This is because the 56 mm bore "cutting
  tool" tube in make_gdml.py is deliberately over-long (same padding
  convention used throughout that script to avoid coplanar faces), and our
  proxy reuses that same tube as *hollow space* rather than as a cutter.
  Harmless for a vis-only volume; not worth chasing with a made-up trim
  number.
- `/run/beamOn`-driven crashes were checked too: with `/run/initialize` only,
  the process segfaults **after** full shutdown (`Deleted UImanager`, i.e.
  during static teardown), reproduced identically on the unmodified baseline
  code in the same container -- pre-existing, unrelated to this work.

Still outstanding: an actual look at the real interactive Qt/OpenGL viewer by
the user -- the offscreen driver (`TSG_OFFSCREEN`) available in this
environment crashes immediately regardless of geometry (reproduced on
baseline too), so it couldn't be used to double-check the live viewer
end-to-end. The fix above is verified at the level of "the expensive step is
skipped and the proxy meshes fast," not "the actual Qt window now shows
something," though the former almost certainly implies the latter.

## Inspecting the geometry when the interactive viewer isn't enough

The interactive viewer is hard to read for this part (cluttered with the
rest of the beamline, and the real Enclosure is hidden from it for the
reason above). Two alternatives, both added to the repo:

- **Cross-section slices** (`inspect_enclosure_sections.cc` + `raw_to_png.py`):
  samples point-containment directly on the real `Enclosure`/`ExitWindow`
  solids read out of `enclosure_plus_window.gdml` -- the same `Inside()`
  query used for tracking, not a mesh/render -- on a 2D grid, and writes the
  result as a PNG (hand-rolled writer, stdlib `zlib` only; no PIL/matplotlib
  in this container). Fast (full grids in well under a second) and
  authoritative, since it's the real CAD solid, not the simplified vis-only
  proxy. Three slices were generated as a first check (X-Z through body
  centre, X-Y through the bore axis, Y-Z through the bore's symmetry plane)
  and matched the expected CAD shape (outer wall profile, conical bore taper,
  window position) -- published as an artifact for a visual sanity check,
  not committed as images in the repo (regenerate instead of committing
  renders).
- **ROOT import** was also tried (`TGeoManager::Import` on the GDML, available
  since this environment's apptainer image bundles ROOT): works, but ROOT's
  GDML reader doesn't support `<multiUnion>`, so it needs the
  `--no-multiunion` variant from `make_gdml.py`, and its default wireframe
  `Draw()` renders every primitive's own wireframe rather than the boolean
  result (cluttered); its `Raytrace()`/`SetVisRaytrace()` path didn't produce
  visible output in batch mode in the time spent on it. Not pursued further
  since the slice approach above was already sufficient and didn't need the
  multiUnion workaround.

## Surface normal / boolean-seam sanity check

Boolean CSG combination (union/subtraction of ~30-40 primitives for the
Enclosure) can in principle leave behind defects at the seams between
primitives: an inverted/inconsistent surface normal (which would make UCN
reflect the wrong way at that patch), or a "double surface" -- two
near-coincident faces left where two primitives were meant to meet exactly
(a risk `make_gdml.py`'s own `EPS` padding comment calls out directly). Both
are checked by `inspect_enclosure_normals.cc`:

- Marches rays along +X/+Y/+Z through a ~1mm-pitch grid spanning each
  solid's bounding box, using the standard alternating
  `DistanceToIn`/`DistanceToOut` technique to find every surface crossing
  (same analytic, mesh-free solid queries as everything else in this
  section -- `SurfaceNormal()` is just as cheap as `Inside()`).
- At every crossing: a **push test** (`p + eps*n` must read Outside, `p -
  eps*n` must not) catches inverted/broken normals regardless of surface
  orientation; consecutive crossings closer than 0.02mm on the same ray are
  flagged as possible **double surfaces**.
- Classifies each normal as axis-aligned-flat (within 0.036° of +-X/Y/Z --
  expected for the box-built walls/flanges/tabs/pocket) or "other" (expected
  for the conical bore and every cylindrical hole/fillet), just to sanity
  check the flat/curved split looks like the real part (roughly
  45%/55% for the Enclosure, 90%/10% for the mostly-flat window -- both
  plausible given how much of the Enclosure's envelope is itself
  cylindrical: the R82 body and R85 flanges, not just the small holes).

Result, at 326,014 crossings sampled on Enclosure and 91,972 on ExitWindow
(runs in ~3 seconds): **zero inconsistent normals, zero double surfaces**,
on either solid. No evidence of boolean-seam defects from how the primitives
combine.

A visual companion, `inspect_enclosure_normal_overlay.cc` + `overlay_normals.py`,
draws the same kind of arrow on top of the three primary cross-section images
(the centre slice of each sweep) so this can be eyeballed directly rather
than taken only on the numeric result -- every arrow should point away from
the fill colour into the white "outside" region, with no flipped or doubled
arrows at a seam. All three (414/384/456 sampled normals respectively) show
clean, consistently outward-pointing arrows, including at the rounded
back-boss feet, the pocket's corner fillets, and where the conical bore meets
the back boss. Included in the published artifact alongside the cross-sections.

## Mesh granularity on curved surfaces

The real Enclosure can't be meshed as a whole, but every individual curved
*primitive* (before boolean combination) meshes instantly, so
`inspect_mesh_granularity.cc` builds a standalone `G4Tubs` for each distinct
radius in the part and reads `G4Polyhedron` directly (not a hand-derived
formula) to see exactly what Geant4 would do to that curve if it could mesh
the whole thing. Default is a 24-sided polygon per full circle
(`G4Polyhedron::fNumberOfRotationSteps`), vertices exactly on the true
circle, edges bowing inward between vertices by a sagitta of a constant
**0.856% of R** (confirmed empirically, same ratio at every radius checked):

| Feature | R (mm) | Sagitta (mm) |
|---|---|---|
| Outer body | 82 | 0.702 |
| Flange | 85 | 0.727 |
| Back boss | 47.5 | 0.406 |
| Bore @ Z=-50 | 39.6 | 0.339 |
| 56mm port | 28 | 0.240 |
| Pocket fillet | 10 | 0.086 |
| Bolt hole (large) | 2.75 | 0.024 |
| Bolt hole (small) | 1.25 | 0.011 |

`inspect_mesh_granularity_zoom.cc` + `overlay_granularity.py` render a tight,
high-resolution (24px/mm vs. the gallery's 6px/mm) crop showing the real facet
polygon drawn directly on top of the true analytic boundary -- the gap is
invisible at normal gallery zoom (sub-mm) but clearly visible once zoomed in.
Included in the published artifact. Worth knowing if the big R82/R85 surfaces
(~0.7mm undersize at default settings) matter for whatever a future mesh
export gets used for -- increase `/vis/viewer/set/lineSegmentsPerCircle` for
a finer approximation, at the cost of making the already-slow full-solid
polyhedron computation (see above) even slower.

## Is tracking (not just vis) meaningfully slower through the real Enclosure?

Measured directly (`Inside()`/`DistanceToIn()`, 200k calls, release build),
comparing the real Enclosure solid to a plain reference box of similar size:

| | SimpleBox (ref) | Enclosure | ratio |
|---|---|---|---|
| `Inside()` | 0.0056 us/call | 0.107 us/call | ~19x |
| `DistanceToIn()` | 0.0113 us/call | 8.89 us/call | ~788x |

In absolute terms this is still fast (single-digit microseconds), so it
won't show up as a global slowdown for most of the simulation -- but it's
not free either, and this specific volume is the UCN storage/converter
end-unit box, where real tracks are expected to bounce off its (DLC-coated)
walls many times. If a track spends a lot of its lifetime specifically
navigating within/against this volume's boundary (plausible given it's a
containment volume, combined with the sim's already very small step limits),
this ~800x per-call factor could add up to a real, measurable cost over a
production run, even though it didn't dominate the short tests done so far.
Worth profiling explicitly before relying on long production runs through
this geometry.

## Verification done

Built and run against the lab's Geant4 11.3.2 apptainer image
(`/data0/husain/geant4/geant4-11.3.2-ubuntu24.04.sif`):

- Clean build, no errors.
- GDML loads without errors.
- `GetCubicVolume()`: Enclosure 410971 mm³ vs SolidWorks reference
  410284 mm³ (0.17%); Window 12811.4 mm³ vs 12813 mm³ (0.01%) — both within
  tolerance, confirming the GDML read and placement math are correct.
  - CORRECTION (2026-11-24): 410971 was `GetCubicVolume()`'s Monte Carlo estimate (~0.3 % scatter). The
    ray-cast volume is **409393 mm³**, which is the STEP solid's own volume (`endunit_check/`). The
    "SolidWorks 410284" belongs to the first handoff model with the top port at R28; with R28 put back
    the GDML gives 410279. See 1.9.
- Overlap check: only against `CubeConvertre`/`Converterplug2`, as expected
  since those weren't removed.
- Confirmed (by also building the unmodified baseline code) that the slow
  single-event tracking under `/run/beamOn 1` is **pre-existing** behaviour
  (tiny step/field tolerances), not caused by this change.
- Confirmed GuideMaterial4's real MPT (optpot4/eta4/diff4, used by
  Cube1/Cube2) is untouched by the enclosure material assignment.

Not yet done: visual inspection in the actual vis macro (user to review).

## TODO / open items

- [ ] **Reconcile GDML's own embedded materials.** Both
  `enclosure_plus_window.gdml` and (now also) `enclosure_cavity_visonly.gdml`
  define their own `EN_AW_5083`, `Beryllium`, and `Vacuum` materials (see
  `make_gdml.py`'s shared `MATERIALS` string, included in every file it
  writes regardless of which materials that file's volumes actually use). We
  ignore `EN_AW_5083` entirely (enclosure uses GuideMaterial4) and override
  the GDML's own `Beryllium`/`Vacuum` via `SetMaterial()`. This produces
  harmless `G4Material WARNING: duplicate name of material ...` warnings at
  startup (multiple distinct `G4Material` objects sharing names across the
  two GDML parses and the project's own materials; only the ones we
  explicitly assign are actually referenced). Decide whether this needs
  cleaning up — not functionally broken, just noisy, and will get noisier if
  more GDML files are added this way.
- [ ] **Confirm/measure Beryllium window UCN parameters.** FERMIPOT/LOSS/
  DIFFUSION are literature-placeholder values, clearly marked in code and
  flagged via `G4cout` at startup. Needs real numbers.
- [ ] **Decide when to retire `CubeConverter`/`Converterplug2`.** They're
  still in the geometry for side-by-side visual comparison. Removing them
  will also remove the overlap warnings against the new Enclosure/Window/
  cavity-vis-proxy.
- [ ] **Vis review.** User to actually look at the real interactive viewer
  now that the black-screen hang is fixed (Enclosure hidden from vis, fast
  cavity proxy shown instead) and confirm position/orientation looks right.
- [ ] **Profile navigation cost through the real Enclosure under production
  conditions** (see timing table above) -- per-call overhead is ~19x
  (`Inside`) to ~788x (`DistanceToIn`) a simple box, still sub-10us/call in
  isolation, but this is the UCN containment volume where many wall bounces
  are expected; worth checking it doesn't dominate a long run.
- [ ] **Pre-existing, unrelated:** `src/ExUCNPrimaryGeneratorAction_copy.cc`
  was an untracked exact duplicate of `ExUCNPrimaryGeneratorAction.cc` that
  broke the link via the CMake glob -- deleted per user confirmation
  (2026-11-06). Flagging here in case another copy reappears.
- [ ] Consider exposing `enclosurePartOrigin` via `G4GenericMessenger` (like
  the other `SetPropertyN` UI commands) once the placement is confirmed and
  this stops being a side-by-side comparison, so it's tunable without
  recompiling.
- [ ] No tapered transition piece was added between `DownwardTube`'s new
  28 mm radius and whatever feeds it from above — confirm that's acceptable
  or whether a conical adapter is needed.
- [ ] If Geant4's `HepPolyhedronProcessor` bug (see above) ever gets fixed
  upstream, or if the real Enclosure's visualization is needed at full
  fidelity for some other purpose, revisit hiding it from vis.

## Splitting the Enclosure into two volumes (two materials)

`make_gdml.py --split=...` additionally writes an assembly where the Enclosure
is split about a plane into two logical volumes, `EnclosurePos` (+normal side)
and `EnclosureNeg` (-normal side), plus the unchanged `ExitWindow`. Both are
placed at the same offset as the unsplit `Enclosure`, so the existing placement
code works per half unchanged. The default outputs are unaffected
(byte-identical when `--split` isn't given).

    python3 make_gdml.py --split=z:0                    # plane z=0, normal +z  -> enclosure_plus_window_split_z0.gdml
    python3 make_gdml.py --split=nx,ny,nz,px,py,pz      # any plane, normal n through point p -> ..._split_plane.gdml

Coordinates are the part frame (z = beam axis, y = up, origin = bore axis).
How it works: one large half-space box; `EnclosurePos = Enclosure ∩ box`,
`EnclosureNeg = Enclosure − box`. Because both halves use the same box they
are exactly complementary (no gap, no overlap). That holds even for oblique
planes. The split booleans are written at full precision, so the plane sits
where you asked.

Verified with `inspect_enclosure_split.cc` (Geant4 11.3.2) for z=0, y=24,
x=0 and three oblique planes. With 2M random points per plane: zero points
in both halves and zero points in the wrong half. Every sampled cut-face
point reads `kSurface` on both halves, with opposite outward normals.
`GetCubicVolume` of the halves sums to the original within its MC-estimate
noise (<0.6%).

Notes for using it in the sim:
- Each half needs its **own `G4Material`** if it's to have different UCN
  properties, since the MPT lives on the material. Don't give a second
  half a different MPT on `GuideMaterial4`, because that would also change
  Cube1/Cube2.
- The cut face is an internal boundary between two solid volumes. UCN
  below both Fermi potentials never reach it. They only see the cavity
  surfaces, now split into two patches with the respective materials.
- Avoid planes that coincide with an existing face of the part (for example
  z=-49, the pocket back wall, or x=±49): coplanar faces are exactly what
  make_gdml.py's EPS padding is there to avoid.
- Each half is one boolean level deeper than the original. It remains hidden
  from vis, for the same reason as before. Navigation cost per half should be
  similar to the unsplit solid, but this hasn't been measured.
- Not yet wired into ExUCNDetectorConstruction.cc. That needs the plane and
  the second material decided first.

## 2026-11-17: pressure flange, bore fix, converter tube, placement bug

Source: `ucn_gdml_package.zip` (+ `STEP.zip`). Of the package, only the flange was new:
its `enclosure_plus_window.gdml` was byte-identical to ours and its `make_gdml.py` older
(no `--split`), so neither was copied.

**Pressure flange** (`build_flange_gdml.py` -> `flange_polycone.gdml`, LV `Flange`, PV `PressureFlange`)
- The package's flange GDML/generator was wrong and is replaced: (1) the conical bore lip
  between Cone A and Cone B was missing for z in [-1.10, 1.40] and the groove next to it filled
  instead (UCN-facing lip inverted there), (2) bolt holes placed in the wrong plane (mostly
  missing the part), (3) 17 holes instead of the STEP's 16 at 22.5 deg. Its quoted volume did
  not describe the file it shipped.
- New generator: exact STEP cross-section (cones, cylinders, planes, all three fillets T1-T3,
  numbers read from the STEP to 1e-10 mm) as one `genericPolycone`, minus a multiUnion of 16
  countersunk holes. Analytic volume 9487.01 vs OCC 9487.32 mm^3 (-0.003%).
- Placement from `Hepworth_UCNbox_flange_window.STEP` (units are INCHES, not metres as the
  handoff said): flange origin at enclosure part frame (0,0,-60.8973798987), no rotation in the
  GDML frame (the handoff's suggested rotateX(90) applies only to the raw STEP frame). Its face
  then lies exactly on the back boss (z=-58), coaxial, R47.5 matching the boss.
- Material `FlangeSteel_PLACEHOLDER` (own G4Material) with PLACEHOLDER MPT: FERMIPOT 185 neV,
  LOSS 1e-4, DIFFUSION 0.02, SCATCS tag 7. Alloy/values to be confirmed.

**56 mm port bore**: STEP has R28.375 (dia 56.75). `make_gdml.py` now has `R_BORE56 = 28.375`
(was 28); `DownwardTube` rMax 28 -> 28.375 mm.

**Converter tube**: r 37.2..37.4 mm (`converterRadius` 37.2 default and in `vis.mac`,
`converterWall` 0.2), was 37.5..150. Its near end sits on the flange's Cone B where Cone B's
radius equals the tube's inner radius: flange-local z=-1.92686, world z=-54.8242 (computed from
`converterRadius`, warning printed if outside the straight part of Cone B). Length unchanged;
tube and `Converterplug1` move back with the seat.
- Physics note: UCN above the tube material's Fermi potential now cross a 0.2 mm wall into the
  world vacuum, instead of entering a 112 mm thick shell.

**Placement bug (pre-existing, fixed)**: the GDML world LV was called `"World"`, same as the
sim's world, and Geant4 resolves GDML volumes by name (first match). `GetWorldVolume()` therefore
returned the sim's own world: the Enclosure/ExitWindow/cavity-proxy offsets came out (0,0,0) on
the first build, and on the second build (`/run/reinitializeGeometry` in `vis.mac`, i.e. the
geometry actually used for runs) they came out as the first build's placement, putting all three at
(-700,-572,16), ~350 mm from the converter. `make_gdml.py` now names the world `<file>_World`, and
`Construct()` aborts (UCNGDML001/002) if the offsets aren't found. Correct world placements, same
on both builds: Enclosure (-350,-262,6.5), ExitWindow (-350,-246,57.5), proxy (-350,-286,3.5),
flange (-350,-286,-52.8974).

**Cavity vis proxy (pre-existing, fixed)**: its 56 mm bore was rotated onto x instead of y
(`ROT_X_AXIS`), and its cutter padding made it overlap ~90% of the Be window, the new flange's
lip and DownwardTube. Trimmed to z=-58..49, port y<=106. Its step limit was the 1 um
`smallstepLimit` across the whole cavity; now the world's `stepLimit`.

**Verification** (`inspect_flange_assembly.cc`, Geant4 11.3.2; and `/geometry/test/run` in the sim):
no overlaps between Enclosure, ExitWindow, proxy, flange and converter tube (MC interior + G4
surface sampling; only nm-level coincident-surface contacts); flange face on z=-58 with no gap;
tube end touches Cone B on a line; lip solid / groove empty / bore open / 16 holes open; flange
GetPolyhedron 0.3 s (vis OK). Sim: remaining overlaps at the end unit are only with the
`CubeConvertre`/`Converterplug2` placeholders. 5-event smoke run tracks without navigation errors.

Open items added:
- [ ] Gap at the port: the enclosure's outer surface (R82 about y=24) drops to y=100.9 at the
      bore's sides, but DownwardTube (solid rod, rMin=0) starts flat at y=106, so between y~100.9
      and 106 the bore is open sideways to the world. Fix if needed: start DownwardTube at
      y<=100.9 (it stays inside the bore, R28.375) and trim the proxy's bore to match.
- [ ] Be window MPT uses SCATCS 1, same tag as GuideMaterial1 (only matters if the tag is used again).
- [ ] Gun births span z in [-L, -10] mm hard-coded relative to world 0, so some start in the
      enclosure bore beyond the converter tube's end (-54.8). Pre-existing behaviour.

### Follow-up (same day)
- Converter tube moved BACK to its original position (near end z=-50, far end -3050, plug1
  unchanged) because the primary generator's spawn volume is tied to it; it keeps r 37.2..37.4.
  The end-unit parts are to be shifted instead: the flange's Cone B seat for r=37.2 is at
  z=-54.8242, so flange + enclosure + window need +4.8242 mm in z (`enclosurePartOrigin.z`
  8 -> 12.8242). Until then the sim reports Convertre x PressureFlange (~0.1-0.16 mm), the
  only overlap left at the end unit. Construct() prints the required shift.
- `CubeConvertre` and `Converterplug2` (old UCN-box placeholders) commented out.
- `EnclosureCavityVisOnly` no longer placed (`placeEnclosureVisProxy = false`): it was a real
  vacuum volume that neutrons entered, and UCNMaterialBoundary2 keys logic on volume names.
- Note: the port axis is at world z = enclosurePartOrigin.z (8, 12.82 after the shift) while
  DownwardTube sits at z = longzero = 0, i.e. already 8 mm off-axis.
- Fixed "G4GenericPolycone::Create() ... R/Z segments cross !" for the flange in the LEPP
  11.3.2 container (`geant4-11.3-release-lepp-root-...sif`; the plain 11.3.2 image loaded it).
  `G4ReduciblePolygon::CrossesItself(1e-100)` also tests the first segment against the closing
  one, which share the start vertex; the old outline was clockwise (Geant4 reverses it) and
  then started between two nearly collinear fillet chords, so round-off (build dependent) gave a
  false crossing. `build_flange_gdml.py` now writes the outline counter-clockwise starting at
  the square corner (R47.5, face z), where that test is exactly 0. Verified: flange loads and the
  full sim geometry builds in both containers.
- Vis fixes (Qt viewer printed "Polyhedron not available for u_137 ... ExitWindow", then
  "No G4Polyhedron for displaced solid" for the flange and segfaulted):
  - CORRECTION: earlier "window meshes in 0.037 s" (this file) and "flange GetPolyhedron 0.3 s"
    timed calls that returned nullptr; neither solid could be meshed, in either container.
  - ExitWindow is now ONE `<xtru>` (G4ExtrudedSolid, convex prism, 377 outline vertices, arc
    chords <= 1 um) instead of a union of boxes/tubes sharing the z faces. Volume 12812.82 mm^3.
    Its GDML daughter offset is now (0,0,49.5) (read by the C++, so the world placement is
    unchanged: same solid, same place).
  - Flange bolt cutter is one G4Polycone instead of a tube+cone union inside the multiUnion
    (G4MultiUnion cannot mesh boolean nodes).
  - Verified in the LEPP container: both mesh (window <1 ms, flange ~10 ms, holes present); a
    batch VRML2FILE /vis/drawVolume draws ExitWindow and PressureFlange with no polyhedron
    errors (only the known teardown segfault at exit). Overlap checks unchanged.
  - Beware when testing several GDML files in ONE process: GetVolume(name) returns the first
    volume of that name, so same-named volumes from later files are silently ignored.
- Enclosure body now visible (vis only): the real Enclosure still cannot be meshed (>120 s in
  the LEPP container too), so `ExUCNVisOnlyWorld` (G4VUserParallelWorld, registered in
  `ExUCN.cc`) places a drawable copy. NO G4ParallelWorldPhysics is registered, so tracking
  never sees it. `vis.mac` uses `/vis/drawVolume worlds` to draw it.
  - Source: `enclosure_body_visonly.gdml` from `make_gdml.py` (`enclosure(g, simplified=True)`):
    same body numbers, no R10 pocket blends and no small holes, split into 8 separate pieces
    (body, front flange, 2 front tabs, back flange, 2 back tabs, back boss), each minus the
    cavity and the port bore. As one union chain, meshing time grew ~7x per added part.
  - Pieces are forced to 24 segments/circle (`SetForceLineSegmentsPerCircle`): at vis.mac's
    100, BooleanProcessor failed or silently returned partial meshes for several pieces.
  - Placed at `GetEnclosurePartOrigin()`, so it follows the real Enclosure when that moves.
  - Verified: batch VRML draws all 8 pieces + window + flange with no polyhedron errors; 5-event
    smoke run tracks as before.

## 2026-11-22: window position check, end-unit viewing macro

**Window position.** Question: is the Be window inside the box or against the face? Answer: against
the outer front face (part z 49..50; world 57..58 vs box face at 57), as in reality. Checked against
`Hepworth_UCNbox_flange_window.STEP` (assembly, inches). Placements in that file: box at
(0.48215, 3.68816, 1.80596) in, axis (0,1,0), ref (1,0,0); window at (0.48215, 5.61730, 1.92407) in,
same orientation; flange at (0.48215, 1.29063, 1.80596) in, axis (0,0,1). With the box's frame
(part x → asm x, part z → asm y, part y → asm −z):
- flange − box = part z −60.897 mm: matches the model;
- window − box = part (0, −3.000, 49.000) mm: z matches, **y is 3 mm lower than the model**.
The window's own STEP part frame is the same as our generator's (mm; x ±49, y up to 93, z 0..1).
Kept (0,0,49) on design grounds (see 1.2); open item to confirm on the real part.

**`vis_endunit.mac`** (new): close-up view + printed extents, documented in 1.5. Found while testing:
- `/vis/touchable/dump` prints the polyhedron too; on `Enclosure` it hangs. Replaced by `showExtent`.
- TSG (default for plain `/vis/open` here) does cutaways as Boolean subtraction; fails on the
  `EnclosureBodyVisOnly_*` pieces (point-cloud fallback + `GeomSolids1001` warnings). Cut left
  commented out, for use with `/vis/open OGL`.
- RayTracer segfaults in ExUCN during the trace (before teardown). Not investigated.
- Geometry and placements unchanged today; no rebuild needed.

## 2026-11-22 (later): end unit aligned to the converter tube (item A)

- `enclosurePartOrigin.z` is now computed from the converter seat instead of hard-coded 8.0:
  `converterNearEndZ - flangeOffsetInPartFrame.z() - flangeSeatLocalZ` = -50 + 60.89738 + 1.92686
  = **12.82424** for `converterRadius` 37.2. The seat/flange constants were moved above the
  `enclosurePartOrigin` declaration; `flangeOrigin`/`converterSeatZ` are derived after it.
- Contact: concentric; the tube's inner edge touches Cone B (the groove's inner wall) at flange-local
  z = -1.92686, 0.82 mm below the groove mouth. Zero overlap by construction.
- Verified in the LEPP container (rebuilt `build_new_box`): both geometry builds print part origin
  (-350,-286,12.8242), Enclosure (-350,-262,11.3242), ExitWindow (-350,-286,62.3242), flange
  (-350,-286,-48.0731), required shift 0; `/geometry/test/run` OK for all end-unit volumes.
- `vis_endunit.mac` target point moved +5 mm in z to follow.
- Consequence for item B: the port axis is now 12.8 mm from `DownwardTube`'s axis (was 8).

## 2026-11-22 (later): converter seat check, extraction-shift survey

- Radius in use: `vis.mac` sets `/det/converterRadius 37.2` (before `/run/reinitializeGeometry`),
  same as the C++ default, so the drawn and tracked tube is r 37.2..37.4 (outer = inner + 0.2 wall).
- `plot_converter_seat.py` (new): the inner edge sits **on the slanted part of Cone B** (r 37.0068 to
  38.4099), 0.19 mm above its lower end (fillet T3) and 1.21 mm below the groove bottom; the tube end
  is 0.82 mm outside the groove mouth. 0 tube sample points inside the flange.
- Gun: spawn disc radius = converterRadius - 1.5, sampled in a box [-R, 72-R]. That box covers the
  disc only for converterRadius <= 37.5; larger radii clip the distribution. Fix before using r > 37.5.
- Shifting the extraction system in z (to put `DownwardTube` on the port axis, item B), survey only,
  nothing changed:
  - `longzero` is not a usable knob: it also places `Convertre`/`Converterplug1` (and so the end unit,
    via the seat), so changing it moves everything together.
  - Extraction placements that would need a common `extractionShiftZ`: Cube1, ConnectingTube, Cube2,
    DownwardTube, chopperfin1..10 (all via `longzero`); GuideIntoSource, GuidePV, GuideTorus,
    GuideLargec, Cone, GuideLarge, GuideLarge2, Det (via `sideoffset + 2*cubesizehalf` directly);
    Foil (40,0,350) and EtchingFoil frame (250.06,0,350) (hard-coded).
  - Physics is unchanged by a rigid z translation: gravity/helium logic use y; the foil is a
    hard-coded plane x > 250 in `UCNMaterialBoundary2.cc` (would matter for an x shift, not z);
    the kill plane is y < -3500; boundary logic keys on volume/material names (Det, Detector1/2).
  - Output files record world positions: z of extraction-side points would shift by the same
    amount; analysis cuts on z would need it.
  - Alternative: shift the converter side instead (Convertre, Converterplug1, the end unit and the
    gun's hard-coded z range) by -12.82 mm. Fewer placements, but touches the gun.
  - Also noticed: `UCNMaterialBoundary2` applies the 18.5 neV helium step on boundaries with
    `DownwardTubeempty`, but that volume is inside a commented-out block, so it never triggers.

## 2026-11-22 (later): UCN valve re-placed in the enclosure

- The old valve (and its rod) had been commented out since before this work (already in commit
  `901b605441`), and its position was tied to the old converter cube.
- New placement (`src/ExUCNDetectorConstruction.cc`, block `UCN valve, re-placed for the GDML
  enclosure`, after the enclosure placement): same disc (R30 × 5 mm, `GuideMaterial1`, step limit
  `stepLimit`), inside the cavity, concentric with the top port (part x=z=0), top face on the
  pocket's flat roof, part y = 90 (flat for |x| <= 36, z in [-39, 50]; the disc fits inside that).
  It covers the R28.375 port with a 1.625 mm rim. Position derived from `enclosurePartOrigin`.
- `/det/valveheight` redefined: offset of the valve's top face from the roof (0 = closed,
  negative = open, positive clamped to 0 with a warning). `vis.mac` changed from -18 to **0**
  (closed); messenger guidance updated.
- Startup check on the real Enclosure solid: at 4 points on the rim, 1 um above the roof is
  `inside`, 1 um below is `outside`, i.e. contact without gap or overlap.
- Verified (LEPP container, rebuilt): `/geometry/test/run` reports `Valve` OK; overlap reports are
  the same 10 pre-existing nm-scale ones as before.
- `plot_valve.py` (new): its enclosure description was checked against `G4VSolid::Inside` on the
  real GDML solid at 0.5 mm spacing on the three planes it draws (x=0, z=0, y=89.9): 0 mismatches
  outside exact-surface points (needed the 16 back-boss tapped holes to get there).
- With `DownwardTube` 12.82 mm off the port axis (item B), the port is not covered symmetrically
  above the valve: on the window side the port is open to the world between DownwardTube's edge
  and the port edge (see the top-view panel).

## 2026-11-22 (later): DownwardTube–enclosure gap measured

- Seen in `plot_valve.py` (panel 2, section z = 0): a small gap between the enclosure's top and
  `DownwardTube`'s bottom face. Size: gap(x) = 106 − 24 − sqrt(82² − x²): 0 at x = 0, **5.066 mm**
  at the tube's sides (|x| = 28.375); independent of z. Numerical check over the tube footprint:
  max 5.07 mm. Accepted for now (item C, 1.3).
- With the valve closed, distances above it: valve top (y 90) to `DownwardTube` bottom (y 106) is
  16 mm, through the port. The port is uncovered on the window side between part z 15.551 and
  28.375 (item B).

## 2026-11-22 (later): rod deferred, files staged

- Valve rod: confirmed not moved/placed; deferred by decision (see the open item in 1.7 for why and
  the plan).
- Staged for GitHub only the files needed to build and run (list in 1.7, "Git"); nothing committed.
  The three runtime GDML files were regenerated in a scratch directory and compared byte for byte
  with the ones staged: identical.

## 2026-11-22 (later): vis-only world breaks gravity

Question: does the vis-only enclosure body affect physics? Answer: **yes, badly.**

- A/B test: the normal build (A) against a copy built from the same source with only the
  `RegisterParallelWorld(...)` line in `ExUCN.cc` commented out (B). Same macro (`vis.mac` without
  `/vis` lines), same seed (`-r 12345`), 20 events, serial `G4RunManager`.
  - Each build reproduces itself exactly (A vs A, B vs B: identical energies and `output.txt`).
  - A vs B differ: same first energy, then diverge; `output.txt` 34 vs 40 lines.
- Cause: `/particle/process/dump` for neutrons shows `CoupledTransportation` in A and
  `Transportation` in B. Geant4 forces coupled transport whenever a parallel world is registered
  (`source/run/src/G4RunManagerKernel.cc:577`, `source/run/src/G4PhysicsListHelper.cc:208`), even
  without `G4ParallelWorldPhysics`.
- Effect, event 1 with `/tracking/verbose 1`, a neutron falling from y = -286 to the y = -3500
  kill plane without touching anything:
  - B: kinetic energy 2.27e-13 -> 5.57e-13 MeV (+330 neV for 3.2 m, i.e. m g h), parabolic path
    (midpoint 98 mm from the straight chord);
  - A: kinetic energy constant at 2.27e-13 MeV, straight path (5 mm, printout rounding).
  So with the parallel world, gravity is not applied. Root cause inside `G4CoupledTransportation`
  not pinned down (it has the same `fUseGravity`/`IsGravityActive` test as `G4Transportation`);
  the measured effect is unambiguous.
- Also expected under coupled transport (not separately tested): steps are cut at the vis-only
  body's surfaces, so step counts and random-number use change.
- Fix options (not applied):
  1. Do not register the parallel world for physics: e.g. only in interactive mode, or behind a
     switch. Interactive runs with the body drawn would still lack gravity.
  2. Keep it, but make the physics list add plain `G4Transportation` itself instead of calling the
     helper (override `ConstructProcess` in `ExUCNPhysicsList`), so the parallel navigator is never
     used by transport. Must then be re-verified with this A/B test (A must equal B bit for bit).
  3. Drop the vis-only body and live with the invisible real Enclosure (or the cut views/plots).
- Test files (scratch, not in the repo): `.../scratchpad/abtest/` (build_nopw, run dirs A/B/A2/B2/A3/B3).

## 2026-11-22 (later): -visbody switch (fix for the gravity problem)

- `ExUCN.cc`: new command-line option `-visbody 0|1` (default 0). The vis-only parallel world is
  registered only with 1, and then a banner warns that transport is `CoupledTransportation` with
  no gravity. Has to be a command-line option: parallel worlds must be registered before
  `runManager->Initialize()`, which runs before any macro. Usage text updated; `argc` limit 9 -> 11.
- Interactive mode is now "no `-m` macro given" instead of `argc == 1`; otherwise
  `ExUCN -visbody 1` would have had no UI session and crashed.
- Corrected the claims "not seen by tracking" / "never sees it" in `ExUCNVisOnlyWorld.{hh,cc}`,
  the startup message in `ExUCNDetectorConstruction.cc`, the `vis.mac` comment; `vis_endunit.mac`
  notes that the body needs `-visbody 1` (without it the colour lines print harmless errors).
- Verified (LEPP container, rebuilt `build_new_box`, same macro and seed as the A/B test):
  - default: neutron process list shows `Transportation`; energies and `output.txt` are
    **identical** to the build without the parallel world (B), i.e. gravity works;
  - `-visbody 1`: `CoupledTransportation`, banner printed, identical to the old behaviour (A);
  - `ExUCN -visbody 1` with no macro starts the Qt session (tested with QT_QPA_PLATFORM=offscreen)
    and runs `vis.mac`;
  - `vis_endunit.mac` still runs without the switch (image produced, box not drawn).

## 2026-11-22 (later): material assignment of the new parts reviewed

- Assignment in code: `DefineMaterials()` sets `EnclosureMaterial = GuideMaterial4`,
  `WindowMaterial = Beryllium` (own material), `FlangeMaterial = FlangeSteel_PLACEHOLDER` (own
  material), each with an MPT; `Construct()` overrides the GDML materials with
  `logicEnclosure/logicExitWindow/logicFlange->SetMaterial(...)`; the valve is built with
  `GuideMaterial1`.
- But `UCNMaterialBoundary2` uses only the MPT's SCATCS value as a tag into the `/mat` values
  (tags 1-6), see 1.1b: the flange (tag 7) gets 0 neV (transparent), the window (tag 1) gets
  optpot1. Found by code reading; not yet confirmed with a tracking run.

## 2026-11-23 (later): fillet locations plotted, documentation of the chord approximation

- New `extraction/fillet_plots.py`: finds every TOROIDAL face in the STEP (merged per torus), plots
  where each fillet sits (two overview sections, F1–F8 ringed) and one zoom per fillet with the
  residual of the Geant4 surface points from the exact torus. Results: all 8 within −0.099 … 0 µm
  (sawtooth, one tooth per chord); other surfaces in each zoom within the 0.5 µm STEP sampling.
- Corrected `extraction/README.md`: "9 fillets" → 8 (the STEP has 8 tori; the README's own table
  already listed 8). Added the "Fillet plots" section and table there; expanded the fillet item in 1.8
  here, including why `G4Torus` was rejected.
- Not kept, as found: the G4Torus ray test, the raw output of the 2026-11-23 surface/volume validation
  (`/tmp/xt`), and a 0.5 µm re-sampled version of `section_plots/A_z0_overview.png` (the saved figure
  shows 4.34 µm / 14 red points at 5 µm sampling; README says ≤ 0.34 µm when re-sampled).

## 2026-11-24: end unit checked against the STEP files (`endunit_check/`)

- Motivation: the Enclosure volume was 0.17 % / 0.22 % away from the "SolidWorks" number. The suspect
  was the outer holes.
- New `endunit_check/`:
  - surface check of all three parts against their STEP part files (reuses the extraction tools);
  - ray-by-ray thickness comparison with an independent STEP-side ray caster (faces trimmed in their
    parameter space, so it also gives the STEP volume without OpenCascade);
  - a sensitivity test;
  - `run_all.sh`, which writes all logs to `endunit_check/evidence/` and the figure to
    `endunit_check/plots/`.
- Findings: as in 1.9. The holes are all correct. The reference volume is for the old R28-port model:
  R28 → 410279 vs 410284 mm³.
- Fixed in the check (not the geometry):
  - torus faces can bulge past their edge circles, so their axial extent was widened by r;
  - normal tolerance on chorded arcs widened to the chord half-angle.
- Changed: the reference-volume text in the sim's startup print.

## 2026-11-30: proposed placement of the STEP extraction on the port (study only, sim unchanged)

- Constraint from the drawing: the entrance chamber's bottom face sits 0.8 mm above the port bottom
  (11.2 vs (12) from the radial screw hole). The port bottom is the cavity roof, part y 90 (the Ø2.5 hole is at part y 102).
- Proposed transform `p_world = R p_sub + T`: R = rotateY(-90°) (x'->+z, y'->+y, z'->-x, the old
  route's directions), T = (-350, -165.7, 12.82424). Chamber on the port axis; bottom face at world y -195.2.
  Cross-check: the chamber's V-groove then lies exactly on the screw axis (world y -184.0 = part y 102).
- Tool and results: `extraction_placement/` (`place_check.cc` builds the real World, writes sections and
  Monte Carlo overlaps; `plot_sections.py`; `report.html`, published as an artifact).
- No overlap with Enclosure, Valve (0.8 mm gap), PressureFlange or ExitWindow. Overlapping old volumes:
  DownwardTube, Cube2, ConnectingTube, Cube1, GuideIntoSource (all to be removed), and GuidePV (2090 mm³:
  the exit tube runs to x 181.95, GuidePV starts at x 120).
- Open: the new exit axis (y -1.0, z 312.82) is offset (0, -1.0, -37.18) from the old TOF line (y 0, z 350).

## 2026-11-30 (later): placement applied, old extraction removed, GuidePV parked

- `src/ExUCNDetectorConstruction.cc`, flags at the top:
  - `kPlaceOldExtraction = false`: the placements of Cube1, ConnectingTube, Cube2, DownwardTube and
    GuideIntoSource become `nullptr`. Solids and LVs are still built, and a start-up banner says they are retired.
  - `kParkGuidePV = true`, `kGuidePVParkingShift = (0,0,3000)`: GuidePV is at (220,0,3350) and prints its original place.
  - `kChamberAbovePortBottom = 0.8`.
- Extraction block: `rotY(-90°)` and `fExtractionOrigin = (partOrigin.x, partOrigin.y + 90 + 0.8 - y'_bottom,
  partOrigin.z)`, where y'_bottom (-29.5) is taken from the chamber's GDML bounding box. It prints the transform
  and the chamber face height.
- `vis_endunit.mac`: the colour for SolidTubeD (no longer placed) is replaced by one for the entrance chamber.
- Checks:
  - Rebuilt. `/geometry/test/run` (1e5 points, 0.1 µm): all extraction parts, Enclosure, Valve, GuidePV, GuideTorus
    and EtchingFoil are OK. The only report is GuideLarge2/Det (5 mm), which was already there; those volumes were not touched.
  - `place_check` on the rebuilt World: parts at the study positions, 0 mm³ overlap.
  - Sections in `extraction_placement/plots_after/`.
- PDF of all sections (before / STEP / overlay / after, 9 planes): `extraction_placement/extraction_placement_sections.pdf`.
- Open:
  - The STEP parts are transparent to UCN (no MPT), so nothing above the port reflects UCN now.
  - The exit axis (y -1, z 312.82) does not line up with the remaining TOF line (z 350).
  - GuidePV is to be shortened.
  - The valve rod can now use the Ø2.10 hole on the port axis.

## 2026-11-30 (later): visualisation checked, documentation

- Vis works with the new geometry:
  - a TSG offscreen render of the whole World succeeds, and the elbows mesh at their forced 24 segments;
  - `extraction/vis_extraction.mac` is retargeted to the new position (it still pointed at x = 2000);
  - `./ExUCN` with `vis.mac` is unchanged (its 20 neutrons pass through the still-transparent extraction).
- `ExUCN` segfaults at exit (after "Deleted UImanager", rc 139), with and without vis. The **original code**,
  built into a separate binary, does the same, so this predates the change. Not investigated.
- Documentation:
  - new `extraction_placement/README.md`, the full record of the 2026-11-30 work;
  - `views.txt` and `geomtest.mac` copied there;
  - stale "off to the side" statements fixed in `extraction/README.md`, `MATERIALS_TABLE.md` and
    `materials_table.csv` (removed/parked volumes marked);
  - Part 1 open items updated here.

## 2026-11-30 (later): materials reorganised into slots 1-6

- Slot scheme (`DefineMaterials()`): 1 stainless, 2 CYTOP, 3 dDLC, 4 Be, 5 Ti, 6 frame. One
  G4Material per slot (`GuideMaterial1..5`, `FrameMaterial`), one MPT each with `SCATCS` = slot,
  built by `MakeSlotMPT`. The wall values are the macro's `/mat/optpotN`, `etaN`, `diffN`.
- Assignments changed: `Enclosure` slot 4 -> 3; `ExitWindow` own `Beryllium` (tag 1) -> slot 4;
  `PressureFlange` `FlangeSteel_PLACEHOLDER` (tag 7, transparent) -> slot 3; `Valve` slot 1 -> 3;
  13 extraction parts (no MPT, transparent) -> slot 1 or 3 per part (`kExtractionVolumes` is now a
  list of {LV name, slot}).
- Removed: `EnclosureMaterial`, `WindowMaterial`, `FlangeMaterial`, `fExtractionMaterials`,
  `fGuideMaterial`, the `Extr_*_PLACEHOLDER` and `FlangeSteel_PLACEHOLDER` materials, the placeholder
  Be/flange MPTs, the old Aluminium/Iron/Nickel/Nickel58 materials and the fake Cytop element (and
  its `g/cm` density typo). Slot materials now have real compositions (unused by the physics, 1.1b).
- Not compiled on `lepp-sim-srv` (no Geant4 there); build on the usual machine.
- Open: `Tube2`/`ExitTube` put on stainless without explicit instruction; the exit window shares
  slot 4 (in-lHe value) with `Converterplug1`; `UCNMaterialBoundary2` still treats unknown tags as
  vacuum silently; dead `optpotN` globals / `SetProperty1..12`; `MATERIALS_TABLE.md` stale.

## 2026-11-30 (later): valve rod placed

- `Rod`: R0.7 mm `G4Tubs` (as the old rod), `GuideMaterial1` (stainless, slot 1), step limit
  `stepLimit`, placed in `World` with overlap check, inside the extraction block of `Construct()`.
- Axis: the port axis = extraction axis (world x -350, z 12.82424). Bottom: the valve's top face,
  `enclosurePartOrigin.y + cavityRoofPartY + valveTopOffset` (-196 closed), so it follows
  `/det/valveheight`. Top: the drilled flange's top face, highest y' of its bounding box in the
  sub-assembly frame (205.7) + `fExtractionOrigin.y` (-165.7) = world y 40.0 (fixed). Closed: 236 mm.
- Path: port bore, entrance chamber, elbow 1, then the centred Ø2.10 holes (r 1.05) of the perforated
  window (y' 191.7..194.7) and drilled flange (y' 198.2..205.7): 0.35 mm radial clearance. The annulus
  is open, so UCN can leave through it as in the real part.
- Not run yet (no Geant4 on lepp-sim-srv): check the startup overlap report for `Rod` and the
  printed "*** Valve rod" line.

## 2026-11-30 (later): rod made rigid, hole-filling

- Radius 0.7 -> 1.05 mm = the rod-hole radius in the perforated window and drilled flange, so the
  holes are filled (touching surfaces, no overlap, no gap). The Ø5.40 counterbore (0.8 mm deep, top of
  the flange) stays open, as in the CAD.
- Rigid rod: fixed length = drilled flange top + `kRodAboveFlange` (25 mm) − closed valve top =
  261 mm. Bottom on the valve's top face, so opening the valve by d lowers the whole rod by d
  (before: top fixed, rod stretched). The flange hole stays filled for d <= 25 mm; a warning is
  printed beyond that. Material unchanged: stainless, slot 1.

## 2026-11-30 (later): rod back to fixed top

- Back to the old behaviour on request: top fixed, bottom follows the valve, rod lengthens as the
  valve opens. Top now `kRodAboveFlange` = 25 mm above the drilled flange top (world y 65.0), so the
  holes stay filled for any valve position; the "hole partly open" warning is gone. Radius 1.05 mm
  and stainless (slot 1) unchanged. Supersedes the rigid rod of the previous entry.

## 2026-11-30 (later): rod top flush with the flange

- The 25 mm stub above the drilled flange (`kRodAboveFlange`) removed: with a fixed top it had no
  function. Rod top = drilled flange top face, world y 40.0; 236 mm closed. Radius 1.05 mm, stainless.

## 2026-11-30 (later): chain raised 1 mm (Tube2 on y = 0), gun from the detector

- Goal: keep the old convention that the horizontal guide is centred on world y = 0, without
  touching how the extraction sits in the enclosure. Tube2's axis was at y -1.0 (exact, see 1.3 E).
- `tiefe` 286 → 285 in `ExUCNDetectorConstruction.cc`: converter, plug, end unit, valve, rod and
  extraction all go up 1.0 mm together. New: part origin (-350, -285, 12.82424), `fExtractionOrigin`
  (-350, -164.7, 12.82424), Tube2 / exit axis y 0, valve closed centre y -197.5, rod y -195 .. 41.0.
- Gun (`ExUCNPrimaryGeneratorAction.cc`): position from `GetConverterAxis()`, `GetGunZMin()`,
  `GetGunZMax()` (set in `Construct()`); z from the converter's closed end (-3050) to the box's inner
  front face (61.82); radius `converterRadius` − 1.5; points inside a solid are resampled (own
  `G4Navigator`). The old sampling square [-R, 72-R] (off-centre by 0.3 mm, harmless) is gone.
- `DownwardTubeempty` not moved (legacy, `hetiefe` = 280); helium boundaries are the next item (1.7).
- Not compiled on lepp-sim-srv. Check at startup: `*** End unit: part origin (-350,-285,...)`, the
  extraction line (`... + (-350,-164.7,12.8242)`), `*** Valve rod: ... -195 .. 41`, and the new
  `*** Gun:` line; `start.txt` births should have x ≈ -350 ± 35.7, y ≈ -285 ± 35.7, z in [-3050, 61.8].

## 2026-11-30 (later): why -visbody 1 has no gravity (root cause found; vis left as is)

- Not a flag: `G4CoupledTransportation` inherits from `G4Transportation` and shares the static
  `fUseGravity`, so `G4Transportation::EnableGravity()` already covers it.
- Cause: coupled transport steps through `G4PathFinder::ComputeStep`, which takes a curved (field)
  step only for charged particles (`if( particleCharge != 0.0 )`,
  `source/geometry/navigation/src/G4PathFinder.cc:218`); neutrons always get `DoNextLinearStep`.
  Cannot be fixed by configuration, only by patching Geant4.
- Known alternative (not applied, decided to leave the vis as is): do not register the body as a run-manager
  parallel world (that count is what switches on coupled transport, `G4RunManagerKernel.cc:576`,
  `G4PhysicsListHelper.cc:206`); build it as a standalone world registered only with
  `G4TransportationManager::RegisterWorld()`, which `/vis/drawVolume worlds` iterates
  (`G4VisCommandsSceneAdd.cc:1296`). Changes only `ExUCN.cc` and `ExUCNVisOnlyWorld`; verify with the
  A/B test (process dump `Transportation`, identical output with and without `-visbody 1`).

## 2026-11-30 (later): storage test macro `test_storage_tA30.mac`

- From `vis.mac`, no vis: spec.dat births uniform over tA = 30 s, valve closed (converter + box closed),
  everything stops at maxGlobalTime = 30 s. `output.txt` (end code 13000 = stored at 30 s) and
  `snapshot.txt` (every stored neutron once per 1000 ms: KE, direction, position, t) in
  `outputs_test_tA30/` (create it first; the output streams do not create directories).
- Helium loss switched off in the macro: `heliumlifetime` = τ + birth time but compared with the local
  time (`UCNMaterialBoundary2.cc` ~425 vs ~777) -- same kind of bug as the decay fix in 901b605441. Open.
- Caveat for the comparison: KE is at the neutron's height (gravity).
- *Correction (same day):* earlier entries said `DownwardTubeempty` is placed inside the box cavity.
  Wrong: its block is commented out, so it is not in the geometry and no helium step is applied.

## 2026-11-30 (later): first benchmark, stored spectrum vs analytical (partial run)

- Script `build_new_box/benchmark_stored_spectrum.py OUTPUT_TXT ANALYTICAL_DAT [--bin 2] [--out PREFIX]`: takes the
  13000 (t = t_max) neutrons still inside converter or box, E = KE + m g (y + 285) (energy at the
  converter axis, same convention as the analytical file, which starts at -3.7 neV), normalises both to
  unit area, writes PNG + table with chi2/ndf and KS distance.
- Run: `build_new_box/test_storage_tA30.mac` (spec.dat now 0..100 neV), analytical
  `stored_tA_30_Vwall_96.5_Vend_233.5_f_0.00005.dat`. Partial (1869 of 5000 ended): mean E 57.1 +- 0.6
  (sim) vs 56.6 neV; below 92 neV chi2/ndf 62/45; the edge 92..104 neV has 113 sim vs 68 expected
  (chi2 72/2): the simulation keeps more neutrons just above the converter wall potential (96.5 neV).
  Likely cause: diff2 = 0.02, so reflections in the tube are almost all specular and keep each
  neutron's angle of incidence; grazing neutrons above 96.5 neV are not lost, whereas an isotropic
  (gas-kinetic) model loses them. Test: rerun with /mat/diff2 1.0.
- Sanity: beta decays (11000) 30 vs ~32 expected; the 72 neutrons that fell (15000) all have E 94..103 neV
  (above-barrier leaks through the converter wall); binary uses tiefe = 285 (survivors at r = 37.2 about y -285).
- Pre-existing bug found: `foil` (UCNMaterialBoundary2, vacuum-separation-foil state) is never reset per
  track, so a track starting after one that ended at x > 250 is treated as crossing the foil inward on its
  first step and can be killed (code 1000) inside the converter: 8 such kills. Fix: reset foil at step 1.
  *Fix tried 2026-12-03 (`foil = 0` in the step-1 block of `UCNMaterialBoundary2::PostStepDoIt`), then reverted the same
  day: `UCNMaterialBoundary2` is being changed by someone else, kept clean for the merge. Still OPEN; hand the fix over.*

## 2026-12-01: snapshot.txt checks (storage test, ~4700 tracks, 67k snapshots)

Script: `build_new_box/check_snapshot.py SNAPSHOT_TXT [--timesteps 1000] [--vwall 96.5] [--tmin 5]` (all checks below).
Tracks rebuilt from the ~1000 ms spacing (no track id in the file). Results:
- Geometry/boundaries OK: no point above the closed valve (port empty); no point inside a wall: the
  378 points at converter r 37.2..37.4 are <= 0.64 um off the inner surface and all moving inward
  (just reflected); the 24 points just outside the modelled box cavity are <= 0.5 um off its surface.
  Cavity model used: bore cone r = 46.5 + (z-49) tan 4 deg, pocket = box [-36,36]x[10,80]x[-39,49] + R10.
- Energy conserved: E = KE + m g (y+285) changes by <= 0.21 neV between snapshots, no drift (fit mg
  0.10258 neV/mm). The residual is an output artefact: lines pair the post-step KE with the PRE-step
  position, so each line is off by up to m g x (1 mm step) = 0.1 neV (same in output.txt).
- Leaks: 82 tracks reached the World; all E 93..103 neV (above the 96.5 neV converter wall), 78 last
  seen in the converter. No sign of a geometric leak (flange gap, port, window).
- Distributions: population rises smoothly over 0..30 s; converter z flat (chi2 24/29, no end effects);
  height distribution in the converter matches gravity equilibrium (chi2 22/14); radial uniform.
  Box share 7.32 +- 0.10 % vs 7.7 % predicted from a 1.14 L box-cavity model (5 % low; the cavity
  volume model is approximate: flange-bore zone, valve, blends).
- Angular memory in the converter (diff2 = 0.02): |pz| correlation 0.35 between snapshots 1 s apart.
  Neutrons at 93..101 neV with a near-normal wall component (able to cross 96.5 neV) fall from 1.5 % (t < 3 s)
  to 0.1 % (t > 20 s): that part of phase space empties and is refilled slowly, so the simulation keeps
  more above-barrier neutrons than an isotropic model -- supports the benchmark edge excess explanation.
- File issue: `snapshot.txt` header says t_global[s], values are ms (GetGlobalTime()*1e-6 of ns).

## 2026-12-01: liquid-helium fill volumes (shape only), checked

- See 1.10 and `helium_check/README.md`. Files: `make_helium_gdml.py`, `helium.gdml`, `make_gdml.py`
  (`cavity()` extracted; outputs byte-identical), `ExUCNDetectorConstruction.{hh,cc}` (block after the
  flange; `LiquidHelium` material; `SetHeliumBelowRoof`, `GetHeliumLevelY`), messenger
  (`/det/heliumBelowRoof`), `ExUCNPrimaryGeneratorAction.cc` (helium births accepted).
- Built and run in the LEPP container (`g4run`, `build_new_box` rebuilt): placement overlap checks OK,
  30-neutron storage run normal, level command works after `/run/reinitializeGeometry` (y -215 for 20 mm),
  3 mm rejected (`UCNHE004`).
- *Correction:* earlier entries (2026-11-30) say Geant4 cannot be built or run on lepp-sim-srv. Wrong:
  `g4run` (Apptainer, `~/git_repos/apptainers/geant4-11.3-release-lepp-...sif`) works there.

## 2026-12-02: helium review, volume overlap test, blue vis-only helium

- Default level confirmed (36 mm, y −231) from the startup line. New independent volume overlap test
  (`helium_check/vol_overlap.cc`, results in `helium_check/README.md`): helium vs PressureFlange 0 points
  inside both (2-4 M points per pair, incl. the lip nose at ≈ 0.1 mm grid), also at 60 mm. Correction to a
  number quoted in the session: the whole-region run resolves ~0.026 mm³ per point, not 26 µm³.
- Two items recorded in 1.7: the converter-seat line contact (helium / vacuum touch along a circle;
  dedicated simulations listed there) and memory growth on `/run/reinitializeGeometry`.
- Vis: `ExUCNVisOnlyWorld::ConstructHeliumVis` adds 7 blue pieces (`HeliumVisOnly_*`) to the `-visbody 1`
  parallel world (1.5). Built; rendered with TSG offscreen at 36 and 60 mm (level follows
  `/det/heliumBelowRoof` + `/run/reinitializeGeometry`), no mesh or command errors;
  `helium_check/plots/helium_visonly.png`. Exit still segfaults (rc 139, known, 1.5/Part 2).
- Also checked: Tube2 / exit-tube axis at world y = 0 (startup line `... + (-350,-164.7,12.8242)`,
  sub-assembly y' = 164.7 for all horizontal parts).

## 2026-12-03: TOF line attached to the STEP extraction, valve-open vTOF test

- **Geometry** (`ExUCNDetectorConstruction.cc`): the TOF block (GuidePV, GuideTorus, GuideLargec, 9 chopper blades,
  GuideCone, GuideLarge, GuideLarge2, Det) moved after the extraction block. The extraction block now reads the
  placed `ExitTube`: `exitEndX` = 181.95 (its downstream spigot end), `tofLineZ` = 312.824 (its axis), and aborts
  (`UCNTOF002`) unless the axis is +x on y = 0 with an r 25 bore at the end. All 33 hard-coded `z = 350`
  (`sideoffset + 2*cubesizehalf`) in the TOF block are now `tofLineZ`; x and y unchanged. GuidePV: x 181.95..320
  (138.05 mm; bend start unchanged at 320), wall r 25..40 kept, rotation exact 90 deg (was 3.14159/2 rad: 0.2 um
  off at the joint). `kParkGuidePV` / `kGuidePVParkingShift` removed. EtchingFoil frame: (250.056, 0, tofLineZ).
- **Joint check** (navigator probes, 72 azimuths): at x = 181.95 ± 1 µm/1 mm/1 mm the volume is World at r 24.999 and
  wall at r 25.001 on both sides (ExitTube upstream, GuidePV downstream); a ray at r 24.9999 crosses the joint
  without a boundary. `/geometry/test/run` (1e5 pts, 0.1 µm), valve 0 and -20: joint clean; only the two
  pre-existing overlaps EtchingFoil/GuidePV (6.5 mm, frame r 31.5 in the r 25 bore) and Det/GuideLarge2 (5 mm), 1.7.
- **Position-based physics unchanged:** foil at x 250, TOF start at x > 150 && y < -770, reset at y > -175, fall at
  y < -3500, `Det` by name; nothing uses z.
- **Bug fix (reverted):** `foil` was reset per track for the vTOF test below, then reverted (UCNMaterialBoundary2 is
  someone else's; clean merge). The bug is open again: see the 2026-11-30 benchmark entry.
- **Valve open:** `/det/valveheight -20` (side opening 2π·28.4·20 mm² > port area once d > r/2 = 14.2 mm; bottom face
  part y 65 stays above the helium level 54, else `UCNHE004`).
- **vTOF test** (`build_new_box/test_vtof_open.mac`: vis.mac physics, 2000 neutrons, tA = maxGlobalTime = 30 s;
  `analyse_vtof.py`): 1531 alive at 30 s, 161 chopper-blade kills (all at y -773.6..-769.1, z centred 312.83),
  106 pp-foil kills (all at x 249.5..250.9: none in the converter -- with the foil reset in; without it, expect a few
  false code-1000 kills inside the converter), 36 detected (6000) + 1 (7000) + 2 (8000), all with a
  chopper start time, at x 342..423 / z 275..343 (Det r 50 on the new line); 86 wall losses, 22 decays, 55 fell (E at
  y -3500 424..432 neV: above-barrier converter leaks, as in the storage test).
  Consistency: E_det 155..215 neV > m g h = 63 neV; raw TOF / free-fall time from v_y at Det = 1.000/1.001/1.002
  (5/50/95 %); vertical energy at the chopper from TOF (v0 = h/t - g t/2) median 99.7 neV vs 100.3 from the kinematics.
- **vTOF spectrum:** `build_new_box/vtof_spectrum_sim.py` (simulation branch of manasawala's
  `sbi_vtof_build/comparisons.py`: code 6000, vTOF = col 7 - col 8, TTL = col 9); this run: 106..200 ms, median 127 ms,
  `build_new_box/vtof_test_open_valve.png`. Only 36 events: long runs needed for a real spectrum.
- Note for the vTOF analysis (pre-existing, unchanged): the `Det` block fires when a neutron LEAVES `Det` (pre-step
  volume `Det` at a boundary), so detections sit at Det's bottom face y ≈ -1408, not its top (-1388): flight path from
  the chopper plane (-771.5) is ≈ 636 mm.

## 2026-12-14: navigation cost explained, solid inventory, restructuring noted (not done)

- Counted the primitives of every tracked GDML solid (walking the Boolean trees in the GDML files): `Enclosure` 97 leaves,
  depth 18 (59 tubes, 24 cones, 10 boxes, 4 spheres; 22 unions, 7 subtractions, 3 intersections, 1 multi-union of 65
  holes); `HeliumEndUnit` 18 leaves, depth 17; `Elbow1` / `ExitElbow` 51 leaves, depth 11; the rest depth ≤ 2.
- Wrote up how Geant4 navigation works (no collision mesh: per-step `DistanceToIn/Out` queries on candidate solids,
  chords for gravity), why deep Boolean chains cost time but not accuracy, and that `HeliumEndUnit`'s union chain is
  probably the main cost for stored neutrons. Proposed flattening the chains into `G4MultiUnion`s (same surfaces) and,
  only if needed, a vacuum headspace volume. **Not implemented**; to be done on a separate branch. All in **1.11**,
  with the checks to run afterwards and a recipe to diagnose with short runs (timing, callgrind, steps per volume,
  `GeomNav` warnings).
