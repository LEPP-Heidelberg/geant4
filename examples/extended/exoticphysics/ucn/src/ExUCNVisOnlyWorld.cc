// Vis-only parallel world, see include/ExUCNVisOnlyWorld.hh.
#include "ExUCNVisOnlyWorld.hh"

#include "ExUCNDetectorConstruction.hh"

#include "G4Box.hh"
#include "G4Colour.hh"
#include "G4Cons.hh"
#include "G4DisplacedSolid.hh"
#include "G4GDMLParser.hh"
#include "G4IntersectionSolid.hh"
#include "G4SubtractionSolid.hh"
#include "G4SystemOfUnits.hh"
#include "G4UnionSolid.hh"
#include <algorithm>
#include <cmath>
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4VisAttributes.hh"
#include "G4ios.hh"

ExUCNVisOnlyWorld::ExUCNVisOnlyWorld(const G4String& worldName,
                                     const ExUCNDetectorConstruction* det)
  : G4VUserParallelWorld(worldName), fDetector(det)
{}

void ExUCNVisOnlyWorld::Construct()
{
  G4LogicalVolume* worldLV = GetWorld()->GetLogicalVolume();
  worldLV->SetVisAttributes(G4VisAttributes::GetInvisible());

  // /run/reinitializeGeometry calls this again on the SAME parallel world: drop the old pieces.
  while (worldLV->GetNoDaughters() > 0) {
    G4VPhysicalVolume* old = worldLV->GetDaughter(0);
    worldLV->RemoveDaughter(old);
    delete old;
  }

  G4GDMLParser parser;
  parser.Read("../ucn/enclosure_body_visonly.gdml", false);
  // The GDML world is named "enclosure_body_visonly_World" (not "World"), so this name lookup
  // cannot resolve to the simulation's own world volume.
  G4LogicalVolume* gdmlWorldLV = parser.GetWorldVolume()->GetLogicalVolume();

  auto* bodyVis = new G4VisAttributes(G4Colour(0.6, 0.6, 0.65, 0.35));
  // Geant4's boolean mesher (BooleanProcessor) is unreliable for these pieces at high circle
  // resolution (vis.mac sets 100 segments/circle: several pieces fail or come out partial),
  // but all mesh correctly at 24 -- force that for these vis-only volumes only.
  bodyVis->SetForceLineSegmentsPerCircle(24);
  const G4ThreeVector origin = fDetector->GetEnclosurePartOrigin();
  G4int nPlaced = 0;
  for (std::size_t i = 0; i < gdmlWorldLV->GetNoDaughters(); ++i) {
    G4VPhysicalVolume* piece = gdmlWorldLV->GetDaughter(i);
    G4LogicalVolume* lv = piece->GetLogicalVolume();
    lv->SetVisAttributes(bodyVis);
    new G4PVPlacement(nullptr, origin + piece->GetTranslation(), lv, lv->GetName(), worldLV,
                      false, 0, false);
    ++nPlaced;
  }
  G4cout << "*** Vis-only enclosure body: " << nPlaced << " pieces in parallel world \""
         << GetName() << "\" at part origin " << origin
         << " (draw with /vis/drawVolume worlds). WARNING: with this parallel world registered"
         << " (-visbody 1), transport is CoupledTransportation and neutrons have NO GRAVITY." << G4endl;

  ConstructHeliumVis(origin);
}

// Vis-only liquid helium (blue), see the header.
void ExUCNVisOnlyWorld::ConstructHeliumVis(const G4ThreeVector& origin)
{
  // fill level in the part frame (the mass world was constructed first)
  const G4double L = fDetector->GetHeliumLevelY() - origin.y();

  auto* heVis = new G4VisAttributes(G4Colour(0.05, 0.35, 1.0, 0.6));
  heVis->SetForceSolid(true);
  heVis->SetForceLineSegmentsPerCircle(24);   // same reason as the body pieces

  G4int nPlaced = 0;
  // place solid s (its own frame centred at part-frame point c)
  auto place = [&](const G4String& name, G4VSolid* s, const G4ThreeVector& c) {
    auto* lv = new G4LogicalVolume(s, nullptr, name);
    lv->SetVisAttributes(heVis);
    new G4PVPlacement(nullptr, origin + c, lv, name, GetWorld()->GetLogicalVolume(), false, 0, false);
    ++nPlaced;
  };
  // s (frame centred at part-frame c) cut to y <= L, if its top is above L; nullptr if all above L
  auto clip = [&](const G4String& name, G4VSolid* s, const G4ThreeVector& c) -> G4VSolid* {
    G4ThreeVector lo, hi;
    s->BoundingLimits(lo, hi);
    if (c.y() + hi.y() <= L) return s;
    if (c.y() + lo.y() >= L) return nullptr;
    const G4double top = L - c.y(), bot = lo.y() - 1.*mm;
    auto* box = new G4Box(name + "_lvl", 0.5*(hi.x() - lo.x()) + 1.*mm, 0.5*(top - bot),
                          0.5*(hi.z() - lo.z()) + 1.*mm);
    return new G4IntersectionSolid(name, s, box, nullptr,
                                   G4ThreeVector(0.5*(hi.x() + lo.x()), 0.5*(top + bot), 0.5*(hi.z() + lo.z())));
  };

  // (1) converter tube and (2) flange-bore polycone: the exact shapes from helium.gdml
  G4GDMLParser heParser;
  heParser.Read("../ucn/helium.gdml", false);
  G4LogicalVolume* heWorldLV = heParser.GetWorldVolume()->GetLogicalVolume();
  for (std::size_t i = 0; i < heWorldLV->GetNoDaughters(); ++i) {
    G4VPhysicalVolume* pv = heWorldLV->GetDaughter(i);
    const G4String n = pv->GetLogicalVolume()->GetName();
    G4VSolid* s = pv->GetLogicalVolume()->GetSolid();
    if (n == "HeliumConverterShape") {
      if (auto* c = clip("HeliumVisOnly_Converter", s, pv->GetTranslation()))
        place("HeliumVisOnly_Converter", c, pv->GetTranslation());
    } else if (n == "HeliumEndUnitShape") {
      // union(cavity, displaced flange-zone polycone): take the polycone only
      auto* u = dynamic_cast<G4UnionSolid*>(s);
      auto* d = u ? dynamic_cast<G4DisplacedSolid*>(u->GetConstituentSolid(1)) : nullptr;
      if (d == nullptr) {
        G4Exception("ExUCNVisOnlyWorld::ConstructHeliumVis", "UCNHEVIS01", JustWarning,
                    "helium.gdml: HeliumEndUnitShape is not union(cavity, displaced polycone); "
                    "flange-bore helium not drawn");
        continue;
      }
      const G4ThreeVector c = pv->GetTranslation() + d->GetObjectTranslation();
      if (auto* cs = clip("HeliumVisOnly_FlangeBore", d->GetConstituentMovedSolid(), c))
        place("HeliumVisOnly_FlangeBore", cs, c);
    }
  }

  // (3) cavity, simplified like the grey body (no R10 blends), as disjoint pieces:
  //     the 4-deg bore cone (part z -58 .. 49, the back-boss face .. window face, r 46.5 at z 49)
  //     and the pocket boxes of make_gdml.cavity() minus that cone.
  const G4double tan4 = std::tan(4.*deg), z0 = -58.*mm, z1 = 49.*mm;
  auto r = [&](G4double z) { return 46.5*mm + (z - 49.*mm)*tan4; };
  auto* cone = new G4Cons("HeliumVisOnly_cone", 0., r(z0), 0., r(z1), 0.5*(z1 - z0), 0., 360.*deg);
  const G4ThreeVector coneC(0., 0., 0.5*(z0 + z1));
  if (auto* c = clip("HeliumVisOnly_BoreCone", cone, coneC)) place("HeliumVisOnly_BoreCone", c, coneC);
  auto pocket = [&](const G4String& name, G4double x0, G4double x1, G4double y0, G4double y1,
                    G4double za, G4double zb) {
    y1 = std::min(y1, L);
    if (y1 <= y0) return;
    const G4ThreeVector c(0.5*(x0 + x1), 0.5*(y0 + y1), 0.5*(za + zb));
    auto* box = new G4Box(name + "_box", 0.5*(x1 - x0), 0.5*(y1 - y0), 0.5*(zb - za));
    place(name, new G4SubtractionSolid(name, box, cone, nullptr, coneC - c), c);
  };
  pocket("HeliumVisOnly_Pocket",      -36.*mm,  36.*mm,  0.*mm, 90.*mm, -39.*mm, 49.*mm);  // pk_b
  pocket("HeliumVisOnly_PocketLeft",  -46.*mm, -36.*mm, 10.*mm, 80.*mm, -39.*mm, 49.*mm);  // pk_a, x < 0
  pocket("HeliumVisOnly_PocketRight",  36.*mm,  46.*mm, 10.*mm, 80.*mm, -39.*mm, 49.*mm);  // pk_a, x > 0
  pocket("HeliumVisOnly_PocketBack",  -36.*mm,  36.*mm, 10.*mm, 80.*mm, -49.*mm, -39.*mm); // pk_c

  G4cout << "*** Vis-only liquid helium (blue): " << nPlaced << " pieces up to world y = "
         << fDetector->GetHeliumLevelY() << " (cavity simplified like the grey body; the real "
         << "HeliumConverter / HeliumEndUnit stay invisible in the mass world)" << G4endl;
}
