//
// ********************************************************************
// * License and Disclaimer                                           *
// *                                                                  *
// * The  Geant4 software  is  copyright of the Copyright Holders  of *
// * the Geant4 Collaboration.  It is provided  under  the terms  and *
// * conditions of the Geant4 Software License,  included in the file *
// * LICENSE and available at  http://cern.ch/geant4/license .  These *
// * include a list of copyright holders.                             *
// *                                                                  *
// * Neither the authors of this software system, nor their employing *
// * institutes,nor the agencies providing financial support for this *
// * work  make  any representation or  warranty, express or implied, *
// * regarding  this  software system or assume any liability for its *
// * use.  Please see the license in the file  LICENSE  and URL above *
// * for the full disclaimer and the limitation of liability.         *
// *                                                                  *
// * This  code  implementation is the result of  the  scientific and *
// * technical work of the GEANT4 collaboration.                      *
// * By using,  copying,  modifying or  distributing the software (or *
// * any work based  on the software)  you  agree  to acknowledge its *
// * use  in  resulting  scientific  publications,  and indicate your *
// * acceptance of all terms of the Geant4 Software license.          *
// ********************************************************************
//
//
/// \file exoticphysics/ucn/include/ExUCNDetectorConstruction.hh
/// \brief Definition of the ExUCNDetectorConstruction class
//

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

#ifndef ExUCNDetectorConstruction_h
#define ExUCNDetectorConstruction_h 1

#include "G4VUserDetectorConstruction.hh"
#include "globals.hh"
#include "G4ThreeVector.hh"

class G4Material;
class G4LogicalVolume;
class G4UserLimits;
class ExUCNDetectorConstructionMessenger;
class G4UniformGravityField;

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
class ExUCNDetectorConstruction : public G4VUserDetectorConstruction
{
  public:
    ExUCNDetectorConstruction();
    virtual ~ExUCNDetectorConstruction();

    virtual G4VPhysicalVolume* Construct();
    virtual void ConstructSDandField();

    // messenger interface (/det/...)
    virtual void SetProperty1(G4double e);
    virtual void SetProperty2(G4double e);
    virtual void SetProperty3(G4double e);
    virtual void SetProperty4(G4double e);
    virtual void SetProperty5(G4double e);
    virtual void SetProperty6(G4double e);
    virtual void SetProperty7(G4double e);
    virtual void SetProperty8(G4double e);
    virtual void SetProperty9(G4double e);
    virtual void SetProperty10(G4double e);
    virtual void SetProperty11(G4double e);
    virtual void SetProperty12(G4double e);
    virtual void SetProperty13(G4double e);
    virtual void SetProperty14(G4double e);
    // SBI v2 Sanity Checks
    virtual void SetProperty15(G4double e);
    virtual void SetProperty16(G4double e);
    G4double GetConverterRadius() const { return fConverterRadius; }
    G4double GetConverterLength() const { return fConverterLength; }
    // End SBI v2 Sanity Checks
    // liquid helium: free-surface depth below the cavity roof [mm] (/det/heliumBelowRoof)
    void SetHeliumBelowRoof(G4double e);

    // Set in Construct():
    // gun birth region: converter axis (x, y; z unused), and z from the converter's closed end to the
    // UCN box's inner front face (world). See GDML_ENCLOSURE_INTEGRATION.md 1.3 E.
    G4ThreeVector GetConverterAxis() const { return fConverterAxis; }
    G4double GetGunZMin() const { return fGunZMin; }
    G4double GetGunZMax() const { return fGunZMax; }
    // world y of the liquid-helium free surface
    G4double GetHeliumLevelY() const { return fHeliumLevelY; }
    // enclosure part-frame origin in world coordinates (used by ExUCNVisOnlyWorld)
    G4ThreeVector GetEnclosurePartOrigin() const { return fEnclosurePartOrigin; }

  private:
    void DefineMaterials();

    // Construct() steps, in this order (see the .cc file)
    void ConstructWorld();
    void ComputeEndUnitAnchor();
    void ConstructOldExtraction();
    void ConstructConverter();
    void ConstructEndUnit();
    void ConstructHelium();
    void ConstructExtraction();
    void ConstructTOFLine();
    void ConstructEtchingFoil();

    // materials; GuideMaterial1..5 and FrameMaterial are the UCN wall slots 1..6
    G4Material* fVacuum;
    G4Material* DetMat;
    G4Material* WorldMaterial;
    G4Material* GuideMaterial1;
    G4Material* GuideMaterial2;
    G4Material* GuideMaterial3;
    G4Material* GuideMaterial4;
    G4Material* GuideMaterial5;
    G4Material* FrameMaterial;
    G4Material* fHeliumMaterial = nullptr;

    // shared between the Construct() steps
    G4VPhysicalVolume* fWorldPV = nullptr;
    G4LogicalVolume* fWorldLV = nullptr;
    G4UserLimits* fStepLimit = nullptr;       // max step maxstp (/det/...14)
    G4UserLimits* fSmallStepLimit = nullptr;  // 1 um max step
    G4ThreeVector fEnclosurePartOrigin;       // enclosure part frame origin (world)
    G4ThreeVector fFlangeOrigin;              // pressure flange GDML origin (world)
    G4double fFlangeSeatLocalZ = 0.;          // converter seat on Cone B (flange-local z)
    G4double fConverterSeatZ = 0.;            // converter seat (world z)
    G4double fValveTopOffset = 0.;            // valve top face below the cavity roof (<= 0)
    // extraction sub-assembly frame origin (world): p_world = rotY(-90 deg) * p_sub + fExtractionOrigin
    G4ThreeVector fExtractionOrigin;
    G4double fTofLineZ = 0.;                  // world z of the STEP exit-tube axis = TOF line z
    G4double fExitEndX = 0.;                  // world x of the exit tube's downstream end

    // results read by the gun and the vis-only world
    G4ThreeVector fConverterAxis;
    G4double fGunZMin;
    G4double fGunZMax;
    G4double fHeliumBelowRoof = 36.0;  // mm
    G4double fHeliumLevelY = 0.;
    // SBI v2
    // To pass the Converter Properties to the Gun
    G4double fConverterRadius;
    G4double fConverterLength;
    // End SBI v2

    ExUCNDetectorConstructionMessenger* fMessenger;
    static G4ThreadLocal G4UniformGravityField* fField;
};

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

#endif
