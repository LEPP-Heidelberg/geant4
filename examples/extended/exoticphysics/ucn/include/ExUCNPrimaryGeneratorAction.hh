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
/// \file exoticphysics/ucn/include/ExUCNPrimaryGeneratorAction.hh
/// \brief Definition of the ExUCNPrimaryGeneratorAction class
//

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

#ifndef ExUCNPrimaryGeneratorAction_h
#define ExUCNPrimaryGeneratorAction_h 1

#include "G4VUserPrimaryGeneratorAction.hh"
#include "globals.hh"
#include "G4ThreeVector.hh"
#include <array>
#include <vector>

class G4Event;
class G4ParticleGun;
class G4Navigator;
class G4VPhysicalVolume;
class PrimaryGeneratorMessenger;
class ExUCNDetectorConstruction; // forward declaration

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

class ExUCNPrimaryGeneratorAction : public G4VUserPrimaryGeneratorAction
{
public:
    // existing default constructor
    ExUCNPrimaryGeneratorAction(void);

    // NEW constructor to accept detector pointer
    ExUCNPrimaryGeneratorAction(ExUCNDetectorConstruction* det);

    virtual ~ExUCNPrimaryGeneratorAction();

    virtual void GeneratePrimaries(G4Event*);

    void SetGunEnergy_neV(G4double e);
    G4double Espec(G4String fnam);
    void SetEspec(G4String fil);
    int read_two_column_file(const char* filename, double x[], double y[], std::size_t maxSize);

    // SBI v2
    void SettA(G4double e);
    // End SBI v2

    // t0 sandbox (2026-12-11): generator modes for unit tests and restarted ensembles.
    //   /gun/mode     spectrum (default) | monoKE | monoTE | continue
    //   /gun/posDist  uniform (default) | centreline | point
    //   /gun/dirDist  isotropic (default) | axial | radial | fixed
    // Defaults reproduce the original generator exactly (same code path, same random numbers).
    void SetMode(const G4String& m);
    void SetPosDist(const G4String& m);
    void SetDirDist(const G4String& m);
    void SetGunPosition(const G4ThreeVector& p);
    void SetGunDirComponent(G4int i, G4double v);
    void SetTERefY(G4double y);
    void SetZRange(G4double zlo, G4double zhi);
    void SetEnsembleFile(const G4String& f);
    void SetEnsembleOffset(G4int n);

private:
    // existing members
    G4ParticleGun* fParticleGun;
    G4String Especfile;
    G4double gunEnergy_neV = 0., gunDirectionRange = 0., gunMaxRad = 0.;
    PrimaryGeneratorMessenger* fGunMessenger;
    // SBI v2
    G4double tA = 0.;   // was uninitialised (garbage unless /gun/tA was given)
    // End SBI v2
    // t0 sandbox
    G4bool IsBirthVolume(const G4VPhysicalVolume* pv) const;
    const G4VPhysicalVolume* SamplePosition(G4ThreeVector& pos);
    G4double PotentialAt_neV(const G4VPhysicalVolume* pv) const;
    void GenerateFromEnsemble(G4Event* anEvent);
    G4String fMode = "spectrum", fPosDist = "uniform", fDirDist = "isotropic";
    G4ThreeVector fGunPos = G4ThreeVector();
    G4ThreeVector fGunDir = G4ThreeVector();  // fixed: unset components stay 0 (all unset = fatal)
    G4bool fTERefSet = false, fZRangeSet = false;
    G4double fTERefY = 0., fZLo = 0., fZHi = 0.;
    G4String fEnsembleFile = "";
    G4int fEnsembleOffset = 0;
    std::size_t fEnsembleIndex = 0;
    G4bool fEnsembleLoaded = false;
    std::vector<std::array<G4double, 8>> fEnsemble;
    G4int fEnsembleSkipped = 0, fEnsembleUsed = 0, fEnsembleOnSurface = 0;
    // NEW: pointer to detector
    ExUCNDetectorConstruction* fDetector;
    // own navigator to check that a birth point is in vacuum (not the tracking navigator)
    G4Navigator* fNavigator = nullptr;
};

//....oooOO0OOooo........oooOO0OOooo......

#endif

