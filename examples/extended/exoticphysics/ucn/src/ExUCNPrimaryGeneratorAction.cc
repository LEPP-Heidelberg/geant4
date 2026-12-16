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
/// \file exoticphysics/ucn/src/ExUCNPrimaryGeneratorAction.cc
/// \brief Implementation of the ExUCNPrimaryGeneratorAction class
//

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

#include "ExUCNPrimaryGeneratorAction.hh"

#include "ExUCNDetectorConstruction.hh"

#include "G4Event.hh"
#include "G4ParticleDefinition.hh"
#include "G4ParticleGun.hh"
#include "G4ParticleTable.hh"
#include "G4PhysicalConstants.hh"
#include "G4SystemOfUnits.hh"
#include "Randomize.hh"
#include "G4Navigator.hh"
#include "G4TransportationManager.hh"
#include "G4VPhysicalVolume.hh"
#include "G4RunManager.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4MaterialPropertiesTable.hh"
#include <fstream>
#include <sstream>

#include "PrimaryGeneratorMessenger.hh"

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

ExUCNPrimaryGeneratorAction::ExUCNPrimaryGeneratorAction(ExUCNDetectorConstruction* DC)
: fDetector(DC)
//ExUCNPrimaryGeneratorAction::ExUCNPrimaryGeneratorAction(ExUCNDetectorConstruction* DC):fDetector(DC)
{
  G4int n_particle = 1;
  fParticleGun = new G4ParticleGun(n_particle);

  G4ParticleTable* particleTable = G4ParticleTable::GetParticleTable();

  G4ParticleDefinition* particle = particleTable->FindParticle("neutron");
  fParticleGun->SetParticleDefinition(particle);

  // create a messenger for this class
  fGunMessenger = new PrimaryGeneratorMessenger(this);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

ExUCNPrimaryGeneratorAction::~ExUCNPrimaryGeneratorAction()
{
  delete fParticleGun;
  delete fGunMessenger;
  delete fNavigator;
  if (fMode == "continue")
    G4cout << "*** Ensemble summary: " << fEnsembleUsed << " neutrons started (" << fEnsembleOnSurface
           << " on a surface), " << fEnsembleSkipped << " skipped (inside a solid)" << G4endl;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void ExUCNPrimaryGeneratorAction::GeneratePrimaries(G4Event* anEvent)
{
  // This function is called at the begining of event
/*
  fParticleGun->SetParticlePosition(G4ThreeVector(0.0, 0.0, 0.0));
  fParticleGun->SetParticlePolarization(G4ThreeVector(0, 1, 0));

  G4double particleEnergy = 60*1e-9 * eV;// + G4UniformRand() * (1e-7 * eV - 1e-9 * eV);
  fParticleGun->SetParticleEnergy(particleEnergy);

  G4double theta = pi/2;//0;//2 * pi * G4UniformRand();
  G4double phi = 0;// std::acos(1 - 2 * G4UniformRand());
  if (phi > pi / 2 && phi < pi) phi = pi - phi;

  G4double z = 1;//std::sin(phi) * std::cos(theta);
  G4double x = 1;//std::sin(phi) * std::sin(theta);
  G4double y = 1;//std::cos(phi);

  fParticleGun->SetParticleMomentumDirection(G4ThreeVector(x, y, z));

  fParticleGun->GeneratePrimaryVertex(anEvent);
*/
   // t0 sandbox: restarted ensemble (positions, directions, energies, times from a file)
   if (fMode == "continue") { GenerateFromEnsemble(anEvent); return; }

   // Birth position (2026-11-30, GDML_ENCLOSURE_INTEGRATION.md 1.3 E). /gun/posDist uniform (default):
   // a cylinder of radius converterRadius - 1.5 mm about the converter axis, from the converter's closed
   // end to the UCN box's inner front face, all read from the detector. Points that land inside a solid
   // (e.g. the pressure-flange lip) are resampled, so every birth is in vacuum or helium.
   // monoTE: the position is resampled until the kinetic energy there is > 0.
   G4ThreeVector gunPositionShift;
   const G4VPhysicalVolume* birthPV = nullptr;
   G4double particleEnergy = 0.;
   for (G4int tries = 0;; ++tries) {
     birthPV = SamplePosition(gunPositionShift);
     if (fMode != "monoTE") break;
     // total energy = KE + U(medium) + m_n g (y - yRef); yRef = /gun/teRefY, default the converter axis
     const G4double mgPerMm_neV = neutron_mass_c2/(c_light*c_light)*(9.81*m/(s*s))*mm/(1e-9*eV);
     const G4double yRef = fTERefSet ? fTERefY : fDetector->GetConverterAxis().y();
     const G4double ke = gunEnergy_neV - PotentialAt_neV(birthPV) - mgPerMm_neV*(gunPositionShift.y()/mm - yRef);
     if (ke > 0.) { particleEnergy = ke*1e-9*eV; break; }
     if (fPosDist == "point" || tries > 1000000) {
       G4Exception("ExUCNPrimaryGeneratorAction::GeneratePrimaries", "UCNGUN002", FatalException,
                   "monoTE: total energy below the potential at the birth point(s)");
     }
   }
   if (fMode == "spectrum") {
     G4double offset = 0;
     particleEnergy = (Espec(Especfile)+offset) * 1e-9*eV;
   } else if (fMode == "monoKE") {
     particleEnergy = gunEnergy_neV * 1e-9*eV;
   }

   fParticleGun->SetParticlePosition(gunPositionShift);
   fParticleGun->SetParticleEnergy(particleEnergy);
   G4cout << "E = " << particleEnergy << G4endl;

std::ofstream myfile("start.txt", std::ofstream::app); myfile.precision(12);  // 12 digits: ns times up to ~1e12 without rounding

    // direction: /gun/dirDist isotropic (default, rejection sampling in the unit ball, as before),
    // axial (+z, along the converter axis towards the UCN box), radial (outward from the converter
    // axis through the birth point, transverse), fixed (/gun/xGunDirection etc.)
    G4ThreeVector startmom;
    if (fDirDist == "isotropic") {
    G4double mx = 1;
    G4double my = 1;
    G4double mz = 1;

    G4double mradius = sqrt(mx*mx +my*my+mz*mz);
    while (mradius > 1){
      mx = 2.*G4UniformRand() -1.;
      my = 2.*G4UniformRand() -1.;
      mz = 2.*G4UniformRand() -1.;
      mradius = sqrt(mx*mx +my*my+mz*mz);
    } 
    startmom = G4ThreeVector(mx,my,mz);
    } else if (fDirDist == "axial") {
      startmom = G4ThreeVector(0., 0., 1.);
    } else if (fDirDist == "radial") {
      const G4ThreeVector axis = fDetector->GetConverterAxis();
      startmom = G4ThreeVector(gunPositionShift.x() - axis.x(), gunPositionShift.y() - axis.y(), 0.);
      if (startmom.mag() < 1e-9*mm) {  // on the axis: random transverse direction
        const G4double phi = twopi*G4UniformRand();
        startmom = G4ThreeVector(std::cos(phi), std::sin(phi), 0.);
      }
    } else {  // fixed: exactly the components set with /gun/x|y|zGunDirection (unset ones are 0)
      if (fGunDir.mag2() == 0.) {
        G4Exception("ExUCNPrimaryGeneratorAction::GeneratePrimaries", "UCNGUN014", FatalException,
                    "/gun/dirDist fixed needs a non-zero direction from /gun/xGunDirection, /gun/yGunDirection, /gun/zGunDirection");
      }
      startmom = fGunDir;
    }

    myfile << particleEnergy*1e15 <<  " " << startmom.getX() << " " << startmom.getY() << " " << startmom.getZ() << " " << gunPositionShift.getX() << " " << gunPositionShift.getY()  << " " << gunPositionShift.getZ() <<  std::endl;  
    G4cout << "startmomem " << startmom.getX() << ";" << startmom.getY() << ";" << startmom.getZ() << G4endl;

    fParticleGun->SetParticleMomentumDirection(startmom.unit());
    
    // SBI v2 
    if (tA > 0.0){fParticleGun->SetParticleTime(tA * G4UniformRand() * s);} 
    // End SBI v2	

    fParticleGun->GeneratePrimaryVertex(anEvent);
  }

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
// t0 sandbox helpers

G4bool ExUCNPrimaryGeneratorAction::IsBirthVolume(const G4VPhysicalVolume* pv) const
{
  // vacuum (World) or the liquid-helium fill (no other volume may hold a birth)
  return pv != nullptr && (pv->GetName() == "World" || pv->GetName() == "HeliumConverter"
                           || pv->GetName() == "HeliumEndUnit");
}

const G4VPhysicalVolume* ExUCNPrimaryGeneratorAction::SamplePosition(G4ThreeVector& pos)
{
   const G4double R = fDetector->GetConverterRadius() - 1.5;
   const G4ThreeVector axis = fDetector->GetConverterAxis();
   const G4double zMin = fZRangeSet ? fZLo : fDetector->GetGunZMin();
   const G4double zMax = fZRangeSet ? fZHi : fDetector->GetGunZMax();
   if (fNavigator == nullptr) {
     fNavigator = new G4Navigator();
     fNavigator->SetWorldVolume(G4TransportationManager::GetTransportationManager()
                                  ->GetNavigatorForTracking()->GetWorldVolume());
   }
   if (fPosDist == "point") {
     pos = fGunPos;
     const G4VPhysicalVolume* pv = fNavigator->LocateGlobalPointAndSetup(pos, nullptr, false, true);
     if (!IsBirthVolume(pv)) {
       G4Exception("ExUCNPrimaryGeneratorAction::SamplePosition", "UCNGUN003", FatalException,
                   "/gun/gunPosition is not in vacuum or helium");
     }
     return pv;
   }
   for (G4int attempt = 0;; ++attempt) {
     if (fPosDist == "centreline") {
       pos = G4ThreeVector(axis.x(), axis.y(), zMin + G4UniformRand()*(zMax - zMin));
     } else {  // uniform: identical to the original sampling (same random numbers, same order)
       G4double x1, y1;
       do {
         x1 = (2.*G4UniformRand() - 1.)*R;
         y1 = (2.*G4UniformRand() - 1.)*R;
       } while (x1*x1 + y1*y1 > R*R);
       pos = G4ThreeVector(axis.x() + x1, axis.y() + y1, zMin + G4UniformRand()*(zMax - zMin));
     }
     const G4VPhysicalVolume* pv = fNavigator->LocateGlobalPointAndSetup(pos, nullptr, false, true);
     if (IsBirthVolume(pv)) return pv;
     if (attempt > 100000) {
       G4Exception("ExUCNPrimaryGeneratorAction::GeneratePrimaries", "UCNGUN001", FatalException,
                   "no vacuum point found in the gun's birth region");
     }
   }
}

G4double ExUCNPrimaryGeneratorAction::PotentialAt_neV(const G4VPhysicalVolume* pv) const
{
  // Fermi potential of the birth medium: helium carries FERMIPOT (neV) in its MPT, vacuum has none (0)
  if (pv == nullptr) return 0.;
  const G4Material* mat = pv->GetLogicalVolume()->GetMaterial();
  const G4MaterialPropertiesTable* mpt = mat ? mat->GetMaterialPropertiesTable() : nullptr;
  if (mpt != nullptr && mpt->ConstPropertyExists("FERMIPOT") && pv->GetName() != "World")
    return mpt->GetConstProperty("FERMIPOT");
  return 0.;
}

void ExUCNPrimaryGeneratorAction::GenerateFromEnsemble(G4Event* anEvent)
{
  // One stored neutron per event, line fEnsembleOffset + n of /gun/ensembleFile (format of
  // /mat/ensembleFile: E[neV] dx dy dz x y z[mm] t[ns]). Each line is used once. A neutron whose
  // point is now inside a solid (e.g. the lowered valve or the lengthened rod) is skipped and
  // counted; the next line is used instead. No random numbers are drawn here.
  if (!fEnsembleLoaded) {
    std::ifstream in(fEnsembleFile);
    if (!in) G4Exception("ExUCNPrimaryGeneratorAction::GenerateFromEnsemble", "UCNGUN004", FatalException,
                         ("cannot open /gun/ensembleFile " + fEnsembleFile).c_str());
    std::string line;
    while (std::getline(in, line)) {
      if (line.empty() || line[0] == '#') continue;
      std::istringstream ls(line); std::array<G4double, 8> r;
      G4bool ok = true;
      for (auto& v : r) if (!(ls >> v)) { ok = false; break; }
      if (ok) fEnsemble.push_back(r);
    }
    fEnsembleLoaded = true;
    fEnsembleIndex = fEnsembleOffset;
    G4cout << "*** Ensemble: " << fEnsemble.size() << " neutrons read from " << fEnsembleFile
           << ", starting at line " << fEnsembleOffset << G4endl;
  }
  if (fNavigator == nullptr) {
    fNavigator = new G4Navigator();
    fNavigator->SetWorldVolume(G4TransportationManager::GetTransportationManager()
                                 ->GetNavigatorForTracking()->GetWorldVolume());
  }
  for (;;) {
    if (fEnsembleIndex >= fEnsemble.size()) {
      // every line used (skipped lines make the file shorter than /run/beamOn): end the run cleanly,
      // this event stays empty. Lines are never reused.
      G4cout << "*** Ensemble exhausted after line " << fEnsembleIndex - 1 << ": run aborted (used "
             << fEnsembleUsed << ", on-surface " << fEnsembleOnSurface << ", skipped " << fEnsembleSkipped << ")" << G4endl;
      G4RunManager::GetRunManager()->AbortRun(true);
      return;
    }
    const auto& r = fEnsemble[fEnsembleIndex++];
    const G4ThreeVector pos(r[4]*mm, r[5]*mm, r[6]*mm);
    const G4ThreeVector dir(r[1], r[2], r[3]);
    // The max-age kill fires in PostStepDoIt BEFORE any boundary interaction of that step, so a
    // neutron stored on a surface has not yet been reflected or transmitted: it is still in the
    // volume it came from, heading into the surface, with that volume's KE. Locate it with the
    // REVERSED direction (= the volume it is leaving); its first step then does the pending
    // boundary interaction. Points not on a surface are unaffected by the direction.
    // On a surface (the two directions give different volumes) the start point is also moved back
    // by 1 nm along -dir, so the tracking navigator cannot put it on the far side (m g * 1 nm ~ 1e-7 neV).
    const G4ThreeVector back = -dir.unit();
    const G4VPhysicalVolume* pvFwd = fNavigator->LocateGlobalPointAndSetup(pos, &dir, false, false);
    const G4VPhysicalVolume* pv    = fNavigator->LocateGlobalPointAndSetup(pos, &back, false, false);
    G4ThreeVector startPos = pos;
    if (pvFwd != pv) {
      startPos = pos + 1e-6*mm*back;
      pv = fNavigator->LocateGlobalPointAndSetup(startPos, nullptr, false, true);
      ++fEnsembleOnSurface;
      G4cout << "*** Ensemble line " << fEnsembleIndex - 1 << " on a surface (" << pvFwd->GetName() << " ahead): started 1 nm back in "
             << (pv ? pv->GetName() : G4String("nothing")) << " (on-surface so far " << fEnsembleOnSurface << ")" << G4endl;
    }
    if (!IsBirthVolume(pv)) {
      ++fEnsembleSkipped;
      G4cout << "*** Ensemble line " << fEnsembleIndex - 1 << " skipped: inside "
             << (pv ? pv->GetName() : G4String("nothing")) << " (skipped so far " << fEnsembleSkipped << ")" << G4endl;
      continue;
    }
    ++fEnsembleUsed;
    const G4double particleEnergy = r[0]*1e-9*eV;
    fParticleGun->SetParticlePosition(startPos);
    fParticleGun->SetParticleEnergy(particleEnergy);
    fParticleGun->SetParticleMomentumDirection(dir.unit());
    fParticleGun->SetParticleTime(r[7]*ns);
    G4cout << "E = " << particleEnergy << G4endl;
    std::ofstream myfile("start.txt", std::ofstream::app); myfile.precision(12);
    myfile << particleEnergy*1e15 << " " << dir.x() << " " << dir.y() << " " << dir.z() << " "
           << startPos.x() << " " << startPos.y() << " " << startPos.z() << std::endl;
    fParticleGun->GeneratePrimaryVertex(anEvent);
    return;
  }
}

void ExUCNPrimaryGeneratorAction::SetMode(const G4String& m)
{
  if (m != "spectrum" && m != "monoKE" && m != "monoTE" && m != "continue")
    G4Exception("ExUCNPrimaryGeneratorAction::SetMode", "UCNGUN010", FatalException,
                ("/gun/mode must be spectrum, monoKE, monoTE or continue, not " + m).c_str());
  fMode = m; G4cout << "*** Gun mode: " << fMode << G4endl;
}
void ExUCNPrimaryGeneratorAction::SetPosDist(const G4String& m)
{
  if (m != "uniform" && m != "centreline" && m != "point")
    G4Exception("ExUCNPrimaryGeneratorAction::SetPosDist", "UCNGUN011", FatalException,
                ("/gun/posDist must be uniform, centreline or point, not " + m).c_str());
  fPosDist = m; G4cout << "*** Gun position distribution: " << fPosDist << G4endl;
}
void ExUCNPrimaryGeneratorAction::SetDirDist(const G4String& m)
{
  if (m != "isotropic" && m != "axial" && m != "radial" && m != "fixed")
    G4Exception("ExUCNPrimaryGeneratorAction::SetDirDist", "UCNGUN012", FatalException,
                ("/gun/dirDist must be isotropic, axial, radial or fixed, not " + m).c_str());
  fDirDist = m; G4cout << "*** Gun direction distribution: " << fDirDist << G4endl;
}
void ExUCNPrimaryGeneratorAction::SetGunPosition(const G4ThreeVector& p) { fGunPos = p; }
void ExUCNPrimaryGeneratorAction::SetGunDirComponent(G4int i, G4double v) { fGunDir[i] = v; }
void ExUCNPrimaryGeneratorAction::SetTERefY(G4double y) { fTERefY = y; fTERefSet = true; }
void ExUCNPrimaryGeneratorAction::SetZRange(G4double zlo, G4double zhi) { fZLo = zlo; fZHi = zhi; fZRangeSet = true; }
void ExUCNPrimaryGeneratorAction::SetEnsembleFile(const G4String& f) { fEnsembleFile = f; fEnsembleLoaded = false; fEnsemble.clear(); }
void ExUCNPrimaryGeneratorAction::SetEnsembleOffset(G4int n) { fEnsembleOffset = n; fEnsembleIndex = n; }

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

G4double ExUCNPrimaryGeneratorAction::Espec(G4String fnam){

G4double e = G4UniformRand();
   double energy = 0;
   double sum = 0;
   double ref = 0;
   double refold = 0;
   int i = 0;
   int k = 0;
   double entries[1000];
   double velo[1000];

    int n = read_two_column_file(fnam, velo, entries, 1000);

     ref = 0;
     sum = 0;
       for (int a = 0; a <n;a++){
       sum += entries[a];
       		}

     for (k =0;k<n; k++){
        refold = ref;
        ref = ref + entries[k] / sum;

        if (e < ref){
         energy = (velo[k]-velo[k-1])/(ref-refold) * (e-refold) + velo[k-1];

        return energy;
        }
     }
     //}

   //}
   return e;
}

int ExUCNPrimaryGeneratorAction::read_two_column_file(const char *filename, double x[], double y[], size_t maxSize) {
        FILE *fp = fopen(filename, "r");
    if (!fp) {
        perror("Spectrum file issue");
        return -1;
    }

    size_t count = 0;
    char line[256];

    while (fgets(line, sizeof(line), fp)) {
        // Kommentarzeilen überspringen
        if (line[0] == '#') {
            continue;
        }
        double val1, val2;
        if (sscanf(line, "%lf %lf", &val1, &val2) == 2) {
            if (count < maxSize) {
                x[count] = val1;
                y[count] = val2;
                count++;
            //G4cout << " v 1 " << val1 << ", v2 " << val2 << G4endl;
            } else {
                fprintf(stderr, "Maximale Grö?~_e erreicht (%zu Werte)\n", maxSize);
                break;
            }
        }
    }
    fclose(fp);
    return (int)count;
}


void ExUCNPrimaryGeneratorAction::SetGunEnergy_neV(G4double e)
{
  gunEnergy_neV = e ;
  G4cout << " Energy the gun = " << gunEnergy_neV << " neV" << G4endl;
}

// SBI v2
// This function takes a user input to uniformly add a number betwenn [0, tA] to the particle time
void ExUCNPrimaryGeneratorAction::SettA(G4double e)
{
	tA = e;
	G4cout << "Note: Particles will be initialised with times uniformly spread over [0, " << tA << "]." << G4endl;
} 
//

void ExUCNPrimaryGeneratorAction::SetEspec(G4String fil){
Especfile = fil;
//G4cout << " set energy spec " << fil << G4endl;
}



//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
