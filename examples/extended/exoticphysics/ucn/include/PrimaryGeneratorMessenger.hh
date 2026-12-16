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
// Please cite the following paper if you use this software
// Nucl.Instrum.Meth.B260:20-27, 2007

#ifndef PrimaryGeneratorMessenger_h
#define PrimaryGeneratorMessenger_h 1

#include "G4UImessenger.hh"
#include "G4UIcmdWithAnInteger.hh"
#include "G4UImessenger.hh"
#include "ExUCNPrimaryGeneratorAction.hh"

class PrimaryGeneratorAction;

///////
class G4UIdirectory;
class G4UIcmdWithAString;
class G4UIcmdWithADouble;
class G4UIcmdWithADoubleAndUnit;
class G4UIcmdWith3Vector;
class G4UIcmdWith3VectorAndUnit;



//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

class PrimaryGeneratorMessenger: public G4UImessenger
{
  public:
    
   PrimaryGeneratorMessenger(ExUCNPrimaryGeneratorAction*);
//     PrimaryGeneratorMessenger();
   ~PrimaryGeneratorMessenger();
    
    void SetNewValue(G4UIcommand*, G4String);
    
  private:
    
    ExUCNPrimaryGeneratorAction* fAction;

   //G4string especfile;
    G4UIcmdWith3VectorAndUnit* setGunPositionCmd;
    G4UIcmdWithADouble* setxGunDirectionCmd;
    G4UIcmdWithADouble* setyGunDirectionCmd;
    G4UIcmdWithADouble* setzGunDirectionCmd;
    G4UIcmdWithADouble* setGunEnergy_neVCmd;
    G4UIcmdWithADouble* setGunDirectionRangeCmd;
    G4UIcmdWithADoubleAndUnit* setGunMaxRadCmd;
    G4UIdirectory*     gunDirectory;
    G4UIcmdWithAString* setEspecCmd;
    G4UIcmdWithAString* setAngspecCmd;
    G4UIcmdWithAString* setAngspeclogCmd;
    // SBI v2 
    G4UIcmdWithADouble* settACmd;
    // End SBI v2
    // t0 sandbox
    G4UIcmdWithAString* setModeCmd;
    G4UIcmdWithAString* setPosDistCmd;
    G4UIcmdWithAString* setDirDistCmd;
    G4UIcmdWithADouble* setTERefYCmd;
    G4UIcmdWithAString* setZRangeCmd;
    G4UIcmdWithAString* setEnsembleFileCmd;
    G4UIcmdWithAnInteger* setEnsembleOffsetCmd;

};

#endif

