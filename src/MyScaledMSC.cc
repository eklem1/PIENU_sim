#include "MyScaledMSC.hh"
#include "G4SystemOfUnits.hh"
/*
Emma - custom cs scaling for MSC
- might need something to do with internal scattering distributions and transport quantities too
*/


MyScaledMSC::MyScaledMSC()
    : G4GoudsmitSaundersonMscModel("MyScaledMSC")
{
}

// will use logarithmically spaced energy points used to build the MSC cross-section table.
G4double MyScaledMSC::CrossSectionPerVolume(
    const G4Material* material,
    const G4ParticleDefinition* particle,
    G4double kineticEnergy,
    G4double cutEnergy,
    G4double maxEnergy)
{

    G4double sigma = G4GoudsmitSaundersonMscModel::CrossSectionPerVolume(
            material, particle, kineticEnergy,
            cutEnergy, maxEnergy);

    // Example energy-dependent scaling
    G4double scale = 1.0;

    if (kineticEnergy >= 10.0*MeV)
        scale = 2.0;

    //to ensure it's working
    // G4cout << "old: " << sigma <<", new: "<< sigma * scale <<", at E: " << kineticEnergy << G4endl;

    return sigma * scale;
}