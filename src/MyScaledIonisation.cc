#include "MyScaledIonisation.hh"
#include "G4SystemOfUnits.hh"
/*
Emma - custom cs scaling for ionization - NOT WORKING
- will change only discrete ionization
*/


MyScaledIonisation::MyScaledIonisation()
    : G4PenelopeIonisationModel(nullptr, "MyScaledIonisation")
{
}

// will use logarithmically spaced energy points used to build the MSC cross-section table.
G4double MyScaledIonisation::CrossSectionPerVolume(
    const G4Material* material,
    const G4ParticleDefinition* particle,
    G4double kineticEnergy,
    G4double cutEnergy,
    G4double maxEnergy)
{

    G4double sigma = G4PenelopeIonisationModel::CrossSectionPerVolume(
            material, particle, kineticEnergy,
            cutEnergy, maxEnergy);

    // Example energy-dependent scaling
    G4double scale = 1.0;

    if (kineticEnergy >= 10.0*MeV)
        scale = 2.0;

    //to ensure it's working
    G4cout << "old: " << sigma <<", new: "<< sigma * scale <<", at E: " << kineticEnergy << G4endl;

    return sigma * scale;
}