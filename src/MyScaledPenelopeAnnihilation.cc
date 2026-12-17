#include "MyScaledPenelopeAnnihilation.hh"
#include "G4ParticleDefinition.hh"
#include <cmath>

/*
Emma - custom cs scaling for annihilation
- only effects anni in flight
*/

//rename the process so it has a different name
MyScaledPenelopeAnnihilation::MyScaledPenelopeAnnihilation()
    : G4PenelopeAnnihilationModel(nullptr, "MyScaledPenelopeAnnihilation")
{
}

// inialization, mostly just to make sure it's being used
void MyScaledPenelopeAnnihilation::Initialise(
    const G4ParticleDefinition* particle,
    const G4DataVector& cuts)
{
    G4cout << "MyScaledPenelopeAnnihilation::Initialise called!" << G4endl;

    G4PenelopeAnnihilationModel::Initialise(particle, cuts);
}

G4double MyScaledPenelopeAnnihilation::ComputeCrossSectionPerAtom(
    const G4ParticleDefinition* particle,
    G4double energy,
    G4double Z,
    G4double A,
    G4double cut,
    G4double emax)
{
    G4double xs =
        G4PenelopeAnnihilationModel::ComputeCrossSectionPerAtom(
            particle, energy, Z, A, cut, emax);

    G4double newCS = xs * ScaleFactor(energy);

    //to ensure it's working
    // G4cout << "old: " << xs <<", new: "<< newCS <<", at E: " << energy << G4endl;

    return newCS;
}

G4double MyScaledPenelopeAnnihilation::ScaleFactor(G4double E) const
{
    return 1.5; //1.0 * std::log10(E / MeV);
}
