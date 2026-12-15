#include "MyPenelopeAnnihilationModel.hh"

#include "G4ParticleDefinition.hh"

#include <cmath>

//rename the process so it has a different name
MyPenelopeAnnihilationModel::MyPenelopeAnnihilationModel()
    : G4PenelopeAnnihilationModel(nullptr, "MyPenelopeAnnihilationModel")
{
}

// inialization, mostly just to make sure it's being used
void MyPenelopeAnnihilationModel::Initialise(
    const G4ParticleDefinition* particle,
    const G4DataVector& cuts)
{
    G4cout << "MyPenelopeAnnihilationModel::Initialise called!" << G4endl;

    G4PenelopeAnnihilationModel::Initialise(particle, cuts);
}

G4double MyPenelopeAnnihilationModel::ComputeCrossSectionPerAtom(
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

// G4double MyPenelopeAnnihilationModel::CrossSectionPerVolume(
//     const G4Material* material,
//     const G4ParticleDefinition* particle,
//     G4double kineticEnergy,
//     G4double cutEnergy,
//     G4double maxEnergy)
// {
//     G4cout << "MyPenelopeAnnihilationModel::CrossSectionPerVolume called! E = "
//            << kineticEnergy/MeV << " MeV"
//            << G4endl;

//     return G4PenelopeAnnihilationModel::CrossSectionPerVolume(
//         material, particle, kineticEnergy,
//         cutEnergy, maxEnergy);
// }

G4double MyPenelopeAnnihilationModel::ScaleFactor(G4double E) const
{

    return 1.5; //1.0 * std::log10(E / MeV);
}
