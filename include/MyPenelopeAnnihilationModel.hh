#ifndef MYPENELOPEANNIHILATIONMODEL_HH
#define MYPENELOPEANNIHILATIONMODEL_HH

#include "G4PenelopeAnnihilationModel.hh"
#include "G4SystemOfUnits.hh"

class G4ParticleDefinition;

class MyPenelopeAnnihilationModel : public G4PenelopeAnnihilationModel
{
public:
    // using G4PenelopeAnnihilationModel::G4PenelopeAnnihilationModel;

    MyPenelopeAnnihilationModel();
    ~MyPenelopeAnnihilationModel() override = default;

    G4double ComputeCrossSectionPerAtom(
        const G4ParticleDefinition* particle,
        G4double energy,
        G4double Z,
        G4double A,
        G4double cut,
        G4double emax) override;

    void Initialise(
        const G4ParticleDefinition* particle,
        const G4DataVector& cuts
        ) override;

    // G4double CrossSectionPerVolume(
    //     const G4Material* material,
    //     const G4ParticleDefinition* particle,
    //     G4double kineticEnergy,
    //     G4double cutEnergy,
    //     G4double maxEnergy
    //     ) override;

private:
    G4double ScaleFactor(G4double E) const;
};

#endif