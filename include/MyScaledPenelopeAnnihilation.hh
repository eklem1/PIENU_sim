#ifndef MyScaledPenelopeAnnihilation_HH
#define MyScaledPenelopeAnnihilation_HH

#include "G4PenelopeAnnihilationModel.hh"
#include "G4SystemOfUnits.hh"

class G4ParticleDefinition;

class MyScaledPenelopeAnnihilation : public G4PenelopeAnnihilationModel
{
public:
    // using G4PenelopeAnnihilationModel::G4PenelopeAnnihilationModel;

    MyScaledPenelopeAnnihilation();
    ~MyScaledPenelopeAnnihilation() override = default;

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

private:
    G4double ScaleFactor(G4double E) const;
};

#endif