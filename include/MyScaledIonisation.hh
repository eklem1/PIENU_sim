#ifndef MyScaledIonisation_h
#define MyScaledIonisation_h

#include "G4PenelopeIonisationModel.hh"

class MyScaledIonisation : public G4PenelopeIonisationModel
{
public:
    MyScaledIonisation();
    ~MyScaledIonisation() override = default;

    G4double CrossSectionPerVolume(
        const G4Material* material,
        const G4ParticleDefinition* particle,
        G4double kineticEnergy,
        G4double cutEnergy,
        G4double maxEnergy
    ) override;
};


#endif