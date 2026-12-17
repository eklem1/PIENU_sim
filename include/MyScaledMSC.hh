#ifndef MyScaledMSC_h
#define MyScaledMSC_h

#include "G4GoudsmitSaundersonMscModel.hh"

class MyScaledMSC : public G4GoudsmitSaundersonMscModel
{
public:
    MyScaledMSC();
    ~MyScaledMSC() override = default;

    G4double CrossSectionPerVolume(
        const G4Material* material,
        const G4ParticleDefinition* particle,
        G4double kineticEnergy,
        G4double cutEnergy,
        G4double maxEnergy
    ) override;
};


#endif