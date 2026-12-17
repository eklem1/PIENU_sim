#include "PhysicsList.hh"
#include "PhysicsListMessenger.hh"

#include "G4LossTableManager.hh"

#include "G4ProcessManager.hh"
#include "G4ParticleTypes.hh"
#include "G4ParticleTable.hh"

#include "G4PhysListFactory.hh"

#include "G4Gamma.hh"
#include "G4Electron.hh"
#include "G4Positron.hh"

#include "StepMax.hh"
#include "ExtraPhysics.hh"
//#include "G4OpticalPhysics.hh"

#include "G4ProcessTable.hh"
#include "G4ParticleTable.hh"

#include "G4PionDecayMakeSpin.hh"
#include "G4DecayWithSpinDepol.hh"

#include "G4DecayTable.hh"

#include "G4MuonDecayChannelWithSpin.hh"
#include "G4MuonDecayChannel.hh"
#include "G4MuonDecayChannelM.hh"

#include "G4MuonRadiativeDecayChannelWithSpin.hh"
#include "G4SystemOfUnits.hh"
#include "G4PhysicalConstants.hh"

//for modifying cross sections
#include "G4eplusAnnihilation.hh"
#include "MyScaledPenelopeAnnihilation.hh"

#include "G4eMultipleScattering.hh"
#include "MyScaledMSC.hh"

#include "G4eIonisation.hh"
#include "MyScaledIonisation.hh"

// #include "G4ComptonScattering.hh"
// #include "G4PenelopeComptonModel.hh"

PhysicsList::PhysicsList(G4String physicsList) : G4VModularPhysicsList()
{
    G4LossTableManager::Instance();    

    defaultCutValue  = 1.*mm;
    fCutForGamma     = 1*mm;
    fCutForElectron  = 0.1*mm;
    fCutForPositron  = 0.1*mm;

    //   radMuonDecayBR   = 0.014;
    radMuonDecayBR   = 0.009;

    fMessenger = new PhysicsListMessenger(this);

    SetVerboseLevel(0);

    G4PhysListFactory factory;
    G4VModularPhysicsList* phys = 0;

    if(factory.IsReferencePhysList(physicsList))
      phys =factory.GetReferencePhysList(physicsList);

    // Physics List is defined via environment variable PHYSLIST
    if(!phys) phys = factory.ReferencePhysList();

    for (G4int i = 0; ; ++i) {
       G4VPhysicsConstructor* elem =
                  const_cast<G4VPhysicsConstructor*> (phys->GetPhysics(i));
       if (elem == NULL) break;
       G4cout << "RegisterPhysics: " << elem->GetPhysicsName() << G4endl;
       RegisterPhysics(elem);
    }

    RegisterPhysics(new ExtraPhysics());
    //RegisterPhysics(new G4OpticalPhysics());

    stepMaxProcess = new StepMax();
}

PhysicsList::~PhysicsList()
{
    if (fMessenger) delete fMessenger;

    if (stepMaxProcess) delete stepMaxProcess;
}

void PhysicsList::ConstructParticle()
{
    G4VModularPhysicsList::ConstructParticle();

    G4DecayTable* MuonPlusDecayTable = new G4DecayTable();
    G4DecayTable* MuonMinusDecayTable = new G4DecayTable();

    G4double br = 1. - radMuonDecayBR;
    if (br > 0.) {

      
      MuonPlusDecayTable -> Insert(new
                           G4MuonDecayChannelWithSpin("mu+",br));
      MuonMinusDecayTable -> Insert(new
				    G4MuonDecayChannelWithSpin("mu-",br));
      

            
      /*
      //Massive Nu Decay
      MuonPlusDecayTable -> Insert(new
				    G4MuonDecayChannelM("mu+",br));
      MuonMinusDecayTable -> Insert(new
				    G4MuonDecayChannelM("mu-",br));
      */

    }
    
    br = radMuonDecayBR;
    if (br > 0.) {
      
      MuonPlusDecayTable -> Insert(new
				   G4MuonRadiativeDecayChannelWithSpin("mu+",br));
      MuonMinusDecayTable -> Insert(new
				    G4MuonRadiativeDecayChannelWithSpin("mu-",br));      
      
      /*
      //Massive Nu Decay
      MuonPlusDecayTable -> Insert(new
				   G4MuonDecayChannelM("mu+",br));
      MuonMinusDecayTable -> Insert(new
				    G4MuonDecayChannelM("mu-",br));
      */
    }
    
    G4MuonPlus::MuonPlusDefinition()   -> SetDecayTable(MuonPlusDecayTable);
    G4MuonMinus::MuonMinusDefinition() -> SetDecayTable(MuonMinusDecayTable);
}

void PhysicsList::ConstructProcess()
{
    G4VModularPhysicsList::ConstructProcess();

    G4DecayWithSpinDepol* decayWithSpin = new G4DecayWithSpinDepol();

    G4ProcessTable* processTable = G4ProcessTable::GetProcessTable();

    G4VProcess* decay;
    decay = processTable->FindProcess("Decay",G4MuonPlus::MuonPlus());

    G4ProcessManager* fManager;
    fManager = G4MuonPlus::MuonPlus()->GetProcessManager();

    if (fManager) {
      if (decay) fManager->RemoveProcess(decay);
      fManager->AddProcess(decayWithSpin);
      // set ordering for PostStepDoIt and AtRestDoIt
      fManager ->SetProcessOrdering(decayWithSpin, idxPostStep);
      fManager ->SetProcessOrdering(decayWithSpin, idxAtRest);
    }

    decay = processTable->FindProcess("Decay",G4MuonMinus::MuonMinus());

    fManager = G4MuonMinus::MuonMinus()->GetProcessManager();

    if (fManager) {
      if (decay) fManager->RemoveProcess(decay);
      fManager->AddProcess(decayWithSpin);
      // set ordering for PostStepDoIt and AtRestDoIt
      fManager ->SetProcessOrdering(decayWithSpin, idxPostStep);
      fManager ->SetProcessOrdering(decayWithSpin, idxAtRest);
    }

    G4PionDecayMakeSpin* poldecay = new G4PionDecayMakeSpin();

    decay = processTable->FindProcess("Decay",G4PionPlus::PionPlus());

    fManager = G4PionPlus::PionPlus()->GetProcessManager();

    if (fManager) {
      if (decay) fManager->RemoveProcess(decay);
      fManager->AddProcess(poldecay);
      // set ordering for PostStepDoIt and AtRestDoIt
      fManager ->SetProcessOrdering(poldecay, idxPostStep);
      fManager ->SetProcessOrdering(poldecay, idxAtRest);
    }

    decay = processTable->FindProcess("Decay",G4PionMinus::PionMinus());

    fManager = G4PionMinus::PionMinus()->GetProcessManager();

    if (fManager) {
      if (decay) fManager->RemoveProcess(decay);
      fManager->AddProcess(poldecay);
      // set ordering for PostStepDoIt and AtRestDoIt
      fManager ->SetProcessOrdering(poldecay, idxPostStep);
      fManager ->SetProcessOrdering(poldecay, idxAtRest);
    }

    /////////////
    //change processes for gammas
    auto* gamma = G4Gamma::GammaDefinition();
    auto* pm = gamma->GetProcessManager();
    auto* pv = pm->GetProcessList();

    // for (int i=0; i<pv->size(); ++i)
    // {
    //     auto* proc = (*pv)[i];
    //     G4cout << "NAME " << proc->GetProcessName() << G4endl;

    //     if (proc->GetProcessName() == "compt")
    //     {
    //         G4cout << "could replace compton" << G4endl;
    //     }
    // }

    //changed processes for positrons
    auto* positron = G4Positron::PositronDefinition();
    pm = positron->GetProcessManager();
    pv = pm->GetProcessList();

    for (int i=0; i<pv->size(); ++i){
        auto* proc = (*pv)[i];
        G4cout << "NAME " << proc->GetProcessName() << G4endl;

        if (proc->GetProcessName() == "annihil"){
            G4cout << "Replacing Annihilation model" << G4endl;
            //first remove the old one:
            pm->RemoveProcess(proc);
            //then put in the new one
            auto* NewAnni = new G4eplusAnnihilation();
            auto* model = new MyScaledPenelopeAnnihilation();

            model->SetLowEnergyLimit(0.1*keV);
            model->SetHighEnergyLimit(100.0*GeV);

            NewAnni->SetEmModel(model, 1); //assigns the model to slot 1 of the process
            pm->AddProcess(NewAnni, 0, -1, 4);
        }

        if (proc->GetProcessName() == "msc"){
            G4cout << "Replacing MSC model" << G4endl;
            //first remove the old one:
            pm->RemoveProcess(proc);

            //then put in the new one
            auto* newMsc = new G4eMultipleScattering();
            auto* model = new MyScaledMSC();

            model->SetLowEnergyLimit(0.1*keV);
            model->SetHighEnergyLimit(100.0*GeV);

            newMsc->SetEmModel(model, 1); //assigns the model to slot 1 of the process
            pm->AddProcess(newMsc, -1, 1, 1);
        }
        
        if (proc->GetProcessName() == "eIoni"){
            G4cout << "Replacing eIoni model" << G4endl;
            //first remove the old one:
            pm->RemoveProcess(proc);

            //then put in the new one
            auto* neweIon = new G4eIonisation();
            auto* model = new MyScaledIonisation();

            model->SetLowEnergyLimit(0.1*keV);
            model->SetHighEnergyLimit(100.0*GeV);

            neweIon->SetEmModel(model, 1); //assigns the model to slot 1 of the process
            pm->AddProcess(neweIon, -1, 1, 1);
        }

    }

    AddStepMax();
}

void PhysicsList::SetCuts()
{
    if (verboseLevel >0) {
        G4cout << "PhysicsList::SetCuts:";
        G4cout << "CutLength : " << G4BestUnit(defaultCutValue,"Length")
               << G4endl;
    }

    // set cut values for gamma at first and for e- second and next for e+,
    // because some processes for e+/e- need cut values for gamma
    SetCutValue(fCutForGamma, "gamma");
    SetCutValue(fCutForElectron, "e-");
    SetCutValue(fCutForPositron, "e+");

    if (verboseLevel>0) DumpCutValuesTable();
}

void PhysicsList::SetCutForGamma(G4double cut)
{
    fCutForGamma = cut;
    SetParticleCuts(fCutForGamma, G4Gamma::Gamma());
}

void PhysicsList::SetCutForElectron(G4double cut)
{
    fCutForElectron = cut;
    SetParticleCuts(fCutForElectron, G4Electron::Electron());
}

void PhysicsList::SetCutForPositron(G4double cut)
{
    fCutForPositron = cut;
    SetParticleCuts(fCutForPositron, G4Positron::Positron());
}

void PhysicsList::SetStepMax(G4double step)
{
  MaxChargedStep = step ;
  stepMaxProcess->SetStepMax(MaxChargedStep);
}

StepMax* PhysicsList::GetStepMaxProcess()
{
  return stepMaxProcess;
}

void PhysicsList::AddStepMax()
{
  // Step limitation seen as a process

  GetParticleIterator()->reset();
  while ((*GetParticleIterator())()){
      G4ParticleDefinition* particle = GetParticleIterator()->value();
      G4ProcessManager* pmanager = particle->GetProcessManager();

      if (stepMaxProcess->IsApplicable(*particle) && !particle->IsShortLived())
      {
         if (pmanager) pmanager ->AddDiscreteProcess(stepMaxProcess);
      }
  }
}
/*
void PhysicsList::SetRadMuonDecayBR(G4double br)
{
  radMuonDecayBR = br;
}
*/
