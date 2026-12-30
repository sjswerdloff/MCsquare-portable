// xs.cc: Geant4's proton cross sections on single elements, two ways (validation/topas_metals/PLAN.md, part A2).
//
//   xs print LIST
//       Asks G4HadronicProcessStore for the elastic and inelastic cross section per atom of protons on natural
//       O, Al, Ca, Ti, Fe, Cu, Pb. One line per element and energy:  print LIST ELEMENT A E_MeV elastic_b inelastic_b
//   xs count LIST ELEMENT E_MeV PROTONS SEED AREAL_G_CM2
//       Shoots protons at a foil of that element (1 g/cm3, thickness AREAL_G_CM2 cm, 1 m wide, in vacuum) and counts
//       what happens to each primary inside the foil. One line of key=value pairs starting with "count".
//
// LIST is bic or bert: the modules of the TOPAS arms of this study, in the same order
// (G4EmStandardPhysics, G4HadronPhysicsQGSP_BIC_HP or _BERT_HP, G4DecayPhysics, G4IonBinaryCascadePhysics,
// G4HadronElasticPhysicsHP, G4StoppingPhysics), production cut 0.05 mm.
//
// Counters of "count" (primary proton only; every secondary is discarded when it is made):
//   n_inel        primaries that ended in protonInelastic
//   n_inel_first  ... with no hadElastic before it
//   n_el_first    primaries whose first nuclear event was hadElastic
//   n_el          hadElastic events on primaries (all of them)
//   n_el_killed   hadElastic events after which the primary was no longer alive (expected 0)
//   n_other       other hadronic processes on the primary (expected 0)
//   n_inel_null   protonInelastic steps that left the primary alive (expected 0, see below)
//   n_el_null     hadElastic steps with no recoil made and no recoil energy deposited (expected 0, see below)
//   elstep_T      hadElastic events whose own step turned the proton by more than T degrees (laboratory)
//   exit_el_T     primaries that left the foil more than T degrees from the beam axis, with a hadElastic event
//   exit_noel_T   the same without one: Coulomb scattering alone
//   n_exit, mean_exit_MeV   primaries that left the foil, and their mean kinetic energy
// Geant4 by default samples hadronic interactions with its "integral approach": a step can be limited by
// hadElastic or protonInelastic and then end with no interaction (G4HadronicProcess::PostStepDoIt, "No interaction").
// Counting by process name then counts too many: the first version of this program did, by up to 44%. "count"
// therefore switches the integral approach off (G4HadronicParameters), which leaves the physics unchanged, and the two
// _null counters show that no step without effect is left.
// Serial on purpose: run several processes side by side.
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "G4Box.hh"
#include "G4DecayPhysics.hh"
#include "G4Element.hh"
#include "G4EmStandardPhysics.hh"
#include "G4HadronElasticPhysicsHP.hh"
#include "G4HadronPhysicsQGSP_BERT_HP.hh"
#include "G4HadronPhysicsQGSP_BIC_HP.hh"
#include "G4HadronicParameters.hh"
#include "G4HadronicProcessStore.hh"
#include "G4IonBinaryCascadePhysics.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4ParticleGun.hh"
#include "G4PhysicalConstants.hh"
#include "G4Proton.hh"
#include "G4RunManagerFactory.hh"
#include "G4Step.hh"
#include "G4StoppingPhysics.hh"
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"
#include "G4UserStackingAction.hh"
#include "G4UserSteppingAction.hh"
#include "G4VModularPhysicsList.hh"
#include "G4VProcess.hh"
#include "G4VUserActionInitialization.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "Randomize.hh"

namespace {

const std::vector<std::string> kElements = {"O", "Al", "Ca", "Ti", "Fe", "Cu", "Pb"};
const std::vector<double> kEnergies = {50, 100, 130, 150, 170, 200, 225, 250};
const std::vector<double> kAngles = {2.5, 5, 7.5, 10, 15, 20};

struct Counts {
  long n_inel = 0, n_inel_first = 0, n_el_first = 0, n_el = 0, n_el_killed = 0, n_other = 0, n_exit = 0, n_inel_null = 0, n_el_null = 0;
  double sum_exit_MeV = 0;
  std::vector<long> elstep = std::vector<long>(kAngles.size(), 0);
  std::vector<long> exit_el = std::vector<long>(kAngles.size(), 0);
  std::vector<long> exit_noel = std::vector<long>(kAngles.size(), 0);
} gCounts;

class List : public G4VModularPhysicsList {
 public:
  explicit List(const std::string& name) {
    RegisterPhysics(new G4EmStandardPhysics(0));
    if (name == "bic") {
      RegisterPhysics(new G4HadronPhysicsQGSP_BIC_HP(0));
    } else if (name == "bert") {
      RegisterPhysics(new G4HadronPhysicsQGSP_BERT_HP(0));
    } else {
      std::fprintf(stderr, "LIST must be bic or bert\n");
      std::exit(2);
    }
    RegisterPhysics(new G4DecayPhysics(0));
    RegisterPhysics(new G4IonBinaryCascadePhysics(0));
    RegisterPhysics(new G4HadronElasticPhysicsHP(0));
    RegisterPhysics(new G4StoppingPhysics(0));
    SetDefaultCutValue(0.05 * mm);
  }
};

G4Material* ElementMaterial(const std::string& symbol) {
  G4Element* el = G4NistManager::Instance()->FindOrBuildElement(symbol);
  if (el == nullptr) {
    std::fprintf(stderr, "no element %s\n", symbol.c_str());
    std::exit(2);
  }
  auto* m = new G4Material("only_" + symbol, 1.0 * g / cm3, 1);
  m->AddElementByNumberOfAtoms(el, 1);
  return m;
}

// World of vacuum. "print": one small box of every element, so every cross section table is built.
// "count": one foil of the chosen element, centred on the origin, the beam along +z.
class Detector : public G4VUserDetectorConstruction {
 public:
  Detector(std::vector<std::string> symbols, double thickness) : fSymbols(std::move(symbols)), fThickness(thickness) {}
  G4VPhysicalVolume* Construct() override {
    G4Material* vacuum = G4NistManager::Instance()->FindOrBuildMaterial("G4_Galactic");
    auto* worldLog = new G4LogicalVolume(new G4Box("World", 2 * m, 2 * m, 2 * m), vacuum, "World");
    auto* world = new G4PVPlacement(nullptr, {}, worldLog, "World", nullptr, false, 0);
    for (size_t i = 0; i < fSymbols.size(); i++) {
      G4Material* mat = ElementMaterial(fSymbols[i]);
      materials.push_back(mat);
      auto* log = new G4LogicalVolume(new G4Box("Foil", 0.5 * m, 0.5 * m, 0.5 * fThickness), mat, "Foil");
      target = new G4PVPlacement(nullptr, {0, 0, i * 10 * cm}, log, "Foil", worldLog, false, static_cast<int>(i));
    }
    return world;
  }
  std::vector<G4Material*> materials;
  G4VPhysicalVolume* target = nullptr;

 private:
  std::vector<std::string> fSymbols;
  double fThickness;
};

class Gun : public G4VUserPrimaryGeneratorAction {
 public:
  Gun(double energy, double z) {
    fGun.SetParticleDefinition(G4Proton::Definition());
    fGun.SetParticleEnergy(energy);
    fGun.SetParticlePosition({0, 0, z});
    fGun.SetParticleMomentumDirection({0, 0, 1});
  }
  void GeneratePrimaries(G4Event* event) override { fGun.GeneratePrimaryVertex(event); }

 private:
  G4ParticleGun fGun{1};
};

class KillSecondaries : public G4UserStackingAction {
 public:
  G4ClassificationOfNewTrack ClassifyNewTrack(const G4Track* track) override {
    return track->GetParentID() == 0 ? fUrgent : fKill;
  }
};

class Stepping : public G4UserSteppingAction {
 public:
  explicit Stepping(const Detector* detector) : fDetector(detector) {}
  void UserSteppingAction(const G4Step* step) override {
    G4Track* track = step->GetTrack();
    if (track->GetTrackID() != 1) return;
    const G4StepPoint* pre = step->GetPreStepPoint();
    const G4StepPoint* post = step->GetPostStepPoint();
    if (track->GetCurrentStepNumber() == 1) fHadElastic = false;  // a new primary
    if (pre->GetPhysicalVolume() != fDetector->target) return;
    const G4VProcess* process = post->GetProcessDefinedStep();
    const G4String name = process != nullptr ? process->GetProcessName() : G4String("none");
    if (name == "protonInelastic" && track->GetTrackStatus() == fAlive) {
      gCounts.n_inel_null++;
    } else if (name == "protonInelastic") {
      gCounts.n_inel++;
      if (!fHadElastic) gCounts.n_inel_first++;
      track->SetTrackStatus(fStopAndKill);
      return;
    }
    if (name == "hadElastic" && step->GetSecondaryInCurrentStep()->empty() && step->GetNonIonizingEnergyDeposit() <= 0) {
      gCounts.n_el_null++;
    } else if (name == "hadElastic") {
      gCounts.n_el++;
      if (!fHadElastic) gCounts.n_el_first++;
      fHadElastic = true;
      if (track->GetTrackStatus() != fAlive) {
        gCounts.n_el_killed++;
        return;
      }
      const double turn = pre->GetMomentumDirection().angle(post->GetMomentumDirection()) / deg;
      for (size_t i = 0; i < kAngles.size(); i++) {
        if (turn > kAngles[i]) gCounts.elstep[i]++;
      }
    } else if (process != nullptr && process->GetProcessType() == fHadronic) {
      gCounts.n_other++;
    }
    if (post->GetStepStatus() == fGeomBoundary) {
      const double theta = post->GetMomentumDirection().theta() / deg;
      gCounts.n_exit++;
      gCounts.sum_exit_MeV += post->GetKineticEnergy() / MeV;
      for (size_t i = 0; i < kAngles.size(); i++) {
        if (theta > kAngles[i]) (fHadElastic ? gCounts.exit_el : gCounts.exit_noel)[i]++;
      }
      track->SetTrackStatus(fStopAndKill);
    }
  }

 private:
  const Detector* fDetector;
  bool fHadElastic = false;
};

class Actions : public G4VUserActionInitialization {
 public:
  Actions(const Detector* detector, double energy, double z) : fDetector(detector), fEnergy(energy), fZ(z) {}
  void Build() const override {
    SetUserAction(new Gun(fEnergy, fZ));
    SetUserAction(new KillSecondaries);
    SetUserAction(new Stepping(fDetector));
  }

 private:
  const Detector* fDetector;
  double fEnergy, fZ;
};

void PrintDirect(const std::string& list, const std::string& symbol, const G4Material* mat, double energyMeV) {
  const G4Element* el = mat->GetElement(0);
  G4HadronicProcessStore* store = G4HadronicProcessStore::Instance();
  const double elastic = store->GetElasticCrossSectionPerAtom(G4Proton::Definition(), energyMeV * MeV, el, mat) / barn;
  const double inelastic = store->GetInelasticCrossSectionPerAtom(G4Proton::Definition(), energyMeV * MeV, el, mat) / barn;
  std::printf("print %s %s %.4f %.1f %.6f %.6f\n", list.c_str(), symbol.c_str(), el->GetAtomicMassAmu(), energyMeV, elastic, inelastic);
}

}  // namespace

int main(int argc, char** argv) {
  const std::string mode = argc > 1 ? argv[1] : "";
  if (!((mode == "print" && argc == 3) || (mode == "count" && argc == 8))) {
    std::fprintf(stderr, "usage: xs print LIST | xs count LIST ELEMENT E_MeV PROTONS SEED AREAL_G_CM2\n");
    return 2;
  }
  const std::string list = argv[2];
  auto* run = G4RunManagerFactory::CreateRunManager(G4RunManagerType::Serial);
  run->SetUserInitialization(new List(list));
  if (mode == "print") {
    auto* detector = new Detector(kElements, 1 * mm);
    run->SetUserInitialization(detector);
    run->SetUserInitialization(new Actions(detector, 100 * MeV, -1 * cm));
    run->Initialize();
    run->BeamOn(0);
    for (size_t i = 0; i < kElements.size(); i++) {
      for (double e : kEnergies) PrintDirect(list, kElements[i], detector->materials[i], e);
    }
  } else {
    const std::string symbol = argv[3];
    const double energy = std::atof(argv[4]);
    const long protons = std::atol(argv[5]);
    const long seed = std::atol(argv[6]);
    const double areal = std::atof(argv[7]);  // g/cm2; at 1 g/cm3 this is the thickness in cm
    if (energy <= 0 || protons <= 0 || protons > 2000000000L || seed <= 0 || areal <= 0) {
      std::fprintf(stderr, "bad argument\n");
      return 2;
    }
    G4Random::setTheSeed(seed);
    G4HadronicParameters::Instance()->SetEnableIntegralElasticXS(false);
    G4HadronicParameters::Instance()->SetEnableIntegralInelasticXS(false);
    auto* detector = new Detector({symbol}, areal * cm);
    run->SetUserInitialization(detector);
    run->SetUserInitialization(new Actions(detector, energy * MeV, -0.5 * areal * cm - 1 * mm));
    run->Initialize();
    run->BeamOn(static_cast<G4int>(protons));
    PrintDirect(list, symbol, detector->materials[0], energy);
    const double a = detector->materials[0]->GetElement(0)->GetAtomicMassAmu();
    std::printf("count list=%s element=%s A=%.4f E_MeV=%.1f protons=%ld seed=%ld areal_g_cm2=%.4f atoms_per_barn=%.8e", list.c_str(),
                symbol.c_str(), a, energy, protons, seed, areal, areal * 6.02214076e23 / a * 1e-24);
    std::printf(" n_inel_null=%ld n_el_null=%ld", gCounts.n_inel_null, gCounts.n_el_null);
    std::printf(" n_inel=%ld n_inel_first=%ld n_el_first=%ld n_el=%ld n_el_killed=%ld n_other=%ld n_exit=%ld mean_exit_MeV=%.4f",
                gCounts.n_inel, gCounts.n_inel_first, gCounts.n_el_first, gCounts.n_el, gCounts.n_el_killed, gCounts.n_other,
                gCounts.n_exit, gCounts.n_exit > 0 ? gCounts.sum_exit_MeV / gCounts.n_exit : 0.0);
    for (size_t i = 0; i < kAngles.size(); i++) {
      std::printf(" elstep_%g=%ld exit_el_%g=%ld exit_noel_%g=%ld", kAngles[i], gCounts.elstep[i], kAngles[i], gCounts.exit_el[i],
                  kAngles[i], gCounts.exit_noel[i]);
    }
    std::printf("\n");
  }
  delete run;
  return 0;
}
