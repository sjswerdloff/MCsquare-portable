// Electronic stopping power of protons from Geant4, in MeV cm2/g, for the materials whose tables are checked or replaced.
//
// The TOTAL (no cut) is what MCsquare needs: it takes the knock-on electrons above its own cut out of it itself.
// With a cut in keV as the argument, the RESTRICTED stopping power is printed instead: the knock-on electrons above the
// cut are left out. That is what the six faulty tables held (issue #176).
//
// Geant4: S. Agostinelli et al., Nucl. Instrum. Methods A 506 (2003) 250. Built and run by build_and_run.sh.
// Output: one CSV row per energy, 0.5 to 400 MeV in steps of 0.5, one column per material.

#include <cfloat>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <utility>
#include <vector>

#include "G4Box.hh"
#include "G4EmCalculator.hh"
#include "G4EmStandardPhysics_option4.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4Proton.hh"
#include "G4RunManager.hh"
#include "G4SystemOfUnits.hh"
#include "G4VModularPhysicsList.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"

static std::vector<G4Material*> materials;

// Fractions are by mass and may add up to 100 or to 1; they are scaled to 1.
static G4Material* mixture(const char* name, double density, const std::vector<std::pair<const char*, double>>& parts) {
  double sum = 0;
  for (const auto& p : parts) sum += p.second;
  auto* mat = new G4Material(name, density * g / cm3, static_cast<int>(parts.size()));
  for (const auto& p : parts) mat->AddElement(G4NistManager::Instance()->FindOrBuildElement(p.first), p.second / sum);
  return mat;
}

struct Detector : G4VUserDetectorConstruction {
  G4VPhysicalVolume* Construct() override {
    auto* nist = G4NistManager::Instance();
    // Controls: tables that are right in MCsquare.
    for (const char* n : {"G4_WATER", "G4_Cu", "G4_Ti", "G4_P"}) materials.push_back(nist->FindOrBuildMaterial(n));
    // The six. Compositions and densities are those of Materials/<name>/Material_Properties.dat, except that titanium is
    // titanium (the file uses iron's label for it) and boron carbide is B4C (the file uses carbon for its nuclear data).
    materials.push_back(mixture("Ti-6Al-4V", 4.42, {{"H", 0.005214}, {"C", 0.025026}, {"N", 0.006257}, {"O", 0.187696}, {"Al", 6.256517}, {"Ti", 93.501564}, {"Fe", 0.017727}}));
    materials.push_back(mixture("ABS_Resin", 1.001, {{"H", 8.0}, {"C", 82.0}, {"N", 7.5}, {"O", 2.5}}));
    materials.push_back(mixture("Tough_water", 1.018, {{"H", 8.642964}, {"C", 68.993490}, {"N", 2.183275}, {"O", 17.906860}, {"Ca", 2.273410}}));
    materials.push_back(mixture("tantalum", 16.654, {{"Ta", 1.0}}));
    materials.push_back(mixture("Brass", 8.4, {{"Cu", 86.377290}, {"Pb", 13.622710}}));
    materials.push_back(mixture("Boron_Carbide", 2.52, {{"B", 4 * 10.811}, {"C", 12.011}}));
    // For comparison only: Geant4's own (NIST) boron carbide and brass, with their measured mean excitation energies, the
    // common machining brass CuZn39Pb3, and the titanium alloy with its 4% vanadium.
    for (const char* n : {"G4_BORON_CARBIDE", "G4_BRASS"}) materials.push_back(nist->FindOrBuildMaterial(n));
    materials.push_back(mixture("Brass_CuZn39Pb3", 8.4, {{"Cu", 57.0}, {"Zn", 40.5}, {"Pb", 2.5}}));
    materials.push_back(mixture("Ti-6Al-4V_with_V", 4.42, {{"Ti", 90.0}, {"Al", 6.0}, {"V", 4.0}}));

    // Geant4 only calculates for materials that are in the geometry: one small box each.
    auto* vacuum = nist->FindOrBuildMaterial("G4_Galactic");
    auto* world = new G4LogicalVolume(new G4Box("world", 1 * m, 1 * m, 1 * m), vacuum, "world");
    auto* placed = new G4PVPlacement(nullptr, {}, world, "world", nullptr, false, 0);
    for (size_t i = 0; i < materials.size(); i++) {
      auto* box = new G4LogicalVolume(new G4Box("box", 1 * cm, 1 * cm, 1 * cm), materials[i], "box");
      new G4PVPlacement(nullptr, {0, 0, (static_cast<double>(i) - 8) * 5 * cm}, box, "box", world, false, static_cast<int>(i));
    }
    return placed;
  }
};

struct Physics : G4VModularPhysicsList {
  Physics() { RegisterPhysics(new G4EmStandardPhysics_option4(0)); }
};

struct NoBeam : G4VUserPrimaryGeneratorAction {
  void GeneratePrimaries(G4Event*) override {}
};

int main(int argc, char** argv) {
  double cut = DBL_MAX;
  if (argc > 1) {
    char* end = nullptr;
    cut = std::strtod(argv[1], &end) * keV;
    if (end == argv[1] || *end != '\0' || !(cut > 0)) {
      std::fprintf(stderr, "usage: %s [cut in keV, above 0]\n", argv[0]);
      return 2;
    }
  }
  G4RunManager run;
  run.SetVerboseLevel(0);
  run.SetUserInitialization(new Detector);
  auto* physics = new Physics;
  physics->SetVerboseLevel(0);
  run.SetUserInitialization(physics);
  run.SetUserAction(new NoBeam);
  run.Initialize();
  run.BeamOn(0);

  std::FILE* out = std::fopen("stopping.csv", "w");
  if (out == nullptr) {
    std::perror("stopping.csv");
    return 1;
  }
  std::fprintf(out, "MeV");
  for (auto* mat : materials) std::fprintf(out, ",%s", mat->GetName().c_str());
  std::fprintf(out, "\n");
  for (auto* mat : materials)
    std::printf("material %s density %.4f g/cm3, mean excitation energy %.1f eV, electrons %.5e /cm3\n", mat->GetName().c_str(),
                mat->GetDensity() / (g / cm3), mat->GetIonisation()->GetMeanExcitationEnergy() / eV, mat->GetElectronDensity() * cm3);
  G4EmCalculator calculator;
  for (int row = 1; row <= 800; row++) {
    double energy = 0.5 * row;
    std::fprintf(out, "%.1f", energy);
    for (auto* mat : materials) {
      double value = calculator.ComputeElectronicDEDX(energy * MeV, G4Proton::Proton(), mat, cut) / mat->GetDensity();
      std::fprintf(out, ",%.8f", value / (MeV * cm2 / g));
    }
    std::fprintf(out, "\n");
  }
  if (std::fclose(out) != 0) {
    std::perror("stopping.csv");
    return 1;
  }
  return 0;
}
