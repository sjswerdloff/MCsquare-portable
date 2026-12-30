"""Builds one slab case, runs MCsquare on it, and returns the beam width at each scoring plane.

Geometry (depth measured from the upstream face of the slab, which is the entrance face of the grid):
slab | gap | scoring sheet | gap | scoring sheet ... Each sheet is one voxel deep and holds only 0.002 g/cm2 of
hydrogen. The gap has a density of 1e-9 g/cm3. Why sheets: a very thin gas gives an energy signal that is nearly all
straggling noise, and ordinary air scatters the beam itself. Hydrogen gives the most energy for the
least scattering: a sheet scatters by about 0.4 mrad at 100 MeV and half of that at 220 MeV.

The phantom has ONE voxel across the beam, as wide as the whole grid; the pixels are the engine's independent scoring
grid. Why: the engine ends every step at a voxel face and adds a fixed 0.5 to 2 micrometres. In single precision, a proton
with a small sideways direction that meets a side face can then fail to cross it, and creeps along it. In a gap without
scattering that takes very long and puts false energy on the faces. Without side faces it cannot happen.

The engine travels along -y and enters through the face at y = NY. Nothing is ever deleted: a run that already has its
result file is read, not repeated.
"""

import json
import os
import subprocess
from dataclasses import asdict, dataclass

import numpy as np
from extract import fit_map

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
BINARY = os.path.join(REPO, "MCsquare_arm64")
THREADS = 6
LABEL = {"lucite": 64, "aluminium": 5}  # Materials/list.dat: 64 PMMA, 5 aluminium
DENSITY = {"lucite": 1.19, "aluminium": 2.70}  # g/cm3, Table I of the paper
AIR_LABEL, AIR_DENSITY = 13, 1.20479e-3
GAP_DENSITY = 1e-9
SHEET_LABEL, SHEET_G_CM2 = 1, 2e-3
Z_MEASURE = 81.0  # cm from the upstream face of the slab to the detector
Z_LAST = 110.0
NX = 129  # odd: the beam axis is the centre of a voxel


# How the Gaussian is fitted: range in sigma, and whether every radius counts the same (the paper's way).
FITS = {"profile": (4.0, True), "2": (2.0, False), "2.5": (2.5, False), "3": (3.0, False)}


@dataclass(frozen=True)
class Case:
    """One engine run. surround: 'gap' (near vacuum with scoring sheets) or 'air' (ordinary air everywhere)."""

    material: str
    energy: float
    t_cm: float
    theta_mrad: float  # only sets the size of the voxels
    seed: int
    primaries: int = 1_000_000
    slab: bool = True
    surround: str = "gap"
    nuclear: bool = True
    d_max: float = 0.2
    epsilon_max: float = 0.25
    voxel_factor: float = 1.0
    depth_voxel_cm: float = 0.5
    planes: str = "standard"
    side_voxels: bool = False

    def name(self) -> str:
        """Folder name; every setting is in it."""
        return (
            f"{self.material}_E{self.energy:.0f}_t{self.t_cm:.2f}_{'slab' if self.slab else 'none'}_{self.surround}"
            f"_nuc{int(self.nuclear)}_dm{self.d_max:g}_eps{self.epsilon_max:g}_vf{self.voxel_factor:g}"
            f"_dy{self.depth_voxel_cm:g}_{self.planes}_{'side' if self.side_voxels else 'one'}_n{self.primaries}_s{self.seed}"
        )


def layout(c: Case) -> tuple[float, float, int, list[int]]:
    """Lateral voxel (cm), depth voxel (cm), number of depth voxels, and the depth index of each scoring plane."""
    fractions = {"standard": (0.25, 0.4, 0.55, 0.7, 1.0), "shifted": (0.15, 0.32, 0.48, 0.8, 0.95)}[c.planes]
    dy = c.t_cm / max(1, round(c.t_cm / c.depth_voxel_cm))
    if c.surround == "air":  # every depth voxel within 2 cm of the detector plane: one alone is noisy
        dx = round(c.theta_mrad * 1e-3 * (Z_MEASURE - c.t_cm / 2) / 10 * c.voxel_factor, 4)
        k = [i for i in range(int(90 / dy)) if abs((i + 0.5) * dy - Z_MEASURE) <= 2.0]
        return dx, dy, k[-1] + 2, k
    depths = sorted([c.t_cm + f * (Z_LAST - c.t_cm) for f in fractions] + [Z_MEASURE])
    k = [int(z / dy) for z in depths]
    sigma_last = c.theta_mrad * 1e-3 * (Z_LAST - c.t_cm / 2)
    dx = round(sigma_last / 12 * c.voxel_factor, 4)
    return dx, dy, k[-1] + 2, k


def write(path: str, text: str) -> None:
    """Writes a text file."""
    with open(path, "w", newline="\n") as f:
        f.write(text)


def write_beam(d: str, energy: float, iso_mm: tuple[float, float, float]) -> None:
    """An ideal pencil: size 0.01 mm, divergence 1e-6 rad, no energy spread, starting 1 mm before the slab."""
    g = "0.010000 \t 0.000001000 \t 0.001000 \t 0.010000 \t 0.000001000 \t 0.001000"
    rows = "\n".join(f"{e:.3f} \t {e:.3f} \t 0.0 \t 1.0 \t 1.0 \t {g} \t 0.0 \t {g}" for e in (energy - 1, energy + 1))
    write(
        os.path.join(d, "bdl.txt"),
        "--UPenn beam model (double gaussian)--\n# ideal pencil beam\n\nNozzle exit to Isocenter distance\n1.0\n\n"
        "SMX to Isocenter distance\n10000.0\n\nSMY to Isocenter distance\n10000.0\n\nBeam parameters\n2 energies\n\n"
        "NominalEnergy \t MeanEnergy \t EnergySpread \t ProtonsMU \t Weight1 \t SpotSize1x \t Divergence1x \t "
        "Correlation1x \t SpotSize1y \t Divergence1y \t Correlation1y \t Weight2 \t SpotSize2x \t Divergence2x \t "
        "Correlation2x \t SpotSize2y \t Divergence2y \t Correlation2y\n" + rows + "\n",
    )
    write(
        os.path.join(d, "plan.txt"),
        "#TREATMENT-PLAN-DESCRIPTION\n#PlanName\nslab\n#NumberOfFractions\n1\n##FractionID\n1\n##NumberOfFields\n1\n"
        "###FieldsID\n1\n#TotalMetersetWeightOfAllFields\n1.000000\n\n#FIELD-DESCRIPTION\n###FieldID\n1\n"
        "###FinalCumulativeMeterSetWeight\n1.000000\n###GantryAngle\n0.000000\n###PatientSupportAngle\n0.000000\n"
        f"###IsocenterPosition\n{iso_mm[0]:.6f}\t {iso_mm[1]:.6f}\t {iso_mm[2]:.6f}\n###NumberOfControlPoints\n1\n\n"
        "#SPOTS-DESCRIPTION\n####ControlPointIndex\n1\n####SpotTunnedID\n1\n####CumulativeMetersetWeight\n0.000000\n"
        f"####Energy (MeV)\n{energy:.6f}\n####NbOfScannedSpots\n1\n####X Y Weight\n0.000000 0.000000 1.000000\n",
    )


def run_engine(
    d: str,
    labels: np.ndarray,
    spacing_mm: tuple[float, float, float],
    tables: list[tuple[float, int]],
    c: Case,
    pixels: int,
) -> np.ndarray:
    """Writes the inputs in d, runs the engine, returns the energy map as an array [z, y, x].

    labels: number 0, 1, 2 ... for each voxel; tables: (density, material label) of each number. The scoring grid covers the
    phantom with the same depth voxels and pixels x pixels across the beam.
    """
    os.makedirs(os.path.join(d, "out"), exist_ok=True)
    nz, ny, nx = labels.shape
    (labels.astype(np.float32) * 1000).tofile(os.path.join(d, "ct.raw"))
    write(
        os.path.join(d, "ct.mhd"),
        f"ObjectType = Image\nNDims = 3\nDimSize = {nx} {ny} {nz}\n"
        f"ElementSpacing = {spacing_mm[0]:.8f} {spacing_mm[1]:.8f} {spacing_mm[2]:.8f}\nOffset = 0 0 0\n"
        "ElementType = MET_FLOAT\nElementByteOrderMSB = False\nElementDataFile = ct.raw\n",
    )
    # Flat pieces around each number, so that no density is interpolated.
    density = "".join(f"{1000 * i - 100}\t{r:.9e}\n{1000 * i + 100}\t{r:.9e}\n" for i, (r, _) in enumerate(tables))
    write(os.path.join(d, "hu_density.txt"), "# HU\tg/cm3\n" + density)
    write(os.path.join(d, "hu_material.txt"), "# HU\tlabel\n" + "".join(f"{1000 * i - 100}\t{m}\n" for i, (_, m) in enumerate(tables)))
    write_beam(d, c.energy, (nx * spacing_mm[0] / 2, ny * spacing_mm[1], nz * spacing_mm[2] / 2))
    write(
        os.path.join(d, "config.txt"),
        f"Num_Threads {THREADS}\nRNG_Seed {c.seed}\nNum_Primaries {c.primaries}\nD_Max {c.d_max}\n"
        f"Epsilon_Max {c.epsilon_max}\nCT_File ct.mhd\nHU_Density_Conversion_File hu_density.txt\n"
        "HU_Material_Conversion_File hu_material.txt\nBDL_Machine_Parameter_File bdl.txt\nBDL_Plan_File plan.txt\n"
        f"Simulate_Nuclear_Interactions {c.nuclear}\nCompute_stat_uncertainty False\nDose_MHD_Output False\n"
        "Energy_MHD_Output True\nOutput_Directory out\nIndependent_scoring_grid True\nScoring_origin 0.0 0.0 0.0\n"
        f"Scoring_grid_size {pixels} {ny} {pixels}\n"
        f"Scoring_voxel_spacing {nx * spacing_mm[0] / 10 / pixels:.8f} {spacing_mm[1] / 10:.8f} {nz * spacing_mm[2] / 10 / pixels:.8f}\n",
    )
    env = dict(os.environ, MCsquare_Materials_Dir=os.path.join(REPO, "Materials"))
    r = subprocess.run(["nice", "-n", "19", BINARY, "config.txt"], cwd=d, env=env, capture_output=True, text=True, check=False)
    write(os.path.join(d, "log.txt"), r.stdout + r.stderr)
    if r.returncode != 0 or "Nbr primaries simulated" not in r.stdout:
        raise RuntimeError(f"the engine did not finish in {d} (exit {r.returncode}); see log.txt there")
    e = np.fromfile(os.path.join(d, "out", "Energy.raw"), dtype=np.float32)
    if e.size != ny * pixels**2:
        raise RuntimeError(f"unexpected size of Energy.raw in {d}")
    return e.reshape((pixels, ny, pixels)).astype(float)


def widths(c: Case, work: str) -> dict:
    """Runs the case if needed. Returns plane depths (cm) and sigma^2 (cm2) for each fit range."""
    d = os.path.join(work, c.name())
    result = os.path.join(d, "result.json")
    if os.path.exists(result):
        with open(result) as f:
            return json.load(f)
    dx, dy, ny, planes = layout(c)
    in_air = c.surround == "air"
    depth_number = np.zeros(ny, dtype=np.int8)  # 0: gap
    if not in_air:
        depth_number[planes] = 1  # sheet
    if c.slab:
        depth_number[: round(c.t_cm / dy)] = 2
    labels = np.broadcast_to(depth_number[::-1][None, :, None], (NX, ny, NX) if c.side_voxels else (1, ny, 1))
    around = (AIR_DENSITY if in_air else GAP_DENSITY, AIR_LABEL)
    tables = [around, (SHEET_G_CM2 / dy, SHEET_LABEL), (DENSITY[c.material], LABEL[c.material])]
    across = 10 * dx * (1 if c.side_voxels else NX)
    e = run_engine(d, labels, (across, 10 * dy, across), tables, c, NX)
    out: dict = {"case": asdict(c), "dx_cm": dx, "dy_cm": dy, "z_cm": [(k + 0.5) * dy for k in planes], "sigma2": {}}
    guess = [max((c.theta_mrad * 1e-3 * (z - c.t_cm / 2)) if c.slab else dx, 0.3 * dx) for z in out["z_cm"]]
    for name, (cut, profile) in FITS.items():
        fits = [fit_map(e[:, ny - 1 - k, :], dx, g, cut, profile) for k, g in zip(planes, guess, strict=True)]
        out["sigma2"][name] = [f[0] ** 2 for f in fits]
        out[f"centre_cm_{name}"] = [f[1:] for f in fits]
    write(result, json.dumps(out, indent=1))
    return out


def depth_dose_r80(material: str, energy: float, work: str, primaries: int = 200_000) -> float:
    """Depth (g/cm2) behind the peak where the energy per depth voxel falls to 80%: the mean range of the protons.

    Nuclear interactions off, a block thicker than the range, depth voxels of 0.5 mm.
    """
    c = Case(material, energy, 0.0, 0.0, 1, primaries, nuclear=False)
    dy = 0.05
    ny = int(1.15 * {100: 7.93, 160: 18.14, 220: 31.39}[int(energy)] / DENSITY["lucite"] / dy)
    d = os.path.join(work, f"range_{material}_E{energy:.0f}_n{primaries}")
    labels = np.zeros((1, ny, 1), dtype=np.int8)
    tables = [(DENSITY[material], LABEL[material]), (DENSITY[material], LABEL[material])]
    saved = os.path.join(d, "out", "Energy.raw")
    if os.path.exists(saved):
        e = np.fromfile(saved, dtype=np.float32).astype(float)
    else:
        e = run_engine(d, labels, (400.0, 10 * dy, 400.0), tables, c, 1)[0, :, 0]
    e = e[::-1]
    p = int(np.argmax(e))
    k = p + int(np.argmax(e[p:] < 0.8 * e[p]))
    return DENSITY[material] * dy * (k - 0.5 + (e[k - 1] - 0.8 * e[p]) / (e[k - 1] - e[k]))
