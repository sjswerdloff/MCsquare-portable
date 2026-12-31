"""One engine run of an ideal pencil beam into a water phantom, and the Gaussian width of the beam in chosen depth voxels.

Three setups, all with depth voxels of 2 mm (a usual dose grid; the engine ends every step at a voxel face):
  water   water only.
  rs      a lucite range shifter of 40 mm water-equivalent thickness, simulated by the engine's own range-shifter code
          (src/compute_semi_infinite_slab.c), its downstream face 10 cm before the water. The engine carries protons
          over that gap in a straight line: it takes the energy loss of air, and no scattering in the air.
  ti      2 cm of water, 1 cm of titanium (5 voxels of the engine's material 73), then water.

The beam widens from micrometres to millimetres, and the engine's scoring grid has one pixel size. So each depth is
taken from a run whose pixels suit it ("band"): pixel = predicted width / 7, within a factor sqrt(3). The phantom is ONE
voxel across, as wide as the 129 x 129 pixels (see ../scattering_verbeek2021/engine.py for why), so protons more than
about 5 widths from the axis are lost; a band's phantom ends just behind the last depth it is used for.

Nothing is deleted: a run whose result.json exists is read, not repeated.
"""

import json
import os
import subprocess
import sys
from dataclasses import asdict, dataclass

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "scattering_verbeek2021"))
from extract import fit_map, pixel_gauss
from reference import MATERIALS, REPO, moliere_shape, stack_moliere, stopping, transport

BINARY = {"asis": os.path.join(HERE, "work", "MCsquare_asis"), "trial": os.path.join(HERE, "work", "MCsquare_trial")}
THREADS = 8
DY = 0.2  # cm, depth voxel
PIXELS = 129
WATER, TITANIUM, LUCITE = 17, 73, 64  # Materials/list.dat
RS_WET_MM, RS_GAP_CM, RS_DENSITY = 40.0, 10.0, 1.19
TI_START, TI_VOXELS = 10, 5  # titanium from 2.0 to 3.0 cm
FITS = {"profile": (4.0, True), "2.5": (2.5, False)}  # the two fits of ../scattering_verbeek2021/engine.py that are used here
BAND_RATIO = 3.0
FINEST_UM = 0.05
FIELD_SPOT_MM = 4.0  # sigma of each spot of the 5 x 5 cm field, in air
FIELD_BAND = 9  # pixels of 0.984 mm, a grid 12.7 cm wide


def rs_thickness_cm() -> float:
    """Thickness the engine gives the range shifter: WET over the stopping-power ratio at 100 MeV (compute_range_shifter.c)."""
    ratio = RS_DENSITY * np.interp(100.0, *stopping("lucite")) / np.interp(100.0, *stopping("water"))
    return RS_WET_MM / 10 / ratio


def layers(setup: str, depth_cm: float) -> tuple[list[tuple[str | None, float]], float]:
    """The stack for reference.transport, and the position of the phantom's entrance face in it (cm)."""
    if setup == "water":
        return [("water", depth_cm)], 0.0
    if setup == "rs":
        t = rs_thickness_cm()
        return [("lucite", t), (None, RS_GAP_CM), ("water", depth_cm)], t + RS_GAP_CM
    if setup == "ti":
        a, b = TI_START * DY, (TI_START + TI_VOXELS) * DY
        return [("water", a), ("titanium", b - a), ("water", max(depth_cm - b, DY))], 0.0
    raise ValueError(setup)


def predicted(setup: str, energy: float, formula: str = "engine") -> dict[str, np.ndarray]:
    """Fermi-Eyges moments against depth in the phantom (z = 0 at its entrance face), to the end of the range."""
    stack, offset = layers(setup, 40.0)
    r = transport(stack, energy, formula)
    keep = r["z"] >= offset - 1e-9
    return {k: v[keep] for k, v in r.items()} | {"z": r["z"][keep] - offset}


def predicted_moliere(setup: str, energy: float) -> dict[str, np.ndarray]:
    """Moliere theory for the same stack (reference.stack_moliere): z from the phantom's entrance face, A2, Xc2, B."""
    stack, offset = layers(setup, 40.0)
    return stack_moliere(tuple(stack), energy, offset)


def range_voxel(setup: str, energy: float) -> int:
    """Index of the depth voxel in which the mean proton stops, by the engine's stopping tables."""
    return int(predicted(setup, energy)["z"][-1] / DY)


def chosen_voxels(setup: str, energy: float) -> list[int]:
    """Depth voxels to fit: every one in the first 2 cm (and behind the titanium), then coarser, then the last 1 cm."""
    last = range_voxel(setup, energy)
    start = TI_START + TI_VOXELS if setup == "ti" else 0
    k = [4, 9, 10, 12, 14] if setup == "ti" else []
    k += [start + i for i in (*range(10), 12, 15, 17, 20, 22, 25)]
    k += list(range(start + 30, last - 4, 5))
    k += list(range(last - 4, last + 1))
    return sorted({i for i in k if 0 <= i <= last})


def band_of(sigma_cm: float) -> int:
    """Band n has pixels of FINEST_UM x BAND_RATIO^n micrometres; the one whose pixel is nearest to sigma / 7."""
    return max(0, round(np.log(sigma_cm * 1e4 / 7 / FINEST_UM) / np.log(BAND_RATIO)))


def bands(setup: str, energy: float) -> dict[int, list[int]]:
    """For each band that is needed, the depth voxels it serves."""
    p = predicted(setup, energy)
    out: dict[int, list[int]] = {}
    for k in chosen_voxels(setup, energy):
        sigma = np.sqrt(np.interp((k + 0.5) * DY, p["z"], p["A2"]))
        out.setdefault(band_of(float(sigma)), []).append(k)
    return out


@dataclass(frozen=True)
class Run:
    """One engine run. band sets the pixel size; depth_voxels is the length of the phantom."""

    setup: str
    energy: float
    build: str
    seed: int
    band: int
    depth_voxels: int
    primaries: int = 2_000_000
    d_max: float = 0.2
    nuclear: bool = True
    field: bool = False  # a 5 x 5 cm field of spots in place of the ideal pencil

    def name(self) -> str:
        """Folder name; every setting is in it."""
        return (
            f"{self.setup}_E{self.energy:.0f}_{self.build}_b{self.band}_ny{self.depth_voxels}_dm{self.d_max:g}"
            f"_nuc{int(self.nuclear)}_n{self.primaries}_s{self.seed}" + ("_field" if self.field else "")
        )

    def pixel_cm(self) -> float:
        """Pixel size across the beam."""
        return FINEST_UM * BAND_RATIO**self.band * 1e-4


def write(path: str, text: str) -> None:
    """Writes a text file."""
    with open(path, "w", newline="\n") as f:
        f.write(text)


def write_beam(d: str, r: Run, iso_mm: tuple[float, float, float]) -> None:
    """An ideal pencil: size 1e-5 mm, divergence 1e-6 rad, no energy spread. With the range shifter for setup 'rs'.

    For a field: 21 x 21 equal spots 2.5 mm apart (5 x 5 cm), each a parallel Gaussian of FIELD_SPOT_MM.
    """
    size = f"{FIELD_SPOT_MM:.6f}" if r.field else "0.000010"
    g = f"{size} \t 0.000001000 \t 0.001000 \t {size} \t 0.000001000 \t 0.001000"
    places = [2.5 * i for i in range(-10, 11)] if r.field else [0.0]
    spots = "".join(f"{x:.6f} {y:.6f} 1.000000\n" for x in places for y in places)
    rows = "\n".join(f"{e:.3f} \t {e:.3f} \t 0.0 \t 1.0 \t 1.0 \t {g} \t 0.0 \t {g}" for e in (r.energy - 1, r.energy + 1))
    rs = r.setup == "rs"
    shifter = f"Range Shifter parameters\nRS_ID = RS_Block\nRS_type = binary\nRS_material = {LUCITE}\nRS_density = {RS_DENSITY}\nRS_WET = {RS_WET_MM}\n\n"
    write(
        os.path.join(d, "bdl.txt"),
        f"--UPenn beam model (double gaussian)--\n# ideal pencil beam\n\nNozzle exit to Isocenter distance\n{300.0 if rs else 1.0}\n\n"
        "SMX to Isocenter distance\n10000.0\n\nSMY to Isocenter distance\n10000.0\n\n" + (shifter if rs else "") + "Beam parameters\n2 energies\n\n"
        "NominalEnergy \t MeanEnergy \t EnergySpread \t ProtonsMU \t Weight1 \t SpotSize1x \t Divergence1x \t "
        "Correlation1x \t SpotSize1y \t Divergence1y \t Correlation1y \t Weight2 \t SpotSize2x \t Divergence2x \t "
        "Correlation2x \t SpotSize2y \t Divergence2y \t Correlation2y\n" + rows + "\n",
    )
    in_field = "###RangeShifterID\nRS_Block\n###RangeShifterType\nbinary\n" if rs else ""
    in_layer = (
        f"####RangeShifterSetting\nIN\n####IsocenterToRangeShifterDistance\n{10 * RS_GAP_CM:.6f}\n"
        f"####RangeShifterWaterEquivalentThickness\n{RS_WET_MM:.6f}\n"
        if rs
        else ""
    )
    write(
        os.path.join(d, "plan.txt"),
        "#TREATMENT-PLAN-DESCRIPTION\n#PlanName\nwater\n#NumberOfFractions\n1\n##FractionID\n1\n##NumberOfFields\n1\n"
        "###FieldsID\n1\n#TotalMetersetWeightOfAllFields\n1.000000\n\n#FIELD-DESCRIPTION\n###FieldID\n1\n"
        "###FinalCumulativeMeterSetWeight\n1.000000\n###GantryAngle\n0.000000\n###PatientSupportAngle\n0.000000\n"
        f"###IsocenterPosition\n{iso_mm[0]:.8f}\t {iso_mm[1]:.6f}\t {iso_mm[2]:.8f}\n{in_field}###NumberOfControlPoints\n1\n\n"
        "#SPOTS-DESCRIPTION\n####ControlPointIndex\n1\n####SpotTunnedID\n1\n####CumulativeMetersetWeight\n0.000000\n"
        f"####Energy (MeV)\n{r.energy:.6f}\n{in_layer}####NbOfScannedSpots\n{len(places) ** 2}\n####X Y Weight\n{spots}",
    )


def run_engine(d: str, r: Run) -> np.ndarray:
    """Writes the inputs in d, runs the engine, returns the energy map as an array [z, depth from the far end, x].

    With NO_ENGINE=1 in the environment no engine is started: a run that is not there is an error. Use it to redo the
    tables from finished runs.
    """
    if os.environ.get("NO_ENGINE") == "1":
        raise RuntimeError(f"NO_ENGINE is set and this run is missing: {d}")
    os.makedirs(os.path.join(d, "out"), exist_ok=True)
    ny = r.depth_voxels
    number = np.zeros(ny, dtype=np.int8)
    if r.setup == "ti":
        number[TI_START : TI_START + TI_VOXELS] = 1
    across_mm = 10 * PIXELS * r.pixel_cm()
    (number[::-1].astype(np.float32) * 1000).tofile(os.path.join(d, "ct.raw"))  # the beam enters at the high-y end
    write(
        os.path.join(d, "ct.mhd"),
        f"ObjectType = Image\nNDims = 3\nDimSize = 1 {ny} 1\n"
        f"ElementSpacing = {across_mm:.10f} {10 * DY:.8f} {across_mm:.10f}\nOffset = 0 0 0\n"
        "ElementType = MET_FLOAT\nElementByteOrderMSB = False\nElementDataFile = ct.raw\n",
    )
    tables = [(1.0, WATER), (MATERIALS["titanium"][1], TITANIUM)]
    density = "".join(f"{1000 * i - 100}\t{rho:.9e}\n{1000 * i + 100}\t{rho:.9e}\n" for i, (rho, _) in enumerate(tables))
    write(os.path.join(d, "hu_density.txt"), "# HU\tg/cm3\n" + density)
    write(os.path.join(d, "hu_material.txt"), "# HU\tlabel\n" + "".join(f"{1000 * i - 100}\t{m}\n" for i, (_, m) in enumerate(tables)))
    write_beam(d, r, (across_mm / 2, ny * 10 * DY, across_mm / 2))
    write(
        os.path.join(d, "config.txt"),
        f"Num_Threads {THREADS}\nRNG_Seed {r.seed}\nNum_Primaries {r.primaries}\nD_Max {r.d_max}\n"
        "CT_File ct.mhd\nHU_Density_Conversion_File hu_density.txt\n"
        "HU_Material_Conversion_File hu_material.txt\nBDL_Machine_Parameter_File bdl.txt\nBDL_Plan_File plan.txt\n"
        f"Simulate_Nuclear_Interactions {r.nuclear}\nCompute_stat_uncertainty False\nDose_MHD_Output False\n"
        "Energy_MHD_Output True\nOutput_Directory out\nIndependent_scoring_grid True\nScoring_origin 0.0 0.0 0.0\n"
        f"Scoring_grid_size {PIXELS} {ny} {PIXELS}\n"
        f"Scoring_voxel_spacing {r.pixel_cm():.10f} {DY:.8f} {r.pixel_cm():.10f}\n",
    )
    env = dict(os.environ, MCsquare_Materials_Dir=os.path.join(REPO, "Materials"))
    done = subprocess.run(["nice", "-n", "19", BINARY[r.build], "config.txt"], cwd=d, env=env, capture_output=True, text=True, check=False)
    write(os.path.join(d, "log.txt"), done.stdout + done.stderr)
    if done.returncode != 0 or "Nbr primaries simulated" not in done.stdout:
        raise RuntimeError(f"the engine did not finish in {d} (exit {done.returncode}); see log.txt there")
    e = np.fromfile(os.path.join(d, "out", "Energy.raw"), dtype=np.float32)
    if e.size != ny * PIXELS**2:
        raise RuntimeError(f"unexpected size of Energy.raw in {d}")
    return e.reshape((PIXELS, ny, PIXELS)).astype(float)


def measure(r: Run, voxels: list[int], guesses: list[float], work: str) -> dict:
    """Runs the case if needed. Returns, for each depth voxel asked for, sigma (cm) by each fit, and the depth dose."""
    d = os.path.join(work, r.name())
    result = os.path.join(d, "result.json")
    if os.path.exists(result):
        with open(result) as f:
            return json.load(f)
    e = run_engine(d, r)
    ny = r.depth_voxels
    out: dict = {"run": asdict(r), "pixel_cm": r.pixel_cm(), "voxels": voxels, "sigma_cm": {}, "centre_cm": {}}
    out["depth_energy"] = [float(e[:, ny - 1 - k, :].sum()) for k in range(ny)]
    for name, (cut, profile) in FITS.items():
        fits = [fit_map(e[:, ny - 1 - k, :], r.pixel_cm(), g, cut, profile) for k, g in zip(voxels, guesses, strict=True)]
        out["sigma_cm"][name] = [f[0] for f in fits]
        out["centre_cm"][name] = [f[1:] for f in fits]
    write(result, json.dumps(out, indent=1))
    return out


def expected_sigma(moments: dict[str, np.ndarray], k: int, pixel_cm: float, name: str) -> float:
    """What the same fit gives for a calculated beam: Gaussians of the calculated width at 20 depths within voxel k, added.

    This matters only in the first voxels, where the width changes much within 2 mm.
    """
    edges = (np.arange(PIXELS + 1) - PIXELS / 2) * pixel_cm
    z = (k + (np.arange(20) + 0.5) / 20) * DY
    sigma = np.sqrt(np.maximum(np.interp(z, moments["z"], moments["A2"]), 1e-24))
    m = np.zeros((PIXELS, PIXELS))
    for s in sigma:
        g = pixel_gauss(edges, 0.0, s)
        m += np.outer(g, g)
    cut, profile = FITS[name]
    return fit_map(m, pixel_cm, float(np.sqrt(np.mean(sigma**2))), cut, profile)[0]


_SHAPE_MAPS: dict = {}  # the last map made by expected_sigma_shape


def expected_sigma_shape(moments: dict[str, np.ndarray], k: int, pixel_cm: float, name: str) -> float:
    """As expected_sigma, but with Moliere's real shape (reference.moliere_shape) in place of Gaussians.

    moments: from reference.water_moliere (z, A2, Xc2, B). Each pixel is sampled at 3 x 3 points. The fit of a Gaussian
    to this shape is a little wider than Hanson's width, more so for the 4 sigma fit than for the 2.5 sigma one.
    """
    z = (k + (np.arange(20) + 0.5) / 20) * DY
    key = (id(moments), k, pixel_cm)
    if key not in _SHAPE_MAPS:  # the same map serves both fits
        sub = (np.arange(PIXELS * 3) + 0.5) / 3 - PIXELS / 2
        r = np.hypot(sub[:, None], sub[None, :]) * pixel_cm
        m = np.zeros((PIXELS, PIXELS))
        for zi in z:
            xc2 = max(float(np.interp(zi, moments["z"], moments["Xc2"])), 1e-24)
            big = float(np.interp(zi, moments["z"], moments["B"]))
            fine = moliere_shape(r / np.sqrt(xc2 * big), big) / (xc2 * big)
            m += fine.reshape(PIXELS, 3, PIXELS, 3).sum(axis=(1, 3))
        _SHAPE_MAPS.clear()
        _SHAPE_MAPS[key] = m
    m = _SHAPE_MAPS[key]
    guess = float(np.sqrt(np.mean(np.maximum(np.interp(z, moments["z"], moments["A2"]), 1e-24))))
    cut, profile = FITS[name]
    return fit_map(m, pixel_cm, guess, cut, profile)[0]
