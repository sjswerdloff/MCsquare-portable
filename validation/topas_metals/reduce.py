"""reduce.py topas|engine RUN_DIR OUT.npz : one run of the slab or water case reduced to depth profiles in the water.

Both codes are reduced to the same thing: energy deposited per primary, in MeV, in each 1 mm slice of the 200 mm of
water behind the first 20 mm of the block (index 0 is depth 20 to 21 mm from the entry face):
  all    the whole 160 x 160 mm cross-section
  ring   voxels whose centre is 20 mm or more and less than 50 mm from the axis
  core   voxels whose centre is less than 20 mm from the axis
TOPAS also gives all_unf, ring_unf, core_unf: the scorer with neutrons, gammas and their descendants included.

TOPAS (mk_topas_slab.py): edep.bin, 8-byte floats in MeV summed over the run, z slowest and x fastest, z rising
against the beam; divided here by the histories in histories.txt.
Engine (make_cases.py of ../copper_elastic): Energy.raw, 4-byte floats, eV per primary (checked against the water case
in the report), z slowest, then depth, x fastest, depth index rising against the beam.

The checks stop the reduction if a file has the wrong size, the header is not the grid expected, the energy is not
finite or is negative, less than half of it lies within 20 mm of the axis, or the peak is not in the second half of
the water (a wrong axis order or a reversed depth axis fails one of the last two).
"""

import sys
from pathlib import Path

import numpy as np

NX, NZ_WATER, FRONT_MM = 160, 200, 20
RING_MM = (20.0, 50.0)


def masks() -> tuple[np.ndarray, np.ndarray]:
    """Ring and core masks over the 160 x 160 lateral voxels; the axis is the shared corner of the central four."""
    x = np.arange(NX) + 0.5 - NX / 2
    r = np.hypot(x[:, None], x[None, :])
    return (r >= RING_MM[0]) & (r < RING_MM[1]), r < RING_MM[0]


def profiles(energy: np.ndarray, suffix: str = "") -> dict[str, np.ndarray]:
    """energy: [depth, lateral, lateral] in MeV per primary, depth index 0 just behind the first 20 mm."""
    if energy.shape != (NZ_WATER, NX, NX):
        raise SystemExit(f"unexpected shape {energy.shape}")
    if not np.all(np.isfinite(energy)) or energy.min() < 0 or energy.sum() <= 0:
        raise SystemExit("non-finite, negative or empty energy")
    ring, core = masks()
    out = {"all" + suffix: energy.sum(axis=(1, 2)), "ring" + suffix: energy[:, ring].sum(axis=1), "core" + suffix: energy[:, core].sum(axis=1)}
    total, peak = out["all" + suffix].sum(), int(np.argmax(out["all" + suffix]))
    if out["core" + suffix].sum() < 0.5 * total:
        raise SystemExit(f"only {out['core' + suffix].sum() / total:.3f} of the energy within 20 mm of the axis")
    if peak < NZ_WATER // 2:
        raise SystemExit(f"peak at water index {peak}: depth axis reversed or wrong axis order")
    return out


def topas(run: Path) -> dict[str, np.ndarray]:
    """Read the two scorers of one TOPAS run."""
    histories = int((run / "histories.txt").read_text())
    out: dict[str, np.ndarray] = {}
    for name, suffix in (("edep", ""), ("edepAll", "_unf")):
        header = (run / f"{name}.binheader").read_text()
        for needed in ("X in 160 bins of 0.1 cm", "Y in 160 bins of 0.1 cm", "Z in 200 bins of 0.1 cm", "EnergyDeposit ( MeV )"):
            if needed not in header:
                raise SystemExit(f"{run}/{name}.binheader lacks '{needed}':\n{header}")
        data = np.fromfile(run / f"{name}.bin", dtype="<f8")
        if data.size != NZ_WATER * NX * NX:
            raise SystemExit(f"{run}/{name}.bin has {data.size} values")
        order = sys.argv[4] if len(sys.argv) > 4 else "z_slowest"  # "x_slowest" is the control: it must fail
        if order == "z_slowest":
            grid = data.reshape(NZ_WATER, NX, NX)
        else:
            grid = data.reshape(NX, NX, NZ_WATER).transpose(2, 1, 0)
        out.update(profiles(grid[::-1] / histories, suffix))
    return out


def engine(run: Path) -> dict[str, np.ndarray]:
    """Read Energy.raw of one engine run (CT of 160 x 220 x 160 voxels of 1 mm)."""
    header = dict(line.split(" = ", 1) for line in (run / "Energy.mhd").read_text().splitlines() if " = " in line)
    if header["DimSize"].split() != ["160", "220", "160"] or [float(v) for v in header["ElementSpacing"].split()] != [1.0, 1.0, 1.0]:
        raise SystemExit(f"{run}: unexpected grid {header['DimSize']} {header['ElementSpacing']}")
    if header["ElementType"].strip() != "MET_FLOAT":
        raise SystemExit(f"{run}: unexpected type {header['ElementType']}")
    data = np.fromfile(run / "Energy.raw", dtype="<f4")
    if data.size != 160 * 220 * 160:
        raise SystemExit(f"{run}/Energy.raw has {data.size} values")
    grid = data.reshape(160, 220, 160).astype(np.float64).transpose(1, 0, 2)[::-1]  # depth first, rising from the entry face
    return profiles(grid[FRONT_MM:] * 1e-6)


def main() -> int:
    """Reduce one run."""
    code, run, out = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3])
    result = topas(run) if code == "topas" else engine(run)
    np.savez(out, **result)
    print(f"{out.name}: {result['all'].sum():.4f} MeV per primary in the water, ring {result['ring'].sum():.5f}, peak index {int(np.argmax(result['all']))}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
