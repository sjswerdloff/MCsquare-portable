"""Range and scatter behind 20 mm of Ti-6Al-4V, or of water as the control, at 200 MeV: MCsquare with two Materials folders, against TOPAS (issue #170).

Usage, with validation/ and validation/stopping_power/ on PYTHONPATH:
  scatter_check.py CASE topas  OUT HISTORIES                       writes OUT/topas/CASE/run.txt; run_topas_cases.sh runs it
  scatter_check.py CASE engine OUT HISTORIES ENGINE ARM MATERIALS  runs MCsquare into OUT/ARM/CASE
  scatter_check.py CASE report OUT HISTORIES_OF_TOPAS ARM [ARM ...]
CASE is Ti-6Al-4V or water.

Energy per proton in the water behind the slab, from the slab's back to 200 mm:
  total   the whole 160 x 160 mm
  core    less than 20 mm from the beam's axis
  ring    20 to 50 mm from it: only particles scattered or produced at an angle get there
The standard errors come from the four quarters of the cross-section, which should be alike.
"""

import sys
from pathlib import Path

import numpy as np
import range_check as rc

CASE, DEPTH = sys.argv[1] if len(sys.argv) > 1 else "", 200


def make_topas(out: Path, histories: int) -> None:
    """The range check's case with the water divided sideways too."""
    folder = out / "topas" / CASE
    folder.mkdir(parents=True)
    lines = [line.replace('"csv"', '"binary"').replace("NumberOfThreads = 8", "NumberOfThreads = 16") for line in rc.topas_lines(CASE, histories)]
    lines += [f"i:Ge/Water/XBins = {rc.SIDE}", f"i:Ge/Water/YBins = {rc.SIDE}"]
    (folder / "run.txt").write_text("\n".join(lines) + "\n", encoding="ascii")


def grid_topas(folder: Path, histories: int) -> np.ndarray:
    """Energy per proton, [depth from the slab, side, side], MeV."""
    header = (folder / "edep.binheader").read_text()
    for needed in ("X in 160 bins of 0.1 cm", "Y in 160 bins of 0.1 cm", f"Z in {rc.WATER_MM} bins of 0.1 cm", "EnergyDeposit ( MeV )"):
        if needed not in header:
            raise SystemExit(f"{folder}/edep.binheader lacks '{needed}'")
    return np.fromfile(folder / "edep.bin", dtype="<f8").reshape(rc.WATER_MM, rc.SIDE, rc.SIDE)[::-1] / histories


def grid_engine(folder: Path) -> np.ndarray:
    """The same from the engine's Energy.raw (eV per proton)."""
    depth = rc.CASES[CASE][2] + rc.WATER_MM
    grid = np.fromfile(folder / "Energy.raw", dtype="<f4").reshape(rc.SIDE, depth, rc.SIDE).astype(float)
    return grid.transpose(1, 0, 2)[rc.WATER_MM - 1 :: -1] * 1e-6


def measure(grid: np.ndarray) -> dict[str, tuple[float, float]]:
    """Each quantity with its standard error."""
    if not np.all(np.isfinite(grid)) or grid.min() < 0:
        raise SystemExit("energy is not finite, or negative")
    x = np.arange(rc.SIDE) + 0.5 - rc.SIDE / 2
    r = np.hypot(x[:, None], x[None, :])
    half = rc.SIDE // 2
    out = {"R80, mm": (rc.r80(grid.sum(axis=(1, 2))), float("nan"))}
    for name, mask in (("total", r < 1e9), ("core", r < 20), ("ring", (r >= 20) & (r < 50))):
        plane = grid[:DEPTH].sum(axis=0) * mask
        quarters = np.array([plane[a, b].sum() for a in (slice(half), slice(half, None)) for b in (slice(half), slice(half, None))])
        out[f"{name}, MeV"] = (quarters.sum(), 2 * quarters.std(ddof=1))
    return out


def main() -> int:
    """Dispatch one command."""
    args = sys.argv[2:]
    if CASE not in rc.CASES:
        args = []
    if len(args) == 3 and args[0] == "topas":
        make_topas(Path(args[1]), int(args[2]))
    elif len(args) == 6 and args[0] == "engine":
        for case in [c for c in rc.CASES if c != CASE]:
            del rc.CASES[case]
        rc.run_engine(Path(args[1]).resolve(), int(args[2]), Path(args[3]).resolve(), args[4], Path(args[5]).resolve())
    elif len(args) >= 4 and args[0] == "report":
        out = Path(args[1])
        reference = measure(grid_topas(out / "topas" / CASE, int(args[2])))
        arms = {arm: measure(grid_engine(out / arm / CASE)) for arm in args[3:]}
        print("| | TOPAS | " + " | ".join(f"{arm} against TOPAS" for arm in arms) + " |")
        print("|---" * (len(arms) + 2) + "|")
        for name, (value, error) in reference.items():
            cells = []
            for result in arms.values():
                got, own_error = result[name]
                if name.startswith("R80"):
                    cells.append(f"{got - value:+.2f} mm")
                else:
                    cells.append(f"{100 * (got / value - 1):+.1f}% ± {100 * np.hypot(own_error / got, error / value):.1f}")
            print(f"| {name} | {value:.3f} | " + " | ".join(cells) + " |")
    else:
        print(__doc__, file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
