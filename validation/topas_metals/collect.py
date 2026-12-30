"""collect.py OUT.npz : gathers every reduced run of the study folder into one file (run on the Studio).

Reads results/c_ARM_CASE_sSEED.npz (engine) and topas/ARM_CASE_sSEED.npz (TOPAS) made by reduce.py and writes them
as arrays named RUN/PROFILE, for example "c_line_slab_s201/ring" or "bic_slab_s3/all_unf". The TOPAS smoke run
(seed 9, 20000 histories) is left out: every TOPAS run kept has 500000 histories.
"""

import sys
from pathlib import Path

import numpy as np


def main() -> int:
    """Write the gathered file and print how many runs it holds."""
    out: dict[str, np.ndarray] = {}
    runs = sorted(Path("results").glob("c_*.npz")) + sorted(p for p in Path("topas").glob("*.npz") if not p.stem.endswith("_s9"))
    for path in runs:
        if not path.stem.startswith("c_") and int((path.parent / path.stem / "histories.txt").read_text()) != 500000:
            raise SystemExit(f"{path}: not 500000 histories")
        with np.load(path) as data:
            for key in data.files:
                out[f"{path.stem}/{key}"] = data[key]
    np.savez_compressed(sys.argv[1], **out)
    print(f"{len(runs)} runs")
    return 0


if __name__ == "__main__":
    sys.exit(main())
