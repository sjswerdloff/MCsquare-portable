# Titanium's nuclear data in Ti-6Al-4V (issue #170)

**Result.** The titanium in the implant alloy Ti-6Al-4V used iron's nuclear data, because of a wrong label. It now uses titanium's,
whose cross sections are worked out from calcium's and iron's; they had been a plain copy of calcium's. The effect on dose is
small: at 200 MeV, behind 20 mm of the alloy, less than 1% in every quantity measured. The range behind the alloy was
corrected separately (#176, `validation/stopping_power`).

## What was wrong

- `Materials/Ti-6Al-4V/Material_Properties.dat` gave titanium label 9, which is iron, and iron label 10, which is copper. The
  engine uses the label and ignored the name.
- `Materials/titanium` held calcium's cross sections as they were. ICRU 63 has no titanium.

Correcting only the label would have lowered both kinds of nuclear interaction too far.

## What changed

- The two labels.
- Titanium's cross sections (`make_titanium.py`):
  - inelastic: calcium's times (47.867 / 40.078)^(2/3) = 1.1257. Why calcium, and the comparison with Geant4 and with the
    measurements: `validation/topas_metals/REPORT.md`, part B;
  - elastic: between calcium's and iron's at the same energy, on a straight line of log(cross section) against log(A). From calcium
    to iron these tables grow as A^1.0 to A^1.2, not as A^(2/3) (cora-2f1e43dc, review of #184).
- The engine warns when a component's label and name disagree, and stops when the label is not in the list, which used to
  read past the end of the materials. No other material has such a disagreement.

The alloy's cross sections, new against old:

| MeV | Elastic | Inelastic |
|---|---|---|
| 70 | -2.9% | +6.0% |
| 100 | -2.0% | +5.1% |
| 150 | -1.6% | +4.6% |
| 200 | -0.4% | -5.5% |
| 230 | +1.0% | -12.8% |
| 250 | +2.1% | -17.6% |

The inelastic part is closer to Geant4 and to the measurements, most of all above 200 MeV, where iron's table rises and nothing
else does. The elastic part stays about where it was, below Geant4 up to 200 MeV.

**Prompt gammas change too** (only with `Score_PromptGammas True`): the alloy's titanium used iron's gamma table and now uses
calcium's, of which `Materials/titanium/ICRU_PromptGamma.dat` is a copy. Neither has titanium's own lines, so the gamma
energies from titanium are not to be relied on, before or after.

## Behind 20 mm of the alloy, against TOPAS

200 MeV, one pencil; engine 4e6 protons, TOPAS 1e6. Energy per proton in the 200 mm of water behind the slab; standard errors
from the four quarters of the field.

| | Before | After | Water slab (control) |
|---|---|---|---|
| R80 | -0.17 mm | -0.17 mm | -0.45 mm |
| All | +0.9% ± 0.1 | +1.0% ± 0.1 | +1.5% ± 0.1 |
| Within 20 mm of the axis | +2.4% ± 0.1 | +2.5% ± 0.1 | +1.9% ± 0.1 |
| 20 to 50 mm from the axis | **-15.8% ± 0.6** | **-15.5% ± 0.6** | -1.9% ± 0.4 |

**The engine scatters too little behind titanium, and this change does not cure it.** The ring holds 7% of the energy. The
cause is not known: #183.

One energy and one thickness. Compared with TOPAS, not with a measurement.
