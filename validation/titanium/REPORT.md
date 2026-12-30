# Titanium's nuclear data in Ti-6Al-4V (issue #170)

**Result.** The titanium in the implant alloy Ti-6Al-4V used iron's nuclear data, because of a wrong label. It now uses titanium's,
and titanium's own cross sections are scaled up from calcium's, which they had been copied from unscaled. The effect on dose is
small: at 200 MeV, behind 20 mm of the alloy, less than 1% in every quantity measured. The range behind the alloy was
corrected separately (#176, `validation/stopping_power`).

## What was wrong

- `Materials/Ti-6Al-4V/Material_Properties.dat` gave titanium label 9, which is iron, and iron label 10, which is copper. The
  engine uses the label and ignored the name.
- `Materials/titanium` held calcium's cross sections as they were. ICRU 63 has no titanium.

Correcting only the label would have lowered both kinds of nuclear interaction too far.

## What changed

- The two labels.
- Titanium's elastic and inelastic cross sections are calcium's times (47.867 / 40.078)^(2/3) = 1.1257 (`scale_from_calcium.py`).
  Why calcium, and the comparison with Geant4 and with the measurements: `validation/topas_metals/REPORT.md`, part B.
- The engine warns when a component's label and name disagree, and stops when the label is not in the list, which used to
  read past the end of the materials. No other material has such a disagreement.

The alloy's cross sections, new against old:

| MeV | Elastic | Inelastic |
|---|---|---|
| 70 | -11.3% | +6.0% |
| 100 | -9.5% | +5.1% |
| 150 | -8.5% | +4.6% |
| 200 | -6.1% | -5.5% |
| 230 | -3.2% | -12.8% |
| 250 | -1.1% | -17.6% |

**It is not better in everything.** The inelastic part is closer to Geant4 and to the measurements, most of all above 200 MeV,
where iron's table rises and nothing else does. The elastic part is further below Geant4 than before, up to 200 MeV.

## Behind 20 mm of the alloy, against TOPAS

200 MeV, one pencil; engine 4e6 protons, TOPAS 1e6. Energy per proton in the 200 mm of water behind the slab; standard errors
from the four quarters of the field.

| | Before | After | Water slab (control) |
|---|---|---|---|
| R80 | -0.17 mm | -0.16 mm | -0.45 mm |
| All | +0.9% ± 0.1 | +1.1% ± 0.1 | +1.5% ± 0.1 |
| Within 20 mm of the axis | +2.4% ± 0.1 | +2.6% ± 0.1 | +1.9% ± 0.1 |
| 20 to 50 mm from the axis | **-15.8% ± 0.6** | **-16.3% ± 0.6** | -1.9% ± 0.4 |

**The engine scatters too little behind titanium, and this change does not cure it.** The ring holds 7% of the energy. The
cause is not known: #183.

One energy and one thickness. Compared with TOPAS, not with a measurement.
