# Results: copper above 150 MeV and titanium against TOPAS/Geant4

Written by `analyse.py`; do not edit. What is compared, and the rules, are in `PLAN.md`. Geant4 11.3.2, OpenTOPAS 4.3.0.

## 1. Checks of the Geant4 cross-section method

Direct: `G4HadronicProcessStore`, per atom. Thin target: first nuclear event of each of 1e7 protons in 0.2 g/cm2 (integral approach off).
z = (thin target - direct) / standard error. List `bic`.

| Element | MeV | Elastic direct, b | Elastic thin target, b | z | Inelastic direct, b | Inelastic thin target, b | z | Mean energy leaving the foil, MeV |
|---|---|---|---|---|---|---|---|---|
| O | 100 | 0.3520 | 0.3557 ± 0.0022 | +1.7 | 0.2930 | 0.2945 ± 0.0020 | +0.7 | 98.72 |
| O | 130 | 0.2160 | 0.2142 ± 0.0017 | -1.1 | 0.2850 | 0.2837 ± 0.0019 | -0.6 | 128.94 |
| O | 150 | 0.1590 | 0.1569 ± 0.0014 | -1.4 | 0.2790 | 0.2793 ± 0.0019 | +0.1 | 149.05 |
| O | 170 | 0.1250 | 0.1269 ± 0.0013 | +1.5 | 0.2785 | 0.2790 ± 0.0019 | +0.3 | 169.12 |
| O | 200 | 0.1020 | 0.1030 ± 0.0012 | +0.8 | 0.2760 | 0.2776 ± 0.0019 | +0.8 | 199.21 |
| O | 225 | 0.0970 | 0.0961 ± 0.0011 | -0.8 | 0.2730 | 0.2757 ± 0.0019 | +1.4 | 224.27 |
| O | 250 | 0.0920 | 0.0944 ± 0.0011 | +2.2 | 0.2700 | 0.2708 ± 0.0019 | +0.4 | 249.31 |
| Ca | 100 | 0.7670 | 0.7813 ± 0.0051 | +2.8 | 0.5730 | 0.5737 ± 0.0044 | +0.2 | 98.85 |
| Ca | 130 | 0.5160 | 0.5157 ± 0.0041 | -0.1 | 0.5490 | 0.5544 ± 0.0043 | +1.2 | 129.05 |
| Ca | 150 | 0.4000 | 0.4053 ± 0.0037 | +1.4 | 0.5400 | 0.5420 ± 0.0042 | +0.5 | 149.13 |
| Ca | 170 | 0.3175 | 0.3141 ± 0.0032 | -1.0 | 0.5400 | 0.5412 ± 0.0042 | +0.3 | 169.20 |
| Ca | 200 | 0.2550 | 0.2559 ± 0.0029 | +0.3 | 0.5350 | 0.5479 ± 0.0043 | +3.0 | 199.28 |
| Ca | 225 | 0.2475 | 0.2466 ± 0.0029 | -0.3 | 0.5325 | 0.5375 ± 0.0042 | +1.2 | 224.33 |
| Ca | 250 | 0.2400 | 0.2419 ± 0.0028 | +0.7 | 0.5300 | 0.5344 ± 0.0042 | +1.0 | 249.37 |
| Ti | 100 | 0.9227 | 0.9158 ± 0.0060 | -1.2 | 0.6384 | 0.6399 ± 0.0050 | +0.3 | 98.97 |
| Ti | 130 | 0.6073 | 0.6125 ± 0.0049 | +1.1 | 0.6234 | 0.6328 ± 0.0050 | +1.9 | 129.15 |
| Ti | 150 | 0.4610 | 0.4687 ± 0.0043 | +1.8 | 0.6183 | 0.6143 ± 0.0049 | -0.8 | 149.22 |
| Ti | 170 | 0.3654 | 0.3682 ± 0.0038 | +0.7 | 0.6178 | 0.6177 ± 0.0050 | -0.0 | 169.29 |
| Ti | 200 | 0.2968 | 0.2979 ± 0.0034 | +0.3 | 0.6123 | 0.6136 ± 0.0049 | +0.3 | 199.36 |
| Ti | 225 | 0.2892 | 0.2872 ± 0.0034 | -0.6 | 0.6104 | 0.6106 ± 0.0049 | +0.0 | 224.40 |
| Ti | 250 | 0.2816 | 0.2784 ± 0.0033 | -0.9 | 0.6086 | 0.6111 ± 0.0049 | +0.5 | 249.44 |
| Fe | 100 | 1.0900 | 1.1015 ± 0.0072 | +1.6 | 0.7000 | 0.7066 ± 0.0057 | +1.2 | 98.99 |
| Fe | 130 | 0.7030 | 0.7113 ± 0.0057 | +1.4 | 0.6970 | 0.6958 ± 0.0057 | -0.2 | 129.16 |
| Fe | 150 | 0.5230 | 0.5217 ± 0.0049 | -0.3 | 0.6970 | 0.6905 ± 0.0057 | -1.1 | 149.24 |
| Fe | 170 | 0.4140 | 0.4119 ± 0.0044 | -0.5 | 0.6960 | 0.6990 ± 0.0057 | +0.5 | 169.30 |
| Fe | 200 | 0.3400 | 0.3366 ± 0.0040 | -0.9 | 0.6900 | 0.7004 ± 0.0057 | +1.8 | 199.37 |
| Fe | 225 | 0.3325 | 0.3318 ± 0.0039 | -0.2 | 0.6890 | 0.6973 ± 0.0057 | +1.5 | 224.41 |
| Fe | 250 | 0.3250 | 0.3276 ± 0.0039 | +0.7 | 0.6880 | 0.6932 ± 0.0057 | +0.9 | 249.45 |
| Cu | 100 | 1.1900 | 1.1815 ± 0.0079 | -1.1 | 0.7800 | 0.7848 ± 0.0064 | +0.8 | 99.03 |
| Cu | 130 | 0.8050 | 0.8053 ± 0.0065 | +0.0 | 0.7600 | 0.7596 ± 0.0063 | -0.1 | 129.19 |
| Cu | 150 | 0.6350 | 0.6453 ± 0.0058 | +1.8 | 0.7450 | 0.7483 ± 0.0063 | +0.5 | 149.27 |
| Cu | 170 | 0.5050 | 0.5027 ± 0.0052 | -0.4 | 0.7375 | 0.7336 ± 0.0062 | -0.6 | 169.33 |
| Cu | 200 | 0.4250 | 0.4237 ± 0.0047 | -0.3 | 0.7350 | 0.7329 ± 0.0062 | -0.3 | 199.39 |
| Cu | 225 | 0.4100 | 0.4185 ± 0.0047 | +1.8 | 0.7400 | 0.7476 ± 0.0063 | +1.2 | 224.43 |
| Cu | 250 | 0.3950 | 0.3898 ± 0.0045 | -1.1 | 0.7450 | 0.7374 ± 0.0062 | -1.2 | 249.47 |

**Check 1 (direct against thin target):** 70 comparisons, largest |z| 3.0, 1 beyond 3, 3 beyond 2 (about 3 expected by chance); mean z +0.40, root mean square 1.10 (1 expected). No step limited by a nuclear process was without effect.
**The first attempt failed this check:** 70 comparisons, largest |z| 60.0, 50 beyond 3, 55 beyond 2 (about 3 expected by chance); mean z +17.07, root mean square 25.27 (1 expected). It counted steps by process name with Geant4's integral approach on, which ends some steps with no interaction (see `xs.cc`); it is kept in `data/geant4_xs_first.txt`.

Largest overcount of the first attempt, elastic, thin target / direct: 1.596.

**Check 2 (Geant4 against the engine's ICRU table where it is complete), inelastic:**

| Element | MeV | Geant4, b | ICRU, b | Geant4 / ICRU |
|---|---|---|---|---|
| O | 100 | 0.2930 | 0.2970 | 0.987 |
| O | 130 | 0.2850 | 0.2950 | 0.966 |
| O | 150 | 0.2790 | 0.2950 | 0.946 |
| O | 170 | 0.2785 | 0.2950 | 0.944 |
| O | 200 | 0.2760 | 0.2950 | 0.936 |
| O | 225 | 0.2730 | 0.2950 | 0.925 |
| O | 250 | 0.2700 | 0.2950 | 0.915 |
| Cu | 100 | 0.7800 | 0.7803 | 1.000 |
| Cu | 130 | 0.7600 | 0.7388 | 1.029 |
| Cu | 150 | 0.7450 | 0.7386 | 1.009 |

Largest difference 8.5%; 0 of 10 points beyond 10%.

**Check 3 (copper at 200 MeV, foil of half the thickness):**

| Foil, g/cm2 | Elastic, b | Inelastic, b | Nuclear elastic, leaving beyond 5 degrees, b | Coulomb alone, beyond 5 degrees, b | Coulomb alone, beyond 10 degrees, b |
|---|---|---|---|---|---|
| 0.2 | 0.4237 ± 0.0047 | 0.7329 ± 0.0062 | 0.2716 ± 0.0038 | 0.1444 ± 0.0028 | 0.0160 ± 0.0009 |
| 0.1 | 0.4306 ± 0.0067 | 0.7454 ± 0.0089 | 0.2771 ± 0.0054 | 0.1377 ± 0.0038 | 0.0168 ± 0.0013 |

**The two lists:** the largest difference between `bert` and `bic` direct values over all elements and energies is 0 b.

Thin target at 200 MeV, Cu: `bert` elastic 0.4218 ± 0.0047, inelastic 0.7456 ± 0.0063 b; `bic` 0.4237 ± 0.0047, 0.7329 ± 0.0062 b.
Thin target at 200 MeV, Ti: `bert` elastic 0.2903 ± 0.0034, inelastic 0.6069 ± 0.0049 b; `bic` 0.2979 ± 0.0034, 0.6136 ± 0.0049 b.

## 2. Copper

Geant4 (`bic`): direct values; "beyond 5 degrees" from the thin target (direction on leaving the foil, laboratory angle).
Engine: every elastic event is drawn from 5 degrees up (centre of mass), so its listed value acts as a cross section beyond 5 degrees.

| MeV | Inelastic: Geant4 | ICRU | Geant4 / ICRU | Elastic, all angles: Geant4 | Nuclear elastic beyond 5 degrees: Geant4 | Coulomb alone beyond 5 degrees: Geant4 | Both beyond 5 degrees: Geant4 | Engine, line | Engine, hold | ICRU angular table summed from 5 degrees |
|---|---|---|---|---|---|---|---|---|---|---|
| 100 | 0.7800 | 0.7803 | 1.000 | 1.1900 | 1.0366 ± 0.0074 | 0.6288 ± 0.0058 | 1.6654 ± 0.0094 | 4.393 | 4.393 | 0.974 |
| 130 | 0.7600 | 0.7388 | 1.029 | 0.8050 | 0.6549 ± 0.0059 | 0.3524 ± 0.0043 | 1.0072 ± 0.0073 | 2.404 | 2.404 | 0.576 |
| 150 | 0.7450 | 0.7386 | 1.009 | 0.6350 | 0.4910 ± 0.0051 | 0.2580 ± 0.0037 | 0.7490 ± 0.0063 | 1.738 | 1.738 | 0.434 |
| 170 | 0.7375 | 0.7390 | 0.998 | 0.5050 | 0.3614 ± 0.0044 | 0.1982 ± 0.0032 | 0.5595 ± 0.0054 | 1.155 | 1.738 | none |
| 200 | 0.7350 | 0.7390 | 0.995 | 0.4250 | 0.2716 ± 0.0038 | 0.1444 ± 0.0028 | 0.4160 ± 0.0047 | 0.279 | 1.738 | none |
| 225 | 0.7400 | 0.7390 | 1.001 | 0.4100 | 0.2423 ± 0.0036 | 0.1019 ± 0.0023 | 0.3443 ± 0.0043 | 0.000 | 1.738 | none |
| 250 | 0.7450 | 0.7390 | 1.008 | 0.3950 | 0.2047 ± 0.0033 | 0.0834 ± 0.0021 | 0.2880 ± 0.0039 | 0.000 | 1.738 | none |

**Beyond wider angles.** A proton must turn by about 8 degrees or more in the brass to reach the ring of section 6. Engine: listed value x the share of its
angular table beyond the angle (the 150 MeV table above 150 MeV). Geant4: thin target, nuclear elastic and Coulomb together.

| MeV | Beyond 7.5 degrees: Geant4 | Engine, line | Engine, hold | Beyond 12.5 degrees (Geant4: 10 and 15): Geant4 at 10 | Geant4 at 15 | Engine, line | Engine, hold |
|---|---|---|---|---|---|---|---|
| 100 | 1.0391 ± 0.0074 | 2.670 | 2.670 | 0.6116 ± 0.0057 | 0.1231 ± 0.0025 | 0.696 | 0.696 |
| 130 | 0.5915 ± 0.0056 | 1.420 | 1.420 | 0.3161 ± 0.0041 | 0.0577 ± 0.0017 | 0.224 | 0.224 |
| 150 | 0.4129 ± 0.0047 | 0.919 | 0.919 | 0.1998 ± 0.0032 | 0.0414 ± 0.0015 | 0.112 | 0.112 |
| 170 | 0.2881 ± 0.0039 | 0.610 | 0.919 | 0.1325 ± 0.0026 | 0.0313 ± 0.0013 | 0.074 | 0.112 |
| 200 | 0.1923 ± 0.0032 | 0.148 | 0.919 | 0.0784 ± 0.0020 | 0.0219 ± 0.0011 | 0.018 | 0.112 |
| 225 | 0.1496 ± 0.0028 | 0.000 | 0.919 | 0.0552 ± 0.0017 | 0.0175 ± 0.0010 | 0.000 | 0.112 |
| 250 | 0.1149 ± 0.0025 | 0.000 | 0.919 | 0.0427 ± 0.0015 | 0.0151 ± 0.0009 | 0.000 | 0.112 |

## 3. What "elastic" means on each side

ICRU listed: the `Cross_section` line of the engine's file. ICRU from 5 degrees: its angular table summed over the engine's bins.
Geant4 all angles: the `hadElastic` cross section (nuclear; Coulomb scattering is in the electromagnetic processes).

| Element | MeV | ICRU listed, b | ICRU from 5 degrees, b | Listed / from 5 degrees | Geant4, all angles, b | Geant4 nuclear beyond 5 degrees, b | Geant4 Coulomb alone beyond 5 degrees, b |
|---|---|---|---|---|---|---|---|
| O | 100 | 0.241 | 0.232 | 1.04 | 0.3520 | 0.3115 ± 0.0020 | 0.0523 ± 0.0008 |
| O | 150 | 0.112 | 0.107 | 1.05 | 0.1590 | 0.1271 ± 0.0013 | 0.0220 ± 0.0005 |
| O | 200 | 0.076 | 0.071 | 1.07 | 0.1020 | 0.0773 ± 0.0010 | 0.0124 ± 0.0004 |
| O | 250 | 0.082 | 0.075 | 1.10 | 0.0920 | 0.0656 ± 0.0009 | 0.0079 ± 0.0003 |
| Ca | 100 | 0.573 | 0.544 | 1.05 | 0.7670 | 0.6811 ± 0.0048 | 0.3169 ± 0.0032 |
| Ca | 150 | 0.253 | 0.238 | 1.06 | 0.4000 | 0.3098 ± 0.0032 | 0.1310 ± 0.0021 |
| Ca | 200 | 0.173 | 0.157 | 1.10 | 0.2550 | 0.1704 ± 0.0024 | 0.0731 ± 0.0016 |
| Ca | 250 | 0.182 | 0.159 | 1.14 | 0.2400 | 0.1384 ± 0.0021 | 0.0407 ± 0.0012 |
| Ti (calcium file) | 100 | 0.573 | 0.544 | 1.05 | 0.9227 | 0.8027 ± 0.0056 | 0.3745 ± 0.0039 |
| Ti (calcium file) | 150 | 0.253 | 0.238 | 1.06 | 0.4610 | 0.3564 ± 0.0038 | 0.1535 ± 0.0025 |
| Ti (calcium file) | 200 | 0.173 | 0.157 | 1.10 | 0.2968 | 0.1950 ± 0.0028 | 0.0839 ± 0.0018 |
| Ti (calcium file) | 250 | 0.182 | 0.159 | 1.14 | 0.2816 | 0.1538 ± 0.0025 | 0.0508 ± 0.0014 |
| Fe | 100 | 0.838 | 0.787 | 1.06 | 1.0900 | 0.9654 ± 0.0067 | 0.5253 ± 0.0049 |
| Fe | 150 | 0.365 | 0.339 | 1.08 | 0.5230 | 0.3984 ± 0.0043 | 0.2107 ± 0.0031 |
| Fe | 200 | 0.243 | 0.217 | 1.12 | 0.3400 | 0.2163 ± 0.0032 | 0.1116 ± 0.0023 |
| Fe | 250 | 0.242 | 0.209 | 1.16 | 0.3250 | 0.1754 ± 0.0029 | 0.0665 ± 0.0018 |
| Cu | 100 | 4.393 | 0.974 | 4.51 | 1.1900 | 1.0366 ± 0.0074 | 0.6288 ± 0.0058 |
| Cu | 150 | 1.738 | 0.434 | 4.00 | 0.6350 | 0.4910 ± 0.0051 | 0.2580 ± 0.0037 |
| Cu | 200 | none | none |  | 0.4250 | 0.2716 ± 0.0038 | 0.1444 ± 0.0028 |
| Cu | 250 | none | none |  | 0.3950 | 0.2047 ± 0.0033 | 0.0834 ± 0.0021 |

Copper's listed value over its own table from 5 degrees, at every row of the file from 50 MeV: 50 MeV 5.36, 55 MeV 5.29, 60 MeV 5.20, 65 MeV 5.11, 70 MeV 5.02, 75 MeV 4.92, 80 MeV 4.83, 85 MeV 4.74, 90 MeV 4.66, 95 MeV 4.59, 100 MeV 4.51, 110 MeV 4.39, 120 MeV 4.27, 130 MeV 4.18, 140 MeV 4.09, 150 MeV 4.00.

## 4. Titanium

Atomic weights from the engine's files: Ti 47.867, Ca 40.078, Fe 55.845. Barn per titanium atom; in brackets, choice / Geant4 - 1.

**Inelastic**

| MeV | Geant4 Ti | Calcium as it is | Iron as it is, per unit mass | Calcium x A^(2/3) | Iron x A^(2/3) |
|---|---|---|---|---|---|
| 100 | 0.6384 | 0.5830 (-8.7%) | 0.6221 (-2.6%) | 0.6563 (+2.8%) | 0.6549 (+2.6%) |
| 130 | 0.6234 | 0.5486 (-12.0%) | 0.5806 (-6.9%) | 0.6176 (-0.9%) | 0.6112 (-1.9%) |
| 150 | 0.6183 | 0.5372 (-13.1%) | 0.5761 (-6.8%) | 0.6047 (-2.2%) | 0.6065 (-1.9%) |
| 170 | 0.6178 | 0.5300 (-14.2%) | 0.5908 (-4.4%) | 0.5966 (-3.4%) | 0.6219 (+0.7%) |
| 200 | 0.6123 | 0.5290 (-13.6%) | 0.6332 (+3.4%) | 0.5955 (-2.7%) | 0.6666 (+8.9%) |
| 225 | 0.6104 | 0.5329 (-12.7%) | 0.6848 (+12.2%) | 0.5999 (-1.7%) | 0.7209 (+18.1%) |
| 250 | 0.6086 | 0.5352 (-12.1%) | 0.7418 (+21.9%) | 0.6025 (-1.0%) | 0.7809 (+28.3%) |
| **largest error** | | **14.2%** | **21.9%** | **3.4%** | **28.3%** |

**Rule for B:** smallest largest error: **Calcium x A^(2/3)** (3.4%), then Calcium as it is (14.2%). Margin 10.8 points.

**Elastic** (listed values; see section 3 for what they mean)

| MeV | Geant4 Ti | Calcium as it is | Iron as it is, per unit mass | Calcium x A^(2/3) | Iron x A^(2/3) |
|---|---|---|---|---|---|
| 100 | 0.9227 | 0.5734 (-37.9%) | 0.7183 (-22.2%) | 0.6455 (-30.0%) | 0.7561 (-18.1%) |
| 130 | 0.6073 | 0.3352 (-44.8%) | 0.4169 (-31.3%) | 0.3774 (-37.9%) | 0.4389 (-27.7%) |
| 150 | 0.4610 | 0.2527 (-45.2%) | 0.3129 (-32.1%) | 0.2845 (-38.3%) | 0.3294 (-28.5%) |
| 170 | 0.3654 | 0.2072 (-43.3%) | 0.2547 (-30.3%) | 0.2333 (-36.2%) | 0.2681 (-26.6%) |
| 200 | 0.2968 | 0.1730 (-41.7%) | 0.2084 (-29.8%) | 0.1948 (-34.4%) | 0.2194 (-26.1%) |
| 225 | 0.2892 | 0.1722 (-40.5%) | 0.2020 (-30.1%) | 0.1938 (-33.0%) | 0.2127 (-26.5%) |
| 250 | 0.2816 | 0.1821 (-35.3%) | 0.2073 (-26.4%) | 0.2050 (-27.2%) | 0.2183 (-22.5%) |
| **largest error** | | **45.2%** | **32.1%** | **38.3%** | **28.5%** |

**Controls: Geant4 against the engine's ICRU table for the two donors, and titanium's thin-target check**

| MeV | Ca inelastic: Geant4 | ICRU | Geant4 / ICRU | Fe inelastic: Geant4 | ICRU | Geant4 / ICRU | Ca elastic: Geant4 | ICRU listed | Fe elastic: Geant4 | ICRU listed |
|---|---|---|---|---|---|---|---|---|---|---|
| 100 | 0.5730 | 0.5830 | 0.983 | 0.7000 | 0.7258 | 0.964 | 0.7670 | 0.5734 | 1.0900 | 0.8380 |
| 130 | 0.5490 | 0.5486 | 1.001 | 0.6970 | 0.6774 | 1.029 | 0.5160 | 0.3352 | 0.7030 | 0.4864 |
| 150 | 0.5400 | 0.5372 | 1.005 | 0.6970 | 0.6721 | 1.037 | 0.4000 | 0.2527 | 0.5230 | 0.3651 |
| 170 | 0.5400 | 0.5300 | 1.019 | 0.6960 | 0.6893 | 1.010 | 0.3175 | 0.2072 | 0.4140 | 0.2971 |
| 200 | 0.5350 | 0.5290 | 1.011 | 0.6900 | 0.7387 | 0.934 | 0.2550 | 0.1730 | 0.3400 | 0.2432 |
| 225 | 0.5325 | 0.5329 | 0.999 | 0.6890 | 0.7989 | 0.862 | 0.2475 | 0.1722 | 0.3325 | 0.2357 |
| 250 | 0.5300 | 0.5352 | 0.990 | 0.6880 | 0.8654 | 0.795 | 0.2400 | 0.1821 | 0.3250 | 0.2419 |

Largest disagreement between Geant4 and ICRU on the donors' own inelastic values: 20.5%.
**Iron's rise from 150 to 250 MeV:** ICRU x1.288, Geant4 x0.987. Does Geant4 show it: **no**.

Geant4's inelastic values over A^(2/3) (barn), a check of the scaling itself: Ca 0.0489, 0.0461, 0.0457, 0.0453; Ti 0.0484, 0.0469, 0.0464, 0.0462; Fe 0.0479, 0.0477, 0.0472, 0.0471; Cu 0.0490, 0.0468, 0.0462, 0.0468 (100, 150, 200, 250 MeV).

**The plan's limit on the rule for B:** the winner's margin (10.8 points, Calcium x A^(2/3) over Calcium as it is) is smaller than the largest disagreement between Geant4 and ICRU on the donors (20.5%). Verdict by the plan: **NOT ROBUST**. By donor: calcium disagrees by at most 1.9%, iron by at most 20.5%.

**Elastic beyond 5 degrees, per titanium atom, against Geant4's titanium** (nuclear elastic, thin target). Engine side: the donor's angular table
summed from 5 degrees. In brackets, value / Geant4 - 1. The last two columns are the donors against Geant4 for their own element.

| MeV | Geant4 Ti, b | Alloy today (iron, per unit mass) | Calcium as it is | Calcium x 1.126 | Calcium's table / Geant4 Ca - 1 | Iron's table / Geant4 Fe - 1 |
|---|---|---|---|---|---|---|
| 100 | 0.8027 ± 0.0056 | 0.675 (-16%) | 0.544 (-32%) | 0.613 (-24%) | -20% | -18% |
| 150 | 0.3564 ± 0.0038 | 0.291 (-18%) | 0.238 (-33%) | 0.268 (-25%) | -23% | -15% |
| 200 | 0.1950 ± 0.0028 | 0.186 (-4%) | 0.157 (-19%) | 0.177 (-9%) | -8% | +0% |
| 250 | 0.1538 ± 0.0025 | 0.179 (+16%) | 0.159 (+4%) | 0.179 (+17%) | +15% | +19% |

## 5. Published measurements of the reaction cross section, 90 to 260 MeV

Rows of the EXFOR library as tabulated by IAEA-NDS (`data/exfor_p_non_90_260MeV.txt`, written by `exfor_rows.py`). Geant4: the direct
inelastic value, interpolated in a straight line between the energies printed (50, 100, 130, 150, 170, 200, 225, 250 MeV).
ICRU: the engine's file for that element (for titanium, the calcium file it holds).

| Target | MeV | Measured, b | First author, year | EXFOR entry | Geant4, b | Geant4 / measured | ICRU file, b | ICRU / measured |
|---|---|---|---|---|---|---|---|---|
| Ca | 99.3 | 0.580 ± 0.016 | P.Kirkby, 1966 | O0340-007-0 | 0.575 | 0.991 | 0.584 | 1.007 |
| Ca | 179.6 | 0.524 ± 0.014 | A.Johansson, 1961 | D0533-006-0 | 0.538 | 1.027 | 0.527 | 1.006 |
| Ti | 99.9 | 0.674 ± 0.019 | P.Kirkby, 1966 | O0340-009-0 | 0.639 | 0.948 | 0.583 | 0.865 |
| Fe | 98.7 | 0.747 ± 0.021 | P.Kirkby, 1966 | O0340-011-0 | 0.705 | 0.944 | 0.729 | 0.976 |
| Fe | 179.6 | 0.662 ± 0.019 | A.Johansson, 1961 | D0533-007-0 | 0.694 | 1.048 | 0.701 | 1.058 |
| Fe | 230 | 0.683 ± 0.012 | P.U.Renberg, 1972 | O0213-005-0 | 0.689 | 1.008 | 0.812 | 1.189 |
| Fe | 230 | 0.685 ± 0.013 | P.U.Renberg, 1972 | O0213-005-0 | 0.689 | 1.006 | 0.812 | 1.186 |
| Cu | 95 | 0.774 ± 0.022 | R.Goloskie, 1962 | C1211-004-0 | 0.797 | 1.030 | 0.792 | 1.023 |
| Cu | 99 | 0.835 ± 0.023 | P.Kirkby, 1966 | O0340-014-0 | 0.783 | 0.938 | 0.783 | 0.937 |
| Cu | 113 | 0.751 ± 0.025 | R.Goloskie, 1962 | C1211-004-0 | 0.771 | 1.027 | 0.757 | 1.008 |
| Cu | 133 | 0.779 ± 0.023 | R.Goloskie, 1962 | C1211-004-0 | 0.758 | 0.973 | 0.738 | 0.947 |
| Cu | 134 | 0.752 ± 0.000 (no error given) | J.M.Cassels, 1954 | O1947-004-0 | 0.757 | 1.007 | 0.737 | 0.981 |
| Cu | 225 | 0.761 ± 0.017 | P.U.Renberg, 1972 | O0213-006-0 | 0.740 | 0.972 | 0.739 | 0.971 |
| Cu | 225 | 0.768 ± 0.017 | P.U.Renberg, 1972 | O0213-006-0 | 0.740 | 0.964 | 0.739 | 0.962 |

**The four choices against the one titanium measurement** (99.9 MeV, 0.674 ± 0.019 b): Calcium as it is 0.583 b (-4.8 standard errors); Iron as it is, per unit mass 0.622 b (-2.7 standard errors); Calcium x A^(2/3) 0.656 b (-0.9 standard errors); Iron x A^(2/3) 0.655 b (-1.0 standard errors).

**Geant4 has no table for titanium.** Its Barashenkov tables hold Z = 2, 4, 6, 7, 8, 11, 13, 14, 20, 26, 29, 42, 48, 50, 74, 82, 92 (`G4ComponentBarNucleonNucleusXsc.cc`); a nucleus between two of them gets both neighbours' values scaled by A^(2/3) and weighted by distance in A. Rebuilt here from Geant4's own calcium and iron values with the engine's atomic weights, that rule gives Geant4's titanium inelastic value within 0.00% at all seven energies.

## 6. Dose behind 20 mm of brass at 200 MeV

Energy per primary. Engine: 1e6 primaries a seed. TOPAS: 500000 histories a seed.

**Brass's stopping power file over the mass-weighted sum of the copper and lead files** (`G4_Stop_Pow.dat`): 50 MeV 1.006, 100 MeV 0.956, 150 MeV 0.932, 200 MeV 0.918, 250 MeV 0.908.

**Water case** (mean ± standard error over seeds)

| Arm | Seeds | T: all the water behind the first 20 mm, MeV | F: first 10 mm of that water, MeV | **R: ring 20-50 mm, depth 20-178 mm, MeV** |
|---|---|---|---|---|
| Engine, line | 10 | 124.3405 ± 0.0146 | 5.1435 ± 0.0013 | 4.5860 ± 0.0076 |
| Engine, hold | 10 | 124.3410 ± 0.0145 | 5.1434 ± 0.0013 | 4.5860 ± 0.0076 |
| TOPAS `bic` | 4 | 122.4743 ± 0.0076 | 5.0703 ± 0.0027 | 4.5174 ± 0.0159 |
| TOPAS `bic`, neutrons and gammas included | 4 | 123.2693 ± 0.0069 | 5.0916 ± 0.0028 | 4.7530 ± 0.0170 |

**Slab case** (mean ± standard error over seeds)

| Arm | Seeds | T: all the water behind the first 20 mm, MeV | F: first 10 mm of that water, MeV | P: highest 1 mm slice, MeV | **R: ring 20-50 mm, depth 20-178 mm, MeV** | R80, mm from the entry face | Ring 20-50 mm, depth 20 mm to the arm's own R80, MeV |
|---|---|---|---|---|---|---|---|
| Engine, line | 10 | 131.0359 ± 0.0142 | 5.5635 ± 0.0016 | 2.0258 ± 0.0007 | 12.5303 ± 0.0110 | 178.601 ± 0.002 | 12.5303 ± 0.0110 |
| Engine, hold | 10 | 130.9718 ± 0.0123 | 5.5719 ± 0.0018 | 1.9808 ± 0.0005 | 16.0648 ± 0.0069 | 178.454 ± 0.003 | 16.0648 ± 0.0069 |
| Engine, line, brass stopping power summed | 4 | 127.3429 ± 0.0167 | 5.6681 ± 0.0021 | 2.0692 ± 0.0007 | 11.9066 ± 0.0126 | 170.344 ± 0.007 | 11.4364 ± 0.0125 |
| Engine, hold, brass stopping power summed | 4 | 127.2146 ± 0.0173 | 5.6752 ± 0.0032 | 2.0201 ± 0.0009 | 15.0373 ± 0.0227 | 170.223 ± 0.007 | 14.5243 ± 0.0219 |
| TOPAS `bic` | 8 | 126.8020 ± 0.0335 | 5.6184 ± 0.0016 | 2.1006 ± 0.0014 | 11.7945 ± 0.0153 | 171.120 ± 0.003 | 11.3212 ± 0.0154 |
| TOPAS `bert` | 8 | 129.5290 ± 0.0278 | 5.8371 ± 0.0025 | 2.1031 ± 0.0014 | 12.9984 ± 0.0159 | 171.117 ± 0.003 | 12.5250 ± 0.0161 |
| TOPAS `noel` | 4 | 126.8329 ± 0.0407 | 5.5902 ± 0.0010 | 2.2588 ± 0.0018 | 7.3934 ± 0.0149 | 171.516 ± 0.008 | 6.9285 ± 0.0137 |
| TOPAS `bic`, neutrons and gammas included | 8 | 127.9940 ± 0.0319 | 5.7448 ± 0.0015 | 2.1044 ± 0.0014 | 12.2282 ± 0.0149 | 171.123 ± 0.003 | 11.7455 ± 0.0150 |

**Engine, water case, hold against line** (no copper, so the two engines must agree): the profiles are not identical bit for bit; hold - line, same seeds: T +0.0004 ± 0.0002 MeV, R +0.00006 ± 0.00018 MeV. The runs use 4 threads, which are not reproducible bit for bit; with 1 thread `../copper_elastic` found the two byte-identical.

**Control 1 (water, T):** engine / `bic` = 1.0152, **outside** the 1% limit; against `bic` with neutrons and gammas included 1.0087. R80 cannot be read: the range of 200 MeV protons is beyond the 220 mm block.
Engine / `bic` by depth, water case, whole cross-section: 20-60 mm 1.0140, 60-100 mm 1.0174, 100-140 mm 1.0222, 140-180 mm 1.0154, 180-220 mm 1.0087.
**Control 2 (water, R):** engine - `bic` = +0.0685 ± 0.0176 MeV (+1.5% of `bic`).

**Control 5 (hold - line here against the laptop's, same seeds):** R: here +28.21 ± 0.10% of line; laptop +28.21 ± 0.09% of line (from +21.45% of main; line - main was -23.95% of main); P: here -2.22 ± 0.04% of line; laptop -2.23 ± 0.03% of line (from -2.08% of main; line - main was -6.73% of main).

**Decision table, as planned** (MeV per primary; ± standard error)

| Quantity | line | hold | D = hold - line (same seeds) | `bic` | `bert` | `bert` - `bic` | line - `bic` | hold - `bic` |
|---|---|---|---|---|---|---|---|---|
| R: ring 20-50 mm, depth 20-178 mm, MeV | 12.5303 ± 0.0110 | 16.0648 ± 0.0069 | 3.5345 ± 0.0125 | 11.7945 ± 0.0153 | 12.9984 ± 0.0159 | 1.2039 ± 0.0221 | 0.7358 ± 0.0188 | 4.2703 ± 0.0168 |
| Ring 20-50 mm, depth 20 mm to the arm's own R80, MeV | 12.5303 ± 0.0110 | 16.0648 ± 0.0069 | 3.5345 ± 0.0125 | 11.3212 ± 0.0154 | 12.5250 ± 0.0161 | 1.2038 ± 0.0223 | 1.2092 ± 0.0189 | 4.7437 ± 0.0169 |
| P: highest 1 mm slice, MeV | 2.0258 ± 0.0007 | 1.9808 ± 0.0005 | -0.0451 ± 0.0008 | 2.1006 ± 0.0014 | 2.1031 ± 0.0014 | 0.0025 ± 0.0019 | -0.0748 ± 0.0015 | -0.1198 ± 0.0015 |
| T: all the water behind the first 20 mm, MeV | 131.0359 ± 0.0142 | 130.9718 ± 0.0123 | -0.0641 ± 0.0219 | 126.8020 ± 0.0335 | 129.5290 ± 0.0278 | 2.7271 ± 0.0435 | 4.2339 ± 0.0364 | 4.1698 ± 0.0357 |
| F: first 10 mm of that water, MeV | 5.5635 ± 0.0016 | 5.5719 ± 0.0018 | 0.0083 ± 0.0025 | 5.6184 ± 0.0016 | 5.8371 ± 0.0025 | 0.2187 ± 0.0030 | -0.0549 ± 0.0022 | -0.0466 ± 0.0024 |
| R80, mm from the entry face | 178.601 ± 0.002 | 178.454 ± 0.003 | -0.147 ± 0.003 | 171.120 ± 0.003 | 171.117 ± 0.003 | -0.004 ± 0.005 | 7.481 ± 0.004 | 7.334 ± 0.004 |

Rule for A on R: |D| = 3.5345; 3 standard errors = 0.0564; spread between the lists = 1.2039; water-case difference = 0.0685. |D| is larger than all three. Nearer to `bic`: **line** (line +6.2%, hold +36.2% of `bic`). `bic` lies outside the two candidates by 0.7358 MeV, less than |D|.
Relative standard error of R: `bic` 0.13%, `bert` 0.12% (limit 1%).

**Decision table, added: brass stopping power summed from copper and lead** (MeV per primary; ± standard error)

| Quantity | line | hold | D = hold - line (same seeds) | `bic` | `bert` | `bert` - `bic` | line - `bic` | hold - `bic` |
|---|---|---|---|---|---|---|---|---|
| R: ring 20-50 mm, depth 20-178 mm, MeV | 11.9066 ± 0.0126 | 15.0373 ± 0.0227 | 3.1307 ± 0.0340 | 11.7945 ± 0.0153 | 12.9984 ± 0.0159 | 1.2039 ± 0.0221 | 0.1121 ± 0.0198 | 3.2428 ± 0.0274 |
| Ring 20-50 mm, depth 20 mm to the arm's own R80, MeV | 11.4364 ± 0.0125 | 14.5243 ± 0.0219 | 3.0879 ± 0.0329 | 11.3212 ± 0.0154 | 12.5250 ± 0.0161 | 1.2038 ± 0.0223 | 0.1152 ± 0.0199 | 3.2031 ± 0.0268 |
| P: highest 1 mm slice, MeV | 2.0692 ± 0.0007 | 2.0201 ± 0.0009 | -0.0492 ± 0.0015 | 2.1006 ± 0.0014 | 2.1031 ± 0.0014 | 0.0025 ± 0.0019 | -0.0313 ± 0.0015 | -0.0805 ± 0.0017 |
| T: all the water behind the first 20 mm, MeV | 127.3429 ± 0.0167 | 127.2146 ± 0.0173 | -0.1283 ± 0.0290 | 126.8020 ± 0.0335 | 129.5290 ± 0.0278 | 2.7271 ± 0.0435 | 0.5409 ± 0.0375 | 0.4126 ± 0.0377 |
| F: first 10 mm of that water, MeV | 5.6681 ± 0.0021 | 5.6752 ± 0.0032 | 0.0071 ± 0.0052 | 5.6184 ± 0.0016 | 5.8371 ± 0.0025 | 0.2187 ± 0.0030 | 0.0497 ± 0.0026 | 0.0568 ± 0.0036 |
| R80, mm from the entry face | 170.344 ± 0.007 | 170.223 ± 0.007 | -0.121 ± 0.011 | 171.120 ± 0.003 | 171.117 ± 0.003 | -0.004 ± 0.005 | -0.777 ± 0.008 | -0.898 ± 0.008 |

Rule for A on R: |D| = 3.1307; 3 standard errors = 0.0821; spread between the lists = 1.2039; water-case difference = 0.0685. |D| is larger than all three. Nearer to `bic`: **line** (line +1.0%, hold +27.5% of `bic`). `bic` lies outside the two candidates by 0.1121 MeV, less than |D|.
Relative standard error of R: `bic` 0.13%, `bert` 0.12% (limit 1%).

**Ring by depth** (20-50 mm from the axis, 20 mm depth bands, MeV per primary x 1000; depth from the entry face)

| Depth, mm | Engine, line | Engine, hold | Engine, line, brass stopping power summed | Engine, hold, brass stopping power summed | TOPAS `bic` | TOPAS `bert` | TOPAS `noel` |
|---|---|---|---|---|---|---|---|
| 20-40 | 112.7 ± 1.2 | 115.4 ± 0.7 | 106.9 ± 0.6 | 112.4 ± 1.9 | 139.1 ± 0.9 | 182.6 ± 1.5 | 135.4 ± 1.3 |
| 40-60 | 338.9 ± 1.2 | 377.2 ± 1.7 | 330.0 ± 0.9 | 366.0 ± 1.8 | 354.1 ± 1.7 | 529.4 ± 1.9 | 305.3 ± 1.7 |
| 60-80 | 558.4 ± 1.4 | 670.9 ± 1.7 | 553.3 ± 2.4 | 665.3 ± 1.1 | 509.2 ± 1.1 | 729.5 ± 3.8 | 372.9 ± 1.3 |
| 80-100 | 802.4 ± 1.8 | 1045.9 ± 1.4 | 814.9 ± 1.4 | 1055.9 ± 2.0 | 696.4 ± 2.1 | 920.5 ± 3.3 | 414.9 ± 1.7 |
| 100-120 | 1150.8 ± 2.4 | 1570.5 ± 2.0 | 1211.5 ± 3.9 | 1626.5 ± 7.0 | 1033.2 ± 3.5 | 1244.7 ± 3.6 | 527.8 ± 1.1 |
| 120-140 | 1704.1 ± 2.5 | 2318.5 ± 2.7 | 1878.9 ± 5.1 | 2504.4 ± 6.3 | 1693.4 ± 3.4 | 1885.7 ± 4.6 | 864.4 ± 2.6 |
| 140-160 | 2763.1 ± 3.1 | 3629.5 ± 2.6 | 3457.6 ± 6.5 | 4451.0 ± 4.4 | 3334.2 ± 5.2 | 3457.2 ± 5.2 | 1838.1 ± 4.9 |
| 160-180 | 5464.0 ± 3.5 | 6743.1 ± 4.6 | 3554.2 ± 5.6 | 4256.6 ± 5.1 | 4036.4 ± 3.2 | 4050.4 ± 3.4 | 2936.6 ± 7.5 |
| 180-200 | 235.2 ± 0.9 | 250.7 ± 0.5 | 0.0 ± 0.0 | 0.0 ± 0.0 | 0.1 ± 0.0 | 0.1 ± 0.0 | 0.1 ± 0.0 |

**The ring's agreement is a sum of differences that cancel with depth.** Engine, line, brass stopping power summed, against `bic`: 20-40 mm -23.1%; 80-120 mm +17.2%; 160-180 mm -11.9%; 20-178 mm +1.0%.
