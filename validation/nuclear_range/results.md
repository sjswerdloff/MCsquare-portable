# Results: nuclear range and ions

Written by `analyse.py`. Uncertainties are standard errors over 30 seeds (101 to 130) of 1e6 primaries.

## Water, 150 MeV

Base R80 158.2049 ± 0.0008 mm. Relative standard error of one base quantity: depth dose, whole 0.0032%, depth dose, first 10 mm 0.0105%, depth dose, 10 mm at half range 0.0110%, depth dose, peak height 0.0168%, ring 20 to 50 mm, entry to r80 0.0942%.

### Dose

Difference from the base, in percent of the base (R80 in mm).

| Fix | Quantity | Difference | Standard error | Reading | Reaches "matters for dose" |
|---|---|---|---|---|---|
| Fix 2, bottom | Depth dose, whole | +0.0021% | 0.0053% | not seen, smaller than 0.013% | no (limit 0.1%) |
| Fix 2, bottom | Depth dose, first 10 mm | +0.0023% | 0.0164% | not seen, smaller than 0.035% | no (limit 0.1%) |
| Fix 2, bottom | Depth dose, 10 mm at half range | +0.0007% | 0.0162% | not seen, smaller than 0.033% | no (limit 0.1%) |
| Fix 2, bottom | Depth dose, peak height | -0.0175% | 0.0212% | not seen, smaller than 0.06% | no (limit 0.1%) |
| Fix 2, bottom | Ring 20 to 50 mm, entry to R80 | -0.0160% | 0.1438% | not seen, smaller than 0.3% | no (limit 1.0%) |
| Fix 2, bottom | R80 | +0.0003 mm | 0.0012 mm | not seen, smaller than 0.0027 mm | no (limit 0.02 mm) |
| Fix 3, ions | Depth dose, whole | +0.0138% | 0.0041% | seen | no (limit 0.1%) |
| Fix 3, ions | Depth dose, first 10 mm | -0.0098% | 0.0156% | not seen, smaller than 0.041% | no (limit 0.1%) |
| Fix 3, ions | Depth dose, 10 mm at half range | +0.0286% | 0.0146% | not seen, smaller than 0.058% | no (limit 0.1%) |
| Fix 3, ions | Depth dose, peak height | -0.0064% | 0.0226% | not seen, smaller than 0.052% | no (limit 0.1%) |
| Fix 3, ions | Ring 20 to 50 mm, entry to R80 | +0.1423% | 0.1454% | not seen, smaller than 0.43% | no (limit 1.0%) |
| Fix 3, ions | R80 | +0.0004 mm | 0.0010 mm | not seen, smaller than 0.0024 mm | no (limit 0.02 mm) |
| All three | Depth dose, whole | +0.0077% | 0.0040% | not seen, smaller than 0.016% | no (limit 0.1%) |
| All three | Depth dose, first 10 mm | +0.0159% | 0.0134% | not seen, smaller than 0.043% | no (limit 0.1%) |
| All three | Depth dose, 10 mm at half range | +0.0407% | 0.0136% | seen, marginal (2 to 3 standard errors) | no (limit 0.1%) |
| All three | Depth dose, peak height | -0.0188% | 0.0196% | not seen, smaller than 0.058% | no (limit 0.1%) |
| All three | Ring 20 to 50 mm, entry to R80 | +0.2259% | 0.1337% | not seen, smaller than 0.49% | no (limit 1.0%) |
| All three | R80 | -0.0021 mm | 0.0011 mm | not seen, smaller than 0.0044 mm | no (limit 0.02 mm) |

### Depth dose in 10 mm bands (descriptive, not in the plan)

Difference from the base in percent of the base's dose in the band ± standard error. Bands up to the base R80.

| Depth, mm | Fix 2, bottom | Fix 3, ions | All three |
|---|---|---|---|
| 0-10 | +0.002 ± 0.016 | -0.010 ± 0.016 | +0.016 ± 0.013 |
| 10-20 | -0.007 ± 0.018 | -0.015 ± 0.017 | +0.004 ± 0.015 |
| 20-30 | +0.007 ± 0.015 | +0.000 ± 0.017 | -0.012 ± 0.015 |
| 30-40 | -0.002 ± 0.019 | -0.022 ± 0.019 | -0.004 ± 0.016 |
| 40-50 | +0.003 ± 0.015 | +0.010 ± 0.017 | -0.002 ± 0.017 |
| 50-60 | -0.013 ± 0.013 | +0.029 ± 0.018 | +0.030 ± 0.017 |
| 60-70 | -0.032 ± 0.019 | +0.031 ± 0.017 | +0.011 ± 0.021 |
| 70-80 | +0.002 ± 0.017 | +0.038 ± 0.016 | +0.043 ± 0.015 |
| 80-90 | +0.005 ± 0.017 | +0.035 ± 0.014 | +0.031 ± 0.014 |
| 90-100 | -0.004 ± 0.018 | +0.036 ± 0.017 | +0.005 ± 0.018 |
| 100-110 | +0.005 ± 0.012 | +0.034 ± 0.014 | +0.014 ± 0.014 |
| 110-120 | +0.012 ± 0.015 | +0.002 ± 0.016 | -0.006 ± 0.014 |
| 120-130 | +0.017 ± 0.012 | +0.006 ± 0.011 | +0.006 ± 0.011 |
| 130-140 | +0.003 ± 0.011 | +0.013 ± 0.013 | +0.005 ± 0.012 |
| 140-150 | +0.012 ± 0.012 | +0.012 ± 0.013 | +0.014 ± 0.011 |
| 150-160 | +0.004 ± 0.011 | +0.010 ± 0.012 | -0.007 ± 0.012 |

### Depth dose in 1 mm slices, first 15 mm (descriptive, not in the plan)

Difference from the base in percent of the base's dose in the slice ± standard error.

| Depth, mm | Fix 2, bottom | Fix 3, ions | All three |
|---|---|---|---|
| 0-1 | -0.01 ± 0.03 | -0.01 ± 0.03 | +0.01 ± 0.04 |
| 1-2 | -0.01 ± 0.03 | -0.04 ± 0.03 | -0.07 ± 0.03 |
| 2-3 | -0.02 ± 0.03 | +0.00 ± 0.03 | +0.04 ± 0.03 |
| 3-4 | +0.04 ± 0.03 | +0.01 ± 0.03 | +0.05 ± 0.03 |
| 4-5 | +0.01 ± 0.03 | -0.01 ± 0.03 | +0.05 ± 0.03 |
| 5-6 | +0.00 ± 0.04 | -0.05 ± 0.03 | -0.02 ± 0.03 |
| 6-7 | -0.01 ± 0.03 | -0.01 ± 0.04 | +0.02 ± 0.04 |
| 7-8 | +0.01 ± 0.03 | -0.01 ± 0.04 | +0.01 ± 0.03 |
| 8-9 | -0.01 ± 0.04 | +0.01 ± 0.03 | +0.02 ± 0.03 |
| 9-10 | +0.03 ± 0.03 | +0.00 ± 0.02 | +0.04 ± 0.03 |
| 10-11 | +0.01 ± 0.03 | -0.04 ± 0.03 | -0.01 ± 0.03 |
| 11-12 | -0.05 ± 0.04 | -0.04 ± 0.03 | -0.00 ± 0.03 |
| 12-13 | -0.07 ± 0.04 | -0.05 ± 0.03 | -0.06 ± 0.02 |
| 13-14 | -0.02 ± 0.03 | -0.00 ± 0.03 | -0.02 ± 0.03 |
| 14-15 | -0.01 ± 0.03 | -0.01 ± 0.04 | -0.00 ± 0.03 |

### Energy balance, MeV per primary

| | Base | Fix 2, bottom | Fix 3, ions | All three |
|---|---|---|---|---|
| Beam | 149.9994 ± 0.0000 | 149.9994 ± 0.0000 | 149.9994 ± 0.0000 | 149.9994 ± 0.0000 |
| Scored | 144.0796 ± 0.0047 | 144.0827 ± 0.0052 | 144.0995 ± 0.0041 | 144.0906 ± 0.0034 |
| Carried out of the grid | 0.0109 ± 0.0001 | 0.0108 ± 0.0002 | 0.0109 ± 0.0001 | 0.0112 ± 0.0002 |
| Removed unscored at inelastic interactions | 5.9090 ± 0.0047 | 5.9059 ± 0.0052 | 5.8891 ± 0.0041 | 5.8976 ± 0.0034 |
| of which by primary protons | 5.7960 ± 0.0047 | 5.7933 ± 0.0052 | 5.7878 ± 0.0042 | 5.7958 ± 0.0034 |
| of which by secondary protons | 0.1008 ± 0.0006 | 0.1004 ± 0.0005 | 0.1013 ± 0.0005 | 0.1018 ± 0.0005 |
| of which by deuterons | 0.0121 ± 0.0001 | 0.0121 ± 0.0001 | 0.0000 ± 0.0000 | 0.0000 ± 0.0000 |
| of which by alphas | 0.0001 ± 0.0000 | 0.0001 ± 0.0000 | 0.0000 ± 0.0000 | 0.0000 ± 0.0000 |
| Beam minus the three, largest of the runs | 1.0e-07 | 1.9e-07 | 1.1e-07 | 1.2e-07 |

Scored and removed, difference from the base:

- Fix 2, bottom: scored +0.0031 ± 0.0077, removed -0.0031 ± 0.0076, escaped -0.0000 ± 0.0002 MeV per primary
- Fix 3, ions: scored +0.0199 ± 0.0060, removed -0.0199 ± 0.0060, escaped +0.0000 ± 0.0002 MeV per primary
- All three: scored +0.0111 ± 0.0057, removed -0.0114 ± 0.0058, escaped +0.0004 ± 0.0002 MeV per primary

### Interactions per primary

**Primary proton**

| Kind | Base | Fix 2, bottom | Fix 3, ions | All three |
|---|---|---|---|---|
| elastic on hydrogen | 0.04071 ± 0.00004 | 0.04078 ± 0.00003 | 0.04075 ± 0.00003 | 0.04065 ± 0.00004 |
| elastic on a heavier nucleus | 0.25089 ± 0.00009 | 0.25624 ± 0.00009 | 0.25092 ± 0.00010 | 0.25639 ± 0.00008 |
| inelastic | 0.15814 ± 0.00006 | 0.15814 ± 0.00006 | 0.15803 ± 0.00006 | 0.15825 ± 0.00006 |
| selected, none happened | 0.00022 ± 0.00000 | 0.00021 ± 0.00000 | 0.00022 ± 0.00000 | 0.00021 ± 0.00000 |

**Secondary proton**

| Kind | Base | Fix 2, bottom | Fix 3, ions | All three |
|---|---|---|---|---|
| elastic on hydrogen | 0.00136 ± 0.00001 | 0.00137 ± 0.00001 | 0.00135 ± 0.00001 | 0.00135 ± 0.00001 |
| elastic on a heavier nucleus | 0.01531 ± 0.00002 | 0.01612 ± 0.00003 | 0.01522 ± 0.00003 | 0.01602 ± 0.00002 |
| inelastic | 0.00331 ± 0.00001 | 0.00332 ± 0.00001 | 0.00331 ± 0.00001 | 0.00332 ± 0.00001 |
| selected, none happened | 0.00003 ± 0.00000 | 0.00003 ± 0.00000 | 0.00003 ± 0.00000 | 0.00003 ± 0.00000 |

**Deuteron**

| Kind | Base | Fix 2, bottom | Fix 3, ions | All three |
|---|---|---|---|---|
| elastic on hydrogen | 0.00071 ± 0.00001 | 0.00072 ± 0.00000 | 0.00000 ± 0.00000 | 0.00000 ± 0.00000 |
| elastic on a heavier nucleus | 0.00750 ± 0.00002 | 0.00783 ± 0.00002 | 0.00000 ± 0.00000 | 0.00000 ± 0.00000 |
| inelastic | 0.00183 ± 0.00001 | 0.00185 ± 0.00001 | 0.00000 ± 0.00000 | 0.00000 ± 0.00000 |
| selected, none happened | 0.00001 ± 0.00000 | 0.00001 ± 0.00000 | 0.00000 ± 0.00000 | 0.00000 ± 0.00000 |

**Alpha**

| Kind | Base | Fix 2, bottom | Fix 3, ions | All three |
|---|---|---|---|---|
| elastic on hydrogen | 0.00001 ± 0.00000 | 0.00001 ± 0.00000 | 0.00000 ± 0.00000 | 0.00000 ± 0.00000 |
| elastic on a heavier nucleus | 0.00018 ± 0.00000 | 0.00020 ± 0.00000 | 0.00000 ± 0.00000 | 0.00000 ± 0.00000 |
| inelastic | 0.00001 ± 0.00000 | 0.00002 ± 0.00000 | 0.00000 ± 0.00000 | 0.00000 ± 0.00000 |
| selected, none happened | 0.00000 ± 0.00000 | 0.00000 ± 0.00000 | 0.00000 ± 0.00000 | 0.00000 ± 0.00000 |

Primary proton, difference from the base (same seeds):

- Fix 2, bottom: elastic on hydrogen +0.00007 ± 0.00005; elastic on a heavier nucleus +0.00535 ± 0.00013; inelastic -0.00001 ± 0.00008
- Fix 3, ions: elastic on hydrogen +0.00004 ± 0.00005; elastic on a heavier nucleus +0.00003 ± 0.00012; inelastic -0.00011 ± 0.00009
- All three: elastic on hydrogen -0.00006 ± 0.00006; elastic on a heavier nucleus +0.00550 ± 0.00012; inelastic +0.00010 ± 0.00009

## Water, 250 MeV

Base R80 380.4327 ± 0.0026 mm. Relative standard error of one base quantity: depth dose, whole 0.0056%, depth dose, first 10 mm 0.0139%, depth dose, 10 mm at half range 0.0224%, depth dose, peak height 0.0133%, ring 20 to 50 mm, entry to r80 0.0404%.

### Dose

Difference from the base, in percent of the base (R80 in mm).

| Fix | Quantity | Difference | Standard error | Reading | Reaches "matters for dose" |
|---|---|---|---|---|---|
| Fix 1, top | Depth dose, whole | -0.1036% | 0.0074% | seen | cannot say (limit 0.1%) |
| Fix 1, top | Depth dose, first 10 mm | +2.5322% | 0.0177% | seen | yes (limit 0.1%) |
| Fix 1, top | Depth dose, 10 mm at half range | -0.2112% | 0.0280% | seen | yes (limit 0.1%) |
| Fix 1, top | Depth dose, peak height | -0.3223% | 0.0257% | seen | yes (limit 0.1%) |
| Fix 1, top | Ring 20 to 50 mm, entry to R80 | +0.6989% | 0.0530% | seen | no (limit 1.0%) |
| Fix 1, top | R80 | -0.0035 mm | 0.0036 mm | not seen, smaller than 0.011 mm | no (limit 0.02 mm) |
| Fix 2, bottom | Depth dose, whole | +0.0064% | 0.0075% | not seen, smaller than 0.021% | no (limit 0.1%) |
| Fix 2, bottom | Depth dose, first 10 mm | -0.0113% | 0.0227% | not seen, smaller than 0.057% | no (limit 0.1%) |
| Fix 2, bottom | Depth dose, 10 mm at half range | +0.0294% | 0.0346% | not seen, smaller than 0.099% | no (limit 0.1%) |
| Fix 2, bottom | Depth dose, peak height | +0.0272% | 0.0232% | not seen, smaller than 0.074% | no (limit 0.1%) |
| Fix 2, bottom | Ring 20 to 50 mm, entry to R80 | -0.0749% | 0.0571% | not seen, smaller than 0.19% | no (limit 1.0%) |
| Fix 2, bottom | R80 | +0.0002 mm | 0.0032 mm | not seen, smaller than 0.0067 mm | no (limit 0.02 mm) |
| Fix 3, ions | Depth dose, whole | +0.0579% | 0.0079% | seen | no (limit 0.1%) |
| Fix 3, ions | Depth dose, first 10 mm | -0.0183% | 0.0176% | not seen, smaller than 0.054% | no (limit 0.1%) |
| Fix 3, ions | Depth dose, 10 mm at half range | +0.2250% | 0.0251% | seen | yes (limit 0.1%) |
| Fix 3, ions | Depth dose, peak height | +0.0304% | 0.0210% | not seen, smaller than 0.072% | no (limit 0.1%) |
| Fix 3, ions | Ring 20 to 50 mm, entry to R80 | +0.3332% | 0.0591% | seen | no (limit 1.0%) |
| Fix 3, ions | R80 | -0.0035 mm | 0.0048 mm | not seen, smaller than 0.013 mm | no (limit 0.02 mm) |
| All three | Depth dose, whole | -0.0628% | 0.0060% | seen | no (limit 0.1%) |
| All three | Depth dose, first 10 mm | +2.5293% | 0.0208% | seen | yes (limit 0.1%) |
| All three | Depth dose, 10 mm at half range | +0.0196% | 0.0287% | not seen, smaller than 0.077% | no (limit 0.1%) |
| All three | Depth dose, peak height | -0.3446% | 0.0238% | seen | yes (limit 0.1%) |
| All three | Ring 20 to 50 mm, entry to R80 | +0.9899% | 0.0494% | seen | cannot say (limit 1.0%) |
| All three | R80 | +0.0026 mm | 0.0041 mm | not seen, smaller than 0.011 mm | no (limit 0.02 mm) |

### Depth dose in 10 mm bands (descriptive, not in the plan)

Difference from the base in percent of the base's dose in the band ± standard error. Bands up to the base R80.

| Depth, mm | Fix 1, top | Fix 2, bottom | Fix 3, ions | All three |
|---|---|---|---|---|
| 0-10 | +2.532 ± 0.018 | -0.011 ± 0.023 | -0.018 ± 0.018 | +2.529 ± 0.021 |
| 10-20 | +0.483 ± 0.033 | -0.028 ± 0.031 | -0.034 ± 0.028 | +0.454 ± 0.033 |
| 20-30 | +0.309 ± 0.030 | -0.007 ± 0.032 | -0.044 ± 0.032 | +0.276 ± 0.028 |
| 30-40 | +0.179 ± 0.028 | -0.008 ± 0.025 | -0.037 ± 0.030 | +0.181 ± 0.032 |
| 40-50 | +0.179 ± 0.035 | +0.016 ± 0.037 | -0.007 ± 0.032 | +0.138 ± 0.031 |
| 50-60 | +0.091 ± 0.039 | -0.006 ± 0.032 | -0.040 ± 0.025 | +0.083 ± 0.031 |
| 60-70 | -0.002 ± 0.026 | -0.041 ± 0.036 | -0.079 ± 0.032 | +0.007 ± 0.030 |
| 70-80 | +0.064 ± 0.030 | -0.008 ± 0.029 | -0.042 ± 0.035 | -0.013 ± 0.032 |
| 80-90 | +0.023 ± 0.034 | -0.032 ± 0.027 | -0.055 ± 0.028 | -0.031 ± 0.035 |
| 90-100 | +0.010 ± 0.028 | -0.038 ± 0.026 | -0.038 ± 0.028 | -0.064 ± 0.029 |
| 100-110 | +0.016 ± 0.022 | +0.006 ± 0.032 | +0.011 ± 0.031 | -0.051 ± 0.031 |
| 110-120 | -0.044 ± 0.019 | +0.017 ± 0.022 | +0.008 ± 0.023 | -0.015 ± 0.030 |
| 120-130 | -0.076 ± 0.028 | +0.031 ± 0.024 | +0.052 ± 0.029 | -0.085 ± 0.027 |
| 130-140 | -0.117 ± 0.024 | +0.002 ± 0.025 | -0.013 ± 0.022 | -0.112 ± 0.028 |
| 140-150 | -0.158 ± 0.032 | +0.008 ± 0.031 | +0.061 ± 0.035 | -0.095 ± 0.036 |
| 150-160 | -0.141 ± 0.023 | +0.011 ± 0.028 | +0.091 ± 0.032 | -0.066 ± 0.033 |
| 160-170 | -0.178 ± 0.028 | +0.010 ± 0.031 | +0.090 ± 0.028 | -0.045 ± 0.029 |
| 170-180 | -0.185 ± 0.028 | -0.005 ± 0.033 | +0.161 ± 0.024 | -0.007 ± 0.028 |
| 180-190 | -0.201 ± 0.033 | +0.007 ± 0.034 | +0.171 ± 0.028 | +0.006 ± 0.030 |
| 190-200 | -0.213 ± 0.023 | +0.051 ± 0.029 | +0.251 ± 0.028 | -0.003 ± 0.028 |
| 200-210 | -0.208 ± 0.028 | +0.039 ± 0.031 | +0.199 ± 0.033 | -0.033 ± 0.028 |
| 210-220 | -0.205 ± 0.024 | +0.017 ± 0.033 | +0.235 ± 0.031 | -0.084 ± 0.026 |
| 220-230 | -0.232 ± 0.028 | +0.016 ± 0.029 | +0.182 ± 0.030 | -0.132 ± 0.030 |
| 230-240 | -0.265 ± 0.032 | -0.018 ± 0.031 | +0.165 ± 0.028 | -0.174 ± 0.025 |
| 240-250 | -0.281 ± 0.026 | -0.011 ± 0.028 | +0.116 ± 0.024 | -0.176 ± 0.025 |
| 250-260 | -0.210 ± 0.025 | +0.027 ± 0.028 | +0.167 ± 0.025 | -0.118 ± 0.023 |
| 260-270 | -0.204 ± 0.022 | +0.038 ± 0.030 | +0.127 ± 0.025 | -0.140 ± 0.023 |
| 270-280 | -0.238 ± 0.021 | +0.001 ± 0.024 | +0.107 ± 0.029 | -0.183 ± 0.027 |
| 280-290 | -0.267 ± 0.028 | -0.003 ± 0.032 | +0.110 ± 0.026 | -0.189 ± 0.026 |
| 290-300 | -0.243 ± 0.020 | +0.002 ± 0.028 | +0.063 ± 0.023 | -0.206 ± 0.025 |
| 300-310 | -0.245 ± 0.021 | +0.015 ± 0.026 | +0.052 ± 0.021 | -0.221 ± 0.027 |
| 310-320 | -0.284 ± 0.023 | -0.047 ± 0.028 | +0.016 ± 0.024 | -0.267 ± 0.026 |
| 320-330 | -0.261 ± 0.026 | +0.001 ± 0.029 | +0.040 ± 0.025 | -0.248 ± 0.025 |
| 330-340 | -0.257 ± 0.024 | +0.012 ± 0.025 | +0.035 ± 0.023 | -0.242 ± 0.023 |
| 340-350 | -0.258 ± 0.019 | +0.013 ± 0.020 | +0.034 ± 0.019 | -0.251 ± 0.022 |
| 350-360 | -0.288 ± 0.017 | +0.000 ± 0.019 | +0.007 ± 0.020 | -0.276 ± 0.021 |
| 360-370 | -0.264 ± 0.015 | +0.038 ± 0.022 | +0.030 ± 0.018 | -0.249 ± 0.019 |
| 370-380 | -0.295 ± 0.016 | +0.032 ± 0.021 | +0.026 ± 0.019 | -0.279 ± 0.018 |
| 380-390 | -0.325 ± 0.043 | +0.016 ± 0.043 | +0.056 ± 0.048 | -0.264 ± 0.047 |

### Depth dose in 1 mm slices, first 15 mm (descriptive, not in the plan)

Difference from the base in percent of the base's dose in the slice ± standard error.

| Depth, mm | Fix 1, top | Fix 2, bottom | Fix 3, ions | All three |
|---|---|---|---|---|
| 0-1 | +5.59 ± 0.03 | -0.02 ± 0.02 | -0.00 ± 0.01 | +5.68 ± 0.03 |
| 1-2 | +6.94 ± 0.05 | -0.00 ± 0.01 | +0.01 ± 0.01 | +6.92 ± 0.04 |
| 2-3 | +5.66 ± 0.05 | -0.01 ± 0.04 | -0.01 ± 0.03 | +5.64 ± 0.03 |
| 3-4 | +2.11 ± 0.04 | -0.11 ± 0.06 | -0.15 ± 0.04 | +2.15 ± 0.05 |
| 4-5 | +1.42 ± 0.05 | -0.05 ± 0.05 | -0.07 ± 0.06 | +1.46 ± 0.06 |
| 5-6 | +1.16 ± 0.04 | +0.07 ± 0.06 | +0.02 ± 0.05 | +1.15 ± 0.06 |
| 6-7 | +0.96 ± 0.05 | +0.01 ± 0.07 | -0.01 ± 0.06 | +0.90 ± 0.06 |
| 7-8 | +0.87 ± 0.04 | +0.08 ± 0.06 | +0.10 ± 0.04 | +0.88 ± 0.06 |
| 8-9 | +0.76 ± 0.07 | -0.01 ± 0.05 | -0.02 ± 0.06 | +0.74 ± 0.06 |
| 9-10 | +0.68 ± 0.07 | -0.08 ± 0.06 | -0.06 ± 0.05 | +0.62 ± 0.05 |
| 10-11 | +0.65 ± 0.06 | +0.02 ± 0.05 | -0.03 ± 0.04 | +0.66 ± 0.05 |
| 11-12 | +0.62 ± 0.05 | -0.03 ± 0.05 | -0.04 ± 0.05 | +0.51 ± 0.05 |
| 12-13 | +0.53 ± 0.05 | -0.05 ± 0.06 | +0.04 ± 0.05 | +0.54 ± 0.06 |
| 13-14 | +0.45 ± 0.04 | -0.02 ± 0.06 | +0.05 ± 0.04 | +0.47 ± 0.05 |
| 14-15 | +0.46 ± 0.05 | -0.02 ± 0.06 | -0.04 ± 0.06 | +0.50 ± 0.05 |

### Energy balance, MeV per primary

| | Base | Fix 1, top | Fix 2, bottom | Fix 3, ions | All three |
|---|---|---|---|---|---|
| Beam | 249.9996 ± 0.0000 | 249.9996 ± 0.0000 | 249.9996 ± 0.0000 | 249.9996 ± 0.0000 | 249.9996 ± 0.0000 |
| Scored | 228.4874 ± 0.0127 | 228.2506 ± 0.0147 | 228.5020 ± 0.0125 | 228.6198 ± 0.0126 | 228.3438 ± 0.0084 |
| Carried out of the grid | 1.8814 ± 0.0029 | 1.9518 ± 0.0043 | 1.8771 ± 0.0028 | 1.8796 ± 0.0039 | 1.9469 ± 0.0028 |
| Removed unscored at inelastic interactions | 19.6308 ± 0.0131 | 19.7971 ± 0.0151 | 19.6204 ± 0.0131 | 19.5002 ± 0.0135 | 19.7089 ± 0.0088 |
| of which by primary protons | 18.7933 ± 0.0131 | 18.9538 ± 0.0151 | 18.7876 ± 0.0125 | 18.7732 ± 0.0136 | 18.9608 ± 0.0090 |
| of which by secondary protons | 0.7381 ± 0.0025 | 0.7433 ± 0.0024 | 0.7333 ± 0.0027 | 0.7270 ± 0.0024 | 0.7481 ± 0.0024 |
| of which by deuterons | 0.0986 ± 0.0004 | 0.0993 ± 0.0003 | 0.0987 ± 0.0004 | 0.0000 ± 0.0000 | 0.0000 ± 0.0000 |
| of which by alphas | 0.0007 ± 0.0000 | 0.0008 ± 0.0000 | 0.0009 ± 0.0000 | 0.0000 ± 0.0000 | 0.0000 ± 0.0000 |
| Beam minus the three, largest of the runs | 2.0e-07 | 3.5e-07 | 2.7e-07 | 2.7e-07 | 2.5e-07 |

Scored and removed, difference from the base:

- Fix 1, top: scored -0.2368 ± 0.0169, removed +0.1663 ± 0.0176, escaped +0.0705 ± 0.0050 MeV per primary
- Fix 2, bottom: scored +0.0147 ± 0.0172, removed -0.0104 ± 0.0186, escaped -0.0042 ± 0.0042 MeV per primary
- Fix 3, ions: scored +0.1324 ± 0.0180, removed -0.1307 ± 0.0190, escaped -0.0017 ± 0.0055 MeV per primary
- All three: scored -0.1436 ± 0.0137, removed +0.0781 ± 0.0146, escaped +0.0655 ± 0.0046 MeV per primary

### Interactions per primary

**Primary proton**

| Kind | Base | Fix 1, top | Fix 2, bottom | Fix 3, ions | All three |
|---|---|---|---|---|---|
| elastic on hydrogen | 0.06320 ± 0.00005 | 0.06343 ± 0.00005 | 0.06311 ± 0.00004 | 0.06317 ± 0.00005 | 0.06341 ± 0.00004 |
| elastic on a heavier nucleus | 0.25391 ± 0.00011 | 0.25386 ± 0.00009 | 0.25809 ± 0.00008 | 0.25397 ± 0.00010 | 0.25800 ± 0.00009 |
| inelastic | 0.31777 ± 0.00007 | 0.31931 ± 0.00011 | 0.31779 ± 0.00009 | 0.31755 ± 0.00008 | 0.31929 ± 0.00008 |
| selected, none happened | 0.00017 ± 0.00000 | 0.00017 ± 0.00000 | 0.00017 ± 0.00000 | 0.00018 ± 0.00000 | 0.00017 ± 0.00000 |

**Secondary proton**

| Kind | Base | Fix 1, top | Fix 2, bottom | Fix 3, ions | All three |
|---|---|---|---|---|---|
| elastic on hydrogen | 0.00405 ± 0.00001 | 0.00411 ± 0.00001 | 0.00408 ± 0.00001 | 0.00404 ± 0.00001 | 0.00406 ± 0.00001 |
| elastic on a heavier nucleus | 0.03596 ± 0.00003 | 0.03612 ± 0.00004 | 0.03759 ± 0.00003 | 0.03538 ± 0.00003 | 0.03710 ± 0.00004 |
| inelastic | 0.01290 ± 0.00002 | 0.01302 ± 0.00002 | 0.01292 ± 0.00002 | 0.01273 ± 0.00002 | 0.01292 ± 0.00002 |
| selected, none happened | 0.00006 ± 0.00000 | 0.00006 ± 0.00000 | 0.00006 ± 0.00000 | 0.00006 ± 0.00000 | 0.00006 ± 0.00000 |

**Deuteron**

| Kind | Base | Fix 1, top | Fix 2, bottom | Fix 3, ions | All three |
|---|---|---|---|---|---|
| elastic on hydrogen | 0.00197 ± 0.00001 | 0.00199 ± 0.00001 | 0.00196 ± 0.00001 | 0.00000 ± 0.00000 | 0.00000 ± 0.00000 |
| elastic on a heavier nucleus | 0.01612 ± 0.00003 | 0.01621 ± 0.00002 | 0.01686 ± 0.00003 | 0.00000 ± 0.00000 | 0.00000 ± 0.00000 |
| inelastic | 0.00675 ± 0.00002 | 0.00680 ± 0.00002 | 0.00678 ± 0.00002 | 0.00000 ± 0.00000 | 0.00000 ± 0.00000 |
| selected, none happened | 0.00003 ± 0.00000 | 0.00003 ± 0.00000 | 0.00003 ± 0.00000 | 0.00000 ± 0.00000 | 0.00000 ± 0.00000 |

**Alpha**

| Kind | Base | Fix 1, top | Fix 2, bottom | Fix 3, ions | All three |
|---|---|---|---|---|---|
| elastic on hydrogen | 0.00003 ± 0.00000 | 0.00003 ± 0.00000 | 0.00003 ± 0.00000 | 0.00000 ± 0.00000 | 0.00000 ± 0.00000 |
| elastic on a heavier nucleus | 0.00054 ± 0.00000 | 0.00053 ± 0.00000 | 0.00059 ± 0.00001 | 0.00000 ± 0.00000 | 0.00000 ± 0.00000 |
| inelastic | 0.00005 ± 0.00000 | 0.00006 ± 0.00000 | 0.00006 ± 0.00000 | 0.00000 ± 0.00000 | 0.00000 ± 0.00000 |
| selected, none happened | 0.00000 ± 0.00000 | 0.00000 ± 0.00000 | 0.00000 ± 0.00000 | 0.00000 ± 0.00000 | 0.00000 ± 0.00000 |

Primary proton, difference from the base (same seeds):

- Fix 1, top: elastic on hydrogen +0.00023 ± 0.00006; elastic on a heavier nucleus -0.00004 ± 0.00014; inelastic +0.00153 ± 0.00010
- Fix 2, bottom: elastic on hydrogen -0.00009 ± 0.00007; elastic on a heavier nucleus +0.00418 ± 0.00010; inelastic +0.00001 ± 0.00011
- Fix 3, ions: elastic on hydrogen -0.00003 ± 0.00009; elastic on a heavier nucleus +0.00006 ± 0.00013; inelastic -0.00022 ± 0.00011
- All three: elastic on hydrogen +0.00020 ± 0.00006; elastic on a heavier nucleus +0.00409 ± 0.00015; inelastic +0.00151 ± 0.00010

## Controls

All passed.
