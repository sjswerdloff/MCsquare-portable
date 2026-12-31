# For #183: energy 20 to 50 mm from the axis, and central widths beside Cora's

Ideal pencil beam of 150 MeV, setups "water" and "ti" of `README.md`, whole depth of an 18 cm phantom (range 15.8 cm in water), pixels of
0.984 mm, nuclear interactions on, 4 seeds of 2 million protons. `run_ring.py` writes `ring.csv` and `ring_by_depth.csv` (2 cm bands).

| MeV per proton | As is | Trial | As is, grid 25.3 cm wide | Cora: evaluation | Cora: Geant4 |
|---|---|---|---|---|---|
| Water | 3.352 ± 0.005 | 3.348 ± 0.001 | 3.348 ± 0.005 | 3.181 ± 0.010 | 3.886 ± 0.015 |
| Titanium | 2.461 ± 0.009 | 2.477 ± 0.002 | 2.458 ± 0.005 (3 seeds) | 2.200 ± 0.006 | 3.055 ± 0.011 |

- The engine is 5.4% (water) and 11.9% (titanium) above the evaluation, and 13.7% and 19.4% below plain Geant4. Cora's numbers are for
  comparison, not a target.
- **These totals are sums of opposite differences** (Cora's comparison by depth, on #183): against both of Cora's runs the engine is 18 to 38%
  low in the first 4 cm, and against the evaluation it is 7 to 13% high beyond 10 cm in water. So the +5% in water is not agreement to 5%.
- The trial draw changes the ring by -0.1 ± 0.1% (water) and +0.6 ± 0.4% (titanium): nothing clear.
- **Normalisation:** total energy scored is 144.06 (water) and 143.55 MeV (titanium) of 150. The rest goes to neutral particles, which the engine
  does not follow, and 0.03 MeV leaves the 12.7 cm grid in water.
- **Neutral particles do not explain the difference from Geant4:** Cora's Geant4 numbers already leave out neutrons, photons and everything
  they make.
- **Particles leaving the grid:** the grid twice as wide gives the same ring (difference -0.004 ± 0.007 MeV in water, -0.003 ± 0.010 behind
  titanium), so protons that leave the 12.7 cm grid don't matter.
- **Missing:** seed 4 of the wide titanium control. It was not run. All 16 main runs and 7 of the 8 control runs are complete.

## Central widths against Cora's tables on #183 (150 MeV, profile fit)

- Water at 1.9 / 3.1 / 10.1 cm, with Cora's unrounded widths (Geant4 0.1003, 0.2182, 1.4978 mm; evaluation 0.1005, 0.2183, 1.4781 mm): the
  engine is 5.7, 7.4, 5.2% above Geant4 and 5.4, 7.3, 6.6% above the evaluation.
- Moliere theory as calculated here (0.1069, 0.2305, 1.5445 mm; corrected after the review of PR #252) is 6.6, 5.7, 3.1% above Cora's Geant4 and
  6.4, 5.6, 4.5% above the evaluation. The engine is -0.9, +1.6, +2.1% from Moliere. So in water the three references differ among themselves by
  more than the engine differs from the nearest one.
- **Cora's Geant4 and evaluation widths are probably too narrow near the surface.** Both use the physics list `g4em-standard_opt0` for small
  angles (the evaluation replaces only scatters above 1.25 degrees). It moves a proton straight for the whole step and turns it at the end, the
  same fault as the engine's (#251). So the two are not independent signs that the engine is too wide. Not tested yet; details on #183.
- Behind titanium the engine goes from +2.9% (3.1 cm) to -3.5% (13.5 cm) against Geant4, and from +4.3% to +1.1% against the evaluation
  (from Cora's rounded table).
- Cora used this setup and this fit. Agreement on the setup is therefore shared, not independent, and the "engine" and "Moliere" columns in
  Cora's table are this work's numbers.
