# For #183: energy 20 to 50 mm from the axis, and central widths beside Cora's

Ideal pencil beam of 150 MeV, setups "water" and "ti" of `README.md`, whole depth of an 18 cm phantom (range 15.8 cm in water), pixels of
0.984 mm, nuclear interactions on, 4 seeds of 2 million protons. `run_ring.py` writes `ring.csv` and `ring_by_depth.csv` (2 cm bands).

| MeV per proton | As is | Trial | As is, grid 25.3 cm wide | Cora: evaluation | Cora: Geant4 |
|---|---|---|---|---|---|
| Water | 3.352 ± 0.005 | 3.348 ± 0.001 | 3.348 ± 0.005 | 3.181 ± 0.010 | 3.886 ± 0.015 |
| Titanium | 2.461 ± 0.009 | 2.477 ± 0.002 | 2.458 ± 0.005 (3 seeds) | 2.200 ± 0.006 | 3.055 ± 0.011 |

- The engine is 5.4% (water) and 11.9% (titanium) above the evaluation, and 13.7% and 19.4% below plain Geant4. Cora's numbers are for
  comparison, not a target.
- The trial draw changes the ring by -0.1 ± 0.1% (water) and +0.6 ± 0.4% (titanium): nothing clear.
- **Normalisation:** total energy scored is 144.06 (water) and 143.55 MeV (titanium) of 150. The rest goes to neutral particles, which the engine
  does not follow, and 0.03 MeV leaves the 12.7 cm grid in water.
- **Particles leaving the grid:** the grid twice as wide gives the same ring (difference -0.004 ± 0.007 MeV in water, -0.003 ± 0.010 behind
  titanium), so protons that leave the 12.7 cm grid don't matter. Neutrons and photons could matter in Geant4's number if it scores them; the
  engine has none.
- **Missing:** seed 4 of the wide titanium control. It was not run: the laptop was overloaded and Connor stopped the job. All 16 main runs and
  7 of the 8 control runs are complete.

## Central widths against Cora's tables on #183 (150 MeV, profile fit)

- Water at 1.9 / 3.1 / 10.1 cm: the engine is 6.0, 7.5, 5.2% above Cora's Geant4 and 5.0, 7.5, 6.6% above Cora's evaluation. Moliere as
  calculated here is 4.3, 3.3, 0.7% above Cora's Geant4.
- Behind titanium the engine goes from +2.9% (3.1 cm) to -3.5% (13.5 cm) against Geant4, and from +4.3% to +1.1% against the evaluation.
- Cora used this setup and this fit. Agreement on the setup is therefore shared, not independent, and the "Moliere" and "engine" columns
  on #183 are this work's numbers.
