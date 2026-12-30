# Six stopping power tables that left out the fast electrons (issue #176)

**Result.** In MCsquare, the stopping powers of Ti-6Al-4V, ABS_Resin, Tough_water, tantalum, Brass and Boron_Carbide were
right up to about 40 MeV and 8 to 11% too low at 200 MeV. A beam went too deep behind them: by 5.6 mm behind 20 mm of
Ti-6Al-4V and by 9.8 mm behind 20 mm of brass, at 200 MeV. With the new tables the range agrees with TOPAS to 0.21 mm
for all six.

MCsquare is the work of Kevin Souris and colleagues at UCLouvain. These six materials were added later than the others
(OpenTPS commit 14eedbc1 of June 2023 added four of them, with titanium).

## The cause

A proton passes some of its energy to electrons fast enough to travel on their own. MCsquare draws the hard ones itself
and takes their energy out of the table's stopping power, so the table must hold the **total**. These six files held
Geant4's **restricted** stopping power, without the electrons above 100 keV. Their energy was subtracted twice.

The evidence is Geant4 11.3.2 itself, asked for both quantities (`geant4_stopping.cc`). The old file divided by Geant4's:

| Material | Total, 40 MeV | 100 | 200 | 300 | Restricted at 100 keV, 40 MeV | 100 | 200 | 300 |
|---|---|---|---|---|---|---|---|---|
| Ti-6Al-4V | 0.998 | 0.944 | 0.909 | 0.891 | 0.998 | 0.999 | 0.999 | 0.999 |
| ABS_Resin | 0.998 | 0.954 | 0.923 | 0.907 | 0.998 | 0.999 | 1.000 | 1.000 |
| Tough_water | 0.998 | 0.953 | 0.922 | 0.907 | 0.998 | 0.999 | 0.999 | 0.999 |
| tantalum | 1.000 | 0.933 | 0.892 | 0.872 | 1.000 | 1.000 | 1.000 | 1.001 |
| Brass (Geant4's G4_BRASS) | 1.001 | 0.941 | 0.904 | 0.886 | 1.001 | 0.999 | 1.000 | 1.000 |
| Boron_Carbide (G4_BORON_CARBIDE) | 0.997 | 0.952 | 0.920 | 0.904 | 0.997 | 0.999 | 0.999 | 1.000 |
| *Controls:* water | 1.001 | 1.001 | 1.001 | 1.001 | | | | |
| copper | 1.001 | 0.999 | 1.000 | 1.000 | | | | |
| titanium | 1.000 | 1.000 | 1.000 | 1.000 | | | | |

Knock-on electrons reach 100 keV only above about 45 MeV, which is why the old tables were right below that.

## The fix

`write_tables.py` replaces the six `G4_Stop_Pow.dat` files with Geant4's total, 0.5 to 400 MeV. The compositions are those
of each `Material_Properties.dat`, with titanium as titanium (the file uses iron's label, issue #170). Brass and boron
carbide are Geant4's own compounds, because the old tables match those. `Material_Properties.dat` gives brass as copper
and lead, for its nuclear data; its electron density is that of G4_BRASS, which contains zinc.

Phosphorus: its stopping power was right, but its electron density was 17% too low (5.3312e23, now 6.4161e23 per cm3,
from Z = 15, A = 30.9738 and 2.2 g/cm3). Mixtures have their own electron density, so this matters only where phosphorus
is used on its own.

## Range behind a slab, against TOPAS

200 MeV, one pencil, the slab and then 260 mm of water; R80 from the slab's back face. Engine 2e5 protons, TOPAS 4.3.0
(option 4 electromagnetic physics, QGSP_BIC_HP) 1e5. Two more TOPAS seeds, for water and ABS, moved R80 by at most 0.03 mm.

| Slab | TOPAS R80, mm | Old table minus TOPAS, mm | New table minus TOPAS, mm |
|---|---|---|---|
| 20 mm water (control) | 240.83 | -0.48 | -0.48 |
| 20 mm Ti-6Al-4V | 196.54 | +5.41 | -0.19 |
| 20 mm ABS_Resin | 240.74 | +1.28 | -0.17 |
| 20 mm Tough_water | 240.30 | +1.36 | -0.21 |
| 10 mm tantalum | 171.97 | +8.98 | +0.06 |
| 20 mm Brass | 148.89 | +9.67 | -0.17 |
| 20 mm Boron_Carbide | 218.18 | +3.09 | -0.17 |

## What this does not show

- **TOPAS is not an independent source for the values:** it is built on the Geant4 that made the new tables. The range
  check shows that the engine uses the tables correctly, not that Geant4 is right.
- **The control is the worst case.** In water alone the engine stops 0.48 mm (0.2%) short of TOPAS, 0.3 mm more than
  behind five of the six slabs. It is not noise, and the change here cannot affect it. For the three light slabs the engine
  follows its tables to 0.06 mm, and TOPAS comes out about 0.3 mm shorter than Geant4's stopping powers say (cyril-9137f1ee).
  So part of the 0.2 mm agreement is two differences cancelling. Open: #182.
- One energy, range only. Scatter beside the slab was not looked at.
- **Titanium's nuclear data in Ti-6Al-4V are still iron's** (#170).
- `validation/topas_metals` and `validation/copper_elastic` used the old brass table. Their TOPAS brass was copper and lead without
  zinc, which stops less than the brass here, so their 7.5 mm and this 9.7 mm are not the same comparison.
- `PSTAR_Stop_Pow.dat`, which no build of ours reads, is also wrong for three of these materials: tantalum's is a copy of the
  old table, and those of Brass and Boron_Carbide are about twice too high. Not changed here (#180).

## To repeat

    build_and_run.sh <Geant4 folder> <data folder> <new folder> 100
    write_tables.py <new folder>/total.csv Materials
    range_check.py topas OUT 100000;  run_topas_cases.sh OUT/topas <TOPAS folder>
    range_check.py engine OUT 200000 ./MCsquare_arm64 after Materials
    range_check.py report OUT before after

CI runs `tests/test_stopping_tables.py`. At every row from 10 to 250 MeV a mixture must be the sum of its elements, to 2.5%, and
an element, water or boron carbide must follow the Bethe formula with its published mean excitation energy. The electron
density must follow from the composition. On the old files it reports these six tables and phosphorus, and nothing else.
The test also gives itself 18 wrong tables, which it must reject. Its limit: an error of the same factor at every energy is seen
from about 1 to 4%, depending on the material; for water, below 0.982 and above 1.009. With each material given each other's
table (6162 swaps), none that it accepts changes the range at 150 MeV by more than 3%.

Geant4: S. Agostinelli et al., Nucl. Instrum. Methods A 506 (2003) 250. TOPAS: J. Perl et al., Med. Phys. 39 (2012) 6818.
