# Plan: elastic scattering on copper above 150 MeV

Issue #165. Base: main `9dfe368dfa64cd42c3ee3ad775f255919708b0ad`. Written and committed before any dose was compared.
The only runs made so far are the demonstration below.

## What is known before the fix

- Copper's elastic table (`Materials/copper/ICRU_Nuclear_elastic.dat`) ends at 150 MeV with 1.738 barn. Every other
  elastic table, and every inelastic and prompt-gamma table, ends at 250 MeV. Brass is the only mixture with copper.
- **Under the address sanitizer** main stops in brass at 200 MeV with a heap overflow at
  `compute_nuclear_interaction.c:188`, in `Compute_Nuclear_interaction`: the mixture branch reads the row after the
  last one to get copper's elastic cross section. That is before `Compute_Elastic_ICRU` (`:286`), which does the same
  for the angles. Water alone runs clean.
- **In the ordinary build on this laptop** the memory after the table read as zero (energy 0, cross section 0). The
  interpolation then gives copper an elastic cross section of (value at 150 MeV) x E / 150, larger than the whole of
  brass's entry in the table, so at 200 and at 240 MeV every one of 200000 selected interactions in brass was elastic
  scattering on copper and none was inelastic (at 140 MeV: 72% elastic, 28% inelastic). The angles came out as the
  150 MeV distribution. What is read there depends on the memory, so another build or machine may differ.
- The table used to decide whether an interaction happens extrapolates copper's elastic cross section in a straight
  line from its last two points. That line reaches zero at 209.5 MeV and is negative above; brass's whole entry is
  negative from about 236 MeV.

## The fix

- One function gives the row of an energy list to interpolate from, always inside the list. Every lookup by energy in
  the nuclear tables uses it.
- Copper between 150 and 250 MeV: the angular distribution of 150 MeV is held (an approximation).
- Cross section, three candidates: hold the 150 MeV value; the present straight line (not below zero, since a cross
  section cannot be negative); or published data if they can be found. If the data do not settle it, the present
  values are kept and the report says so. Table and sampling use the same value either way.

## Measurement

- **Engines:** main; the fix with the present line; the fix with the 150 MeV value held. clang, libomp,
  `-O3 -mcpu=native`, this laptop.
- **Cases,** 200 MeV, one pencil of sigma 3 mm, no energy spread, CT of 160 x 220 x 160 voxels of 1 mm:
  - *slab*: 20 mm of brass (8.4 g/cm3) across the beam, water behind;
  - *edge*: brass over the first 60 mm of depth, more than the range, on one side of the axis only, so half the
    pencil is blocked; water elsewhere;
  - *water*: no brass. Must be byte-identical with and without the fix (1 thread, seed 7; seed 8 as the control).
- **Statistics:** 10 seeds (201 to 210) of 1e6 primaries per engine and case, 4 threads, nuclear on. A difference is
  the mean over seeds of (fixed minus main) for the same seed, with the standard error of those 10 differences.
  Within 2 standard errors is "not seen, smaller than |difference| + 2 standard errors".
- **Quantities,** dose in water only, from `Dose.raw`:
  - slab: depth dose behind the brass (whole, the first 10 mm of water, peak height), R80, and a ring 20 to 50 mm
    from the axis from the back of the brass to R80;
  - edge: dose on the open side (whole, and its peak height and R80), dose in the water behind the brass, and the
    part of the open side 20 to 50 mm from the axis.
- **Reading the choice of cross section.** If the two fixed engines differ by more than 0.5% in a depth-dose quantity,
  2% in the ring or behind the brass, or 0.05 mm in R80, the choice matters for dose and needs data; otherwise it does
  not matter which is kept.

## Tests

In a make target CI runs, each watched to fail on a named assertion without its part of the fix: copper's elastic
cross section above 150 MeV is the stated value and is the same in the table and in the sampling; brass at 200 MeV has
inelastic interactions in the proportion the table gives; the scattering angles at 200 MeV follow the 150 MeV
distribution; the row function stays inside a list at, below and above its ends.
