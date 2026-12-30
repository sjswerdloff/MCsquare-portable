# MCsquare (portable)

Fast Monte Carlo dose calculation for pencil-beam scanning proton therapy. This is a portable fork of
[OpenMCsquare](https://gitlab.com/openmcsquare/MCsquare) (from upstream commit `85bf2911`) that builds with
free compilers on Linux, macOS on Apple Silicon and Windows.

**No Intel software is needed.** Upstream requires the Intel compiler and Intel MKL. Here Cilk Plus is
replaced by OpenMP SIMD, MKL's random number generator by PCG, and the MKL vector helpers by standard C.
The physics models, data tables and beam model are upstream's.

**This is research software. It is not a medical device and is not cleared for clinical use.**

## Status

- **Compared with upstream.** On the same hosts, and with the same fix applied to both (see below),
  this fork and Intel-built upstream agree within margins fixed in advance on range, spot size, the core
  and near halo of a pencil beam at 100, 150 and 200 MeV, and every endpoint of a broad field. Of 52
  endpoints, 46 are equivalent and none is not equivalent. The other six, all in the pencil beam's far halo
  (40 mm or more from the axis) at 100 and 150 MeV, are inconclusive or not established, so equivalence on
  all 52 together is not established.
- **Across platforms.** For one broad field, Windows and macOS are each equivalent to Linux on 13 of 13
  endpoints.
- **Compared with TOPAS/Geant4.** A descriptive comparison (no margins) shows a range offset of 0.42 to
  0.54 mm, most of which depends on the TOPAS step size, and less dose than TOPAS in the far halo at 100
  and 150 MeV. By inference both are common to this fork and upstream.
- **Not compared with physical measurements of dose.**
- **Speed.** Built with gcc, this fork took 2.4 to 2.7 times as long as Intel-built upstream on the two
  Intel hosts used. Built with the Intel compiler it took about as long as upstream.

The methods, results, limitations and the data behind every number are in the draft report,
[`docs/validation_report_draft.md`](docs/validation_report_draft.md). It is a draft and has not been
peer reviewed.

## Platforms

| Platform | Compiler | Status |
|---|---|---|
| Linux x86-64 | GCC with OpenMP | Built and tested in CI on every pull request (Ubuntu 24.04) |
| macOS on Apple Silicon (arm64) | Apple clang + Homebrew `libomp` | Built and tested on the development server's CI; not in the GitHub CI |
| macOS on Apple Silicon (arm64) | Homebrew GCC (`gcc-15`) | Builds and runs the smoke test; not run in CI |
| Windows x86-64 | MinGW-w64 GCC (MSYS2 UCRT64) | Built and smoke-tested on the development server's CI; not in the GitHub CI |

## Build on Linux (x86-64)

```
sudo apt install build-essential    # gcc with OpenMP
make MCsquare_portable
```

Plain `make` builds upstream's Intel targets, so always name a target.

## Build on Apple Silicon

**Xcode is not needed.** The Apple Command Line Tools are, for either compiler: they supply the macOS
SDK headers and the linker, which Homebrew's GCC also uses.

```
xcode-select --install          # Command Line Tools (skip if already installed)
```

**Option 1: Apple clang + libomp** (what CI uses):

```
brew install libomp
make MCsquare_arm64
```

**Option 2: GNU GCC** (uses GCC's own OpenMP runtime, `libgomp`):

```
brew install gcc
gcc-15 src/*.c -fopenmp -lm -O3 -DVERSION='"portable, gcc-15"' -o MCsquare_arm64
```

On macOS, plain `gcc` is Apple clang under another name and does not accept `-fopenmp`, so call the
versioned Homebrew binary (`gcc-15`, or whichever version `brew` installed).

## Build on Windows (x86-64)

Install [MSYS2](https://www.msys2.org), then in its **UCRT64** shell:

```
pacman -S --needed mingw-w64-ucrt-x86_64-gcc mingw-w64-ucrt-x86_64-libgomp make
make MCsquare_win_portable
```

This produces `MCsquare_win_portable.exe`. It uses GCC's OpenMP runtime, `libgomp-1.dll`, which MSYS2
provides only as a DLL. So run it from the UCRT64 shell, add `C:\msys64\ucrt64\bin` to `PATH`, or copy
the DLLs it needs from there next to the `.exe`. Microsoft's compiler (MSVC) is not supported: its C
OpenMP support stops at version 2.0.

## Run

Run the binary directly with a configuration file. Upstream's `MCsquare` launcher script selects the
Intel builds and is not used here. The binary is `MCsquare_portable` on Linux, `MCsquare_arm64` on Apple
Silicon and `MCsquare_win_portable.exe` on Windows:

```
./MCsquare_portable Sample_input_data/config.txt    # Linux
./MCsquare_arm64 Sample_input_data/config.txt       # Apple Silicon
./MCsquare_win_portable.exe Sample_input_data/config.txt     # Windows, MSYS2 UCRT64 shell
.\MCsquare_win_portable.exe Sample_input_data\config.txt     # Windows, PowerShell
```

Materials are read from `./Materials` if present, otherwise from the directory in the environment
variable `MCsquare_Materials_Dir`. A quick check with 1000 primaries (use `./MCsquare_arm64` on Apple
Silicon):

```
mkdir -p smoke_test_output
./MCsquare_portable Sample_input_data/smoke_test_config.txt
```

The configuration file, beam model (`BDL/`), CT calibration (`Scanners/`) and plan formats are
upstream's and are unchanged.

## Tests

The C regression tests run with UndefinedBehaviorSanitizer. They build with gcc on Linux and with clang +
libomp on macOS:

```
make test_transport test_remove_tmp test_material_labels test_angle test_beam_spot test_ion_mass test_energy_grid test_finished_lane \
     test_let_track_end test_let_options test_secondary_protons_off test_fippel test_nuclear_range test_copper_elastic \
     test_prompt_gamma test_mixture_components test_scoring_grid test_grid_faces test_particle_buffers test_nuclear_files_closed
python3 tests/test_no_dose.py ./MCsquare_portable
tests/test_long_output_path.sh ./MCsquare_portable
python3 tests/test_scenario_breathing.py ./MCsquare_portable
python3 tests/test_scenario_setup.py ./MCsquare_portable
python3 tests/test_beamlet_fractions.py ./MCsquare_portable
python3 tests/test_scenario_phases.py ./MCsquare_portable
python3 tests/test_image_files.py ./MCsquare_portable
python3 tests/test_4d_inputs.py ./MCsquare_portable
python3 tests/test_overrides_4d.py ./MCsquare_portable
python3 tests/test_output_files.py ./MCsquare_portable
python3 tests/test_damaged_data.py ./MCsquare_portable
python3 tests/test_stopping_tables.py
python3 tests/test_elastic_tables.py
python3 tests/test_number_of_primaries.py ./MCsquare_portable
python3 tests/test_let_weight.py run ./MCsquare_portable
```

`test_let_weight.py` runs the whole engine on `LET_Weight_MHD_Output`, which writes the denominator of the
dose-averaged LET next to `LET.mhd` (described in `config.txt`). It keeps its working folder and prints where.

The validation and analysis tools under `validation/` have their own tests, run with
[uv](https://docs.astral.sh/uv/):

```
uv run --project validation --frozen --with scipy==1.18.1 python -m pytest validation/tests
```

CI on GitHub (`.github/workflows/ci.yml`) runs all of these on Ubuntu 24.04. The workflows under `.gitea/`
run on the development server, where macOS and Windows are tested before a change comes to GitHub. They also
show how the validation results were made.

## Differences from upstream

Apart from portability, this fork fixes defects found while porting. Each has a regression test.

- **Secondary emission angles** (`make test_angle`). Upstream interpolates the angular table of
  nuclear-inelastic secondaries at an energy in eV between brackets in MeV, so the sampled angles do not
  follow the ICRU data, and the angle index can run one past the end of the table. The measured effect,
  for a 200 MeV, 15 × 15 cm field, is that upstream computes 13 to 18% less dose than the corrected code
  between 5 and 30 mm outside the field edge. Reported upstream as
  [OpenMCsquare work item 42](https://gitlab.com/openmcsquare/MCsquare/-/work_items/42), with the patch
  (`validation/topas/openmcsquare/fix_secondary_angle_energy.patch`). Whether the corrected dose is closer
  to physical dose has not been shown.
- **Nuclear interactions between 249 and 250 MeV** (`make test_nuclear_range`). The ICRU 63 data go to 250 MeV, but
  upstream's table stops one row short and no nuclear interaction happens from 249 MeV up. The data are now used up
  to 250 MeV. Above 250 MeV there are no data and no nuclear interaction, as before; the run now says so when a plan
  asks for more than 250 MeV. See `validation/nuclear_range/REPORT.md`.
- **Nuclear elastic scattering on phosphorus and copper** (`tests/test_elastic_tables.py`). It happened 2 to 5 times too often:
  their cross sections counted from 2.5 degrees, and their angular tables start at 5. Phosphorus is in bone. Behind 30 mm of
  cortical bone at 150 MeV a pencil beam had 0.5% too little dose on its axis, and 5 to 7% too much from 15 mm out, where the
  dose is under 1% of the axis. The new cross sections are the sums of the tables, as for the other elements; they are not
  ICRU 63's numbers. **Behind brass the engine now agrees less well with TOPAS, because the old copper value hid another difference:**
  at 200 MeV, behind 20 mm of copper and lead, the energy 20 to 50 mm from the axis is 27% below TOPAS, where it was within 1%.
  **Most of that is TOPAS's.** Coulomb and nuclear scattering partly cancel, and Geant4 adds them as separate processes. With
  elastic scattering from ENDF/B-VIII.0 in their place, the energy there is about 8.9 MeV per proton (8.2 to 9.9 from the elastic
  scattering alone; the model for nonelastic reactions could move it by about 1 more), against 8.65 from the engine and 11.8 from
  TOPAS. The engine is close partly by luck: it has too many scatters beyond 5 degrees (issue #243) and no single ones below.
  Copper from 150 to 200 MeV is an estimate. See `validation/topas_metals/REPORT.md`.
- **Elastic scattering on copper above 150 MeV** (`make test_copper_elastic`). Copper's elastic table ends at
  150 MeV, and above that upstream reads past its end, for the cross section and for the angles. In brass, which is
  mostly copper, what came out depended on the memory after the table; in our builds the inelastic share of its nuclear
  interactions fell from 30% at 150 MeV to none from 180 MeV up. No table is read outside its rows now. Between 150 and
  250 MeV copper keeps the angular distribution of 150 MeV, and its elastic cross section follows the straight line
  through its last two points down to zero at 223.7 MeV. **Both are approximations, not data.**
  With copper's 150 MeV value held instead, the energy 20 to 50 mm from the axis behind 20 mm of brass at 200 MeV is 9% higher and
  the peak 0.5% lower. `validation/copper_elastic/REPORT.md` has the earlier measurements, made with the old copper values.
- **Stopping power of six materials** (`tests/test_stopping_tables.py`): Ti-6Al-4V, ABS_Resin, Tough_water, tantalum,
  Brass and Boron_Carbide. Their tables left out the energy given to electrons above 100 keV, which the engine takes
  out itself, so it was subtracted twice: right up to about 40 MeV, 8 to 11% too low at 200 MeV, and the beam went too
  deep behind them. The tables are now Geant4's total stopping power. See `validation/stopping_power/REPORT.md`.
  Phosphorus had an electron density 17% too low, which matters only where phosphorus is used on its own.
- **Damaged nuclear data and beam models** (`tests/test_damaged_data.py`). A file that was cut short, or in which a line was
  missing, could give another dose with exit code 0, or make the engine read outside its tables. The engine now refuses it and
  says what is wrong: every table must be complete, and the nuclear data must go up to 250 MeV (the elastic data of copper to
  150 MeV, where the shipped file ends). A beam model needs at least two energies. One with Windows line ends is now read; it
  used to be taken for the old format. A wrong number that is possible can't be noticed.
  **If your beam model is now refused** because it has more rows than it says: the engine used to leave out the last rows, so
  the highest energies. Correct the number above the table. The `BDL_default_DN_RangeShifter.txt` of OpenTPS is such a file:
  it says 26 energies and has 27.
- **Titanium in Ti-6Al-4V** (`make test_mixture_components`). A wrong label gave the alloy's titanium iron's nuclear data, and
  titanium's own were calcium's, unscaled (ICRU 63 has no titanium). The label is corrected and titanium's cross
  sections are worked out from calcium's and iron's. The engine now warns when the label and the name of a mixture's
  component disagree. Prompt gammas from titanium now use calcium's lines, not iron's; neither is right. The effect on
  dose is below 1% at 200 MeV; scatter behind the alloy stays 16% below TOPAS 20 to 50 mm from the axis. See
  `validation/titanium/REPORT.md`.
- **Energy of prompt gammas** (`make test_prompt_gamma`; only with `Score_PromptGammas True`, the dose is not affected).
  A gamma in the first row of its table got its energy from memory before the table, and all others came out half a row
  too low (0.125 to 1 MeV, more at higher proton energies), because upstream reads the rows as the upper edges of their
  energy bins. They are the centres: known gamma lines are in the row nearest to them.
- **A spot correlation of exactly 0** (`make test_beam_spot`), also a spot size or a divergence of exactly 0. Upstream
  divides by zero. Depending on the spot, no proton reached the patient (an empty dose, with exit code 0), or the beam
  had no divergence, without a warning. A correlation outside -1 to 1 is now refused. Other beams are unchanged.
- **Out-of-range emission angle.** An angle index outside the table now aborts with a message instead
  of producing an angle.
- **Path buffers** (`tests/test_long_output_path.sh`). A buffer overflow in beamlet mode, because path
  buffers were too short.
- **Rays that miss the CT** (`make test_transport`). `Transport_to_CT` read uninitialised data.
- **Temporary folders** (`make test_remove_tmp`). They were removed through `system()` with a path from
  the configuration; they are now removed without a shell.
- **Material labels** (`make test_material_labels`). An inner loop in `CT_Transport_SPR` reused the
  outer lane index. That code is not reached in default builds, because `define.h` sets
  `InterfaceCrossing` to `VoxelInterface`.
- **Breathing of robustness scenarios** (`tests/test_scenario_breathing.py`). This is for dynamic delivery. Random scenarios
  varied the breathing period by the amplitude errors, and never used the period errors. `Scenario_selection` `All` and
  `ReducedSet` had no breathing period without the nominal plan, and wrote empty dose maps. A very large period error could
  draw a period below zero, and that scenario lost part of its dose; below a fifth of the nominal period it is drawn again.
- **Beamlets or single beams with fractions** (`tests/test_beamlet_fractions.py`). With random robustness scenarios and a
  plan of more than one fraction, the doses of beamlets (`Beamlet_Mode`) and of single beams (`Export_Beam_dose` with more
  than one field) were summed through invalid pointers: a crash or a wrong dose. The engine now refuses this.
- **Breathing phases of robustness scenarios** (`tests/test_scenario_phases.py`). This is for 4D without accumulation. A
  random scenario is one phase, drawn at random, but beamlets summed all the phases, so the dose was too high by the number
  of phases. `Scenario_selection` `All` and `ReducedSet` draw no phase: a whole plan crashed or used only one. They now
  simulate every phase and write a file for each, as they already did for beamlets.
- **Setup errors of `Scenario_selection All`** (`tests/test_scenario_setup.py`). With a setup error in only one of y and z,
  that direction was never shifted. The scenarios still ran, so a plan looked robust against an error that was not applied.
- **Image files that don't fit their header** (`tests/test_image_files.py`). A CT, phase, motion field or structure file that
  was cut short was accepted, and the dose was calculated on whatever was in the memory for the missing voxels. The engine now
  refuses a file that is too short or too long, or has the wrong number of channels.
- **Full lists of particles** (`make test_particle_buffers`). Nothing stopped the engine from writing past the end of its lists of
  waiting particles. Now it stops with an error. It never came near in our runs: at most 61 places of 1024, and 25 of 150.
  Prompt gammas made in a range shifter or metal aperture were also scored in memory that was never set; now they aren't scored.
- **Positions on the faces of the CT** (`make test_grid_faces`). A particle exactly on the low x face, or so close to a far
  face that the division rounded up, got a voxel of the next row, or was dropped. With a separate scoring grid, a point on a
  far face of the CT could read one value past its end. Each axis is now limited on its own. An image with a value that is
  not a finite number is refused, and a setting with three values may end its line.
- **4D phases and motion fields that don't belong together** (`tests/test_4d_inputs.py`). If a phase of a 4DCT was missing,
  the phases after it were left out without a message. Fewer phases than fields were accepted too, and more phases than
  fields read past the end of the list. Fields on different grids were all used with the grid of the last one, which moved
  the dose wrongly. The engine now refuses all of these. A reference image can be made from more than 20 phases.
- **Structures** (`tests/test_image_files.py`). A structure that couldn't be read was skipped, and its density override with
  it; a sparse one could get an override with random values. The engine now stops if a structure image can't be read, or if
  its grid size differs from that of the CT it overrides or of the dose its DVH is made from. It ignores a structure's voxel
  spacing and origin, as before, but now warns if they differ. `Compute_DVH` without structures gives a warning, not a crash.
- **Image and structure headers** (`tests/test_image_files.py`). Big-endian data (`ElementByteOrderMSB` or
  `BinaryDataByteOrderMSB` `True`) were read as little-endian and simulated: they are now refused. A structure file name of
  50 characters or more was written past the end of its buffer: any name now fits. A sparse structure whose header was cut
  off was skipped as a file of notes, and its DVH was missing: it is now refused, and a text file that is skipped gets a
  warning. A structure without voxels got a DVH of `nan`: it now gets a warning, and a DVH file that says so and has no
  curve. If it has a density override, the run is refused: the override used to do nothing, without a message.
- **Density overrides in 4D** (`tests/test_overrides_4d.py`). A structure's density override was applied only to the image in
  `CT_File`. The phases read from `./4DCT` never got it, and the dose was calculated without it, with exit code 0. Phases
  made from the image in `CT_File` got its density but not its material. The engine now refuses an override in every 4D
  mode. Structures without an override are used as before.
- **Results that can't be written** (`tests/test_output_files.py`). An output file that couldn't be opened crashed the run. One
  that couldn't be written to its end, on a full disk for example, was left short, with no message and exit code 0. Merging
  the files of the beamlets on a full disk never ended, and beamlets that couldn't be merged were deleted. The engine now
  names each file that failed, still writes the others, and ends with exit code 1. In beamlet mode with
  `Beamlet_Parallelization`, the sparse LET is now also merged if it is the only sparse output.
- **Beamlets calculated in parallel, on Ubuntu** (`tests/test_output_files.py`). With `Beamlet_Parallelization`, normal builds lost
  the output folder from the path of each beamlet, so there was no merged result. The path was printed into itself, which C
  leaves undefined.
- **Beamlets in one sparse file** (`tests/test_output_files.py`). In beamlet mode without `Beamlet_Parallelization`, a plan name
  with a space, `=` or `#` left only the last beamlet in the file. The header still gave the number of all spots, and the exit
  code was 0. The name no longer matters. If a beamlet can't be written, no other is added after it.
- **Counts of a DVH** (`make test_dvh`). They stopped at 2^24, 16.8 million voxels in one bin. Smaller structures get the same
  DVH as before. A structure with a dose that is not a number gets a DVH file that says so, without a curve.
- **Recoil protons from hydrogen** (`make test_secondary_protons_off`). They were transported even with
  `Simulate_Secondary_Protons False`. With the switch on, the default, the dose is unchanged.
- **Number of primaries** (`tests/test_number_of_primaries.py`). With several threads the engine could simulate a few groups of
  primaries more than asked: up to 240 instead of 160 in the test. The dose was divided by the number really simulated, so
  it was right. The number is now exact: the one asked for, rounded up to whole groups in each batch.
- **No dose at all** (`tests/test_no_dose.py`). A simulation that scored nothing, or a dose that is not a number, wrote its
  map and ended with exit code 0. It now ends with an error and exit code 1.
- **Fippel's stopping-power correction** (`make test_fippel`). It took the whole energy of deuterons and alphas instead of
  the energy per nucleon. Only the `EM_FIPPEL` build option, which default builds do not use, is affected.

## Licence and attribution

MCsquare was developed by Kevin Souris at Université catholique de Louvain (UCLouvain, Louvain-la-Neuve,
Belgium) in a collaboration with IBA s.a., and is released under the Apache 2.0 licence; see
[`LICENSE`](LICENSE), which also states upstream's attribution requirement. This fork keeps that licence.
Please cite the original work when using it:

- K. Souris, J. A. Lee, E. Sterpin, "Fast multipurpose Monte Carlo simulation for proton therapy using
  multi- and many-core CPU architectures", *Medical Physics* 43(4), 1700–1712, 2016.
  [doi:10.1118/1.4943377](https://doi.org/10.1118/1.4943377)

PCG random number generation is from the [PCG](https://www.pcg-random.org) minimal C implementation
(`src/pcg_basic.c`), Apache 2.0.

Contributors to this fork and to the validation are listed in section 9 of the draft report.
