
ifdef COMSPEC
  CC = icl
  SRC = src\*.c
  LIB = -Qopenmp -Qmkl
  OPTIONS = -Qstd=c99 -MT
  MIC_ENABLED = -Qmic

  INTEL64LIB = "E:\Intel\Composer XE 2013\compiler\lib\intel64"
  VCLIB = "E:\VisualStudio\VC\lib\amd64"
  WINSDK = "C:\Program Files (x86)\Windows Kits\8.0\Lib\win8\um\x64"

  LIB_PATH = -link -libpath:$(INTEL64LIB)  -link -libpath:$(VCLIB)  -link -libpath:$(WINSDK)
else
  CC = icc
  SRC = $(wildcard src/*.c)
  LIB = -lm -qopenmp -mkl -D_GNU_SOURCE
#  OPTIONS = -Wall -O3
  OPTIONS = -w -O3
  MIC_ENABLED = -mmic
  LIB_PATH =
endif

BUILD_TIME := $(shell date)
GIT_TAG := $(shell git describe --abbrev=0 --tags)
GIT_BRANCH := $(shell git branch | grep \* | cut -d ' ' -f2-)
GIT_COMMIT := $(shell git rev-parse HEAD)
GIT_COMMIT_TIME := $(shell git show -s --format=%ci)
GIT_DESCR := $(shell git describe --dirty --always --tags)
FULL_VERSION = -DVERSION="\"Build date: $(BUILD_TIME)\nVersion: $(GIT_TAG)\nGit branch: $(GIT_BRANCH)\nCommit: $(GIT_COMMIT)\nCommit time: $(GIT_COMMIT_TIME)\nGit description: $(GIT_DESCR)\""

default : MCsquare_linux

all : MCsquare_linux MCsquare_linux_sse4 MCsquare_linux_avx MCsquare_linux_avx2 MCsquare_linux_avx512

MCsquare_linux : $(SRC)
	$(CC) $(SRC) $(LIB) $(OPTIONS) $(LIB_PATH) $(FULL_VERSION) -static -m64 -o MCsquare_linux 

MCsquare_linux_sse4 : $(SRC)
	$(CC) $(SRC) $(LIB) $(OPTIONS) $(LIB_PATH) $(FULL_VERSION) -static -m64 -xcorei7 -o MCsquare_linux_sse4

MCsquare_linux_avx : $(SRC)
	$(CC) $(SRC) $(LIB) $(OPTIONS) $(LIB_PATH) $(FULL_VERSION) -static -m64 -xcorei7-avx -o MCsquare_linux_avx

MCsquare_linux_avx2 : $(SRC)
	$(CC) $(SRC) $(LIB) $(OPTIONS) $(LIB_PATH) $(FULL_VERSION) -static -m64 -xcore-avx2 -o MCsquare_linux_avx2

MCsquare_linux_avx512 : $(SRC)
	$(CC) $(SRC) $(LIB) $(OPTIONS) $(LIB_PATH) $(FULL_VERSION) -static -m64 -xcore-avx512 -o MCsquare_linux_avx512



MCsquare_linux_RC :	$(SRC)
	make MCsquare_linux
	mv ./MCsquare_linux ./MCsquare_linux_RC

MCsquare_mac :	$(SRC)
	$(CC) $(SRC) -mkl -lm -qopenmp $(OPTIONS)  -m64 -march=corei7-avx -D_FORTIFY_SOURCE=1 -o MCsquare_mac

MCsquare_mac_NoArch :	$(SRC)
	$(CC) $(SRC) -mkl -lm -qopenmp $(OPTIONS)  -m64 -D_FORTIFY_SOURCE=1 -o MCsquare_mac_NoArch

MC2_gcc_UMCG : $(SRC)
	gcc $(SRC) -fcilkplus -fopenmp -lmkl_intel_lp64 -lmkl_core -lmkl_gnu_thread -lm -ldl $(OPTIONS) $(LIB_PATH) -static -m64 -march=corei7-avx  -I/opt/intel/compilers_and_libraries_2018.2.199/linux/mkl/include/ -L/opt/intel/compilers_and_libraries_2018.2.199/linux/mkl/lib/intel64_lin -o MC2_gcc

# Portable builds - no Intel MKL dependency (uses PCG random number generator)
# EXTRA_CFLAGS (empty by default) adds host tuning, e.g. make MCsquare_arm64 EXTRA_CFLAGS=-mcpu=native (issue #36).
# Requires: mkl-to-pcg64 branch changes (PCG replaces MKL VSL, floorf replaces vsFloor)

MCsquare_portable : $(SRC)
	gcc $(SRC) -fopenmp -lgomp -lpthread -lm -ldl -O3 $(EXTRA_CFLAGS) $(FULL_VERSION) -m64 -o MCsquare_portable

MCsquare_arm64 : $(SRC)
	clang $(SRC) -Xpreprocessor -fopenmp -I/opt/homebrew/opt/libomp/include -L/opt/homebrew/opt/libomp/lib -lomp -lpthread -lm -O3 $(EXTRA_CFLAGS) $(FULL_VERSION) -o MCsquare_arm64

# Windows x86-64 with MinGW-w64 GCC (MSYS2 UCRT64 shell): make MCsquare_win_portable
# Uses its own source list: on Windows COMSPEC is set, so $(SRC) above is the Intel `src\*.c` form.
# MSYS2 ships no static libgomp, so the .exe needs libgomp-1.dll and its companions from ucrt64\bin
# at run time: run it in the UCRT64 shell, put ucrt64\bin on PATH, or copy those DLLs next to it.
WIN_SRC = $(wildcard src/*.c)
MCsquare_win_portable : $(WIN_SRC)
	gcc $(WIN_SRC) -fopenmp -lm -O3 $(EXTRA_CFLAGS) $(FULL_VERSION) -o MCsquare_win_portable.exe

# Windows regression test for the temporary-folder removal (#12, #28). CI runs it with a fresh root.
test_remove_tmp_win : tests/test_remove_temporary_folders_win.c $(WIN_SRC)
	gcc -Isrc tests/test_remove_temporary_folders_win.c $(filter-out src/main.c, $(WIN_SRC)) -fopenmp -lm -O1 -DVERSION='"test"' -o test_remove_temporary_folders_win.exe

# C regression tests. UBSan with no recovery, so an out-of-bounds read fails deterministically
# instead of depending on what is on the stack.
# macOS: clang with Homebrew's libomp. Elsewhere (Linux): gcc with its own OpenMP runtime.
TEST_SRC = $(filter-out src/main.c, $(SRC))
ifeq ($(shell uname -s 2>/dev/null),Darwin)
  TEST_CC = clang
  TEST_OMP = -Xpreprocessor -fopenmp -I/opt/homebrew/opt/libomp/include -L/opt/homebrew/opt/libomp/lib -lomp
else
  TEST_CC = gcc
  TEST_OMP = -fopenmp
endif
# float-cast-overflow by name: clang includes it in undefined, gcc does not (issue #186).
TEST_FLAGS = $(TEST_OMP) -lpthread -lm -O1 -g -fsanitize=undefined,float-cast-overflow -fno-sanitize-recover=all -DVERSION='"test"'
test_transport : tests/test_transport_to_ct.c $(TEST_SRC)
	$(TEST_CC) -Isrc tests/test_transport_to_ct.c $(TEST_SRC) $(TEST_FLAGS) -o test_transport_to_ct
	./test_transport_to_ct

# Regression test for issue #12: the temporary folders are removed without a shell.
test_remove_tmp : tests/test_remove_temporary_folders.c $(TEST_SRC)
	$(TEST_CC) -Isrc tests/test_remove_temporary_folders.c $(TEST_SRC) $(TEST_FLAGS) -o test_remove_temporary_folders
	./test_remove_temporary_folders

# Regression test for issue #20: every lane that changes material is relabelled (SPR transport).
test_material_labels : tests/test_update_material_labels.c $(TEST_SRC)
	$(TEST_CC) -Isrc tests/test_update_material_labels.c $(TEST_SRC) $(TEST_FLAGS) -o test_update_material_labels
	./test_update_material_labels

# Regression test for issue #16: secondary emission angles are sampled from the angular table.
test_angle : tests/test_secondary_angle.c $(TEST_SRC)
	$(TEST_CC) -Isrc tests/test_secondary_angle.c $(TEST_SRC) $(TEST_FLAGS) -o test_secondary_angle
	./test_secondary_angle

# Regression test for issue #128: the beam spot at a correlation, a size or a divergence of exactly 0.
test_beam_spot : tests/test_beam_spot.c $(TEST_SRC)
	$(TEST_CC) -Isrc tests/test_beam_spot.c $(TEST_SRC) $(TEST_FLAGS) -o test_beam_spot_bin
	./test_beam_spot_bin

# Regression test for issue #136: scattering and energy loss use each particle's own mass.
test_ion_mass : tests/test_ion_mass.c $(TEST_SRC)
	$(TEST_CC) -Isrc tests/test_ion_mass.c $(TEST_SRC) $(TEST_FLAGS) -o test_ion_mass_bin
	./test_ion_mass_bin

# Regression test for issue #137: each deposit reaches the energy grid exactly once.
test_energy_grid : tests/test_energy_grid.c $(TEST_SRC)
	$(TEST_CC) -Isrc tests/test_energy_grid.c $(TEST_SRC) $(TEST_FLAGS) -o test_energy_grid_bin
	./test_energy_grid_bin

# Regression test for issue #141: a finished particle does not score its last energy again.
# Finished lanes have NaN positions; get_CT_Offset must not convert them to int (issue #186), which UBSan checks here.
test_finished_lane : tests/test_finished_lane.c $(TEST_SRC)
	$(TEST_CC) -Isrc tests/test_finished_lane.c $(TEST_SRC) $(TEST_FLAGS) -o test_finished_lane_bin
	./test_finished_lane_bin

# Regression test for issue #188: a point gets its own voxel of a separate scoring grid, or none. With the address
# sanitizer too: the defect was an index one past the last voxel.
test_scoring_grid : tests/test_scoring_grid.c $(TEST_SRC)
	$(TEST_CC) -Isrc tests/test_scoring_grid.c $(TEST_SRC) $(TEST_FLAGS) -fsanitize=address -o test_scoring_grid_bin
	./test_scoring_grid_bin

# Regression test for issue #206: a position on a face of the CT gets a voxel of its own row, column and slice.
test_grid_faces : tests/test_grid_faces.c $(TEST_SRC)
	$(TEST_CC) -Isrc tests/test_grid_faces.c $(TEST_SRC) $(TEST_FLAGS) -fsanitize=address -o test_grid_faces_bin
	./test_grid_faces_bin

# Regression tests for the LET (validation/let/REPORT.md): the stopping step, the step that ends in a nuclear
# interaction, the far-face index; and the options LET_In_Water and LET_Protons_Only.
test_let_track_end : tests/test_let_track_end.c $(TEST_SRC)
	$(TEST_CC) -Isrc tests/test_let_track_end.c $(TEST_SRC) $(TEST_FLAGS) -o test_let_track_end_bin
	./test_let_track_end_bin

test_let_options : tests/test_let_options.c $(TEST_SRC)
	$(TEST_CC) -Isrc tests/test_let_options.c $(TEST_SRC) $(TEST_FLAGS) -o test_let_options_bin
	./test_let_options_bin

# Slow particles (issue #147): steps below 2 MeV per nucleon against NIST PSTAR and ASTAR rows.
test_let_slow_ions : tests/test_let_slow_ions.c $(TEST_SRC)
	$(TEST_CC) -Isrc tests/test_let_slow_ions.c $(TEST_SRC) $(TEST_FLAGS) -o test_let_slow_ions_bin
	./test_let_slow_ions_bin

# Regression test for issue #148: the LET of several 4D phases or fractions is dose-averaged. With the address
# sanitizer too: the sums are new arrays. tests/test_let_phases.py is the same check through the whole engine.
test_let_accumulation : tests/test_let_accumulation.c $(TEST_SRC)
	$(TEST_CC) -Isrc tests/test_let_accumulation.c $(TEST_SRC) $(TEST_FLAGS) -fsanitize=address -o test_let_accumulation_bin
	./test_let_accumulation_bin

# Regression test for issue #154: the nuclear cross sections at the ends of the energy range against the ICRU 63
# numbers in Materials/. With the address sanitizer too: the table gained a row and is read at its end.
test_nuclear_range : tests/test_nuclear_range.c $(TEST_SRC)
	$(TEST_CC) -Isrc tests/test_nuclear_range.c $(TEST_SRC) $(TEST_FLAGS) -fsanitize=address -o test_nuclear_range_bin
	./test_nuclear_range_bin

# Regression test for issue #152: Simulate_Secondary_Protons False also stops the recoil protons from hydrogen.
test_secondary_protons_off : tests/test_secondary_protons_off.c $(TEST_SRC)
	$(TEST_CC) -Isrc tests/test_secondary_protons_off.c $(TEST_SRC) $(TEST_FLAGS) -o test_secondary_protons_off_bin
	./test_secondary_protons_off_bin

# Regression test for issue #156, and the only build of the EM_FIPPEL option.
test_fippel : tests/test_fippel.c $(TEST_SRC)
	$(TEST_CC) -DEM_Method=EM_FIPPEL -Isrc tests/test_fippel.c $(TEST_SRC) $(TEST_FLAGS) -o test_fippel_bin
	./test_fippel_bin

# Regression test for issue #165: elastic scattering on copper above 150 MeV, where its table ends. With the address
# sanitizer too: the defect was a read past the end of the table.
test_copper_elastic : tests/test_copper_elastic.c $(TEST_SRC)
	$(TEST_CC) -Isrc tests/test_copper_elastic.c $(TEST_SRC) $(TEST_FLAGS) -fsanitize=address -o test_copper_elastic_bin
	./test_copper_elastic_bin

# Regression test for issue #169: the energy of prompt gammas, read before the start of its table. Address sanitizer too.
test_prompt_gamma : tests/test_prompt_gamma.c $(TEST_SRC)
	$(TEST_CC) -Isrc tests/test_prompt_gamma.c $(TEST_SRC) $(TEST_FLAGS) -fsanitize=address -o test_prompt_gamma_bin
	./test_prompt_gamma_bin

# Regression test for issue #170: titanium's nuclear data, and labels of a mixture's components. Address sanitizer too.
test_mixture_components : tests/test_mixture_components.c $(TEST_SRC)
	$(TEST_CC) -Isrc tests/test_mixture_components.c $(TEST_SRC) $(TEST_FLAGS) -fsanitize=address -o test_mixture_components_bin
	./test_mixture_components_bin

# Regression test for issue #194: the readers of nuclear data close their file, also when they refuse it.
test_nuclear_files_closed : tests/test_nuclear_files_closed.c $(TEST_SRC)
	$(TEST_CC) -Isrc tests/test_nuclear_files_closed.c $(TEST_SRC) $(TEST_FLAGS) -fsanitize=address -o test_nuclear_files_closed_bin
	./test_nuclear_files_closed_bin

# The fixed-aperture absorber and its plan tags.
test_aperture : tests/test_aperture.c $(TEST_SRC)
	$(TEST_CC) -Isrc tests/test_aperture.c $(TEST_SRC) $(TEST_FLAGS) -fsanitize=address -o test_aperture
	./test_aperture

# Regression test for issue #223: a DVH counts more than 2^24 voxels, and has no curve for a dose that is not a number.
test_dvh : tests/test_dvh.c $(TEST_SRC)
	$(TEST_CC) -Isrc tests/test_dvh.c $(TEST_SRC) $(TEST_FLAGS) -fsanitize=address -o test_dvh_bin
	./test_dvh_bin

# The whole engine on the smoke test's plan, with both sanitizers. On Linux this also fails if the engine still holds
# memory it has lost track of (issue #191).
test_engine_memory : $(SRC)
	$(TEST_CC) $(SRC) $(TEST_FLAGS) -fsanitize=address -o test_engine_memory_bin
	mkdir -p smoke_test_output
	./test_engine_memory_bin Sample_input_data/smoke_test_config.txt

# Regression test for issue #130: the engine stops before it writes past the end of a list of particles.
test_particle_buffers : $(SRC)
	tests/test_particle_buffers.sh $(TEST_CC) $(SRC) $(TEST_FLAGS) -fsanitize=address

clean:
	rm -f *~
	rm -f src/*~
	rm -f src/include/*~
	rm -f src/include/lib/*~

lines:
	make clean
	find src -type f -exec cat {} + | wc -l

debug : $(SRC)
	$(CC) $(SRC) $(LIB) $(LIB_PATH) $(FULL_VERSION) -static -g -debug inline-debug-info -o debug

profile : $(SRC)
	$(CC) $(SRC) $(LIB) $(OPTIONS) $(LIB_PATH) $(FULL_VERSION) -p -g -o profile

MC2_gcc : $(SRC)
	gcc $(SRC) -fcilkplus -fopenmp -lmkl_intel_lp64 -lmkl_core -lmkl_gnu_thread -lmkl_vml_def -lm $(OPTIONS) $(LIB_PATH) -m64 -march=corei7-avx -o MC2_gcc

debug_gcc : $(SRC)
	gcc $(SRC) -fcilkplus -fopenmp -lmkl_intel_lp64 -lmkl_core -lmkl_gnu_thread -lmkl_vml_def -lm $(OPTIONS) $(LIB_PATH) -g -ggdb -rdynamic -o debug_gcc



debug_fp : $(SRC)
	$(CC) $(SRC) $(LIB) $(OPTIONS) $(LIB_PATH) $(FULL_VERSION) -static -fp-trap-all=common -traceback -g -o debug_fp

mic : $(SRC)
	$(CC) $(SRC) $(LIB) $(OPTIONS) $(MIC_ENABLED) $(LIB_PATH) $(FULL_VERSION) -static -o mic

report : $(SRC)
	$(CC) $(SRC) $(LIB) $(OPTIONS) $(LIB_PATH) $(FULL_VERSION) -static -m64 -march=corei7-avx -vec-report=3 -O3 -o report

mic_report : $(SRC)
	$(CC) $(SRC) $(LIB) $(OPTIONS) $(MIC_ENABLED) $(LIB_PATH) $(FULL_VERSION) -static -vec-report=3 -o mic_report

novec : $(SRC)
	$(CC) $(SRC) $(LIB) $(OPTIONS) $(MIC_ENABLED) $(LIB_PATH) $(FULL_VERSION) -static -no-vec -o novec

novec_cpu : $(SRC)
	$(CC) $(SRC) $(LIB) $(OPTIONS) $(LIB_PATH) $(FULL_VERSION) -static -no-vec -o novec_cpu
