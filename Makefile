# This file is part of LAO-STO.
#
# Copyright (C) 2025 Julian Czarnecki
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.
#
# If you use this code for scientific research, please cite:
# J. Czarnecki et. al.,
# "Superconducting gap symmetry of 2DEG at (111)-oriented LaAlO3/SrTiO3 interface",
# arXiv:2508.05075 (2025).
# https://arxiv.org/abs/2508.05075

TARGET = ./bin/LAO_STO.x
POSTPROCESSING_TARGET = ./bin/POST_LAO_STO.x
SRC_DIR = SRC
OBJ_DIR = OBJ
MOD_DIR = MOD

# the command shell
SHELL = /bin/bash
F90 = ifx
CC = gcc
CXX = g++

LIB_OPENMP = -qopenmp -qmkl

# Define the allowed valid modes
VALID_MODES = HELICAL_BASIS SPIN_ORBITAL_BASIS TRANSFORM_BASIS

# Preprocessor flags (optional, pass via command line)
BASIS_MODE ?= SPIN_ORBITAL_BASIS

# Check if the provided BASIS_MODE is in the list of valid modes
ifeq ($(filter $(BASIS_MODE),$(VALID_MODES)),)
  $(error Invalid BASIS_MODE '$(BASIS_MODE)'. Allowed values are: $(VALID_MODES))
endif

PREPROC_FLAGS = -DSPIN_ORBITAL_BASIS=1 \
								-DHELICAL_BASIS=2 \
								-DTRANSFORM_BASIS=3 \
								-DBASIS_MODE=$(BASIS_MODE)


LONG_RANGE_PAIRING ?= FALSE
ifeq ($(LONG_RANGE_PAIRING), TRUE)
	PREPROC_FLAGS += -DLONG_RANGE_PAIRING
endif

#Standard performance flags
F90FLAGS += -O3 -ipo -g -fpp $(PREPROC_FLAGS)
F90FLAGS += -I$(SRC_DIR)/input_output/src $(LIB_OPENMP) -module $(MOD_DIR)
F90FLAGS += -diag-disable 5268,7025 -stand f2018 -qopt-report

#HPC cluster flags
F90FLAGS_HPC += -O3 -ipo -g -fpp -ipo $(PREPROC_FLAGS)
F90FLAGS_HPC += -I$(SRC_DIR)/input_output/src $(LIB_OPENMP) -module $(MOD_DIR)

#Debug flags (base)
F90_DEBUG_FLAGS = -O0 -g -fpp -debug full $(PREPROC_FLAGS)
F90_DEBUG_FLAGS += -I$(SRC_DIR)/input_output/src $(LIB_OPENMP) -module $(MOD_DIR)
F90_DEBUG_FLAGS += -DDEBUG -debug all -fpe0 -fstack-protector -traceback -check all
F90_DEBUG_FLAGS += -ftrapuv -heap-arrays -init=snan

#Address sanitizer flags (extends debug)
F90_ASAN_FLAGS = $(F90_DEBUG_FLAGS) -fsanitize=address
LIBS_ASAN = -fsanitize=address

#Thread sanitizer flags (extends debug, excludes incompatible flags)
F90_TSAN_FLAGS = -O0 -g -fpp -DDEBUG $(PREPROC_FLAGS)
F90_TSAN_FLAGS += -I$(SRC_DIR)/input_output/src $(LIB_OPENMP) -module $(MOD_DIR)
F90_TSAN_FLAGS += -fpe0 -traceback -check bounds
F90_TSAN_FLAGS += -fsanitize=thread
LIBS_TSAN = -fsanitize=thread

LIBS_MKL = -I${MKLROOT}/include \
					 -I/opt/intel/mkl/include \
					 -Wl,--start-group \
           ${MKLROOT}/lib/intel64/libmkl_gf_lp64.so \
           ${MKLROOT}/lib/intel64/libmkl_gnu_thread.so \
           ${MKLROOT}/lib/intel64/libmkl_core.so \
           -Wl,--end-group \
           -lpthread -lm -ldl #-lgomp

# Building f2py Python module
F2PY_MODULE = fort_sc
F2PY_SRC = Symbolic/Hamiltonians_sympy.f90
F2PY_BUILD_DIR = Symbolic/f2py_build
F2PY_FC = $(F90)
F2PY_CC = icx
F2PY_IFX_FLAGS = -O3 -fpp -I$(abspath Symbolic) -qopenmp -qmkl -fvisibility=default
F2PY_CFLAGS = -fvisibility=default
F2PY_LDFLAGS = -qopenmp -qmkl
F2PY_SETVARS = /home/czarnecki/intel/oneapi/setvars.sh

# --- Automatically find all source files recursively ---
SRC_FILES_ALL := $(shell find $(SRC_DIR) -name '*.f90')

# --- Exclude the two main programs from the common source set ---
SRC_COMMON := $(shell echo '$(SRC_FILES_ALL)' | tr ' ' '\n' | grep -v '/test/' | grep -v '$(SRC_DIR)/main/main\.f90' | grep -v '$(SRC_DIR)/main_post/main_postprocessing\.f90' | tr '\n' ' ')

# --- Define two build sets ---
SRC_FILES_MAIN := $(SRC_COMMON) $(SRC_DIR)/main/main.f90

SRC_FILES_POST := $(SRC_COMMON)
SRC_FILES_POST += $(shell find $(SRC_DIR)/postprocessing/src -name '*.f90')
SRC_FILES_POST += $(SRC_DIR)/main_post/main_postprocessing.f90

# --- Define corresponding object files ---
OBJS_MAIN := $(patsubst $(SRC_DIR)/%.f90,$(OBJ_DIR)/%.o,$(SRC_FILES_MAIN))
OBJS_POST := $(patsubst $(SRC_DIR)/%.f90,$(OBJ_DIR)/%.o,$(SRC_FILES_POST))

# --- Automatically find directories with unit tests ---
UNITTEST_DIRS := $(dir $(shell find $(SRC_DIR) -type d -name test))

.PHONY: all  ares_all  ares_post gnu debug asan tsan clean test profile post post_debug post_asan post_tsan analyze

# Superconductivity calculation target
$(TARGET): $(OBJS_MAIN)
	$(F90) -o $(TARGET) $(F90FLAGS) $^ $(LIBS) $(LIBS_MKL)

# Postprocessing target
$(POSTPROCESSING_TARGET): $(OBJS_POST)
	$(F90) -o $(POSTPROCESSING_TARGET) $(F90FLAGS) $^ $(LIBS) $(LIBS_MKL)

# Setting where to find .o and .mod files
$(OBJ_DIR)/%.o : $(SRC_DIR)/%.f90
	@mkdir -p $(dir $@) $(MOD_DIR)
	$(F90) $(F90FLAGS) -c $< -o $@

$(OBJ_DIR)/%.s : $(SRC_DIR)/%.f90
	mkdir -p $(dir $@) $(MOD_DIR)
	$(F90) $(F90FLAGS) -S $< -o $@

# --- Rules for default mechines ---
all: $(TARGET)

post: $(POSTPROCESSING_TARGET)

# --- Rules for HPC clusters ---
ares: LIBS = $(HPC_LIBS)
ares: $(TARGET)

#Remember to load
#module load GCC/13.2.0 OpenMPI/5.0.3 FlexiBLAS/3.3.1 ScaLAPACK/2.2.0-fb gimkl/2023b
#before compilation
helios: LIBS = $(HPC_LIBS)
helios: F90FLAGS = $(F90FLAGS_HPC)
helios: $(TARGET)

helios_post: LIBS = $(HPC_LIBS)
helios_post: F90FLAGS = $(F90FLAGS_HPC)
helios_post: $(POSTPROCESSING_TARGET)

ares_post: LIBS = $(HPC_LIBS)
ares_post: $(POSTPROCESSING_TARGET)

# --- Rules for local development ---
gnu: F90 = gfortran
gnu: LIB_OPENMP = -fopenmp -mkl
gnu: LIBS = -lscalapack -lflexiblas
gnu: F90FLAGS = -O3 -g -cpp -Wall -Wextra -ffree-line-length-none $(LIB_OPENMP) -J$(MOD_DIR) $(PREPROC_FLAGS)
gnu: $(TARGET)

debug: F90FLAGS = $(F90_DEBUG_FLAGS)
debug: $(TARGET)

asan: F90FLAGS = $(F90_ASAN_FLAGS)
asan: LIBS = $(LIBS_ASAN)
asan: $(TARGET)

#To avoid Thread Sanitizer error about bad memory mapping
#echo 0 | sudo tee /proc/sys/kernel/randomize_va_space
#To include suppressions run as
#TSAN_OPTIONS="suppressions=thread_suppressions.txt:history_size=7" bin/lao_sto_qd.x
tsan: F90FLAGS = $(F90_TSAN_FLAGS)
tsan: LIBS = $(LIBS_TSAN)
tsan: $(TARGET)

post_debug: F90FLAGS = $(F90_DEBUG_FLAGS)
post_debug:	$(POSTPROCESSING_TARGET)

post_asan: F90FLAGS = $(F90_ASAN_FLAGS)
post_asan: LIBS = $(LIBS_ASAN)
post_asan: $(POSTPROCESSING_TARGET)

post_tsan: F90FLAGS = $(F90_TSAN_FLAGS)
post_tsan: LIBS = $(LIBS_TSAN)
post_tsan: $(POSTPROCESSING_TARGET)

f2pybind:
	rm -rf $(F2PY_BUILD_DIR)
	mkdir -p $(F2PY_BUILD_DIR)
	source $(F2PY_SETVARS) --force >/dev/null 2>&1 && \
	FC=$(F2PY_FC) \
	CC=$(F2PY_CC) \
	FFLAGS="$(F2PY_IFX_FLAGS)" \
	CFLAGS="$(F2PY_CFLAGS)" \
	LDFLAGS="$(F2PY_LDFLAGS)" \
	f2py -c -m $(F2PY_MODULE) \
	$(F2PY_SRC) \
	--backend meson \
	--f2cmap types.f2py_f2cmap \
	--build-dir $(F2PY_BUILD_DIR)
	mv $(F2PY_MODULE)*.so $(F2PY_BUILD_DIR)

# --- Unit tests ---
test:
	@for dir in $(UNITTEST_DIRS); do \
		echo "Running tests in $$dir"; \
		$(MAKE) -C $$dir test; \
	done

# --- Profiling tests ---
profile:
	@for dir in $(UNITTEST_DIRS); do \
		echo "Running profiling in $$dir"; \
		$(MAKE) -C $$dir profile; \
	done

# --- Cleaning ---
clean_plots:
	cd Plots && rm -rf *.png && cd ..

clean:
	rm -rf $(MOD_DIR)
	rm -rf $(OBJ_DIR)
	rm -f $(TARGET)
	rm -f $(POSTPROCESSING_TARGET)
	rm -rf $(SRC_DIR)/**/*.i90
	rm -rf $(SRC_DIR)/**/*.mod
	rm -rf *.mod
	@for dir in $(UNITTEST_DIRS); do \
		echo "Running tests in $$dir"; \
		$(MAKE) -C $$dir clean; \
	done

########### Dependencies
$(OBJ_DIR)/main/main.o: $(OBJ_DIR)/input_output/src/logger.o \
                        $(OBJ_DIR)/input_output/src/reader.o \
                        $(OBJ_DIR)/input_output/src/writers.o \
                        $(OBJ_DIR)/integrate/src/integrate.o \
                        $(OBJ_DIR)/integrate/src/local_integrand.o \
                        $(OBJ_DIR)/physical/src/hamiltonians.o \
                        $(OBJ_DIR)/physical/src/interaction_factory.o \
                        $(OBJ_DIR)/physical/src/neighbours.o \
                        $(OBJ_DIR)/physical/src/parameters.o \
                        $(OBJ_DIR)/physical/src/utilities.o \
                        $(OBJ_DIR)/self_consistency/broydenV2.o \
                        $(OBJ_DIR)/self_consistency/self_consistency.o \
                        $(OBJ_DIR)/types/types.o

$(OBJ_DIR)/main_post/main_postprocessing.o: $(OBJ_DIR)/input_output/src/logger.o \
                                            $(OBJ_DIR)/input_output/src/reader.o \
                                            $(OBJ_DIR)/input_output/src/writers.o \
                                            $(OBJ_DIR)/integrate/src/local_integrand.o \
                                            $(OBJ_DIR)/physical/src/hamiltonians.o \
                                            $(OBJ_DIR)/physical/src/parameters.o \
                                            $(OBJ_DIR)/physical/src/utilities.o \
                                            $(OBJ_DIR)/postprocessing/src/energy.o \
                                            $(OBJ_DIR)/postprocessing/src/symmetry.o \
                                            $(OBJ_DIR)/postprocessing/src/topology.o \
                                            $(OBJ_DIR)/types/types.o

$(OBJ_DIR)/physical/src/utilities.o: $(OBJ_DIR)/input_output/src/logger.o \
                                     $(OBJ_DIR)/physical/src/parameters.o \
                                     $(OBJ_DIR)/types/types.o

$(OBJ_DIR)/physical/src/parameters.o:

$(OBJ_DIR)/types/types.o: $(OBJ_DIR)/physical/src/parameters.o

$(OBJ_DIR)/physical/src/hamiltonians.o: $(OBJ_DIR)/physical/src/neighbours.o \
                                        $(OBJ_DIR)/physical/src/parameters.o \
                                        $(OBJ_DIR)/physical/src/utilities.o \
                                        $(OBJ_DIR)/types/types.o

$(OBJ_DIR)/input_output/src/writers.o: $(OBJ_DIR)/input_output/src/reader.o \
                                       $(OBJ_DIR)/physical/src/neighbours.o \
                                       $(OBJ_DIR)/physical/src/parameters.o \
                                       $(OBJ_DIR)/physical/src/utilities.o \
                                       $(OBJ_DIR)/types/types.o

$(OBJ_DIR)/input_output/src/reader.o: $(OBJ_DIR)/input_output/src/logger.o \
                                      $(OBJ_DIR)/physical/src/interaction_factory.o \
                                      $(OBJ_DIR)/physical/src/neighbours.o \
                                      $(OBJ_DIR)/physical/src/parameters.o \
                                      $(OBJ_DIR)/physical/src/utilities.o \
                                      $(OBJ_DIR)/types/types.o

$(OBJ_DIR)/integrate/src/local_integrand.o: $(OBJ_DIR)/input_output/src/logger.o \
                                            $(OBJ_DIR)/physical/src/hamiltonians.o \
                                            $(OBJ_DIR)/physical/src/neighbours.o \
                                            $(OBJ_DIR)/physical/src/parameters.o \
                                            $(OBJ_DIR)/physical/src/utilities.o \
                                            $(OBJ_DIR)/types/types.o

$(OBJ_DIR)/integrate/src/integrate.o: $(OBJ_DIR)/input_output/src/logger.o \
                                      $(OBJ_DIR)/integrate/src/local_integrand.o \
                                      $(OBJ_DIR)/physical/src/neighbours.o \
                                      $(OBJ_DIR)/physical/src/parameters.o \
                                      $(OBJ_DIR)/types/types.o

$(OBJ_DIR)/postprocessing/src/energy.o: $(OBJ_DIR)/input_output/src/logger.o \
                                        $(OBJ_DIR)/input_output/src/reader.o \
                                        $(OBJ_DIR)/input_output/src/writers.o \
                                        $(OBJ_DIR)/integrate/src/local_integrand.o \
                                        $(OBJ_DIR)/physical/src/hamiltonians.o \
                                        $(OBJ_DIR)/physical/src/neighbours.o \
                                        $(OBJ_DIR)/physical/src/parameters.o \
                                        $(OBJ_DIR)/physical/src/utilities.o \
                                        $(OBJ_DIR)/self_consistency/self_consistency.o \
                                        $(OBJ_DIR)/types/types.o

$(OBJ_DIR)/postprocessing/src/symmetry.o: $(OBJ_DIR)/input_output/src/logger.o \
                                          $(OBJ_DIR)/input_output/src/reader.o \
                                          $(OBJ_DIR)/input_output/src/writers.o \
                                          $(OBJ_DIR)/integrate/src/integrate.o \
                                          $(OBJ_DIR)/integrate/src/local_integrand.o \
                                          $(OBJ_DIR)/physical/src/hamiltonians.o \
                                          $(OBJ_DIR)/physical/src/neighbours.o \
                                          $(OBJ_DIR)/physical/src/parameters.o \
                                          $(OBJ_DIR)/physical/src/utilities.o \
                                          $(OBJ_DIR)/self_consistency/self_consistency.o \
                                          $(OBJ_DIR)/types/types.o

$(OBJ_DIR)/postprocessing/src/topology.o: $(OBJ_DIR)/input_output/src/logger.o \
                                          $(OBJ_DIR)/input_output/src/reader.o \
                                          $(OBJ_DIR)/input_output/src/writers.o \
                                          $(OBJ_DIR)/integrate/src/local_integrand.o \
                                          $(OBJ_DIR)/physical/src/hamiltonians.o \
                                          $(OBJ_DIR)/physical/src/parameters.o \
                                          $(OBJ_DIR)/physical/src/utilities.o \
                                          $(OBJ_DIR)/self_consistency/self_consistency.o \
                                          $(OBJ_DIR)/types/types.o

$(OBJ_DIR)/self_consistency/self_consistency.o: $(OBJ_DIR)/input_output/src/logger.o \
                                                $(OBJ_DIR)/input_output/src/reader.o \
                                                $(OBJ_DIR)/input_output/src/writers.o \
                                                $(OBJ_DIR)/physical/src/neighbours.o \
                                                $(OBJ_DIR)/physical/src/parameters.o \
                                                $(OBJ_DIR)/types/types.o

$(OBJ_DIR)/physical/src/interaction_factory.o: $(OBJ_DIR)/input_output/src/logger.o \
                                               $(OBJ_DIR)/physical/src/parameters.o \
                                               $(OBJ_DIR)/physical/src/utilities.o \
                                               $(OBJ_DIR)/types/types.o

$(OBJ_DIR)/input_output/src/logger.o:

$(OBJ_DIR)/input_output/src/macros_def.o:

$(OBJ_DIR)/physical/src/neighbours.o:

$(OBJ_DIR)/self_consistency/broydenV2.o:
