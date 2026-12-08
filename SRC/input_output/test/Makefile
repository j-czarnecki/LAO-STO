FC = ifx
PFUNIT_DIR ?= /home/czarnecki/pFUnit/build/installed
GIT_ROOT := $(shell git rev-parse --show-toplevel)

# Basis mode of the preprocessed sources (see root Makefile)
BASIS_MODE ?= SPIN_ORBITAL_BASIS
BASIS_FLAGS := -DSPIN_ORBITAL_BASIS=1 -DHELICAL_BASIS=2 -DTRANSFORM_BASIS=3 -DBASIS_MODE=$(BASIS_MODE)
BUILD_DIR := build

.PHONY: all run clean tidy

all: reader_test_suite tidy

run:
	./reader_test_suite

clean:
	$(RM) -rf $(BUILD_DIR) reader_test_suite OutputData/*.dat

tidy:
	@echo "Tidying up build artifacts..."
	@mkdir -p $(BUILD_DIR)
	@mv -f *.o $(BUILD_DIR) 2>/dev/null || true
	@mv -f *.mod $(BUILD_DIR) 2>/dev/null || true
	@mv -f *.F90 $(BUILD_DIR) 2>/dev/null || true
	@mv -f *.inc $(BUILD_DIR) 2>/dev/null || true
	@echo "→ Object, module, and generated files moved to build/."

%.o : %.f90
	$(FC) -c $(FFLAGS) $< $(LIBS)

%.o : %.F90
	$(FC) -c $(FFLAGS) $< $(LIBS)

LATEST_PFUNIT_DIR := $(lastword $(shell echo $(wildcard $(PFUNIT_DIR)/PFUNIT-4.*) | xargs -n1 | sort -V))
include $(LATEST_PFUNIT_DIR)/include/PFUNIT.mk

INC_DIRS := -I../src/OBJ -I../src/MOD
SUT_LIB_DIR := ../src
LIBS := -qmkl
FFLAGS += -qmkl
FFLAGS += -O0 -g
FFLAGS += -traceback
FFLAGS += -check all
FFLAGS += -fpe0

FFLAGS += $(PFUNIT_EXTRA_FFLAGS)
FFLAGS += $(LIBS)
FFLAGS += $(INC_DIRS)
FFLAGS += $(LIBS)
FFLAGS += -fpp $(BASIS_FLAGS)

reader_test_suite_TESTS := test_reader.pf
reader_test_suite_REGISTRY :=
reader_test_suite_OTHER_SOURCES :=
reader_test_suite_OTHER_LIBRARIES := -L$(SUT_LIB_DIR) -lsut $(LIBS)
reader_test_suite_OTHER_INCS := $(INC_DIRS)
$(eval $(call make_pfunit_test,reader_test_suite))
