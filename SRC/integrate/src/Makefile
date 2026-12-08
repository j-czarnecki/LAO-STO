FC = ifx
AR = ar
PFUNIT_DIR ?= /home/czarnecki/pFUnit/build/installed

GIT_ROOT := $(shell git rev-parse --show-toplevel)

# Basis mode of the preprocessed sources (see root Makefile)
BASIS_MODE ?= SPIN_ORBITAL_BASIS
BASIS_FLAGS := -DSPIN_ORBITAL_BASIS=1 -DHELICAL_BASIS=2 -DTRANSFORM_BASIS=3 -DBASIS_MODE=$(BASIS_MODE)
SRC_DIR := $(GIT_ROOT)/SRC
OBJ_DIR := OBJ
MOD_DIR := MOD

SRCS := $(SRC_DIR)/integrate/src/local_integrand.f90 \
				$(SRC_DIR)/integrate/src/integrate.f90 \
				$(SRC_DIR)/physical/src/hamiltonians.f90 \
				$(SRC_DIR)/physical/src/utilities.f90 \
				$(SRC_DIR)/physical/src/parameters.f90 \
				$(SRC_DIR)/input_output/src/reader.f90 \
				$(SRC_DIR)/input_output/src/writers.f90 \
				$(SRC_DIR)/input_output/src/logger.f90 \
				$(SRC_DIR)/types/types.f90 \
				$(SRC_DIR)/physical/src/interaction_factory.f90 \
				$(SRC_DIR)/physical/src/neighbours.f90

OBJS:= $(patsubst $(SRC_DIR)/%.f90,$(OBJ_DIR)/%.o,$(SRCS))

LIBS = -llapack -lblas
FFLAGS += -fpp -g -O0 -I$(SRC_DIR)/input_output/src -module $(MOD_DIR)
FFLAGS += -fpp $(BASIS_FLAGS)

.PHONY: all clean libsut.a

all: libsut.a

libsut.a: $(OBJS)
	$(AR) -r $@ $?

clean:
	$(RM) -rf *.o *.mod *.a $(OBJ_DIR) $(MOD_DIR)

$(OBJ_DIR)/%.o : $(SRC_DIR)/%.f90
	@mkdir -p $(dir $@) $(MOD_DIR)
	$(FC) $(FFLAGS) $(LIBS) -c $< -o $@

$(OBJ_DIR)/%.o : $(SRC_DIR)/%.F90
	@mkdir -p $(dir $@) $(MOD_DIR)
	$(FC) $(FFLAGS) $(LIBS) -c $< -o $@

include deps.mk