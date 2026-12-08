FC = ifx

TARGET := ./local_integrand_profiling
GIT_ROOT := $(shell git rev-parse --show-toplevel)

# Basis mode of the preprocessed sources (see root Makefile)
BASIS_MODE ?= SPIN_ORBITAL_BASIS
BASIS_FLAGS := -DSPIN_ORBITAL_BASIS=1 -DHELICAL_BASIS=2 -DTRANSFORM_BASIS=3 -DBASIS_MODE=$(BASIS_MODE)
SRC_DIR := $(GIT_ROOT)/SRC
OBJ_DIR := OBJ
MOD_DIR := MOD

SRCS := $(SRC_DIR)/integrate/src/integrate.f90 \
				$(SRC_DIR)/integrate/src/local_integrand.f90 \
				$(SRC_DIR)/physical/src/hamiltonians.f90 \
				$(SRC_DIR)/physical/src/utilities.f90 \
				$(SRC_DIR)/physical/src/parameters.f90 \
				$(SRC_DIR)/input_output/src/reader.f90 \
				$(SRC_DIR)/input_output/src/writers.f90 \
				$(SRC_DIR)/input_output/src/logger.f90 \
				$(SRC_DIR)/types/types.f90 \
				$(SRC_DIR)/physical/src/neighbours.f90 \
				$(SRC_DIR)/physical/src/interaction_factory.f90 \
				$(SRC_DIR)/integrate/test/test_profiling.f90

OBJS:= $(patsubst $(SRC_DIR)/%.f90,$(OBJ_DIR)/%.o,$(SRCS))

#LIBS = -llapack -lblas
LIBS_MKL = -I${MKLROOT}/include \
					 -I/opt/intel/mkl/include \
					 -Wl,--start-group \
           ${MKLROOT}/lib/intel64/libmkl_gf_lp64.so \
           ${MKLROOT}/lib/intel64/libmkl_gnu_thread.so \
           ${MKLROOT}/lib/intel64/libmkl_core.so \
           -Wl,--end-group \
           -lpthread -lm -ldl #-lgomp
FFLAGS += -fpp -I$(SRC_DIR)/input_output/src -module $(MOD_DIR)
OPT_FLAGS := -O3 -ipo -qopt-report
FFLAGS += $(OPT_FLAGS)
FFLAGS += -qopenmp -qmkl
FFLAGS += -fpp $(BASIS_FLAGS)


.PHONY: profile run clean

clean:
	$(RM) -rf *.o *.mod *.a $(OBJ_DIR) $(MOD_DIR) local_integrand_profiling *.optrpt

profile: $(TARGET)

run:
	./local_integrand_profiling

$(TARGET) : $(OBJS)
	$(FC) -o $(TARGET) $(FFLAGS) $^ $(LIBS_MKL)

$(OBJ_DIR)/%.o : $(SRC_DIR)/%.f90
	@mkdir -p $(dir $@) $(MOD_DIR)
	$(FC) $(FFLAGS) $(LIBS) -c $< -o $@

$(OBJ_DIR)/%.o : $(SRC_DIR)/%.F90
	@mkdir -p $(dir $@) $(MOD_DIR)
	$(FC) $(FFLAGS) $(LIBS) -c $< -o $@

include $(SRC_DIR)/integrate/src/deps.mk