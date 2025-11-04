# TODO Move this to make.system
################### BASIC SECTION #####################
# Fortran compiler (currently only supports gfortran)
F90 := gfortran

# Build optimisation
BUILD := debug

# Library for linear algebra (lapack, aocl, openblas)
# Alternatively, use 'none' to use analytic inverses and intrinsic MATMUL function
LINALG := none

################### ADVANCED SECTION #####################
# Fiddle if you know what you are doing!
ifeq ($(F90),gfortran)
    FFLAGS_FAST  = -g -fbacktrace -O2 -fimplicit-none -std=f2008
    FFLAGS_DEBUG = -g -fbacktrace -O0 -fimplicit-none -std=f2008 \
                   -Wall -Wextra -Wsurprising -Wconversion \
                   -Wcharacter-truncation -Wdo-subscript -fcheck=all
else
    $(error Only F90=gfortran is supported as a compiler)
endif

################### END OF EDITABLE SECTION #####################

VALID_LINALG = none lapack aocl openblas

$(if $(filter-out $(VALID_LINALG),$(LINALG)),\
    $(error LINALG should be one of $(VALID_LINALG), not $(LINALG))\
)

ifeq ($(BUILD),fast)
    FFLAGS = $(FFLAGS_FAST)
else ifeq ($(BUILD),debug)
    FFLAGS = $(FFLAGS_DEBUG)
else
    $(error BUILD should be one of fast or debug, not $(BUILD))
endif

# Decide on which linear algebra module to use
ifeq ($(LINALG),none)
    LINALG_FLAGS = -DNOLINALG
    LATYPE = dummy
else
    LATYPE = lapack
endif

# Decide on the linear algebra library to link against.
ifeq ($(LINALG),lapack)
    LINALG_FLAGS = -llapack -lblas
else ifeq ($(LINALG),aocl)
    LINALG_FLAGS = -lflame -lblis
else ifeq ($(LINALG),openblas)
    LINALG_FLAGS = -lopenblas
endif

export F90
export BUILD
export FFLAGS
export LINALG_FLAGS
export LATYPE

################### TARGETS #####################

.PHONY: all default molsph2cart test doc clean test-clean doc-clean veryclean

.DEFAULT_GOAL := default

all: default test

default: prereq
	$(MAKE) -C src all

molsph2cart: prereq
	$(MAKE) -C src molsph2cart

inp2hippo: prereq
	$(MAKE) -C src inp2hippo

test: prereq
	$(MAKE) -C test all

test-clean:
	$(MAKE) -C test clean

prereq:
	$(MAKE) -C src prereq

doc:
	$(MAKE) -C doc all

doc-clean:
	$(MAKE) -C doc clean

clean:
	$(MAKE) -C src clean

veryclean: clean doc-clean test-clean
