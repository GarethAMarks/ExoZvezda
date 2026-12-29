# -*- Mode: Makefile -*-

# Builds the Bowen-York black hole-boson star initial data solver on top of
# GRTresna (https://github.com/GRTLCollaboration/GRTresna). Define
#   CHOMBO_HOME      the Chombo "lib" directory
#   GRTRESNA_SOURCE  the GRTresna "Source" directory

ifndef CHOMBO_HOME
    $(error Please define CHOMBO_HOME)
endif
ifndef GRTRESNA_SOURCE
    $(error Please define GRTRESNA_SOURCE)
endif

ebase = Main_BHBSBowenYork

LibNames = AMRElliptic AMRTools BoxTools

EXOZVEZDA_SOURCE = $(shell pwd)/../../Source

# Directories used for their headers only. Their .cpp files (a real scalar field
# in GRTresna, the star tracker in ExoZvezda) must not be compiled here.
cxxcppflags = -I$(GRTRESNA_SOURCE)/Matter \
              -I$(EXOZVEZDA_SOURCE)/InitialConditions/BosonStars \
              -I$(EXOZVEZDA_SOURCE)/BosonStars \
              -I$(EXOZVEZDA_SOURCE)/InitialConditions/BowenYork

src_dirs := $(GRTRESNA_SOURCE)/Core \
            $(GRTRESNA_SOURCE)/Methods \
            $(GRTRESNA_SOURCE)/Tools \
            $(GRTRESNA_SOURCE)/Variables \
            $(GRTRESNA_SOURCE)/TaggingCriteria \
            $(GRTRESNA_SOURCE)/Operator \
            $(GRTRESNA_SOURCE)/Operator/SolverOperator

include $(CHOMBO_HOME)/mk/Make.example
