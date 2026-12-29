# -*- Mode: Makefile -*-

# Needs CHOMBO_HOME (the Chombo "lib" directory) and GRCHOMBO_SOURCE (the
# GRChombo "Source" directory)

export EXOZVEZDA_SOURCE = $(shell pwd)/../../Source

ebase := Main_BHProcaStarBinary

LibNames := AMRTimeDependent AMRTools BoxTools

# Headers of the scalar boson stars that are shared
cxxcppflags = -I$(EXOZVEZDA_SOURCE)/InitialConditions/BosonStars/BlackHoleBosonStar

src_dirs := $(GRCHOMBO_SOURCE)/utils \
            $(GRCHOMBO_SOURCE)/simd  \
            $(GRCHOMBO_SOURCE)/CCZ4  \
            $(GRCHOMBO_SOURCE)/Matter  \
            $(GRCHOMBO_SOURCE)/BoxUtils  \
            $(GRCHOMBO_SOURCE)/GRChomboCore  \
            $(GRCHOMBO_SOURCE)/AMRInterpolator  \
            $(GRCHOMBO_SOURCE)/BlackHoles \
            $(EXOZVEZDA_SOURCE)/InitialConditions/ProcaStars \
            $(EXOZVEZDA_SOURCE)/InitialConditions/BowenYork \
            $(EXOZVEZDA_SOURCE)/BlackHoleFieldStar \
            $(EXOZVEZDA_SOURCE)/Matter \
            $(EXOZVEZDA_SOURCE)/TaggingCriteria

include $(CHOMBO_HOME)/mk/Make.test
