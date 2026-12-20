# Makefie of dyGiLa APIs

# inshila backend path
HILA_DIR := $(DYGILA_DIR)/libs/inshila

# add inshila root makefile
include $(HILA_DIR)/libraries/main.mk

# *.cpp files searching path
vpath %.cpp dyGiLa/src dyGiLa/src/utils

# add headers searching directories
APP_OPTS += -I $(DYGILA_DIR)/dyGiLa/inc

# Objects path
# DYGILAAPIs_PATH = $(BUILD_DIR)/build/Targets
DYGILAAPIs_PATH = build/Targets

# APIs objects, built by HILA pattern rules
DYGILAAPIs_OBJECTS = $(DYGILAAPIs_PATH)/nextBlocks.o \
                     $(DYGILAAPIs_PATH)/pstreaming.o \
                     $(DYGILAAPIs_PATH)/gammaEvolve.o \
                     $(DYGILAAPIs_PATH)/dyGiLaInit.o \
                     $(DYGILAAPIs_PATH)/writeHDF5_xmls.o \
                     $(DYGILAAPIs_PATH)/heterogeneousQuench.o \
                     $(DYGILAAPIs_PATH)/homogenousQuench.o \
                     $(DYGILAAPIs_PATH)/dyGiLaPhaseMarking.o \
                     $(DYGILAAPIs_PATH)/LatticeSaturationCheck.o

.PHONY: dyGiLaAPIs
dyGiLaAPIs: $(DYGIALAAPIs_OBJECTS)
