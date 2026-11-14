# This is root makefile of dyGiLa

# Give the location of the top level distribution directory wrt. this.
# Can be absolute or relative.

DYGILA_DIR := .
HILA_DIR := $(DYGILA_DIR)/libs/inshila
# ASCENT_DIR := $(DYGILA_DIR)/libs/ascent/scripts/build_ascent/install/ascent-checkout

APP_OPTS := -DNDIM=3
#-DEVEN_SITES_FIRST=0

# Set default goal and arch
.DEFAULT_GOAL := dyGiLa

# main path
MAIN = build/Targets

# Read in the makefile contents, incl. platforms
MK_FILES := $(wildcard libs/inshila/libraries/main.mk dyGiLa/*.mk glsol/*.mk matep/*.mk pario/*.mk )
include $(MK_FILES)

# With multiple targets we want to use "make target", not "make build/target".
# This is needed to carry the dependencies to build-subdir
dyGiLa: build/dyGiLa ; @:

# Now the linking step for each target executable
build/dyGiLa: Makefile $(DYGILAAPIs_OBJECTS) $(GLSOL_OBJECTS) $(MATEP_OBJECTS) $(PARIO_OBJECTS) \
                $(MAIN)/main.o \
                $(HILA_OBJECTS) $(HEADERS)
	$(LD) -o $@ $(DYGILAAPIs_OBJECTS) $(GLSOL_OBJECTS) $(MATEP_OBJECTS) $(PARIO_OBJECTS)\
                $(MAIN)/main.o $(HILA_OBJECTS) $(LDFLAGS) $(LDLIBS)

