# This is root makefile of dyGiLa

# Give the location of the top level distribution directory wrt. this.
# Can be absolute or relative.

# dyGiLa root path,
# if build happens out-of-tree, one should put dyGiLa source path
DYGILA_DIR := .
# DYGILA_DIR := $(abspath $(dir $(lastword $(MAKEFILE_LIST))))
# BUILD_DIR := $(CURDIR)

APP_OPTS := -DNDIM=3
#-DEVEN_SITES_FIRST=0

# Set default goal and arch
.DEFAULT_GOAL := dyGiLa

# main path
MAIN = build/Targets
# MAIN = $(BUILD_DIR)/build/Targets

# Read in the makefile contents, incl. platforms
MK_FILES := $(wildcard $(DYGILA_DIR)/dyGiLa/*.mk \
                       $(DYGILA_DIR)/glsol/*.mk \
                       $(DYGILA_DIR)/matep/*.mk \
                       $(DYGILA_DIR)/pario/*.mk )
include $(MK_FILES)

# With multiple targets we want to use "make target", not "make build/target".
# This is needed to carry the dependencies to build-subdir
# dyGiLa: $(BUILD_DIR)/build/dyGiLa ; @:
dyGiLa: build/dyGiLa ; @:

# Now the linking step for each target executable
build/dyGiLa: Makefile $(DYGILAAPIs_OBJECTS) $(GLSOL_OBJECTS) $(MATEP_OBJECTS) $(PARIO_OBJECTS) \
                $(MAIN)/main.o \
                $(HILA_OBJECTS) $(HEADERS)
	$(LD) -o $@ $(DYGILAAPIs_OBJECTS) $(GLSOL_OBJECTS) $(MATEP_OBJECTS) $(PARIO_OBJECTS)\
                $(MAIN)/main.o $(HILA_OBJECTS) $(LDFLAGS) $(LDLIBS)

