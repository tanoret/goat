###############################################################################
################### MOOSE Application Standard Makefile #######################
###############################################################################
#
# Optional Environment variables
# MOOSE_DIR        - Root directory of the MOOSE project
#
###############################################################################
# Use the MOOSE submodule if it exists and MOOSE_DIR is not set
MOOSE_SUBMODULE    := $(CURDIR)/moose
ifneq ($(wildcard $(MOOSE_SUBMODULE)/framework/Makefile),)
  MOOSE_DIR        ?= $(MOOSE_SUBMODULE)
else
  MOOSE_DIR        ?= $(shell dirname `pwd`)/moose
endif

# Check that MOOSE is available
MOOSE_CONTENT    := $(shell ls $(MOOSE_DIR) 2> /dev/null)
ifeq ($(MOOSE_CONTENT),)
  $(error MOOSE framework does not seem to be available. Make sure that either the submodule is checked out or that your MOOSE_DIR points to the correct location)
endif

# Define Pronghorn directory
CURRENT_DIR := $(shell pwd)
GOAT_DIR    ?= $(CURRENT_DIR)

# Check MOOSE submodule status
moose_status := $(shell git -C $(GOAT_DIR) submodule status 2>/dev/null | grep moose | cut -c1)
ifneq (,$(findstring +,$(moose_status)))
  ifneq ($(origin GOAT_DIR),environment)
    $(warning Your MOOSE submodule version is not the default one)
  endif
endif

# Define framework dirctory and include .mk files
FRAMEWORK_DIR      := $(MOOSE_DIR)/framework
include $(FRAMEWORK_DIR)/build.mk
include $(FRAMEWORK_DIR)/moose.mk

################################## MODULES ####################################
HEAT_TRANSFER       := yes
NAVIER_STOKES       := yes
FLUID_PROPERTIES    := yes
MISC                := yes
THERMAL_HYDRAULICS  := yes
USE_TEST_LIBS       := yes
REACTOR             := yes
SUBCHANNEL          := yes

include $(MOOSE_DIR)/modules/modules.mk
###############################################################################

# GOAT
APPLICATION_DIR     := $(CURRENT_DIR)
APPLICATION_NAME    := goat
BUILD_EXEC          := yes
DEP_APPS            := $(shell $(FRAMEWORK_DIR)/scripts/find_dep_apps.py $(APPLICATION_NAME))
include             $(FRAMEWORK_DIR)/app.mk

###############################################################################
# Additional special case targets should be added here