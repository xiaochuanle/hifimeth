# Single-target build.
# main.mk defines TARGET, SOURCES and optional target/source-specific flags.

.DEFAULT_GOAL := all

BUILD_DIR  := ./obj
TARGET_DIR := .

OSTYPE      := $(shell uname -s)
MACHINETYPE := $(shell uname -m)

CC  ?= gcc
CXX ?= g++

# ----------------------------------------------------------------------
# Global compiler/linker settings
# ----------------------------------------------------------------------

ifeq ($(BUILDDEBUG),1)
CXXFLAGS := -D_GLIBCXX_PARALLEL -pthread -O0 -Wall -g -std=c++17 -mpopcnt \
            -D_GLIBCXX_USE_CXX11_ABI=1 \
            -I$(CURDIR)/../ -I${LibTensorRT}/include -I$(LibCUDA)/include
CFLAGS   := -D_GLIBCXX_PARALLEL -pthread -O0 -Wall -g -std=c11 -mpopcnt \
            -I$(CURDIR)/../
else
CXXFLAGS := -D_GLIBCXX_PARALLEL -pthread -O3 -Wall -std=c++17 -DNDEBUG -mpopcnt \
            -D_GLIBCXX_USE_CXX11_ABI=1 \
            -I$(CURDIR)/../ -I${LibTensorRT}/include -I$(LibCUDA)/include
CFLAGS   := -D_GLIBCXX_PARALLEL -pthread -O3 -Wall -std=c11 -DNDEBUG -mpopcnt \
            -I$(CURDIR)/../
endif

LDFLAGS := -pthread -lm \
           $(CURDIR)/../3rdparty/zlib-1.3.1/libz.a \
           $(CURDIR)/../3rdparty/htslib-1.19.1/libhts.a \
          	-L$(CURDIR)/openvino -lopenvino \
          	-L$(CURDIR)/tbb -ltbb \
          	-Wl,-rpath='$$ORIGIN/openvino:$$ORIGIN/tbb:$$ORIGIN/cxx' -Wl,--disable-new-dtags \
           	-ldl -lrt

ifeq ($(OSTYPE),Linux)
CXXFLAGS += -fopenmp
CFLAGS   += -fopenmp
LDFLAGS  += -fopenmp
endif

# ----------------------------------------------------------------------
# Variables supplied by main.mk
# ----------------------------------------------------------------------

TARGET        :=
SOURCES       :=

DEFS          :=
INCDIRS       :=
LDLIBS        :=

TGT_CFLAGS    :=
TGT_CXXFLAGS  :=
TGT_DEFS      :=
TGT_INCDIRS   :=
TGT_LDFLAGS   :=
TGT_LDLIBS    :=
TGT_LINKER    :=
TGT_PREREQS   :=

SRC_CFLAGS    :=
SRC_CXXFLAGS  :=
SRC_DEFS      :=
SRC_INCDIRS   :=

include main.mk

ifeq ($(strip $(TARGET)),)
$(error TARGET is not defined in main.mk)
endif

ifeq ($(strip $(SOURCES)),)
$(error SOURCES is not defined in main.mk)
endif

# ----------------------------------------------------------------------
# Source classification
# ----------------------------------------------------------------------

C_SRC_PATTERNS   := %.c
CXX_SRC_PATTERNS := %.C %.cc %.cp %.cpp %.CPP %.cxx %.c++
ALL_SRC_PATTERNS := $(C_SRC_PATTERNS) $(CXX_SRC_PATTERNS)

C_SOURCES   := $(filter $(C_SRC_PATTERNS),$(SOURCES))
CXX_SOURCES := $(filter $(CXX_SRC_PATTERNS),$(SOURCES))
BAD_SOURCES := $(filter-out $(ALL_SRC_PATTERNS),$(SOURCES))

ifneq ($(strip $(BAD_SOURCES)),)
$(error Unsupported source file(s): $(BAD_SOURCES))
endif

# Keep all objects under ./obj while avoiding basename collisions.
#
# Examples:
#   ../corelib/foo.cpp           -> ./obj/up_corelib_foo.o
#   hifimeth-tensorrt/main.cpp   -> ./obj/hifimeth-tensorrt_main.o
normalize_src = $(patsubst ./%,%,$(1))
obj_stem      = $(subst /,_,$(subst ../,up/,$(basename $(call normalize_src,$(1)))))
obj_for       = $(BUILD_DIR)/$(call obj_stem,$(1)).o
dep_for       = $(BUILD_DIR)/$(call obj_stem,$(1)).d

OBJS := $(foreach SRC,$(SOURCES),$(call obj_for,$(SRC)))
DEPS := $(foreach SRC,$(SOURCES),$(call dep_for,$(SRC)))

INCFLAGS := $(addprefix -I,$(INCDIRS) $(TGT_INCDIRS) $(SRC_INCDIRS))
DEFFLAGS := $(addprefix -D,$(DEFS) $(TGT_DEFS) $(SRC_DEFS))

TARGET_PATH := $(TARGET_DIR)/$(TARGET)
PREREQS     := $(addprefix $(TARGET_DIR)/,$(TGT_PREREQS))

ifeq ($(strip $(TGT_LINKER)),)
ifneq ($(strip $(CXX_SOURCES)),)
LINKER := $(CXX)
else
LINKER := $(CC)
endif
else
LINKER := $(TGT_LINKER)
endif

# ----------------------------------------------------------------------
# Build directory
# ----------------------------------------------------------------------

$(BUILD_DIR):
	@mkdir -p $@

# ----------------------------------------------------------------------
# Per-source compilation rules
# ----------------------------------------------------------------------

define MAKE_C_RULE
$(call obj_for,$(1)): $(1) | $(BUILD_DIR)
	$$(CC) $$(CFLAGS) $$(TGT_CFLAGS) $$(SRC_CFLAGS) \
	    $$(INCFLAGS) $$(DEFFLAGS) \
	    -MMD -MP -MF $(call dep_for,$(1)) \
	    -c $(1) -o $$@
endef

define MAKE_CXX_RULE
$(call obj_for,$(1)): $(1) | $(BUILD_DIR)
	$$(CXX) $$(CXXFLAGS) $$(TGT_CXXFLAGS) $$(SRC_CXXFLAGS) \
	    $$(INCFLAGS) $$(DEFFLAGS) \
	    -MMD -MP -MF $(call dep_for,$(1)) \
	    -c $(1) -o $$@
endef

$(foreach SRC,$(C_SOURCES),$(eval $(call MAKE_C_RULE,$(SRC))))
$(foreach SRC,$(CXX_SOURCES),$(eval $(call MAKE_CXX_RULE,$(SRC))))

# ----------------------------------------------------------------------
# Final executable
# ----------------------------------------------------------------------

.DEFAULT_GOAL := xall

.PHONY: xall
xall:
	+$(MAKE) zlib
	+$(MAKE) htslib
	+$(MAKE) all

.PHONY: all
all: $(TARGET_PATH)
$(TARGET_PATH): $(OBJS) $(PREREQS)
	$(LINKER) -o $@ $(OBJS) \
	    $(LDFLAGS) $(TGT_LDFLAGS) \
	    $(LDLIBS) $(TGT_LDLIBS)

# ----------------------------------------------------------------------
# Third-party libraries
# ----------------------------------------------------------------------

ZLIBPREFIX := $(CURDIR)/../3rdparty/zlib-1.3.1/
ZZ         := $(CURDIR)/../3rdparty/zlib-1.3.1.tar.gz

.PHONY: zlib
zlib: $(ZLIBPREFIX)libz.a
$(ZLIBPREFIX)libz.a: $(ZZ)
	rm -rf $(ZLIBPREFIX)
	tar xzvf $(ZZ) -C $(CURDIR)/../3rdparty
	mkdir -p $(ZLIBPREFIX)build
	cd $(ZLIBPREFIX) && LDFLAGS="" ./configure --prefix=$(ZLIBPREFIX)build
	cd $(ZLIBPREFIX) && $(MAKE) && $(MAKE) install


HTSPREFIX := $(CURDIR)/../3rdparty/htslib-1.19.1/
HTSZ      := $(CURDIR)/../3rdparty/htslib-1.19.1.tar.bz2

.PHONY: htslib
htslib: $(HTSPREFIX)libhts.a
$(HTSPREFIX)libhts.a: $(HTSZ) $(ZLIBPREFIX)libz.a
	rm -rf $(HTSPREFIX)
	tar xjvf $(HTSZ) -C $(CURDIR)/../3rdparty
	mkdir -p $(HTSPREFIX)build
	cd $(HTSPREFIX) && \
	    CFLAGS="-I$(ZLIBPREFIX)/build/include" \
	    LDFLAGS="-L$(ZLIBPREFIX)/build/lib" \
	    ./configure \
	        --disable-bz2 \
	        --disable-libcurl \
	        --disable-lzma \
	        --without-libdeflate \
	        --prefix=$(HTSPREFIX)build
	cd $(HTSPREFIX) && $(MAKE) -j && $(MAKE) install

# ----------------------------------------------------------------------
# Cleanup
# ----------------------------------------------------------------------

.PHONY: clean
clean:
	rm -rf $(BUILD_DIR)
	rm -f $(TARGET_PATH)

-include $(DEPS)