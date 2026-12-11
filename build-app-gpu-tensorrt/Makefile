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
           ${LibCUDA}/lib64/libcudart_static.a \
	   -Wl,--disable-new-dtags \
           -L${LibTensorRT}/lib -lnvinfer -lnvonnxparser -Wl,-rpath,'$$ORIGIN/TensorRT/lib' \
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

.PHONY: xall all check-env

# ==============================================================================
# 1. 环境变量与目录检测规则
# ==============================================================================
check-env:
	@if [ -z "$(LibCUDA)" ]; then \
		echo -e "\033[31m[ERROR]\033[0m Environment variable 'LibCUDA' is not set or empty!"; \
		exit 1; \
	elif [ ! -d "$(LibCUDA)" ]; then \
		echo -e "\033[31m[ERROR]\033[0m Directory LibCUDA='$(LibCUDA)' does not exist!"; \
		exit 1; \
	fi
	@if [ -z "$(LibTensorRT)" ]; then \
		echo -e "\033[31m[ERROR]\033[0m Environment variable 'LibTensorRT' is not set or empty!"; \
		exit 1; \
	elif [ ! -d "$(LibTensorRT)" ]; then \
		echo -e "\033[31m[ERROR]\033[0m Directory LibTensorRT='$(LibTensorRT)' does not exist!"; \
		exit 1; \
	fi
	@echo -e "\033[32m[OK]\033[0m Environment check passed (LibCUDA & LibTensorRT found)."

# ==============================================================================
# 2. 顶层全量构建流程 (make xall 或直接 make)
# ==============================================================================
# 第一步先做 check-env，避免缺少环境还去下载编译 3rdparty
xall: check-env
	+$(MAKE) zlib
	+$(MAKE) htslib
	+$(MAKE) all

# ==============================================================================
# 3. 业务目标构建流程 (make all)
# ==============================================================================
# 采用子 make 触发 $(TARGET_PATH)，确保无论是否加 -j，都严格先完成 check-env
.PHONY: all
all: check-env
	+$(MAKE) $(TARGET_PATH)

$(TARGET_PATH): $(OBJS) $(PREREQS)
	$(LINKER) -o $@ $(OBJS) \
	    $(LDFLAGS) $(TGT_LDFLAGS) \
	    $(LDLIBS) $(TGT_LDLIBS)

# ----------------------------------------------------------------------
# Third-party libraries
# ----------------------------------------------------------------------

ZLIBPREFIX := $(CURDIR)/../3rdparty/zlib-1.3.1/
ZZ         := $(CURDIR)/../3rdparty/zlib-1.3.1.tar.gz
ZLIB_URL   := https://zlib.net/fossils/zlib-1.3.1.tar.gz

.PHONY: zlib
zlib: $(ZLIBPREFIX)libz.a

# 1. 自动下载与 gzip 完整性校验规则
$(ZZ):
	@mkdir -p $(dir $@)
	@echo "==> Downloading $(notdir $@)..."
	@rm -f $@.tmp
	@wget --no-check-certificate -O $@.tmp $(ZLIB_URL)
	@echo "==> Verifying archive integrity..."
	@gzip -t $@.tmp || (echo "[ERROR] Downloaded archive is corrupted!" && rm -f $@.tmp && exit 1)
	@mv $@.tmp $@
	@echo "==> [OK] $(notdir $@) downloaded and verified."

# 2. 编译与安装规则
$(ZLIBPREFIX)libz.a: $(ZZ)
	@# 检查现有压缩包是否完整，若损坏或不完整则重新拉取
	@if ! gzip -t $(ZZ) >/dev/null 2>&1; then \
		echo "==> [WARN] $(ZZ) is corrupt or incomplete. Re-downloading..."; \
		rm -f $(ZZ); \
		$(MAKE) $(ZZ); \
	fi
	rm -rf $(ZLIBPREFIX)
	tar xzvf $(ZZ) -C $(CURDIR)/../3rdparty
	mkdir -p $(ZLIBPREFIX)build
	cd $(ZLIBPREFIX) && LDFLAGS="" ./configure --prefix=$(ZLIBPREFIX)build
	cd $(ZLIBPREFIX) && $(MAKE) && $(MAKE) install

HTSPREFIX := $(CURDIR)/../3rdparty/htslib-1.19.1/
HTSZ      := $(CURDIR)/../3rdparty/htslib-1.19.1.tar.bz2
HTS_URL   := https://github.com/samtools/htslib/releases/download/1.19.1/htslib-1.19.1.tar.bz2

.PHONY: htslib
htslib: $(HTSPREFIX)libhts.a

# 1. 自动下载与完整性校验规则
$(HTSZ):
	@mkdir -p $(dir $@)
	@echo "==> Downloading $(notdir $@)..."
	@rm -f $@.tmp
	@wget --no-check-certificate -O $@.tmp $(HTS_URL)
	@echo "==> Verifying archive integrity..."
	@bzip2 -t $@.tmp || (echo "[ERROR] Downloaded archive is corrupted!" && rm -f $@.tmp && exit 1)
	@mv $@.tmp $@
	@echo "==> [OK] $(notdir $@) downloaded and verified."

# 2. 编译安装规则
$(HTSPREFIX)libhts.a: $(HTSZ) $(ZLIBPREFIX)libz.a
	@# 检查现有压缩包是否完整，若被意外截断或损坏，则自动重新下载
	@if ! bzip2 -t $(HTSZ) >/dev/null 2>&1; then \
		echo "==> [WARN] $(HTSZ) is corrupt or incomplete. Re-downloading..."; \
		rm -f $(HTSZ); \
		$(MAKE) $(HTSZ); \
	fi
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
