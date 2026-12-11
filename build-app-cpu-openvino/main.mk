# ================================================================
# Target
# ================================================================

TARGET := hifimeth


# ================================================================
# Application source directory
# ================================================================

COMMON_DIR := ../sources/common
APP_DIR    := ../sources/app-cpu-openvino

SOURCES := \
        $(COMMON_DIR)/5mc_motifs.cpp \
        $(COMMON_DIR)/bam_info.cpp \
        $(COMMON_DIR)/bam_mod_tags.cpp \
        $(COMMON_DIR)/chg_collapse.cpp \
        $(COMMON_DIR)/chg_cov_to_bed.cpp \
        $(COMMON_DIR)/chh_cov_to_bed.cpp \
        $(COMMON_DIR)/cpg_collapse.cpp \
        $(COMMON_DIR)/cpg_cov_to_bed.cpp \
        $(COMMON_DIR)/eval_kmer_features.cpp \
        $(COMMON_DIR)/eval.cpp \
        $(COMMON_DIR)/get_core_count.cpp \
        $(COMMON_DIR)/getMemorySize.c \
        $(COMMON_DIR)/getRSS.c \
        $(COMMON_DIR)/hbn_aux.cpp \
        $(COMMON_DIR)/hbn_seqdb.cpp \
        $(COMMON_DIR)/line_reader.cpp \
        $(COMMON_DIR)/pileup_correlation.cpp \
        $(COMMON_DIR)/pileup_intersect.cpp \
        $(COMMON_DIR)/pileup_subsample.cpp \
        $(COMMON_DIR)/pileup.cpp \
        $(COMMON_DIR)/remove_bam_tags.cpp \
        $(COMMON_DIR)/spookyhash.c \
        $(COMMON_DIR)/subsample_bam.cpp \
	\
	$(APP_DIR)/inference_worker.cpp \
	$(APP_DIR)/main.cpp \
	$(APP_DIR)/mod_main.cpp \
	$(APP_DIR)/mod_options.cpp \
	$(APP_DIR)/program_info.cpp


# ================================================================
# Include directories
# ================================================================

SRC_INCDIRS := ../sources
