#pragma once

#include <htslib/sam.h>
#include "hbn_aux.hpp"

#include <iostream>
#include <vector>
#include <string>
#include <sstream>
#include <cstdint>
#include <cctype>
#include <algorithm>
#include <set>

BEGIN_NAME_SPACE(ns_bam_mod_tag)

struct ModifiedBaseCall {
    /*
     * 0-based coordinate on the positive/original top strand.
     *
     * This coordinate is independent of BAM_FREVERSE.
     * It is NOT the 5'->3' coordinate of the reverse/opposite strand
     * and is NOT necessarily the index into bam_get_seq() when
     * BAM_FREVERSE is set.
     */
    int read_pos;

    /*
     * Quantized modification probability from ML, range 0..255.
     */
    uint8_t scaled_prob;
};

struct ModificationGroup {
    char canonical_base;   // 原始碱基: 'C', 'A', 'G', 'T' 等
    char strand;           // 链方向: '+' 或 '-'
    std::string mod_code;  // 修饰代码: 如 "m", "h", "a" 等
    char status_flag;      // 状态标志: '?', '.', 或 '\0'
    std::vector<ModifiedBaseCall> calls;
};

struct ReadModifications {
    std::vector<ModificationGroup> groups;
};

bool parse_mm_and_ml_tags(bam1_t* bam, ReadModifications& out_mods);

void build_one_mod_bam(bam1_t* bam, 
                       const std::set<int>& skipped_tags, 
                       const ReadModifications& read_mods);

void find_or_add_5mc_tags(ReadModifications& mods, 
                         ModificationGroup*& fwd_5mc, 
                         ModificationGroup*& rev_5mc);

void find_5mc_tags(ReadModifications& mods, 
                   ModificationGroup*& fwd_5mc, 
                   ModificationGroup*& rev_5mc);

void find_5mc_tags(const ReadModifications& mods, 
                   const ModificationGroup*& fwd_5mc, 
                   const ModificationGroup*& rev_5mc);

END_NAME_SPACE(ns_bam_mod_tag)