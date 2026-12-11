#pragma once

#include "bam_info.hpp"
#include "hbn_seqdb.hpp"

#include <vector>

BEGIN_NAME_SPACE(__ns_5mc_call)

struct MolMethyCall
{
    int qid;
    int qoff;
    uint8_t strand;
    uint8_t scaled_prob;
};

class EvalKmerFeaturesGenerator
{
public:
    EvalKmerFeaturesGenerator()
    {
    }

    ~EvalKmerFeaturesGenerator()
    {
    }

    bool init(bam1_t* bam) 
    {
        if (!M_query.init(bam)) return false;
        if (!M_kinetics.init(bam)) return false;
        return true;
    }

    void extract_chh_samples();
    void extract_cpg_samples();
    void extract_chg_samples();
    bool get_next_sample_features(const int kmer_size, float* features, int& offset, int& strand);

public:
    inline static constexpr int EVAL_BASE_FEATURES = 8;
    inline static constexpr int NA_SIZE = 4;
    inline static constexpr int ONE_HOT_ENCODING[NA_SIZE][NA_SIZE] = {
        { 1, 0, 0, 0 },
        { 0, 1, 0, 0 },
        { 0, 0, 1, 0 },
        { 0, 0, 0, 1 }
    };

public:

    BamQuerySequence            M_query;
    BamKinetics                 M_kinetics;

    std::vector<int>            _sample_offsets;
    int*                        M_sample_offsets;
    int                         M_num_samples;
    int                         M_sample_idx;
};

END_NAME_SPACE(__ns_5mc_call)