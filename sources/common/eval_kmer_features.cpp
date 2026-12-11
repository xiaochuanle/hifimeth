#include "eval_kmer_features.hpp"

#include "5mc_motifs.hpp"

#include <vector>
#include <algorithm>
#include <cmath>

BEGIN_NAME_SPACE(__ns_5mc_call)

static void
s_extract_kmer_features(BamQuerySequence& query,
    BamKinetics& kinetics,
    const int kmer_size,
    const int fwd_offset,
    int& strand,
    float* features)
{
    constexpr int base_features = EvalKmerFeaturesGenerator::EVAL_BASE_FEATURES;
    const int features_per_kmer = kmer_size * base_features;
    constexpr int NA_SIZE = EvalKmerFeaturesGenerator::NA_SIZE;
    auto ONE_HOT_ENCODING = EvalKmerFeaturesGenerator::ONE_HOT_ENCODING;

    const u8* seq;
    int offset;
    const float *x_ipd, *y_ipd, *x_pw, *y_pw;
    if (query.fwd_qs[fwd_offset] == 1) {
        seq = query.fwd_qs;
        offset = fwd_offset;
        strand = FWD;
        kinetics.extract_kinetics(x_ipd, y_ipd, x_pw, y_pw);
    } else {
        hbn_assert(query.fwd_qs[fwd_offset] == 2);
        seq = query.rev_qs;
        offset = query.size - 1 - fwd_offset;
        strand = REV;
        hbn_assert(seq[offset] == 1);
        kinetics.extract_kinetics(y_ipd, x_ipd, y_pw, x_pw);
    }
    const int HK = kmer_size / 2;
    const int qfrom = (offset >= HK) ? offset - HK : 0;
    const int qto = (offset + HK + 1 <= query.size) ? offset + HK + 1 : query.size;
    int fi = (HK > offset) ? (HK - offset) * base_features : 0;
    std::fill(features, features + features_per_kmer, 0.0f);

    for (int i = qfrom; i < qto; ++i) {
        u8 base = seq[i];
        for (int k = 0; k < NA_SIZE; ++k) features[fi++] = ONE_HOT_ENCODING[base][k];

        float v;
        v = x_ipd[i];
        features[fi++] = v;

        v = x_pw[i];
        features[fi++] = v;

        v = y_ipd[query.size - 1 - i];
        features[fi++] = v;

        v = y_pw[query.size - 1 - i];
        features[fi++] = v;
    }
}

void EvalKmerFeaturesGenerator::extract_chh_samples()
{
    _sample_offsets.clear();
    extract_chh_sites(M_query.fwd_rqs, M_query.size, _sample_offsets);

    M_sample_offsets = _sample_offsets.data();
    M_num_samples = _sample_offsets.size();
    M_sample_idx = 0;
}

void EvalKmerFeaturesGenerator::extract_cpg_samples()
{
    _sample_offsets.clear();

    for (int i = 0; i <= M_query.size - 2; ++i) {
        if (M_query.fwd_rqs[i] == 'C' && M_query.fwd_rqs[i+1] == 'G') {
            _sample_offsets.push_back(i);
            _sample_offsets.push_back(i+1);
        }
    }

    M_sample_offsets = _sample_offsets.data();
    M_num_samples = _sample_offsets.size();
    M_sample_idx = 0;
}

void EvalKmerFeaturesGenerator::extract_chg_samples()
{
    _sample_offsets.clear();
    extract_chg_sites(M_query.fwd_rqs, M_query.size, _sample_offsets);

    M_sample_offsets = _sample_offsets.data();
    M_num_samples = _sample_offsets.size();
    M_sample_idx = 0;
}

bool EvalKmerFeaturesGenerator::get_next_sample_features(const int kmer_size, float* features, int& offset, int& strand)
{
    if (M_sample_idx >= M_num_samples) return false;
    offset = M_sample_offsets[M_sample_idx++];
    s_extract_kmer_features(M_query, M_kinetics, kmer_size, offset, strand, features);
    return true;
}

END_NAME_SPACE(__ns_5mc_call)