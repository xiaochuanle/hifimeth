#pragma once

#include <common/hbn_aux.hpp>

BEGIN_NAME_SPACE(__ns_5mc_call)

struct ModOptions 
{
    int min_read_size;
    int read_batch_size;
    bool keep_kinetics;
    int num_threads;

    std::string model_dir;
    int cpg_sample_batch_size;
    int chg_sample_batch_size;
    int chh_sample_batch_size;
    bool enable_cpg;
    bool enable_chg;
    bool enable_chh;
    std::string bam_path;
    std::string mod_bam_path;

    ModOptions();
    bool parse(int argc, char* argv[]);
    void dump_usage(int argc, char* argv[]);
    void dump_parameters();
};

struct ModParams
{
    bool disable_cpg;
    int cpg_kmer_size;
    int cpg_features_per_base;
    int cpg_batch_size;

    bool disable_chg;
    int chg_kmer_size;
    int chg_features_per_base;
    int chg_batch_size;

    bool disable_chh;
    int chh_kmer_size;
    int chh_features_per_base;
    int chh_batch_size;
};

void parse_context_list(const char* ctx_list,
                        bool& enable_cpg,
                        bool& enable_chg,
                        bool& enable_chh);

void print_model_paths(const char* model_dir,
                        bool& enable_cpg,
                        bool& enable_chg,
                        bool& enable_chh);

END_NAME_SPACE(__ns_5mc_call)