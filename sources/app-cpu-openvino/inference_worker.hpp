#pragma once

#include <common/eval_kmer_features.hpp>
#include <common/hbn_aux.hpp>
#include <common/sam_batch.hpp>
#include "mod_options.hpp"

#include <htslib/sam.h>
#include <openvino/openvino.hpp>

#include <algorithm>
#include <iostream>
#include <vector>
#include <queue>
#include <mutex>
#include <condition_variable>
#include <future>
#include <memory>
#include <atomic>
#include <thread>
#include <fstream>
#include <chrono>

BEGIN_NAME_SPACE(__ns_5mc_call)

struct ModBatch {
    int kmer_size;
    int features_per_base;
    int features_per_sample;
    int samples_per_batch;

    ov::element::Type input_type;
    ov::element::Type output_type;

    int num_samples;
    float* batch_features;
    float* current_features;
    MolMethyCall* batch_samples;

    size_t total_samples;

    std::vector<MolMethyCall>* samples;

    ov::InferRequest infer_request;

    ~ModBatch();

    ModBatch(int _kmer_size,
        int _features_per_base,
        int _samples_per_batch,
        std::vector<MolMethyCall>* _samples,
        ov::CompiledModel compiled_model);

    void predict_current_batch();

    void predict_one_read(int qid, EvalKmerFeaturesGenerator* ekfg);
};

struct ModModels {
    ModParams mod_params;

    ov::Core core;

    std::shared_ptr<ov::Model> cpg_model;
    ov::CompiledModel cpg_compiled_model;

    std::shared_ptr<ov::Model> chg_model;
    ov::CompiledModel chg_compiled_model;

    std::shared_ptr<ov::Model> chh_model;
    ov::CompiledModel chh_compiled_model;

    void s_load_one_model(const char* model_path,
        std::shared_ptr<ov::Model>& model,
        ov::CompiledModel& compiled_model,
        int& kmer_size,
        int& features_per_base,
        int& batch_size)
    {
        model = core.read_model(model_path);
        const auto& input_port = model->input();
        const auto& output_port = model->output();
        const ov::element::Type input_type = input_port.get_element_type();
        const ov::element::Type output_type = output_port.get_element_type();
        if (input_type != ov::element::f32 && input_type != ov::element::f16) {
            fprintf(stderr, 
                "ERROR: Unsupported model input data type: %s\n",
                input_type.get_type_name().c_str());
            fprintf(stderr, "  Only FP32 and FP16 model inputs are supported\n");
            abort();
        }
        if (output_type != ov::element::f32 && output_type != ov::element::f16) {
            fprintf(stderr, 
                "ERROR: Unsupported model output data type: %s\n",
                output_type.get_type_name().c_str());
            fprintf(stderr, "  Only FP32 and FP16 model outputs are supported\n");
            abort();
        }

        const ov::PartialShape& p_shape = input_port.get_partial_shape();
        if (p_shape.rank().get_length() != 3) {
            fprintf(stderr, "Ill-formated IR model: %s\n", model_path);
            fprintf(stderr, "  Model input rank must be 3 (Batch, Kmer, Features)\n");
            abort();
        }
        if (p_shape[1].is_dynamic() || p_shape[2].is_dynamic()) {
            fprintf(stderr, "Ill-formated IR model: %s\n", model_path);
            fprintf(stderr, "  Model Kmer or Feature dimension is dynamic, which is not supported.\n");
            abort();
        }
        if (p_shape[0].is_static()) {
            batch_size = p_shape[0].get_length();
        }
        kmer_size = p_shape[1].get_length();
        features_per_base = p_shape[2].get_length();

        fprintf(stderr, "######## PARAMS for model %s:\n", model_path);
        fprintf(stderr, "  INPUT TYPE: %s\n", input_type.get_type_name().c_str());
        fprintf(stderr, "  ## KMER: %d\n", kmer_size);
        fprintf(stderr, "  ## BASE_FEATURES: %d\n", features_per_base);
        fprintf(stderr, "  ## BATCH: %d\n", batch_size);

        model->reshape({batch_size, kmer_size, features_per_base });
        compiled_model = core.compile_model(model, "CPU", 
            ov::hint::performance_mode(ov::hint::PerformanceMode::THROUGHPUT));

        const ov::Shape output_shape = compiled_model.output().get_shape();
        if (output_shape.size() != 2 || output_shape[0] != static_cast<size_t>(batch_size) || output_shape[1] != 2) {
            fprintf(stderr, "ERROR: Model output shape must be [Batch, 2]\n");
            abort();
        }
    }

    ModModels(const ModOptions* options) {
        char path[HBN_MAX_PATH_LEN];

        mod_params.disable_cpg = true; 
        if (options->enable_cpg) {
            mod_params.disable_cpg = false;
            mod_params.cpg_batch_size = options->cpg_sample_batch_size;
            snprintf(path, HBN_MAX_PATH_LEN, "%s/CpG.onnx", options->model_dir.c_str());
            s_load_one_model(path, cpg_model, cpg_compiled_model, 
                mod_params.cpg_kmer_size, mod_params.cpg_features_per_base, mod_params.cpg_batch_size);
        }

        mod_params.disable_chg = true;
        if (options->enable_chg) {
            mod_params.disable_chg = false;
            mod_params.chg_batch_size = options->chg_sample_batch_size;
            snprintf(path, HBN_MAX_PATH_LEN, "%s/CHG.onnx", options->model_dir.c_str());
            s_load_one_model(path, chg_model, chg_compiled_model,
                mod_params.chg_kmer_size, mod_params.chg_features_per_base, mod_params.chg_batch_size);
        }

        mod_params.disable_chh = true;
        if (options->enable_chh) {
            mod_params.disable_chh = false;
            mod_params.chh_batch_size = options->chh_sample_batch_size;
            snprintf(path, HBN_MAX_PATH_LEN, "%s/CHH.onnx", options->model_dir.c_str());
            s_load_one_model(path, chh_model, chh_compiled_model,
                mod_params.chh_kmer_size, mod_params.chh_features_per_base, mod_params.chh_batch_size);
        }
    }
};

struct MethylationPredictor
{
public:
    MethylationPredictor(ModModels* models);

    ~MethylationPredictor();

    void predict_one_read(int qid, bam1_t* bam);

    void predicut_current_batch();

public:
    ModModels*      m_models;

    ModBatch*       m_cpg_batch;
    ModBatch*       m_chg_batch;
    ModBatch*       m_chh_batch;

    std::vector<MolMethyCall> 
                    m_predicted_samples;

    EvalKmerFeaturesGenerator* 
                    m_ekfg;
};

class InferenceThreadWorkData
{
public:
    InferenceThreadWorkData(ModOptions* options, int argc, char* argv[]);

    ~InferenceThreadWorkData()
    {
        delete M_sam;
        sam_close(M_out);
        delete M_models;

        HBN_LOG("***************************** Final sample stats:");
        std::string size = bytes_to_datasize(A_num_bases);        
        fprintf(stderr, "Reads: %zu\n", A_num_reads);
        fprintf(stderr, "Bases: %s\n", size.c_str());
        size = format_i64_with_commas(A_cpg_samples);
        fprintf(stderr, "CpG samples: %s\n", size.c_str());
        size = format_i64_with_commas(A_chg_samples);
        fprintf(stderr, "CHG samples: %s\n", size.c_str());
        size = format_i64_with_commas(A_chh_samples);
        fprintf(stderr, "CHH samples: %s\n", size.c_str());
    }

    bool get_next_sam(int& read_id, bam1_t* bam)
    {
        return M_sam->get_next_sam(read_id, bam);
    }

    bool reset_batch_read_idx()
    {
        return M_sam->reset_batch_read_idx();
    }

    void add_mod_bams(std::pair<int, bam1_t*>* A, int C, size_t cpg_samples, size_t chg_samples, size_t chh_samples)
    {
        std::lock_guard<std::mutex> __(M_out_mutex);
        M_bam_list.insert(M_bam_list.end(), A, A + C);
        M_batch_cpg_samples += cpg_samples;
        M_batch_chg_samples += chg_samples;
        M_batch_chh_samples += chh_samples;
    }

    void save_mod_bam()
    {
        HBN_LOG("Save %zu mod bams", M_bam_list.size());
        std::sort(M_bam_list.begin(), M_bam_list.end(), 
            [](const std::pair<int, bam1_t*>& x, const std::pair<int, bam1_t*>& y) { return x.first < y.first; });
        sam_hdr_t* hdr = M_sam->sam_hdr();
        size_t batch_bases = 0;
        for (auto& rdmod : M_bam_list) {
            batch_bases += rdmod.second->core.l_qseq;
            if (sam_write1(M_out, hdr, rdmod.second) < 0) {
                HBN_ERR("Could not write BAM record to file");
            }
            bam_destroy1(rdmod.second);
        }

        std::string size = bytes_to_datasize(batch_bases);        
        fprintf(stderr, "===========> sample stats:\n");
        fprintf(stderr, "Reads: %zu\n", M_bam_list.size());
        fprintf(stderr, "Bases: %s\n", size.c_str());
        size = format_i64_with_commas(M_batch_cpg_samples);
        fprintf(stderr, "CpG samples: %s\n", size.c_str());
        size = format_i64_with_commas(M_batch_chg_samples);
        fprintf(stderr, "CHG samples: %s\n", size.c_str());
        size = format_i64_with_commas(M_batch_chh_samples);
        fprintf(stderr, "CHH samples: %s\n", size.c_str());

        A_num_reads += M_bam_list.size();
        A_num_bases += batch_bases;
        A_cpg_samples += M_batch_cpg_samples;
        A_chg_samples += M_batch_chg_samples;
        A_chh_samples += M_batch_chh_samples;

        M_batch_cpg_samples = 0;
        M_batch_chg_samples = 0;
        M_batch_chh_samples = 0;
        M_bam_list.clear();
    }

public:
    ModOptions*                         M_options;
    SAM_Batch*                          M_sam;
    ModModels*                          M_models;

    size_t                              M_batch_cpg_samples;
    size_t                              M_batch_chg_samples;
    size_t                              M_batch_chh_samples;

    size_t                              A_cpg_samples;
    size_t                              A_chg_samples;
    size_t                              A_chh_samples;
    size_t                              A_num_reads;
    size_t                              A_num_bases;

    std::vector<std::pair<int, bam1_t*>> M_bam_list;
    std::mutex                          M_model_mutex;

    std::mutex                          M_out_mutex;
    samFile*                            M_out;
};

END_NAME_SPACE(__ns_5mc_call)