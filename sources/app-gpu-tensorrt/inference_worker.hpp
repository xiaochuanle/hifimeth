#pragma once

#include <common/eval_kmer_features.hpp>
#include <common/hbn_aux.hpp>
#include <common/sam_batch.hpp>
#include "build_engine.hpp"
#include "mod_options.hpp"

#include <htslib/sam.h>
#include <cuda_runtime.h>
#include <NvInfer.h>
#include <NvOnnxParser.h>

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

class InferenceWorker
{
public:
    InferenceWorker(InferenceLogger* logger, nvinfer1::ICudaEngine* engine, 
        cudaStream_t* stream,
        void* context_device_memory,
        int64_t context_device_memory_size,
        const int thread_id, const int samples_per_batch, int kmer_size,
        void* host_features, void* host_logits,
        void* device_features, void* device_logits);
    ~InferenceWorker();

    void inference(float* host_features, float* host_logits);

private:
    nvinfer1::IExecutionContext*    m_context;
    cudaStream_t*                   m_stream;
    void*                           b_host_features;
    void*                           b_device_features;
    std::size_t                     b_features_per_batch;
    void*                           b_host_logits;
    void*                           b_device_logits;
    std::size_t                     b_logits_per_batch;
};

struct BatchFeatures
{
    float* b_host_features;
    float* b_next_host_sample_features;
    float* b_host_logits;
    int b_num_samples;
    int b_features_per_sample;
    int b_samples_per_batch;
    MolMethyCall* b_samples;
    std::vector<MolMethyCall>* m_predicted_samples;
    InferenceWorker* m_worker;
    size_t m_num_samples;
    int m_kmer_size;

    BatchFeatures(InferenceLogger* logger, int thread_id, nvinfer1::ICudaEngine* engine, 
        cudaStream_t* stream, 
        void* context_device_memory,
        int64_t context_device_memory_size,
        int samples_per_batch, 
        int kmer_size, std::vector<MolMethyCall>* predicted_samples,
        void* host_features, void* host_logits,
        void* device_features, void* device_logits);
    ~BatchFeatures();

    void predict_one_read(int qid, EvalKmerFeaturesGenerator* ekfg);

    void predict_current_batch();

private:
    void x_reset_batch_info();
    bool x_extract_next_batch_features(int qid, EvalKmerFeaturesGenerator* ekfg);
    void x_logit_to_scaled_probs();
    void x_export_and_reset_batch_samples();
};

struct MethylationPredictor
{
public:
    MethylationPredictor(InferenceLogger* logger, const int thread_id,
        nvinfer1::ICudaEngine* cpg_engine, int cpg_kmer_size, const int cpg_samples_per_batch, 
        nvinfer1::ICudaEngine* chg_engine, int chg_kmer_size, const int chg_samples_per_batch, 
        nvinfer1::ICudaEngine* chh_engine, int chh_kmer_size, const int chh_samples_per_batch);

    ~MethylationPredictor();

    void predict_one_read(int qid, bam1_t* bam);

    void predicut_current_batch();

public:
    BatchFeatures*  m_cpg_batch;
    BatchFeatures*  m_chg_batch;
    BatchFeatures*  m_chh_batch;

    std::vector<MolMethyCall> 
                    m_predicted_samples;

    void*           m_host_features;
    void*           m_host_logits;
    void*           m_device_features;
    void*           m_device_logits;
    cudaStream_t    m_stream;
    void*           m_context_device_memory;
    int64_t         m_context_device_memory_size;

    EvalKmerFeaturesGenerator* 
                    m_ekfg;
};

class InferenceThreadWorkData
{
public:
    InferenceThreadWorkData(InferenceLogger* logger, ModOptions* options, int argc, char* argv[]);

    ~InferenceThreadWorkData()
    {
        delete M_sam;
        sam_close(M_out);
        delete M_cpg_engine;
        delete M_chg_engine;
        delete M_chh_engine;
        delete M_runtime;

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

    int                                 M_cpg_kmer;
    int                                 M_chg_kmer;
    int                                 M_chh_kmer;
    nvinfer1::IRuntime*                 M_runtime;
    nvinfer1::ICudaEngine*              M_cpg_engine;
    nvinfer1::ICudaEngine*              M_chg_engine;
    nvinfer1::ICudaEngine*              M_chh_engine;
};

END_NAME_SPACE(__ns_5mc_call)