#include "inference_worker.hpp"
#include "cuda_mem_alloc.hpp"
#include "program_info.hpp"

#include <cuda_fp16.h>

#include <mutex>
#include <sstream>

BEGIN_NAME_SPACE(__ns_5mc_call)

static std::mutex G_engine_create_context_mutex;

InferenceWorker::InferenceWorker(InferenceLogger* logger, nvinfer1::ICudaEngine* engine, 
    cudaStream_t* stream,
    void* context_device_memory,
    int64_t context_device_memory_size,
    const int thread_id, const int samples_per_batch, int kmer_size,
    void* host_features, void* host_logits,
    void* device_features, void* device_logits)
{
    const int features_per_base = EvalKmerFeaturesGenerator::EVAL_BASE_FEATURES;
    {
        std::lock_guard<std::mutex> __(G_engine_create_context_mutex);
        m_context = engine->createExecutionContext(nvinfer1::ExecutionContextAllocationStrategy::kUSER_MANAGED);
    }
    if (!m_context) HBN_ERR("Could not create execution context.");
    m_stream = stream;
    const char* input_name = engine->getIOTensorName(0);
    const char* output_name = engine->getIOTensorName(1);
    nvinfer1::Dims input_dims = engine->getTensorShape(input_name);
    hbn_assert(input_dims.d[1] == kmer_size);
    hbn_assert(input_dims.d[2] == features_per_base);
    if (input_dims.d[0] == -1) {
        m_context->setOptimizationProfileAsync(thread_id, *m_stream);
        m_context->setInputShape(input_name, nvinfer1::Dims3{samples_per_batch, kmer_size, features_per_base});
    }
    int64_t required = engine->getDeviceMemorySizeV2();
    if (required > context_device_memory_size) {
        HBN_ERR("TensorRT context memory too small: required %lld, available %lld",
            static_cast<long long>(required), static_cast<long long>(context_device_memory_size));
    }
    m_context->setDeviceMemoryV2(context_device_memory, context_device_memory_size);

    b_features_per_batch = samples_per_batch * kmer_size * features_per_base;
    b_logits_per_batch = samples_per_batch * 2;
    b_host_features = host_features;
    b_device_features = device_features;
    b_host_logits = host_logits;
    b_device_logits = device_logits;

    m_context->setTensorAddress(input_name, b_device_features);
    m_context->setTensorAddress(output_name, b_device_logits);
}

InferenceWorker::~InferenceWorker()
{
    delete m_context;
}

void InferenceWorker::inference(float* host_features, float* host_logits)
{
    __half* hf = reinterpret_cast<__half*>(b_host_features);
    for (size_t i = 0; i < b_features_per_batch; ++i) {
        hf[i] = __float2half(host_features[i]);
    }
    cudaMemcpyAsync(b_device_features, b_host_features, b_features_per_batch * sizeof(__half),
        cudaMemcpyHostToDevice, *m_stream);
    if (!m_context->enqueueV3(*m_stream)) {
        HBN_ERR("enqueueV3 failed");
    }
    cudaMemcpyAsync(b_host_logits, b_device_logits, b_logits_per_batch * sizeof(__half),
        cudaMemcpyDeviceToHost, *m_stream);
    cudaStreamSynchronize(*m_stream);
    __half* hl = reinterpret_cast<__half*>(b_host_logits);
    for (size_t i = 0; i < b_logits_per_batch; ++i) {
        host_logits[i] = __half2float(hl[i]);
    }
}

BatchFeatures::BatchFeatures(InferenceLogger* logger, int thread_id, nvinfer1::ICudaEngine* engine, 
    cudaStream_t* stream,
    void* context_device_memory,
    int64_t context_device_memory_size,
    int samples_per_batch, int kmer_size, std::vector<MolMethyCall>* predicted_samples,
    void* host_features, void* host_logits,
    void* device_features, void* device_logits)
{
    int features_per_base = EvalKmerFeaturesGenerator::EVAL_BASE_FEATURES;
    size_t feature_bytes = samples_per_batch * kmer_size * features_per_base * sizeof(float);
    size_t logit_bytes = samples_per_batch * 2 * sizeof(float);

    cuda_malloc_host_safe(reinterpret_cast<void**>(&b_host_features), feature_bytes);
    b_next_host_sample_features = b_host_features;
    cuda_malloc_host_safe(reinterpret_cast<void**>(&b_host_logits), logit_bytes);
    b_num_samples = 0;
    b_features_per_sample = kmer_size * features_per_base;
    b_samples_per_batch = samples_per_batch;
    b_samples = new MolMethyCall[b_samples_per_batch];
    m_predicted_samples = predicted_samples;

    m_worker = new InferenceWorker(logger, engine, stream, 
        context_device_memory, context_device_memory_size,
        thread_id, samples_per_batch, kmer_size,
        host_features, host_logits, device_features, device_logits);
    m_num_samples = 0;
    m_kmer_size = kmer_size;
}

BatchFeatures::~BatchFeatures()
{
    cudaFreeHost(b_host_features);
    cudaFreeHost(b_host_logits);
    delete[] b_samples;
    delete m_worker;
}

void BatchFeatures::x_reset_batch_info()
{
    b_next_host_sample_features = b_host_features;
    b_num_samples = 0;
}

bool BatchFeatures::x_extract_next_batch_features(int qid, EvalKmerFeaturesGenerator* ekfg)
{
    while (b_num_samples < b_samples_per_batch) {
        MolMethyCall& m = b_samples[b_num_samples];
        m.qid = qid;
        int strand = 0;
        hbn_assert(b_host_features);
        hbn_assert(b_next_host_sample_features);
        if (!ekfg->get_next_sample_features(m_kmer_size, b_next_host_sample_features, m.qoff, strand)) break;
        m.strand = strand;
        b_next_host_sample_features += b_features_per_sample;
        ++b_num_samples;
    }
    return b_num_samples == b_samples_per_batch;
}

void BatchFeatures::x_logit_to_scaled_probs()
{
    for (int i = 0; i < b_num_samples; ++i) {
        float logit0 = b_host_logits[i * 2 + 0];
        float logit1 = b_host_logits[i * 2 + 1];
        float max_logit = std::max(logit0, logit1);
        float exp0 = std::exp(logit0 - max_logit);
        float exp1 = std::exp(logit1 - max_logit);
        float sum = exp0 + exp1;
        float p1 = exp1 / sum;
        int v = 255 * p1;
        if (v > 255) v = 255;
        b_samples[i].scaled_prob = v;
    }
}

void BatchFeatures::x_export_and_reset_batch_samples()
{
    m_predicted_samples->insert(m_predicted_samples->end(), b_samples, b_samples + b_num_samples);
    m_num_samples += b_num_samples;
    x_reset_batch_info();
}

void BatchFeatures::predict_current_batch()
{
    if (!b_num_samples) return;
    m_worker->inference(b_host_features, b_host_logits);
    x_logit_to_scaled_probs();
    x_export_and_reset_batch_samples();
}

void BatchFeatures::predict_one_read(int qid, EvalKmerFeaturesGenerator* ekfg)
{
    while (x_extract_next_batch_features(qid, ekfg)) {
        predict_current_batch();
    }
}

static void
add_cmd_to_sam_hdr(int argc, char* argv[], sam_hdr_t* hdr)
{
    std::ostringstream os;
    os << "@PG"
       << "\tID:" << HBN_PACKAGE_NAME
       << "\tPN:" << HBN_PACKAGE_NAME
       << "\tVN:" << HBN_PACKAGE_VERSION
       << "\tCL:";

    os << argv[0];
    for (int i = 1; i < argc; ++i) os << ' ' << argv[i];
    os << '\n';

    std::string cmd = os.str();
    sam_hdr_add_lines(hdr, cmd.c_str(), cmd.size());
}

InferenceThreadWorkData::InferenceThreadWorkData(InferenceLogger* logger, 
    ModOptions* options, int argc, char* argv[])
{
    M_options = options;
    M_sam = new SAM_Batch(options->bam_path.c_str(), options->read_batch_size);

    sam_hdr_t* hdr_in = M_sam->sam_hdr();
    sam_hdr_t* hdr_out = sam_hdr_dup(hdr_in);
    M_out = sam_open(options->mod_bam_path.c_str(), "wb");
	hts_set_threads(M_out, 8);
	hts_set_cache_size(M_out, 100000000);
    add_cmd_to_sam_hdr(argc, argv, hdr_out);
    if (sam_hdr_write(M_out, hdr_out)) HBN_ERR("Could not write BAM header to %s", options->mod_bam_path);
    sam_hdr_destroy(hdr_out);

    M_batch_cpg_samples = 0;
    M_batch_chg_samples = 0;
    M_batch_chh_samples = 0;

    A_cpg_samples = 0;
    A_chg_samples = 0;
    A_chh_samples = 0;
    A_num_reads = 0;
    A_num_bases = 0;

    M_runtime = nvinfer1::createInferRuntime(*logger);
    if (!M_runtime) HBN_ERR("Failed to create TensorRT runtime");

    M_cpg_engine = nullptr;
    M_cpg_kmer = 0;
    char path[HBN_MAX_PATH_LEN];
    if (options->enable_cpg) {
        snprintf(path, HBN_MAX_PATH_LEN, "%s/CpG.onnx", options->model_dir.c_str());
        M_cpg_engine = get_engine(logger, M_runtime, path, options->num_threads,
            options->cpg_sample_batch_size, M_cpg_kmer);
    }
    M_chg_engine = nullptr;
    M_chg_kmer = 0;
    if (options->enable_chg) {
        snprintf(path, HBN_MAX_PATH_LEN, "%s/CHG.onnx", options->model_dir.c_str());
        M_chg_engine = get_engine(logger, M_runtime, path, options->num_threads,
            options->chg_sample_batch_size, M_chg_kmer);
    }
    M_chh_engine = nullptr;
    M_chh_kmer = 0;
    if (options->enable_chh) {
        snprintf(path, HBN_MAX_PATH_LEN, "%s/CHH.onnx", options->model_dir.c_str());
        M_chh_engine = get_engine(logger, M_runtime, path, options->num_threads,
            options->chh_sample_batch_size, M_chh_kmer);
    }
}

MethylationPredictor::~MethylationPredictor()
{
    if (m_stream) cudaStreamSynchronize(m_stream);

    {
        std::lock_guard<std::mutex> __(G_engine_create_context_mutex);
        if (m_cpg_batch) { delete m_cpg_batch; m_cpg_batch = nullptr; }
        if (m_chg_batch) { delete m_chg_batch; m_chg_batch = nullptr; }
        if (m_chh_batch) { delete m_chh_batch; m_chh_batch = nullptr; }
    }

    if (m_context_device_memory) {
        cudaFree(m_context_device_memory);
        m_context_device_memory = nullptr;
    }

    cudaFreeHost(m_host_features);
    cudaFreeHost(m_host_logits);
    cudaFree(m_device_features);
    cudaFree(m_device_logits);
    delete m_ekfg;
    cudaStreamDestroy(m_stream);
}

void MethylationPredictor::predicut_current_batch()
{
    if (m_cpg_batch) m_cpg_batch->predict_current_batch();
    if (m_chg_batch) m_chg_batch->predict_current_batch();
    if (m_chh_batch) m_chh_batch->predict_current_batch();
}

MethylationPredictor::MethylationPredictor(InferenceLogger* logger, const int thread_id,
        nvinfer1::ICudaEngine* cpg_engine, int cpg_kmer_size, const int cpg_samples_per_batch, 
        nvinfer1::ICudaEngine* chg_engine, int chg_kmer_size, const int chg_samples_per_batch, 
        nvinfer1::ICudaEngine* chh_engine, int chh_kmer_size, const int chh_samples_per_batch)
{
    cudaStreamCreate(&m_stream);

    alloc_inference_mem(cpg_kmer_size, cpg_samples_per_batch, 
        chg_kmer_size, chg_samples_per_batch, 
        chh_kmer_size, chh_samples_per_batch,
        EvalKmerFeaturesGenerator::EVAL_BASE_FEATURES,
        &m_host_features, &m_host_logits, &m_device_features, &m_device_logits);

    int64_t cpg_context_bytes = cpg_engine ? cpg_engine->getDeviceMemorySizeV2() : 0;
    int64_t chg_context_bytes = chg_engine ? chg_engine->getDeviceMemorySizeV2() : 0;
    int64_t chh_context_bytes = chh_engine ? chh_engine->getDeviceMemorySizeV2() : 0;
    m_context_device_memory_size = std::max({ cpg_context_bytes, chg_context_bytes, chh_context_bytes });
    m_context_device_memory = nullptr;
    if (m_context_device_memory_size > 0) {
        cudaError_t e = cudaMalloc(
            &m_context_device_memory,
            static_cast<size_t>(m_context_device_memory_size));
        if (e != cudaSuccess) {
            HBN_ERR( "cudaMalloc TensorRT context memory failed: %s",
            cudaGetErrorString(e));
        }
    }

    m_cpg_batch = cpg_engine
        ? new BatchFeatures(logger, thread_id, cpg_engine, &m_stream, 
            m_context_device_memory, m_context_device_memory_size,
            cpg_samples_per_batch, cpg_kmer_size,
            &m_predicted_samples, m_host_features, m_host_logits, m_device_features, m_device_logits)
        : nullptr;
    m_chg_batch = chg_engine
        ? new BatchFeatures(logger, thread_id, chg_engine, &m_stream, 
            m_context_device_memory, m_context_device_memory_size,
            chg_samples_per_batch, chg_kmer_size,
            &m_predicted_samples, m_host_features, m_host_logits, m_device_features, m_device_logits)
        : nullptr;
    m_chh_batch = chh_engine
        ? new BatchFeatures(logger, thread_id, chh_engine, &m_stream, 
            m_context_device_memory, m_context_device_memory_size,
            chh_samples_per_batch, chh_kmer_size,
            &m_predicted_samples, m_host_features, m_host_logits, m_device_features, m_device_logits)
        : nullptr;

    m_ekfg = new EvalKmerFeaturesGenerator();
}

void MethylationPredictor::predict_one_read(int qid, bam1_t* bam)
{
    if (!m_ekfg->init(bam)) return;
    if (m_cpg_batch) {
        m_ekfg->extract_cpg_samples();
        m_cpg_batch->predict_one_read(qid, m_ekfg);
    }
    if (m_chg_batch) {
        m_ekfg->extract_chg_samples();
        m_chg_batch->predict_one_read(qid, m_ekfg);
    }
    if (m_chh_batch) {
        m_ekfg->extract_chh_samples();
        m_chh_batch->predict_one_read(qid, m_ekfg);
    }
}

END_NAME_SPACE(__ns_5mc_call)
