#include "inference_worker.hpp"
#include "program_info.hpp"

#include <mutex>
#include <sstream>

BEGIN_NAME_SPACE(__ns_5mc_call)

ModBatch::ModBatch(int _kmer_size,
        int _features_per_base,
        int _samples_per_batch,
        std::vector<MolMethyCall>* _samples,
        ov::CompiledModel compiled_model)
{
    input_type = compiled_model.input().get_element_type();
    output_type = compiled_model.output().get_element_type();

    kmer_size = _kmer_size;
    features_per_base = _features_per_base;
    features_per_sample = kmer_size * features_per_base;
    samples_per_batch = _samples_per_batch;
        
    num_samples = 0;
    int features_per_batch = samples_per_batch * features_per_sample;
    batch_features = (float*)calloc(features_per_batch, sizeof(float));
    current_features = batch_features;

    batch_samples = (MolMethyCall*)calloc(samples_per_batch, sizeof(MolMethyCall));
    samples = _samples;

    ov::Shape input_shape = { (size_t)samples_per_batch, (size_t)kmer_size, (size_t)features_per_base };  
    infer_request = compiled_model.create_infer_request();
    if (input_type == ov::element::f32) {
        ov::Tensor input_tensor(ov::element::f32, input_shape, batch_features);
        infer_request.set_input_tensor(0, input_tensor);
    } else {
        ov::Tensor input_tensor(ov::element::f16, input_shape);
        infer_request.set_input_tensor(0, input_tensor);
    }

    total_samples = 0;
}

ModBatch::~ModBatch()
{
    free(batch_features);
    free(batch_samples);
}

static inline uint8_t
s_two_logits_to_scaled_prob(float v0, float v1)
{
    const float max_v = std::max(v0, v1);
    const float exp0 = std::exp(v0 - max_v);
    const float exp1 = std::exp(v1 - max_v);
    const float p1 = exp1 / (exp0 + exp1);
    int v = static_cast<int>(256.0f * p1);

    if (v > 255) v = 255;
    if (v < 0)   v = 0;

    return static_cast<uint8_t>(v);
}

static void
s_logits_to_methy_probs(
    ov::Tensor& output_tensor,
    size_t batch_size,
    MolMethyCall* calls)
{
    const ov::element::Type type = output_tensor.get_element_type();

    if (type == ov::element::f32) {
        const float* data = output_tensor.data<float>();
        for (size_t i = 0; i < batch_size; ++i) {
            const float* logits = data + i * 2;
            calls[i].scaled_prob = s_two_logits_to_scaled_prob(logits[0], logits[1]);
        }
        return;
    }

    if (type == ov::element::f16) {
        const ov::float16* data = output_tensor.data<ov::float16>();
        for (size_t i = 0; i < batch_size; ++i) {
            const ov::float16* logits = data + i * 2;
            /*
             * Convert FP16 logits to FP32 before softmax.
             */
            const float v0 = static_cast<float>(logits[0]);
            const float v1 = static_cast<float>(logits[1]);
            calls[i].scaled_prob = s_two_logits_to_scaled_prob(v0, v1);
        }
        return;
    }

    fprintf(stderr, "Unsupported output data type: %s\n", type.get_type_name().c_str());
    abort();
}

void ModBatch::predict_current_batch()
{
    if (num_samples == 0) return;

    if (input_type == ov::element::f16) {
        ov::Tensor input_tensor = infer_request.get_input_tensor(0);
        ov::float16* dst = input_tensor.data<ov::float16>();
        const size_t num_features = static_cast<size_t>(num_samples)
            * static_cast<size_t>(features_per_sample);
        for (size_t i = 0; i < num_features; ++i) dst[i] = ov::float16(batch_features[i]);
    }

    infer_request.infer();
    ov::Tensor output_tensor = infer_request.get_output_tensor(0);
    s_logits_to_methy_probs(output_tensor, num_samples, batch_samples);

    samples->insert(samples->end(), batch_samples, batch_samples + num_samples);
    total_samples += num_samples;
    num_samples = 0;
    current_features = batch_features;    
}

void ModBatch::predict_one_read(const int qid, EvalKmerFeaturesGenerator* ekfg) {
    int qoff;
    int strand;
    while (ekfg->get_next_sample_features(kmer_size, current_features, qoff, strand)) {
        MolMethyCall* p = batch_samples + num_samples;
        p->qid = qid;
        p->qoff = qoff;
        p->strand = strand;
        p->scaled_prob = 0;

        ++num_samples;
        current_features += features_per_sample;

        if (num_samples == samples_per_batch) predict_current_batch();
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

InferenceThreadWorkData::InferenceThreadWorkData(ModOptions* options, int argc, char* argv[])
{
    M_options = options;
    M_sam = new SAM_Batch(options->bam_path.c_str(), options->read_batch_size);
    M_models = new ModModels(options);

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
}

MethylationPredictor::~MethylationPredictor()
{
    {
        if (m_cpg_batch) { delete m_cpg_batch; m_cpg_batch = nullptr; }
        if (m_chg_batch) { delete m_chg_batch; m_chg_batch = nullptr; }
        if (m_chh_batch) { delete m_chh_batch; m_chh_batch = nullptr; }
    }

    delete m_ekfg;
}

void MethylationPredictor::predicut_current_batch()
{
    if (m_cpg_batch) m_cpg_batch->predict_current_batch();
    if (m_chg_batch) m_chg_batch->predict_current_batch();
    if (m_chh_batch) m_chh_batch->predict_current_batch();
}

MethylationPredictor::MethylationPredictor(ModModels* models)
{
    m_models = models;

    m_cpg_batch = models->mod_params.disable_cpg
        ? nullptr
        : new ModBatch(models->mod_params.cpg_kmer_size,
            models->mod_params.cpg_features_per_base,
            models->mod_params.cpg_batch_size,
            &m_predicted_samples,
            models->cpg_compiled_model);
    
    m_chg_batch = models->mod_params.disable_chg
        ? nullptr
        : new ModBatch(models->mod_params.chg_kmer_size,
            models->mod_params.chg_features_per_base,
            models->mod_params.chg_batch_size,
            &m_predicted_samples,
            models->chg_compiled_model);
    
    m_chh_batch = models->mod_params.disable_chh
        ? nullptr
        : new ModBatch(models->mod_params.chh_kmer_size,
            models->mod_params.chh_features_per_base,
            models->mod_params.chh_batch_size,
            &m_predicted_samples,
            models->chh_compiled_model);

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