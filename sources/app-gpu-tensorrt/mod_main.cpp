#include <common/pdqsort.h>
#include <common/bam_mod_tags.hpp>
#include "inference_worker.hpp"
#include "program_info.hpp"

#include <map>
#include <set>

BEGIN_NAME_SPACE(__ns_5mc_call)

static InferenceLogger glogger;

static int G_total_bam = 0;
static int G_fail_bam = 0;
static std::mutex G_bam_mutex;

static void
fill_skipped_tags(std::set<int>& skipped_tags)
{
    int t0, t1, tx;

    t0 = 'f';
    t1 = 'p';
    tx = (t0 << 8) | t1;
    skipped_tags.insert(tx);

    t0 = 'r';
    t1 = 'p';
    tx = (t0 << 8) | t1;
    skipped_tags.insert(tx);

    t0 = 'f';
    t1 = 'i';
    tx = (t0 << 8) | t1;
    skipped_tags.insert(tx);

    t0 = 'r';
    t1 = 'i';
    tx = (t0 << 8) | t1;
    skipped_tags.insert(tx);
}

void cpu_producer_thread(int thread_id, InferenceThreadWorkData* data) 
{
    ModOptions* options = data->M_options;
    std::vector<std::pair<int, bam1_t*>> processed_bams;
    std::set<int> skipped_bam_tags; if (!options->keep_kinetics) fill_skipped_tags(skipped_bam_tags);
    MethylationPredictor predictor(&glogger, thread_id, 
        data->M_cpg_engine, data->M_cpg_kmer, options->cpg_sample_batch_size,
        data->M_chg_engine, data->M_chg_kmer, options->chg_sample_batch_size,
        data->M_chh_engine, data->M_chh_kmer, options->chh_sample_batch_size);

    while (1) {
        int read_id;
        bam1_t* bam = bam_init1();
        if (!data->get_next_sam(read_id, bam)) {
            bam_destroy1(bam);
            break;
        }
        //HBN_LOG("mod call bam %d:%s:%d", read_id, bam_get_qname(bam), bam->core.l_qseq);
        if (((read_id+1) % 1000) == 0) HBN_LOG("%d\t%10d reads processed", thread_id, read_id+1);
        if (bam->core.l_qseq < options->min_read_size) {
            processed_bams.emplace_back(read_id, bam);
            continue;
        }

        predictor.predict_one_read(read_id, bam);
        processed_bams.emplace_back(read_id, bam);
    }
    predictor.predicut_current_batch();
    if (processed_bams.empty()) return;

    MolMethyCall* SA = predictor.m_predicted_samples.data();
    size_t SC = predictor.m_predicted_samples.size();
    if (SC > 1) pdqsort(SA, SA + SC, [](const MolMethyCall& x, const MolMethyCall& y) { return x.qid < y.qid; });
    std::map<int, std::pair<size_t, size_t>> bam_samples;
    size_t i = 0;
    while (i < SC) {
        size_t j = i + 1;
        while (j < SC && SA[i].qid == SA[j].qid) ++j;
        bam_samples[SA[i].qid] = std::pair<size_t, size_t>(i, j);
        i = j;
    }
    ns_bam_mod_tag::ReadModifications mods;
    std::vector<ns_bam_mod_tag::ModifiedBaseCall> fwd_calls, rev_calls;
    for (auto& bi : processed_bams) {
        int read_id = bi.first;
        bam1_t* bam = bi.second;
        auto iter = bam_samples.find(read_id);
        fwd_calls.clear();
        rev_calls.clear();
        if (iter != bam_samples.end()) {
            size_t s = iter->second.first;
            size_t e = iter->second.second;
            ns_bam_mod_tag::ModifiedBaseCall MBC;
            for (size_t k = s; k < e; ++k) {
                MBC.read_pos = SA[k].qoff;
                MBC.scaled_prob = SA[k].scaled_prob;
                if (SA[k].strand == FWD) {
                    fwd_calls.push_back(MBC);
                } else {
                    rev_calls.push_back(MBC);
                }
            }
            if (fwd_calls.size() > 1)
            pdqsort(fwd_calls.begin(), fwd_calls.end(), [](const ns_bam_mod_tag::ModifiedBaseCall& x, const ns_bam_mod_tag::ModifiedBaseCall& y) {
                return x.read_pos < y.read_pos;
            });
            if (rev_calls.size() > 1)
            pdqsort(rev_calls.begin(), rev_calls.end(), [](const ns_bam_mod_tag::ModifiedBaseCall& x, const ns_bam_mod_tag::ModifiedBaseCall& y) {
                return x.read_pos < y.read_pos;
            });            
        }
        ns_bam_mod_tag::parse_mm_and_ml_tags(bam, mods);
        {
            ns_bam_mod_tag::ModificationGroup *fwd_5mc = nullptr, *rev_5mc = nullptr;
            ns_bam_mod_tag::find_or_add_5mc_tags(mods, fwd_5mc, rev_5mc);
            fwd_5mc->status_flag = '\0';
            rev_5mc->status_flag = '\0';
            fwd_5mc->calls = fwd_calls;
            rev_5mc->calls = rev_calls;
        }
        ns_bam_mod_tag::build_one_mod_bam(bam, skipped_bam_tags, mods);
    }
    data->add_mod_bams(processed_bams.data(), processed_bams.size(), 
        predictor.m_cpg_batch ? predictor.m_cpg_batch->m_num_samples : 0,
        predictor.m_chg_batch ? predictor.m_chg_batch->m_num_samples : 0,
        predictor.m_chh_batch ? predictor.m_chh_batch->m_num_samples : 0);
}

namespace {
    struct AutoEnableCUDALazyLoading {
        AutoEnableCUDALazyLoading() {
            setenv("CUDA_MODULE_LOADING", "LAZY", 1);
        }
    };
    // 静态全局变量，在 main() 执行前就会调用构造函数
    static AutoEnableCUDALazyLoading g_enable_lazy_loading;
}

int mod_call_main(int argc, char** argv) 
{
    ModOptions options;
    if (!options.parse(argc, argv)) {
        options.dump_usage(argc, argv);
        return 1;
    }
    cudaSetDevice(0);
    dump_system_info();
    options.dump_parameters();
    HbnProgramInfo hpi(HBN_PACKAGE_NAME, nullptr);
    
    fprintf(stderr, "\n\n***** NOTE:\n");
    fprintf(stderr, "  Using too many CPU threads may cause CUDA out of memory.\n");
    fprintf(stderr, "  If that happens, please reduce the number of CPU threads (using -t option)\n");
    fprintf(stderr, "  Current CPU threads used: %d\n\n", options.num_threads);

    InferenceThreadWorkData data(&glogger, &options, argc, argv);
    size_t bam_batch_idx = 0;
    while (data.reset_batch_read_idx()) {
        HBN_LOG("BAM Batch %zu", bam_batch_idx++);
        std::vector<std::thread> cpu_workers;
        for (int i = 0; i < options.num_threads; ++i) {
            cpu_workers.emplace_back(cpu_producer_thread, i, &data);
        }
        for (auto& t : cpu_workers) {
            if (t.joinable()) t.join();
        }
        data.save_mod_bam();
    }

    return 0;
}

END_NAME_SPACE(__ns_5mc_call)

int mod_call_main(int argc, char** argv)
{
    return __ns_5mc_call::mod_call_main(argc, argv);
}