#include "arg_parse.hpp"
#include "bam_info.hpp"
#include "pdqsort.h"
#include "sam_batch.hpp"
#include "5mc_motifs.hpp"
#include "bam_mod_tags.hpp"
#include "line_reader.hpp"

#include <algorithm>
#include <mutex>
#include <sstream>
#include <vector>

namespace ns_read_level_eval_samples {

static constexpr size_t kTargetSamples = 100000;
static constexpr size_t kMinTargetSamples = 10000;

static constexpr int kMinMapQ = 20;
static constexpr double kMinPi = 95.0;
static constexpr int kNumThreads = 8;

static int G_Enable_CpG = 0;
static int G_Enable_CHG = 0;
static int G_Enable_CHH = 0;

struct ReadLevelEvalBismarkSite
{
    size_t* offsets;
    char* labels;

    ReadLevelEvalBismarkSite(sam_hdr_t* hdr) {
        const int num_chr = sam_hdr_nref(hdr);
        offsets = new size_t[num_chr];
        size_t num_bases = 0;
        for (int i = 0; i < num_chr; ++i) {
            offsets[i] = num_bases;
            num_bases += sam_hdr_tid2len(hdr, i);
        }
        labels = new char[num_bases];
        std::fill(labels, labels + num_bases, -1);
    }

    ~ReadLevelEvalBismarkSite() {
        delete[] offsets;
        delete[] labels;
    }
};

static void
s_fill_chr_base_label_with_bismark(sam_hdr_t* hdr, const char* bismark_bed_path, ReadLevelEvalBismarkSite* bismark)
{
    std::string last_chr, chr, line;
    int last_sid = -1;
    size_t np = 0, nn = 0;
    HbnLineReader in(bismark_bed_path);
    while (!in.AtEOF()) {
        ++in;
        auto vline = *in;
        line.assign(vline.first, vline.second);
        const char* p = line.c_str();
        int pl = line.size();
        int i = 0;
        int j = 0;

        // chr
        if (j >= pl) HBN_ERR("corrupted bismark record %s", p);
        while (j < pl && p[j] != '\t') ++j;
        chr.assign(p+i, j - i);
        if (chr != last_chr) {
            last_chr = chr;
            last_sid = sam_hdr_name2tid(hdr, last_chr.c_str());
        }
        char* chr_labels = bismark->labels + bismark->offsets[last_sid];

        // soff
        i = j + 1;
        j = i;
        if (j >= pl) HBN_ERR("corrupted bismark record %s", p);
        while (j < pl && p[j] != '\t') ++j;
        int soff = atoi(p + i);

        /// send
        i = j + 1;
        j = i;
        if (j >= pl) HBN_ERR("corrupted bismark record %s", p);
        while (j < pl && p[j] != '\t') ++j;
        int send = atoi(p + i);
        hbn_assert(send - soff == 1, "%s", line.c_str());

        /// freq
        i = j + 1;
        j = i;
        if (j >= pl) HBN_ERR("corrupted bismark record %s", p);
        while (j < pl && p[j] != '\t') ++j;
        //double freq = atof(p + i); 

        /// pos-cov
        i = j + 1;
        j = i;
        if (j >= pl) HBN_ERR("corrupted bismark record %s", p);
        while (j < pl && p[j] != '\t') ++j;
        int pcov = atoi(p + i);       

        /// neg-cov
        i = j + 1;
        j = i;
        if (j >= pl) HBN_ERR("corrupted bismark record %s", p);
        while (j < pl && p[j] != '\t') ++j;
        int ncov = atoi(p + i);  

        int cov = pcov + ncov;
        if (cov >= 10 && pcov == 0) {
            chr_labels[soff] = 0;
            ++nn;
        } else if (cov >= 5 && ncov == 0) {
            chr_labels[soff] = 1;
            ++np;
        }
    }
    HBN_LOG("Load %zu methylated sites and %zu unmethylated sites from %s", np, nn, bismark_bed_path);
}

/////////////////////////////////

class ThreadWorkData
{
public:
    ThreadWorkData(const char* reference_path, const char* mod_bam_path,
        const char* bismark_bed_path) 
    {
        M_updb = new HbnDatabase(reference_path);
        M_sam = new SAM_Batch(mod_bam_path, 10000);
        M_bismark = new ReadLevelEvalBismarkSite(M_sam->sam_hdr());
        s_fill_chr_base_label_with_bismark(M_sam->sam_hdr(), bismark_bed_path, M_bismark);
    }

    ~ThreadWorkData() {
        delete M_updb;
        delete M_sam;
        delete M_bismark;
    }

    bool get_next_bam(int& read_id, bam1_t* bam) {
        return M_sam->get_next_sam(read_id, bam);
    }

    void add_predict_samples(u8* a_cpg_bp, size_t n_cpg_bp,
        u8* a_cpg_bn, size_t n_cpg_bn,
        u8* a_chg_bp, size_t n_chg_bp,
        u8* a_chg_bn, size_t n_chg_bn,
        u8* a_chh_bp, size_t n_chh_bp,
        u8* a_chh_bn, size_t n_chh_bn) 
    {
        std::lock_guard<std::mutex> __(M_mutex);
        M_cpg_bp.insert(M_cpg_bp.end(), a_cpg_bp, a_cpg_bp + n_cpg_bp);
        M_cpg_bn.insert(M_cpg_bn.end(), a_cpg_bn, a_cpg_bn + n_cpg_bn);

        M_chg_bp.insert(M_chg_bp.end(), a_chg_bp, a_chg_bp + n_chg_bp);
        M_chg_bn.insert(M_chg_bn.end(), a_chg_bn, a_chg_bn + n_chg_bn);

        M_chh_bp.insert(M_chh_bp.end(), a_chh_bp, a_chh_bp + n_chh_bp);
        M_chh_bn.insert(M_chh_bn.end(), a_chh_bn, a_chh_bn + n_chh_bn);
    }

public:
    HbnDatabase*                M_updb;
    SAM_Batch*                  M_sam;
    ReadLevelEvalBismarkSite*   M_bismark;

    std::mutex                  M_mutex;
    std::vector<u8>           M_cpg_bp;
    std::vector<u8>           M_cpg_bn;
    std::vector<u8>           M_chg_bp;
    std::vector<u8>           M_chg_bn;
    std::vector<u8>           M_chh_bp;
    std::vector<u8>           M_chh_bn;
};

struct ReadBaseModInfo
{
    bool has_prob_value;
    uint8_t scaled_prob;

    void init() {
        has_prob_value = false;
        scaled_prob = 0;
    }
};

static void*
s_mapped_mods_collection_thread(void* params)
{
    ThreadWorkData* data = (ThreadWorkData*)(params);
    BamQuerySequence query;
    BamMapInfo align;
    ns_bam_mod_tag::ReadModifications mods;
    std::vector<ReadBaseModInfo> read_mods;
    std::vector<MotifMappedSite> mapped_sites;
    std::vector<u8> cpg_bp, cpg_bn, chg_bp, chg_bn, chh_bp, chh_bn;
    RandomFloatNumberGenerator rng;

    int read_id = -1;
    bam1_t* bam = bam_init1();
    while (data->get_next_bam(read_id, bam)) {
        ns_bam_mod_tag::parse_mm_and_ml_tags(bam, mods);
        ns_bam_mod_tag::ModificationGroup *fwd_5mc = nullptr, *rev_5mc = nullptr;
        ns_bam_mod_tag::find_5mc_tags(mods, fwd_5mc, rev_5mc);
        if (!fwd_5mc && !rev_5mc) continue;

        if (!query.init(bam)) continue;
        if (!align.init(data->M_sam->sam_hdr(), bam, data->M_updb, &query)) continue;
	    if (align.qe - align.qb < query.size * 0.8) continue;
        if (bam->core.qual < kMinMapQ) continue;
        if (align.pi < kMinPi) continue;

        read_mods.resize(query.size);
        for (auto& r : read_mods) r.init();
        if (fwd_5mc)
        for (auto& m : fwd_5mc->calls) {
	        int qoff = m.read_pos;
            hbn_assert(query.fwd_rqs[qoff] == 'C');
            read_mods[qoff].has_prob_value = true;
            read_mods[qoff].scaled_prob = m.scaled_prob;
        }
        if (rev_5mc)
        for (auto& m : rev_5mc->calls) {
	        int qoff = m.read_pos;
            hbn_assert(query.fwd_rqs[qoff] == 'G');
            read_mods[qoff].has_prob_value = true;
            read_mods[qoff].scaled_prob = m.scaled_prob;
        }
        const char* chr_bismark = data->M_bismark->labels + data->M_bismark->offsets[bam->core.tid];

        const char* qas = align.qas;
        const char* sas = align.sas;
        const int as_size = align.as_size;
        const int* qpos = align.qas_pos;
        const int* spos = align.sas_pos;

        if (G_Enable_CpG) {
        mapped_sites.clear();
        extract_cpg_mapped_sites_asym(query.fwd_rqs, query.rev_rqs, query.size,
            align.qdir, qas, sas, as_size, qpos, spos, mapped_sites);
        for (auto& R : mapped_sites) {
            int qoff = R.fwd_qoff;
            hbn_assert(query.fwd_rqs[qoff] == 'C' || query.fwd_rqs[qoff] == 'G');
            if (read_mods[qoff].has_prob_value) {
                if (chr_bismark[R.soff] == -1) continue;
                if (chr_bismark[R.soff] == 0) {
                    cpg_bn.push_back(read_mods[qoff].scaled_prob);
                } else {
                    cpg_bp.push_back(read_mods[qoff].scaled_prob);
                }
            }  
        }
        }

        if (G_Enable_CHG) {
        mapped_sites.clear();
        extract_chg_mapped_sites(query.fwd_rqs, query.rev_rqs, query.size, 
            align.qdir, qas, sas, as_size, qpos, spos, mapped_sites);
        for (auto& RR : mapped_sites) {
            int qoff = RR.fwd_qoff;
            int soff = RR.soff;
            if (read_mods[qoff].has_prob_value) {
                if (chr_bismark[soff] == -1) continue;
                if (chr_bismark[soff] == 0) {
                    chg_bn.push_back(read_mods[qoff].scaled_prob);
                } else {
                    chg_bp.push_back(read_mods[qoff].scaled_prob);
                }
            }  
        }
        }

        if (G_Enable_CHH) {
        mapped_sites.clear();
        extract_chh_mapped_sites(query.fwd_rqs, query.rev_rqs, query.size, 
            align.qdir, qas, sas, as_size, qpos, spos, mapped_sites);
        for (auto& m : mapped_sites) {
            int qoff = m.fwd_qoff;
            int soff = m.soff;
            if (read_mods[qoff].has_prob_value) {
                if (chr_bismark[soff] == -1) continue;
                if (chr_bismark[soff] == 0) {
                    if (rng() <= 0.01) chh_bn.push_back(read_mods[qoff].scaled_prob);
                } else {
                    chh_bp.push_back(read_mods[qoff].scaled_prob);
                }
            }
        }
        }
    }
    data->add_predict_samples(cpg_bp.data(), cpg_bp.size(),
        cpg_bn.data(), cpg_bn.size(),
        chg_bp.data(), chg_bp.size(),
        chg_bn.data(), chg_bn.size(),
        chh_bp.data(), chh_bp.size(),
        chh_bn.data(), chh_bn.size());

    bam_destroy1(bam);
    return nullptr;
}

static void
s_dump_samples(u8* abp, size_t cbp, u8* abn, size_t cbn, u8 threshold, const char* output_prefix, const char* ctx)
{
    std::random_device rd;
    std::mt19937 gen(rd());
    char path[HBN_MAX_PATH_LEN];

    size_t min_samples = std::min(cbp, cbn);
    if (min_samples < kTargetSamples) {
        fprintf(stderr, "**** WARNING: positive or negative samples (%zu) are less than target samples (%zu)\n",
            min_samples, kTargetSamples);
        fprintf(stderr, "  Only %zu positive or negative samples will be extracted\n", min_samples);
    } else {
        min_samples = kTargetSamples;
    }
 
    for (int i = 0; i < 5; ++i) {
        snprintf(path, HBN_MAX_PATH_LEN, "%s.%s.%d", output_prefix, ctx, i);
        hbn_dfopen(out, path, "w");

        std::shuffle(abp, abp + cbp, gen);
        std::shuffle(abp, abp + cbp, gen);
        std::shuffle(abp, abp + cbp, gen);
        for (size_t k = 0; k < min_samples; ++k) {
            int predict = (abp[k] >= threshold) ? 1 : 0;
            double prob = 1.0 * abp[k] / 255;
            fprintf(out, "1\t%d\t%g\n", predict, prob);
        }

        std::shuffle(abn, abn + cbn, gen);
        std::shuffle(abn, abn + cbn, gen);
        std::shuffle(abn, abn + cbn, gen);
        for (size_t k = 0; k < min_samples; ++k) {
            int predict = (abn[k] >= threshold) ? 1 : 0;
            double prob = 1.0 * abn[k] / 255;
            fprintf(out, "0\t%d\t%g\n", predict, prob);
        }        

        hbn_fclose(out);
    }
}

static int
s_extract_read_leval_eval_samples(int argc, char* argv[])
{
    if (argc != 7) {
        fprintf(stderr, "USAGE:\n");
        fprintf(stderr, "%s %s reference bismark mod-bam context output-prefix\n", argv[0], argv[1]);
        return 1;
    }
    const char* reference_path = argv[2];
    const char* bismark_bed_path = argv[3];
    const char* mod_bam_path = argv[4];
    const char* output_prefix = argv[6];
    if (strncasecmp(argv[5], "CPG", 3) == 0) {
        G_Enable_CpG = 1;
    } else if (strncasecmp(argv[5], "CHG", 3) == 0) {
        G_Enable_CHG = 1;
    } else if (strncasecmp(argv[5], "CHH", 3) == 0) {
        G_Enable_CHH = 1;
    } else {
        fprintf(stderr, "ERROR: Illegal context '%s\n", argv[5]);
        fprintf(stderr, "  Permissible values: CpG/CHG/CHH\n");
        abort();
    }
    const int num_threads = 8;

    u8 cpg_threshold = 128, chg_threshold = 128, chh_threshold = 128;
    ThreadWorkData data(reference_path, mod_bam_path, bismark_bed_path);
    pthread_t jobs[num_threads];
    while (data.M_sam->reset_batch_read_idx()) {
        for (int i = 0; i < num_threads; ++i) {
            pthread_create(jobs + i, nullptr, s_mapped_mods_collection_thread, &data);
        }
        for (int i = 0; i < num_threads; ++i) {
            pthread_join(jobs[i], nullptr);
        }
    }

    if (G_Enable_CpG) {
        u8* abp = data.M_cpg_bp.data();
        size_t cbp = data.M_cpg_bp.size();
        u8* abn = data.M_cpg_bn.data();
        size_t cbn = data.M_cpg_bn.size();
        if (cbp < kMinTargetSamples || cbn < kMinTargetSamples) {
            fprintf(stderr,
                "WARNING: Insufficient CpG benchmark samples "
                "(positive: %zu, negative: %zu, "
                "minimum required per class: %zu). "
                "Skipping benchmark dataset generation.\n",
                cbp, cbn, (size_t)kMinTargetSamples);
        } else {
            fprintf(stderr,
                "CpG positive samples: %zu, negative samples: %zu\n",
                cbp, cbn);
            s_dump_samples(abp, cbp, abn, cbn,
                   cpg_threshold, output_prefix, "CpG");
        }
    }

    if (G_Enable_CHG) {
        u8* abp = data.M_chg_bp.data();
        size_t cbp = data.M_chg_bp.size();
        u8* abn = data.M_chg_bn.data();
        size_t cbn = data.M_chg_bn.size();
        if (cbp < kMinTargetSamples || cbn < kMinTargetSamples) {
            fprintf(stderr,
                "WARNING: Insufficient CHG benchmark samples "
                "(positive: %zu, negative: %zu, "
                "minimum required per class: %zu). "
                "Skipping benchmark dataset generation.\n",
                cbp, cbn, (size_t)kMinTargetSamples);
        } else {
            fprintf(stderr,
                "CHG positive samples: %zu, negative samples: %zu\n",
                cbp, cbn);
            s_dump_samples(abp, cbp, abn, cbn,
                   chg_threshold, output_prefix, "CHG");
        }
    }

    if (G_Enable_CHH) {
        u8* abp = data.M_chh_bp.data();
        size_t cbp = data.M_chh_bp.size();
        u8* abn = data.M_chh_bn.data();
        size_t cbn = data.M_chh_bn.size();
        if (cbp < kMinTargetSamples || cbn < kMinTargetSamples) {
            fprintf(stderr,
                "WARNING: Insufficient CHH benchmark samples "
                "(positive: %zu, negative: %zu, "
                "minimum required per class: %zu). "
                "Skipping benchmark dataset generation.\n",
                cbp, cbn, (size_t)kMinTargetSamples);
        } else {
            fprintf(stderr,
                "CHH positive samples: %zu, negative samples: %zu\n",
                cbp, cbn);
            s_dump_samples(abp, cbp, abn, cbn,
                   chh_threshold, output_prefix, "CHH");
        }
    }  

    return 0;
}

} // ns_read_level_eval_samples

int read_level_eval_main(int argc, char* argv[])
{
    return ns_read_level_eval_samples::s_extract_read_leval_eval_samples(argc, argv);
}