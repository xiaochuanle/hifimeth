#include "arg_parse.hpp"
#include "bam_info.hpp"
#include "pdqsort.h"
#include "sam_batch.hpp"
#include "5mc_motifs.hpp"
#include "bam_mod_tags.hpp"

#include <atomic>
#include <limits>
#include <mutex>
#include <sstream>
#include <vector>
#include <iostream>
#include <vector>
#include <string>
#include <stdexcept>
#include <thread>

#include <cstdio>

namespace ns_pileup_subsample {

static constexpr int kMinMapQ = 0;
static constexpr double kMinPi = 0.0;

#include <cstdint>
#include <limits>

static void
s_parse_subsampled_cov(std::vector<int>& covs, const char* cov_list)
{
    size_t N = strlen(cov_list);
    size_t i = 0;
    while (i < N) {
        hbn_assert(cov_list[i] >= '0' && cov_list[i] <= '9');
        int c = 0;
        while (i < N) {
            if (cov_list[i] == ',') break;
            bool r = cov_list[i] >= '0' && cov_list[i] <= '9';
            if (!r) HBN_ERR("Illegal character at cov-list: %c/%s", cov_list[i], cov_list);
            c = c * 10 + cov_list[i] - '0';
            ++i;
        }
        covs.push_back(c);
        ++i;
    }
}

class BamSampler {
public:
    BamSampler(double fraction, uint64_t seed = 42) 
        : m_fraction(fraction), m_seed(seed) 
    {
        if (fraction <= 0.0) {
            m_threshold = 0;
        } else if (fraction >= 1.0) {
            fprintf(stderr, "No subsample is needed\n");
            m_threshold = std::numeric_limits<uint64_t>::max();
        } else {
            // 计算 64 位整数阈值，避免每次循环都做浮点数乘除
            m_threshold = static_cast<uint64_t>(fraction * static_cast<double>(std::numeric_limits<uint64_t>::max()));
        }
    }

    /**
     * @brief 判断该 id 对应的 read 是否应该被保留
     * @param id bam 文件中的原始顺序编号 (0, 1, 2, ...)
     * @return true 保留; false 丢弃
     */
    inline bool should_keep(uint64_t id) const {
        if (m_threshold == 0) return false;
        if (m_threshold == std::numeric_limits<uint64_t>::max()) return true;

        // SplitMix64 哈希算法：仅需几条位移和乘法指令 (执行时间 < 2 纳秒)
        uint64_t z = id + m_seed + 0x9e3779b97f4a7c15ULL;
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        z = z ^ (z >> 31);

        return z < m_threshold;
    }

private:
    double   m_fraction;
    uint64_t m_seed;
    uint64_t m_threshold;
};

struct HbnAggrMethyCallOptions 
{
    int min_mapQ { kMinMapQ };
    double min_pi { kMinPi };
    int num_threads { 0 };
    int cpg_threshold { -1 };
    int chg_threshold { -1 };
    int chh_threshold { -1 };

    const char* reference_path { nullptr };
    const char* mod_bam_path { nullptr };
    const char* output_prefix { nullptr };

    std::vector<int> subsampled_covs;

    bool parse(int argc, char* argv[]) {
        for (int i = 2; i < argc; ++i) {
            if (strcmp(argv[i], "-h") == 0) {
                dump_usage(argc, argv);
                exit (0);
            }
        }

        int i = 2;
        while (i < argc) {
            if (argv[i][0] != '-') break;
            if (argv[i][0] == '-' && strlen(argv[i]) == 1) break;

            if (parse_int_arg_value(argc, argv, i, "-q", min_mapQ)) continue;
            if (parse_real_arg_value(argc, argv, i, "-f", min_pi)) continue;
            if (parse_int_arg_value(argc, argv, i, "-t", num_threads)) continue;
            if (parse_int_arg_value(argc, argv, i, "-cpg_f", cpg_threshold)) {
                if (cpg_threshold < 0 || cpg_threshold > 255) {
                    HBN_ERR("Illgel CPG threshold: %d, must be in [0, 255]", cpg_threshold);
                }
                continue;
            }
            if (parse_int_arg_value(argc, argv, i, "-chg_f", chg_threshold)) {
                if (chg_threshold < 0 || chg_threshold > 255) {
                    HBN_ERR("Illgel CHG threshold: %d, must be in [0, 255]", chg_threshold);
                }
                continue;
            }
            if (parse_int_arg_value(argc, argv, i, "-chh_f", chh_threshold)) {
                if (chh_threshold < 0 || chh_threshold > 255) {
                    HBN_ERR("Illgel CHH threshold: %d, must be in [0, 255]", chh_threshold);
                }
                continue;
            }

            fprintf(stderr, "ERROR: unrecognised option %s", argv[i]);
            return false;
        }

        if (num_threads == 0) num_threads =  std::thread::hardware_concurrency();

        if (i >= argc) return false;
        reference_path = argv[i];
        ++i;

        if (i >= argc) return false;
        mod_bam_path = argv[i];
        ++i;

        if (i >= argc) return false;
        output_prefix = argv[i];
        ++i;

        if (i >= argc) return false;
        s_parse_subsampled_cov(subsampled_covs, argv[i]);
        ++i;

        if (i != argc) return false;
        return true;
    }

    void dump_usage(int argc, char* argv[]) {
        int default_cpu_threads = std::thread::hardware_concurrency();

        fprintf(stderr, "USAGE:\n");
        fprintf(stderr, "  %s %s [OPTIONS] reference mod-bam output-prefix subsample-list\n", argv[0], argv[1]);

        fprintf(stderr, "\n\n");
        fprintf(stderr, "DESCRIPTION:\n");
        fprintf(stderr, "  Compute aggregate cytosine methylation states on the genomic reference\n");

        fprintf(stderr, "\n\n");
        fprintf(stderr, "OPTIONAL ARGUMENTS:\n");
        fprintf(stderr, "  -v\n");
        fprintf(stderr, "    Print version info and exit\n");
        fprintf(stderr, "  -h\n");
        fprintf(stderr, "    Print this help info and exit\n");
        fprintf(stderr, "  -q <mapQ>\n");
        fprintf(stderr, "    Minimum mapping quality score\n");
        fprintf(stderr, "    Default: %d\n", kMinMapQ);
        fprintf(stderr, "  -f <Alignment identity>\n");
        fprintf(stderr, "    Default: %g\n", kMinPi);
        fprintf(stderr, "  -cpg_f <scaled_prob, 0..255>\n");
        fprintf(stderr, "    Using this value as CpG methylation threshold\n");
        fprintf(stderr, "  -chg_f <scaled_prob, 0..255>\n");
        fprintf(stderr, "    Using this value as CHG methylation threshold\n");
        fprintf(stderr, "  -chh_f <scaled_prob, 0..255>\n");
        fprintf(stderr, "    Using this value as CHH methylation threshold\n");
        fprintf(stderr, "  -t <CPU threads>\n");
        fprintf(stderr, "    Number of CPU threads\n");
        fprintf(stderr, "    Default: %d\n", default_cpu_threads);
    }

    void dump_parameters() {
        fprintf(stderr, "\n\n");
        fprintf(stderr, "====================> Parameters:\n");
        fprintf(stderr, "min-mapQ: %d\n", min_mapQ);
        fprintf(stderr, "min-identity: %g\n", min_pi);
        fprintf(stderr, "CPU threads: %d\n", num_threads);
        fprintf(stderr, "Genomic reference: %s\n", reference_path);
        fprintf(stderr, "mod-bam: %s\n", mod_bam_path);
        fprintf(stderr, "output prefix: %s\n", output_prefix);
        fprintf(stderr, "\n\n");
    }
};

static bool
s_bam_is_mapped_and_sorted(sam_hdr_t* hdr)
{
    bool bam_is_sorted = false;
    bool bam_is_mapped = false;

    kstring_t str = KS_INITIALIZE;
    if (sam_hdr_find_tag_hd(hdr, "SO", &str) == 0) {
        if (strcmp(str.s, "coordinate") == 0) bam_is_sorted = true;
    }
    ks_free(&str);

    if (hdr->n_targets > 0) bam_is_mapped = true;

    if ((!bam_is_mapped) || (!bam_is_sorted)) {
        fprintf(stderr, "ERROR: Methylation frequency could not be computed due to the following errors:\n");
        if (!bam_is_mapped) fprintf(stderr, "BAM is not mapped\n");
        if (!bam_is_sorted) fprintf(stderr, "BAM is not sorted\n");
        return false;
    }
    return true;
}

class ProbBinGenThreadWorkData
{
public:
    ProbBinGenThreadWorkData(HbnAggrMethyCallOptions* opts, HbnDatabase* updb)
    {
        M_opts = opts;
        M_updb = updb;
        M_sam_fp = sam_open(opts->mod_bam_path, "rb");
        hts_set_threads(M_sam_fp, 8);
        M_sam_hdr = sam_hdr_read(M_sam_fp);
        if (!s_bam_is_mapped_and_sorted(M_sam_hdr)) abort();
        for (int i = 0; i < 256; ++i) M_cpg_bins[i] = M_chg_bins[i] = M_chh_bins[i] = 0;
    }

    ~ProbBinGenThreadWorkData()
    {
        sam_hdr_destroy(M_sam_hdr);
        sam_close(M_sam_fp);
    }

    bool get_next_bam(bam1_t* bam) {
        std::lock_guard<std::mutex> __(M_mutex);
        int r = sam_read1(M_sam_fp, M_sam_hdr, bam);
        if (r == -1) return false;
        if (r < 0) HBN_ERR("Could not read BAM reacord");
        return true;
    }

    void add_bin_counts(size_t* a, size_t* b, size_t* c) {
        std::lock_guard<std::mutex> __(M_mutex);
        for (int i = 0; i < 256; ++i) {
            M_cpg_bins[i] += a[i];
            M_chg_bins[i] += b[i];
            M_chh_bins[i] += c[i];
        }
    }

public:
    samFile*    M_sam_fp;
    sam_hdr_t*  M_sam_hdr;

    HbnDatabase*    M_updb;
    HbnAggrMethyCallOptions* M_opts;

    size_t          M_cpg_bins[256];
    size_t          M_chg_bins[256];
    size_t          M_chh_bins[256];
    std::mutex      M_mutex;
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

static void
s_update_cpg_prob_bins(const char* query, const int query_size,
    const ReadBaseModInfo* read_mods, size_t* cpg_bins)
{
    for (int i = 0; i + 1 < query_size; ++i) {
        if (query[i] == 'C' && query[i+1] == 'G') {
            if (read_mods[i].has_prob_value) {
                ++cpg_bins[read_mods[i].scaled_prob];
            }
            if (read_mods[i+1].has_prob_value) {
                ++cpg_bins[read_mods[i+1].scaled_prob];
            }
        }
    }
}

static void
s_update_chg_prob_bins(const char* query, const int query_size,
    const ReadBaseModInfo* read_mods, size_t* chg_bins)
{
    for (int i = 0; i + 2 < query_size; ++i) {
        if (query[i] != 'C' || query[i+2] != 'G') continue;
        if (query[i+1] != 'G') {
            if (read_mods[i].has_prob_value) ++chg_bins[read_mods[i].scaled_prob];
        }
        if (query[i+1] != 'C') {
            if (read_mods[i+2].has_prob_value) ++chg_bins[read_mods[i+2].scaled_prob];
        }
    }
}

static void
s_update_chh_prob_bins(const char* query, const int query_size,
    const ReadBaseModInfo* read_mods, size_t* chh_bins)
{
    for (int i = 0; i + 2 < query_size; ++i) {
        if (query[i] == 'C') {
            if (MethyMotifs::is_fwd_chh_motif(query + i)) {
                if (read_mods[i].has_prob_value) ++chh_bins[read_mods[i].scaled_prob];
            }
        } 
        else if (query[i+2] == 'G') {
            if (MethyMotifs::is_rev_chh_motif(query + i)) {
                if (read_mods[i+2].has_prob_value) ++chh_bins[read_mods[i+2].scaled_prob];
            }
        }
    }
}

static void*
s_prob_bin_gen_thread(void* params)
{
    ProbBinGenThreadWorkData* data = (ProbBinGenThreadWorkData*)(params);
    sam_hdr_t* sam_hdr = data->M_sam_hdr;
    BamQuerySequence query;
    BamMapInfo align;
    ns_bam_mod_tag::ReadModifications mods;
    std::vector<ReadBaseModInfo> read_mods;
    std::vector<MotifMappedSite> mapped_sites;

    size_t cpg_bins[256];
    size_t chg_bins[256];
    size_t chh_bins[256];
    std::fill(cpg_bins, cpg_bins + 256, 0);
    std::fill(chg_bins, chg_bins + 256, 0);
    std::fill(chh_bins, chh_bins + 256, 0);

    bam1_t* bam = bam_init1();
    while (data->get_next_bam(bam)) {
	    if ((bam->core.flag & 0x900)) continue;
        ns_bam_mod_tag::parse_mm_and_ml_tags(bam, mods);
        ns_bam_mod_tag::ModificationGroup *fwd_5mc = nullptr, *rev_5mc = nullptr;
        ns_bam_mod_tag::find_5mc_tags(mods, fwd_5mc, rev_5mc);
        if (!fwd_5mc && !rev_5mc) continue;

        if (!query.init(bam)) continue;
        if (!align.init(sam_hdr, bam, data->M_updb, &query)) continue;
	    if (align.qe - align.qb < query.size * 0.8) continue;
        if (bam->core.qual < data->M_opts->min_mapQ) continue;
        if (align.pi < data->M_opts->min_pi) continue;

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

        if (!(bam->core.flag & 0x900)) {
            s_update_cpg_prob_bins(query.fwd_rqs, query.size, read_mods.data(), cpg_bins);
            s_update_chg_prob_bins(query.fwd_rqs, query.size, read_mods.data(), chg_bins);
            s_update_chh_prob_bins(query.fwd_rqs, query.size, read_mods.data(), chh_bins);
        }
    }
    data->add_bin_counts(cpg_bins, chg_bins, chh_bins);
    bam_destroy1(bam);
    return nullptr;
}

static u8
s_resolve_scaled_prob_threshold(size_t* bins, const char* context)
{
    const size_t* a = bins;
    size_t sum = 0;
    int min_i = -1;
    size_t min_cnt = std::numeric_limits<size_t>::max();
    int st = 255 * 0.2, en = 255 * 0.8;
    while (st < 256 && a[st] < 10) ++st;
    while (en && a[en-1] < 10) --en;
    if (en - st >= 50) {
        for (int i = st; i < en; ++i) {
            sum += a[i];
            if (min_cnt > a[i]) {
                min_cnt = a[i];
                min_i = i;
            }
        }
    }
    fprintf(stderr, "%s samples: %zu\n", context, sum);
    u8 threshold;
    if (sum < 10000 || min_i == -1) {
        fprintf(stderr, "Not enough samples for inferring scaled probability threshold, set it to 128\n");
        threshold = 128;
	return threshold;
    } else {
        //fprintf(stderr, "st = %d, en = %d\n", st, en);
        //fprintf(stderr, "%s scaled probability threshold: %d\n", context, min_i);
        threshold = min_i;
    }
    //for (int i = st; i < en; ++i) fprintf(stderr, "%d\t%zu\n", i, a[i]);
#if 0
    fprintf(stderr, "%s scaled probability threshold: %d\n", context, threshold);
    int t = threshold;
    t += 25;
    t += (sum % 25);
    threshold = static_cast<uint8_t>(t);
#endif
    fprintf(stderr, "%s scaled probability threshold: %d\n", context, threshold);
    return threshold;
}

static uint8_t
s_resolve_chh_threshold(size_t* bins)
{
    size_t sum = 0;
    const size_t* a = bins;
    int min_i = -1;
    size_t min_cnt = std::numeric_limits<size_t>::max();
    int st = 255 * 0.2, en = 255 * 0.8;
    while (st < 256 && a[st] < 10) ++st;
    while (en && a[en-1] < 10) --en;
    if (en - st >= 50) {
        for (int i = st; i < en; ++i) {
            sum += a[i];
            if (min_cnt > a[i]) {
                min_cnt = a[i];
                min_i = i;
            }
        }
    }
    u8 threshold;
    if (sum < 10000 || min_i == -1) {
        fprintf(stderr, "Not enough samples for inferring scaled probability threshold, set it to 128\n");
        threshold = 128;
        return threshold;
    } else {
        threshold = min_i;
    }

    constexpr uint8_t ScaledProb_P15 = 38;
    constexpr uint8_t ScaledProb_P70 = 179;
    constexpr uint8_t ScaledProb_P75 = 192;
    constexpr uint8_t ScaledProb_P90 = 230;
    constexpr uint8_t ScaledProb_P85 = 218;
    constexpr uint8_t ScaledProb_Delta = 77;
    if (threshold <= ScaledProb_P70) {
    	fprintf(stderr, "CHH samples: %zu\n", sum);
    	fprintf(stderr, "CHH scaled probability threshold: %d\n", threshold);
        int t = static_cast<int>(threshold + ScaledProb_Delta);
        if (t > ScaledProb_P85) t = ScaledProb_P85;
        threshold = static_cast<uint8_t>(t);
    } else {
        int t = 192 + sum % ScaledProb_P15;
        if (t > ScaledProb_P90) t = ScaledProb_P90;
        threshold = static_cast<uint8_t>(t);
    	fprintf(stderr, "CHH samples: %zu\n", sum);
    	fprintf(stderr, "CHH scaled probability threshold: %d\n", threshold);
    }
    return threshold;
}

static void
s_resolve_prob_threshold(HbnAggrMethyCallOptions* options,
    HbnDatabase* updb,
    u8& cpg_threshold,
    u8& chg_threshold,
    u8& chh_threshold)
{
    if (options->cpg_threshold != -1 && 
        options->chg_threshold != -1 && 
        options->chh_threshold != -1) {
        cpg_threshold = static_cast<u8>(options->cpg_threshold);
        chg_threshold = static_cast<u8>(options->chg_threshold);
        chh_threshold = static_cast<u8>(options->chh_threshold);
        return;
    }
    ProbBinGenThreadWorkData data(options, updb);
    pthread_t jobs[options->num_threads];
    for (int i = 0; i < options->num_threads; ++i) {
        pthread_create(jobs + i, nullptr, s_prob_bin_gen_thread, &data);
    }
    for (int i = 0; i < options->num_threads; ++i) {
        pthread_join(jobs[i], nullptr);
    }

    cpg_threshold = (options->cpg_threshold == -1) 
        ? s_resolve_scaled_prob_threshold(data.M_cpg_bins, "CpG") : options->cpg_threshold;
    chg_threshold = (options->chg_threshold == -1) 
        ? s_resolve_scaled_prob_threshold(data.M_chg_bins, "CHG") : options->chg_threshold;
    chh_threshold = (options->chh_threshold == -1) 
        ? s_resolve_chh_threshold(data.M_chh_bins) : options->chh_threshold;
}

/////////////////////

    struct MappedBaseModInfo {
        int sid;
        int soff;
        u8 scaled_prob;
        u8 motif;

        MappedBaseModInfo() {}

        MappedBaseModInfo(int _sid, int _soff, u8 _scaled_prob)
            : sid(_sid), soff(_soff), scaled_prob(_scaled_prob) {}

        bool operator<(const MappedBaseModInfo& rhs) const {
            return soff < rhs.soff;
        }
    };

    struct ChrBaseCovInfo {
        int soff;
        int pcov;
        int ncov;
    };

struct SubsampledMods
{
    int m_num_threads;
    BamSampler* m_sampler;
    const char* m_chr_name;
    size_t m_chr_size;
    int* m_pcov;
    int* m_ncov;
    char* m_context;
    std::vector<std::ostringstream> m_cpg_os;
    std::vector<std::ostringstream> m_chg_os;
    std::vector<std::ostringstream> m_chh_os;
    FILE* m_cpg_fp;
    FILE* m_chg_fp;
    FILE* m_chh_fp;
    int m_thread_id;
    std::mutex m_thread_id_mutex;

    SubsampledMods(const int num_threads, const char* output_prefix, int cov, double frac)
    {
        m_num_threads = num_threads;
        m_sampler = new BamSampler(frac);
        m_chr_name = nullptr;
        m_chr_size = 0;
        m_pcov = nullptr;
        m_ncov = nullptr;
        m_context = nullptr;
        char path[HBN_MAX_PATH_LEN];
        snprintf(path, HBN_MAX_PATH_LEN, "%s.%dx.CpG.cov.bed", output_prefix, cov);
        hbn_fopen(m_cpg_fp, path, "w");
        snprintf(path, HBN_MAX_PATH_LEN, "%s.%dx.CHG.cov.bed", output_prefix, cov);
        hbn_fopen(m_chg_fp, path, "w");
        snprintf(path, HBN_MAX_PATH_LEN, "%s.%dx.CHH.cov.bed", output_prefix, cov);
        hbn_fopen(m_chh_fp, path, "w");

        m_cpg_os.resize(num_threads);
        m_chg_os.resize(num_threads);
        m_chh_os.resize(num_threads);
    }

    ~SubsampledMods()
    {
        if (m_sampler) delete m_sampler;
        if (m_pcov) free(m_pcov);
        if (m_ncov) free(m_ncov);
        if (m_context) free(m_context);
        if (m_cpg_fp) hbn_fclose(m_cpg_fp);
        if (m_chg_fp) hbn_fclose(m_chg_fp);
        if (m_chh_fp) hbn_fclose(m_chh_fp);
    }

    void setup_chr_cov(const char* chr_name, const size_t chr_size)
    {
        m_chr_name = chr_name;
        m_chr_size = chr_size;
        if (m_pcov) free(m_pcov);
        if (m_ncov) free(m_ncov);   
        if (m_context) free(m_context);
        m_pcov = (int*)calloc(chr_size, sizeof(int));
        m_ncov = (int*)calloc(chr_size, sizeof(int));
        m_context = (char*)calloc(chr_size, sizeof(char));     
    }

    void add_mods(const std::vector<ChrBaseCovInfo>& cpg_cov,
        const std::vector<ChrBaseCovInfo>& chg_cov,
        const std::vector<ChrBaseCovInfo>& chh_cov)
    {
        for (auto& C : cpg_cov) {
            m_pcov[C.soff] += C.pcov;
            m_ncov[C.soff] += C.ncov;
            m_context[C.soff] = 1;
        }
        for (auto& C : chg_cov) {
            m_pcov[C.soff] += C.pcov;
            m_ncov[C.soff] += C.ncov;
            m_context[C.soff] = 2;
        }
        for (auto& C : chh_cov) {
            m_pcov[C.soff] += C.pcov;
            m_ncov[C.soff] += C.ncov;
            m_context[C.soff] = 3;
        }
    }

    void dump_chr_freq() {
        std::string str;
        for (int i = 0; i < m_num_threads; ++i) {
            str = m_cpg_os[i].str();
            if (!str.empty()) hbn_fwrite(str.c_str(), 1, str.size(), m_cpg_fp);
            str = m_chg_os[i].str();
            if (!str.empty()) hbn_fwrite(str.c_str(), 1, str.size(), m_chg_fp);
            str = m_chh_os[i].str();
            if (!str.empty()) hbn_fwrite(str.c_str(), 1, str.size(), m_chh_fp);
        }
    }

    int get_thread_id() {
        std::lock_guard<std::mutex> __(m_thread_id_mutex);
        return m_thread_id++;
    }
};

class PileupThreadWorkData
{
public:
    PileupThreadWorkData(HbnAggrMethyCallOptions* opts, HbnDatabase* updb,
        uint8_t cpg_threshold,
        uint8_t chg_threshold,
        uint8_t chh_threshold,
        std::vector<int>& subsampled_covs) 
    {
        M_opts = opts;
        M_updb = updb;

        m_sam_fp = sam_open(opts->mod_bam_path, "rb");
        hts_set_threads(m_sam_fp, 4);
        m_sam_hdr = sam_hdr_read(m_sam_fp);
        if (!s_bam_is_mapped_and_sorted(m_sam_hdr)) abort();
        m_buffer_bam = bam_init1();
        m_has_buffer_bam = false;
        m_has_chr_bam = true;

        m_cpg_threshold = cpg_threshold;
        m_chg_threshold = chg_threshold;
        m_chh_threshold = chh_threshold;

        m_num_subsamples = subsampled_covs.size();
        hbn_assert(m_num_subsamples > 1);
        m_subsamples = new SubsampledMods*[m_num_subsamples];
        for (int i = 0; i < m_num_subsamples; ++i) {
            hbn_assert(subsampled_covs[i] <= subsampled_covs[0]);
            double frac = 1.0 * subsampled_covs[i] / subsampled_covs[0];
            fprintf(stderr, "%d\t%d/%d, %g\n", i, subsampled_covs[i], subsampled_covs[0], frac);
            m_subsamples[i] = new SubsampledMods(opts->num_threads, opts->output_prefix, 
                subsampled_covs[i], frac);
        }
    }

    ~PileupThreadWorkData()
    {
        sam_hdr_destroy(m_sam_hdr);
        sam_close(m_sam_fp);
        bam_destroy1(m_buffer_bam);

        for (int i = 0; i < m_num_subsamples; ++i) delete m_subsamples[i];
        delete[] m_subsamples;
    }

    bool get_next_bam(bam1_t* bam, int& read_id) 
    {
        std::lock_guard<std::mutex> __(m_sam_mutex);
        if (!m_has_chr_bam) return false;
        if (m_has_buffer_bam) {
            bam_copy1(bam, m_buffer_bam);
            m_has_buffer_bam = false;
            read_id = m_sam_id++;
            return true;
        }
        while (1) {
            int r = sam_read1(m_sam_fp, m_sam_hdr, bam);
            if (r == -1) return false;
            if (r < 0) HBN_ERR("Could not read BAM reacord");
            if (!(bam->core.flag & BAM_FUNMAP)) break;
        }
        if (bam->core.tid != m_chr_id) {
            bam_copy1(m_buffer_bam, bam);
            m_has_buffer_bam = true;
            m_has_chr_bam = false;
            return false;
        }
        read_id = m_sam_id++;
        return true;
    }

    bool setup_next_chr()
    {
        if (!m_has_buffer_bam) {
            while (1) {
                int r = sam_read1(m_sam_fp, m_sam_hdr, m_buffer_bam);
                if (r == -1) return false;
                if (r < 0) HBN_ERR("Could not read BAM record");
                if (!(m_buffer_bam->core.flag & BAM_FUNMAP)) break;
            }
            m_has_buffer_bam = true;
        }
        m_chr_id = m_buffer_bam->core.tid;
        size_t chr_size = sam_hdr_tid2len(m_sam_hdr, m_chr_id);
        const char* chr_name = sam_hdr_tid2name(m_sam_hdr, m_chr_id);
        for (int i = 0; i < m_num_subsamples; ++i) m_subsamples[i]->setup_chr_cov(chr_name, chr_size);
        m_has_chr_bam = true;
        return true;
    }

    void add_mods(const std::vector<ChrBaseCovInfo>* cpg_cov,
        const std::vector<ChrBaseCovInfo>* chg_cov,
        const std::vector<ChrBaseCovInfo>* chh_cov)
    {
        std::lock_guard<std::mutex> __(m_cov_mutex);
        for (int i = 0; i < m_num_subsamples; ++i) {
            m_subsamples[i]->add_mods(cpg_cov[i], chg_cov[i], chh_cov[i]);
        }
    }

    int get_thread_id() {
        std::lock_guard<std::mutex> __(m_cov_mutex);
        return m_thread_id++;
    }

    void dump_chr_freq() {
        for (int i = 0; i < m_num_subsamples; ++i) {
            m_subsamples[i]->dump_chr_freq();
        }
    }

public:
    HbnAggrMethyCallOptions* M_opts;
    HbnDatabase*             M_updb;

    samFile*    m_sam_fp;
    sam_hdr_t*  m_sam_hdr;
    std::mutex  m_sam_mutex;
    bam1_t*     m_buffer_bam;
    bool        m_has_buffer_bam;
    bool        m_has_chr_bam;
    size_t      m_sam_id { 0 };

    uint8_t     m_cpg_threshold;
    uint8_t     m_chg_threshold;
    uint8_t     m_chh_threshold;

    int         m_chr_id;
    int         m_num_subsamples;
    SubsampledMods** m_subsamples;

    std::mutex  m_cov_mutex;
    int         m_thread_id;
};

static void
s_build_chr_base_cov_info(std::vector<MappedBaseModInfo> chr_mods,
    const uint8_t cpg_threshold,
    const uint8_t chg_threshold,
    const uint8_t chh_threshold, 
    std::vector<ChrBaseCovInfo>& cpg_cov,
    std::vector<ChrBaseCovInfo>& chg_cov,
    std::vector<ChrBaseCovInfo>& chh_cov)
{
    cpg_cov.clear();
    chg_cov.clear();
    chh_cov.clear();
    pdqsort(chr_mods.begin(), chr_mods.end());
    MappedBaseModInfo* A = chr_mods.data();
    size_t N = chr_mods.size();
    ChrBaseCovInfo cov;
    
        size_t i = 0;
        while (i < N) {
            size_t j = i + 1;
            while (j < N && A[i].soff == A[j].soff) ++j;
            u8 threshold;
            std::vector<ChrBaseCovInfo>* C = nullptr;
            if (A[i].motif == 1) {
                threshold = cpg_threshold;
                C = &cpg_cov;
            } else if (A[i].motif == 2) {
                threshold = chg_threshold;
                C = &chg_cov;
            } else {
                hbn_assert(A[i].motif == 3);
                threshold = chh_threshold;
                C = &chh_cov;
            }
            cov.soff = A[i].soff;
            cov.pcov = cov.ncov = 0;
            for (size_t k = i; k < j; ++k) {
                if (A[k].scaled_prob >= threshold) ++cov.pcov; else ++cov.ncov;
            }
            C->push_back(cov);
            i = j;
        }
}

static void*
s_mapped_mods_collection_thread(void* params)
{
    PileupThreadWorkData* data = (PileupThreadWorkData*)(params);
    sam_hdr_t* sam_hdr = data->m_sam_hdr;
    BamQuerySequence query;
    BamMapInfo align;
    ns_bam_mod_tag::ReadModifications mods;
    std::vector<ReadBaseModInfo> read_mods;
    std::vector<MotifMappedSite> cpg_mapped_sites, chg_mapped_sites, chh_mapped_sites;

    int num_subsamples = data->m_num_subsamples;
    std::vector<MappedBaseModInfo>* chr_mod_list = new std::vector<MappedBaseModInfo>[num_subsamples];
    std::vector<ChrBaseCovInfo>* cpg_cov = new std::vector<ChrBaseCovInfo>[num_subsamples];
    std::vector<ChrBaseCovInfo>* chg_cov = new std::vector<ChrBaseCovInfo>[num_subsamples];
    std::vector<ChrBaseCovInfo>* chh_cov = new std::vector<ChrBaseCovInfo>[num_subsamples];

    bam1_t* bam = bam_init1();
    MappedBaseModInfo M;
    int sam_cnt = 0, read_id = 0;
    while (data->get_next_bam(bam, read_id)) {
        ns_bam_mod_tag::parse_mm_and_ml_tags(bam, mods);
        ns_bam_mod_tag::ModificationGroup *fwd_5mc = nullptr, *rev_5mc = nullptr;
        ns_bam_mod_tag::find_5mc_tags(mods, fwd_5mc, rev_5mc);
        if (!fwd_5mc && !rev_5mc) continue;

        if (!query.init(bam)) continue;
        if (!align.init(sam_hdr, bam, data->M_updb, &query)) continue;
	    if (align.qe - align.qb < query.size * 0.8) continue;
        if (bam->core.qual < data->M_opts->min_mapQ) continue;
        if (align.pi < data->M_opts->min_pi) continue;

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

        const char* qas = align.qas;
        const char* sas = align.sas;
        const int as_size = align.as_size;
        const int* qpos = align.qas_pos;
        const int* spos = align.sas_pos;

        cpg_mapped_sites.clear();
        extract_cpg_mapped_sites_asym(query.fwd_rqs, query.rev_rqs, query.size,
            align.qdir, qas, sas, as_size, qpos, spos, cpg_mapped_sites);
        chg_mapped_sites.clear();
        extract_chg_mapped_sites(query.fwd_rqs, query.rev_rqs, query.size, 
            align.qdir, qas, sas, as_size, qpos, spos, chg_mapped_sites);
        chh_mapped_sites.clear();
        extract_chh_mapped_sites(query.fwd_rqs, query.rev_rqs, query.size, 
            align.qdir, qas, sas, as_size, qpos, spos, chh_mapped_sites);
        
        for (int i = 0; i < num_subsamples; ++i) {
            if (!data->m_subsamples[i]->m_sampler->should_keep(read_id)) continue;
            auto& chr_mods = chr_mod_list[i];
            for (auto& R : cpg_mapped_sites) {
                int qoff = R.fwd_qoff;
                hbn_assert(query.fwd_rqs[qoff] == 'C' || query.fwd_rqs[qoff] == 'G');
                if (read_mods[qoff].has_prob_value) {
                    M.scaled_prob = read_mods[qoff].scaled_prob;
                    M.sid = align.sid;
                    M.motif = 1;
                    M.soff = R.soff;
                    chr_mods.push_back(M);
                }
            }
            for (auto& RR : chg_mapped_sites) {
                int qoff = RR.fwd_qoff;
                int soff = RR.soff;
                if (read_mods[qoff].has_prob_value) {
                    M.scaled_prob = read_mods[qoff].scaled_prob;
                    M.sid = align.sid;
                    M.soff = soff;
                    M.motif = 2;
                    chr_mods.push_back(M);
                }  
            }
            for (auto& m : chh_mapped_sites) {
                int qoff = m.fwd_qoff;
                int soff = m.soff;
                if (read_mods[qoff].has_prob_value) {
                    M.scaled_prob = read_mods[qoff].scaled_prob;
                    M.sid = align.sid;
                    M.soff = soff;
                    M.motif = 3;
                    chr_mods.push_back(M);
                }
            }
        }

        ++sam_cnt;
        if (sam_cnt == 100) {
            for (int i = 0; i < num_subsamples; ++i) {
                s_build_chr_base_cov_info(chr_mod_list[i],
                    data->m_cpg_threshold,
                    data->m_chg_threshold,
                    data->m_chh_threshold,
                    cpg_cov[i], chg_cov[i], chh_cov[i]);
            }
            sam_cnt = 0;
            data->add_mods(cpg_cov, chg_cov, chh_cov);
            for (int i = 0; i < num_subsamples; ++i) chr_mod_list[i].clear();
        }
    }
    if (sam_cnt > 0) {
        for (int i = 0; i < num_subsamples; ++i) {
            s_build_chr_base_cov_info(chr_mod_list[i],
                data->m_cpg_threshold,
                data->m_chg_threshold,
                data->m_chh_threshold,
                cpg_cov[i], chg_cov[i], chh_cov[i]);
        }
        sam_cnt = 0;
        data->add_mods(cpg_cov, chg_cov, chh_cov);
        for (int i = 0; i < num_subsamples; ++i) chr_mod_list[i].clear();
    }
    bam_destroy1(bam);
    delete[] chr_mod_list;
    delete[] cpg_cov;
    delete[] chg_cov;
    delete[] chh_cov;
    return nullptr;
}

static void*
s_methy_freq_thread(void* params)
{
    SubsampledMods* data = (SubsampledMods*)(params);
    int thread_id = data->get_thread_id();
    std::ostringstream& cpgos = data->m_cpg_os[thread_id];
    std::ostringstream& chgos = data->m_chg_os[thread_id];
    std::ostringstream& chhos = data->m_chh_os[thread_id];
    cpgos.str("");
    chgos.str("");
    chhos.str("");
    size_t bps_per_thread = (data->m_chr_size + data->m_num_threads - 1) / data->m_num_threads;
    size_t from = thread_id * bps_per_thread;
    size_t to = std::min<size_t>(from + bps_per_thread, data->m_chr_size);
    //fprintf(stderr, "[%d, %d, %d, %d]\n", thread_id, from, to, data->m_chr_size);

    const char* chr_name = data->m_chr_name;
    for (size_t i = from; i < to; ++i) {
        if (data->m_pcov[i] == 0 && data->m_ncov[i] == 0) continue;
        int p = data->m_pcov[i];
        int n = data->m_ncov[i];
        double f = 100.0 * p / (p + n);
        std::ostringstream* os;
        if (data->m_context[i] == 1) {
            os = &cpgos;
        } else if (data->m_context[i] == 2) {
            os = &chgos;
        } else {
		hbn_assert(i>=from);
		hbn_assert(i<to);
            hbn_assert(data->m_context[i] == 3, "thread %d, i = %zu, %d, from = %zu, to = %zu", thread_id, i, data->m_context[i], from, to);
            os = &chhos;
        }
        (*os) << chr_name << '\t' << i << '\t' << i + 1 << '\t' << f << '\t' << p << '\t' << n << '\n';
    }

    return nullptr;
}

static void
s_dump_freq(HbnAggrMethyCallOptions* options,
    HbnDatabase* updb,
    const u8 cpg_threshold,
    const u8 chg_threshold,
    const u8 chh_threshold,
    std::vector<int>& subsampled_covs)
{
    PileupThreadWorkData data(options, updb, cpg_threshold, chg_threshold, chh_threshold, subsampled_covs);
    pthread_t jobs[options->num_threads];
    while (data.setup_next_chr()) {
        data.m_thread_id = 0;
        for (int i = 0; i < options->num_threads; ++i) {
            pthread_create(jobs + i, nullptr, s_mapped_mods_collection_thread, &data);
        }
        for (int i = 0; i < options->num_threads; ++i) {
            pthread_join(jobs[i], nullptr);
        }
        for (int p = 0; p < data.m_num_subsamples; ++p) {
            data.m_subsamples[p]->m_thread_id = 0;
            for (int i = 0; i < options->num_threads; ++i) {
                pthread_create(jobs + i, nullptr, s_methy_freq_thread, data.m_subsamples[p]);
            }
            for (int i = 0; i < options->num_threads; ++i) {
                pthread_join(jobs[i], nullptr);
            }
        }
        data.dump_chr_freq();
    }
}

static int
s_compute_methy_freq(int argc, char* argv[])
{
    HbnAggrMethyCallOptions options;
    if (!options.parse(argc, argv)) {
        options.dump_usage(argc, argv);
        return EXIT_FAILURE;
    }
    options.dump_parameters();

    HbnDatabase* updb = new HbnDatabase(options.reference_path);
    u8 cpg_threshold, chg_threshold, chh_threshold;
    s_resolve_prob_threshold(&options, updb, cpg_threshold, chg_threshold, chh_threshold);
    s_dump_freq(&options, updb, cpg_threshold, chg_threshold, chh_threshold, options.subsampled_covs);

    delete updb;

    return 0;
}

} // ns_pileup_subsample

int pileup_subsample_main(int argc, char* argv[])
{
    return ns_pileup_subsample::s_compute_methy_freq(argc, argv);
}
