#include "5mc_motifs.hpp"
#include "line_reader.hpp"
#include "hbn_seqdb.hpp"

#include <fstream>

namespace __ns_normalize_chh_bismark {

using namespace std;

struct ModInfo
{
    int pcov, ncov;
};

static void
s_dump_one_chr_mods(const char* chr_name, const int chr_size, ModInfo* chr_mods, FILE* out)
{
    for (int i = 0; i < chr_size; ++i) {
        if (chr_mods[i].pcov == 0 && chr_mods[i].ncov == 0) continue;
        fprintf(out, "%s", chr_name);
        fprintf(out, "\t%d\t%d", i, i + 1);
        int cov = chr_mods[i].pcov + chr_mods[i].ncov;
        hbn_assert(cov > 0);
        double freq = 100.0 * chr_mods[i].pcov / cov;
        fprintf(out, "\t%g", freq);
        fprintf(out, "\t%d\t%d", chr_mods[i].pcov, chr_mods[i].ncov);
        fprintf(out, "\n");
    }
}

int normalize_chh_bismark(int argc, char* argv[])
{
    if (argc != 5) {
        fprintf(stderr, "USAGE:\n");
        fprintf(stderr, "%s %s reference bismark normalized-bismark\n", argv[0], argv[1]);
        return 1;
    }
    const char* reference_path = argv[2];
    const char* input = argv[3];
    const char* output = argv[4];

    HbnDatabase updb(reference_path);
    ifstream in(input);
    hbn_dfopen(out, output, "w");
    ModInfo* chr_mods = nullptr;
    string line, chr;
    int last_sid = -1;
    size_t fs = 0, rs = 0;
    while (getline(in, line)) {
        const char* p = line.c_str();
        int pl = line.size();
        int i = 0;
        int j = 0;

        // chr
        if (j >= pl) HBN_ERR("corrupted bismark record %s", p);
        while (j < pl && p[j] != '\t') ++j;
        chr.assign(p+i, j - i);
        int sid = updb.seq_name2id(chr.c_str(), chr.size());
        
        if (sid != last_sid) {
            if (last_sid != -1) {
                s_dump_one_chr_mods(updb.seq_name(last_sid), updb.seq_length(last_sid), chr_mods, out);
                free(chr_mods);
            }
            last_sid = sid;
            int chr_size = updb.seq_length(last_sid);
            chr_mods = (ModInfo*)calloc(chr_size, sizeof(ModInfo));
        }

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
        hbn_assert(send - soff == 0, "%s", line.c_str());

        /// freq
        i = j + 1;
        j = i;
        if (j >= pl) HBN_ERR("corrupted bismark record %s", p);
        while (j < pl && p[j] != '\t') ++j;
        double freq = atof(p + i); 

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

        soff -= 1;
        const char* chr_seq = updb.seq_bases(sid);
        int cc0 = toupper(chr_seq[soff]);
        if (cc0 == 'C') {
            if (MethyMotifs::is_fwd_chh_motif(chr_seq + soff)) {
                ModInfo& mod = chr_mods[soff];
                mod.pcov = pcov;
                mod.ncov = ncov;
                ++fs;
            }
        } else if (cc0 == 'G') {
            if (MethyMotifs::is_rev_chh_motif(chr_seq + soff - 2)) {
                ModInfo& mod = chr_mods[soff];
                mod.pcov = pcov;
                mod.ncov = ncov;
                ++rs;
            }
        }
    }
    if (chr_mods) {
        s_dump_one_chr_mods(updb.seq_name(last_sid), updb.seq_length(last_sid), chr_mods, out);
        free(chr_mods);
    }
    hbn_fclose(out);
    fprintf(stderr, "forward-strand-sites: %zu, reverse-strand-sites: %zu\n", fs, rs);

    return 0;
}
} // __ns_normalize_chh_bismark

int chh_cov_to_bed(int argc, char* argv[])
{
    return __ns_normalize_chh_bismark::normalize_chh_bismark(argc, argv);
}