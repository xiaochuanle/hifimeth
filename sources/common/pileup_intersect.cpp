#include "arg_parse.hpp"
#include "hbn_aux.hpp"
#include "line_reader.hpp"
#include "pdqsort.h"
#include "sparse_set.h"

#include <cmath>
#include <map>
#include <numeric>
#include <string>
#include <vector>

namespace ns_pileup_intersect {

static int G_min_cov = 1;
static int G_max_cov = 200;

struct BobHenkin_u64tou64
{
    u64 operator()(uint64_t key) const {
        key = (~key) + (key << 21); // key = (key << 21) - key - 1;
        key = key ^ (key >> 24);
        key = (key + (key << 3)) + (key << 8); // key * 265
        key = key ^ (key >> 14);
        key = (key + (key << 2)) + (key << 4); // key * 21
        key = key ^ (key >> 28);
        key = key + (key << 31);
        return key;
    }

    u64 operator()(uint64_t key, uint64_t mask) const {
        key = (~key) + (key << 21); // key = (key << 21) - key - 1;
        key &= mask;
        key = key ^ (key >> 24);
        key = (key + (key << 3)) + (key << 8); // key * 265
        key &= mask;
        key = key ^ (key >> 14);
        key = (key + (key << 2)) + (key << 4); // key * 21
        key &= mask;
        key = key ^ (key >> 28);
        key = key + (key << 31);
        key &= mask;
        return key;
    }
};

static void
s_load_bed_genomic_sites(const char* path,
    std::map<std::string, int>& chr_name2id, 
    tsl::sparse_set<uint64_t, BobHenkin_u64tou64>& genomic_sites)
{
    HbnLineReader in(path);
    std::string line;
    std::string last_chr;
    int last_sid = -1;
    while (!in.AtEOF()) {
        ++in;
        auto vline = *in;
        line.assign(vline.first, vline.second);
        auto cols = split_cstr(line.c_str(), line.size(), '\t');

        int pcov = atoi(cols[4].first);
        int ncov = atoi(cols[5].first);
	if (pcov + ncov < G_min_cov) continue;
	if (pcov + ncov > G_max_cov) continue;
        
        if ((cols[0].second != last_chr.size()) || strncmp(cols[0].first, last_chr.c_str(), cols[0].second)) {
            last_chr.assign(cols[0].first, cols[0].second);
            auto iter = chr_name2id.find(last_chr);
            if (iter == chr_name2id.end()) {
                last_sid = chr_name2id.size();
                chr_name2id[last_chr] = last_sid;
            } else {
                last_sid = iter->second;
            }
        }

        u64 sid = last_sid;
        u64 soff = atoi(cols[1].first);
        u64 methy_id = (sid<<32) | soff;
        genomic_sites.insert(methy_id);
    }
}

int pileup_intersect_main(int argc, char* argv[])
{
    if (argc != 5) {
        fprintf(stderr, "USAGE:\n");
        fprintf(stderr, "  %s %s min-cov bed1 bed2\n", argv[0], argv[1]);
        return 1;
    }
    G_min_cov = atoi(argv[2]);
    const char* bed1_path = argv[3];
    const char* bed2_path = argv[4];
    fprintf(stderr, "min-cov: %d\n", G_min_cov);

    std::map<std::string, int> chr_name2id;
    tsl::sparse_set<uint64_t, BobHenkin_u64tou64> genomic_sites;
    s_load_bed_genomic_sites(bed1_path, chr_name2id, genomic_sites);
    FILE* out = stdout;

    HbnLineReader in(bed2_path);
    std::string line;
    std::string last_chr;
    int last_sid = -1;
    while (!in.AtEOF()) {
        ++in;
        auto vline = *in;
        line.assign(vline.first, vline.second);
        auto cols = split_cstr(line.c_str(), line.size(), '\t');

        int pcov = atoi(cols[4].first);
        int ncov = atoi(cols[5].first);
	if (pcov + ncov < G_min_cov) continue;
	if (pcov + ncov > G_max_cov) continue;
        
        if ((cols[0].second != last_chr.size()) || strncmp(cols[0].first, last_chr.c_str(), cols[0].second)) {
            last_chr.assign(cols[0].first, cols[0].second);
            auto iter = chr_name2id.find(last_chr);
            if (iter == chr_name2id.end()) {
                last_sid = -1;
            } else {
                last_sid = iter->second;
            }
        }
        if (last_sid == -1) continue;

        u64 sid = last_sid;
        u64 soff = atoi(cols[1].first);
        u64 methy_id = (sid<<32) | soff;
        if (genomic_sites.find(methy_id) == genomic_sites.end()) continue;

        fprintf(out, "%s\n", line.c_str(), line.size());
    }

    return 0;
}

} // ns_pileup_intersect

int pileup_intersect_main(int argc, char* argv[])
{
    return ns_pileup_intersect::pileup_intersect_main(argc, argv);
}
