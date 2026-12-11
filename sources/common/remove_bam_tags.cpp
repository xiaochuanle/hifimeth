#include "sam_batch.hpp"
#include "hbn_aux.hpp"

#include <algorithm>
#include <mutex>
#include <set>
#include <vector>

namespace ns_rm_bam_tags {

struct OutputBam {
    int read_id;
    bam1_t* bam;
};

static SAM_Batch* G_sam = nullptr;
static std::vector<OutputBam> G_output_bams;
static std::mutex G_mutex;
static std::set<int> G_skipped_tags;

static void
parse_skipped_tags(const char* tag_list)
{
    int t0, t1, tx;
    size_t N = strlen(tag_list);
    size_t i = 0;
    fprintf(stderr, "Skipped tags:");
    while (i < N) {
        hbn_assert(i + 1 < N);
        t0 = tag_list[i];
        t1 = tag_list[i+1];
        tx = (t0 << 8) | t1;
        fprintf(stderr, "  %c%c", t0, t1);
        G_skipped_tags.insert(tx);
        if (i + 2 < N) {
            hbn_assert(tag_list[i+2] == ',');
            i += 3;
        } else {
            i += 2;
        }
    }
    fprintf(stderr, "\n");
}

static void
s_remove_skipped_tags(bam1_t* bam, const std::set<int>& skipped_tags)
{
    char tagname[2];
    for (auto s : skipped_tags) {
        int t1 = s & 255;
        int t0 = s >> 8;
        tagname[0] = t0;
        tagname[1] = t1;
        uint8_t* aux = bam_aux_get(bam, tagname);
        if (aux) bam_aux_del(bam, aux);
    }
}

static void*
s_thread_worker(void* params)
{
    while (1) {
        int read_id;
        bam1_t* bam = bam_init1();
        if (!G_sam->get_next_sam(read_id, bam)) {
            bam_destroy1(bam);
            break;
        }
        if (((read_id+1) % 10000) == 0) HBN_LOG("%10d reads processed", read_id+1);
        s_remove_skipped_tags(bam, G_skipped_tags);
        {
            std::lock_guard<std::mutex> __(G_mutex);
            G_output_bams.push_back({read_id, bam});
        }
    }
    return nullptr;
}

int remove_bam_tags_main(int argc, char* argv[])
{
    if (argc != 5) {
        fprintf(stderr, "USAGE:\n");
        fprintf(stderr, "  %s %s input-bam output-bam tag-list\n", argv[0], argv[1]);
        return 1;
    }
    const char* input_bam_path = argv[2];
    const char* output_bam_path = argv[3];
    const char* tag_list = argv[4];
    constexpr int num_threads = 16;

    parse_skipped_tags(tag_list);
    G_sam = new SAM_Batch(input_bam_path, 100000);
    sam_hdr_t* hdr = G_sam->sam_hdr();
    samFile* out = sam_open(output_bam_path, "wb");
    hts_set_threads(out, 8);
    sam_hdr_write(out, hdr);
    pthread_t jobs[num_threads];
    while (G_sam->reset_batch_read_idx()) {
        for (int i = 0; i < num_threads; ++i) {
            pthread_create(jobs + i, nullptr, s_thread_worker, nullptr);
        }
        for (int i = 0; i < num_threads; ++i) {
            pthread_join(jobs[i], nullptr);
        }
        std::sort(
            G_output_bams.begin(),
            G_output_bams.end(),
            [](const OutputBam& a, const OutputBam& b) {
                return a.read_id < b.read_id;
            }
        );
        for (auto& item : G_output_bams) {
            sam_write1(out, hdr, item.bam);
            bam_destroy1(item.bam);
        }
        G_output_bams.clear();
    }
    sam_close(out);
    delete G_sam;
    return 0;
}

} // ns_rm_bam_tags

int remove_bam_tags_main(int argc, char* argv[])
{
    return ns_rm_bam_tags::remove_bam_tags_main(argc, argv);
}
