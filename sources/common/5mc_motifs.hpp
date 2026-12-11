#pragma once

#include "hbn_aux.hpp"

#include <cctype>
#include <cstdint>
#include <cstring>

#include <array>
#include <vector>

struct MotifMappedSite
{
    int fwd_qoff;
    int soff;
};

// 内部辅助实现命名空间（先于类完全定义）
namespace detail_motif {

    enum Type : uint8_t {
        NONE = 0,
        CPG  = 1 << 0,  // 0001
        CHG  = 1 << 1,  // 0010
        CHH  = 1 << 2   // 0100
    };

    // A -> 0, C -> 1, G -> 2, T -> 3
    constexpr uint8_t base_to_2bit(char c) {
        return (c == 'C' || c == 'c') ? 1 :
               (c == 'G' || c == 'g') ? 2 :
               (c == 'T' || c == 't') ? 3 : 0;
    }

    // 2-bit 反向互补: A(0)<->T(3), C(1)<->G(2)
    constexpr uint8_t comp_2bit(uint8_t b) {
        return 3 - b;
    }

    // 编译期生成正链表 (目标胞嘧啶位于 s0，即 C=1)
    constexpr std::array<uint8_t, 64> create_fwd_table() {
        std::array<uint8_t, 64> table{};
        for (int b0 = 0; b0 < 4; ++b0) {
            for (int b1 = 0; b1 < 4; ++b1) {
                for (int b2 = 0; b2 < 4; ++b2) {
                    int hash = (b0 << 4) | (b1 << 2) | b2;
                    uint8_t type = NONE;

                    if (b0 == 1) { // 必须以 C 开头
                        if (b1 == 2) {
                            type |= CPG;        // C - G - N
                        } else if (b2 == 2) {
                            type |= CHG;        // C - H - G
                        } else {
                            type |= CHH;        // C - H - H
                        }
                    }
                    table[hash] = type;
                }
            }
        }
        return table;
    }

    // 编译期生成负链表 (目标胞嘧啶在负链，正链呈现为 s2=G=2)
    constexpr std::array<uint8_t, 64> create_rev_table() {
        std::array<uint8_t, 64> table{};
        for (int b0 = 0; b0 < 4; ++b0) {
            for (int b1 = 0; b1 < 4; ++b1) {
                for (int b2 = 0; b2 < 4; ++b2) {
                    int hash = (b0 << 4) | (b1 << 2) | b2;
                    uint8_t type = NONE;

                    if (b2 == 2) { // 负链位点对应正链末尾是 G
                        uint8_t r1 = comp_2bit(b1); // 负链第 2 碱基
                        uint8_t r2 = comp_2bit(b0); // 负链第 3 碱基

                        if (r1 == 2) {
                            type |= CPG;        // 负链呈 C - G - N
                        } else if (r2 == 2) {
                            type |= CHG;        // 负链呈 C - H - G
                        } else {
                            type |= CHH;        // 负链呈 C - H - H
                        }
                    }
                    table[hash] = type;
                }
            }
        }
        return table;
    }

} // namespace detail_motif


class MethyMotifs {
public:
    enum Type : uint8_t {
        NONE = detail_motif::NONE,
        CPG  = detail_motif::CPG,
        CHG  = detail_motif::CHG,
        CHH  = detail_motif::CHH
    };

    // 此时 create_fwd_table 和 create_rev_table 已经完全定义，常量初始化 100% 成功！
    static constexpr std::array<uint8_t, 64> G_fwd_motif = detail_motif::create_fwd_table();
    static constexpr std::array<uint8_t, 64> G_rev_motif = detail_motif::create_rev_table();

    static inline uint8_t get_hash_3mer(const char* seq) {
        return (detail_motif::base_to_2bit(seq[0]) << 4) | 
               (detail_motif::base_to_2bit(seq[1]) << 2) | 
                detail_motif::base_to_2bit(seq[2]);
    }

    // ---------------- 正链查询接口 ----------------

    static inline uint8_t get_fwd_motif_type(const char* seq) {
        return G_fwd_motif[get_hash_3mer(seq)];
    }
    static inline bool is_fwd_cpg_motif(const char* seq) {
        return (G_fwd_motif[get_hash_3mer(seq)] & CPG) != 0;
    }
    static inline bool is_fwd_chg_motif(const char* seq) {
        return (G_fwd_motif[get_hash_3mer(seq)] & CHG) != 0;
    }
    static inline bool is_fwd_chh_motif(const char* seq) {
        return (G_fwd_motif[get_hash_3mer(seq)] & CHH) != 0;
    }

    // ---------------- 负链查询接口 ----------------

    static inline uint8_t get_rev_motif_type(const char* seq) {
        return G_rev_motif[get_hash_3mer(seq)];
    }
    static inline bool is_rev_cpg_motif(const char* seq) {
        return (G_rev_motif[get_hash_3mer(seq)] & CPG) != 0;
    }
    static inline bool is_rev_chg_motif(const char* seq) {
        return (G_rev_motif[get_hash_3mer(seq)] & CHG) != 0;
    }
    static inline bool is_rev_chh_motif(const char* seq) {
        return (G_rev_motif[get_hash_3mer(seq)] & CHH) != 0;
    }
};

void extract_cpg_sites(const char* seq, const int seq_size, std::vector<int>& sites);
void extract_cpg_sites_asym(const char* seq, const int seq_size, std::vector<int>& sites);
void extract_cpg_mapped_sites(const char* fwd_rqs, const char* rev_rqs, const int qsize,
    const int qdir, const char* qas, const char* sas, const int as_size,
    const int* qpos, const int* spos,
    std::vector<MotifMappedSite>& mapped_sites);
void extract_cpg_mapped_sites_asym(const char* fwd_rqs, const char* rev_rqs, const int qsize,
    const int qdir, const char* qas, const char* sas, const int as_size,
    const int* qpos, const int* spos,
    std::vector<MotifMappedSite>& mapped_sites);

void extract_chg_sites(const char* seq, const int seq_size, std::vector<int>& sites);
void extract_chg_mapped_sites(const char* fwd_rqs, const char* rev_rqs, const int qsize,
    const int qdir, const char* qas, const char* sas, const int as_size,
    const int* qpos, const int* spos,
    std::vector<MotifMappedSite>& mapped_sites);

void extract_chh_sites(const char* seq, const int seq_size, std::vector<int>& sites);
void extract_chh_mapped_sites(const char* fwd_rqs, const char* rev_rqs, const int qsize,
    const int qdir, const char* qas, const char* sas, const int as_size,
    const int* qpos, const int* spos,
    std::vector<MotifMappedSite>& mapped_sites);