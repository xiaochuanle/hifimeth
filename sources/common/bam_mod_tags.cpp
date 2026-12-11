#include "bam_mod_tags.hpp"

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <string>
#include <utility>
#include <vector>

BEGIN_NAME_SPACE(ns_bam_mod_tag)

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

    tagname[0] = 'M';
    tagname[1] = 'L';
    uint8_t* aux = bam_aux_get(bam, tagname);
    if (aux) bam_aux_del(bam, aux);

    tagname[0] = 'M';
    tagname[1] = 'M';
    aux = bam_aux_get(bam, tagname);
    if (aux) bam_aux_del(bam, aux);
}

/*
 * Return the complementary base for a BAM/IUPAC nucleotide code.
 *
 * MM/ML are defined relative to the original/as-sequenced sequence.
 * When BAM_FREVERSE is set, BAM SEQ is reverse-complemented, so the
 * original sequence must be reconstructed before MM is interpreted.
 */
static inline char complement_base(char c)
{
    switch (c) {
        case '=': return '=';

        case 'A': return 'T';
        case 'C': return 'G';
        case 'G': return 'C';
        case 'T': return 'A';
        case 'U': return 'A';

        case 'M': return 'K';
        case 'R': return 'Y';
        case 'S': return 'S';
        case 'V': return 'B';
        case 'W': return 'W';
        case 'Y': return 'R';
        case 'H': return 'D';
        case 'K': return 'M';
        case 'D': return 'H';
        case 'B': return 'V';

        case 'N': return 'N';

        default:
            return 'N';
    }
}


/*
 * Test whether a base in the original sequence is a candidate for
 * the MM fundamental base.
 *
 * Special cases:
 *
 *   N:
 *       Matches every position in SEQ, not only literal 'N' bases.
 *
 *   U:
 *       BAM nt16 encoding does not distinguish U from T, so U must
 *       match T when working with bam1_t.
 */
static inline bool mm_fundamental_base_matches(char fundamental,
                                               char seq_base)
{
    if (fundamental == 'N') {
        return true;
    }

    if (fundamental == 'U') {
        return seq_base == 'T';
    }

    return seq_base == fundamental;
}


static inline bool is_valid_mm_fundamental_base(char c)
{
    return c == 'A' ||
           c == 'C' ||
           c == 'G' ||
           c == 'T' ||
           c == 'U' ||
           c == 'N';
}


static inline bool is_ascii_alpha(char c)
{
    return (c >= 'A' && c <= 'Z') ||
           (c >= 'a' && c <= 'z');
}


static inline bool is_ascii_digit(char c)
{
    return c >= '0' && c <= '9';
}


static inline bool is_bam_integer_aux_type(char type)
{
    return type == 'c' ||
           type == 'C' ||
           type == 's' ||
           type == 'S' ||
           type == 'i' ||
           type == 'I';
}


/*
 * Required behavior:
 *
 * If MM exists and contains modification information but ML/Ml does
 * not exist, terminate the program immediately.
 */
[[noreturn]]
static void fatal_ml_tag_not_found()
{
    std::fputs("ML tag not found\n", stderr);
    std::fflush(stderr);
    std::exit(EXIT_FAILURE);
}


/*
 * Parse MM/ML base-modification tags.
 *
 * Coordinate convention used by this project
 * ---------------------------------------------------------------
 *
 * ModifiedBaseCall::read_pos ALWAYS stores a 0-based position on the
 * original/top/positive strand:
 *
 *       5' ------------------------------------------> 3'
 *       0                                           qlen-1
 *
 * It is independent of BAM_FREVERSE.
 *
 * In particular, for:
 *
 *       G-m
 *
 * read_pos is the position of the G on the original/top strand.
 * It is NOT the coordinate of the opposite-strand C measured from
 * that strand's own 5' end.
 *
 *
 * BAM_FREVERSE
 * ---------------------------------------------------------------
 *
 * BAM_FREVERSE is used only to recover the original/as-sequenced SEQ.
 *
 * It must NOT be used to transform ModifiedBaseCall::read_pos.
 *
 *
 * MM delta direction
 * ---------------------------------------------------------------
 *
 * Every MM group is decoded from the 5' end of the original sequence,
 * regardless of whether the MM strand is '+' or '-'.
 *
 * Therefore:
 *
 *       C+m -> count original/top-strand C bases from 5' to 3'
 *       G-m -> count original/top-strand G bases from 5' to 3'
 *
 * '-' describes the strand carrying the modification. It does not
 * reverse the delta traversal direction.
 */
bool parse_mm_and_ml_tags(bam1_t* bam,
                          ReadModifications& out_mods)
{
    /*
     * Do not leave partially parsed data in the output object.
     */
    out_mods.groups.clear();

    if (!bam) {
        return false;
    }


    // ============================================================
    // 1. Reject reads containing hard clipping
    // ============================================================
    //
    // Hard clipping removes part of the original query sequence from
    // SEQ. The MM coordinate system therefore cannot be reconstructed
    // safely under the policy used by this project.
    //
    const uint32_t* cigar = bam_get_cigar(bam);

    for (uint32_t i = 0; i < bam->core.n_cigar; ++i) {

        if (bam_cigar_op(cigar[i]) == BAM_CHARD_CLIP) {
            return false;
        }
    }


    // ============================================================
    // 2. Retrieve MM / legacy Mm
    // ============================================================

    uint8_t* mm_aux = bam_aux_get(bam, "MM");

    if (!mm_aux) {
        mm_aux = bam_aux_get(bam, "Mm");
    }

    /*
     * A read without MM has no base-modification information.
     */
    if (!mm_aux) {
        return true;
    }

    if (mm_aux[0] != 'Z') {
        std::fprintf(stderr,
                     "Invalid MM tag: expected Z type\n");
        return false;
    }

    const char* mm_cstr = bam_aux2Z(mm_aux);

    if (!mm_cstr) {
        std::fprintf(stderr,
                     "Invalid MM tag: unable to read Z string\n");
        return false;
    }

    /*
     * An empty MM string contains no modification groups.
     */
    if (mm_cstr[0] == '\0') {
        return true;
    }


    // ============================================================
    // 3. Retrieve ML / legacy Ml
    // ============================================================

    uint8_t* ml_aux = bam_aux_get(bam, "ML");

    if (!ml_aux) {
        ml_aux = bam_aux_get(bam, "Ml");
    }

    /*
     * Required project behavior:
     *
     * A non-empty MM tag must have an ML tag.
     */
    if (!ml_aux) {
        fatal_ml_tag_not_found();
    }

    /*
     * The standard representation is ML:B:C.
     */
    if (ml_aux[0] != 'B' ||
        ml_aux[1] != 'C') {

        std::fprintf(stderr,
                     "Invalid ML tag: expected B:C type\n");
        return false;
    }

    const uint32_t ml_len =
        bam_auxB_len(ml_aux);


    // ============================================================
    // 4. Obtain current SEQ length
    // ============================================================

    const int qlen = bam->core.l_qseq;

    if (qlen < 0) {
        return false;
    }


    // ============================================================
    // 5. Validate MN if present
    // ============================================================
    //
    // MN stores the SEQ length at the time MM/ML were generated.
    // If it differs from the current SEQ length, MM/ML must be
    // considered stale.
    //
    uint8_t* mn_aux = bam_aux_get(bam, "MN");

    if (mn_aux) {

        if (!is_bam_integer_aux_type(
                static_cast<char>(mn_aux[0]))) {

            std::fprintf(stderr,
                         "Invalid MN tag: expected integer type\n");
            return false;
        }

        const int64_t mn =
            bam_aux2i(mn_aux);

        if (mn != static_cast<int64_t>(qlen)) {

            std::fprintf(stderr,
                         "MN does not match current SEQ length: "
                         "MN=%lld, SEQ=%d\n",
                         static_cast<long long>(mn),
                         qlen);

            return false;
        }
    }


    // ============================================================
    // 6. Recover the original/as-sequenced sequence
    // ============================================================
    //
    // FLAG 0x10 clear:
    //
    //     BAM SEQ == original sequence
    //
    // FLAG 0x10 set:
    //
    //     BAM SEQ == reverse-complement(original sequence)
    //
    // IMPORTANT:
    //
    // This FLAG changes only how orig_seq is reconstructed.
    // It does NOT change the coordinate stored in read_pos.
    //
    const bool is_reverse =
        (bam->core.flag & BAM_FREVERSE) != 0;

    const uint8_t* bam_seq =
        bam_get_seq(bam);

    std::string orig_seq(
        static_cast<size_t>(qlen),
        'N'
    );

    if (!is_reverse) {

        for (int i = 0; i < qlen; ++i) {

            orig_seq[static_cast<size_t>(i)] =
                seq_nt16_str[
                    bam_seqi(bam_seq, i)
                ];
        }

    } else {

        for (int i = 0; i < qlen; ++i) {

            const char stored_base =
                seq_nt16_str[
                    bam_seqi(
                        bam_seq,
                        qlen - 1 - i
                    )
                ];

            orig_seq[static_cast<size_t>(i)] =
                complement_base(stored_base);
        }
    }


    // ============================================================
    // 7. Parse all MM groups into a temporary result
    // ============================================================

    ReadModifications parsed_mods;

    /*
     * ML is shared by all MM groups, so this index must advance
     * globally across the complete MM string.
     */
    size_t ml_idx = 0;

    const std::string mm(mm_cstr);

    size_t group_begin = 0;


    while (group_begin < mm.size()) {

        // --------------------------------------------------------
        // 7.1 Locate the end of the current MM group
        // --------------------------------------------------------

        const size_t semicolon =
            mm.find(';', group_begin);

        if (semicolon == std::string::npos) {

            std::fprintf(stderr,
                         "Invalid MM tag: group is missing ';'\n");
            return false;
        }

        if (semicolon == group_begin) {

            std::fprintf(stderr,
                         "Invalid MM tag: empty group\n");
            return false;
        }


        const std::string group =
            mm.substr(
                group_begin,
                semicolon - group_begin
            );

        group_begin = semicolon + 1;


        // --------------------------------------------------------
        // 7.2 Extract the MM group header
        // --------------------------------------------------------
        //
        // Examples:
        //
        //     C+m,5,12,0
        //     C+m?,5,12,0
        //     C+mh,5,12
        //     C+76792,57
        //
        const size_t first_comma =
            group.find(',');

        const std::string header =
            (first_comma == std::string::npos)
                ? group
                : group.substr(0, first_comma);


        if (header.size() < 3) {

            std::fprintf(stderr,
                         "Invalid MM tag: header is too short: %s\n",
                         header.c_str());
            return false;
        }


        // --------------------------------------------------------
        // 7.3 Fundamental base
        // --------------------------------------------------------

        const char canonical_base =
            header[0];

        if (!is_valid_mm_fundamental_base(
                canonical_base)) {

            std::fprintf(stderr,
                         "Invalid MM tag: "
                         "illegal fundamental base '%c'\n",
                         canonical_base);

            return false;
        }


        // --------------------------------------------------------
        // 7.4 Strand
        // --------------------------------------------------------

        const char strand =
            header[1];

        if (strand != '+' &&
            strand != '-') {

            std::fprintf(stderr,
                         "Invalid MM tag: illegal strand '%c'\n",
                         strand);

            return false;
        }


        // --------------------------------------------------------
        // 7.5 Optional '?' or '.' flag
        // --------------------------------------------------------

        char status_flag = '\0';

        size_t mod_code_end =
            header.size();

        if (header.back() == '?' ||
            header.back() == '.') {

            status_flag =
                header.back();

            --mod_code_end;
        }


        if (mod_code_end <= 2) {

            std::fprintf(stderr,
                         "Invalid MM tag: "
                         "missing modification code\n");

            return false;
        }


        const std::string raw_mod_code =
            header.substr(
                2,
                mod_code_end - 2
            );


        // --------------------------------------------------------
        // 7.6 Validate and expand modification codes
        // --------------------------------------------------------
        //
        // Alphabetic examples:
        //
        //     m
        //     h
        //     mh
        //     C
        //
        // Numeric example:
        //
        //     76792
        //
        // A numeric ChEBI code represents one modification.
        //
        // An alphabetic string with multiple characters represents
        // multiple possible modifications at the same positions.
        //
        bool all_alpha = true;
        bool all_digit = true;

        for (char c : raw_mod_code) {

            all_alpha =
                all_alpha &&
                is_ascii_alpha(c);

            all_digit =
                all_digit &&
                is_ascii_digit(c);
        }


        if (!all_alpha &&
            !all_digit) {

            std::fprintf(stderr,
                         "Invalid MM tag: "
                         "illegal modification code '%s'\n",
                         raw_mod_code.c_str());

            return false;
        }


        std::vector<std::string> mod_codes;

        if (all_digit) {

            /*
             * Numeric ChEBI codes are one complete modification code.
             */
            mod_codes.push_back(
                raw_mod_code
            );

        } else {

            /*
             * Compact multi-modification syntax:
             *
             *     C+mh
             *
             * is represented internally as two ModificationGroup
             * objects:
             *
             *     C+m
             *     C+h
             *
             * because the current data structure stores one
             * probability per call.
             */
            mod_codes.reserve(
                raw_mod_code.size()
            );

            for (char c : raw_mod_code) {

                mod_codes.push_back(
                    std::string(1, c)
                );
            }
        }


        // --------------------------------------------------------
        // 7.7 Build the ordered list of candidate positions
        // --------------------------------------------------------
        //
        // IMPORTANT:
        //
        // Candidate positions are ALWAYS collected from the 5' end
        // of the original/top sequence toward the 3' end.
        //
        // '+' and '-' do not change this direction.
        //
        // For example:
        //
        //     C+m -> collect C positions from left to right
        //
        //     G-m -> collect G positions from left to right
        //
        //     N+n -> every sequence position is a candidate
        //
        std::vector<int> target_positions;

        target_positions.reserve(
            static_cast<size_t>(qlen)
        );


        for (int i = 0; i < qlen; ++i) {

            if (mm_fundamental_base_matches(
                    canonical_base,
                    orig_seq[
                        static_cast<size_t>(i)
                    ])) {

                target_positions.push_back(i);
            }
        }


        // --------------------------------------------------------
        // 7.8 Decode MM delta values
        // --------------------------------------------------------
        //
        // Delta values count skipped candidates, not skipped bases.
        //
        // Example:
        //
        //     G-m,0,0,4,3
        //
        // selects:
        //
        //     1st G
        //     2nd G
        //     7th G
        //     11th G
        //
        std::vector<int> call_orig_positions;


        if (first_comma != std::string::npos) {

            size_t token_begin =
                first_comma + 1;


            if (token_begin >= group.size()) {

                std::fprintf(stderr,
                             "Invalid MM tag: empty delta\n");

                return false;
            }


            size_t next_target_idx = 0;


            while (token_begin < group.size()) {

                const size_t comma =
                    group.find(
                        ',',
                        token_begin
                    );

                const size_t token_end =
                    (comma == std::string::npos)
                        ? group.size()
                        : comma;


                if (token_end == token_begin) {

                    std::fprintf(stderr,
                                 "Invalid MM tag: "
                                 "empty delta value\n");

                    return false;
                }


                // -----------------------------------------------
                // Parse a non-negative decimal delta
                // -----------------------------------------------

                size_t delta = 0;


                for (size_t p = token_begin;
                     p < token_end;
                     ++p) {

                    const char c =
                        group[p];


                    if (!is_ascii_digit(c)) {

                        std::fprintf(stderr,
                                     "Invalid MM tag: "
                                     "delta is not a "
                                     "non-negative integer\n");

                        return false;
                    }


                    const size_t digit =
                        static_cast<size_t>(
                            c - '0'
                        );


                    if (delta >
                        (std::numeric_limits<size_t>::max()
                         - digit) / 10) {

                        std::fprintf(stderr,
                                     "Invalid MM tag: "
                                     "delta overflow\n");

                        return false;
                    }


                    delta =
                        delta * 10 + digit;
                }


                // -----------------------------------------------
                // Advance by the number of skipped candidates
                // -----------------------------------------------

                if (delta >
                    std::numeric_limits<size_t>::max()
                    - next_target_idx) {

                    std::fprintf(stderr,
                                 "Invalid MM tag: "
                                 "delta overflow\n");

                    return false;
                }


                next_target_idx += delta;


                if (next_target_idx >=
                    target_positions.size()) {

                    std::fprintf(stderr,
                                 "MM tag coordinate exceeds "
                                 "SEQ range\n");

                    return false;
                }


                call_orig_positions.push_back(
                    target_positions[
                        next_target_idx
                    ]
                );


                /*
                 * The selected candidate has now been consumed.
                 * The next delta starts from the following candidate.
                 */
                ++next_target_idx;


                if (comma ==
                    std::string::npos) {

                    break;
                }


                token_begin =
                    comma + 1;


                if (token_begin >=
                    group.size()) {

                    std::fprintf(stderr,
                                 "Invalid MM tag: "
                                 "trailing empty delta\n");

                    return false;
                }
            }
        }


        /*
         * No comma means an explicitly empty coordinate list:
         *
         *     C+m;
         *
         * This is valid.
         */


        // --------------------------------------------------------
        // 7.9 Create one internal group per modification type
        // --------------------------------------------------------

        std::vector<ModificationGroup>
            split_groups(
                mod_codes.size()
            );


        for (size_t k = 0;
             k < mod_codes.size();
             ++k) {

            ModificationGroup& g =
                split_groups[k];

            g.canonical_base =
                canonical_base;

            g.strand =
                strand;

            g.mod_code =
                mod_codes[k];

            g.status_flag =
                status_flag;

            g.calls.reserve(
                call_orig_positions.size()
            );
        }


        // --------------------------------------------------------
        // 7.10 Consume ML values
        // --------------------------------------------------------
        //
        // Compact multi-modification ML values are interleaved.
        //
        // Example:
        //
        //     MM:C+mh,5,12;
        //     ML:204,26,89,130
        //
        // means:
        //
        //     site1 m = 204
        //     site1 h = 26
        //     site2 m = 89
        //     site2 h = 130
        //
        // The current data structure expands this into:
        //
        //     C+m: 204,89
        //     C+h: 26,130
        //
        for (int orig_pos :
             call_orig_positions) {


            /*
             * CRITICAL COORDINATE RULE:
             *
             * read_pos is ALWAYS the original/top/positive-strand
             * coordinate.
             *
             * Do NOT mirror it when BAM_FREVERSE is set.
             */
            const int read_pos =
                orig_pos;


            for (size_t k = 0;
                 k < split_groups.size();
                 ++k) {


                if (ml_idx >=
                    static_cast<size_t>(ml_len)) {

                    std::fprintf(stderr,
                                 "ML contains too few "
                                 "probability values for MM\n");

                    return false;
                }


                /*
                 * ML has already been validated as B:C, therefore
                 * each element is an unsigned byte in the range
                 * 0..255.
                 */
                const int64_t probability =
                    bam_auxB2i(
                        ml_aux,
                        static_cast<int>(ml_idx)
                    );


                if (probability < 0 ||
                    probability > 255) {

                    std::fprintf(stderr,
                                 "Invalid ML probability value\n");

                    return false;
                }


                ++ml_idx;


                ModifiedBaseCall call;

                /*
                 * Always store the coordinate on the original/top
                 * strand.
                 */
                call.read_pos =
                    read_pos;

                call.scaled_prob =
                    static_cast<uint8_t>(
                        probability
                    );


                split_groups[k]
                    .calls
                    .push_back(call);
            }
        }


        // --------------------------------------------------------
        // 7.11 Append parsed groups
        // --------------------------------------------------------
        //
        // call_orig_positions are already generated in ascending
        // original/top-strand order, so read_pos is naturally sorted.
        //
        for (ModificationGroup& g :
             split_groups) {

            parsed_mods.groups.push_back(
                std::move(g)
            );
        }
    }


    // ============================================================
    // 8. ML length must exactly match the MM content
    // ============================================================

    if (ml_idx !=
        static_cast<size_t>(ml_len)) {

        std::fprintf(stderr,
                     "ML count does not match MM: "
                     "MM requires %zu probability values, "
                     "but ML provides %u\n",
                     ml_idx,
                     ml_len);

        return false;
    }


    // ============================================================
    // 9. Commit only after complete successful parsing
    // ============================================================

    out_mods =
        std::move(parsed_mods);

    return true;
}

/*
 * Internal representation used while building MM/ML.
 *
 * Under the current project convention, ModifiedBaseCall::read_pos
 * is already expressed in the original/top/positive-strand
 * coordinate system. Therefore orig_pos is simply read_pos.
 */
struct InternalCall {
    int orig_pos;
    uint8_t scaled_prob;
};


void build_one_mod_bam(bam1_t* bam,
                       const std::set<int>& skipped_tags,
                       const ReadModifications& read_mods)
{
    if (!bam) {
        std::fprintf(stderr,
                     "Cannot build MM/ML tags: bam is null\n");
        return;
    }


    /*
     * Delete an auxiliary tag if it exists.
     */
    auto remove_aux_tag = [bam](char c1, char c2) {

        char tag[2] = {c1, c2};

        uint8_t* aux = bam_aux_get(bam, tag);

        if (aux) {
            if (bam_aux_del(bam, aux) != 0) {
                HBN_ERR("Could not remove auxiliary tag %c%c "
                        "(errno: %d)",
                        c1,
                        c2,
                        errno);
            }
        }
    };


    // ============================================================
    // 1. No modification groups
    // ============================================================
    //
    // If no modification groups remain, remove all old
    // modification-related tags and return.
    //
    if (read_mods.groups.empty()) {

        s_remove_skipped_tags(
            bam,
            skipped_tags
        );

        /*
         * s_remove_skipped_tags() already removes MM and ML.
         * Remove MN and legacy draft tags as well.
         */
        remove_aux_tag('M', 'N');
        remove_aux_tag('M', 'm');
        remove_aux_tag('M', 'l');

        return;
    }


    // ============================================================
    // 2. Validate sequence length
    // ============================================================

    const int qlen =
        bam->core.l_qseq;

    if (qlen <= 0) {

        std::fprintf(stderr,
                     "Cannot build MM/ML tags: SEQ is empty\n");

        return;
    }


    // ============================================================
    // 3. Recover the original/as-sequenced sequence
    // ============================================================
    //
    // MM coordinates are defined relative to the original/top
    // sequence:
    //
    //     5' -------------------------------------> 3'
    //
    // BAM_FREVERSE affects only how BAM SEQ is stored.
    //
    // FLAG 0x10 clear:
    //
    //     BAM SEQ == original sequence
    //
    // FLAG 0x10 set:
    //
    //     BAM SEQ == reverse-complement(original sequence)
    //
    // IMPORTANT:
    //
    // BAM_FREVERSE does NOT affect ModifiedBaseCall::read_pos.
    //
    const bool is_reverse =
        (bam->core.flag & BAM_FREVERSE) != 0;

    const uint8_t* bam_seq =
        bam_get_seq(bam);

    std::string orig_seq(
        static_cast<size_t>(qlen),
        'N'
    );


    if (!is_reverse) {

        for (int i = 0;
             i < qlen;
             ++i) {

            orig_seq[
                static_cast<size_t>(i)
            ] =
                seq_nt16_str[
                    bam_seqi(
                        bam_seq,
                        i
                    )
                ];
        }

    } else {

        /*
         * BAM SEQ is currently reverse-complemented.
         *
         * Reverse-complement it again to recover the original/top
         * sequence used by MM.
         */
        for (int i = 0;
             i < qlen;
             ++i) {

            const char stored_base =
                seq_nt16_str[
                    bam_seqi(
                        bam_seq,
                        qlen - 1 - i
                    )
                ];

            orig_seq[
                static_cast<size_t>(i)
            ] =
                complement_base(
                    stored_base
                );
        }
    }


    // ============================================================
    // 4. Build MM and ML in memory first
    // ============================================================
    //
    // Do not modify the BAM record until all ReadModifications data
    // have been validated successfully.
    //
    std::string mm_tag;

    std::vector<uint8_t> ml_tag;


    for (const ModificationGroup& grp :
         read_mods.groups) {


        // --------------------------------------------------------
        // 4.1 Normalize and validate the fundamental base
        // --------------------------------------------------------

        const char canonical_base =
            static_cast<char>(
                std::toupper(
                    static_cast<unsigned char>(
                        grp.canonical_base
                    )
                )
            );


        if (!is_valid_mm_fundamental_base(
                canonical_base)) {

            std::fprintf(
                stderr,
                "Cannot build MM tag: "
                "invalid fundamental base '%c'\n",
                grp.canonical_base
            );

            return;
        }


        // --------------------------------------------------------
        // 4.2 Validate strand
        // --------------------------------------------------------
        //
        // '+' and '-' describe which strand carries the
        // modification.
        //
        // They do NOT change:
        //
        //     - read_pos
        //     - the MM traversal direction
        //     - the coordinate system
        //
        if (grp.strand != '+' &&
            grp.strand != '-') {

            std::fprintf(
                stderr,
                "Cannot build MM tag: "
                "invalid strand '%c'\n",
                grp.strand
            );

            return;
        }


        // --------------------------------------------------------
        // 4.3 Validate status flag
        // --------------------------------------------------------

        if (grp.status_flag != '\0' &&
            grp.status_flag != '?' &&
            grp.status_flag != '.') {

            std::fprintf(
                stderr,
                "Cannot build MM tag: "
                "invalid status flag '%c'\n",
                grp.status_flag
            );

            return;
        }


        // --------------------------------------------------------
        // 4.4 Validate modification code
        // --------------------------------------------------------
        //
        // The current data model stores exactly one probability per
        // ModifiedBaseCall.
        //
        // Therefore it naturally represents:
        //
        //     C+m
        //     C+h
        //     A+a
        //     G-m
        //     C+76792
        //
        // A compact multi-modification MM group such as:
        //
        //     C+mh
        //
        // requires two probabilities per position and therefore
        // cannot be represented directly by one ModificationGroup
        // with the current data structure.
        //
        // The parser expands C+mh into:
        //
        //     C+m
        //     C+h
        //
        // so normal parse -> modify -> build operation remains
        // lossless at the modification-information level.
        //
        if (grp.mod_code.empty()) {

            std::fprintf(
                stderr,
                "Cannot build MM tag: "
                "modification code is empty\n"
            );

            return;
        }


        bool all_alpha = true;
        bool all_digit = true;


        for (char c : grp.mod_code) {

            all_alpha =
                all_alpha &&
                is_ascii_alpha(c);

            all_digit =
                all_digit &&
                is_ascii_digit(c);
        }


        if (!all_alpha &&
            !all_digit) {

            std::fprintf(
                stderr,
                "Cannot build MM tag: "
                "invalid modification code '%s'\n",
                grp.mod_code.c_str()
            );

            return;
        }


        /*
         * A numeric ChEBI code such as "76792" is one modification
         * code.
         *
         * Multiple alphabetic characters such as "mh" represent a
         * compact multi-modification group and cannot be represented
         * by the current ModifiedBaseCall structure.
         */
        if (all_alpha &&
            grp.mod_code.size() != 1) {

            std::fprintf(
                stderr,
                "Cannot build MM tag: compact "
                "multi-modification code '%s' cannot be "
                "represented by the current data model\n",
                grp.mod_code.c_str()
            );

            return;
        }


        // --------------------------------------------------------
        // 4.5 Copy calls into original/top coordinates
        // --------------------------------------------------------
        //
        // THIS IS THE KEY RULE OF THE NEW CONVENTION:
        //
        // ModifiedBaseCall::read_pos is ALWAYS:
        //
        //     original/top/positive-strand 0-based position
        //
        // Therefore:
        //
        //     orig_pos = read_pos
        //
        // regardless of BAM_FREVERSE.
        //
        // DO NOT do:
        //
        //     qlen - 1 - read_pos
        //
        std::vector<InternalCall> orig_calls;

        orig_calls.reserve(
            grp.calls.size()
        );


        for (const ModifiedBaseCall& call :
             grp.calls) {


            if (call.read_pos < 0 ||
                call.read_pos >= qlen) {

                std::fprintf(
                    stderr,
                    "Cannot build MM tag: "
                    "read position %d is outside "
                    "the valid range [0, %d)\n",
                    call.read_pos,
                    qlen
                );

                return;
            }


            InternalCall internal_call;

            /*
             * read_pos is already in the MM/original coordinate
             * system.
             */
            internal_call.orig_pos =
                call.read_pos;

            internal_call.scaled_prob =
                call.scaled_prob;


            // ----------------------------------------------------
            // Verify that read_pos points to a valid fundamental
            // base in the original/top sequence
            // ----------------------------------------------------
            //
            // Examples:
            //
            //     C+m:
            //         read_pos must point to a C.
            //
            //     G-m:
            //         read_pos must point to a G.
            //
            //     N+n:
            //         every sequence position is valid.
            //
            //     U+...:
            //         BAM stores U as T, so the helper handles U/T.
            //
            if (!mm_fundamental_base_matches(
                    canonical_base,
                    orig_seq[
                        static_cast<size_t>(
                            internal_call.orig_pos
                        )
                    ])) {

                std::fprintf(
                    stderr,
                    "Cannot build MM tag: "
                    "position %d does not match "
                    "fundamental base '%c'\n",
                    call.read_pos,
                    canonical_base
                );

                return;
            }


            orig_calls.push_back(
                internal_call
            );
        }


        // --------------------------------------------------------
        // 4.6 Sort calls in original/top 5' -> 3' order
        // --------------------------------------------------------
        //
        // Both '+' and '-' groups use exactly the same direction.
        //
        // Example:
        //
        //     C+m
        //
        // counts original/top C bases:
        //
        //     5' -> 3'
        //
        // and:
        //
        //     G-m
        //
        // counts original/top G bases:
        //
        //     5' -> 3'
        //
        // '-' means that the actual modification is on the opposite
        // strand. It does NOT mean reverse delta encoding.
        //
        std::sort(
            orig_calls.begin(),
            orig_calls.end(),
            [](const InternalCall& a,
               const InternalCall& b) {

                return a.orig_pos <
                       b.orig_pos;
            }
        );


        // --------------------------------------------------------
        // 4.7 Reject duplicate positions within one group
        // --------------------------------------------------------
        //
        // An MM delta sequence selects each canonical candidate at
        // most once within one group.
        //
        for (size_t i = 1;
             i < orig_calls.size();
             ++i) {

            if (orig_calls[i - 1].orig_pos ==
                orig_calls[i].orig_pos) {

                std::fprintf(
                    stderr,
                    "Cannot build MM tag: "
                    "duplicate modification position %d "
                    "within one group\n",
                    orig_calls[i].orig_pos
                );

                return;
            }
        }


        // --------------------------------------------------------
        // 4.8 Write MM group header
        // --------------------------------------------------------

        mm_tag.push_back(
            canonical_base
        );

        mm_tag.push_back(
            grp.strand
        );

        mm_tag.append(
            grp.mod_code
        );


        if (grp.status_flag == '?' ||
            grp.status_flag == '.') {

            mm_tag.push_back(
                grp.status_flag
            );
        }


        // --------------------------------------------------------
        // 4.9 Delta encode calls
        // --------------------------------------------------------
        //
        // Delta counts skipped occurrences of the fundamental base,
        // not skipped nucleotide positions.
        //
        // Example:
        //
        //     G-m,0,0,4,3;
        //
        // means:
        //
        //     1st G  -> call
        //     2nd G  -> call
        //     skip 4 Gs
        //     7th G  -> call
        //     skip 3 Gs
        //     11th G -> call
        //
        // All counting is performed on orig_seq from 5' -> 3'.
        //
        int scan_pos = 0;


        for (const InternalCall& call :
             orig_calls) {


            size_t delta = 0;


            /*
             * Count canonical candidates between the previous called
             * candidate and the current one.
             */
            for (int pos = scan_pos;
                 pos < call.orig_pos;
                 ++pos) {

                if (mm_fundamental_base_matches(
                        canonical_base,
                        orig_seq[
                            static_cast<size_t>(
                                pos
                            )
                        ])) {

                    ++delta;
                }
            }


            mm_tag.push_back(',');

            mm_tag.append(
                std::to_string(delta)
            );


            /*
             * ML values must be emitted in exactly the same order as
             * their corresponding MM calls.
             */
            ml_tag.push_back(
                call.scaled_prob
            );


            /*
             * The current canonical candidate has been consumed.
             */
            scan_pos =
                call.orig_pos + 1;
        }


        /*
         * Empty call lists are valid and produce, for example:
         *
         *     C+m;
         *
         * No ML value is added for such a group.
         */
        mm_tag.push_back(';');
    }


    // ============================================================
    // 5. Validate output sizes
    // ============================================================

    if (ml_tag.size() >
        static_cast<size_t>(
            std::numeric_limits<uint32_t>::max()
        )) {

        std::fprintf(
            stderr,
            "Cannot build ML tag: "
            "too many probability values\n"
        );

        return;
    }


    /*
     * bam_aux_update_str() accepts an int length.
     *
     * Include the terminating NUL explicitly so the call is also
     * compatible with older HTSlib behavior.
     */
    if (mm_tag.size() + 1 >
        static_cast<size_t>(
            std::numeric_limits<int>::max()
        )) {

        std::fprintf(
            stderr,
            "Cannot build MM tag: "
            "MM string is too large\n"
        );

        return;
    }


    // ============================================================
    // 6. Validation succeeded: remove old tags
    // ============================================================
    //
    // Only modify the BAM record after all groups have been
    // validated successfully.
    //
    s_remove_skipped_tags(
        bam,
        skipped_tags
    );


    /*
     * Remove legacy draft names if present.
     */
    remove_aux_tag('M', 'm');
    remove_aux_tag('M', 'l');


    /*
     * Remove the previous MN before writing the new one.
     */
    remove_aux_tag('M', 'N');


    // ============================================================
    // 7. Write MM:Z
    // ============================================================

    char tagname[2];

    tagname[0] = 'M';
    tagname[1] = 'M';


    if (bam_aux_update_str(
            bam,
            tagname,
            static_cast<int>(
                mm_tag.size() + 1
            ),
            mm_tag.c_str()
        ) != 0) {

        HBN_ERR(
            "Could not add/update MM tag "
            "(errno: %d)",
            errno
        );
    }


    // ============================================================
    // 8. Write ML:B:C
    // ============================================================
    //
    // ML is written whenever MM is written.
    //
    // If all MM groups have empty call lists, ML is written as a
    // zero-length B:C array. Current HTSlib handles a zero-item
    // array without dereferencing the data pointer. :contentReference[oaicite:0]{index=0}
    //
    tagname[0] = 'M';
    tagname[1] = 'L';


    void* ml_data =
        ml_tag.empty()
            ? nullptr
            : static_cast<void*>(
                  ml_tag.data()
              );


    if (bam_aux_update_array(
            bam,
            tagname,
            'C',
            static_cast<uint32_t>(
                ml_tag.size()
            ),
            ml_data
        ) != 0) {

        HBN_ERR(
            "Could not add/update ML tag "
            "(errno: %d)",
            errno
        );
    }


    // ============================================================
    // 9. Write MN:i
    // ============================================================
    //
    // MN stores the SEQ length corresponding to the newly generated
    // MM/ML tags.
    //
    tagname[0] = 'M';
    tagname[1] = 'N';


    if (bam_aux_update_int(
            bam,
            tagname,
            qlen
        ) != 0) {

        HBN_ERR(
            "Could not add/update MN tag "
            "(errno: %d)",
            errno
        );
    }
}

void find_or_add_5mc_tags(ReadModifications& mods,
                          ModificationGroup*& fwd_5mc,
                          ModificationGroup*& rev_5mc)
{
    /*
     * Do not keep pointers while searching or inserting groups.
     *
     * std::vector::push_back() may reallocate the underlying storage,
     * which would invalidate pointers obtained before the insertion.
     *
     * Therefore, we first remember indices, add any missing groups,
     * and obtain the final pointers only after the vector structure
     * is stable.
     */
    size_t fwd_idx = static_cast<size_t>(-1);
    size_t rev_idx = static_cast<size_t>(-1);

    const size_t invalid_idx = static_cast<size_t>(-1);


    // ============================================================
    // 1. Search for existing 5mC groups
    // ============================================================
    //
    // Forward-strand 5mC:
    //
    //     C+m
    //
    // Reverse/opposite-strand 5mC:
    //
    //     G-m
    //
    // For G-m, G is the anchor base on the original/as-sequenced
    // strand, while the actual modified C is on the opposite strand.
    //
    for (size_t i = 0; i < mods.groups.size(); ++i) {

        const ModificationGroup& grp = mods.groups[i];

        const char canonical_base =
            static_cast<char>(
                std::toupper(
                    static_cast<unsigned char>(
                        grp.canonical_base
                    )
                )
            );


        /*
         * Keep the first matching group if duplicates are present.
         *
         * Normally there should be only one logical C+m group and
         * one logical G-m group in ReadModifications.
         */
        if (fwd_idx == invalid_idx &&
            canonical_base == 'C' &&
            grp.strand == '+' &&
            grp.mod_code == "m") {

            fwd_idx = i;
        }


        if (rev_idx == invalid_idx &&
            canonical_base == 'G' &&
            grp.strand == '-' &&
            grp.mod_code == "m") {

            rev_idx = i;
        }


        if (fwd_idx != invalid_idx &&
            rev_idx != invalid_idx) {

            break;
        }
    }


    // ============================================================
    // 2. Reserve enough space before adding missing groups
    // ============================================================
    //
    // This is not strictly required because pointers are assigned
    // only after all insertions are finished, but reserving the final
    // size avoids unnecessary vector reallocations.
    //
    size_t additional_groups = 0;

    if (fwd_idx == invalid_idx) {
        ++additional_groups;
    }

    if (rev_idx == invalid_idx) {
        ++additional_groups;
    }

    if (additional_groups > 0) {
        mods.groups.reserve(
            mods.groups.size() + additional_groups
        );
    }


    // ============================================================
    // 3. Add C+m if it does not already exist
    // ============================================================

    if (fwd_idx == invalid_idx) {

        ModificationGroup grp;

        grp.canonical_base = 'C';
        grp.strand = '+';
        grp.mod_code = "m";
        grp.status_flag = '\0';
        grp.calls.clear();

        mods.groups.push_back(std::move(grp));

        fwd_idx = mods.groups.size() - 1;
    }


    // ============================================================
    // 4. Add G-m if it does not already exist
    // ============================================================

    if (rev_idx == invalid_idx) {

        ModificationGroup grp;

        grp.canonical_base = 'G';
        grp.strand = '-';
        grp.mod_code = "m";
        grp.status_flag = '\0';
        grp.calls.clear();

        mods.groups.push_back(std::move(grp));

        rev_idx = mods.groups.size() - 1;
    }


    // ============================================================
    // 5. Obtain pointers only after all insertions are complete
    // ============================================================
    //
    // At this point no further push_back() operation is performed,
    // so these pointers remain valid until mods.groups is modified
    // again in a way that reallocates the vector.
    //
    fwd_5mc = &mods.groups[fwd_idx];
    rev_5mc = &mods.groups[rev_idx];
}

void find_5mc_tags(ReadModifications& mods,
                   ModificationGroup*& fwd_5mc,
                   ModificationGroup*& rev_5mc)
{
    // Initialize both outputs to nullptr.
    fwd_5mc = nullptr;
    rev_5mc = nullptr;

    for (auto& grp : mods.groups) {

        const char canonical_base =
            static_cast<char>(
                std::toupper(
                    static_cast<unsigned char>(
                        grp.canonical_base
                    )
                )
            );

        /*
         * Forward-strand 5mC:
         *
         *     C+m
         */
        if (fwd_5mc == nullptr &&
            canonical_base == 'C' &&
            grp.strand == '+' &&
            grp.mod_code == "m") {

            fwd_5mc = &grp;
        }

        /*
         * Opposite-strand 5mC:
         *
         *     G-m
         *
         * G is the anchor base on the original/as-sequenced strand,
         * while the modified C is on the opposite strand.
         */
        if (rev_5mc == nullptr &&
            canonical_base == 'G' &&
            grp.strand == '-' &&
            grp.mod_code == "m") {

            rev_5mc = &grp;
        }

        // Stop as soon as both groups have been found.
        if (fwd_5mc != nullptr &&
            rev_5mc != nullptr) {

            break;
        }
    }
}


void find_5mc_tags(const ReadModifications& mods,
                   const ModificationGroup*& fwd_5mc,
                   const ModificationGroup*& rev_5mc)
{
    // Initialize both outputs to nullptr.
    fwd_5mc = nullptr;
    rev_5mc = nullptr;

    for (const auto& grp : mods.groups) {

        const char canonical_base =
            static_cast<char>(
                std::toupper(
                    static_cast<unsigned char>(
                        grp.canonical_base
                    )
                )
            );

        /*
         * Forward-strand 5mC:
         *
         *     C+m
         */
        if (fwd_5mc == nullptr &&
            canonical_base == 'C' &&
            grp.strand == '+' &&
            grp.mod_code == "m") {

            fwd_5mc = &grp;
        }

        /*
         * Opposite-strand 5mC:
         *
         *     G-m
         */
        if (rev_5mc == nullptr &&
            canonical_base == 'G' &&
            grp.strand == '-' &&
            grp.mod_code == "m") {

            rev_5mc = &grp;
        }

        // Stop as soon as both groups have been found.
        if (fwd_5mc != nullptr &&
            rev_5mc != nullptr) {

            break;
        }
    }
}

END_NAME_SPACE(ns_bam_mod_tag)