#include "5mc_motifs.hpp"

void extract_cpg_sites(const char* seq, const int seq_size, std::vector<int>& sites)
{
    for (int i = 0; i + 1 < seq_size; ++i) {
        if (toupper(seq[i]) == 'C' && toupper(seq[i+1]) == 'G') sites.push_back(i);
    }
}

void extract_cpg_sites_asym(const char* seq, const int seq_size, std::vector<int>& sites)
{
    for (int i = 0; i + 1 < seq_size; ++i) {
        if (toupper(seq[i]) == 'C' && toupper(seq[i+1]) == 'G') {
            sites.push_back(i);
            sites.push_back(i+1);
        }
    }
}

void extract_cpg_mapped_sites(const char* fwd_rqs, const char* rev_rqs, const int qsize,
    const int qdir, const char* qas, const char* sas, const int as_size,
    const int* qpos, const int* spos,
    std::vector<MotifMappedSite>& mapped_sites)
{
    MotifMappedSite M;
    for (int i = 0; i + 1 < as_size; ++i) {
        if (qas[i] != 'C' || qas[i+1] != 'G' || sas[i] != 'C' || sas[i+1] != 'G') continue;
        if (qdir == FWD) {
            int qoff = qpos[i];
            bool r = fwd_rqs[qoff] == 'C' && fwd_rqs[qoff+1] == 'G';
            hbn_assert(r);
            M.fwd_qoff = qoff;
        } else {
            int qoff = qpos[i];
            bool r = rev_rqs[qoff] == 'C' && rev_rqs[qoff+1] == 'G';
            hbn_assert(r);
            qoff = qsize - 1 - (qoff + 1);
            r = fwd_rqs[qoff] == 'C' && fwd_rqs[qoff+1] == 'G';
            hbn_assert(r);
            M.fwd_qoff = qoff;
        }
        M.soff = spos[i];
        mapped_sites.push_back(M);
    }
}

void extract_cpg_mapped_sites_asym(const char* fwd_rqs, const char* rev_rqs, const int qsize,
    const int qdir, const char* qas, const char* sas, const int as_size,
    const int* qpos, const int* spos,
    std::vector<MotifMappedSite>& mapped_sites)
{
    MotifMappedSite M;
    for (int i = 0; i + 1 < as_size; ++i) {
        if (qas[i] != 'C' || qas[i+1] != 'G' || sas[i] != 'C' || sas[i+1] != 'G') {
            continue;
        }
        if (qdir == FWD) {
            int qoff = qpos[i];
            bool r = (fwd_rqs[qoff] == 'C' && fwd_rqs[qoff+1] == 'G');
            hbn_assert(r);

            M.fwd_qoff = qoff;
            M.soff = spos[i];
            mapped_sites.push_back(M);

            ++M.fwd_qoff;
            ++M.soff;
            mapped_sites.push_back(M);
        }  else {
            int k = qpos[i];
            bool r = (rev_rqs[k] == 'C' && rev_rqs[k+1] == 'G');
            hbn_assert(r);

            int qoff_g = qsize - 1 - k;
            r = (fwd_rqs[qoff_g - 1] == 'C' && fwd_rqs[qoff_g] == 'G');
            hbn_assert(r);

            M.fwd_qoff = qoff_g;
            M.soff = spos[i];
            mapped_sites.push_back(M);

            int qoff_c = qsize - 1 - (k + 1);
            r = (fwd_rqs[qoff_c] == 'C' && fwd_rqs[qoff_c + 1] == 'G');
            hbn_assert(r);

            M.fwd_qoff = qoff_c;
            M.soff = spos[i] + 1;
            mapped_sites.push_back(M);
        }
    }
}

void extract_chg_sites(const char* seq, const int seq_size, std::vector<int>& sites)
{
    for (int i = 0; i + 2 < seq_size; ++i) {
        if (seq[i] != 'C' || seq[i+2] != 'G') continue;
        if (seq[i+1] != 'G') sites.push_back(i);
        if (seq[i+1] != 'C') sites.push_back(i+2);
    }
}

void extract_chg_mapped_sites(const char* fwd_rqs, const char* rev_rqs, const int qsize,
    const int qdir, const char* qas, const char* sas, const int as_size,
    const int* qpos, const int* spos,
    std::vector<MotifMappedSite>& mapped_sites)
{
    MotifMappedSite M;
    for (int i = 0; i + 2 < as_size; ++i) {
        if (qas[i] != 'C' || qas[i+2] != 'G' || qas[i+1] == '-' || strncmp(qas + i, sas + i, 3) != 0) {
            continue;
        }
        if (spos[i+2] != spos[i] + 2 || qpos[i+2] != qpos[i] + 2) {
            continue;
        }

        if (qas[i+1] != 'G') {
            if (qdir == FWD) {
                int qoff = qpos[i];
                bool r = MethyMotifs::is_fwd_chg_motif(fwd_rqs + qoff);
                hbn_assert(r);
                M.fwd_qoff = qoff;
            } else {
                int qoff = qpos[i];
                bool r = MethyMotifs::is_fwd_chg_motif(rev_rqs + qoff);
                hbn_assert(r);

                qoff = qsize - 1 - qoff;
                r = MethyMotifs::is_rev_chg_motif(fwd_rqs + qoff - 2);
                hbn_assert(r);
                M.fwd_qoff = qoff;
            }
            M.soff = spos[i];
            mapped_sites.push_back(M);
        }

        if (qas[i+1] != 'C') {
            if (qdir == FWD) {
                int qoff = qpos[i+2];
                bool r = MethyMotifs::is_rev_chg_motif(fwd_rqs + qoff - 2);
                hbn_assert(r);
                M.fwd_qoff = qoff;

                qoff = qsize - 1 - qoff;
                r = MethyMotifs::is_fwd_chg_motif(rev_rqs + qoff);
                hbn_assert(r);
            } else {
                int qoff = qpos[i+2];
                bool r = MethyMotifs::is_rev_chg_motif(rev_rqs + qoff - 2);
                hbn_assert(r);

                qoff = qsize - 1 - qoff;
                r = MethyMotifs::is_fwd_chg_motif(fwd_rqs + qoff);
                hbn_assert(r);
                M.fwd_qoff = qoff;
            }
            M.soff = spos[i+2];
            mapped_sites.push_back(M);
        }
    }
}

void extract_chh_sites(const char* seq, const int seq_size, std::vector<int>& sites)
{
    for (int i = 0; i + 2 < seq_size; ++i) {
        if (seq[i] == 'C') {
            if (MethyMotifs::is_fwd_chh_motif(seq + i)) {
                sites.push_back(i);
            }
        } 
        else if (seq[i+2] == 'G') {
            if (MethyMotifs::is_rev_chh_motif(seq + i)) {
                sites.push_back(i + 2);
            }
        }
    }
}

void extract_chh_mapped_sites(const char* fwd_rqs, const char* rev_rqs, const int qsize,
    const int qdir, const char* qas, const char* sas, const int as_size,
    const int* qpos, const int* spos,
    std::vector<MotifMappedSite>& mapped_sites)
{
    MotifMappedSite M;
    for (int i = 0; i + 2 < as_size; ++i) {
        if (strncmp(qas + i, sas + i, 3) != 0) continue;
        if (qas[i] == '-' || qas[i+1] == '-' || qas[i+2] == '-') continue;
        if (spos[i+2] != spos[i] + 2 || qpos[i+2] != qpos[i] + 2) continue;

        if (sas[i] == 'C') {
            if (!MethyMotifs::is_fwd_chh_motif(sas + i)) continue;

            if (qdir == FWD) {
                int qoff = qpos[i];
                bool r = (fwd_rqs[qoff] == 'C') && MethyMotifs::is_fwd_chh_motif(fwd_rqs + qoff);
                hbn_assert(r);

                M.fwd_qoff = qoff;
            } else {
                int k = qpos[i];
                bool r = (rev_rqs[k] == 'C') && MethyMotifs::is_fwd_chh_motif(rev_rqs + k);
                hbn_assert(r);

                int qoff_g = qsize - 1 - k;
                r = (fwd_rqs[qoff_g] == 'G') && MethyMotifs::is_rev_chh_motif(fwd_rqs + qoff_g - 2);
                hbn_assert(r);

                M.fwd_qoff = qoff_g;
            }

            M.soff = spos[i];
            mapped_sites.push_back(M);
        }
        else if (sas[i+2] == 'G') {
            if (!MethyMotifs::is_rev_chh_motif(sas + i)) continue;

            if (qdir == FWD) {
                int qoff_g = qpos[i+2];
                bool r = (fwd_rqs[qoff_g] == 'G') && MethyMotifs::is_rev_chh_motif(fwd_rqs + qoff_g - 2);
                hbn_assert(r);

                int rev_qoff_c = qsize - 1 - qoff_g;
                r = (rev_rqs[rev_qoff_c] == 'C') && MethyMotifs::is_fwd_chh_motif(rev_rqs + rev_qoff_c);
                hbn_assert(r);

                M.fwd_qoff = qoff_g;
            } else {
                int k = qpos[i+2];
                bool r = (rev_rqs[k] == 'G') && MethyMotifs::is_rev_chh_motif(rev_rqs + k - 2);
                hbn_assert(r);

                int qoff_c = qsize - 1 - k;
                r = (fwd_rqs[qoff_c] == 'C') && MethyMotifs::is_fwd_chh_motif(fwd_rqs + qoff_c);
                hbn_assert(r);

                M.fwd_qoff = qoff_c;
            }

            M.soff = spos[i+2];
            mapped_sites.push_back(M);
        }
    }
}