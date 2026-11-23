#pragma once

#include "common.hpp"
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <unordered_map>
#include <unordered_set>

namespace strata {
namespace lr {

// Universal HPC minimizer (l = 17, 34-bit canonical HPC 17-mer)
static constexpr int MINI_L = 17;
static constexpr uint64_t MINI_MASK = (1ULL << (2 * MINI_L)) - 1ULL;
// Density d = 0.006 -> ~1 minimizer per 167 HPC bp (~225 raw bp)
static constexpr uint64_t MINI_HASH_THR = (uint64_t)(0.006 * (double)UINT64_MAX);

struct MiniOcc {
    uint64_t sym;     // (canonical_34bit << 1) | strand (0=fwd, 1=rc)
    uint32_t pos;     // raw base start position in read (start of HPC 17-mer)
    uint16_t raw_len; // raw base span of this HPC 17-mer (end - start)
};

static inline uint64_t mini_code(uint64_t sym) { return sym >> 1; }
static inline uint8_t  mini_strand(uint64_t sym) { return (uint8_t)(sym & 1ULL); }
static inline uint64_t mini_rc(uint64_t sym) { return sym ^ 1ULL; }

static inline uint64_t revcomp_17mer(uint64_t k) {
    uint64_t r = 0;
    for (int i = 0; i < MINI_L; ++i) {
        r = (r << 2) | ((k & 3ULL) ^ 3ULL);
        k >>= 2;
    }
    return r;
}

// Extract universal HPC minimizers directly from raw read sequence (recording exact raw start & span)
static void extract_hpc_minimizers(const std::string& seq, std::vector<MiniOcc>& out) {
    out.clear();
    uint64_t fwd = 0;
    int valid = 0;
    // Circular buffer of raw start positions of last MINI_L HPC bases
    uint32_t hpc_pos[MINI_L];
    int hp_idx = 0;
    size_t n = seq.size();

    size_t i = 0;
    while (i < n) {
        int8_t b = base_to_2bit(seq[i]);
        if (b < 0) {
            valid = 0;
            fwd = 0;
            ++i;
            continue;
        }
        uint32_t run_start = (uint32_t)i;
        while (i + 1 < n && base_to_2bit(seq[i + 1]) == b) ++i;
        uint32_t run_end = (uint32_t)(i + 1); // exclusive end of this homopolymer run
        ++i;

        hpc_pos[hp_idx] = run_start;
        hp_idx = (hp_idx + 1) % MINI_L;
        fwd = ((fwd << 2) | (uint64_t)b) & MINI_MASK;
        if (++valid >= MINI_L) {
            uint64_t rc = revcomp_17mer(fwd);
            uint8_t st = (fwd < rc) ? 0 : 1;
            uint64_t can = st == 0 ? fwd : rc;
            if (splitmix64(can) < MINI_HASH_THR) {
                uint32_t start_pos = hpc_pos[hp_idx]; // oldest entry in ring = start of this 17-mer
                uint16_t rlen = (uint16_t)std::min<uint32_t>(65000, run_end - start_pos);
                out.push_back({(can << 1) | st, start_pos, rlen});
            }
        }
    }
}

// 2-bit packed long read store
struct LongReadStore {
    std::vector<uint8_t> bases2b;
    std::vector<uint64_t> offsets;
    std::vector<std::vector<MiniOcc>> mreads;
    uint64_t total_bases = 0;

    void init() {
        bases2b.clear();
        offsets.clear();
        offsets.push_back(0);
        mreads.clear();
        total_bases = 0;
    }

    uint32_t add_read(const std::string& seq, std::vector<MiniOcc>&& minis) {
        uint32_t id = (uint32_t)(offsets.size() - 1);
        uint64_t start = total_bases;
        uint64_t need = (start + seq.size() + 3) / 4;
        if (bases2b.capacity() < need) {
            bases2b.reserve(std::max<size_t>(need, bases2b.capacity() * 2 + (1ULL << 20)));
        }
        if (bases2b.size() < need) bases2b.resize(need, 0);
        for (size_t i = 0; i < seq.size(); ++i) {
            int8_t b = base_to_2bit(seq[i]);
            if (b < 0) b = 0;
            uint64_t pos = start + i;
            bases2b[pos >> 2] |= (uint8_t)((uint8_t)b << ((pos & 3) * 2));
        }
        total_bases += seq.size();
        offsets.push_back(total_bases);
        mreads.push_back(std::move(minis));
        return id;
    }

    inline size_t num_reads() const { return offsets.size() - 1; }
    inline uint32_t read_len(size_t id) const { return (uint32_t)(offsets[id + 1] - offsets[id]); }

    std::string get_substr(size_t id, uint32_t start, uint32_t len, bool rc = false) const {
        uint64_t off = offsets[id];
        uint32_t rlen = read_len(id);
        if (start >= rlen) return {};
        if (start + len > rlen) len = rlen - start;
        std::string s(len, 'A');
        if (!rc) {
            for (uint32_t i = 0; i < len; ++i) {
                uint64_t p = off + start + i;
                s[i] = bit2_to_base((bases2b[p >> 2] >> ((p & 3) * 2)) & 3u);
            }
        } else {
            for (uint32_t i = 0; i < len; ++i) {
                uint64_t p = off + start + (len - 1 - i);
                int b = ((bases2b[p >> 2] >> ((p & 3) * 2)) & 3u) ^ 3;
                s[i] = bit2_to_base(b);
            }
        }
        return s;
    }
};

// Abundance-preserving count-min sketch for single-minimizer digital normalization.
// Uses single minimizers (robust to ONT errors!) and a 45% under-cap rule:
//   - Low/medium abundance genomes (<= cap) keep 100% of reads
//   - Ultra-high abundance genomes (150x-1000x) cap cleanly to ~65x (preferring longer reads)
class SingleMiniDigiNorm {
public:
    void init(size_t n_slots_pow2 = (1ULL << 26)) { // 64 MB 8-bit table
        mask_ = n_slots_pow2 - 1;
        tbl_.assign(n_slots_pow2, 0);
    }

    bool should_keep(const std::vector<MiniOcc>& m, uint32_t rlen, uint8_t target_cov = 65) {
        if (m.size() < 4) return false;
        uint8_t cap = (rlen >= 12000) ? (uint8_t)std::min(250, (int)target_cov + 15) : target_cov;
        size_t n = m.size();
        size_t under_cap = 0;
        for (size_t i = 0; i < n; ++i) {
            uint64_t ccode = mini_code(m[i].sym);
            uint64_t h1 = splitmix64(ccode);
            uint64_t h2 = splitmix64(ccode ^ 0xbf58476d1ce4e5b9ULL);
            uint8_t c = std::min(tbl_[h1 & mask_], tbl_[h2 & mask_]);
            if (c < cap) ++under_cap;
        }
        // Even at 3% ONT error (~27% spurious minimizers), true 150x reads have only ~27% under-cap (< 45%),
        // whereas <=65x genomes or distinct rare strains have ~100% under-cap (>= 45%)!
        if (under_cap * 100 >= n * 45) {
            for (size_t i = 0; i < n; ++i) {
                uint64_t ccode = mini_code(m[i].sym);
                uint64_t h1 = splitmix64(ccode);
                uint64_t h2 = splitmix64(ccode ^ 0xbf58476d1ce4e5b9ULL);
                if (tbl_[h1 & mask_] < 255) ++tbl_[h1 & mask_];
                if (tbl_[h2 & mask_] < 255) ++tbl_[h2 & mask_];
            }
            return true;
        }
        return false;
    }

private:
    std::vector<uint8_t> tbl_;
    size_t mask_ = 0;
};

struct CorrectedMRead {
    std::vector<uint64_t> syms;
    std::vector<uint16_t> dists; // approx bp distance from syms[i] to syms[i+1], size = syms.size()-1
};

// Step L2: Minimizer-space read recruitment, chimera splitting & DAG consensus error correction
static std::vector<CorrectedMRead> correct_and_split_mreads(
    const LongReadStore& store, bool is_hifi, int threads) {

    double t0 = now_sec();
    size_t nr = store.num_reads();
    if (nr == 0) return {};

    // Build flat inverted index: mini_code -> vector of (read_id, m_idx, pos, strand)
    struct Posting {
        uint32_t rid;
        uint32_t pos;
        uint16_t midx;
        uint8_t strand;
    };
    std::unordered_map<uint64_t, std::vector<Posting>> inv;
    size_t total_m = 0;
    for (size_t r = 0; r < nr; ++r) total_m += store.mreads[r].size();
    inv.reserve(std::min<size_t>(total_m / 2 + 16, 4000000));

    for (uint32_t r = 0; r < nr; ++r) {
        const auto& mr = store.mreads[r];
        for (uint16_t j = 0; j < mr.size() && j < 65000; ++j) {
            auto& vec = inv[mini_code(mr[j].sym)];
            if (vec.size() < 600) { // supports up to 7-copy rRNA at 85x depth
                vec.push_back({r, mr[j].pos, j, mini_strand(mr[j].sym)});
            }
        }
    }

    // Per-read output container (a chimeric read may produce 0, 1, or 2+ clean segments)
    std::vector<std::vector<CorrectedMRead>> per_read_out(nr);
    std::atomic<size_t> next_r{0};
    std::atomic<size_t> n_chimeras_split{0};
    std::atomic<size_t> total_corrected_segs{0};
    std::atomic<uint64_t> mf_sum_x1000{0};
    std::atomic<uint64_t> mf_cnt{0};

    const double min_match_frac = is_hifi ? 0.50 : 0.18;
    const int max_recruits = is_hifi ? 18 : 26;

    auto worker = [&]() {
        struct Hit {
            uint32_t qid;
            uint8_t rel_st; // 0=same, 1=rev
            int32_t diag;
            uint16_t ri;
            uint16_t qi;
            uint32_t rpos;
            uint32_t qpos;
        };
        struct Overlap {
            uint32_t qid;
            uint8_t rel_st;
            uint32_t r_s, r_e;
            uint32_t q_s, q_e;
            double match_frac;
            std::vector<std::pair<uint16_t, uint16_t>> anchors; // sorted by ri ascending
            bool left_overhang_q;
            bool right_overhang_q;
        };

        std::vector<Hit> hits;
        std::vector<Overlap> ovs;

        for (;;) {
            size_t r = next_r.fetch_add(1);
            if (r >= nr) break;
            const auto& mr = store.mreads[r];
            uint32_t rlen = store.read_len(r);
            if (mr.size() < 4) continue;

            hits.clear();
            for (uint16_t i = 0; i < mr.size(); ++i) {
                auto it = inv.find(mini_code(mr[i].sym));
                if (it == inv.end()) continue;
                const auto& posts = it->second;
                if (posts.size() >= 580) continue; // skip extreme high-copy repeat minimizers
                uint8_t rst = mini_strand(mr[i].sym);
                uint32_t rpos = mr[i].pos;
                size_t stride = (posts.size() > 160) ? (posts.size() / 160) : 1;
                for (size_t pi = 0; pi < posts.size(); pi += stride) {
                    const auto& p = posts[pi];
                    if (p.rid == r) continue;
                    uint8_t rel = rst ^ p.strand;
                    int32_t diag = rel == 0 ? ((int32_t)rpos - (int32_t)p.pos)
                                            : ((int32_t)rpos + (int32_t)p.pos);
                    hits.push_back({p.rid, rel, diag, i, p.midx, rpos, p.pos});
                }
            }

            if (hits.empty()) {
                // Singleton read in very low coverage spot: emit as-is
                CorrectedMRead cm;
                cm.syms.reserve(mr.size());
                for (size_t i = 0; i < mr.size(); ++i) {
                    cm.syms.push_back(mr[i].sym);
                    if (i + 1 < mr.size()) {
                        cm.dists.push_back((uint16_t)std::min<uint32_t>(65000, mr[i + 1].pos - mr[i].pos));
                    }
                }
                per_read_out[r].push_back(std::move(cm));
                total_corrected_segs.fetch_add(1, std::memory_order_relaxed);
                continue;
            }

            std::sort(hits.begin(), hits.end(), [](const Hit& a, const Hit& b) {
                if (a.qid != b.qid) return a.qid < b.qid;
                if (a.rel_st != b.rel_st) return a.rel_st < b.rel_st;
                if (a.ri != b.ri) return a.ri < b.ri;
                return a.qi < b.qi;
            });

            ovs.clear();
            size_t h_idx = 0;
            while (h_idx < hits.size()) {
                size_t h_end = h_idx + 1;
                while (h_end < hits.size() &&
                       hits[h_end].qid == hits[h_idx].qid &&
                       hits[h_end].rel_st == hits[h_idx].rel_st) {
                    ++h_end;
                }
                size_t cnt = h_end - h_idx;
                if (cnt >= 4) {
                    uint32_t qid = hits[h_idx].qid;
                    uint8_t rel = hits[h_idx].rel_st;
                    uint32_t qlen = store.read_len(qid);
                    const auto& mq = store.mreads[qid];

                    // Collinear DP chaining on hits[h_idx..h_end)
                    std::vector<int> dp(cnt, 1), par(cnt, -1);
                    int best_k = 0;
                    for (size_t i = 0; i < cnt; ++i) {
                        const auto& hi = hits[h_idx + i];
                        size_t lookback = (i > 24) ? (i - 24) : 0;
                        for (size_t j = lookback; j < i; ++j) {
                            const auto& hj = hits[h_idx + j];
                            if (hi.ri <= hj.ri) continue;
                            int32_t dr = (int32_t)hi.rpos - (int32_t)hj.rpos;
                            int32_t dq = (rel == 0) ? ((int32_t)hi.qpos - (int32_t)hj.qpos)
                                                    : ((int32_t)hj.qpos - (int32_t)hi.qpos);
                            if (dr <= 0 || dq <= 0 || dr > 4000 || dq > 4000) continue;
                            if (rel == 0 && hi.qi <= hj.qi) continue;
                            if (rel == 1 && hi.qi >= hj.qi) continue;
                            int32_t dd = std::abs(dr - dq);
                            if (dd <= std::max<int32_t>(220, dr / 6)) {
                                if (dp[j] + 1 > dp[i]) {
                                    dp[i] = dp[j] + 1;
                                    par[i] = (int)j;
                                }
                            }
                        }
                        if (dp[i] > dp[best_k]) best_k = (int)i;
                    }

                    if (dp[best_k] >= 4) {
                        std::vector<std::pair<uint16_t, uint16_t>> anc;
                        anc.reserve(dp[best_k]);
                        for (int k = best_k; k >= 0; k = par[k]) {
                            anc.push_back({hits[h_idx + k].ri, hits[h_idx + k].qi});
                        }
                        std::reverse(anc.begin(), anc.end());
                        uint16_t r_first = anc.front().first, r_last = anc.back().first;
                        uint16_t q_first = anc.front().second, q_last = anc.back().second;
                        uint32_t r_s = mr[r_first].pos, r_e = mr[r_last].pos;
                        uint32_t q_lo_i = std::min(q_first, q_last);
                        uint32_t q_hi_i = std::max(q_first, q_last);
                        uint32_t q_s = mq[q_lo_i].pos, q_e = mq[q_hi_i].pos;

                        if (r_e > r_s + 500) {
                            int nr_ov = (int)(r_last - r_first + 1);
                            int nq_ov = (int)(q_hi_i - q_lo_i + 1);
                            double mf = (2.0 * (double)anc.size()) / (double)(nr_ov + nq_ov);
                            if (mf >= min_match_frac) {
                                // Check unaligned overhangs on q on the left and right of r's overlap
                                // Use generous margin (1000 for HiFi, 1300 for ONT) so missed edge minimizers never look like chimeras!
                                uint32_t ov_thr = is_hifi ? 1000u : 1350u;
                                uint32_t q_left_rem  = (rel == 0) ? q_s : (qlen - q_e);
                                uint32_t q_right_rem = (rel == 0) ? (qlen - q_e) : q_s;
                                Overlap ov;
                                ov.qid = qid;
                                ov.rel_st = rel;
                                ov.r_s = r_s; ov.r_e = r_e;
                                ov.q_s = q_s; ov.q_e = q_e;
                                ov.match_frac = mf;
                                ov.left_overhang_q = (q_left_rem > ov_thr && r_s > ov_thr);
                                ov.right_overhang_q = (q_right_rem > ov_thr && (rlen - r_e) > ov_thr);
                                ov.anchors = std::move(anc);
                                ovs.push_back(std::move(ov));
                            }
                        }
                    }
                }
                h_idx = h_end;
            }

            // Chimera detection: track left-side (right_overhang) vs right-side (left_overhang) clips and proper spanning coverage!
            int n_bins = (int)(rlen / 250) + 1;
            std::vector<int> span_cov(n_bins, 0), clip_l(n_bins, 0), clip_r(n_bins, 0);
            for (const auto& ov : ovs) {
                int bs = (int)((ov.r_s + 250) / 250);
                int be = (int)((ov.r_e > 250 ? ov.r_e - 250 : 0) / 250);
                for (int b = std::max(0, bs); b <= std::min(n_bins - 1, be); ++b) {
                    ++span_cov[b];
                }
                if (ov.left_overhang_q) {
                    int b = (int)(ov.r_s / 250);
                    for (int db = -1; db <= 1; ++db) {
                        if (b + db >= 0 && b + db < n_bins) ++clip_r[b + db];
                    }
                }
                if (ov.right_overhang_q) {
                    int b = (int)(ov.r_e / 250);
                    for (int db = -1; db <= 1; ++db) {
                        if (b + db >= 0 && b + db < n_bins) ++clip_l[b + db];
                    }
                }
            }

            // Split ONLY true chimeras (span_cov == 0 AND strong reciprocal or heavy clips)!
            std::vector<std::pair<uint32_t, uint32_t>> good_segs;
            uint32_t cur_s = 0;
            bool was_split = false;
            for (int b = 4; b + 4 < n_bins; ++b) {
                int tot_c = clip_l[b] + clip_r[b];
                bool recip = (clip_l[b] >= 2 && clip_r[b] >= 2);
                if (span_cov[b] == 0 && (recip || tot_c >= 5)) {
                    uint32_t cut_bp = (uint32_t)(b * 250 + 125);
                    if (cut_bp > cur_s + 800) {
                        good_segs.push_back({cur_s, cut_bp > 200 ? cut_bp - 200 : cut_bp});
                    }
                    cur_s = cut_bp + 200;
                    was_split = true;
                    while (b + 4 < n_bins && (clip_l[b + 1] + clip_r[b + 1]) >= 2 && span_cov[b + 1] == 0) ++b;
                }
            }
            if (cur_s + 800 < rlen) good_segs.push_back({cur_s, rlen});
            if (was_split) n_chimeras_split.fetch_add(1, std::memory_order_relaxed);

            // Filter overlaps to proper high-similarity strain-matched recruits
            std::vector<const Overlap*> recruits;
            for (const auto& ov : ovs) {
                // Prefer proper overlaps (or internal alignments within a clean segment)
                if (!ov.left_overhang_q && !ov.right_overhang_q) {
                    recruits.push_back(&ov);
                }
            }
            std::sort(recruits.begin(), recruits.end(), [](const Overlap* a, const Overlap* b) {
                return a->match_frac > b->match_frac;
            });
            if (!recruits.empty()) {
                double ref_mf = recruits[std::min<size_t>(2, recruits.size() - 1)]->match_frac;
                mf_sum_x1000.fetch_add((uint64_t)(ref_mf * 1000.0), std::memory_order_relaxed);
                mf_cnt.fetch_add(1, std::memory_order_relaxed);
                double cut_mf = std::max(min_match_frac, ref_mf - (is_hifi ? 0.12 : 0.18));
                std::vector<const Overlap*> filtered;
                for (const auto* ov : recruits) {
                    if (ov->match_frac >= cut_mf && (int)filtered.size() < max_recruits) {
                        filtered.push_back(ov);
                    }
                }
                recruits.swap(filtered);
            }

            // Correct each clean segment via solid-anchor + local inter-anchor consensus DAG
            for (auto [seg_lo_bp, seg_hi_bp] : good_segs) {
                // Find minimizer index range [mi_lo, mi_hi) inside [seg_lo_bp, seg_hi_bp]
                size_t mi_lo = 0;
                while (mi_lo < mr.size() && mr[mi_lo].pos < seg_lo_bp) ++mi_lo;
                size_t mi_hi = mi_lo;
                while (mi_hi < mr.size() && mr[mi_hi].pos <= seg_hi_bp) ++mi_hi;
                if (mi_hi - mi_lo < 4) continue;

                size_t seg_n = mi_hi - mi_lo;
                std::vector<int> anchor_votes(seg_n, 1); // include r itself
                std::vector<int> pos_cov(seg_n, 1);

                // For each recruited read, map anchor indices to local [0..seg_n)
                struct LocalRecruit {
                    const Overlap* ov;
                    // For each local index li in [0..seg_n): qi if matched, else -1
                    std::vector<int32_t> local_to_qi;
                };
                std::vector<LocalRecruit> lrecs;
                lrecs.reserve(recruits.size());

                for (const auto* ov : recruits) {
                    if (ov->r_e < mr[mi_lo].pos || ov->r_s > mr[mi_hi - 1].pos) continue;
                    LocalRecruit lr;
                    lr.ov = ov;
                    lr.local_to_qi.assign(seg_n, -1);
                    int matched_in_seg = 0;
                    for (auto [ri, qi] : ov->anchors) {
                        if (ri >= mi_lo && ri < mi_hi) {
                            lr.local_to_qi[ri - mi_lo] = (int32_t)qi;
                            ++anchor_votes[ri - mi_lo];
                            ++matched_in_seg;
                        }
                    }
                    if (matched_in_seg < 2) continue;
                    for (size_t li = 0; li < seg_n; ++li) {
                        uint32_t p = mr[mi_lo + li].pos;
                        if (p >= ov->r_s && p <= ov->r_e) ++pos_cov[li];
                    }
                    lrecs.push_back(std::move(lr));
                }

                // Identify solid skeleton anchors along this segment
                std::vector<size_t> skel;
                skel.reserve(seg_n);
                for (size_t li = 0; li < seg_n; ++li) {
                    if (pos_cov[li] <= 2 || anchor_votes[li] >= std::max(2, (int)std::ceil(0.28 * pos_cov[li]))) {
                        skel.push_back(li);
                    }
                }
                if (skel.size() < 4) {
                    // Fallback: keep original segment minimizers if skeleton too sparse
                    CorrectedMRead cm;
                    cm.syms.reserve(seg_n);
                    for (size_t li = 0; li < seg_n; ++li) {
                        cm.syms.push_back(mr[mi_lo + li].sym);
                        if (li + 1 < seg_n) {
                            cm.dists.push_back((uint16_t)std::min<uint32_t>(
                                65000, mr[mi_lo + li + 1].pos - mr[mi_lo + li].pos));
                        }
                    }
                    per_read_out[r].push_back(std::move(cm));
                    total_corrected_segs.fetch_add(1, std::memory_order_relaxed);
                    continue;
                }

                // Reconstruct consensus minimizer sequence between consecutive skeleton anchors!
                CorrectedMRead cm;
                cm.syms.reserve(seg_n + 8);
                cm.syms.push_back(mr[mi_lo + skel[0]].sym);

                for (size_t si = 0; si + 1 < skel.size(); ++si) {
                    size_t la = skel[si], lb = skel[si + 1];
                    // Collect all inter-anchor paths (excluding endpoints la, lb) from r + spanning recruits
                    struct InterPath {
                        std::vector<uint64_t> syms;
                        std::vector<uint16_t> dists; // size = syms.size() + 1 (la->x0->...->lb)
                    };
                    std::vector<InterPath> paths;
                    paths.reserve(lrecs.size() + 1);

                    // Add r's own path
                    {
                        InterPath rp;
                        for (size_t x = la + 1; x < lb; ++x) rp.syms.push_back(mr[mi_lo + x].sym);
                        for (size_t x = la; x < lb; ++x) {
                            rp.dists.push_back((uint16_t)std::min<uint32_t>(
                                65000, mr[mi_lo + x + 1].pos - mr[mi_lo + x].pos));
                        }
                        paths.push_back(std::move(rp));
                    }

                    // Add recruits that match BOTH la and lb
                    for (const auto& lr : lrecs) {
                        int32_t qa = lr.local_to_qi[la];
                        int32_t qb = lr.local_to_qi[lb];
                        if (qa < 0 || qb < 0) continue;
                        const auto& mq = store.mreads[lr.ov->qid];
                        uint8_t rel = lr.ov->rel_st;
                        int step = (rel == 0) ? 1 : -1;
                        int n_steps = std::abs(qb - qa);
                        if (n_steps == 0 || n_steps > 24) continue;
                        InterPath qp;
                        qp.syms.reserve(n_steps - 1);
                        qp.dists.reserve(n_steps);
                        int cur = qa;
                        for (int st = 0; st < n_steps; ++st) {
                            int nxt = cur + step;
                            uint32_t d = (mq[nxt].pos > mq[cur].pos) ? (mq[nxt].pos - mq[cur].pos)
                                                                     : (mq[cur].pos - mq[nxt].pos);
                            qp.dists.push_back((uint16_t)std::min<uint32_t>(65000, d));
                            if (nxt != qb) {
                                uint64_t s = mq[nxt].sym;
                                if (rel == 1) s = mini_rc(s);
                                qp.syms.push_back(s);
                            }
                            cur = nxt;
                        }
                        paths.push_back(std::move(qp));
                    }

                    // Pick consensus inter-anchor path: exact tuple voting first (fast & exact!)
                    if (paths.size() == 1) {
                        for (size_t k = 0; k < paths[0].syms.size(); ++k) {
                            cm.dists.push_back(paths[0].dists[k]);
                            cm.syms.push_back(paths[0].syms[k]);
                        }
                        cm.dists.push_back(paths[0].dists.back());
                        cm.syms.push_back(mr[mi_lo + lb].sym);
                    } else {
                        // Vote on exact intermediate sequence (works >98% of the time when span is 0..3 minimizers!)
                        int best_idx = 0, best_votes = 0;
                        std::vector<int> votes(paths.size(), 0);
                        for (size_t i = 0; i < paths.size(); ++i) {
                            int v = 0;
                            for (size_t j = 0; j < paths.size(); ++j) {
                                if (paths[i].syms == paths[j].syms) ++v;
                            }
                            votes[i] = v;
                            if (v > best_votes) {
                                best_votes = v;
                                best_idx = (int)i;
                            }
                        }

                        // If no exact tuple has >= 35% support and paths have multiple minimizers, run mini DAG consensus
                        if (best_votes * 3 < (int)paths.size() && paths.size() >= 4) {
                            // Count each distinct symbol occurring inside paths, keep symbols with >= 35% support
                            // ordered by median relative position along [la..lb]
                            std::unordered_map<uint64_t, std::vector<double>> sym_pos;
                            for (const auto& p : paths) {
                                double tot = 0.0;
                                for (uint16_t d : p.dists) tot += d;
                                if (tot <= 0.0) tot = 1.0;
                                double acc = 0.0;
                                for (size_t k = 0; k < p.syms.size(); ++k) {
                                    acc += p.dists[k];
                                    sym_pos[p.syms[k]].push_back(acc / tot);
                                }
                            }
                            std::vector<std::pair<double, uint64_t>> kept;
                            int min_v = std::max(2, (int)std::ceil(0.35 * paths.size()));
                            for (auto& [sym, ps] : sym_pos) {
                                if ((int)ps.size() >= min_v) {
                                    std::sort(ps.begin(), ps.end());
                                    kept.push_back({ps[ps.size() / 2], sym});
                                }
                            }
                            std::sort(kept.begin(), kept.end());
                            double tot_span = (double)(mr[mi_lo + lb].pos - mr[mi_lo + la].pos);
                            double prev_f = 0.0;
                            for (auto [frac, sym] : kept) {
                                uint16_t d = (uint16_t)std::max(1.0, std::min(65000.0, (frac - prev_f) * tot_span));
                                cm.dists.push_back(d);
                                cm.syms.push_back(sym);
                                prev_f = frac;
                            }
                            uint16_t d_end = (uint16_t)std::max(1.0, std::min(65000.0, (1.0 - prev_f) * tot_span));
                            cm.dists.push_back(d_end);
                            cm.syms.push_back(mr[mi_lo + lb].sym);
                        } else {
                            // Use winning exact tuple with median distances across agreeing paths
                            const auto& win = paths[best_idx];
                            size_t nd = win.dists.size();
                            for (size_t k = 0; k < nd; ++k) {
                                std::vector<uint16_t> ds;
                                for (const auto& p : paths) {
                                    if (p.syms == win.syms) ds.push_back(p.dists[k]);
                                }
                                std::sort(ds.begin(), ds.end());
                                cm.dists.push_back(ds[ds.size() / 2]);
                                if (k < win.syms.size()) cm.syms.push_back(win.syms[k]);
                            }
                            cm.syms.push_back(mr[mi_lo + lb].sym);
                        }
                    }
                }

                if (cm.syms.size() >= 4) {
                    per_read_out[r].push_back(std::move(cm));
                    total_corrected_segs.fetch_add(1, std::memory_order_relaxed);
                }
            }
        }
    };

    std::vector<std::thread> pool;
    for (int t = 0; t < threads; ++t) pool.emplace_back(worker);
    for (auto& th : pool) th.join();

    std::vector<CorrectedMRead> out;
    out.reserve(total_corrected_segs.load());
    for (auto& v : per_read_out) {
        for (auto& cm : v) out.push_back(std::move(cm));
    }
    double avg_mf = mf_cnt.load() > 0 ? (double(mf_sum_x1000.load()) / (1000.0 * mf_cnt.load())) : 1.0;

    std::cerr << "[StrataMDBG] Minimizer correction P1: " << nr << " reads -> "
              << out.size() << " clean mReads (chimeras split=" << n_chimeras_split.load()
              << ", avg_match_frac=" << avg_mf << ") (" << (now_sec() - t0) << "s)\n";

    // Self-calibrating Pass 2 minimizer correction for ONT / noisy long reads!
    // Pass 1 top-overlap avg_match_frac is ~0.998 on HiFi vs ~0.83-0.93 on ONT;
    // trigger Pass 2 whenever !is_hifi && avg_mf < 0.965 to clean residual ONT minimizer errors!
    if (!is_hifi && avg_mf < 0.965 && out.size() >= 10) {
        double t1 = now_sec();
        size_t nm = out.size();
        // Precompute cumulative approximate bp positions for each Pass-1 CorrectedMRead
        std::vector<std::vector<uint32_t>> cum_pos(nm);
        struct P2Post { uint32_t rid; uint32_t pos; uint16_t midx; uint8_t strand; };
        std::unordered_map<uint64_t, std::vector<P2Post>> inv2;
        size_t tot2 = 0;
        for (size_t r = 0; r < nm; ++r) tot2 += out[r].syms.size();
        inv2.reserve(std::min<size_t>(tot2 / 2 + 16, 4000000));
        for (uint32_t r = 0; r < nm; ++r) {
            const auto& cm = out[r];
            auto& cp = cum_pos[r];
            cp.resize(cm.syms.size(), 0);
            uint32_t acc = 0;
            for (size_t j = 0; j < cm.syms.size(); ++j) {
                cp[j] = acc;
                if (j < cm.dists.size()) acc += cm.dists[j];
                if (j < 65000) {
                    auto& vec = inv2[mini_code(cm.syms[j])];
                    if (vec.size() < 600) vec.push_back({r, cp[j], (uint16_t)j, mini_strand(cm.syms[j])});
                }
            }
        }

        std::vector<CorrectedMRead> out2(nm);
        std::atomic<size_t> next2{0};
        auto worker2 = [&]() {
            struct Hit { uint32_t qid; uint8_t rel; uint16_t ri; uint16_t qi; uint32_t rpos; uint32_t qpos; };
            struct Ov {
                uint32_t qid; uint8_t rel; uint32_t r_s, r_e; double mf;
                std::vector<std::pair<uint16_t, uint16_t>> anchors;
            };
            std::vector<Hit> hits;
            std::vector<Ov> ovs;
            for (;;) {
                size_t r = next2.fetch_add(1);
                if (r >= nm) break;
                const auto& cm = out[r];
                const auto& rcp = cum_pos[r];
                size_t seg_n = cm.syms.size();
                if (seg_n < 4) { out2[r] = cm; continue; }

                hits.clear();
                for (uint16_t i = 0; i < seg_n && i < 65000; ++i) {
                    auto it = inv2.find(mini_code(cm.syms[i]));
                    if (it == inv2.end() || it->second.size() >= 580) continue;
                    const auto& posts = it->second;
                    uint8_t rst = mini_strand(cm.syms[i]);
                    size_t stride = (posts.size() > 140) ? (posts.size() / 140) : 1;
                    for (size_t pi = 0; pi < posts.size(); pi += stride) {
                        const auto& p = posts[pi];
                        if (p.rid == r) continue;
                        hits.push_back({p.rid, (uint8_t)(rst ^ p.strand), i, p.midx, rcp[i], p.pos});
                    }
                }
                if (hits.empty()) { out2[r] = cm; continue; }
                std::sort(hits.begin(), hits.end(), [](const Hit& a, const Hit& b) {
                    if (a.qid != b.qid) return a.qid < b.qid;
                    if (a.rel != b.rel) return a.rel < b.rel;
                    if (a.ri != b.ri) return a.ri < b.ri;
                    return a.qi < b.qi;
                });

                ovs.clear();
                size_t hi = 0;
                while (hi < hits.size()) {
                    size_t he = hi + 1;
                    while (he < hits.size() && hits[he].qid == hits[hi].qid && hits[he].rel == hits[hi].rel) ++he;
                    size_t cnt = he - hi;
                    if (cnt >= 4) {
                        uint8_t rel = hits[hi].rel;
                        std::vector<int> dp(cnt, 1), par(cnt, -1);
                        int bk = 0;
                        for (size_t i = 0; i < cnt; ++i) {
                            const auto& a = hits[hi + i];
                            size_t lb = (i > 20) ? (i - 20) : 0;
                            for (size_t j = lb; j < i; ++j) {
                                const auto& b = hits[hi + j];
                                if (a.ri <= b.ri) continue;
                                if (rel == 0 && a.qi <= b.qi) continue;
                                if (rel == 1 && a.qi >= b.qi) continue;
                                int32_t dr = (int32_t)a.rpos - (int32_t)b.rpos;
                                int32_t dq = (rel == 0) ? ((int32_t)a.qpos - (int32_t)b.qpos)
                                                        : ((int32_t)b.qpos - (int32_t)a.qpos);
                                if (dr <= 0 || dq <= 0 || dr > 4000 || dq > 4000) continue;
                                if (std::abs(dr - dq) <= std::max<int32_t>(220, dr / 6)) {
                                    if (dp[j] + 1 > dp[i]) { dp[i] = dp[j] + 1; par[i] = (int)j; }
                                }
                            }
                            if (dp[i] > dp[bk]) bk = (int)i;
                        }
                        if (dp[bk] >= 4) {
                            std::vector<std::pair<uint16_t, uint16_t>> anc;
                            anc.reserve(dp[bk]);
                            for (int k = bk; k >= 0; k = par[k]) anc.push_back({hits[hi + k].ri, hits[hi + k].qi});
                            std::reverse(anc.begin(), anc.end());
                            int nr_ov = (int)(anc.back().first - anc.front().first + 1);
                            int q_lo = std::min(anc.front().second, anc.back().second);
                            int q_hi = std::max(anc.front().second, anc.back().second);
                            double mf = (2.0 * anc.size()) / (double)(nr_ov + (q_hi - q_lo + 1));
                            if (mf >= 0.40) {
                                ovs.push_back({hits[hi].qid, rel, rcp[anc.front().first], rcp[anc.back().first], mf, std::move(anc)});
                            }
                        }
                    }
                    hi = he;
                }
                if (ovs.empty()) { out2[r] = cm; continue; }
                std::sort(ovs.begin(), ovs.end(), [](const Ov& a, const Ov& b) { return a.mf > b.mf; });
                double ref_mf = ovs[std::min<size_t>(2, ovs.size() - 1)].mf;
                double cut_mf = std::max(0.40, ref_mf - 0.14);
                if (ovs.size() > 22) ovs.resize(22);

                std::vector<int> votes(seg_n, 1), cov(seg_n, 1);
                struct LR { const Ov* ov; std::vector<int32_t> l2q; };
                std::vector<LR> lrs;
                for (const auto& ov : ovs) {
                    if (ov.mf < cut_mf) continue;
                    LR lr{&ov, std::vector<int32_t>(seg_n, -1)};
                    for (auto [ri, qi] : ov.anchors) { lr.l2q[ri] = qi; ++votes[ri]; }
                    for (size_t li = 0; li < seg_n; ++li) if (rcp[li] >= ov.r_s && rcp[li] <= ov.r_e) ++cov[li];
                    lrs.push_back(std::move(lr));
                }
                std::vector<size_t> skel;
                for (size_t li = 0; li < seg_n; ++li) {
                    if (cov[li] <= 2 || votes[li] >= std::max(2, (int)std::ceil(0.35 * cov[li]))) skel.push_back(li);
                }
                if (skel.size() < 4) { out2[r] = cm; continue; }

                CorrectedMRead res;
                res.syms.reserve(seg_n + 4);
                res.syms.push_back(cm.syms[skel[0]]);
                for (size_t si = 0; si + 1 < skel.size(); ++si) {
                    size_t la = skel[si], lb = skel[si + 1];
                    struct IP { std::vector<uint64_t> syms; std::vector<uint16_t> dists; };
                    std::vector<IP> paths;
                    {
                        IP rp;
                        for (size_t x = la + 1; x < lb; ++x) rp.syms.push_back(cm.syms[x]);
                        for (size_t x = la; x < lb; ++x) rp.dists.push_back(cm.dists[x]);
                        paths.push_back(std::move(rp));
                    }
                    for (const auto& lr : lrs) {
                        int32_t qa = lr.l2q[la], qb = lr.l2q[lb];
                        if (qa < 0 || qb < 0) continue;
                        const auto& qm = out[lr.ov->qid];
                        int step = (lr.ov->rel == 0) ? 1 : -1;
                        int ns = std::abs(qb - qa);
                        if (ns == 0 || ns > 20) continue;
                        IP qp;
                        int cur = qa;
                        for (int st = 0; st < ns; ++st) {
                            int nxt = cur + step;
                            uint16_t d = (step > 0) ? qm.dists[cur] : qm.dists[nxt];
                            qp.dists.push_back(d);
                            if (nxt != qb) {
                                uint64_t s = qm.syms[nxt];
                                if (lr.ov->rel == 1) s = mini_rc(s);
                                qp.syms.push_back(s);
                            }
                            cur = nxt;
                        }
                        paths.push_back(std::move(qp));
                    }
                    int best_i = 0, best_v = 0;
                    for (size_t i = 0; i < paths.size(); ++i) {
                        int v = 0;
                        for (size_t j = 0; j < paths.size(); ++j) if (paths[i].syms == paths[j].syms) ++v;
                        if (v > best_v) { best_v = v; best_i = (int)i; }
                    }
                    const auto& win = paths[best_i];
                    for (size_t k = 0; k < win.dists.size(); ++k) {
                        res.dists.push_back(win.dists[k]);
                        if (k < win.syms.size()) res.syms.push_back(win.syms[k]);
                    }
                    res.syms.push_back(cm.syms[lb]);
                }
                out2[r] = (res.syms.size() >= 4) ? std::move(res) : cm;
            }
        };
        std::vector<std::thread> pool2;
        for (int t = 0; t < threads; ++t) pool2.emplace_back(worker2);
        for (auto& th : pool2) th.join();
        out.swap(out2);
        std::cerr << "[StrataMDBG] Minimizer correction P2: " << out.size()
                  << " polished mReads (" << (now_sec() - t1) << "s)\n";
    }
    return out;
}

// ============================================================================
// Step L3: Iterative Multi-k Minimizer-Space De Bruijn Graph (MDBG)
// ============================================================================
struct MKmer {
    uint64_t h1, h2;
    bool operator==(const MKmer& o) const { return h1 == o.h1 && h2 == o.h2; }
};
struct MKmerHash {
    size_t operator()(const MKmer& x) const { return (size_t)(x.h1 ^ (x.h2 * 0x9e3779b97f4a7c15ULL)); }
};

static inline MKmer hash_mkmer(const uint64_t* ptr, int k, bool rev = false) {
    uint64_t h1 = 0x9e3779b97f4a7c15ULL;
    uint64_t h2 = 0xbf58476d1ce4e5b9ULL;
    if (!rev) {
        for (int i = 0; i < k; ++i) {
            uint64_t x = ptr[i];
            h1 = splitmix64(h1 ^ x);
            h2 = splitmix64((h2 * 0x94d049bb133111ebULL) ^ (x + (uint64_t)(i + 1) * 0x517cc1b727220a95ULL));
        }
    } else {
        for (int i = 0; i < k; ++i) {
            uint64_t x = mini_rc(ptr[k - 1 - i]);
            h1 = splitmix64(h1 ^ x);
            h2 = splitmix64((h2 * 0x94d049bb133111ebULL) ^ (x + (uint64_t)(i + 1) * 0x517cc1b727220a95ULL));
        }
    }
    return {h1, h2};
}

static inline std::pair<MKmer, bool> canonical_mkmer(const uint64_t* ptr, int k) {
    MKmer f = hash_mkmer(ptr, k, false);
    MKmer r = hash_mkmer(ptr, k, true);
    if (f.h1 < r.h1 || (f.h1 == r.h1 && f.h2 <= r.h2)) return {f, true};
    return {r, false};
}

struct MUnitig {
    std::vector<uint64_t> syms;
    std::vector<uint16_t> dists; // size = syms.size() - 1
    double cov = 1.0;
    bool deleted = false;
    bool circular = false;
    std::vector<std::pair<uint32_t, uint8_t>> out[2];

    uint64_t est_bp() const {
        uint64_t t = 100;
        for (uint16_t d : dists) t += d;
        return t;
    }
};

static inline void revcomp_msyms(const std::vector<uint64_t>& syms,
                                 const std::vector<uint16_t>& dists,
                                 std::vector<uint64_t>& out_s,
                                 std::vector<uint16_t>& out_d) {
    size_t n = syms.size();
    out_s.resize(n);
    for (size_t i = 0; i < n; ++i) out_s[i] = mini_rc(syms[n - 1 - i]);
    out_d.resize(dists.size());
    for (size_t i = 0; i < dists.size(); ++i) out_d[i] = dists[dists.size() - 1 - i];
}

struct MUnitigGraph {
    int k = 4;
    std::vector<MUnitig> nodes;

    void add_edge_sym(uint32_t u, uint8_t su, uint32_t v, uint8_t sv) {
        auto& ou = nodes[u].out[su];
        std::pair<uint32_t, uint8_t> e{v, sv};
        if (std::find(ou.begin(), ou.end(), e) == ou.end()) ou.push_back(e);
        auto& ov = nodes[v].out[sv ^ 1];
        std::pair<uint32_t, uint8_t> er{u, (uint8_t)(su ^ 1)};
        if (std::find(ov.begin(), ov.end(), er) == ov.end()) ov.push_back(er);
    }

    void delete_node(uint32_t u) {
        if (nodes[u].deleted) return;
        nodes[u].deleted = true;
        for (int s = 0; s < 2; ++s) {
            auto copy = nodes[u].out[s];
            for (auto [v, sv] : copy) {
                auto& ov = nodes[v].out[sv ^ 1];
                ov.erase(std::remove(ov.begin(), ov.end(), std::make_pair(u, (uint8_t)(s ^ 1))), ov.end());
            }
            nodes[u].out[s].clear();
        }
    }

    void compact() {
        size_t n = nodes.size();
        std::vector<uint8_t> used(n, 0);
        struct ChainInfo {
            std::vector<std::pair<uint32_t, uint8_t>> path;
            bool circular = false;
        };
        std::vector<ChainInfo> chains;

        auto can_merge = [&](uint32_t u, uint8_t su, uint32_t& v, uint8_t& sv) -> bool {
            if (nodes[u].out[su].size() != 1) return false;
            auto e = nodes[u].out[su][0];
            v = e.first; sv = e.second;
            if (nodes[v].deleted || v == u) return false;
            return nodes[v].out[sv ^ 1].size() == 1;
        };

        for (uint32_t i = 0; i < n; ++i) {
            if (nodes[i].deleted || used[i]) continue;
            uint32_t cur = i;
            uint8_t sc = 0;
            bool is_circ = false;
            for (;;) {
                uint32_t pv; uint8_t spv_r;
                if (!can_merge(cur, sc ^ 1, pv, spv_r)) break;
                uint8_t spv = spv_r ^ 1;
                if (pv == i && spv == 0) { is_circ = true; break; }
                if (pv == i) break;
                cur = pv; sc = spv;
            }
            ChainInfo ci;
            ci.circular = is_circ;
            uint32_t start_u = cur; uint8_t start_s = sc;
            for (;;) {
                if (used[cur]) break;
                used[cur] = 1;
                ci.path.push_back({cur, sc});
                uint32_t nv; uint8_t snv;
                if (!can_merge(cur, sc, nv, snv)) break;
                if (nv == start_u && snv == start_s) { ci.circular = true; break; }
                if (used[nv]) break;
                cur = nv; sc = snv;
            }
            if (!ci.path.empty()) chains.push_back(std::move(ci));
        }

        std::vector<MUnitig> next_nodes;
        next_nodes.reserve(chains.size());
        std::vector<std::pair<uint32_t, uint8_t>> start_map(2 * n, {UINT32_MAX, 0});
        std::vector<std::pair<uint32_t, uint8_t>> end_map(2 * n, {UINT32_MAX, 0});

        for (size_t ci = 0; ci < chains.size(); ++ci) {
            const auto& path = chains[ci].path;
            std::vector<uint64_t> syms;
            std::vector<uint16_t> dists;
            double wsum = 0.0, lsum = 0.0;
            for (size_t j = 0; j < path.size(); ++j) {
                uint32_t u = path[j].first;
                uint8_t su = path[j].second;
                std::vector<uint64_t> ps;
                std::vector<uint16_t> pd;
                if (su == 0) { ps = nodes[u].syms; pd = nodes[u].dists; }
                else revcomp_msyms(nodes[u].syms, nodes[u].dists, ps, pd);
                size_t nk = (ps.size() >= (size_t)k) ? (ps.size() - k + 1) : 1;
                wsum += nodes[u].cov * (double)nk;
                lsum += (double)nk;
                if (j == 0) {
                    syms = std::move(ps);
                    dists = std::move(pd);
                } else {
                    // Overlap is exactly k-1 minimizers
                    for (size_t t = (size_t)(k - 1); t < ps.size(); ++t) syms.push_back(ps[t]);
                    for (size_t t = (size_t)(k - 2); t < pd.size(); ++t) dists.push_back(pd[t]);
                }
            }
            // Canonicalize MUnitig
            std::vector<uint64_t> rsyms;
            std::vector<uint16_t> rdists;
            revcomp_msyms(syms, dists, rsyms, rdists);
            uint8_t flipped = (rsyms < syms) ? 1 : 0;
            MUnitig nu;
            nu.syms = flipped ? std::move(rsyms) : std::move(syms);
            nu.dists = flipped ? std::move(rdists) : std::move(dists);
            nu.cov = lsum > 0 ? wsum / lsum : 1.0;
            nu.circular = chains[ci].circular;
            uint32_t nid = (uint32_t)next_nodes.size();
            next_nodes.push_back(std::move(nu));

            auto [fu, fs] = path.front();
            auto [lu, ls] = path.back();
            start_map[2 * fu + fs] = {nid, flipped};
            start_map[2 * lu + (ls ^ 1)] = {nid, (uint8_t)(flipped ^ 1)};
            end_map[2 * lu + ls] = {nid, flipped};
            end_map[2 * fu + (fs ^ 1)] = {nid, (uint8_t)(flipped ^ 1)};
        }

        for (size_t ci = 0; ci < chains.size(); ++ci) {
            if (chains[ci].circular) continue;
            auto [fu, fs] = chains[ci].path.front();
            auto [lu, ls] = chains[ci].path.back();
            auto [nu, nsu] = end_map[2 * lu + ls];
            for (auto [v, sv] : nodes[lu].out[ls]) {
                if (nodes[v].deleted) continue;
                auto [nv, nsv] = start_map[2 * v + sv];
                if (nv != UINT32_MAX) {
                    auto& ou = next_nodes[nu].out[nsu];
                    std::pair<uint32_t, uint8_t> e{nv, nsv};
                    if (std::find(ou.begin(), ou.end(), e) == ou.end()) ou.push_back(e);
                }
            }
            auto [nu2, nsu2] = end_map[2 * fu + (fs ^ 1)];
            for (auto [v, sv] : nodes[fu].out[fs ^ 1]) {
                if (nodes[v].deleted) continue;
                auto [nv, nsv] = start_map[2 * v + sv];
                if (nv != UINT32_MAX) {
                    auto& ou = next_nodes[nu2].out[nsu2];
                    std::pair<uint32_t, uint8_t> e{nv, nsv};
                    if (std::find(ou.begin(), ou.end(), e) == ou.end()) ou.push_back(e);
                }
            }
        }
        nodes = std::move(next_nodes);
    }

    static double m_jaccard(const std::vector<uint64_t>& a, const std::vector<uint64_t>& b) {
        if (a.empty() && b.empty()) return 1.0;
        std::unordered_set<uint64_t> sa(a.begin(), a.end());
        size_t inter = 0;
        for (uint64_t x : b) if (sa.count(x)) ++inter;
        size_t uni = sa.size() + b.size() - inter;
        return uni > 0 ? double(inter) / double(uni) : 0.0;
    }

    // Abundance-aware cleaning for MDBG (tips, bubbles, local weak cross-links)
    void clean(bool is_final) {
        size_t max_tip_m = (size_t)std::max(2 * k + 8, is_final ? 40 : 25);
        size_t max_bub_m = (size_t)std::max(3 * k + 15, is_final ? 80 : 50);

        for (int iter = 0; iter < 8; ++iter) {
            size_t changes = 0;

            // 1. Local abundance-aware tip clipping
            for (uint32_t u = 0; u < nodes.size(); ++u) {
                if (nodes[u].deleted || nodes[u].circular) continue;
                size_t len = nodes[u].syms.size();
                if (len > max_tip_m) continue;
                size_t d0 = nodes[u].out[0].size(), d1 = nodes[u].out[1].size();
                if ((d0 == 0) != (d1 == 0)) {
                    uint8_t side = (d0 > 0) ? 0 : 1;
                    double max_sib_cov = 0.0;
                    size_t max_sib_len = 0;
                    for (auto [v, sv] : nodes[u].out[side]) {
                        if (nodes[v].deleted) continue;
                        for (auto [w, sw] : nodes[v].out[sv ^ 1]) {
                            if (w == u || nodes[w].deleted) continue;
                            max_sib_cov = std::max(max_sib_cov, nodes[w].cov);
                            max_sib_len = std::max(max_sib_len, nodes[w].syms.size());
                        }
                    }
                    bool clip = false;
                    if (max_sib_cov > 0.0) {
                        if (len <= (size_t)(2 * k + 2) && nodes[u].cov <= 0.5 * max_sib_cov && max_sib_len >= len)
                            clip = true;
                        else if (len <= max_tip_m && nodes[u].cov <= 0.25 * max_sib_cov && max_sib_len > len)
                            clip = true;
                    }
                    if (clip) { delete_node(u); ++changes; }
                }
            }

            // 2. Simple bubble popping
            for (uint32_t u = 0; u < nodes.size(); ++u) {
                if (nodes[u].deleted) continue;
                for (uint8_t su = 0; su < 2; ++su) {
                    if (nodes[u].out[su].size() < 2) continue;
                    struct Leg { uint32_t p; uint8_t sp; uint32_t v; uint8_t sv; };
                    std::vector<Leg> legs;
                    for (auto [p, sp] : nodes[u].out[su]) {
                        if (nodes[p].deleted || p == u) continue;
                        if (nodes[p].syms.size() > max_bub_m) continue;
                        if (nodes[p].out[sp ^ 1].size() != 1 || nodes[p].out[sp].size() != 1) continue;
                        auto [v, sv] = nodes[p].out[sp][0];
                        if (nodes[v].deleted || v == u || v == p) continue;
                        legs.push_back({p, sp, v, sv});
                    }
                    for (size_t i = 0; i < legs.size(); ++i) {
                        if (nodes[legs[i].p].deleted) continue;
                        for (size_t j = i + 1; j < legs.size(); ++j) {
                            if (nodes[legs[j].p].deleted) continue;
                            if (legs[i].v != legs[j].v || legs[i].sv != legs[j].sv) continue;
                            uint32_t p1 = legs[i].p, p2 = legs[j].p;
                            uint64_t bp1 = nodes[p1].est_bp(), bp2 = nodes[p2].est_bp();
                            if (std::abs((int64_t)bp1 - (int64_t)bp2) > std::max<int64_t>(500, (int64_t)(0.15 * std::max(bp1, bp2))))
                                continue;
                            // Pop short minimizer error bubbles cleanly (crucial for 5x-10x ONT!),
                            // while protecting genuinely long repeat-embedded balanced paralog bubbles!
                            uint32_t keep = (nodes[p1].cov >= nodes[p2].cov) ? p1 : p2;
                            uint32_t drop = (keep == p1) ? p2 : p1;
                            bool short_bub = (nodes[p1].syms.size() <= (size_t)(2 * k + 4) && nodes[p2].syms.size() <= (size_t)(2 * k + 4));
                            bool is_err_bub = (nodes[drop].cov <= std::max(3.5, 0.35 * nodes[keep].cov));
                            bool is_isolated = (nodes[u].out[su ^ 1].size() <= 1 && nodes[legs[i].v].out[legs[i].sv].size() <= 1);
                            double jac = m_jaccard(nodes[p1].syms, nodes[p2].syms);
                            bool pop = short_bub || (jac >= 0.45 && (is_err_bub || is_isolated || is_final));
                            if (pop) {
                                nodes[keep].cov += nodes[drop].cov;
                                delete_node(drop);
                                ++changes;
                                if (drop == p1) break;
                            }
                        }
                    }
                }
            }

            // 3. Local abundance-aware weak cross-link / chimeric branch removal
            for (uint32_t u = 0; u < nodes.size(); ++u) {
                if (nodes[u].deleted || nodes[u].circular) continue;
                if (nodes[u].syms.size() > max_bub_m) continue;
                if (nodes[u].out[0].empty() || nodes[u].out[1].empty()) continue;
                double sib_max[2] = {0.0, 0.0};
                for (int s = 0; s < 2; ++s) {
                    for (auto [v, sv] : nodes[u].out[s]) {
                        if (nodes[v].deleted) continue;
                        for (auto [w, sw] : nodes[v].out[sv ^ 1]) {
                            if (w == u || nodes[w].deleted) continue;
                            sib_max[s] = std::max(sib_max[s], nodes[w].cov);
                        }
                    }
                }
                double c_min = std::min(sib_max[0], sib_max[1]);
                if (c_min >= 8.0 && nodes[u].cov < 0.14 * c_min && nodes[u].cov <= std::max(2.5, 0.10 * c_min)) {
                    delete_node(u);
                    ++changes;
                }
            }

            if (changes == 0) break;
            compact();
        }
    }
};

// Build MDBG at order k_m from (prev_ug, corrected mReads)
static MUnitigGraph build_mdbg_step(
    const std::vector<CorrectedMRead>& mreads,
    const MUnitigGraph* prev_ug,
    int k_prev, int k_m, bool is_final) {

    double t0 = now_sec();

    // Node-centric MDBG where each canonical k_m-mer is represented by its exact vector of k_m syms (stored in flat pool)
    struct MNode {
        uint32_t pool_off;  // offset into sym_pool (k_m syms)
        uint32_t dist_off;  // offset into dist_pool (k_m - 1 dists)
        double cov;
        uint32_t read_cnt;
        uint8_t flags;      // 1=from_unitig, 2=mercy, 4=visited
        bool ratio_bad;
        // Adjacency in k_m-mer graph: built directly from observed (k_m+1)-mer transitions OR (k_m-1) prefix/suffix!
    };

    std::vector<uint64_t> sym_pool;
    std::vector<uint16_t> dist_pool;
    std::unordered_map<MKmer, uint32_t, MKmerHash> kmap;
    std::vector<MNode> mnodes;
    // Map (k_m - 1)-mer (oriented) -> list of (node_id, strand) for fast neighbor lookup!
    std::unordered_map<MKmer, std::vector<std::pair<uint32_t, uint8_t>>, MKmerHash> prefix_map;

    auto add_mkmer = [&](const uint64_t* syms, const uint16_t* dists, double cov_add,
                         uint32_t rc_add, uint8_t fl, bool max_cov, bool ratio_bad) {
        auto [ck, is_fwd] = canonical_mkmer(syms, k_m);
        auto it = kmap.find(ck);
        if (it == kmap.end()) {
            uint32_t id = (uint32_t)mnodes.size();
            uint32_t po = (uint32_t)sym_pool.size();
            uint32_t doff = (uint32_t)dist_pool.size();
            if (is_fwd) {
                for (int i = 0; i < k_m; ++i) sym_pool.push_back(syms[i]);
                for (int i = 0; i + 1 < k_m; ++i) dist_pool.push_back(dists[i]);
            } else {
                for (int i = 0; i < k_m; ++i) sym_pool.push_back(mini_rc(syms[k_m - 1 - i]));
                for (int i = 0; i + 1 < k_m; ++i) dist_pool.push_back(dists[k_m - 2 - i]);
            }
            mnodes.push_back({po, doff, cov_add, rc_add, fl, ratio_bad});
            kmap[ck] = id;
        } else {
            auto& nd = mnodes[it->second];
            if (max_cov) { if (cov_add > nd.cov) nd.cov = cov_add; }
            else nd.cov += cov_add;
            nd.read_cnt += rc_add;
            nd.flags |= fl;
            if (!ratio_bad) nd.ratio_bad = false;
        }
    };

    if (prev_ug == nullptr) {
        // Initial k_m = 4: count all 4-mers from corrected mReads, keep count >= 2 + mercy rescue!
        for (const auto& mr : mreads) {
            if ((int)mr.syms.size() < k_m) continue;
            for (size_t i = 0; i + (size_t)k_m <= mr.syms.size(); ++i) {
                add_mkmer(mr.syms.data() + i, mr.dists.data() + i, 1.0, 1, 0, false, false);
            }
        }
        // Filter solid >= 2
        std::vector<uint8_t> is_solid(mnodes.size(), 0);
        for (size_t i = 0; i < mnodes.size(); ++i) {
            if (mnodes[i].read_cnt >= 2) is_solid[i] = 1;
        }
        // Build solid prefix/suffix adjacency to detect dead-ends for mercy rescue
        std::unordered_map<MKmer, int, MKmerHash> pref_deg, suff_deg;
        for (size_t i = 0; i < mnodes.size(); ++i) {
            if (!is_solid[i]) continue;
            const uint64_t* s = sym_pool.data() + mnodes[i].pool_off;
            // Forward orientation: prefix = s[0..k-2], suffix = s[1..k-1]
            pref_deg[hash_mkmer(s, k_m - 1, false)]++;
            suff_deg[hash_mkmer(s + 1, k_m - 1, false)]++;
            // Reverse orientation: prefix = rc(s[1..k-1]), suffix = rc(s[0..k-2])
            pref_deg[hash_mkmer(s + 1, k_m - 1, true)]++;
            suff_deg[hash_mkmer(s, k_m - 1, true)]++;
        }
        // Mercy rescue along corrected mReads: bridge dead-end right to dead-end left!
        for (const auto& mr : mreads) {
            if ((int)mr.syms.size() < k_m + 2) continue;
            size_t nk = mr.syms.size() - (size_t)k_m + 1;
            std::vector<uint8_t> st(nk, 0); // 1=solid, 2=dead_right, 4=dead_left
            std::vector<uint32_t> nids(nk, UINT32_MAX);
            for (size_t i = 0; i < nk; ++i) {
                auto [ck, is_f] = canonical_mkmer(mr.syms.data() + i, k_m);
                auto it = kmap.find(ck);
                if (it != kmap.end() && is_solid[it->second]) {
                    nids[i] = it->second;
                    uint8_t sbits = 1;
                    MKmer suff = hash_mkmer(mr.syms.data() + i + 1, k_m - 1, false);
                    MKmer pref = hash_mkmer(mr.syms.data() + i, k_m - 1, false);
                    if (pref_deg[suff] == 0) sbits |= 2; // dead right
                    if (suff_deg[pref] == 0) sbits |= 4; // dead left
                    st[i] = sbits;
                }
            }
            size_t i = 0;
            while (i < nk) {
                if (st[i] != 0) { ++i; continue; }
                size_t l = i, r = i;
                while (r < nk && st[r] == 0) ++r;
                if (l > 0 && r < nk && (st[l - 1] & 2) && (st[r] & 4)) {
                    for (size_t p = l; p < r; ++p) {
                        auto [ck, is_f] = canonical_mkmer(mr.syms.data() + p, k_m);
                        auto it = kmap.find(ck);
                        if (it != kmap.end()) {
                            is_solid[it->second] = 1;
                            mnodes[it->second].flags |= 2;
                        }
                    }
                }
                i = r;
            }
        }
        // Keep only solid + mercy nodes
        for (size_t i = 0; i < mnodes.size(); ++i) {
            if (!is_solid[i]) mnodes[i].cov = 0.0;
        }
    } else {
        // Multi-k transition k_prev -> k_m!
        // 1. Index all k_prev-mers of cleaned prev_ug -> (uid, cov)
        std::unordered_map<MKmer, std::pair<uint32_t, double>, MKmerHash> prev_idx;
        prev_idx.reserve(prev_ug->nodes.size() * 16 + 16);
        for (uint32_t ui = 0; ui < prev_ug->nodes.size(); ++ui) {
            const auto& u = prev_ug->nodes[ui];
            if (u.deleted || (int)u.syms.size() < k_prev) continue;
            for (size_t i = 0; i + (size_t)k_prev <= u.syms.size(); ++i) {
                auto [ck, _] = canonical_mkmer(u.syms.data() + i, k_prev);
                prev_idx[ck] = {ui, u.cov};
            }
            // Propagate k_m-mers from prev unitig directly
            if ((int)u.syms.size() >= k_m) {
                for (size_t i = 0; i + (size_t)k_m <= u.syms.size(); ++i) {
                    add_mkmer(u.syms.data() + i, u.dists.data() + i, u.cov, 0, 1, true, false);
                }
            }
        }
        // 2. Scan corrected mReads for valid junction-bridging k_m-mers
        int span = k_m - k_prev;
        for (const auto& mr : mreads) {
            if ((int)mr.syms.size() < k_m) continue;
            size_t n_prev = mr.syms.size() - (size_t)k_prev + 1;
            std::vector<uint32_t> uid_at(n_prev, UINT32_MAX);
            std::vector<double> cov_at(n_prev, 0.0);
            int run = 0;
            for (size_t i = 0; i < n_prev; ++i) {
                auto [ck, _] = canonical_mkmer(mr.syms.data() + i, k_prev);
                auto it = prev_idx.find(ck);
                if (it != prev_idx.end()) {
                    ++run;
                    uid_at[i] = it->second.first;
                    cov_at[i] = it->second.second;
                    if (run > span) {
                        size_t start = i - (size_t)span;
                        uint32_t ul = uid_at[start], ur = uid_at[i];
                        bool need = (ul != ur) || ((int)prev_ug->nodes[ul].syms.size() < k_m);
                        if (need) {
                            double cl = cov_at[start], cr = cov_at[i];
                            double cmin = std::min(cl, cr), cmax = std::max(cl, cr);
                            bool rbad = (cmax > 4.5 * cmin);
                            add_mkmer(mr.syms.data() + start, mr.dists.data() + start,
                                      cmin, 1, 0, true, rbad);
                        }
                    }
                } else {
                    run = 0;
                }
            }
        }
        // 3. Abundance-aware filter on bridging k_m-mers
        for (auto& nd : mnodes) {
            if (nd.flags & 1) continue; // from prev_ug
            if (nd.read_cnt >= 2) {
                if (nd.cov >= 25.0 && nd.read_cnt < (uint32_t)std::max(2.0, 0.06 * nd.cov)) {
                    nd.cov = 0.0;
                }
            } else {
                // Single read bridge: only if low local depth and compatible flanks
                if (nd.ratio_bad || nd.cov > 10.0) nd.cov = 0.0;
            }
        }
    }

    // Build oriented adjacency among surviving mnodes via (k_m - 1)-mer prefix/suffix!
    // Wait: to avoid false transitions across shared (k_m - 1)-mers when k_m is large,
    // actually in a node-centric DBG, edge u -> v exists iff suffix_{k-1}(u) == prefix_{k-1}(v)!
    // Build prefix_map: hash(prefix_{k-1}(node, strand)) -> list of (node_id, strand)
    prefix_map.reserve(mnodes.size() * 2 + 16);
    for (uint32_t i = 0; i < mnodes.size(); ++i) {
        if (mnodes[i].cov <= 0.0) continue;
        const uint64_t* s = sym_pool.data() + mnodes[i].pool_off;
        prefix_map[hash_mkmer(s, k_m - 1, false)].push_back({i, 0});
        prefix_map[hash_mkmer(s + 1, k_m - 1, true)].push_back({i, 1});
    }

    auto get_outs = [&](uint32_t id, uint8_t st, std::vector<std::pair<uint32_t, uint8_t>>& outs) {
        outs.clear();
        const uint64_t* s = sym_pool.data() + mnodes[id].pool_off;
        MKmer suf = (st == 0) ? hash_mkmer(s + 1, k_m - 1, false) : hash_mkmer(s, k_m - 1, true);
        auto it = prefix_map.find(suf);
        if (it == prefix_map.end()) return;
        for (auto [v, sv] : it->second) {
            if (v == id && sv == (st ^ 1)) continue; // skip self hairpin
            outs.push_back({v, sv});
        }
    };

    auto get_ins = [&](uint32_t id, uint8_t st, std::vector<std::pair<uint32_t, uint8_t>>& ins) {
        // Incoming to (id, st) == reverse of outgoing from (id, st ^ 1)
        get_outs(id, st ^ 1, ins);
        for (auto& e : ins) e.second ^= 1;
    };

    // Compact surviving mnodes into MUnitigGraph
    MUnitigGraph ug;
    ug.k = k_m;
    std::vector<std::pair<uint32_t, uint8_t>> outs_buf, ins_buf;
    std::vector<uint32_t> node_to_uid(mnodes.size(), UINT32_MAX);
    std::vector<std::pair<uint32_t, uint8_t>> first_node_map(mnodes.size() * 2, {UINT32_MAX, 0});

    for (uint32_t seed = 0; seed < mnodes.size(); ++seed) {
        if (mnodes[seed].cov <= 0.0 || (mnodes[seed].flags & 4)) continue;
        uint32_t cur = seed;
        uint8_t sc = 0;
        bool is_circ = false;

        // Walk backwards
        for (;;) {
            get_ins(cur, sc, ins_buf);
            if (ins_buf.size() != 1) break;
            auto [pv, spv] = ins_buf[0];
            if (pv == cur) break;
            get_outs(pv, spv, outs_buf);
            if (outs_buf.size() != 1) break;
            if (pv == seed && spv == 0) { is_circ = true; break; }
            if (mnodes[pv].flags & 4) break;
            cur = pv; sc = spv;
        }

        uint32_t start_id = cur; uint8_t start_s = sc;
        std::vector<uint64_t> syms;
        std::vector<uint16_t> dists;
        double cov_sum = 0.0;
        size_t cnt = 0;

        auto append_node_full = [&](uint32_t id, uint8_t st) {
            const uint64_t* s = sym_pool.data() + mnodes[id].pool_off;
            const uint16_t* d = dist_pool.data() + mnodes[id].dist_off;
            if (st == 0) {
                for (int i = 0; i < k_m; ++i) syms.push_back(s[i]);
                for (int i = 0; i + 1 < k_m; ++i) dists.push_back(d[i]);
            } else {
                for (int i = 0; i < k_m; ++i) syms.push_back(mini_rc(s[k_m - 1 - i]));
                for (int i = 0; i + 1 < k_m; ++i) dists.push_back(d[k_m - 2 - i]);
            }
        };
        auto append_node_step = [&](uint32_t id, uint8_t st) {
            const uint64_t* s = sym_pool.data() + mnodes[id].pool_off;
            const uint16_t* d = dist_pool.data() + mnodes[id].dist_off;
            if (st == 0) {
                syms.push_back(s[k_m - 1]);
                dists.push_back(d[k_m - 2]);
            } else {
                syms.push_back(mini_rc(s[0]));
                dists.push_back(d[0]);
            }
        };

        mnodes[cur].flags |= 4;
        append_node_full(cur, sc);
        cov_sum += mnodes[cur].cov;
        ++cnt;
        uint32_t last_id = cur; uint8_t last_s = sc;

        for (;;) {
            get_outs(cur, sc, outs_buf);
            if (outs_buf.size() != 1) break;
            auto [nv, snv] = outs_buf[0];
            if (nv == cur) break;
            get_ins(nv, snv, ins_buf);
            if (ins_buf.size() != 1) break;
            if (nv == start_id && snv == start_s) { is_circ = true; break; }
            if (mnodes[nv].flags & 4) break;
            mnodes[nv].flags |= 4;
            append_node_step(nv, snv);
            cov_sum += mnodes[nv].cov;
            ++cnt;
            cur = nv; sc = snv;
            last_id = cur; last_s = sc;
        }

        std::vector<uint64_t> rsyms;
        std::vector<uint16_t> rdists;
        revcomp_msyms(syms, dists, rsyms, rdists);
        uint8_t flipped = (rsyms < syms) ? 1 : 0;
        MUnitig u;
        u.syms = flipped ? std::move(rsyms) : std::move(syms);
        u.dists = flipped ? std::move(rdists) : std::move(dists);
        u.cov = cnt > 0 ? cov_sum / (double)cnt : 1.0;
        u.circular = is_circ;
        uint32_t uid = (uint32_t)ug.nodes.size();
        ug.nodes.push_back(std::move(u));

        first_node_map[2 * start_id + start_s] = {uid, flipped};
        first_node_map[2 * last_id + (last_s ^ 1)] = {uid, (uint8_t)(flipped ^ 1)};
    }

    // Build edges in MUnitigGraph via exact first/last k_m-mer prefixes!
    std::unordered_map<MKmer, std::vector<std::pair<uint32_t, uint8_t>>, MKmerHash> u_pref;
    u_pref.reserve(ug.nodes.size() * 2 + 16);
    for (uint32_t i = 0; i < ug.nodes.size(); ++i) {
        if (ug.nodes[i].circular) continue;
        const auto& s = ug.nodes[i].syms;
        u_pref[hash_mkmer(s.data(), k_m - 1, false)].push_back({i, 0});
        u_pref[hash_mkmer(s.data() + (s.size() - (k_m - 1)), k_m - 1, true)].push_back({i, 1});
    }
    for (uint32_t i = 0; i < ug.nodes.size(); ++i) {
        if (ug.nodes[i].circular) continue;
        const auto& s = ug.nodes[i].syms;
        // Forward exit suffix
        auto it0 = u_pref.find(hash_mkmer(s.data() + (s.size() - (k_m - 1)), k_m - 1, false));
        if (it0 != u_pref.end()) {
            for (auto [v, sv] : it0->second) {
                if (v == i && sv == 1) continue;
                ug.add_edge_sym(i, 0, v, sv);
            }
        }
        // Reverse exit suffix = rc(prefix of s)
        auto it1 = u_pref.find(hash_mkmer(s.data(), k_m - 1, true));
        if (it1 != u_pref.end()) {
            for (auto [v, sv] : it1->second) {
                if (v == i && sv == 0) continue;
                ug.add_edge_sym(i, 1, v, sv);
            }
        }
    }

    ug.clean(is_final);
    std::cerr << "[StrataMDBG] k_m=" << k_m
              << " mnodes=" << mnodes.size()
              << " munitigs=" << ug.nodes.size()
              << " (" << (now_sec() - t0) << "s)\n";
    return ug;
}

// ============================================================================
// Step L4: Base-Space Reconstruction + 2-Round Banded NW Polishing + Dedup
// ============================================================================

struct ReadContigAln {
    uint32_t rid = UINT32_MAX;
    uint32_t cid = UINT32_MAX;
    uint8_t rel_st = 0; // 0=same as contig, 1=rc of read aligns to contig
    std::vector<std::pair<uint32_t, uint32_t>> anchors; // (contig_midx, read_oriented_bp_pos) sorted by contig_midx
};

// Reusable thread-local DP workspace for zero-allocation banded NW polishing!
struct PolWorkspace {
    std::vector<int> M_prev, I_prev, D_prev, M_cur, I_cur, D_cur;
    std::vector<uint8_t> bt;
    std::vector<int8_t> read_op; // per-read op at each template pos: -1=none, 0..3=base, 4=DEL
    std::vector<std::array<int, 5>> base_cnt;
    std::vector<std::map<std::string, int>> ins_after;
};

// Semi-global banded affine-gap NW alignment of padded query q onto template tmpl (FREE query end gaps!)
static void align_and_pileup(
    const std::string& tmpl,
    const std::string& q,
    int band,
    PolWorkspace& ws) {

    int n = (int)tmpl.size();
    int m = (int)q.size();
    if (n == 0 || m == 0) return;

    const int NEG_INF = -100000000;
    const int MATCH = 2, MISMATCH = -4, GAP_OPEN = -4, GAP_EXT = -2;
    int W = 2 * band + 1;
    ws.M_prev.assign(W, NEG_INF);
    ws.I_prev.assign(W, NEG_INF);
    ws.D_prev.assign(W, NEG_INF);
    ws.M_cur.resize(W);
    ws.I_cur.resize(W);
    ws.D_cur.resize(W);
    size_t bt_sz = (size_t)(n + 1) * W;
    if (ws.bt.size() < bt_sz) ws.bt.resize(bt_sz);

    // Center band along (0, pad_est) -> (n, m - pad_est) so ±12 bp pads sit squarely at the center of the band!
    int pad_est = std::max(0, std::min(14, (m - n) / 2));
    int span_m = std::max(1, m - 2 * pad_est);
    auto center_j = [&](int i) -> int {
        return pad_est + (int)(((int64_t)i * span_m) / std::max(1, n));
    };

    // Row 0: FREE prefix overhang on q (0 penalty -> absorbs ±12 bp window pad with zero edge bias!)
    int c0 = center_j(0);
    int j0_lo = std::max(0, c0 - band);
    int j0_hi = std::min(m, c0 + band);
    for (int j = j0_lo; j <= j0_hi; ++j) {
        int bj = j - c0 + band;
        if (j == 0) {
            ws.M_prev[bj] = 0;
            ws.bt[bj] = 0;
        } else {
            ws.I_prev[bj] = 0;
            ws.bt[bj] = (1 << 2);
        }
    }

    for (int i = 1; i <= n; ++i) {
        std::fill(ws.M_cur.begin(), ws.M_cur.end(), NEG_INF);
        std::fill(ws.I_cur.begin(), ws.I_cur.end(), NEG_INF);
        std::fill(ws.D_cur.begin(), ws.D_cur.end(), NEG_INF);
        int ci = center_j(i);
        int cp = center_j(i - 1);
        int j_lo = std::max(0, ci - band);
        int j_hi = std::min(m, ci + band);
        size_t row_off = (size_t)i * W;
        char tc = tmpl[i - 1];

        for (int j = j_lo; j <= j_hi; ++j) {
            int bj = j - ci + band;
            uint8_t bcode = 0;

            int bp_same = j - cp + band;
            if (bp_same >= 0 && bp_same < W) {
                int sM = ws.M_prev[bp_same] + GAP_OPEN + GAP_EXT;
                int sD = ws.D_prev[bp_same] + GAP_EXT;
                int sI = ws.I_prev[bp_same] + GAP_OPEN + GAP_EXT;
                int best = sM; uint8_t from = 0;
                if (sD > best) { best = sD; from = 2; }
                if (sI > best) { best = sI; from = 1; }
                ws.D_cur[bj] = best;
                bcode |= (uint8_t)(from << 4);
            }

            if (j > 0 && bj - 1 >= 0) {
                int sM = ws.M_cur[bj - 1] + GAP_OPEN + GAP_EXT;
                int sI = ws.I_cur[bj - 1] + GAP_EXT;
                int sD = ws.D_cur[bj - 1] + GAP_OPEN + GAP_EXT;
                int best = sM; uint8_t from = 0;
                if (sI > best) { best = sI; from = 1; }
                if (sD > best) { best = sD; from = 2; }
                ws.I_cur[bj] = best;
                bcode |= (uint8_t)(from << 2);
            }

            if (j > 0) {
                int bp_diag = (j - 1) - cp + band;
                if (bp_diag >= 0 && bp_diag < W) {
                    int sub = (tc == q[j - 1]) ? MATCH : MISMATCH;
                    int sM = ws.M_prev[bp_diag] + sub;
                    int sI = ws.I_prev[bp_diag] + sub;
                    int sD = ws.D_prev[bp_diag] + sub;
                    int best = sM; uint8_t from = 0;
                    if (sI > best) { best = sI; from = 1; }
                    if (sD > best) { best = sD; from = 2; }
                    ws.M_cur[bj] = best;
                    bcode |= from;
                }
            }
            ws.bt[row_off + bj] = bcode;
        }
        ws.M_prev.swap(ws.M_cur);
        ws.I_prev.swap(ws.I_cur);
        ws.D_prev.swap(ws.D_cur);
    }

    // FREE suffix overhang on q at i == n!
    int cn = center_j(n);
    int best_score = NEG_INF, best_j = m, best_st = 0;
    for (int j = std::max(0, cn - band); j <= std::min(m, cn + band); ++j) {
        int bj = j - cn + band;
        int sc[3] = {ws.M_prev[bj], ws.I_prev[bj], ws.D_prev[bj]};
        for (int st = 0; st < 3; ++st) {
            if (sc[st] > best_score) {
                best_score = sc[st];
                best_j = j;
                best_st = st;
            }
        }
    }
    if (best_score < 0) return; // failed/divergent read alignment

    ws.read_op.assign(n, -1);
    int i = n, j = best_j, st = best_st;
    std::string cur_ins;
    while (i > 0) {
        int ci = center_j(i);
        int bj = j - ci + band;
        if (bj < 0 || bj >= W) break;
        uint8_t bc = ws.bt[(size_t)i * W + bj];
        if (st == 0) {
            if (!cur_ins.empty()) {
                std::reverse(cur_ins.begin(), cur_ins.end());
                if (cur_ins.size() <= 12) {
                    int ins_pos = i;
                    if (cur_ins.size() == 1) {
                        char ic = cur_ins[0];
                        while (ins_pos > 0 && tmpl[ins_pos - 1] == ic) --ins_pos;
                    }
                    ws.ins_after[ins_pos][cur_ins]++;
                }
                cur_ins.clear();
            }
            ws.read_op[i - 1] = base_to_2bit(q[j - 1]);
            st = bc & 3;
            --i; --j;
        } else if (st == 1) {
            cur_ins.push_back(q[j - 1]);
            st = (bc >> 2) & 3;
            --j;
        } else {
            if (!cur_ins.empty()) {
                std::reverse(cur_ins.begin(), cur_ins.end());
                if (cur_ins.size() <= 12) {
                    int ins_pos = i;
                    if (cur_ins.size() == 1) {
                        char ic = cur_ins[0];
                        while (ins_pos > 0 && tmpl[ins_pos - 1] == ic) --ins_pos;
                    }
                    ws.ins_after[ins_pos][cur_ins]++;
                }
                cur_ins.clear();
            }
            ws.read_op[i - 1] = 4; // DEL
            st = (bc >> 4) & 3;
            --i;
        }
    }
    if (!cur_ins.empty()) {
        std::reverse(cur_ins.begin(), cur_ins.end());
        if (cur_ins.size() <= 12) ws.ins_after[0][cur_ins]++;
    }
    // Exact per-read left-normalization of homopolymer deletions!
    for (int p = 1; p < n; ++p) {
        if (ws.read_op[p] == 4) {
            int qpos = p;
            char dc = tmpl[p];
            int8_t db = base_to_2bit(dc);
            while (qpos > 0 && tmpl[qpos - 1] == dc && ws.read_op[qpos - 1] == db) {
                std::swap(ws.read_op[qpos], ws.read_op[qpos - 1]);
                --qpos;
            }
        }
    }
    for (int p = 0; p < n; ++p) {
        if (ws.read_op[p] >= 0) ws.base_cnt[p][ws.read_op[p]]++;
    }
}

// Polish template tmpl containing [core_s .. core_e) flanked by left/right context,
// tracking exact updated [core_s .. core_e) across rounds so window boundaries have ZERO seam artifacts!
static std::string polish_window_ctx(std::string tmpl, int core_s, int core_e,
                                     const std::vector<std::string>& reads,
                                     bool is_hifi, int n_rounds, PolWorkspace& ws) {
    if (reads.size() < 2 || tmpl.empty()) {
        return tmpl.substr(core_s, std::max(0, core_e - core_s));
    }

    for (int rd = 0; rd < n_rounds; ++rd) {
        int band = is_hifi ? 12 : (rd == 0 ? 20 : 14);
        int n = (int)tmpl.size();
        ws.base_cnt.assign(n, {0, 0, 0, 0, 0});
        ws.ins_after.assign(n + 1, std::map<std::string, int>{});

        for (const auto& q : reads) {
            if (std::abs((int)q.size() - n) > std::max(55, n / 4)) continue;
            align_and_pileup(tmpl, q, band, ws);
        }

        std::string next_s;
        next_s.reserve(n + 32);
        int next_cs = 0, next_ce = 0;
        {
            int tot0 = ws.base_cnt[0][0] + ws.base_cnt[0][1] + ws.base_cnt[0][2] + ws.base_cnt[0][3] + ws.base_cnt[0][4];
            int ins_tot = 0, best_ic = 0;
            std::string best_istr;
            for (const auto& [istr, ic] : ws.ins_after[0]) {
                ins_tot += ic;
                if (ic > best_ic) { best_ic = ic; best_istr = istr; }
            }
            if (tot0 > 0 && ins_tot * 2 > tot0 && !best_istr.empty()) next_s.append(best_istr);
        }
        if (core_s == 0) next_cs = 0; // window 0 owns leading insertions before base 0!
        for (int p = 0; p < n; ++p) {
            int tot = ws.base_cnt[p][0] + ws.base_cnt[p][1] + ws.base_cnt[p][2] + ws.base_cnt[p][3] + ws.base_cnt[p][4];
            if (tot == 0) {
                next_s.push_back(tmpl[p]);
            } else {
                if (ws.base_cnt[p][4] * 2 > tot) {
                    // deleted
                } else {
                    int best_b = 0, best_c = -1;
                    for (int b = 0; b < 4; ++b) {
                        if (ws.base_cnt[p][b] > best_c) { best_c = ws.base_cnt[p][b]; best_b = b; }
                    }
                    next_s.push_back(bit2_to_base(best_b));
                }
            }
            int ins_tot = 0, best_ic = 0;
            std::string best_istr;
            for (const auto& [istr, ic] : ws.ins_after[p + 1]) {
                ins_tot += ic;
                if (ic > best_ic) { best_ic = ic; best_istr = istr; }
            }
            int cov_here = std::max(tot, 1);
            if (ins_tot * 2 > cov_here && !best_istr.empty()) {
                next_s.append(best_istr);
            }
            // Insertions after p (i.e., ins_after[p+1]) belong to window ending at p+1!
            if (p + 1 == core_s) next_cs = (int)next_s.size();
            if (p + 1 == core_e) next_ce = (int)next_s.size();
        }
        if (core_e >= n) next_ce = (int)next_s.size();
        bool converged = (next_s == tmpl);
        tmpl = std::move(next_s);
        core_s = std::max(0, std::min(next_cs, (int)tmpl.size()));
        core_e = std::max(core_s, std::min(next_ce, (int)tmpl.size()));
        if (converged || tmpl.empty()) break;
    }
    return tmpl.substr(core_s, core_e - core_s);
}

// Post-polishing self-containment & end-overlap deduplication to guarantee duplication_ratio ~ 1.00
static std::vector<std::pair<std::string, double>> deduplicate_polished_contigs(
    std::vector<std::pair<std::string, double>> contigs) {

    // Sort longest first
    std::sort(contigs.begin(), contigs.end(), [](const auto& a, const auto& b) {
        return a.first.size() > b.first.size();
    });

    const int K = 19;
    const uint64_t MASK = (1ULL << (2 * K)) - 1ULL;
    const uint64_t THR = UINT64_MAX / 24; // ~1 seed per 24 bp

    std::unordered_set<uint64_t> seen_seeds;
    seen_seeds.reserve(2000000);

    std::vector<std::pair<std::string, double>> kept;
    kept.reserve(contigs.size());

    auto extract_seeds = [&](const std::string& s, std::vector<uint64_t>& out) {
        out.clear();
        uint64_t f = 0, r = 0;
        int v = 0;
        for (size_t i = 0; i < s.size(); ++i) {
            int8_t b = base_to_2bit(s[i]);
            if (b < 0) { v = 0; f = r = 0; continue; }
            f = ((f << 2) | (uint64_t)b) & MASK;
            r = (r >> 2) | ((uint64_t)(b ^ 3) << (2 * (K - 1)));
            if (++v >= K) {
                uint64_t can = f < r ? f : r;
                if (splitmix64(can) < THR) out.push_back(can);
            }
        }
    };

    std::vector<uint64_t> seeds;
    size_t dropped = 0;
    for (auto& [seq, cov] : contigs) {
        if (seq.size() < 500) continue;
        extract_seeds(seq, seeds);
        if (!seeds.empty()) {
            size_t hit = 0;
            for (uint64_t sd : seeds) if (seen_seeds.count(sd)) ++hit;
            if (double(hit) / double(seeds.size()) >= 0.78) {
                ++dropped;
                continue; // redundant contained contig!
            }
        }
        // Check end trimming if prefix/suffix is heavily covered by already-kept longer contigs
        if (seq.size() >= 1500 && seeds.size() >= 40) {
            // Compute prefix/suffix already-covered runs (sliding over 200bp chunks)
            int n_chunks = (int)(seq.size() / 200);
            std::vector<uint8_t> cov_ch(n_chunks, 0);
            for (int c = 0; c < n_chunks; ++c) {
                std::vector<uint64_t> cs;
                extract_seeds(seq.substr((size_t)c * 200, 200), cs);
                if (cs.empty()) continue;
                size_t h = 0;
                for (uint64_t sd : cs) if (seen_seeds.count(sd)) ++h;
                if (h * 4 >= cs.size() * 3) cov_ch[c] = 1;
            }
            int trim_l = 0;
            while (trim_l < n_chunks && cov_ch[trim_l]) ++trim_l;
            int trim_r = 0;
            while (trim_r < n_chunks - trim_l && cov_ch[n_chunks - 1 - trim_r]) ++trim_r;
            size_t cut_l = (trim_l >= 2) ? (size_t)trim_l * 200 : 0;
            size_t cut_r = (trim_r >= 2) ? (size_t)trim_r * 200 : 0;
            if (cut_l + cut_r > 0) {
                if (seq.size() <= cut_l + cut_r + 500) {
                    ++dropped;
                    continue;
                }
                seq = seq.substr(cut_l, seq.size() - cut_l - cut_r);
                extract_seeds(seq, seeds);
            }
        }
        for (uint64_t sd : seeds) seen_seeds.insert(sd);
        kept.emplace_back(std::move(seq), cov);
    }
    std::cerr << "[StrataMDBG] Post-polish dedup: kept=" << kept.size()
              << " dropped=" << dropped << "\n";
    return kept;
}

static std::vector<std::pair<std::string, double>> assemble_long_reads(
    const std::vector<ManifestEntry>& entries, bool is_hifi, int threads) {

    double t_start = now_sec();
    LongReadStore store;
    store.init();
    SingleMiniDigiNorm diginorm;
    diginorm.init(1ULL << 26); // 64 MB sketch

    uint64_t raw_reads = 0, raw_bases = 0, skipped_diginorm = 0;
    const uint8_t digi_cap = is_hifi ? 75 : 85;
    for (const auto& e : entries) {
        for (const auto& f : e.files) {
            FastxReader rd;
            if (!rd.open(f)) {
                std::cerr << "[StrataMDBG] ERROR: failed to open " << f << "\n";
                std::exit(1);
            }
            // Parallel batch ingestion + HPC minimizer extraction across all threads!
            const size_t BATCH = 4096;
            std::vector<std::string> batch_seqs;
            batch_seqs.reserve(BATCH);
            std::vector<std::vector<MiniOcc>> batch_minis;

            auto flush_batch = [&]() {
                if (batch_seqs.empty()) return;
                size_t bn = batch_seqs.size();
                batch_minis.resize(bn);
                std::atomic<size_t> idx{0};
                auto worker = [&]() {
                    for (;;) {
                        size_t s = idx.fetch_add(32);
                        if (s >= bn) break;
                        size_t ed = std::min(bn, s + 32);
                        for (size_t i = s; i < ed; ++i) {
                            if (batch_seqs[i].size() >= 600) {
                                extract_hpc_minimizers(batch_seqs[i], batch_minis[i]);
                            } else {
                                batch_minis[i].clear();
                            }
                        }
                    }
                };
                std::vector<std::thread> pool;
                for (int t = 0; t < threads; ++t) pool.emplace_back(worker);
                for (auto& th : pool) th.join();

                for (size_t i = 0; i < bn; ++i) {
                    if (batch_minis[i].size() < 4) continue;
                    if (!diginorm.should_keep(batch_minis[i], (uint32_t)batch_seqs[i].size(), digi_cap)) {
                        ++skipped_diginorm;
                        continue;
                    }
                    store.add_read(batch_seqs[i], std::move(batch_minis[i]));
                }
                batch_seqs.clear();
            };

            std::string nm, seq, qual;
            while (rd.next(nm, seq, qual)) {
                ++raw_reads;
                raw_bases += seq.size();
                if (seq.size() < 600) continue;
                batch_seqs.push_back(std::move(seq));
                if (batch_seqs.size() >= BATCH) flush_batch();
            }
            flush_batch();
        }
    }

    std::cerr << "[StrataMDBG] Ingested " << raw_reads << " reads (" << (raw_bases / 1e6)
              << " Mbp), kept " << store.num_reads() << " (" << (store.total_bases / 1e6)
              << " Mbp, diginorm_skipped=" << skipped_diginorm << ") ("
              << (now_sec() - t_start) << "s)\n";

    if (store.num_reads() == 0) return {};

    // Step L2: Minimizer-space error correction & chimera splitting
    auto mreads = correct_and_split_mreads(store, is_hifi, threads);
    if (mreads.empty()) return {};

    // Determine adaptive k_m schedule safely from corrected mRead length distribution
    std::vector<size_t> mlens;
    mlens.reserve(mreads.size());
    for (const auto& mr : mreads) mlens.push_back(mr.syms.size());
    std::sort(mlens.begin(), mlens.end());
    size_t p75_m = mlens[(size_t)(0.75 * (mlens.size() - 1))];
    size_t p90_m = mlens[(size_t)(0.90 * (mlens.size() - 1))];
    std::cerr << "[StrataMDBG] Corrected mRead len p50=" << mlens[mlens.size() / 2]
              << " p75=" << p75_m << " p90=" << p90_m << " max=" << mlens.back() << "\n";

    std::vector<int> k_sched = {4, 6, 9, 14, 22, 35, 55};
    if (p75_m >= 85) k_sched.push_back(75);
    while (k_sched.size() > 2 && (size_t)k_sched.back() > std::max<size_t>(10, (size_t)(0.85 * p90_m))) {
        k_sched.pop_back();
    }

    // Step L3: Iterative Multi-k MDBG with low-coverage contig banking
    std::vector<MUnitig> banked_contigs;
    MUnitigGraph ug = build_mdbg_step(mreads, nullptr, 0, k_sched[0], k_sched.size() == 1);
    int k_prev = k_sched[0];

    for (size_t ki = 1; ki < k_sched.size(); ++ki) {
        int k_next = k_sched[ki];
        bool is_final = (ki + 1 == k_sched.size());
        // Bank any cleaned mUnitig shorter than k_next that is >= 450 bp (prevents losing 5x short contigs!)
        for (const auto& u : ug.nodes) {
            if (!u.deleted && (int)u.syms.size() < k_next && u.est_bp() >= 450 && u.cov >= 1.5) {
                banked_contigs.push_back(u);
            }
        }
        ug = build_mdbg_step(mreads, &ug, k_prev, k_next, is_final);
        k_prev = k_next;
    }

    // Collect final mContigs: trim shared (k_max - 1) junction overlaps on linear mUnitigs!
    int k_max = ug.k;
    int m_ov = k_max - 1;
    std::vector<MUnitig> final_mcontigs;
    std::unordered_set<uint64_t> covered_syms;

    // First emit final k_max mUnitigs (longest first, trimming junction overlaps cleanly)
    std::vector<int> trim_l(ug.nodes.size(), 0), trim_r(ug.nodes.size(), 0);
    for (uint32_t u = 0; u < ug.nodes.size(); ++u) {
        if (ug.nodes[u].deleted || ug.nodes[u].circular) continue;
        if (ug.nodes[u].est_bp() < 500) continue;
        for (uint8_t su = 0; su < 2; ++su) {
            if (ug.nodes[u].out[su].size() != 1) continue;
            auto [v, sv] = ug.nodes[u].out[su][0];
            if (v == u || ug.nodes[v].deleted || ug.nodes[v].est_bp() < 500) continue;
            size_t vin = ug.nodes[v].out[sv ^ 1].size();
            if (vin >= 2 || (vin == 1 && u < v)) {
                int cut = std::max(0, m_ov - 1);
                if (su == 0) trim_r[u] = cut;
                else trim_l[u] = cut;
            }
        }
    }

    for (uint32_t u = 0; u < ug.nodes.size(); ++u) {
        if (ug.nodes[u].deleted) continue;
        MUnitig mc = ug.nodes[u];
        if (mc.circular && (int)mc.syms.size() > m_ov) {
            // Strip repeated (k_max - 1) wrap-around minimizers
            mc.syms.resize(mc.syms.size() - m_ov);
            if (mc.dists.size() >= mc.syms.size()) mc.dists.resize(mc.syms.size() - 1);
        } else {
            int tl = trim_l[u], tr = trim_r[u];
            if ((int)mc.syms.size() - tl - tr >= 3) {
                mc.syms = std::vector<uint64_t>(mc.syms.begin() + tl, mc.syms.end() - tr);
                if (mc.dists.size() >= (size_t)(tl + tr)) {
                    mc.dists = std::vector<uint16_t>(mc.dists.begin() + tl, mc.dists.end() - tr);
                }
            }
        }
        if (mc.syms.size() >= 3 && mc.est_bp() >= 450) {
            for (uint64_t s : mc.syms) covered_syms.insert(mini_code(s));
            final_mcontigs.push_back(std::move(mc));
        }
    }

    // Add non-redundant banked mContigs (longest first, < 35% already covered)
    std::sort(banked_contigs.begin(), banked_contigs.end(), [](const MUnitig& a, const MUnitig& b) {
        return a.est_bp() > b.est_bp();
    });
    size_t banked_added = 0;
    for (auto& mc : banked_contigs) {
        if (mc.syms.size() < 3) continue;
        size_t hit = 0;
        for (uint64_t s : mc.syms) if (covered_syms.count(mini_code(s))) ++hit;
        if (double(hit) / double(mc.syms.size()) < 0.30) {
            for (uint64_t s : mc.syms) covered_syms.insert(mini_code(s));
            final_mcontigs.push_back(std::move(mc));
            ++banked_added;
        }
    }
    std::cerr << "[StrataMDBG] Final mContigs=" << final_mcontigs.size()
              << " (banked_rescued=" << banked_added << ")\n";

    if (final_mcontigs.empty()) return {};

    // ========================================================================
    // Step L4.1: Map raw reads back to final mContigs in minimizer space
    // ========================================================================
    double t_pol0 = now_sec();
    struct CtgMiniPos { uint32_t cid; uint32_t midx; uint8_t strand; };
    std::unordered_map<uint64_t, std::vector<CtgMiniPos>> ctg_idx;
    ctg_idx.reserve(covered_syms.size() * 2 + 16);
    for (uint32_t cid = 0; cid < final_mcontigs.size(); ++cid) {
        const auto& syms = final_mcontigs[cid].syms;
        for (uint32_t j = 0; j < syms.size(); ++j) {
            auto& v = ctg_idx[mini_code(syms[j])];
            if (v.size() < 32) v.push_back({cid, j, mini_strand(syms[j])});
        }
    }

    // Map each raw read to its best primary mContig alignment
    size_t nr = store.num_reads();
    std::vector<ReadContigAln> alns(nr);
    std::atomic<size_t> next_map{0};
    auto map_worker = [&]() {
        struct Hit { uint32_t cid; uint8_t rel; uint32_t cmidx; uint16_t rmidx; uint32_t rpos; uint16_t raw_len; };
        std::vector<Hit> hits;
        for (;;) {
            size_t r = next_map.fetch_add(1);
            if (r >= nr) break;
            const auto& mr = store.mreads[r];
            uint32_t rlen = store.read_len(r);
            if (mr.size() < 3) continue;
            hits.clear();
            for (uint16_t i = 0; i < mr.size(); ++i) {
                auto it = ctg_idx.find(mini_code(mr[i].sym));
                if (it == ctg_idx.end()) continue;
                uint8_t rst = mini_strand(mr[i].sym);
                for (const auto& cp : it->second) {
                    hits.push_back({cp.cid, (uint8_t)(rst ^ cp.strand), cp.midx, i, mr[i].pos, mr[i].raw_len});
                }
            }
            if (hits.empty()) continue;
            std::sort(hits.begin(), hits.end(), [](const Hit& a, const Hit& b) {
                if (a.cid != b.cid) return a.cid < b.cid;
                if (a.rel != b.rel) return a.rel < b.rel;
                if (a.cmidx != b.cmidx) return a.cmidx < b.cmidx;
                return a.rmidx < b.rmidx;
            });

            int best_score = 0;
            ReadContigAln best_aln;
            best_aln.rid = (uint32_t)r;
            best_aln.cid = UINT32_MAX;
            best_aln.rel_st = 0;

            size_t hi = 0;
            while (hi < hits.size()) {
                size_t he = hi + 1;
                while (he < hits.size() && hits[he].cid == hits[hi].cid && hits[he].rel == hits[hi].rel) ++he;
                size_t cnt = he - hi;
                if (cnt >= 3) {
                    uint8_t rel = hits[hi].rel;
                    std::vector<int> dp(cnt, 1), par(cnt, -1);
                    int bk = 0;
                    for (size_t i = 0; i < cnt; ++i) {
                        const auto& a = hits[hi + i];
                        size_t lb = (i > 20) ? (i - 20) : 0;
                        for (size_t j = lb; j < i; ++j) {
                            const auto& b = hits[hi + j];
                            if (a.cmidx <= b.cmidx || a.cmidx - b.cmidx > 20) continue;
                            int32_t dr = (rel == 0) ? ((int32_t)a.rpos - (int32_t)b.rpos)
                                                    : ((int32_t)b.rpos - (int32_t)a.rpos);
                            if (dr <= 0 || dr > 6000) continue;
                            if (dp[j] + 1 > dp[i]) { dp[i] = dp[j] + 1; par[i] = (int)j; }
                        }
                        if (dp[i] > dp[bk]) bk = (int)i;
                    }
                    if (dp[bk] >= 3 && dp[bk] > best_score) {
                        best_score = dp[bk];
                        best_aln.cid = hits[hi].cid;
                        best_aln.rel_st = rel;
                        best_aln.anchors.clear();
                        for (int k = bk; k >= 0; k = par[k]) {
                            const auto& hk = hits[hi + k];
                            // Exact oriented start coordinate of this HPC 17-mer on oriented read!
                            uint32_t end_fwd = std::min<uint32_t>(rlen, hk.rpos + hk.raw_len);
                            uint32_t opos = (rel == 0) ? hk.rpos : (rlen - end_fwd);
                            best_aln.anchors.push_back({hk.cmidx, opos});
                        }
                        std::reverse(best_aln.anchors.begin(), best_aln.anchors.end());
                    }
                }
                hi = he;
            }
            if (best_aln.cid != UINT32_MAX) alns[r] = std::move(best_aln);
        }
    };
    {
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) pool.emplace_back(map_worker);
        for (auto& th : pool) th.join();
    }

    // Group mapped reads by contig id
    std::vector<std::vector<uint32_t>> ctg_reads(final_mcontigs.size());
    size_t mapped_cnt = 0;
    for (uint32_t r = 0; r < nr; ++r) {
        if (alns[r].cid != UINT32_MAX && alns[r].anchors.size() >= 3) {
            ctg_reads[alns[r].cid].push_back(r);
            ++mapped_cnt;
        }
    }
    std::cerr << "[StrataMDBG] Mapped " << mapped_cnt << "/" << nr << " raw reads to mContigs ("
              << (now_sec() - t_pol0) << "s)\n";

    // ========================================================================
    // Step L4.2: Draft Base-Space Reconstruction + 2-Round Banded NW Polishing
    // ========================================================================
    double t_pol1 = now_sec();
    std::vector<std::pair<std::string, double>> polished_contigs(final_mcontigs.size());
    const int MAX_POL_DEPTH = is_hifi ? 15 : 21;
    const int POL_ROUNDS = is_hifi ? 1 : 3;

    // Parallelize across contigs AND large-contig windows via a flat task list!
    // First reconstruct draft sequences + anchor-to-bp maps per contig (very fast, parallel per contig)
    struct DraftCtg {
        std::string draft;
        std::vector<uint32_t> m_bp; // base coordinate of each minimizer i in draft
    };
    std::vector<DraftCtg> drafts(final_mcontigs.size());
    {
        std::atomic<size_t> next_c{0};
        auto draft_worker = [&]() {
            for (;;) {
                size_t cid = next_c.fetch_add(1);
                if (cid >= final_mcontigs.size()) break;
                const auto& mc = final_mcontigs[cid];
                const auto& rids = ctg_reads[cid];
                size_t M = mc.syms.size();
                if (rids.empty() || M < 2) continue;

                // For each interval [i, i+1], collect direct spanning reads (rid, rel_st, p1, p2)
                struct SpanCand { uint32_t rid; uint8_t rel; uint32_t p1; uint32_t p2; };
                std::vector<std::vector<SpanCand>> direct(M - 1);
                // Also store multi-step spans as fallback if any interval [i, i+1] lacks direct coverage
                struct BridgeCand { uint32_t rid; uint8_t rel; uint32_t i1, i2; uint32_t p1, p2; };
                std::vector<BridgeCand> bridges;

                for (uint32_t rid : rids) {
                    const auto& aln = alns[rid];
                    for (size_t k = 0; k + 1 < aln.anchors.size(); ++k) {
                        uint32_t i1 = aln.anchors[k].first, i2 = aln.anchors[k + 1].first;
                        uint32_t p1 = aln.anchors[k].second, p2 = aln.anchors[k + 1].second;
                        if (p2 <= p1 || i2 <= i1) continue;
                        if (i2 == i1 + 1) {
                            if (direct[i1].size() < 25) direct[i1].push_back({rid, aln.rel_st, p1, p2});
                        } else if (i2 - i1 <= 8) {
                            bridges.push_back({rid, aln.rel_st, i1, i2, p1, p2});
                        }
                    }
                }

                DraftCtg dc;
                dc.m_bp.assign(M, 0);
                size_t i = 0;
                while (i + 1 < M) {
                    dc.m_bp[i] = (uint32_t)dc.draft.size();
                    if (!direct[i].empty()) {
                        auto& cands = direct[i];
                        std::sort(cands.begin(), cands.end(), [](const SpanCand& a, const SpanCand& b) {
                            return (a.p2 - a.p1) < (b.p2 - b.p1);
                        });
                        const auto& med = cands[cands.size() / 2];
                        uint32_t len = med.p2 - med.p1;
                        uint32_t rlen = store.read_len(med.rid);
                        // Exact oriented slice [med.p1 .. med.p2):
                        // on fwd: raw [p1 .. p2); on rc: raw [rlen - p2 .. rlen - p1)
                        uint32_t raw_start = (med.rel == 0) ? med.p1 : (rlen - med.p2);
                        std::string sub = store.get_substr(med.rid, raw_start, len, med.rel == 1);
                        dc.draft.append(sub);
                        ++i;
                    } else {
                        // Look for shortest bridge covering i
                        int best_b = -1;
                        uint32_t best_span = UINT32_MAX;
                        for (size_t bi = 0; bi < bridges.size(); ++bi) {
                            if (bridges[bi].i1 <= i && bridges[bi].i2 > i) {
                                uint32_t sp = bridges[bi].i2 - bridges[bi].i1;
                                if (sp < best_span) { best_span = sp; best_b = (int)bi; }
                            }
                        }
                        if (best_b >= 0) {
                            const auto& br = bridges[best_b];
                            // Interpolate fraction from i to br.i2
                            uint32_t tot_len = br.p2 - br.p1;
                            uint32_t skip_bp = (uint32_t)((double)(i - br.i1) / (double)(br.i2 - br.i1) * tot_len);
                            uint32_t p_start = br.p1 + skip_bp;
                            uint32_t len = (br.p2 > p_start) ? (br.p2 - p_start) : 1;
                            uint32_t rlen = store.read_len(br.rid);
                            uint32_t raw_start = (br.rel == 0) ? p_start : (rlen - br.p2);
                            std::string sub = store.get_substr(br.rid, raw_start, len, br.rel == 1);
                            uint32_t base0 = (uint32_t)dc.draft.size();
                            dc.draft.append(sub);
                            for (size_t k = i + 1; k < br.i2; ++k) {
                                dc.m_bp[k] = base0 + (uint32_t)((double)(k - i) / (double)(br.i2 - i) * sub.size());
                            }
                            i = br.i2;
                        } else {
                            // No read spans this rare gap: stop cleanly to avoid false join
                            if (dc.draft.size() >= 500) {
                                for (size_t k = i + 1; k < M; ++k) dc.m_bp[k] = (uint32_t)dc.draft.size();
                                break;
                            }
                            ++i;
                        }
                    }
                }
                dc.m_bp[M - 1] = (uint32_t)dc.draft.size();
                // Append the final minimizer's exact tail (~25 bp) from any read hitting M-1
                if (M >= 2 && !direct[M - 2].empty()) {
                    const auto& last = direct[M - 2][direct[M - 2].size() / 2];
                    uint32_t rlen = store.read_len(last.rid);
                    uint32_t tail = std::min<uint32_t>(30, (rlen > last.p2) ? (rlen - last.p2) : 0);
                    if (tail > 0) {
                        uint32_t raw_s = (last.rel == 0) ? last.p2 : (rlen - (last.p2 + tail));
                        if (raw_s + tail <= rlen) {
                            dc.draft.append(store.get_substr(last.rid, raw_s, tail, last.rel == 1));
                        }
                    }
                }
                drafts[cid] = std::move(dc);
            }
        };
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) pool.emplace_back(draft_worker);
        for (auto& th : pool) th.join();
    }

    // Build flat polishing tasks cut at EXACT HPC minimizer boundaries (never splitting homopolymers!)
    // flanked by ±16 bp template context so every core base sits deep inside an anchored alignment!
    struct WinTask {
        uint32_t cid;
        uint32_t widx;
        uint32_t n_wins;
        uint32_t w_start;
        uint32_t w_end;
    };
    std::vector<WinTask> tasks;
    std::vector<std::vector<std::string>> ctg_win_out(final_mcontigs.size());

    struct ProjRead {
        uint32_t rid;
        uint8_t rel;
        uint32_t c_start, c_end;
        std::vector<std::pair<uint32_t, uint32_t>> bp_anchors;
    };
    std::vector<std::vector<ProjRead>> ctg_proj(final_mcontigs.size());
    std::vector<uint32_t> ctg_max_span(final_mcontigs.size(), 40000);

    for (uint32_t cid = 0; cid < final_mcontigs.size(); ++cid) {
        const auto& dc = drafts[cid];
        uint32_t L = (uint32_t)dc.draft.size();
        if (L < 450) continue;
        // Choose cuts at exact minimizer HPC positions spaced >= 450 bp apart
        std::vector<uint32_t> cuts;
        cuts.push_back(0);
        uint32_t last_c = 0;
        for (uint32_t mp : dc.m_bp) {
            if (mp > last_c + 450 && mp + 200 < L) {
                // Split very long intervals (> 900 bp) at non-homopolymer base transitions
                while (mp > last_c + 900) {
                    uint32_t mid = last_c + 500;
                    while (mid + 1 < mp && dc.draft[mid] == dc.draft[mid - 1]) ++mid;
                    if (mid < mp) { cuts.push_back(mid); last_c = mid; }
                    else break;
                }
                if (mp > last_c + 200) { cuts.push_back(mp); last_c = mp; }
            }
        }
        while (L > last_c + 900) {
            uint32_t mid = last_c + 500;
            while (mid + 1 < L && dc.draft[mid] == dc.draft[mid - 1]) ++mid;
            if (mid + 150 < L) { cuts.push_back(mid); last_c = mid; }
            else break;
        }
        cuts.push_back(L);

        uint32_t nw = (uint32_t)(cuts.size() - 1);
        ctg_win_out[cid].resize(nw);
        for (uint32_t w = 0; w < nw; ++w) {
            tasks.push_back({cid, w, nw, cuts[w], cuts[w + 1]});
        }
        auto& projs = ctg_proj[cid];
        projs.reserve(ctg_reads[cid].size());
        for (uint32_t rid : ctg_reads[cid]) {
            const auto& aln = alns[rid];
            ProjRead pr;
            pr.rid = rid;
            pr.rel = aln.rel_st;
            pr.bp_anchors.reserve(aln.anchors.size());
            for (auto [midx, rbp] : aln.anchors) {
                if (midx < dc.m_bp.size()) {
                    pr.bp_anchors.push_back({dc.m_bp[midx], rbp});
                }
            }
            if (pr.bp_anchors.size() < 2) continue;
            pr.c_start = pr.bp_anchors.front().first;
            pr.c_end = pr.bp_anchors.back().first;
            if (pr.c_end > pr.c_start) {
                ctg_max_span[cid] = std::max<uint32_t>(ctg_max_span[cid], pr.c_end - pr.c_start + 2000);
            }
            projs.push_back(std::move(pr));
        }
        std::sort(projs.begin(), projs.end(), [](const ProjRead& a, const ProjRead& b) {
            return a.c_start < b.c_start;
        });
    }

    // Run parallel context-padded window polishing across all threads!
    {
        std::atomic<size_t> next_t{0};
        auto pol_worker = [&]() {
            std::vector<std::string> wreads;
            wreads.reserve(MAX_POL_DEPTH);
            PolWorkspace ws;
            for (;;) {
                size_t ti = next_t.fetch_add(8);
                if (ti >= tasks.size()) break;
                size_t te = std::min(tasks.size(), ti + 8);
                for (size_t k = ti; k < te; ++k) {
                    const auto& tk = tasks[k];
                    const auto& dc = drafts[tk.cid];
                    const auto& projs = ctg_proj[tk.cid];
                    uint32_t L = (uint32_t)dc.draft.size();
                    uint32_t ctx_l = std::min<uint32_t>(16, tk.w_start);
                    uint32_t ctx_r = std::min<uint32_t>(16, L - tk.w_end);
                    uint32_t t_start = tk.w_start - ctx_l;
                    uint32_t t_end   = tk.w_end + ctx_r;
                    std::string tmpl = dc.draft.substr(t_start, t_end - t_start);
                    int core_s = (int)ctx_l;
                    int core_e = (int)(ctx_l + (tk.w_end - tk.w_start));
                    wreads.clear();

                    // Strict span first; if low-coverage window (< 7 reads), relax margin to rescue 3x-5x reads!
                    auto collect_reads = [&](uint32_t ml, uint32_t mr) {
                        wreads.clear();
                        auto it = std::upper_bound(projs.begin(), projs.end(), t_start + ml,
                            [](uint32_t val, const ProjRead& pr) { return val < pr.c_start; });
                        size_t idx_end = (size_t)(it - projs.begin());
                        uint32_t mspan = ctg_max_span[tk.cid];
                        for (size_t pi = idx_end; pi > 0 && (int)wreads.size() < MAX_POL_DEPTH; --pi) {
                            const auto& pr = projs[pi - 1];
                            if (pr.c_start + mspan < t_start) break;
                            if (pr.c_end + mr < t_end) continue;
                            auto interp = [&](uint32_t cpos) -> int64_t {
                                const auto& a = pr.bp_anchors;
                                auto ait = std::lower_bound(a.begin(), a.end(), cpos,
                                    [](const std::pair<uint32_t, uint32_t>& p, uint32_t v) { return p.first < v; });
                                if (ait == a.begin()) {
                                    return (int64_t)a[0].second - ((int64_t)a[0].first - (int64_t)cpos);
                                }
                                if (ait == a.end()) {
                                    return (int64_t)a.back().second + ((int64_t)cpos - (int64_t)a.back().first);
                                }
                                auto prev = ait - 1;
                                if (ait->first == prev->first) return prev->second;
                                double f = double(cpos - prev->first) / double(ait->first - prev->first);
                                return (int64_t)std::llround(prev->second + f * (double)((int64_t)ait->second - (int64_t)prev->second));
                            };
                            int64_t rs_bp = interp(t_start);
                            int64_t re_bp = interp(t_end);
                            uint32_t rlen = store.read_len(pr.rid);
                            if (rs_bp < 0 || re_bp <= rs_bp || re_bp > (int64_t)rlen) continue;
                            uint32_t pad = (ml > 0 || mr > 0) ? 18u : 12u;
                            uint32_t pad_s = (uint32_t)std::max<int64_t>(0, rs_bp - (int64_t)pad);
                            uint32_t pad_e = (uint32_t)std::min<int64_t>(rlen, re_bp + (int64_t)pad);
                            uint32_t sub_len = pad_e - pad_s;
                            if (sub_len < 50 || sub_len > (t_end - t_start) + 160) continue;
                            uint32_t raw_start = (pr.rel == 0) ? pad_s : (rlen - pad_e);
                            wreads.push_back(store.get_substr(pr.rid, raw_start, sub_len, pr.rel == 1));
                        }
                    };
                    uint32_t margin_l = (tk.widx == 0) ? 350u : 0u;
                    uint32_t margin_r = (tk.widx + 1 == tk.n_wins) ? 350u : 0u;
                    collect_reads(margin_l, margin_r);
                    if (wreads.size() < 7) {
                        collect_reads(std::max(margin_l, 450u), std::max(margin_r, 450u));
                    }

                    ctg_win_out[tk.cid][tk.widx] = polish_window_ctx(std::move(tmpl), core_s, core_e, wreads, is_hifi, POL_ROUNDS, ws);
                }
            }
        };
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) pool.emplace_back(pol_worker);
        for (auto& th : pool) th.join();
    }

    std::vector<std::pair<std::string, double>> raw_out;
    raw_out.reserve(final_mcontigs.size());
    for (uint32_t cid = 0; cid < final_mcontigs.size(); ++cid) {
        if (ctg_win_out[cid].empty()) continue;
        std::string full;
        size_t est = 0;
        for (const auto& w : ctg_win_out[cid]) est += w.size();
        full.reserve(est);
        for (const auto& w : ctg_win_out[cid]) full.append(w);
        if (full.size() >= 500) {
            raw_out.emplace_back(std::move(full), final_mcontigs[cid].cov);
        }
    }
    std::cerr << "[StrataMDBG] Polished " << tasks.size() << " windows ("
              << raw_out.size() << " contigs) in " << (now_sec() - t_pol1) << "s\n";

    auto final_out = deduplicate_polished_contigs(std::move(raw_out));
    std::cerr << "[StrataMDBG] Finished long-read assembly in " << (now_sec() - t_start) << "s\n";
    return final_out;
}

} // namespace lr
} // namespace strata
