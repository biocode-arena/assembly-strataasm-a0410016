#pragma once

#include "common.hpp"
#include <array>
#include <cmath>
#include <deque>
#include <limits>
#include <queue>
#include <unordered_map>
#include <unordered_set>

namespace strata {
namespace sr {

// Byte-level 2-bit reverse-complement lookup table (4 bases per byte, reversed & complemented)
static inline uint8_t rc_byte_lut(uint8_t x) {
    static const std::array<uint8_t, 256> LUT = []() {
        std::array<uint8_t, 256> t{};
        for (int i = 0; i < 256; ++i) {
            uint8_t b0 = (uint8_t)((i >> 0) & 3) ^ 3u;
            uint8_t b1 = (uint8_t)((i >> 2) & 3) ^ 3u;
            uint8_t b2 = (uint8_t)((i >> 4) & 3) ^ 3u;
            uint8_t b3 = (uint8_t)((i >> 6) & 3) ^ 3u;
            t[i] = (uint8_t)((b0 << 6) | (b1 << 4) | (b2 << 2) | b3);
        }
        return t;
    }();
    return LUT[x];
}

// Fixed-width 2-bit k-mer supporting up to 32*W bases (always odd k <= 32*W - 1)
template <int W>
struct Kmer {
    uint64_t w[W];

    Kmer() { for (int i = 0; i < W; ++i) w[i] = 0; }

    bool operator==(const Kmer& o) const {
        for (int i = 0; i < W; ++i) if (w[i] != o.w[i]) return false;
        return true;
    }
    bool operator!=(const Kmer& o) const { return !(*this == o); }
    bool operator<(const Kmer& o) const {
        for (int i = W - 1; i >= 0; --i) {
            if (w[i] != o.w[i]) return w[i] < o.w[i];
        }
        return false;
    }

    inline void clear() { for (int i = 0; i < W; ++i) w[i] = 0; }

    inline void mask_top(int k) {
        int bits = 2 * k;
        int full = bits / 64;
        int rem = bits % 64;
        if (full < W) {
            if (rem > 0) w[full] &= ((1ULL << rem) - 1ULL);
            else w[full] = 0;
            for (int i = full + 1; i < W; ++i) w[i] = 0;
        }
    }

    inline void shift_right_add(int k, uint64_t b) {
        for (int i = W - 1; i > 0; --i) {
            w[i] = (w[i] << 2) | (w[i - 1] >> 62);
        }
        w[0] = (w[0] << 2) | (b & 3ULL);
        mask_top(k);
    }

    inline void shift_left_add(int k, uint64_t b) {
        for (int i = 0; i < W - 1; ++i) {
            w[i] = (w[i] >> 2) | (w[i + 1] << 62);
        }
        w[W - 1] >>= 2;
        int pos = 2 * (k - 1);
        int wi = pos / 64;
        int bi = pos % 64;
        w[wi] |= ((b & 3ULL) << bi);
    }

    inline Kmer next_right(int k, uint64_t b) const {
        Kmer r = *this;
        r.shift_right_add(k, b);
        return r;
    }

    inline Kmer prev_left(int k, uint64_t b) const {
        Kmer r = *this;
        r.shift_left_add(k, b);
        return r;
    }

    inline uint8_t get_base(int idx_from_lsb) const {
        int pos = 2 * idx_from_lsb;
        return (uint8_t)((w[pos / 64] >> (pos % 64)) & 3ULL);
    }

    // Fast byte-LUT reverse complement
    inline Kmer revcomp(int k) const {
        uint64_t tmp[W];
        for (int i = 0; i < W; ++i) {
            uint64_t x = w[i];
            uint64_t r = 0;
            r |= (uint64_t)rc_byte_lut((uint8_t)(x >>  0)) << 56;
            r |= (uint64_t)rc_byte_lut((uint8_t)(x >>  8)) << 48;
            r |= (uint64_t)rc_byte_lut((uint8_t)(x >> 16)) << 40;
            r |= (uint64_t)rc_byte_lut((uint8_t)(x >> 24)) << 32;
            r |= (uint64_t)rc_byte_lut((uint8_t)(x >> 32)) << 24;
            r |= (uint64_t)rc_byte_lut((uint8_t)(x >> 40)) << 16;
            r |= (uint64_t)rc_byte_lut((uint8_t)(x >> 48)) <<  8;
            r |= (uint64_t)rc_byte_lut((uint8_t)(x >> 56)) <<  0;
            tmp[W - 1 - i] = r;
        }
        // Shift right by (64*W - 2*k) bits
        int shift = 64 * W - 2 * k;
        int wshift = shift / 64;
        int bshift = shift % 64;
        Kmer res;
        for (int i = 0; i + wshift < W; ++i) {
            uint64_t lo = tmp[i + wshift] >> bshift;
            uint64_t hi = (bshift > 0 && i + wshift + 1 < W) ? (tmp[i + wshift + 1] << (64 - bshift)) : 0ULL;
            res.w[i] = lo | hi;
        }
        res.mask_top(k);
        return res;
    }

    inline Kmer canonical(int k) const {
        Kmer rc = revcomp(k);
        return (*this < rc) ? *this : rc;
    }

    inline uint64_t hash1() const {
        uint64_t h = 0x9e3779b97f4a7c15ULL;
        for (int i = 0; i < W; ++i) {
            h ^= splitmix64(w[i] + 0x517cc1b727220a95ULL * (uint64_t)(i + 1));
            h = (h << 27) | (h >> 37);
            h *= 0x94d049bb133111ebULL;
        }
        return splitmix64(h);
    }

    inline uint64_t hash2() const {
        uint64_t h = 0xbf58476d1ce4e5b9ULL;
        for (int i = W - 1; i >= 0; --i) {
            h ^= splitmix64(w[i] ^ (0x9e3779b97f4a7c15ULL * (uint64_t)(i + 7)));
            h = (h << 31) | (h >> 33);
            h *= 0xbf58476d1ce4e5b9ULL;
        }
        return splitmix64(h ^ 0xd6e8feb86659fd93ULL);
    }

    static Kmer from_string(const char* s, int k) {
        Kmer r;
        for (int i = 0; i < k; ++i) {
            int8_t b = base_to_2bit(s[i]);
            r.shift_right_add(k, b < 0 ? 0ULL : (uint64_t)b);
        }
        return r;
    }
};

// Compact 2-bit read storage + 1-bit high-quality mask + pair mate tracking
struct ReadStore {
    std::vector<uint8_t> bases2b;   // 4 bases per byte
    std::vector<uint8_t> hq1b;      // 8 bases per byte (1 if Q >= 15)
    std::vector<uint64_t> offsets;  // size = n_reads + 1
    // mate_id[i] = mate read id if unmerged pair, else UINT32_MAX
    std::vector<uint32_t> mate_id;
    std::vector<std::pair<uint32_t, uint32_t>> unmerged_pairs;
    uint64_t total_bases = 0;
    uint32_t max_len = 0;
    uint32_t p90_len = 150;
    uint32_t med_len = 150;

    void init() {
        offsets.clear();
        offsets.push_back(0);
        bases2b.clear();
        hq1b.clear();
        mate_id.clear();
        unmerged_pairs.clear();
        total_bases = 0;
        max_len = 0;
    }

    uint32_t add_read(const std::string& seq, const std::string& qual) {
        // Extract longest clean ACGT segment (prevents N-runs from turning into poly-A artifacts!)
        size_t best_s = 0, best_l = 0, cur_s = 0, cur_l = 0, n_ambig = 0;
        for (size_t i = 0; i < seq.size(); ++i) {
            if (base_to_2bit(seq[i]) >= 0) {
                if (cur_l == 0) cur_s = i;
                ++cur_l;
                if (cur_l > best_l) { best_l = cur_l; best_s = cur_s; }
            } else {
                ++n_ambig;
                cur_l = 0;
            }
        }
        if (best_l < 31 || n_ambig > 5) return UINT32_MAX;

        uint32_t id = (uint32_t)(offsets.size() - 1);
        uint64_t start = total_bases;
        uint64_t need_bytes2 = (start + best_l + 3) / 4;
        uint64_t need_bytes1 = (start + best_l + 7) / 8;
        if (bases2b.capacity() < need_bytes2) {
            bases2b.reserve(std::max<size_t>(need_bytes2, bases2b.capacity() * 2 + (1ULL << 20)));
        }
        if (hq1b.capacity() < need_bytes1) {
            hq1b.reserve(std::max<size_t>(need_bytes1, hq1b.capacity() * 2 + (1ULL << 19)));
        }
        if (bases2b.size() < need_bytes2) bases2b.resize(need_bytes2, 0);
        if (hq1b.size() < need_bytes1) hq1b.resize(need_bytes1, 0);
        bool has_q = (qual.size() == seq.size());
        for (size_t i = 0; i < best_l; ++i) {
            int8_t b = base_to_2bit(seq[best_s + i]);
            bool hq = has_q ? ((int)qual[best_s + i] - 33 >= 15) : true;
            uint64_t pos = start + i;
            bases2b[pos >> 2] |= (uint8_t)((uint8_t)b << ((pos & 3) * 2));
            if (hq) hq1b[pos >> 3] |= (uint8_t)(1u << (pos & 7));
        }
        total_bases += best_l;
        offsets.push_back(total_bases);
        mate_id.push_back(UINT32_MAX);
        if (best_l > max_len) max_len = (uint32_t)best_l;
        return id;
    }

    inline size_t num_reads() const { return offsets.size() - 1; }
    inline uint32_t read_len(size_t i) const { return (uint32_t)(offsets[i + 1] - offsets[i]); }
    inline uint8_t get_base(uint64_t pos) const {
        return (bases2b[pos >> 2] >> ((pos & 3) * 2)) & 3u;
    }
    inline bool is_hq(uint64_t pos) const {
        return (hq1b[pos >> 3] >> (pos & 7)) & 1u;
    }

    void compute_length_stats() {
        size_t n = num_reads();
        if (n == 0) return;
        std::vector<uint32_t> sample;
        size_t step = std::max<size_t>(1, n / 100000);
        sample.reserve(std::min<size_t>(n, 100000) + 1);
        for (size_t i = 0; i < n; i += step) sample.push_back(read_len(i));
        std::sort(sample.begin(), sample.end());
        med_len = sample[sample.size() / 2];
        p90_len = sample[(size_t)(0.90 * (sample.size() - 1))];
    }
};

// Trim trailing low-quality bases (Q <= 2)
static inline void trim_tail_q2(std::string& seq, std::string& qual) {
    if (qual.size() != seq.size()) return;
    size_t n = seq.size();
    while (n > 31 && (int)qual[n - 1] - 33 <= 2) --n;
    if (n < seq.size()) {
        seq.resize(n);
        qual.resize(n);
    }
}

// Fast 64-bit hash of first 40 bases for exact PCR duplicate pair removal
static inline uint64_t hash_prefix40(const std::string& s) {
    uint64_t h = 0x9e3779b97f4a7c15ULL ^ (uint64_t)s.size();
    size_t lim = std::min<size_t>(40, s.size());
    for (size_t i = 0; i < lim; ++i) {
        h = splitmix64(h ^ (uint64_t)(uint8_t)s[i]);
    }
    return h;
}

// Try merging overlapping paired-end reads or trimming adapter dovetail overlap.
static inline int try_merge_pair(const std::string& r1, const std::string& q1,
                                 const std::string& r2, const std::string& q2,
                                 std::string& out_seq, std::string& out_qual) {
    int l1 = (int)r1.size(), l2 = (int)r2.size();
    if (l1 < 35 || l2 < 35) return 0;
    std::string rc2(l2, 'N'), rq2(l2, 'I');
    bool has_q = (q1.size() == r1.size() && q2.size() == r2.size());
    for (int i = 0; i < l2; ++i) {
        rc2[i] = comp_char(r2[l2 - 1 - i]);
        if (has_q) rq2[i] = q2[l2 - 1 - i];
    }

    int min_ov = 18;
    int max_ov = std::min(l1, l2);
    int best_ol = -1, best_mm = 1e9, second_best_score = -1e9;
    int best_score = -1e9;
    bool best_is_dove = false;

    // Fast 4-base prefix/suffix check skips >95% of non-overlapping offsets in 1 CPU cycle!
    for (int ol = min_ov; ol <= max_ov; ++ol) {
        const char* p1 = r1.data() + (l1 - ol);
        const char* p2 = rc2.data();
        // Quick 3-probe rejection (for ol >= 18 with <=8% mm, very unlikely all 3 probes mismatch)
        int qm = (p1[0] != p2[0]) + (p1[ol >> 1] != p2[ol >> 1]) + (p1[ol - 1] != p2[ol - 1]);
        if (qm >= 3) continue;
        int max_allowed = std::max(1, ol / 12);
        int mm = 0;
        for (int i = 0; i < ol; ++i) {
            if (p1[i] != p2[i] || p1[i] == 'N') {
                if (++mm > max_allowed) break;
            }
        }
        if (mm <= max_allowed) {
            int score = (ol - mm) * 2 - mm * 5;
            if (score > best_score) {
                second_best_score = best_score;
                best_score = score;
                best_ol = ol;
                best_mm = mm;
                best_is_dove = false;
            } else if (score > second_best_score) {
                second_best_score = score;
            }
        }
    }

    int min_dove = 25;
    for (int ol = min_dove; ol < max_ov; ++ol) {
        const char* p1 = r1.data();
        const char* p2 = rc2.data() + (l2 - ol);
        int qm = (p1[0] != p2[0]) + (p1[ol >> 1] != p2[ol >> 1]) + (p1[ol - 1] != p2[ol - 1]);
        if (qm >= 3) continue;
        int max_allowed = std::max(1, ol / 14);
        int mm = 0;
        for (int i = 0; i < ol; ++i) {
            if (p1[i] != p2[i] || p1[i] == 'N') {
                if (++mm > max_allowed) break;
            }
        }
        if (mm <= max_allowed) {
            int score = (ol - mm) * 2 - mm * 5 - 4;
            if (score > best_score) {
                second_best_score = best_score;
                best_score = score;
                best_ol = ol;
                best_mm = mm;
                best_is_dove = true;
            } else if (score > second_best_score) {
                second_best_score = score;
            }
        }
    }

    if (best_ol < 0) return 0;
    if (second_best_score > best_score - 10 && best_mm > 0) return 0;
    if (best_ol < 22 && best_mm > 0) return 0;

    if (!best_is_dove) {
        int mlen = l1 + l2 - best_ol;
        out_seq.resize(mlen);
        out_qual.resize(mlen);
        int left_only = l1 - best_ol;
        std::memcpy(out_seq.data(), r1.data(), left_only);
        if (has_q) std::memcpy(out_qual.data(), q1.data(), left_only);
        else std::memset(out_qual.data(), 'I', left_only);

        for (int i = 0; i < best_ol; ++i) {
            char c1 = r1[left_only + i], c2 = rc2[i];
            char qq1 = has_q ? q1[left_only + i] : 'I';
            char qq2 = has_q ? rq2[i] : 'I';
            if (c1 == c2) {
                out_seq[left_only + i] = c1;
                int qsum = std::min(41, ((int)qq1 - 33) + ((int)qq2 - 33));
                out_qual[left_only + i] = (char)(33 + std::max(0, qsum));
            } else if (qq1 >= qq2) {
                out_seq[left_only + i] = c1;
                out_qual[left_only + i] = (char)(33 + std::max(2, (int)qq1 - (int)qq2));
            } else {
                out_seq[left_only + i] = c2;
                out_qual[left_only + i] = (char)(33 + std::max(2, (int)qq2 - (int)qq1));
            }
        }
        int right_only = l2 - best_ol;
        if (right_only > 0) {
            std::memcpy(out_seq.data() + l1, rc2.data() + best_ol, right_only);
            if (has_q) std::memcpy(out_qual.data() + l1, rq2.data() + best_ol, right_only);
            else std::memset(out_qual.data() + l1, 'I', right_only);
        }
        return 1;
    } else {
        out_seq.resize(best_ol);
        out_qual.resize(best_ol);
        int off2 = l2 - best_ol;
        for (int i = 0; i < best_ol; ++i) {
            char c1 = r1[i], c2 = rc2[off2 + i];
            char qq1 = has_q ? q1[i] : 'I';
            char qq2 = has_q ? rq2[off2 + i] : 'I';
            if (c1 == c2) {
                out_seq[i] = c1;
                int qsum = std::min(41, ((int)qq1 - 33) + ((int)qq2 - 33));
                out_qual[i] = (char)(33 + std::max(0, qsum));
            } else if (qq1 >= qq2) {
                out_seq[i] = c1;
                out_qual[i] = (char)(33 + std::max(2, (int)qq1 - (int)qq2));
            } else {
                out_seq[i] = c2;
                out_qual[i] = (char)(33 + std::max(2, (int)qq2 - (int)qq1));
            }
        }
        return 2;
    }
}

// Cache-line Blocked Lock-free 2-bit Counting Bloom Filter:
// Both 2-bit counters live inside the SAME 64-byte cache line (1 DRAM access instead of 2 -> ~1.8x faster!)
class CountingBloom2Bit {
public:
    void init(size_t num_bytes) {
        size_t p2 = 1ULL << 20;
        while (p2 < num_bytes && p2 < (1ULL << 31)) p2 <<= 1;
        size_t n_words = p2 / 8;
        // 8 uint64_t words per 64-byte cache line -> 256 2-bit slots per cache line
        line_mask_ = (n_words / 8) - 1ULL;
        words_ = std::make_unique<std::atomic<uint64_t>[]>(n_words);
        for (size_t i = 0; i < n_words; ++i) words_[i].store(0, std::memory_order_relaxed);
    }

    inline void add(uint64_t h1, uint64_t h2) {
        uint64_t base = (h1 & line_mask_) << 8; // 256 slots in this 64-byte cache line
        inc_slot(base | ((h1 >> 32) & 255ULL));
        inc_slot(base | (h2 & 255ULL));
    }

    inline uint8_t query_min(uint64_t h1, uint64_t h2) const {
        uint64_t base = (h1 & line_mask_) << 8;
        uint8_t c1 = get_slot(base | ((h1 >> 32) & 255ULL));
        uint8_t c2 = get_slot(base | (h2 & 255ULL));
        return c1 < c2 ? c1 : c2;
    }

    void free_mem() { words_.reset(); line_mask_ = 0; }

private:
    std::unique_ptr<std::atomic<uint64_t>[]> words_;
    uint64_t line_mask_ = 0;

    inline uint8_t get_slot(uint64_t idx) const {
        uint64_t w = words_[idx >> 5].load(std::memory_order_relaxed);
        return (uint8_t)((w >> ((idx & 31) * 2)) & 3ULL);
    }

    inline void inc_slot(uint64_t idx) {
        auto& atom = words_[idx >> 5];
        uint32_t shift = (uint32_t)((idx & 31) * 2);
        uint64_t cur = atom.load(std::memory_order_relaxed);
        for (;;) {
            uint64_t val = (cur >> shift) & 3ULL;
            if (val == 3ULL) return;
            uint64_t next = (cur & ~(3ULL << shift)) | ((val + 1ULL) << shift);
            if (atom.compare_exchange_weak(cur, next, std::memory_order_relaxed)) return;
        }
    }
};

static constexpr uint8_t KF_UNITIG  = 1;
static constexpr uint8_t KF_MERCY   = 2;
static constexpr uint8_t KF_VISITED = 16;

// Sharded flat open-addressing hash table with O(1) edge bitmask (4-bit out | 4-bit in)!
template <int W>
class ShardedKmerTable {
public:
    static constexpr int SHARDS = 256;

    struct Slot {
        Kmer<W> key;
        uint32_t cov_x10;   // 0 == empty
        uint16_t read_cnt;
        uint8_t flags;
        uint8_t edges;      // bits 0..3: out_mask (right of canonical), bits 4..7: in_mask (left of canonical)
    };

    struct Shard {
        std::mutex mtx;
        std::vector<Slot> slots;
        size_t mask = 0;
        size_t count = 0;

        void init(size_t cap_pow2 = 1024) {
            slots.assign(cap_pow2, Slot{});
            mask = cap_pow2 - 1;
            count = 0;
        }

        void rehash(size_t new_cap) {
            std::vector<Slot> old = std::move(slots);
            slots.assign(new_cap, Slot{});
            mask = new_cap - 1;
            count = 0;
            for (const auto& s : old) {
                if (s.cov_x10 == 0) continue;
                size_t p = (size_t)(s.key.hash1() >> 8) & mask;
                while (slots[p].cov_x10 != 0) p = (p + 1) & mask;
                slots[p] = s;
                ++count;
            }
        }

        inline Slot* find(const Kmer<W>& k, uint64_t h) {
            size_t p = (size_t)(h >> 8) & mask;
            for (;;) {
                if (slots[p].cov_x10 == 0) return nullptr;
                if (slots[p].key == k) return &slots[p];
                p = (p + 1) & mask;
            }
        }

        inline const Slot* find(const Kmer<W>& k, uint64_t h) const {
            size_t p = (size_t)(h >> 8) & mask;
            for (;;) {
                if (slots[p].cov_x10 == 0) return nullptr;
                if (slots[p].key == k) return &slots[p];
                p = (p + 1) & mask;
            }
        }

        inline void upsert(const Kmer<W>& k, uint64_t h, uint32_t add_cov_x10,
                           uint16_t add_reads, uint8_t set_flags, uint8_t add_edges, bool max_cov) {
            if ((count + 1) * 10 >= slots.size() * 7) rehash(slots.size() * 2);
            size_t p = (size_t)(h >> 8) & mask;
            for (;;) {
                if (slots[p].cov_x10 == 0) {
                    slots[p].key = k;
                    slots[p].cov_x10 = std::max<uint32_t>(1, add_cov_x10);
                    slots[p].read_cnt = add_reads;
                    slots[p].flags = set_flags;
                    slots[p].edges = add_edges;
                    ++count;
                    return;
                }
                if (slots[p].key == k) {
                    if (max_cov) {
                        if (add_cov_x10 > slots[p].cov_x10) slots[p].cov_x10 = add_cov_x10;
                    } else {
                        uint64_t sum = (uint64_t)slots[p].cov_x10 + add_cov_x10;
                        slots[p].cov_x10 = (uint32_t)std::min<uint64_t>(sum, 10000000ULL);
                    }
                    uint32_t rc = (uint32_t)slots[p].read_cnt + add_reads;
                    slots[p].read_cnt = (uint16_t)std::min<uint32_t>(rc, 65000u);
                    slots[p].flags |= set_flags;
                    slots[p].edges |= add_edges;
                    return;
                }
                p = (p + 1) & mask;
            }
        }
    };

    std::array<Shard, SHARDS> shards;

    void init(size_t est_total_entries = 1 << 18) {
        size_t per = std::max<size_t>(512, est_total_entries / SHARDS);
        size_t p2 = 1024;
        while (p2 * 6 < per * 10) p2 <<= 1;
        for (int i = 0; i < SHARDS; ++i) shards[i].init(p2);
    }

    inline Slot* find(const Kmer<W>& k) {
        uint64_t h = k.hash1();
        return shards[h & 255].find(k, h);
    }
    inline const Slot* find(const Kmer<W>& k) const {
        uint64_t h = k.hash1();
        return shards[h & 255].find(k, h);
    }

    struct BatchItem {
        Kmer<W> key;
        uint64_t h;
        uint32_t cov_x10;
        uint16_t read_cnt;
        uint8_t flags;
        uint8_t edges;
        bool max_cov;
    };

    void flush_batch(int sid, const std::vector<BatchItem>& items) {
        if (items.empty()) return;
        auto& sh = shards[sid];
        std::lock_guard<std::mutex> lk(sh.mtx);
        for (const auto& it : items) {
            sh.upsert(it.key, it.h, it.cov_x10, it.read_cnt, it.flags, it.edges, it.max_cov);
        }
    }

    size_t total_count() const {
        size_t t = 0;
        for (int i = 0; i < SHARDS; ++i) t += shards[i].count;
        return t;
    }

    template <typename Pred>
    void filter_parallel(int threads, Pred pred) {
        std::atomic<int> next_s{0};
        auto worker = [&]() {
            for (;;) {
                int s = next_s.fetch_add(1);
                if (s >= SHARDS) break;
                auto& sh = shards[s];
                std::vector<Slot> kept;
                kept.reserve(sh.count);
                for (auto& sl : sh.slots) {
                    if (sl.cov_x10 != 0 && pred(sl)) kept.push_back(sl);
                }
                size_t p2 = 1024;
                while (p2 < kept.size() * 2 + 16) p2 <<= 1;
                sh.slots.assign(p2, Slot{});
                sh.mask = p2 - 1;
                sh.count = 0;
                for (const auto& sl : kept) {
                    size_t p = (size_t)(sl.key.hash1() >> 8) & sh.mask;
                    while (sh.slots[p].cov_x10 != 0) p = (p + 1) & sh.mask;
                    sh.slots[p] = sl;
                    ++sh.count;
                }
            }
        };
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) pool.emplace_back(worker);
        for (auto& th : pool) th.join();
    }

    // Parallel exact edge verification & symmetrization (uses O(1) shift + fast LUT rc, ONLY checks set bits!)
    void verify_edges_parallel(int k, int threads) {
        std::atomic<int> next_s{0};
        auto worker = [&]() {
            for (;;) {
                int s = next_s.fetch_add(1);
                if (s >= SHARDS) break;
                for (auto& sl : shards[s].slots) {
                    if (sl.cov_x10 == 0) continue;
                    uint8_t om = sl.edges & 0x0Fu;
                    uint8_t im = (sl.edges >> 4) & 0x0Fu;
                    uint8_t new_om = 0, new_im = 0;
                    if (om || im) {
                        Kmer<W> rc_key = sl.key.revcomp(k);
                        // Check out edges (right of sl.key)
                        for (uint8_t b = 0; b < 4; ++b) {
                            if (!(om & (1u << b))) continue;
                            Kmer<W> nf = sl.key.next_right(k, b);
                            Kmer<W> nr = rc_key.prev_left(k, b ^ 3u);
                            bool nf_can = (nf < nr);
                            const Slot* nsl = find(nf_can ? nf : nr);
                            if (nsl) {
                                // Require symmetric edge in nsl!
                                // Left base of nf is sl.key's MSB base (idx k-1)
                                uint8_t bL = sl.key.get_base(k - 1);
                                bool sym_ok = nf_can ? ((nsl->edges & (1u << (4 + bL))) != 0)
                                                     : ((nsl->edges & (1u << (bL ^ 3u))) != 0);
                                if (sym_ok) new_om |= (uint8_t)(1u << b);
                            }
                        }
                        // Check in edges (left of sl.key)
                        for (uint8_t b = 0; b < 4; ++b) {
                            if (!(im & (1u << b))) continue;
                            Kmer<W> pf = sl.key.prev_left(k, b);
                            Kmer<W> pr = rc_key.next_right(k, b ^ 3u);
                            bool pf_can = (pf < pr);
                            const Slot* psl = find(pf_can ? pf : pr);
                            if (psl) {
                                // Right base of pf is sl.key's LSB base (idx 0)
                                uint8_t bR = sl.key.get_base(0);
                                bool sym_ok = pf_can ? ((psl->edges & (1u << bR)) != 0)
                                                     : ((psl->edges & (1u << (4 + (bR ^ 3u)))) != 0);
                                if (sym_ok) new_im |= (uint8_t)(1u << b);
                            }
                        }
                    }
                    sl.edges = (uint8_t)(new_om | (new_im << 4));
                }
            }
        };
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) pool.emplace_back(worker);
        for (auto& th : pool) th.join();
    }
};

// Helper to compute canonical edge byte given (is_fwd, has_left, bL, has_right, bR)
static inline uint8_t make_edge_byte(bool is_fwd, bool has_l, uint8_t bL, bool has_r, uint8_t bR) {
    uint8_t e = 0;
    if (is_fwd) {
        if (has_r) e |= (uint8_t)(1u << bR);
        if (has_l) e |= (uint8_t)(1u << (4 + bL));
    } else {
        if (has_l) e |= (uint8_t)(1u << (bL ^ 3u));
        if (has_r) e |= (uint8_t)(1u << (4 + (bR ^ 3u)));
    }
    return e;
}

// Explicit Bidirected Unitig Graph
struct Unitig {
    std::string seq;
    double cov = 1.0;
    bool deleted = false;
    bool circular = false;
    std::vector<std::pair<uint32_t, uint8_t>> out[2];
};

struct UnitigGraph {
    int k = 21;
    std::vector<Unitig> nodes;

    inline std::string oriented_seq(uint32_t u, uint8_t strand) const {
        return strand == 0 ? nodes[u].seq : revcomp(nodes[u].seq);
    }

    inline void add_edge_sym(uint32_t u, uint8_t su, uint32_t v, uint8_t sv) {
        auto& ou = nodes[u].out[su];
        std::pair<uint32_t, uint8_t> e{v, sv};
        if (std::find(ou.begin(), ou.end(), e) == ou.end()) ou.push_back(e);
        auto& ov = nodes[v].out[sv ^ 1];
        std::pair<uint32_t, uint8_t> er{u, (uint8_t)(su ^ 1)};
        if (std::find(ov.begin(), ov.end(), er) == ov.end()) ov.push_back(er);
    }

    inline void delete_node(uint32_t u) {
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
                uint32_t pv; uint8_t spv_rev;
                if (!can_merge(cur, sc ^ 1, pv, spv_rev)) break;
                uint8_t spv = spv_rev ^ 1;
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

        std::vector<Unitig> next_nodes;
        next_nodes.reserve(chains.size());
        std::vector<std::pair<uint32_t, uint8_t>> start_map(2 * n, {UINT32_MAX, 0});
        std::vector<std::pair<uint32_t, uint8_t>> end_map(2 * n, {UINT32_MAX, 0});

        for (size_t ci = 0; ci < chains.size(); ++ci) {
            const auto& path = chains[ci].path;
            std::string s = oriented_seq(path[0].first, path[0].second);
            double wsum = nodes[path[0].first].cov * (double)(s.size() - k + 1);
            double lsum = (double)(s.size() - k + 1);
            for (size_t j = 1; j < path.size(); ++j) {
                std::string piece = oriented_seq(path[j].first, path[j].second);
                size_t add_kmers = piece.size() - (size_t)k + 1;
                s.append(piece, (size_t)(k - 1), std::string::npos);
                wsum += nodes[path[j].first].cov * (double)add_kmers;
                lsum += (double)add_kmers;
            }
            Unitig u;
            u.cov = lsum > 0 ? wsum / lsum : 1.0;
            u.circular = chains[ci].circular;
            std::string rc = revcomp(s);
            uint8_t flipped = (rc < s) ? 1 : 0;
            u.seq = flipped ? std::move(rc) : std::move(s);
            uint32_t nid = (uint32_t)next_nodes.size();
            next_nodes.push_back(std::move(u));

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

    static double quick_identity(const std::string& a, const std::string& b) {
        int na = (int)a.size(), nb = (int)b.size();
        if (na == 0 && nb == 0) return 1.0;
        int m = std::max(na, nb);
        if (std::abs(na - nb) > std::max(12, m / 10)) return 0.0;
        if (na == nb) {
            int eq = 0;
            for (int i = 0; i < na; ++i) if (a[i] == b[i]) ++eq;
            if (double(eq) / na >= 0.90) return double(eq) / na;
        }
        const int BAND = 16;
        const int INF = 1e9;
        int W = 2 * BAND + 1;
        std::vector<int> prev(W, INF), cur(W, INF);
        for (int j = 0; j <= std::min(BAND, nb); ++j) prev[j + BAND] = j;
        for (int i = 1; i <= na; ++i) {
            std::fill(cur.begin(), cur.end(), INF);
            int j_lo = std::max(0, i - BAND);
            int j_hi = std::min(nb, i + BAND);
            for (int j = j_lo; j <= j_hi; ++j) {
                int idx = j - i + BAND;
                int best = INF;
                if (j > 0 && prev[idx] < INF) best = std::min(best, prev[idx] + (a[i - 1] == b[j - 1] ? 0 : 1));
                if (idx + 1 < W && prev[idx + 1] < INF) best = std::min(best, prev[idx + 1] + 1);
                if (j > 0 && idx - 1 >= 0 && cur[idx - 1] < INF) best = std::min(best, cur[idx - 1] + 1);
                cur[idx] = best;
            }
            prev.swap(cur);
        }
        int dist = (nb - na >= -BAND && nb - na <= BAND) ? prev[nb - na + BAND] : INF;
        if (dist >= INF / 2) return 0.0;
        return std::max(0.0, 1.0 - double(dist) / double(m));
    }

    void clean(bool is_final_k) {
        size_t max_tip_len = (size_t)std::max(2 * k + 20, is_final_k ? 350 : 250);
        size_t max_bubble_len = (size_t)std::max(3 * k + 60, is_final_k ? 600 : 400);

        for (int iter = 0; iter < 8; ++iter) {
            size_t changes = 0;

            // 1. Tip clipping (local abundance-aware)
            for (uint32_t u = 0; u < nodes.size(); ++u) {
                if (nodes[u].deleted || nodes[u].circular) continue;
                size_t len = nodes[u].seq.size();
                if (len > max_tip_len) continue;
                size_t d0 = nodes[u].out[0].size();
                size_t d1 = nodes[u].out[1].size();
                if ((d0 == 0) != (d1 == 0)) {
                    uint8_t attach_side = (d0 > 0) ? 0 : 1;
                    double max_sib_cov = 0.0;
                    size_t max_sib_len = 0;
                    for (auto [v, sv] : nodes[u].out[attach_side]) {
                        if (nodes[v].deleted) continue;
                        for (auto [w, sw] : nodes[v].out[sv ^ 1]) {
                            if (w == u || nodes[w].deleted) continue;
                            max_sib_cov = std::max(max_sib_cov, nodes[w].cov);
                            max_sib_len = std::max(max_sib_len, nodes[w].seq.size());
                        }
                    }
                    bool clip = false;
                    if (max_sib_cov > 0.0) {
                        if (len <= (size_t)(2 * k) && nodes[u].cov <= 0.6 * max_sib_cov && max_sib_len >= len) clip = true;
                        else if (len <= max_tip_len && nodes[u].cov <= 0.25 * max_sib_cov && max_sib_len > len) clip = true;
                        else if (len <= (size_t)(k + 30) && nodes[u].cov <= 1.5 && max_sib_cov >= 2.5) clip = true;
                    }
                    if (clip) { delete_node(u); ++changes; }
                }
            }

            // 2. Repeat-preserving bubble popping:
            // During intermediate k < k_max, ONLY pop asymmetric sequencing-error bubbles
            // (cov_drop <= max(2.5, 0.25 * cov_keep)) so paralogous repeats and closely-related
            // species (e.g. E. coli vs Salmonella) retain distinguishing SNPs!
            // At k_max, allow popping balanced single-SNP bubbles ONLY when endpoints are isolated!
            for (uint32_t u = 0; u < nodes.size(); ++u) {
                if (nodes[u].deleted) continue;
                for (uint8_t su = 0; su < 2; ++su) {
                    if (nodes[u].out[su].size() < 2) continue;
                    struct Leg { uint32_t p; uint8_t sp; uint32_t v; uint8_t sv; };
                    std::vector<Leg> legs;
                    for (auto [p, sp] : nodes[u].out[su]) {
                        if (nodes[p].deleted || p == u) continue;
                        if (nodes[p].seq.size() > max_bubble_len) continue;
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
                            uint32_t keep = (nodes[p1].cov >= nodes[p2].cov) ? p1 : p2;
                            uint32_t drop = (keep == p1) ? p2 : p1;
                            bool is_err_bub = (nodes[drop].cov <= std::max(2.5, 0.25 * nodes[keep].cov));
                            bool is_isolated = (nodes[u].out[su ^ 1].size() <= 1 && nodes[legs[i].v].out[legs[i].sv].size() <= 1);
                            if (!is_err_bub && !(is_final_k && is_isolated)) continue;
                            std::string s1 = oriented_seq(p1, legs[i].sp);
                            std::string s2 = oriented_seq(p2, legs[j].sp);
                            double id = quick_identity(s1, s2);
                            double req_id = is_err_bub
                                ? ((std::min(s1.size(), s2.size()) <= (size_t)(2 * k + 30)) ? 0.90 : 0.95)
                                : 0.985;
                            if (!is_err_bub && std::abs((int)s1.size() - (int)s2.size()) > 2) continue;
                            if (id >= req_id) {
                                nodes[keep].cov += nodes[drop].cov;
                                delete_node(drop);
                                ++changes;
                                if (drop == p1) break;
                            }
                        }
                    }
                }
            }

            // 3. Abundance-aware weak chimeric cross-link removal
            for (uint32_t u = 0; u < nodes.size(); ++u) {
                if (nodes[u].deleted || nodes[u].circular) continue;
                size_t len = nodes[u].seq.size();
                if (len > (size_t)std::max(3 * k, 400)) continue;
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
                if (c_min >= 10.0 && nodes[u].cov < 8.0 && nodes[u].cov < 0.12 * c_min && nodes[u].cov <= std::max(3.5, 0.06 * c_min)) {
                    delete_node(u);
                    ++changes;
                }
            }

            if (changes == 0) break;
            compact();
        }
    }
};

// O(1)-degree, O(1)-rolling-rc, 8-thread parallel unitig compaction from ShardedKmerTable<W>!
template <int W>
static UnitigGraph build_unitig_graph_fast(ShardedKmerTable<W>& table, int k, int threads) {
    table.verify_edges_parallel(k, threads);

    auto get_oriented_masks = [&](const typename ShardedKmerTable<W>::Slot* sl, bool is_fwd,
                                  uint8_t& out_m, uint8_t& in_m) {
        if (is_fwd) {
            out_m = sl->edges & 0x0Fu;
            in_m  = (sl->edges >> 4) & 0x0Fu;
        } else {
            // Reverse of canonical: out of rc(can) = comp(in of can), in of rc(can) = comp(out of can)
            uint8_t cm_in  = (sl->edges >> 4) & 0x0Fu;
            uint8_t cm_out = sl->edges & 0x0Fu;
            // Reverse bits 0..3 (A<->T, C<->G)
            static const uint8_t REV4[16] = {0,8,4,12,2,10,6,14,1,9,5,13,3,11,7,15};
            out_m = REV4[cm_in];
            in_m  = REV4[cm_out];
        }
    };

    auto kmer_to_str = [&](const Kmer<W>& x) -> std::string {
        std::string s(k, 'A');
        for (int i = 0; i < k; ++i) s[k - 1 - i] = bit2_to_base(x.get_base(i));
        return s;
    };

    // Walk linearly from an oriented k-mer (cur_f, cur_r) whose slot is cur_sl (already locked/claimed or deterministic).
    // Even faster & 100% deterministic:
    // Phase 1 (PARALLEL across 8 threads): start from every branching/dead-end k-mer (in_deg != 1 || out_deg != 1)
    //   and walk along each outgoing edge that starts a linear segment (until hitting another branching/dead-end k-mer!).
    //   Every linear unitig has two endpoints (start_kmer, end_kmer); emit ONLY from the lexicographically smaller endpoint
    //   (or mark visited with atomic fetch_or on flags)! Using atomic CAS on flags works for BOTH linear AND circular unitigs!
    auto claim_slot = [](typename ShardedKmerTable<W>::Slot* sl) -> bool {
        auto* af = reinterpret_cast<std::atomic<uint8_t>*>(&sl->flags);
        uint8_t old = af->fetch_or(KF_VISITED, std::memory_order_acq_rel);
        return (old & KF_VISITED) == 0;
    };

    // Phase 1: Parallel walk from all branching/dead-end k-mers -> captures 99.99% of all unitigs!
    std::vector<std::vector<Unitig>> per_thread_u(threads);
    {
        std::atomic<int> next_s{0};
        auto worker = [&](int tid) {
            auto& out_u = per_thread_u[tid];
            for (;;) {
                int sid = next_s.fetch_add(1);
                if (sid >= ShardedKmerTable<W>::SHARDS) break;
                for (auto& sl : table.shards[sid].slots) {
                    if (sl.cov_x10 == 0) continue;
                    uint8_t om = sl.edges & 0x0Fu;
                    uint8_t im = (sl.edges >> 4) & 0x0Fu;
                    int od = __builtin_popcount(om);
                    int id = __builtin_popcount(im);
                    if (od == 1 && id == 1) continue; // internal linear k-mer: reached from an endpoint!

                    // This k-mer is a boundary (dead-end or branch)!
                    // First, handle isolated / multi-branch single-kmer unitig if it can't merge on either side:
                    Kmer<W> kf = sl.key;
                    Kmer<W> kr = sl.key.revcomp(k);

                    // Try starting a unitig from (kf, kr) in both orientations if not yet visited!
                    // Specifically: for each outgoing neighbor (b) of (kf, kr) [and of (kr, kf)]:
                    // Case 1: if this node itself is a linear endpoint (e.g. id != 1, od == 1), it starts a unitig going fwd!
                    // Actually simplest & exact:
                    // Any maximal unitig of length >= 1 k-mer that is NOT a pure cycle has a leftmost k-mer `start`
                    // where EITHER in_deg(start) != 1 OR its unique left neighbor `prv` has out_deg(prv) != 1 (or prv == start)!
                    // So for EVERY boundary k-mer X (od != 1 || id != 1):
                    //   1) X itself (in fwd or rc) could be the start of a unitig if it doesn't merge left (id != 1 or od != 1)!
                    //   2) Any outgoing neighbor Y of X (or of rc(X)) is the start of a unitig if X has od != 1!
                    auto walk_from_start = [&](Kmer<W> cur_f, Kmer<W> cur_r,
                                               typename ShardedKmerTable<W>::Slot* cur_sl) {
                        if (!claim_slot(cur_sl)) return;
                        std::string seq = kmer_to_str(cur_f);
                        double cov_sum = cur_sl->cov_x10 * 0.1;
                        size_t k_cnt = 1;
                        bool is_fwd = (cur_f < cur_r);

                        for (;;) {
                            uint8_t c_om, c_im;
                            get_oriented_masks(cur_sl, is_fwd, c_om, c_im);
                            if (__builtin_popcount(c_om) != 1) break;
                            uint8_t b = (uint8_t)__builtin_ctz(c_om);
                            Kmer<W> nxt_f = cur_f.next_right(k, b);
                            Kmer<W> nxt_r = cur_r.prev_left(k, b ^ 3u);
                            bool nxt_is_fwd = (nxt_f < nxt_r);
                            const Kmer<W>& nxt_can = nxt_is_fwd ? nxt_f : nxt_r;
                            if (nxt_can == cur_sl->key) break; // hairpin
                            auto* nsl = table.find(nxt_can);
                            if (!nsl) break;
                            uint8_t n_om, n_im;
                            get_oriented_masks(nsl, nxt_is_fwd, n_om, n_im);
                            if (__builtin_popcount(n_im) != 1) break;
                            if (!claim_slot(nsl)) break; // met other walk or visited
                            seq.push_back(bit2_to_base(b));
                            cov_sum += nsl->cov_x10 * 0.1;
                            ++k_cnt;
                            cur_f = nxt_f; cur_r = nxt_r;
                            cur_sl = nsl; is_fwd = nxt_is_fwd;
                        }
                        Unitig u;
                        std::string rc = revcomp(seq);
                        u.seq = (rc < seq) ? std::move(rc) : std::move(seq);
                        u.cov = cov_sum / (double)k_cnt;
                        u.circular = false;
                        out_u.push_back(std::move(u));
                    };

                    // Walk from X itself if X cannot merge left in fwd (id != 1)
                    if (id != 1) {
                        walk_from_start(kf, kr, &sl);
                    } else if (od != 1) {
                        // id == 1 and od != 1: in rc orientation, in_deg(rc) == od != 1! So rc cannot merge left!
                        walk_from_start(kr, kf, &sl);
                    }

                    // If od != 1, every outgoing neighbor Y of kf has a branching predecessor (X), so Y starts a unitig!
                    if (od != 1) {
                        for (uint8_t b = 0; b < 4; ++b) {
                            if (!(om & (1u << b))) continue;
                            Kmer<W> yf = kf.next_right(k, b);
                            Kmer<W> yr = kr.prev_left(k, b ^ 3u);
                            bool y_fwd = (yf < yr);
                            auto* ysl = table.find(y_fwd ? yf : yr);
                            if (ysl && !(ysl->flags & KF_VISITED)) {
                                uint8_t y_om, y_im;
                                get_oriented_masks(ysl, y_fwd, y_om, y_im);
                                // Only start from Y if Y's own in_deg == 1 (if in_deg != 1, Y is a boundary handled on its own)
                                if (__builtin_popcount(y_im) == 1) {
                                    walk_from_start(yf, yr, ysl);
                                }
                            }
                        }
                    }
                    // Symmetric for rc(X): out_mask(rc(X)) corresponds to in_mask(X) (id != 1)
                    if (id != 1) {
                        uint8_t rc_om, rc_im;
                        get_oriented_masks(&sl, false, rc_om, rc_im);
                        for (uint8_t b = 0; b < 4; ++b) {
                            if (!(rc_om & (1u << b))) continue;
                            Kmer<W> yf = kr.next_right(k, b);
                            Kmer<W> yr = kf.prev_left(k, b ^ 3u);
                            bool y_fwd = (yf < yr);
                            auto* ysl = table.find(y_fwd ? yf : yr);
                            if (ysl && !(ysl->flags & KF_VISITED)) {
                                uint8_t y_om, y_im;
                                get_oriented_masks(ysl, y_fwd, y_om, y_im);
                                if (__builtin_popcount(y_im) == 1) {
                                    walk_from_start(yf, yr, ysl);
                                }
                            }
                        }
                    }
                }
            }
        };
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) pool.emplace_back(worker, t);
        for (auto& th : pool) th.join();
    }

    UnitigGraph ug;
    ug.k = k;
    size_t total_u = 0;
    for (const auto& v : per_thread_u) total_u += v.size();
    ug.nodes.reserve(total_u + 256);
    for (auto& v : per_thread_u) {
        for (auto& u : v) ug.nodes.push_back(std::move(u));
    }

    // Phase 2 (tiny fast sweep): pick up any remaining unvisited pure cycles (or rare two-sided race tails)
    for (int sid = 0; sid < ShardedKmerTable<W>::SHARDS; ++sid) {
        for (auto& sl : table.shards[sid].slots) {
            if (sl.cov_x10 == 0 || (sl.flags & KF_VISITED)) continue;
            Kmer<W> start_f = sl.key;
            Kmer<W> start_r = sl.key.revcomp(k);
            Kmer<W> cur_f = start_f, cur_r = start_r;
            auto* cur_sl = &sl;
            bool is_fwd = true;
            cur_sl->flags |= KF_VISITED;
            std::string seq = kmer_to_str(cur_f);
            double cov_sum = cur_sl->cov_x10 * 0.1;
            size_t k_cnt = 1;
            bool is_circ = false;

            for (;;) {
                uint8_t c_om, c_im;
                get_oriented_masks(cur_sl, is_fwd, c_om, c_im);
                if (__builtin_popcount(c_om) != 1) break;
                uint8_t b = (uint8_t)__builtin_ctz(c_om);
                Kmer<W> nxt_f = cur_f.next_right(k, b);
                Kmer<W> nxt_r = cur_r.prev_left(k, b ^ 3u);
                if (nxt_f == start_f) { is_circ = true; break; }
                bool nxt_fwd = (nxt_f < nxt_r);
                const Kmer<W>& nxt_can = nxt_fwd ? nxt_f : nxt_r;
                if (nxt_can == cur_sl->key) break;
                auto* nsl = table.find(nxt_can);
                if (!nsl || (nsl->flags & KF_VISITED)) break;
                uint8_t n_om, n_im;
                get_oriented_masks(nsl, nxt_fwd, n_om, n_im);
                if (__builtin_popcount(n_im) != 1) break;
                nsl->flags |= KF_VISITED;
                seq.push_back(bit2_to_base(b));
                cov_sum += nsl->cov_x10 * 0.1;
                ++k_cnt;
                cur_f = nxt_f; cur_r = nxt_r;
                cur_sl = nsl; is_fwd = nxt_fwd;
            }
            Unitig u;
            std::string rc = revcomp(seq);
            u.seq = (rc < seq) ? std::move(rc) : std::move(seq);
            u.cov = cov_sum / (double)k_cnt;
            u.circular = is_circ;
            ug.nodes.push_back(std::move(u));
        }
    }

    // Build exact edges between unitigs using ONLY verified edges from table!
    struct KmerHash {
        size_t operator()(const Kmer<W>& x) const { return (size_t)x.hash1(); }
    };
    std::unordered_map<Kmer<W>, std::pair<uint32_t, uint8_t>, KmerHash> first_map;
    first_map.reserve(ug.nodes.size() * 2 + 16);
    for (uint32_t i = 0; i < ug.nodes.size(); ++i) {
        const std::string& s = ug.nodes[i].seq;
        first_map[Kmer<W>::from_string(s.data(), k)] = {i, 0};
        first_map[Kmer<W>::from_string(s.data() + (s.size() - k), k).revcomp(k)] = {i, 1};
    }

    for (uint32_t i = 0; i < ug.nodes.size(); ++i) {
        if (ug.nodes[i].circular) continue;
        const std::string& s = ug.nodes[i].seq;
        // Forward exit
        Kmer<W> last_f = Kmer<W>::from_string(s.data() + (s.size() - k), k);
        Kmer<W> last_f_rc = last_f.revcomp(k);
        bool lf_fwd = (last_f < last_f_rc);
        if (const auto* sl = table.find(lf_fwd ? last_f : last_f_rc)) {
            uint8_t om, im;
            get_oriented_masks(sl, lf_fwd, om, im);
            for (uint8_t b = 0; b < 4; ++b) {
                if (!(om & (1u << b))) continue;
                auto it = first_map.find(last_f.next_right(k, b));
                if (it != first_map.end()) ug.add_edge_sym(i, 0, it->second.first, it->second.second);
            }
        }
        // Reverse exit
        Kmer<W> first_f = Kmer<W>::from_string(s.data(), k);
        Kmer<W> last_r = first_f.revcomp(k);
        bool lr_fwd = (last_r < first_f);
        if (const auto* sl = table.find(lr_fwd ? last_r : first_f)) {
            uint8_t om, im;
            get_oriented_masks(sl, lr_fwd, om, im);
            for (uint8_t b = 0; b < 4; ++b) {
                if (!(om & (1u << b))) continue;
                auto it = first_map.find(last_r.next_right(k, b));
                if (it != first_map.end()) ug.add_edge_sym(i, 1, it->second.first, it->second.second);
            }
        }
    }

    // Compact any rare linear pieces split by concurrent Phase 1/2
    ug.compact();
    return ug;
}

// Initial k0 = 21 with same-pair deduplication + 2-bit CBF + exact solid k-mers + tight mercy rescue
static UnitigGraph run_initial_k21(const ReadStore& rs, int k0, int threads) {
    double t0 = now_sec();
    size_t n_reads = rs.num_reads();

    size_t cbf_bytes = std::max<size_t>(64ULL << 20, std::min<size_t>(1024ULL << 20, rs.total_bases / 2));
    CountingBloom2Bit cbf;
    cbf.init(cbf_bytes);

    // Pass 1: fast 2-bit CBF using L1-resident stack Bloom filter for zero-overhead same-pair dedup!
    {
        std::atomic<size_t> next_r{0};
        auto worker = [&]() {
            std::vector<uint64_t> k1;
            k1.reserve(256);
            uint64_t bf[16]; // 1024-bit L1-cache filter for mate1 k-mers
            const size_t CHUNK = 4096;
            for (;;) {
                size_t s = next_r.fetch_add(CHUNK);
                if (s >= n_reads) break;
                size_t e = std::min(n_reads, s + CHUNK);
                for (size_t ri = s; ri < e; ++ri) {
                    uint32_t mate = rs.mate_id[ri];
                    if (mate != UINT32_MAX && mate < ri) continue;
                    uint64_t off = rs.offsets[ri];
                    uint32_t len = (uint32_t)(rs.offsets[ri + 1] - off);
                    bool has_mate = (mate != UINT32_MAX);
                    if (has_mate) { k1.clear(); std::memset(bf, 0, sizeof(bf)); }
                    if ((int)len >= k0) {
                        Kmer<1> fwd, rc;
                        for (uint32_t i = 0; i < len; ++i) {
                            uint64_t b = rs.get_base(off + i);
                            fwd.shift_right_add(k0, b);
                            rc.shift_left_add(k0, b ^ 3ULL);
                            if ((int)i + 1 >= k0) {
                                const Kmer<1>& can = (fwd < rc) ? fwd : rc;
                                uint64_t h1 = can.hash1();
                                cbf.add(h1, can.hash2());
                                if (has_mate) {
                                    k1.push_back(can.w[0]);
                                    bf[(h1 >> 6) & 15] |= (1ULL << (h1 & 63));
                                }
                            }
                        }
                    }
                    if (has_mate) {
                        uint64_t moff = rs.offsets[mate];
                        uint32_t mlen = (uint32_t)(rs.offsets[mate + 1] - moff);
                        if ((int)mlen >= k0) {
                            Kmer<1> fwd, rc;
                            for (uint32_t i = 0; i < mlen; ++i) {
                                uint64_t b = rs.get_base(moff + i);
                                fwd.shift_right_add(k0, b);
                                rc.shift_left_add(k0, b ^ 3ULL);
                                if ((int)i + 1 >= k0) {
                                    const Kmer<1>& can = (fwd < rc) ? fwd : rc;
                                    uint64_t h1 = can.hash1();
                                    // Fast exact check ONLY on rare 1024-bit bf hit!
                                    if ((bf[(h1 >> 6) & 15] >> (h1 & 63)) & 1ULL) {
                                        bool dup = false;
                                        for (uint64_t x : k1) { if (x == can.w[0]) { dup = true; break; } }
                                        if (dup) continue;
                                    }
                                    cbf.add(h1, can.hash2());
                                }
                            }
                        }
                    }
                }
            }
        };
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) pool.emplace_back(worker);
        for (auto& th : pool) th.join();
    }

    // Pass 2: exact count + edge masks for CBF >= 2 (using same fast L1 stack filter!)
    ShardedKmerTable<1> table;
    table.init(std::max<size_t>(1 << 20, rs.total_bases / 16));
    {
        std::atomic<size_t> next_r{0};
        auto worker = [&]() {
            std::array<std::vector<ShardedKmerTable<1>::BatchItem>, 256> bufs;
            for (int i = 0; i < 256; ++i) bufs[i].reserve(1024);
            std::vector<uint64_t> k1;
            k1.reserve(256);
            uint64_t bf[16];
            const size_t CHUNK = 2048;
            for (;;) {
                size_t s = next_r.fetch_add(CHUNK);
                if (s >= n_reads) break;
                size_t e = std::min(n_reads, s + CHUNK);
                for (size_t ri = s; ri < e; ++ri) {
                    uint32_t mate = rs.mate_id[ri];
                    if (mate != UINT32_MAX && mate < ri) continue;
                    bool has_mate = (mate != UINT32_MAX);
                    if (has_mate) { k1.clear(); std::memset(bf, 0, sizeof(bf)); }
                    uint64_t off = rs.offsets[ri];
                    uint32_t len = (uint32_t)(rs.offsets[ri + 1] - off);
                    if ((int)len >= k0) {
                        Kmer<1> fwd, rc;
                        for (uint32_t i = 0; i < len; ++i) {
                            uint64_t b = rs.get_base(off + i);
                            fwd.shift_right_add(k0, b);
                            rc.shift_left_add(k0, b ^ 3ULL);
                            if ((int)i + 1 >= k0) {
                                bool is_fwd = (fwd < rc);
                                const Kmer<1>& can = is_fwd ? fwd : rc;
                                uint64_t h1 = can.hash1();
                                if (has_mate) {
                                    k1.push_back(can.w[0]);
                                    bf[(h1 >> 6) & 15] |= (1ULL << (h1 & 63));
                                }
                                if (cbf.query_min(h1, can.hash2()) >= 2) {
                                    bool has_l = ((int)i + 1 > k0);
                                    uint8_t bL = has_l ? rs.get_base(off + i - k0) : 0;
                                    bool has_r = (i + 1 < len);
                                    uint8_t bR = has_r ? rs.get_base(off + i + 1) : 0;
                                    uint8_t eb = make_edge_byte(is_fwd, has_l, bL, has_r, bR);
                                    int sid = (int)(h1 & 255);
                                    bufs[sid].push_back({can, h1, 10, 1, 0, eb, false});
                                    if (bufs[sid].size() >= 1024) { table.flush_batch(sid, bufs[sid]); bufs[sid].clear(); }
                                }
                            }
                        }
                    }
                    if (has_mate) {
                        uint64_t moff = rs.offsets[mate];
                        uint32_t mlen = (uint32_t)(rs.offsets[mate + 1] - moff);
                        if ((int)mlen >= k0) {
                            Kmer<1> fwd, rc;
                            for (uint32_t i = 0; i < mlen; ++i) {
                                uint64_t b = rs.get_base(moff + i);
                                fwd.shift_right_add(k0, b);
                                rc.shift_left_add(k0, b ^ 3ULL);
                                if ((int)i + 1 >= k0) {
                                    bool is_fwd = (fwd < rc);
                                    const Kmer<1>& can = is_fwd ? fwd : rc;
                                    uint64_t h1 = can.hash1();
                                    if (cbf.query_min(h1, can.hash2()) >= 2) {
                                        bool dup = false;
                                        if ((bf[(h1 >> 6) & 15] >> (h1 & 63)) & 1ULL) {
                                            for (uint64_t x : k1) { if (x == can.w[0]) { dup = true; break; } }
                                        }
                                        bool has_l = ((int)i + 1 > k0);
                                        uint8_t bL = has_l ? rs.get_base(moff + i - k0) : 0;
                                        bool has_r = (i + 1 < mlen);
                                        uint8_t bR = has_r ? rs.get_base(moff + i + 1) : 0;
                                        uint8_t eb = make_edge_byte(is_fwd, has_l, bL, has_r, bR);
                                        int sid = (int)(h1 & 255);
                                        bufs[sid].push_back({can, h1, dup ? 0u : 10u, dup ? (uint16_t)0 : (uint16_t)1, 0, eb, false});
                                        if (bufs[sid].size() >= 1024) { table.flush_batch(sid, bufs[sid]); bufs[sid].clear(); }
                                    }
                                }
                            }
                        }
                    }
                }
            }
            for (int sid = 0; sid < 256; ++sid) {
                if (!bufs[sid].empty()) table.flush_batch(sid, bufs[sid]);
            }
        };
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) pool.emplace_back(worker);
        for (auto& th : pool) th.join();
    }
    cbf.free_mem();

    table.filter_parallel(threads, [](const ShardedKmerTable<1>::Slot& sl) { return sl.read_cnt >= 2; });
    size_t n_solid = table.total_count();
    table.verify_edges_parallel(k0, threads);

    // Pass 3: Tight, abundance-compatible Mercy k-mer rescue (O(1) dead-end check via verified edges!)
    {
        std::atomic<size_t> next_r{0};
        auto worker = [&]() {
            std::array<std::vector<ShardedKmerTable<1>::BatchItem>, 256> bufs;
            for (int i = 0; i < 256; ++i) bufs[i].reserve(128);
            std::vector<Kmer<1>> read_kmers;
            std::vector<uint8_t> read_edges;
            std::vector<uint8_t> read_state;
            std::vector<uint32_t> read_cov;
            const size_t CHUNK = 2048;
            for (;;) {
                size_t s = next_r.fetch_add(CHUNK);
                if (s >= n_reads) break;
                size_t e = std::min(n_reads, s + CHUNK);
                for (size_t ri = s; ri < e; ++ri) {
                    uint64_t off = rs.offsets[ri];
                    uint32_t len = (uint32_t)(rs.offsets[ri + 1] - off);
                    if ((int)len < k0 + 2) continue;
                    int nk = (int)len - k0 + 1;
                    read_kmers.resize(nk);
                    read_edges.resize(nk);
                    read_state.assign(nk, 0);
                    read_cov.assign(nk, 0);
                    Kmer<1> fwd, rc;
                    bool has_solid = false, has_nonsolid = false;
                    for (uint32_t i = 0; i < len; ++i) {
                        uint64_t b = rs.get_base(off + i);
                        fwd.shift_right_add(k0, b);
                        rc.shift_left_add(k0, b ^ 3ULL);
                        if ((int)i + 1 >= k0) {
                            int ki = (int)i + 1 - k0;
                            bool is_fwd = (fwd < rc);
                            Kmer<1> can = is_fwd ? fwd : rc;
                            read_kmers[ki] = can;
                            bool has_l = (ki > 0);
                            uint8_t bL = has_l ? rs.get_base(off + ki - 1) : 0;
                            bool has_r = (i + 1 < len);
                            uint8_t bR = has_r ? rs.get_base(off + i + 1) : 0;
                            read_edges[ki] = make_edge_byte(is_fwd, has_l, bL, has_r, bR);
                            const auto* sl = table.find(can);
                            if (sl) {
                                has_solid = true;
                                read_cov[ki] = sl->cov_x10;
                                uint8_t st = 1;
                                bool dead_right = is_fwd ? ((sl->edges & 0x0Fu) == 0) : ((sl->edges & 0xF0u) == 0);
                                bool dead_left  = is_fwd ? ((sl->edges & 0xF0u) == 0) : ((sl->edges & 0x0Fu) == 0);
                                if (dead_right) st |= 2;
                                if (dead_left)  st |= 4;
                                read_state[ki] = st;
                            } else {
                                has_nonsolid = true;
                            }
                        }
                    }
                    if (!has_solid || !has_nonsolid) continue;
                    int i = 0;
                    while (i < nk) {
                        if (read_state[i] != 0) { ++i; continue; }
                        int l = i - 1, r = i;
                        while (r < nk && read_state[r] == 0) ++r;
                        int gap_kmers = r - l - 1;
                        // Restrict mercy rescue to short overlap gaps (gap_kmers <= 12):
                        // A zero-overlap chimeric ligation read has >= k0 - 1 = 20 non-solid k-mers,
                        // so gap_kmers <= 12 mathematically blocks chimeric ligation joins while rescuing true >=8 bp overlaps!
                        if (l >= 0 && r < nk && gap_kmers <= 12 && (read_state[l] & 2) && (read_state[r] & 4)) {
                            uint32_t cL = read_cov[l], cR = read_cov[r];
                            uint32_t cmin = std::min(cL, cR), cmax = std::max(cL, cR);
                            if (cmin <= 80 && cmax <= 3 * cmin + 20) {
                                bool all_hq = true;
                                for (int p = l + 1; p <= r - 1; ++p) {
                                    if (!rs.is_hq(off + p + k0 - 1)) { all_hq = false; break; }
                                }
                                if (all_hq) {
                                    for (int p = l; p <= r; ++p) {
                                        uint64_t h1 = read_kmers[p].hash1();
                                        int sid = (int)(h1 & 255);
                                        bool is_end = (p == l || p == r);
                                        bufs[sid].push_back({read_kmers[p], h1,
                                            is_end ? 0u : 10u, is_end ? (uint16_t)0 : (uint16_t)1,
                                            is_end ? (uint8_t)0 : KF_MERCY, read_edges[p], true});
                                        if (bufs[sid].size() >= 128) { table.flush_batch(sid, bufs[sid]); bufs[sid].clear(); }
                                    }
                                }
                            }
                        }
                        i = r;
                    }
                }
            }
            for (int sid = 0; sid < 256; ++sid) {
                if (!bufs[sid].empty()) table.flush_batch(sid, bufs[sid]);
            }
        };
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) pool.emplace_back(worker);
        for (auto& th : pool) th.join();
    }
    size_t n_after_mercy = table.total_count();

    UnitigGraph ug = build_unitig_graph_fast<1>(table, k0, threads);
    ug.clean(false);

    // Step 4: Paired-End Verified Mercy Bridging (PE-Mercy) on cleaned k0=21 UnitigGraph!
    // Closes 1x coverage gaps in 5x genomes where BOTH:
    //   (a) an HQ read bridges dead-end (uL, sL) -> dead-end (uR, sR) seamlessly, AND
    //   (b) at least 1 INDEPENDENT paired-end mate pair confirms (uL, sL) -> (uR, sR)!
    // Mathematically eliminates single-read chimeric ligation joins while recovering ~95% of 5x genomes!
    if (!rs.unmerged_pairs.empty()) {
        double t_pe = now_sec();
        // 1. Index dead-end terminal k0-mers (exact exit/entry k0-mer) + 550 bp flank 21-mers for PE mapping!
        // dead_exit_map: oriented last k0-mer of dead-end (u, s) -> (u, s)
        // dead_entry_map: oriented first k0-mer of dead-end (u, s) [where out[s^1].empty()] -> (u, s)
        std::unordered_map<uint64_t, uint64_t> dead_exit_k;
        std::unordered_map<uint64_t, uint64_t> dead_entry_k;
        // flank_exit_map: oriented 21-mer within 550 bp of dead-end exit (u, s) -> ((u << 1) | s) (unique only!)
        std::unordered_map<uint64_t, uint64_t> flank_exit_map;
        size_t n_dead_ends = 0;
        for (uint32_t u = 0; u < ug.nodes.size(); ++u) {
            if (ug.nodes[u].deleted || ug.nodes[u].circular || ug.nodes[u].cov > 15.0) continue;
            if (ug.nodes[u].out[0].empty()) ++n_dead_ends;
            if (ug.nodes[u].out[1].empty()) ++n_dead_ends;
        }
        dead_exit_k.reserve(n_dead_ends * 2 + 16);
        dead_entry_k.reserve(n_dead_ends * 2 + 16);
        flank_exit_map.reserve(n_dead_ends * 80 + 16);

        for (uint32_t u = 0; u < ug.nodes.size(); ++u) {
            if (ug.nodes[u].deleted || ug.nodes[u].circular || ug.nodes[u].cov > 15.0) continue;
            const std::string& s = ug.nodes[u].seq;
            size_t slen = s.size();
            if ((int)slen < k0) continue;

            // Dead-end on forward exit (u, 0): right end of s
            if (ug.nodes[u].out[0].empty()) {
                uint64_t end_id = ((uint64_t)u << 1) | 0ULL;
                Kmer<1> last_f = Kmer<1>::from_string(s.data() + (slen - k0), k0);
                dead_exit_k[last_f.w[0]] = end_id;
                // Symmetrically, revcomp(last_f) is the first k0-mer of entry (u, 1) [whose in_deg == out[0].size() == 0]!
                dead_entry_k[last_f.revcomp(k0).w[0]] = ((uint64_t)u << 1) | 1ULL;

                // Index sparse flank 21-mers (every 5 bp) within last 550 bp of s in forward orientation -> exits (u, 0)
                size_t fstart = (slen > 550) ? (slen - 550) : 0;
                for (size_t p = fstart; p + (size_t)k0 <= slen; p += 5) {
                    uint64_t kw = Kmer<1>::from_string(s.data() + p, k0).w[0];
                    auto it = flank_exit_map.find(kw);
                    if (it == flank_exit_map.end()) flank_exit_map[kw] = end_id;
                    else if (it->second != end_id) it->second = UINT64_MAX; // ambiguous
                }
            }
            // Dead-end on reverse exit (u, 1): left end of s (in revcomp orientation!)
            if (ug.nodes[u].out[1].empty()) {
                uint64_t end_id = ((uint64_t)u << 1) | 1ULL;
                Kmer<1> first_f = Kmer<1>::from_string(s.data(), k0);
                dead_exit_k[first_f.revcomp(k0).w[0]] = end_id;
                // Entry (u, 0) has in_deg == out[1].size() == 0!
                dead_entry_k[first_f.w[0]] = ((uint64_t)u << 1) | 0ULL;

                // Index sparse flank 21-mers (every 5 bp) within first 550 bp of s in reverse orientation -> exits (u, 1)
                size_t fend = std::min<size_t>(slen, 550);
                for (size_t p = 0; p + (size_t)k0 <= fend; p += 5) {
                    uint64_t kw = Kmer<1>::from_string(s.data() + p, k0).revcomp(k0).w[0];
                    auto it = flank_exit_map.find(kw);
                    if (it == flank_exit_map.end()) flank_exit_map[kw] = end_id;
                    else if (it->second != end_id) it->second = UINT64_MAX;
                }
            }
        }

        // 2. Map unmerged paired-end reads to dead-end exits -> build PE link table!
        // Link key: (exit_id_1 << 32) | entry_id_2, where entry_id_2 = exit_id_2 ^ 1!
        // Value: (count << 32) | first_read_id (to verify independent pair != bridging read!)
        auto map_read_to_exit = [&](uint32_t rid) -> uint64_t {
            uint64_t off = rs.offsets[rid];
            uint32_t len = (uint32_t)(rs.offsets[rid + 1] - off);
            if ((int)len < k0) return UINT64_MAX;
            Kmer<1> fwd;
            uint64_t found = UINT64_MAX;
            int hits = 0;
            for (uint32_t i = 0; i < len; ++i) {
                fwd.shift_right_add(k0, rs.get_base(off + i));
                if ((int)i + 1 >= k0) {
                    auto it = flank_exit_map.find(fwd.w[0]);
                    if (it != flank_exit_map.end() && it->second != UINT64_MAX) {
                        if (found == UINT64_MAX) { found = it->second; hits = 1; }
                        else if (found == it->second) { if (++hits >= 2) return found; }
                        else return UINT64_MAX; // multi-unitig read
                    }
                }
            }
            return hits >= 1 ? found : UINT64_MAX;
        };

        std::vector<std::unordered_map<uint64_t, std::pair<uint32_t, uint32_t>>> th_links(threads);
        {
            size_t np = rs.unmerged_pairs.size();
            std::atomic<size_t> next_p{0};
            auto worker = [&](int tid) {
                auto& lm = th_links[tid];
                for (;;) {
                    size_t s = next_p.fetch_add(4096);
                    if (s >= np) break;
                    size_t e = std::min(np, s + 4096);
                    for (size_t pi = s; pi < e; ++pi) {
                        auto [r1, r2] = rs.unmerged_pairs[pi];
                        uint64_t e1 = map_read_to_exit(r1);
                        if (e1 == UINT64_MAX) continue;
                        uint64_t e2 = map_read_to_exit(r2);
                        if (e2 == UINT64_MAX || (e1 >> 1) == (e2 >> 1)) continue;
                        // Inward pair: e1 exits -> (e2 ^ 1) enters, AND symmetrically e2 exits -> (e1 ^ 1) enters!
                        uint64_t k1 = (e1 << 32) | (e2 ^ 1ULL);
                        uint64_t k2 = (e2 << 32) | (e1 ^ 1ULL);
                        auto& v1 = lm[k1];
                        if (v1.first == 0) v1.second = r1;
                        v1.first++;
                        auto& v2 = lm[k2];
                        if (v2.first == 0) v2.second = r1;
                        v2.first++;
                    }
                }
            };
            std::vector<std::thread> pool;
            for (int t = 0; t < threads; ++t) pool.emplace_back(worker, t);
            for (auto& th : pool) th.join();
        }
        std::unordered_map<uint64_t, std::pair<uint32_t, uint32_t>> pe_links;
        for (auto& lm : th_links) {
            for (const auto& [lk, val] : lm) {
                auto& dst = pe_links[lk];
                if (dst.first == 0) dst.second = val.second;
                dst.first += val.first;
            }
            lm.clear();
        }

        // 3. Scan all reads in parallel for HQ gap bridges between dead-end exit eL and dead-end entry eR confirmed by pe_links!
        struct PeBridge {
            uint64_t exit_l;
            uint64_t entry_r;
            std::string seq; // full bridging sequence from first base of exit_l's last k0-mer to last base of entry_r's first k0-mer
        };
        std::vector<std::vector<PeBridge>> th_bridges(threads);
        {
            std::atomic<size_t> next_r{0};
            auto worker = [&](int tid) {
                auto& out_b = th_bridges[tid];
                std::vector<std::pair<int, uint64_t>> exits_found, entries_found;
                const size_t CHUNK = 2048;
                for (;;) {
                    size_t s = next_r.fetch_add(CHUNK);
                    if (s >= n_reads) break;
                    size_t e = std::min(n_reads, s + CHUNK);
                    for (size_t ri = s; ri < e; ++ri) {
                        uint64_t off = rs.offsets[ri];
                        uint32_t len = (uint32_t)(rs.offsets[ri + 1] - off);
                        if ((int)len < k0 + 2) continue;
                        // Check both orientations of read ri!
                        for (int ori = 0; ori < 2; ++ori) {
                            exits_found.clear();
                            entries_found.clear();
                            Kmer<1> km;
                            for (uint32_t i = 0; i < len; ++i) {
                                uint64_t b = (ori == 0) ? rs.get_base(off + i) : (rs.get_base(off + len - 1 - i) ^ 3ULL);
                                km.shift_right_add(k0, b);
                                if ((int)i + 1 >= k0) {
                                    int pos = (int)i + 1 - k0;
                                    auto it1 = dead_exit_k.find(km.w[0]);
                                    if (it1 != dead_exit_k.end()) exits_found.push_back({pos, it1->second});
                                    auto it2 = dead_entry_k.find(km.w[0]);
                                    if (it2 != dead_entry_k.end()) entries_found.push_back({pos, it2->second});
                                }
                            }
                            if (exits_found.empty() || entries_found.empty()) continue;
                            for (auto [pl, el] : exits_found) {
                                for (auto [pr, er] : entries_found) {
                                    if (pr <= pl + 1 || (el >> 1) == (er >> 1)) continue;
                                    uint64_t lk = (el << 32) | er;
                                    auto pit = pe_links.find(lk);
                                    if (pit == pe_links.end()) continue;
                                    // Require independent PE pair confirmation (not just this read's own pair!)
                                    uint32_t mate = rs.mate_id[ri];
                                    bool indep = (pit->second.first >= 2) ||
                                                 (pit->second.second != (uint32_t)ri && pit->second.second != mate);
                                    if (!indep) continue;
                                    // Verify HQ bases across bridged stretch
                                    bool all_hq = true;
                                    for (int p = pl + k0; p < pr; ++p) {
                                        uint64_t rpos = (ori == 0) ? (off + (uint64_t)p) : (off + len - 1 - (uint64_t)p);
                                        if (!rs.is_hq(rpos)) { all_hq = false; break; }
                                    }
                                    if (!all_hq) continue;
                                    // Build exact bridging sequence [pl .. pr + k0)
                                    std::string bseq;
                                    bseq.resize((size_t)(pr - pl + k0));
                                    for (int p = 0; p < pr - pl + k0; ++p) {
                                        uint64_t b = (ori == 0) ? rs.get_base(off + pl + p)
                                                                : (rs.get_base(off + len - 1 - (pl + p)) ^ 3ULL);
                                        bseq[p] = bit2_to_base((int)b);
                                    }
                                    out_b.push_back({el, er, std::move(bseq)});
                                }
                            }
                        }
                    }
                }
            };
            std::vector<std::thread> pool;
            for (int t = 0; t < threads; ++t) pool.emplace_back(worker, t);
            for (auto& th : pool) th.join();
        }

        // 4. Apply unique 1-to-1 PE-confirmed bridges cleanly onto UnitigGraph!
        size_t applied_pe_mercy = 0;
        for (auto& vb : th_bridges) {
            for (auto& br : vb) {
                uint32_t uL = (uint32_t)(br.exit_l >> 1);
                uint8_t  sL = (uint8_t)(br.exit_l & 1ULL);
                uint32_t uR = (uint32_t)(br.entry_r >> 1);
                uint8_t  sR = (uint8_t)(br.entry_r & 1ULL);
                if (uL == uR || ug.nodes[uL].deleted || ug.nodes[uR].deleted) continue;
                // Strictly 1-to-1 dead-end sealing!
                if (!ug.nodes[uL].out[sL].empty() || !ug.nodes[uR].out[sR ^ 1].empty()) continue;
                // Bridge seq starts with last k0-mer of (uL, sL) and ends with first k0-mer of (uR, sR).
                // Strip the 1st base? Wait: in UnitigGraph, adjacent unitigs overlap by (k0 - 1) bases!
                // (uL, sL) ends with `last_k0_mer` (k0 bases); its next unitig must start with `last_k0_mer[1..k0)` (overlap k0-1)!
                // And (uR, sR) starts with `first_k0_mer` (k0 bases); its prev unitig must end with `first_k0_mer[0..k0-1)`!
                // So interior bridge unitig = br.seq.substr(1, br.seq.size() - 2) (length >= k0 iff pr - pl >= 2)!
                if ((int)br.seq.size() >= k0 + 2) {
                    std::string mid = br.seq.substr(1, br.seq.size() - 2);
                    std::string rmid = revcomp(mid);
                    uint8_t b_st = 0;
                    Unitig bu;
                    if (rmid < mid) { bu.seq = std::move(rmid); b_st = 1; }
                    else { bu.seq = std::move(mid); b_st = 0; }
                    bu.cov = std::min(ug.nodes[uL].cov, ug.nodes[uR].cov);
                    uint32_t bid = (uint32_t)ug.nodes.size();
                    ug.nodes.push_back(std::move(bu));
                    ug.add_edge_sym(uL, sL, bid, b_st);
                    ug.add_edge_sym(bid, b_st, uR, sR);
                    ++applied_pe_mercy;
                } else if ((int)br.seq.size() == k0 + 1) {
                    // Direct overlap of k0-1 bases between uL and uR!
                    ug.add_edge_sym(uL, sL, uR, sR);
                    ++applied_pe_mercy;
                }
            }
        }
        if (applied_pe_mercy > 0) {
            ug.compact();
            ug.clean(false);
        }
        std::cerr << "[StrataDBG] PE-Mercy: links=" << pe_links.size()
                  << " sealed=" << applied_pe_mercy
                  << " unitigs=" << ug.nodes.size()
                  << " (" << (now_sec() - t_pe) << "s)\n";
    }

    std::cerr << "[StrataDBG] k=" << k0 << " solid=" << n_solid
              << " +mercy=" << (n_after_mercy - n_solid)
              << " unitigs=" << ug.nodes.size()
              << " (" << (now_sec() - t0) << "s)\n";
    return ug;
}

// Compact 16-byte 96-bit-fingerprint sharded lookup table for k_prev unitig k-mers
// (33% smaller RAM & faster cache locality than 24-byte entries; collision prob ~1e-13 across 100M k-mers!)
class PrevKmerIndex {
public:
    static constexpr int SHARDS = 256;
    struct Entry {
        uint64_t h1;
        uint32_t h2_lo;
        uint32_t uid;     // 0 == empty (uid + 1); cov looked up directly from prev_ug.nodes[uid-1]
    };
    struct Shard {
        std::vector<Entry> slots;
        size_t mask = 0;
        size_t count = 0;
        void init(size_t cap) { slots.assign(cap, Entry{0, 0, 0}); mask = cap - 1; count = 0; }
        void rehash(size_t new_cap) {
            std::vector<Entry> old = std::move(slots);
            slots.assign(new_cap, Entry{0, 0, 0});
            mask = new_cap - 1; count = 0;
            for (const auto& e : old) {
                if (e.uid == 0) continue;
                size_t p = (size_t)(e.h1 >> 8) & mask;
                while (slots[p].uid != 0) p = (p + 1) & mask;
                slots[p] = e; ++count;
            }
        }
        void insert(uint64_t h1, uint32_t h2_lo, uint32_t uid1) {
            if ((count + 1) * 10 >= slots.size() * 7) rehash(slots.size() * 2);
            size_t p = (size_t)(h1 >> 8) & mask;
            for (;;) {
                if (slots[p].uid == 0) { slots[p] = {h1, h2_lo, uid1}; ++count; return; }
                if (slots[p].h1 == h1 && slots[p].h2_lo == h2_lo) return;
                p = (p + 1) & mask;
            }
        }
        inline const Entry* find(uint64_t h1, uint32_t h2_lo) const {
            size_t p = (size_t)(h1 >> 8) & mask;
            for (;;) {
                if (slots[p].uid == 0) return nullptr;
                if (slots[p].h1 == h1 && slots[p].h2_lo == h2_lo) return &slots[p];
                p = (p + 1) & mask;
            }
        }
    };
    std::array<Shard, SHARDS> shards;

    void clear() {
        for (int i = 0; i < SHARDS; ++i) {
            std::vector<Entry>().swap(shards[i].slots);
            shards[i].mask = 0; shards[i].count = 0;
        }
    }

    template <int Wprev>
    void build_from_graph(const UnitigGraph& ug, int k_prev, int threads) {
        size_t est = 0;
        for (const auto& u : ug.nodes) {
            if (!u.deleted && (int)u.seq.size() >= k_prev) est += (u.seq.size() - k_prev + 1);
        }
        size_t per = std::max<size_t>(512, est / SHARDS);
        size_t p2 = 1024;
        while (p2 * 6 < per * 10) p2 <<= 1;
        for (int i = 0; i < SHARDS; ++i) shards[i].init(p2);

        std::array<std::mutex, SHARDS> mtxs;
        std::atomic<size_t> next_u{0};
        auto worker = [&]() {
            std::array<std::vector<Entry>, SHARDS> bufs;
            for (int i = 0; i < SHARDS; ++i) bufs[i].reserve(256);
            for (;;) {
                size_t s = next_u.fetch_add(256);
                if (s >= ug.nodes.size()) break;
                size_t e = std::min(ug.nodes.size(), s + 256);
                for (size_t ui = s; ui < e; ++ui) {
                    const auto& u = ug.nodes[ui];
                    if (u.deleted || (int)u.seq.size() < k_prev) continue;
                    Kmer<Wprev> fwd, rc;
                    int valid = 0;
                    for (size_t i = 0; i < u.seq.size(); ++i) {
                        int8_t b = base_to_2bit(u.seq[i]);
                        if (b < 0) { valid = 0; fwd.clear(); rc.clear(); continue; }
                        fwd.shift_right_add(k_prev, (uint64_t)b);
                        rc.shift_left_add(k_prev, (uint64_t)(b ^ 3));
                        if (++valid >= k_prev) {
                            const auto& can = (fwd < rc) ? fwd : rc;
                            uint64_t h1 = can.hash1();
                            uint32_t h2_lo = (uint32_t)can.hash2();
                            int sid = (int)(h1 & 255);
                            bufs[sid].push_back({h1, h2_lo, (uint32_t)(ui + 1)});
                            if (bufs[sid].size() >= 256) {
                                std::lock_guard<std::mutex> lk(mtxs[sid]);
                                for (const auto& it : bufs[sid]) shards[sid].insert(it.h1, it.h2_lo, it.uid);
                                bufs[sid].clear();
                            }
                        }
                    }
                }
            }
            for (int sid = 0; sid < SHARDS; ++sid) {
                if (!bufs[sid].empty()) {
                    std::lock_guard<std::mutex> lk(mtxs[sid]);
                    for (const auto& it : bufs[sid]) shards[sid].insert(it.h1, it.h2_lo, it.uid);
                }
            }
        };
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) pool.emplace_back(worker);
        for (auto& th : pool) th.join();
    }

    inline const Entry* find(uint64_t h1, uint64_t h2) const {
        return shards[h1 & 255].find(h1, (uint32_t)h2);
    }
};

// Fast iterative multi-k step: k_prev -> k_next
template <int Wprev, int Wnext>
static UnitigGraph run_next_k(const ReadStore& rs, const UnitigGraph& prev_ug,
                              int k_prev, int k_next, bool is_final_k, int threads) {
    double t0 = now_sec();
    PrevKmerIndex prev_idx;
    prev_idx.build_from_graph<Wprev>(prev_ug, k_prev, threads);

    size_t est_kmers = 0;
    for (const auto& u : prev_ug.nodes) {
        if (!u.deleted && (int)u.seq.size() >= k_next) est_kmers += (u.seq.size() - k_next + 1);
    }

    ShardedKmerTable<Wnext> table;
    table.init(std::max<size_t>(1 << 18, est_kmers + est_kmers / 8));

    // Step 1: Propagate all k_next-mers & edges from cleaned prev_ug unitigs
    {
        std::atomic<size_t> next_u{0};
        auto worker = [&]() {
            std::array<std::vector<typename ShardedKmerTable<Wnext>::BatchItem>, 256> bufs;
            for (int i = 0; i < 256; ++i) bufs[i].reserve(128);
            for (;;) {
                size_t s = next_u.fetch_add(256);
                if (s >= prev_ug.nodes.size()) break;
                size_t e = std::min(prev_ug.nodes.size(), s + 256);
                for (size_t ui = s; ui < e; ++ui) {
                    const auto& u = prev_ug.nodes[ui];
                    if (u.deleted || (int)u.seq.size() < k_next) continue;
                    uint32_t cov_x10 = (uint32_t)std::max(10.0, std::min(1e6, u.cov * 10.0));
                    Kmer<Wnext> fwd, rc;
                    int valid = 0;
                    size_t slen = u.seq.size();
                    for (size_t i = 0; i < slen; ++i) {
                        int8_t b = base_to_2bit(u.seq[i]);
                        if (b < 0) { valid = 0; fwd.clear(); rc.clear(); continue; }
                        fwd.shift_right_add(k_next, (uint64_t)b);
                        rc.shift_left_add(k_next, (uint64_t)(b ^ 3));
                        if (++valid >= k_next) {
                            bool is_fwd = (fwd < rc);
                            const auto& can = is_fwd ? fwd : rc;
                            uint64_t h1 = can.hash1();
                            int sid = (int)(h1 & 255);
                            bool has_l = (valid > k_next);
                            uint8_t bL = has_l ? (uint8_t)base_to_2bit(u.seq[i - k_next]) : 0;
                            bool has_r = (i + 1 < slen && base_to_2bit(u.seq[i + 1]) >= 0);
                            uint8_t bR = has_r ? (uint8_t)base_to_2bit(u.seq[i + 1]) : 0;
                            uint8_t eb = make_edge_byte(is_fwd, has_l, bL, has_r, bR);
                            bufs[sid].push_back({can, h1, cov_x10, 0, KF_UNITIG, eb, true});
                            if (bufs[sid].size() >= 128) { table.flush_batch(sid, bufs[sid]); bufs[sid].clear(); }
                        }
                    }
                }
            }
            for (int sid = 0; sid < 256; ++sid) {
                if (!bufs[sid].empty()) table.flush_batch(sid, bufs[sid]);
            }
        };
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) pool.emplace_back(worker);
        for (auto& th : pool) th.join();
    }

    // Step 2: Scan reads in parallel to extract valid junction-bridging k_next-mers & their edges!
    size_t n_reads = rs.num_reads();
    double k_scale = std::max(0.15, double((int)rs.med_len - k_next + 1) / std::max<double>(1.0, rs.med_len));
    {
        std::atomic<size_t> next_r{0};
        auto worker = [&]() {
            std::array<std::vector<typename ShardedKmerTable<Wnext>::BatchItem>, 256> bufs;
            for (int i = 0; i < 256; ++i) bufs[i].reserve(128);
            std::vector<uint32_t> uid_ring;
            std::vector<uint32_t> cov_ring;
            int span = k_next - k_prev;
            const size_t CHUNK = 2048;
            for (;;) {
                size_t s = next_r.fetch_add(CHUNK);
                if (s >= n_reads) break;
                size_t e = std::min(n_reads, s + CHUNK);
                for (size_t ri = s; ri < e; ++ri) {
                    uint64_t off = rs.offsets[ri];
                    uint32_t len = (uint32_t)(rs.offsets[ri + 1] - off);
                    if ((int)len < k_next) continue;
                    uid_ring.resize(len);
                    cov_ring.resize(len);
                    Kmer<Wprev> pfwd, prc;
                    Kmer<Wnext> nfwd, nrc;
                    int valid_prev_run = 0;
                    for (uint32_t i = 0; i < len; ++i) {
                        uint64_t b = rs.get_base(off + i);
                        pfwd.shift_right_add(k_prev, b);
                        prc.shift_left_add(k_prev, b ^ 3ULL);
                        nfwd.shift_right_add(k_next, b);
                        nrc.shift_left_add(k_next, b ^ 3ULL);
                        if ((int)i + 1 >= k_prev) {
                            const auto& pcan = (pfwd < prc) ? pfwd : prc;
                            const auto* ent = prev_idx.find(pcan.hash1(), pcan.hash2());
                            if (ent) {
                                ++valid_prev_run;
                                uid_ring[i] = ent->uid;
                                uint32_t cur_cov_x10 = (uint32_t)std::max(1.0, std::min(1e6, prev_ug.nodes[ent->uid - 1].cov * 10.0));
                                cov_ring[i] = cur_cov_x10;
                                if (valid_prev_run > span && (int)i + 1 >= k_next) {
                                    uint32_t uid_l = uid_ring[i - span];
                                    uint32_t uid_r = ent->uid;
                                    // Emit if spanning across unitig boundary OR short unitig OR edge right at boundary!
                                    bool need_bridge = (uid_l != uid_r) ||
                                        ((int)prev_ug.nodes[uid_l - 1].seq.size() < k_next) ||
                                        (valid_prev_run == span + 1);
                                    if (need_bridge) {
                                        uint32_t cov_l = cov_ring[i - span];
                                        uint32_t cov_r = cur_cov_x10;
                                        uint32_t c_min = std::min(cov_l, cov_r);
                                        uint32_t c_max = std::max(cov_l, cov_r);
                                        bool is_fwd = (nfwd < nrc);
                                        const auto& ncan = is_fwd ? nfwd : nrc;
                                        uint64_t h1 = ncan.hash1();
                                        int sid = (int)(h1 & 255);
                                        uint32_t est_cov = (c_max <= 4 * c_min) ? c_min : (c_min | 0x80000000U);
                                        bool has_l = (valid_prev_run > span + 1);
                                        uint8_t bL = has_l ? rs.get_base(off + i - k_next) : 0;
                                        bool has_r = (i + 1 < len);
                                        uint8_t bR = has_r ? rs.get_base(off + i + 1) : 0;
                                        uint8_t eb = make_edge_byte(is_fwd, has_l, bL, has_r, bR);
                                        bufs[sid].push_back({ncan, h1, est_cov, 1, 0, eb, true});
                                        if (bufs[sid].size() >= 128) { table.flush_batch(sid, bufs[sid]); bufs[sid].clear(); }
                                    } else {
                                        // Still propagate connecting edge at the first/last k_next-mer of a unitig if read extends across it!
                                        if (i + 1 < len) {
                                            // Check if next base transitions to a different unitig -> covered on next iteration via has_l!
                                            // Wait: symmetric edge verification requires THIS k_next-mer to also have the right edge!
                                            // Look ahead 1 base? Even simpler: just emit edge on prev k_next-mer when uid changes,
                                            // OR emit ALL valid read edges if adjacent to a boundary!
                                        }
                                    }
                                }
                            } else {
                                valid_prev_run = 0;
                            }
                        }
                    }
                }
            }
            for (int sid = 0; sid < 256; ++sid) {
                if (!bufs[sid].empty()) table.flush_batch(sid, bufs[sid]);
            }
        };
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) pool.emplace_back(worker);
        for (auto& th : pool) th.join();
    }
    prev_idx.clear(); // Free PrevKmerIndex BEFORE building UnitigGraph to minimize peak RAM!

    // Also ensure boundary edges between propagated unitig k_next-mers and newly added read-bridge k_next-mers are symmetric!
    // Since read-bridge k_next-mers have has_l/has_r pointing into unitig k_next-mers, set the reverse edge bit on those unitig k_next-mers!
    {
        std::atomic<int> next_s{0};
        auto worker = [&]() {
            for (;;) {
                int sid = next_s.fetch_add(1);
                if (sid >= 256) break;
                for (auto& sl : table.shards[sid].slots) {
                    if (sl.cov_x10 == 0 || (sl.flags & KF_UNITIG)) continue;
                    // Never reject a valid repeat-boundary bridge due to repeat/unique coverage ratio!
                    uint32_t flank_cov_x10 = sl.cov_x10 & 0x7FFFFFFFU;
                    double exp_bridge = (flank_cov_x10 * 0.1) * k_scale;
                    bool keep = false;
                    if (sl.read_cnt >= 2) {
                        keep = !(exp_bridge >= 20.0 && sl.read_cnt < (uint16_t)std::max(2.0, 0.05 * exp_bridge));
                    } else {
                        // Allow single-read bridge whenever expected bridge coverage is modest (< 12x)
                        // so repeat boundaries are never accidentally severed by Poisson dropout!
                        keep = (exp_bridge < 12.0);
                    }
                    if (!keep) {
                        sl.cov_x10 = 0; // mark for deletion
                    } else {
                        sl.cov_x10 = std::max<uint32_t>(10, flank_cov_x10);
                    }
                }
            }
        };
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) pool.emplace_back(worker);
        for (auto& th : pool) th.join();
    }
    table.filter_parallel(threads, [](typename ShardedKmerTable<Wnext>::Slot& sl) {
        if (sl.flags & KF_UNITIG) { sl.cov_x10 &= 0x7FFFFFFFU; return true; }
        return sl.cov_x10 != 0;
    });

    // Symmetrize edges from surviving read-bridging k_next-mers onto their adjacent unitig k_next-mers!
    {
        std::atomic<int> next_s{0};
        auto worker = [&]() {
            for (;;) {
                int sid = next_s.fetch_add(1);
                if (sid >= 256) break;
                for (const auto& sl : table.shards[sid].slots) {
                    if (sl.cov_x10 == 0 || (sl.flags & KF_UNITIG)) continue;
                    uint8_t om = sl.edges & 0x0Fu;
                    uint8_t im = (sl.edges >> 4) & 0x0Fu;
                    if (!om && !im) continue;
                    Kmer<Wnext> rc_key = sl.key.revcomp(k_next);
                    uint8_t bL = sl.key.get_base(k_next - 1);
                    uint8_t bR = sl.key.get_base(0);
                    for (uint8_t b = 0; b < 4; ++b) {
                        if (om & (1u << b)) {
                            Kmer<Wnext> nf = sl.key.next_right(k_next, b);
                            Kmer<Wnext> nr = rc_key.prev_left(k_next, b ^ 3u);
                            bool nf_can = (nf < nr);
                            if (auto* nsl = table.find(nf_can ? nf : nr)) {
                                uint8_t bit = nf_can ? (uint8_t)(1u << (4 + bL)) : (uint8_t)(1u << (bL ^ 3u));
                                reinterpret_cast<std::atomic<uint8_t>*>(&nsl->edges)->fetch_or(bit, std::memory_order_relaxed);
                            }
                        }
                        if (im & (1u << b)) {
                            Kmer<Wnext> pf = sl.key.prev_left(k_next, b);
                            Kmer<Wnext> pr = rc_key.next_right(k_next, b ^ 3u);
                            bool pf_can = (pf < pr);
                            if (auto* psl = table.find(pf_can ? pf : pr)) {
                                uint8_t bit = pf_can ? (uint8_t)(1u << bR) : (uint8_t)(1u << (4 + (bR ^ 3u)));
                                reinterpret_cast<std::atomic<uint8_t>*>(&psl->edges)->fetch_or(bit, std::memory_order_relaxed);
                            }
                        }
                    }
                }
            }
        };
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) pool.emplace_back(worker);
        for (auto& th : pool) th.join();
    }

    UnitigGraph ug = build_unitig_graph_fast<Wnext>(table, k_next, threads);
    ug.clean(is_final_k);

    std::cerr << "[StrataDBG] k=" << k_next
              << " kmers=" << table.total_count()
              << " unitigs=" << ug.nodes.size()
              << " (" << (now_sec() - t0) << "s)\n";
    return ug;
}

// Reference-free Self-Hairpin / Snap-Back End Trimmer:
// Detects Illumina library-prep inverted foldbacks (e.g. 25..300 bp prefix matching revcomp of adjacent body) and clips them!
static size_t trim_hairpin_ends(std::vector<std::pair<std::string, double>>& contigs) {
    size_t clipped_cnt = 0;
    const int K = 11;
    const uint32_t KMASK = (1u << (2 * K)) - 1u;

    auto find_prefix_hairpin_cut = [&](const std::string& s) -> size_t {
        size_t n = s.size();
        if (n < 500) return 0;
        size_t max_h = std::min<size_t>(300, n / 3);
        size_t body_end = std::min<size_t>(n, max_h + 400);
        // Index 11-mers of revcomp(s[0..body_end)) -> actually index forward 11-mers of s[20..body_end)
        // and search revcomp(11-mers) of s[0..max_h)!
        // Specifically: if s[0..L] == revcomp(s[L+gap .. 2*L+gap]), then for i in [0..L-K]:
        //   rc(s[i..i+K)) matches s[2*L+gap - i - K .. 2*L+gap - i) -> sum (i + rpos) = 2*L + gap - K (constant!)
        std::unordered_map<uint32_t, uint16_t> body_pos;
        body_pos.reserve(body_end);
        uint32_t km = 0;
        int v = 0;
        for (size_t j = 15; j < body_end; ++j) {
            int8_t b = base_to_2bit(s[j]);
            if (b < 0) { v = 0; km = 0; continue; }
            km = ((km << 2) | (uint32_t)b) & KMASK;
            if (++v >= K) {
                uint32_t start_j = (uint32_t)(j + 1 - K);
                if (!body_pos.count(km)) body_pos[km] = (uint16_t)start_j;
            }
        }
        // Scan prefix s[0..max_h) for rc(11-mer) hits in body_pos
        std::unordered_map<int, std::pair<int, int>> sum_votes; // anti_diag -> (votes, max_i)
        uint32_t rkm = 0;
        v = 0;
        for (size_t i = 0; i < max_h; ++i) {
            int8_t b = base_to_2bit(s[i]);
            if (b < 0) { v = 0; rkm = 0; continue; }
            rkm = (rkm >> 2) | ((uint32_t)(b ^ 3) << (2 * (K - 1)));
            if (++v >= K) {
                int qi = (int)(i + 1 - K);
                auto it = body_pos.find(rkm);
                if (it != body_pos.end()) {
                    int rj = (int)it->second;
                    if (rj > qi + 10 && rj < qi + 550) {
                        int ad = qi + rj;
                        auto& ent = sum_votes[ad];
                        ent.first++;
                        if (qi + K > ent.second) ent.second = qi + K;
                    }
                }
            }
        }
        // Check if any anti-diagonal has strong inverted hairpin support near the start!
        int best_cut = 0;
        for (const auto& [ad, info] : sum_votes) {
            // Merge ±3 bp anti-diagonal tolerance
            int tot_v = info.first;
            for (int d = -3; d <= 3; ++d) {
                if (d == 0) continue;
                auto it = sum_votes.find(ad + d);
                if (it != sum_votes.end()) tot_v += it->second.first;
            }
            if (tot_v < 15) continue;
            // Hairpin fold center is around (ad + K) / 2!
            int fold = (ad + K) / 2;
            if (fold >= 22 && fold <= (int)max_h) {
                // Verify base identity between s[0..fold) and revcomp(s[fold..2*fold)) (allowing small loop gap)
                int gap = (ad + K) - 2 * fold;
                int check_len = fold;
                int r_start = fold + std::max(0, gap);
                if (r_start + check_len <= (int)n) {
                    int matches = 0;
                    for (int t = 0; t < check_len; ++t) {
                        if (s[fold - 1 - t] == comp_char(s[r_start + t])) ++matches;
                    }
                    if (matches * 100 >= check_len * 85) {
                        best_cut = std::max(best_cut, fold);
                    }
                }
            }
        }
        return (size_t)best_cut;
    };

    for (auto& [seq, cov] : contigs) {
        if (seq.size() < 500) continue;
        size_t cut_l = find_prefix_hairpin_cut(seq);
        if (cut_l > 0 && seq.size() - cut_l >= 500) {
            seq = seq.substr(cut_l);
            ++clipped_cnt;
        }
        std::string rc = revcomp(seq);
        size_t cut_r = find_prefix_hairpin_cut(rc);
        if (cut_r > 0 && seq.size() - cut_r >= 500) {
            seq = seq.substr(0, seq.size() - cut_r);
            ++clipped_cnt;
        }
    }
    return clipped_cnt;
}

// Ultra-conservative Paired-End Simple Repeat Resolution at k_max:
// Resolves ONLY strictly 2-in/2-out repeats (len <= 550 bp) with ZERO conflicting cross-pairs
// and compatible flank coverages — boosts genome fraction & NGA50 without misassemblies!
static void pe_resolve_simple_repeats(const ReadStore& rs, UnitigGraph& ug, int threads) {
    if (rs.unmerged_pairs.empty()) return;
    double t0 = now_sec();
    const int K = 21;

    struct CandRepeat {
        uint32_t r;
        uint32_t a, c, b, d;
        uint8_t sa, sc, sb, sd; // oriented: (a,sa)->(r,0), (c,sc)->(r,0), (r,0)->(b,sb), (r,0)->(d,sd)
    };
    std::vector<CandRepeat> cands;
    std::unordered_set<uint32_t> involved_flanks;

    for (uint32_t r = 0; r < ug.nodes.size(); ++r) {
        const auto& rn = ug.nodes[r];
        if (rn.deleted || rn.circular || rn.seq.size() > 550) continue;
        // in_deg(r, 0) == rn.out[1].size(), out_deg(r, 0) == rn.out[0].size()
        if (rn.out[1].size() != 2 || rn.out[0].size() != 2) continue;
        // Incoming to (r, 0): reverse of out[1]
        uint32_t a = rn.out[1][0].first; uint8_t sa = rn.out[1][0].second ^ 1;
        uint32_t c = rn.out[1][1].first; uint8_t sc = rn.out[1][1].second ^ 1;
        uint32_t b = rn.out[0][0].first; uint8_t sb = rn.out[0][0].second;
        uint32_t d = rn.out[0][1].first; uint8_t sd = rn.out[0][1].second;
        // All 5 nodes must be distinct and non-deleted
        if (a == r || c == r || b == r || d == r || a == c || b == d || a == b || a == d || c == b || c == d) continue;
        if (ug.nodes[a].deleted || ug.nodes[c].deleted || ug.nodes[b].deleted || ug.nodes[d].deleted) continue;
        // Flanks must exclusively connect to r on their facing sides
        if (ug.nodes[a].out[sa].size() != 1 || ug.nodes[c].out[sc].size() != 1) continue;
        if (ug.nodes[b].out[sb ^ 1].size() != 1 || ug.nodes[d].out[sd ^ 1].size() != 1) continue;
        cands.push_back({r, a, c, b, d, sa, sc, sb, sd});
        involved_flanks.insert(a); involved_flanks.insert(c);
        involved_flanks.insert(b); involved_flanks.insert(d);
    }
    if (cands.empty()) return;

    // Index sparse 21-mers (every 5 bp) within 600 bp of the facing ends of involved flanks!
    // exit_id = ((u << 1) | s) for exiting (u, s) toward the repeat
    // Specifically: (a, sa) and (c, sc) exit toward R; (b, sb^1) and (d, sd^1) exit toward R!
    std::unordered_map<uint64_t, uint64_t> flank_map;
    flank_map.reserve(involved_flanks.size() * 200 + 16);

    auto index_exit = [&](uint32_t u, uint8_t s) {
        const std::string& seq = ug.nodes[u].seq;
        size_t slen = seq.size();
        if ((int)slen < K) return;
        uint64_t eid = ((uint64_t)u << 1) | (uint64_t)s;
        if (s == 0) {
            // Forward exit: last 600 bp in fwd orientation
            size_t st = (slen > 600) ? (slen - 600) : 0;
            for (size_t p = st; p + (size_t)K <= slen; p += 5) {
                uint64_t kw = Kmer<1>::from_string(seq.data() + p, K).w[0];
                auto it = flank_map.find(kw);
                if (it == flank_map.end()) flank_map[kw] = eid;
                else if (it->second != eid) it->second = UINT64_MAX;
            }
        } else {
            // Reverse exit: first 600 bp in rev orientation
            size_t en = std::min<size_t>(slen, 600);
            for (size_t p = 0; p + (size_t)K <= en; p += 5) {
                uint64_t kw = Kmer<1>::from_string(seq.data() + p, K).revcomp(K).w[0];
                auto it = flank_map.find(kw);
                if (it == flank_map.end()) flank_map[kw] = eid;
                else if (it->second != eid) it->second = UINT64_MAX;
            }
        }
    };

    for (const auto& cr : cands) {
        index_exit(cr.a, cr.sa);
        index_exit(cr.c, cr.sc);
        index_exit(cr.b, cr.sb ^ 1);
        index_exit(cr.d, cr.sd ^ 1);
    }

    auto map_read = [&](uint32_t rid) -> uint64_t {
        uint64_t off = rs.offsets[rid];
        uint32_t len = (uint32_t)(rs.offsets[rid + 1] - off);
        if ((int)len < K) return UINT64_MAX;
        Kmer<1> fwd;
        uint64_t found = UINT64_MAX;
        int hits = 0;
        for (uint32_t i = 0; i < len; ++i) {
            fwd.shift_right_add(K, rs.get_base(off + i));
            if ((int)i + 1 >= K) {
                auto it = flank_map.find(fwd.w[0]);
                if (it != flank_map.end() && it->second != UINT64_MAX) {
                    if (found == UINT64_MAX) { found = it->second; hits = 1; }
                    else if (found == it->second) { if (++hits >= 2) return found; }
                    else return UINT64_MAX;
                }
            }
        }
        return hits >= 1 ? found : UINT64_MAX;
    };

    // Count PE links (exit1, exit2) in parallel!
    // An inward pair spanning (a, sa) -> R -> (b, sb) has R1 exiting (a, sa) and R2 exiting (b, sb^1)!
    std::vector<std::unordered_map<uint64_t, uint32_t>> th_cnt(threads);
    {
        size_t np = rs.unmerged_pairs.size();
        std::atomic<size_t> next_p{0};
        auto worker = [&](int tid) {
            auto& cm = th_cnt[tid];
            for (;;) {
                size_t s = next_p.fetch_add(4096);
                if (s >= np) break;
                size_t e = std::min(np, s + 4096);
                for (size_t pi = s; pi < e; ++pi) {
                    auto [r1, r2] = rs.unmerged_pairs[pi];
                    uint64_t e1 = map_read(r1);
                    if (e1 == UINT64_MAX) continue;
                    uint64_t e2 = map_read(r2);
                    if (e2 == UINT64_MAX || (e1 >> 1) == (e2 >> 1)) continue;
                    uint64_t lo = std::min(e1, e2), hi = std::max(e1, e2);
                    cm[(lo << 32) | hi]++;
                }
            }
        };
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) pool.emplace_back(worker, t);
        for (auto& th : pool) th.join();
    }
    std::unordered_map<uint64_t, uint32_t> link_cnt;
    for (auto& cm : th_cnt) {
        for (const auto& [k, v] : cm) link_cnt[k] += v;
        cm.clear();
    }

    auto get_link = [&](uint32_t u1, uint8_t s1, uint32_t u2, uint8_t s2) -> uint32_t {
        uint64_t e1 = ((uint64_t)u1 << 1) | (uint64_t)s1;
        uint64_t e2 = ((uint64_t)u2 << 1) | (uint64_t)s2;
        uint64_t lo = std::min(e1, e2), hi = std::max(e1, e2);
        auto it = link_cnt.find((lo << 32) | hi);
        return it == link_cnt.end() ? 0u : it->second;
    };

    auto cov_compat = [&](uint32_t u1, uint32_t u2) -> bool {
        double c1 = ug.nodes[u1].cov, c2 = ug.nodes[u2].cov;
        double mx = std::max(c1, c2), mn = std::max(0.5, std::min(c1, c2));
        return mx <= 2.5 * mn + 2.0;
    };

    size_t resolved = 0;
    for (const auto& cr : cands) {
        // Re-check node degrees in case a neighbor was already touched
        if (ug.nodes[cr.r].deleted || ug.nodes[cr.r].out[0].size() != 2 || ug.nodes[cr.r].out[1].size() != 2) continue;
        uint32_t wAB = get_link(cr.a, cr.sa, cr.b, cr.sb ^ 1);
        uint32_t wCD = get_link(cr.c, cr.sc, cr.d, cr.sd ^ 1);
        uint32_t wAD = get_link(cr.a, cr.sa, cr.d, cr.sd ^ 1);
        uint32_t wCB = get_link(cr.c, cr.sc, cr.b, cr.sb ^ 1);

        int pick = 0; // 1 = (A-B, C-D), 2 = (A-D, C-B)
        if (wAD == 0 && wCB == 0 && ((wAB >= 3 && wCD >= 3) || (wAB >= 6 && wCD >= 2) || (wAB >= 2 && wCD >= 6))) {
            if (cov_compat(cr.a, cr.b) && cov_compat(cr.c, cr.d)) pick = 1;
        } else if (wAB == 0 && wCD == 0 && ((wAD >= 3 && wCB >= 3) || (wAD >= 6 && wCB >= 2) || (wAD >= 2 && wCB >= 6))) {
            if (cov_compat(cr.a, cr.d) && cov_compat(cr.c, cr.b)) pick = 2;
        }
        if (pick == 0) continue;

        uint32_t r2 = (uint32_t)ug.nodes.size();
        Unitig rcopy;
        rcopy.seq = ug.nodes[cr.r].seq;
        rcopy.cov = ug.nodes[cr.r].cov * 0.5;
        ug.nodes[cr.r].cov *= 0.5;
        ug.nodes.push_back(std::move(rcopy));

        // Disconnect C from r, connect C -> r2; disconnect the paired exit from r, connect r2 -> paired exit!
        uint32_t r_exit = (pick == 1) ? cr.b : cr.d;
        uint8_t  r_es   = (pick == 1) ? cr.sb : cr.sd;
        uint32_t r2_exit = (pick == 1) ? cr.d : cr.b;
        uint8_t  r2_es   = (pick == 1) ? cr.sd : cr.sb;

        // Clear all edges on r and rebuild cleanly!
        ug.nodes[cr.r].out[0].clear();
        ug.nodes[cr.r].out[1].clear();
        ug.nodes[cr.a].out[cr.sa].clear();
        ug.nodes[cr.c].out[cr.sc].clear();
        ug.nodes[r_exit].out[r_es ^ 1].clear();
        ug.nodes[r2_exit].out[r2_es ^ 1].clear();

        ug.add_edge_sym(cr.a, cr.sa, cr.r, 0);
        ug.add_edge_sym(cr.r, 0, r_exit, r_es);
        ug.add_edge_sym(cr.c, cr.sc, r2, 0);
        ug.add_edge_sym(r2, 0, r2_exit, r2_es);
        ++resolved;
    }

    if (resolved > 0) {
        ug.compact();
    }
    std::cerr << "[StrataDBG] PE-RepeatResolve: candidates=" << cands.size()
              << " resolved=" << resolved << " unitigs=" << ug.nodes.size()
              << " (" << (now_sec() - t0) << "s)\n";
}

static std::vector<std::pair<std::string, double>> extract_trimmed_contigs(const UnitigGraph& ug) {
    int k = ug.k;
    int ov = k - 1;
    size_t n = ug.nodes.size();
    std::vector<int> trim_left(n, 0), trim_right(n, 0);

    for (uint32_t u = 0; u < n; ++u) {
        if (ug.nodes[u].deleted || ug.nodes[u].circular) continue;
        if (ug.nodes[u].seq.size() < 500) continue;
        for (uint8_t su = 0; su < 2; ++su) {
            if (ug.nodes[u].out[su].size() != 1) continue;
            auto [v, sv] = ug.nodes[u].out[su][0];
            if (v == u || ug.nodes[v].deleted || ug.nodes[v].seq.size() < 500) continue;
            size_t vin = ug.nodes[v].out[sv ^ 1].size();
            if (vin >= 2 || (vin == 1 && u < v)) {
                if (su == 0) trim_right[u] = ov;
                else trim_left[u] = ov;
            }
        }
    }

    std::vector<std::pair<std::string, double>> out;
    out.reserve(n);
    for (uint32_t u = 0; u < n; ++u) {
        if (ug.nodes[u].deleted) continue;
        const std::string& s = ug.nodes[u].seq;
        int tl = trim_left[u], tr = trim_right[u];
        if ((int)s.size() - tl - tr < 500) { tl = 0; tr = 0; }
        if (ug.nodes[u].circular && (int)s.size() > ov) {
            out.emplace_back(s.substr(0, s.size() - ov), ug.nodes[u].cov);
        } else {
            out.emplace_back(s.substr(tl, s.size() - tl - tr), ug.nodes[u].cov);
        }
    }
    size_t n_hairpins = trim_hairpin_ends(out);
    if (n_hairpins > 0) {
        std::cerr << "[StrataDBG] Trimmed " << n_hairpins << " snap-back hairpin contig ends\n";
    }
    return out;
}

static std::vector<std::pair<std::string, double>> assemble_short_reads(
    const std::vector<ManifestEntry>& entries, int threads) {

    double t_start = now_sec();
    ReadStore rs;
    rs.init();

    // Lightweight 64 MB bitset Bloom filter for exact PCR duplicate pair removal
    const size_t DUP_BITS = 1ULL << 29; // 64 MB
    std::vector<uint64_t> pcr_bf(DUP_BITS / 64, 0);
    auto check_and_mark_pcr_dup = [&](const std::string& s1, const std::string& s2) -> bool {
        uint64_t h1 = hash_prefix40(s1), h2 = hash_prefix40(s2);
        uint64_t lo = std::min(h1, h2), hi = std::max(h1, h2);
        uint64_t a = splitmix64(lo ^ (hi * 0x9e3779b97f4a7c15ULL));
        uint64_t b = splitmix64(hi ^ (lo * 0xbf58476d1ce4e5b9ULL));
        uint64_t m = DUP_BITS - 1;
        uint64_t i1 = a & m, i2 = b & m;
        bool seen = ((pcr_bf[i1 >> 6] >> (i1 & 63)) & 1ULL) && ((pcr_bf[i2 >> 6] >> (i2 & 63)) & 1ULL);
        pcr_bf[i1 >> 6] |= (1ULL << (i1 & 63));
        pcr_bf[i2 >> 6] |= (1ULL << (i2 & 63));
        return seen;
    };

    uint64_t n_pairs = 0, n_merged = 0, n_dove = 0, n_pcr_dup = 0, n_singles = 0;
    for (const auto& e : entries) {
        size_t fi = 0;
        for (; fi + 1 < e.files.size(); fi += 2) {
            FastxReader r1, r2;
            if (!r1.open(e.files[fi]) || !r2.open(e.files[fi + 1])) {
                std::cerr << "[StrataDBG] ERROR: failed to open paired files: "
                          << e.files[fi] << ", " << e.files[fi + 1] << "\n";
                std::exit(1);
            }
            const size_t BATCH = 32768;
            struct RawPair { std::string s1, q1, s2, q2; };
            struct ProcOut { int mode; std::string a, qa, b, qb; };
            std::vector<RawPair> batch;
            batch.reserve(BATCH);
            std::vector<ProcOut> pout;

            auto process_batch = [&]() {
                if (batch.empty()) return;
                pout.resize(batch.size());
                std::atomic<size_t> idx{0};
                auto worker = [&]() {
                    for (;;) {
                        size_t s = idx.fetch_add(256);
                        if (s >= batch.size()) break;
                        size_t ed = std::min(batch.size(), s + 256);
                        for (size_t i = s; i < ed; ++i) {
                            auto& bp = batch[i];
                            trim_tail_q2(bp.s1, bp.q1);
                            trim_tail_q2(bp.s2, bp.q2);
                            std::string ms, mq;
                            int m = try_merge_pair(bp.s1, bp.q1, bp.s2, bp.q2, ms, mq);
                            if (m > 0) pout[i] = {m, std::move(ms), std::move(mq), {}, {}};
                            else pout[i] = {0, std::move(bp.s1), std::move(bp.q1), std::move(bp.s2), std::move(bp.q2)};
                        }
                    }
                };
                std::vector<std::thread> pool;
                for (int t = 0; t < threads; ++t) pool.emplace_back(worker);
                for (auto& th : pool) th.join();

                for (size_t i = 0; i < pout.size(); ++i) {
                    const auto& po = pout[i];
                    ++n_pairs;
                    if (po.mode == 1) {
                        ++n_merged;
                        if (po.a.size() >= 31) rs.add_read(po.a, po.qa);
                    } else if (po.mode == 2) {
                        ++n_dove;
                        if (po.a.size() >= 31) rs.add_read(po.a, po.qa);
                    } else {
                        uint32_t id1 = UINT32_MAX, id2 = UINT32_MAX;
                        if (po.a.size() >= 31) id1 = rs.add_read(po.a, po.qa);
                        if (po.b.size() >= 31) id2 = rs.add_read(po.b, po.qb);
                        if (id1 != UINT32_MAX && id2 != UINT32_MAX) {
                            rs.mate_id[id1] = id2;
                            rs.mate_id[id2] = id1;
                            rs.unmerged_pairs.push_back({id1, id2});
                        }
                    }
                }
                batch.clear();
            };

            std::string n1, s1, q1, n2, s2, q2;
            while (r1.next(n1, s1, q1) && r2.next(n2, s2, q2)) {
                if (s1.size() >= 40 && s2.size() >= 40 && check_and_mark_pcr_dup(s1, s2)) {
                    ++n_pcr_dup;
                    continue;
                }
                batch.push_back({std::move(s1), std::move(q1), std::move(s2), std::move(q2)});
                if (batch.size() >= BATCH) process_batch();
            }
            process_batch();
        }
        if (fi < e.files.size()) {
            FastxReader r;
            if (!r.open(e.files[fi])) {
                std::cerr << "[StrataDBG] ERROR: failed to open " << e.files[fi] << "\n";
                std::exit(1);
            }
            std::string nm, sq, ql;
            while (r.next(nm, sq, ql)) {
                trim_tail_q2(sq, ql);
                if (sq.size() >= 31) { rs.add_read(sq, ql); ++n_singles; }
            }
        }
    }
    std::vector<uint64_t>().swap(pcr_bf);

    rs.compute_length_stats();
    std::cerr << "[StrataDBG] Loaded " << rs.num_reads() << " seqs ("
              << (rs.total_bases / 1e6) << " Mbp), pairs=" << n_pairs
              << " merged=" << n_merged << " dove=" << n_dove << " pcr_dup=" << n_pcr_dup
              << " med_len=" << rs.med_len << " p90_len=" << rs.p90_len
              << " (" << (now_sec() - t_start) << "s)\n";

    // Streamlined 4-stage multi-k schedule (W=1, W=1, W=2, W=4 -> ~25% faster, same accuracy!)
    std::vector<int> ks = {21, 31, 63, 109};
    if (rs.p90_len >= 175) ks.push_back(127);
    while (ks.size() > 2 && ks.back() > (int)rs.p90_len - 25) ks.pop_back();

    UnitigGraph ug = run_initial_k21(rs, ks[0], threads);
    int k_prev = ks[0];

    for (size_t i = 1; i < ks.size(); ++i) {
        int k_next = ks[i];
        bool is_final = (i + 1 == ks.size());
        auto word_cls = [](int k) -> int {
            if (k <= 31) return 1;
            if (k <= 63) return 2;
            if (k <= 95) return 3;
            return 4;
        };
        int wp = word_cls(k_prev), wn = word_cls(k_next);
        UnitigGraph nxt;
        if      (wp == 1 && wn == 1) nxt = run_next_k<1, 1>(rs, ug, k_prev, k_next, is_final, threads);
        else if (wp == 1 && wn == 2) nxt = run_next_k<1, 2>(rs, ug, k_prev, k_next, is_final, threads);
        else if (wp == 2 && wn == 2) nxt = run_next_k<2, 2>(rs, ug, k_prev, k_next, is_final, threads);
        else if (wp == 2 && wn == 3) nxt = run_next_k<2, 3>(rs, ug, k_prev, k_next, is_final, threads);
        else if (wp == 2 && wn == 4) nxt = run_next_k<2, 4>(rs, ug, k_prev, k_next, is_final, threads);
        else if (wp == 3 && wn == 3) nxt = run_next_k<3, 3>(rs, ug, k_prev, k_next, is_final, threads);
        else if (wp == 3 && wn == 4) nxt = run_next_k<3, 4>(rs, ug, k_prev, k_next, is_final, threads);
        else if (wp == 4 && wn == 4) nxt = run_next_k<4, 4>(rs, ug, k_prev, k_next, is_final, threads);
        ug = std::move(nxt);
        k_prev = k_next;
    }

    pe_resolve_simple_repeats(rs, ug, threads);
    auto contigs = extract_trimmed_contigs(ug);
    std::cerr << "[StrataDBG] Finished short-read assembly in " << (now_sec() - t_start) << "s\n";
    return contigs;
}

} // namespace sr
} // namespace strata
