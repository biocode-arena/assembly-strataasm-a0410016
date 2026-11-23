#pragma once

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <memory>
#include <mutex>
#include <string>
#include <sys/types.h>
#include <sys/wait.h>
#include <thread>
#include <unistd.h>
#include <utility>
#include <vector>

namespace strata {

static inline double now_sec() {
    using clk = std::chrono::steady_clock;
    static const auto t0 = clk::now();
    return std::chrono::duration<double>(clk::now() - t0).count();
}

static inline uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

static inline int8_t base_to_2bit(char c) {
    static const int8_t LUT[256] = {
        -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,
        -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,
        -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,
        -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,
        -1, 0,-1, 1,-1,-1,-1, 2,-1,-1,-1,-1,-1,-1,-1,-1,
        -1,-1,-1,-1, 3,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,
        -1, 0,-1, 1,-1,-1,-1, 2,-1,-1,-1,-1,-1,-1,-1,-1,
        -1,-1,-1,-1, 3,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,
        -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,
        -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,
        -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,
        -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,
        -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,
        -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,
        -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,
        -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
    };
    return LUT[(uint8_t)c];
}

static inline char bit2_to_base(int b) {
    static const char B[4] = {'A', 'C', 'G', 'T'};
    return B[b & 3];
}

static inline char comp_char(char c) {
    switch (c) {
        case 'A': case 'a': return 'T';
        case 'C': case 'c': return 'G';
        case 'G': case 'g': return 'C';
        case 'T': case 't': return 'A';
        default: return 'N';
    }
}

static inline std::string revcomp(const std::string& s) {
    std::string r(s.size(), 'N');
    for (size_t i = 0; i < s.size(); ++i) r[i] = comp_char(s[s.size() - 1 - i]);
    return r;
}

static inline void revcomp_inplace(std::string& s) {
    size_t i = 0, j = s.size();
    while (i < j) {
        --j;
        char ci = comp_char(s[i]);
        char cj = comp_char(s[j]);
        s[i] = cj;
        s[j] = ci;
        ++i;
    }
}

inline int& global_threads() {
    static int t = 8;
    return t;
}

// Fast buffered stream that handles both plain files and gzip files without needing zlib headers.
class FastLineReader {
public:
    FastLineReader() = default;
    ~FastLineReader() { close(); }

    FastLineReader(const FastLineReader&) = delete;
    FastLineReader& operator=(const FastLineReader&) = delete;

    bool open(const std::string& path) {
        close();
        // Check magic bytes to detect gzip regardless of extension
        FILE* probe = std::fopen(path.c_str(), "rb");
        if (!probe) return false;
        unsigned char magic[2] = {0, 0};
        size_t nr = std::fread(magic, 1, 2, probe);
        std::fclose(probe);

        if (nr == 2 && magic[0] == 0x1f && magic[1] == 0x8b) {
            int pfd[2];
            if (pipe(pfd) != 0) return false;
            pid_t pid = fork();
            if (pid < 0) {
                ::close(pfd[0]);
                ::close(pfd[1]);
                return false;
            }
            if (pid == 0) {
                ::close(pfd[0]);
                dup2(pfd[1], STDOUT_FILENO);
                ::close(pfd[1]);
                const char* pt = (global_threads() >= 4) ? "2" : "1";
                execlp("pigz", "pigz", "-dc", "-p", pt, path.c_str(), (char*)nullptr);
                execlp("gzip", "gzip", "-dc", path.c_str(), (char*)nullptr);
                execlp("python3", "python3", "-c",
                       "import gzip,sys,shutil; shutil.copyfileobj(gzip.open(sys.argv[1],'rb'),sys.stdout.buffer)",
                       path.c_str(), (char*)nullptr);
                _exit(127);
            }
            ::close(pfd[1]);
            child_pid_ = pid;
            fd_ = pfd[0];
        } else {
            FILE* f = std::fopen(path.c_str(), "rb");
            if (!f) return false;
            fp_ = f;
            fd_ = fileno(f);
        }
        buf_.resize(1 << 20); // 1 MB read buffer
        pos_ = len_ = 0;
        eof_ = false;
        return true;
    }

    void close() {
        if (fp_) {
            std::fclose(fp_);
            fp_ = nullptr;
            fd_ = -1;
        } else if (fd_ >= 0) {
            ::close(fd_);
            fd_ = -1;
        }
        if (child_pid_ > 0) {
            int status = 0;
            waitpid(child_pid_, &status, 0);
            child_pid_ = -1;
        }
        pos_ = len_ = 0;
        eof_ = true;
    }

    bool getline(std::string& out) {
        out.clear();
        for (;;) {
            if (pos_ < len_) {
                const char* start = buf_.data() + pos_;
                size_t rem = len_ - pos_;
                const char* nl = (const char*)std::memchr(start, '\n', rem);
                if (nl) {
                    size_t take = (size_t)(nl - start);
                    out.append(start, take);
                    pos_ += take + 1;
                    if (!out.empty() && out.back() == '\r') out.pop_back();
                    return true;
                }
                out.append(start, rem);
                pos_ = len_;
            }
            if (eof_) return !out.empty();
            ssize_t r = ::read(fd_, buf_.data(), buf_.size());
            if (r <= 0) {
                eof_ = true;
                return !out.empty();
            }
            pos_ = 0;
            len_ = (size_t)r;
        }
    }

private:
    FILE* fp_ = nullptr;
    int fd_ = -1;
    pid_t child_pid_ = -1;
    std::vector<char> buf_;
    size_t pos_ = 0, len_ = 0;
    bool eof_ = true;
};

// FASTQ / FASTA record reader supporting both formats seamlessly
class FastxReader {
public:
    bool open(const std::string& path) {
        if (!lr_.open(path)) return false;
        has_pending_ = false;
        pending_.clear();
        return true;
    }
    void close() { lr_.close(); }

    bool next(std::string& name, std::string& seq, std::string& qual) {
        std::string line;
        for (;;) {
            if (has_pending_) {
                line = std::move(pending_);
                has_pending_ = false;
            } else {
                if (!lr_.getline(line)) return false;
            }
            if (!line.empty()) break;
        }
        if (line[0] == '@') {
            name = line.substr(1);
            if (!lr_.getline(seq)) return false;
            std::string plus;
            if (!lr_.getline(plus)) return false;
            if (!lr_.getline(qual)) return false;
            return true;
        } else if (line[0] == '>') {
            name = line.substr(1);
            seq.clear();
            qual.clear();
            while (lr_.getline(line)) {
                if (!line.empty() && (line[0] == '>' || line[0] == '@')) {
                    pending_ = std::move(line);
                    has_pending_ = true;
                    break;
                }
                seq.append(line);
            }
            return !seq.empty();
        }
        return false;
    }

private:
    FastLineReader lr_;
    bool has_pending_ = false;
    std::string pending_;
};

struct ManifestEntry {
    std::string sample;
    std::string tech; // illumina, ont, hifi
    std::vector<std::string> files;
};

static inline std::vector<ManifestEntry> parse_manifest(const std::string& manifest_path) {
    std::ifstream in(manifest_path);
    if (!in) {
        std::cerr << "[StrataAsm] ERROR: cannot open manifest: " << manifest_path << "\n";
        std::exit(1);
    }
    std::string dir;
    size_t sl = manifest_path.find_last_of('/');
    if (sl != std::string::npos) dir = manifest_path.substr(0, sl + 1);

    std::vector<ManifestEntry> entries;
    std::string line;
    bool first = true;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        if (first) {
            first = false;
            if (line.rfind("sample\t", 0) == 0) continue;
        }
        size_t t1 = line.find('\t');
        if (t1 == std::string::npos) continue;
        size_t t2 = line.find('\t', t1 + 1);
        if (t2 == std::string::npos) continue;
        ManifestEntry e;
        e.sample = line.substr(0, t1);
        e.tech = line.substr(t1 + 1, t2 - t1 - 1);
        for (char& c : e.tech) c = (char)std::tolower((unsigned char)c);
        std::string flist = line.substr(t2 + 1);
        size_t p = 0;
        while (p <= flist.size()) {
            size_t c = flist.find(',', p);
            std::string f = (c == std::string::npos) ? flist.substr(p) : flist.substr(p, c - p);
            if (!f.empty()) {
                if (f[0] != '/') f = dir + f;
                e.files.push_back(f);
            }
            if (c == std::string::npos) break;
            p = c + 1;
        }
        entries.push_back(std::move(e));
    }
    return entries;
}

static inline void write_contigs_fasta(const std::string& out_path,
                                       const std::vector<std::pair<std::string, double>>& contigs,
                                       size_t min_len = 500) {
    // Sort contigs by length descending for deterministic clean output
    std::vector<size_t> order(contigs.size());
    for (size_t i = 0; i < order.size(); ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        if (contigs[a].first.size() != contigs[b].first.size())
            return contigs[a].first.size() > contigs[b].first.size();
        return contigs[a].first < contigs[b].first;
    });

    size_t kept = 0;
    for (size_t idx : order) {
        if (contigs[idx].first.size() >= min_len) ++kept;
    }
    // Safety fallback: never write an empty file if only <min_len contigs exist
    size_t eff_min = (kept > 0) ? min_len : 1;

    FILE* fp = std::fopen(out_path.c_str(), "wb");
    if (!fp) {
        std::cerr << "[StrataAsm] ERROR: cannot open output file: " << out_path << "\n";
        std::exit(1);
    }
    static char outbuf[1 << 20];
    std::setvbuf(fp, outbuf, _IOFBF, sizeof(outbuf));

    size_t cid = 0;
    uint64_t total_bp = 0;
    for (size_t idx : order) {
        const auto& seq = contigs[idx].first;
        if (seq.size() < eff_min) continue;
        ++cid;
        total_bp += seq.size();
        std::fprintf(fp, ">ctg_%zu len=%zu cov=%.2f\n", cid, seq.size(), contigs[idx].second);
        for (size_t p = 0; p < seq.size(); p += 80) {
            size_t chunk = std::min<size_t>(80, seq.size() - p);
            std::fwrite(seq.data() + p, 1, chunk, fp);
            std::fputc('\n', fp);
        }
    }
    std::fclose(fp);
    std::cerr << "[StrataAsm] Wrote " << cid << " contigs (" << (total_bp / 1e6)
              << " Mbp, min_len=" << eff_min << ") to " << out_path << "\n";
}

} // namespace strata
