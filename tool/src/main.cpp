#include "common.hpp"
#include "short_read.hpp"
#include "long_read.hpp"

int main(int argc, char** argv) {
    std::string manifest_path;
    std::string out_path;
    std::string tmp_dir = ".";
    int threads = 8;

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--manifest" && i + 1 < argc) manifest_path = argv[++i];
        else if (arg == "--out" && i + 1 < argc) out_path = argv[++i];
        else if (arg == "--threads" && i + 1 < argc) threads = std::max(1, std::atoi(argv[++i]));
        else if (arg == "--tmp" && i + 1 < argc) tmp_dir = argv[++i];
    }

    if (manifest_path.empty() || out_path.empty()) {
        std::cerr << "Usage: strata_asm --manifest <manifest.tsv> --out <out.fa> [--threads N] [--tmp DIR]\n";
        return 1;
    }
    strata::global_threads() = threads;

    auto entries = strata::parse_manifest(manifest_path);
    if (entries.empty()) {
        std::cerr << "[StrataAsm] ERROR: empty manifest: " << manifest_path << "\n";
        return 1;
    }

    std::vector<strata::ManifestEntry> ill_entries, ont_entries, hifi_entries;
    for (auto& e : entries) {
        if (e.tech == "illumina") ill_entries.push_back(std::move(e));
        else if (e.tech == "ont") ont_entries.push_back(std::move(e));
        else if (e.tech == "hifi") hifi_entries.push_back(std::move(e));
        else {
            std::cerr << "[StrataAsm] WARNING: unknown tech '" << e.tech << "', treating as ont\n";
            ont_entries.push_back(std::move(e));
        }
    }

    std::cerr << "[StrataAsm] Starting assembly (threads=" << threads
              << ", illumina=" << ill_entries.size()
              << ", ont=" << ont_entries.size()
              << ", hifi=" << hifi_entries.size() << ")\n";

    std::vector<std::pair<std::string, double>> contigs;
    if (!hifi_entries.empty()) {
        contigs = strata::lr::assemble_long_reads(hifi_entries, /*is_hifi=*/true, threads);
    } else if (!ont_entries.empty()) {
        contigs = strata::lr::assemble_long_reads(ont_entries, /*is_hifi=*/false, threads);
    } else if (!ill_entries.empty()) {
        contigs = strata::sr::assemble_short_reads(ill_entries, threads);
    }

    strata::write_contigs_fasta(out_path, contigs, 500);
    return 0;
}
