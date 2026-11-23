# StrataAsm (v0.1.0)

**StrataAsm** is an original, standalone C++20 CPU metagenome assembler built with zero external library dependencies (standard C++20 and POSIX only; no zlib headers or external bioinformatics libraries). It supports **Illumina paired-end/single-end short reads** (`tech=illumina`), **Oxford Nanopore long reads** (`tech=ont`), and **PacBio HiFi long reads** (`tech=hifi`) via two specialized engines compiled into one binary (`strata_asm`). No GPU is used.

---

## 1. Architecture & Algorithms

### 1.1 I/O & Manifest Handling (`src/common.hpp`, `src/main.cpp`)
- Parses `manifest.tsv` (`sample`, `tech`, `files`, relative to the manifest directory), supporting multiple lanes/files per row and multiple rows.
- Transparently reads plain and gzip-compressed FASTQ/FASTA files by probing gzip magic bytes (`0x1f 0x8b`) and streaming via `pipe()`/`fork()`/`execlp()` (`pigz -dc` with thread cap -> `gzip -dc` -> Python `gzip` fallback) with zero shell invocation and no zlib header dependency.
- All temporary work stays inside the current working directory (`./strata_tmp_$$`, cleaned on exit via `trap`); `/tmp` is never used.
- Emits deterministic length-sorted FASTA contigs (`>= 500 bp`, with a safety fallback to shorter contigs if no contig reaches 500 bp).

---

### 1.2 Short-Read Engine: `StrataDBG` (`src/short_read.hpp`)

Designed for uneven-abundance microbial communities with conservative correctness priority (minimizing misassemblies, duplications, and base errors while rescuing low-depth 5x genomes).

1. **Read Preprocessing & Compact 2-Bit Storage**:
   - **Exact PCR duplicate filtering**: 64 MB Bloom filter over canonicalized `(hash(R1[0..40]), hash(R2[0..40]))` suppresses PCR-amplified library chimeras and snap-back duplicates.
   - **Paired-end overlap merging & adapter dovetail trimming**: Parallel batch worker merges normal `R1`/`rc(R2)` overlaps (quality-weighted base correction in the overlap region, extending fragments up to ~280 bp) and trims 3' adapter overhangs on short-insert dovetail pairs (`prefix(R1) == suffix(rc(R2))`).
   - **N-run sanitization & tail trimming**: Trims trailing Q<=2 bases and extracts the longest clean ACGT segment (preventing `N`-runs from generating poly-A k-mer artifacts).
   - Stores cleaned sequences in a 2-bit packed `ReadStore` plus a 1-bit high-quality (`Q >= 15`) mask (~0.375 bytes/bp in RAM).

2. **Initial `k = 21` Graph Construction & Same-Pair Deduplication**:
   - **Cache-line blocked 2-bit Counting Bloom Filter (CBF)**: Both 2-bit saturating counters reside in the same 64-byte cache line (halving DRAM cache misses) to filter >99% of singleton sequencing errors in Pass 1.
   - **Same-pair k-mer deduplication**: For unmerged pairs `(R1, R2)`, an L1-resident 1024-bit stack filter prevents k-mers overlapping between R1 and R2 of a single chimeric molecule from inflating to `count = 2`.
   - **Sharded k-mer table with O(1) edge bitmasks**: 256 lock-sharded open-addressing hash tables store canonical `Kmer<W>` (fixed-width 2-bit words `W = 1..4`), coverage, read count, and an 8-bit `edges` mask (`4-bit out | 4-bit in`), enabling O(1) degree checks, parallel edge symmetrization, and 8-thread parallel unitig compaction using byte-LUT `revcomp` and O(1) rolling `(fwd, rc)` traversal.

3. **Two-Tier Low-Coverage Mercy Rescue**:
   - **Short-gap mercy (`gap <= 12` k-mers)**: Rescues high-quality `count = 1` k-mers strictly bridging dead-end solid k-mers (`out_deg == 0` -> `in_deg == 0`) with compatible flanking depths. Because a zero-overlap chimeric ligation read generates `>= k - 1 = 20` non-solid k-mers across its breakpoint, bounding `gap <= 12` mathematically rejects chimeric ligation bridges while recovering genuine >=8 bp overlaps.
   - **Paired-End Verified Mercy Bridging (`PE-Mercy`)**: After initial `k = 21` cleaning, indexes sparse 21-mers within 550 bp of low-coverage dead ends (`cov <= 15x`) and collects inward mate-pair links from unmerged pairs. Any HQ read bridging dead-end `(uL, sL)` to dead-end `(uR, sR)` is sealed strictly 1-to-1 iff confirmed by at least one *independent* mate pair (`pair != bridging read`).

4. **Iterative Multi-k Progression (`k = 21 -> 31 -> 63 -> 109`, plus `127` when `p90_len >= 175`)**:
   - Indexes cleaned `k_prev` unitigs in a compact 16-byte/entry 96-bit-fingerprint sharded index (`PrevKmerIndex`, freed immediately before unitig compaction to limit peak RAM).
   - Propagates all `k_next`-mers from cleaned `k_prev` unitigs (preserving base-level coverage so 5x genomes survive high `k`), and adds read-bridging `k_next`-mers whose constituent `k_prev`-mers all exist in the cleaned `k_prev` graph without rejecting repeat-boundary coverage ratios.

5. **Abundance-Aware, Repeat-Preserving Graph Cleaning**:
   - **Local tip clipping**: Clips dead-end unitigs only when locally weaker than sibling branches at the same junction.
   - **Repeat-preserving bubble popping**: During intermediate `k < k_max`, pops only asymmetric sequencing-error bubbles (`cov_drop <= max(2.5, 0.25 * cov_keep)`), preserving distinguishing SNPs across multi-copy paralogous repeats and closely related species (e.g., *E. coli* / *Salmonella*). At `k_max`, balanced single-SNP bubbles are popped only if isolated (`in_deg(u) <= 1 && out_deg(v) <= 1`, `identity >= 0.985`, `|len1 - len2| <= 2`).
   - **Weak chimeric cross-link pruning**: Removes short low-depth bridges (`cov < 8.0`, `< 0.12 * min_flank_cov`, `<= max(3.5, 0.06 * min_flank_cov)`) between high-coverage (`>= 10x`) flanks.

6. **Conservative Repeat Resolution & Contig Post-Processing**:
   - **Ultra-conservative paired-end simple repeat resolution**: At `k_max`, resolves strictly 2-in/2-out repeats (`<= 550 bp`) only when inward mate links have zero conflicting cross-pairs (`wAD == 0 && wCB == 0`), strong support (`>= 3` on both paths or `>= 6`/`>= 2`), and compatible flank coverages (within `2.5x`).
   - **Junction overlap trimming**: Trims shared `(k - 1)` junction overlaps from unique incoming/outgoing ends (never shrinking a `>= 500 bp` contig below 500 bp) and removes circular wrap-around overlaps to keep duplication ratio near `1.000`.
   - **Reference-free snap-back hairpin trimmer**: Detects and clips 22–300 bp inverted foldback prefixes/suffixes (`>= 85%` self-reverse-complement identity against adjacent body) produced by Illumina library-prep snap-back artifacts.

---

### 1.3 Long-Read Engine: `StrataMDBG` (`src/long_read.hpp`)

Designed for accurate and scalable assembly of ONT (R10.4.1 / recent chemistry, up to 16+ Gbp) and PacBio HiFi metagenomes with uneven species abundances.

1. **Parallel Ingestion, Universal HPC Minimizers & Digital Normalization**:
   - Compresses homopolymers on the fly and extracts universal (FracMinHash-style) canonical HPC 17-mers (`l = 17`, `d = 0.006`, average spacing ~225 raw bp) across all worker threads, recording both exact raw start position and raw homopolymer-expanded span `raw_len` for base-exact reverse-complement coordinate mapping.
   - **Single-minimizer abundance-preserving digital normalization (`SingleMiniDigiNorm`)**: Uses a 64 MB 8-bit count-min sketch over single universal minimizers (robust to ONT errors, unlike minimizer pairs) keeping a read iff `>= 45%` of its minimizers are below `cap` (`85x` ONT / `75x` HiFi, `+15` bonus for reads `>= 12 kb`). Retains 100% of low/moderate-abundance species (`5x–60x`) while capping dominant `200x–800x` species cleanly so 16 Gbp datasets stay compact (~2-bit packed `LongReadStore`).

2. **Chimera Splitting & Self-Calibrating 2-Pass Minimizer-Space Error Correction**:
   - Builds an inverted index of universal minimizers (postings capped at 600, stride-sampled during recruitment for bounded time even in 7-copy rRNA operons).
   - Recruits collinear minimizer chains (`>= 4` anchors, strain-matched top similarity band) in parallel across threads.
   - **Chimera splitting**: Flags large unaligned overhangs (`> 1000 bp` HiFi, `> 1350 bp` ONT) and splits a read only where spanning proper-overlap coverage drops to `0` with strong reciprocal or heavy clip support (`clip_l >= 2 && clip_r >= 2` or `tot_clip >= 5`), excising `±200 bp` around the breakpoint without splitting true repeat-spanning reads.
   - **Inter-anchor consensus correction**: Identifies solid skeleton anchors along each clean segment and resolves intermediate minimizer tuples by majority voting (falling back to positional consensus when noisy).
   - **Self-calibrating Pass 2**: Measures mean top-overlap match fraction during Pass 1 (~0.998 on HiFi vs ~0.83–0.93 on ONT). When `!is_hifi && avg_match_frac < 0.965`, runs a fast second minimizer-space correction pass to clean residual ONT minimizer errors before graph construction.

3. **Iterative Multi-k Minimizer-Space de Bruijn Graph (Multi-k MDBG)**:
   - Runs progressive `k_m` schedule `{4, 6, 9, 14, 22, 35, 55}` (extending to `75` if `p75_m >= 85`, capped dynamically by read minimizer length).
   - At `k_m = 4`: extracts solid 4-mers (`count >= 2`) plus dead-end mercy rescue.
   - At each `k_prev -> k_next`: propagates cleaned `mUnitigs`, adds read-bridging `k_next`-mers supported by cleaned `k_prev` unitigs with abundance-aware bridge filtering, extracts circular chromosomes/plasmids cleanly, and cleans tips, bubbles, and weak chimeric cross-links.
   - **Low-coverage contig banking**: Before advancing `k_prev -> k_next`, banks cleaned `mUnitigs` shorter than `k_next` (`est_bp >= 450`, `cov >= 1.5`) and re-includes only those with `< 30%` minimizer overlap against final `k_max` contigs.
   - Trims shared `(k_max - 1)` junction overlaps at unresolved branches and wrap-around repeats on circular contigs.

4. **Base-Space Reconstruction, Context-Padded Consensus Polishing & Deduplication**:
   - Maps kept raw reads back to final `mContigs` in minimizer space and reconstructs base-space draft sequences using median-length direct anchor spans (with exact `raw_len`-adjusted RC coordinates).
   - **Minimizer-anchored context-padded banded NW polishing**: Cuts each contig strictly at HPC minimizer boundaries (~450–900 bp windows, guaranteed never to bisect a homopolymer run) and flanks every window with `±16 bp` of anchored template context. Runs parallel semi-global banded affine-gap Needleman-Wunsch alignment (`1` round HiFi, up to `3` rounds ONT with early convergence exit, zero-allocation thread-local workspace, capped at `15`/`21` reads/window) with **exact per-read left-normalization of homopolymer indels**. Tracks updated core coordinates `[core_s, core_e)` across rounds so adjacent windows form an exact partition of unity with zero boundary seam artifacts. Uses a low-coverage (`< 7` reads) margin fallback to maximize polishing depth on 5x genomes.
   - **Post-polish deduplication**: Drops redundant shorter contigs (`>= 78%` 19-mer seed containment in longer contigs) and trims any residual `>= 400 bp` overlapping ends.

---

## 2. Research References

- **MEGAHIT**: Li, D. et al. (2015), *MEGAHIT: an ultra-fast single-node solution for large and complex metagenomics assembly via succinct de Bruijn graph*, Bioinformatics 31(10):1674–1676 (iterative multi-k DBG, mercy k-mers, local abundance cleaning).
- **IDBA-UD**: Peng, Y. et al. (2012), *IDBA-UD: a de novo assembler for single-cell and metagenomic sequencing data with highly uneven depth*, Bioinformatics 28(11):1420–1428 (iterative multi-k unitig propagation).
- **metaSPAdes**: Nurk, S. et al. (2017), *metaSPAdes: a new versatile metagenomic assembler*, Genome Research 27(5):824–834 (repeat-preserving graph simplification and uneven-coverage handling).
- **mdBG / metaMDBG / nanoMDBG**: Ekim, B. et al. (2021), *Minimizer-space de Bruijn graphs*, Cell Systems; Benoit, G. et al. (2024), *Genome-scale metagenome assembly with metaMDBG*, Nature Biotechnology; Benoit, G. et al. (2025), *nanoMDBG* (homopolymer-compressed universal minimizer-space multi-k DBG and minimizer-space error correction for HiFi and ONT).
- **myloasm**: Shaw, J., Marin, M.G., Li, H. (2025), *High-resolution metagenome assembly for modern long reads* (differential-abundance awareness and strain preservation in noisy ONT metagenomics).
- **Digital normalization**: Brown, C.T. et al. (2012), *A reference-free algorithm for computational normalization of shotgun sequencing data* (abundance-preserving downsampling of ultra-deep reads).
- **Racon**: Vaser, R. et al. (2017), *Fast and accurate de novo genome assembly from long uncorrected reads*, Genome Research (windowed rapid consensus polishing).

---

## 3. Development & Verification Commands

Build and clean-room execution (8 CPU threads):
```bash
# Clean-room rebuild (exact harness workflow)
./assemble/build.sh

# Run on supplied dev/mini dataset
/usr/bin/time -v ./assemble/run.sh ../dev/mini/manifest.tsv out/mini.fa 8

# Run on local synthetic validation sets (generated outside assemble/ from ../dev/mini/refs/*.fna)
/usr/bin/time -v ./assemble/run.sh sim_data/manifest_ill.tsv out/ill.fa 8
/usr/bin/time -v ./assemble/run.sh sim_data/manifest_hifi.tsv out/hifi.fa 8
/usr/bin/time -v ./assemble/run.sh sim_data/manifest_ont.tsv out/ont.fa 8
/usr/bin/time -v ./assemble/run.sh sim_data/manifest_ont_noisy.tsv out/ont_noisy.fa 8
/usr/bin/time -v ./assemble/run.sh sim_data/manifest_ill_lg.tsv out/ill_lg.fa 8
/usr/bin/time -v ./assemble/run.sh sim_data/manifest_ont_lg.tsv out/ont_lg.fa 8

# Local MetaQUAST-like evaluation (custom seed-and-chain evaluator outside assemble/)
./local_eval <contigs.fa> 8 ../dev/mini/refs/*.fna
```

---

## 4. Measured Development Results

Because MetaQUAST is absent from the sandbox, all accuracy metrics below were measured with a custom C++20 local evaluator (`local_eval`, kept outside `assemble/`) implementing the exact `score.py` bounded-product formula (`--min-contig 500`, `--min-identity 90`, unique primary mapping, extensive misassemblies `> 1000 bp` / interspecies / inversions). All runs used 8 CPU threads on AMD EPYC 7543 (CPU-only).

| Dataset (Source) | Tech | Input Size | Wall Time (8T) | Peak RSS | Contigs (`>=500bp`) | Genome Frac | Misasm (/Mbp) | Dup Ratio | Err / 100kb | Median NGA50 | Local `asm_accuracy` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`dev/mini`** (supplied real D6300 subsampled, ~3–7x phys. + 2 euk) | `illumina` | 0.20 Gbp | 32.5 s | 4.21 GB | 16,918 | 54.00% | 31 (1.85) | 1.0035 | 18.3 | 981 bp | **0.4505** |
| `sim_ill` (local sim from dev refs, 5x–60x uneven PE 2x150) | `illumina` | 0.84 Gbp | 84.0 s | 4.24 GB | 3,843 | 96.01% | 1 (0.03) | 1.0007 | 2.0 | 42.0 kbp | **0.9553** |
| `sim_ill_lg` (local sim from dev refs, 10x–150x scale test) | `illumina` | 2.53 Gbp | 226.6 s | 6.54 GB | 1,034 | 98.11% | 0 (0.00) | 1.0005 | 0.2 | 68.1 kbp | **0.9805** |
| `sim_hifi` (local sim from dev refs, 5x–60x uneven, 0.2% err) | `hifi` | 0.84 Gbp | 20.9 s | 0.72 GB | 47 | 99.25% | 0 (0.00) | 1.0003 | 2.3 | 1.37 Mbp | **0.9911** |
| `sim_ont` (local sim from dev refs, 5x–60x, 1.5% err, 1% chim) | `ont` | 0.84 Gbp | 48.1 s | 0.75 GB | 149 | 98.29% | 1 (0.03) | 1.0042 | 31.1 | 515 kbp | **0.9617** |
| `sim_ont_lg` (local sim from dev refs, 5x–400x skew, 1.5% err, 1.5% chim) | `ont` | 4.54 Gbp | 97.8 s | 1.53 GB | 180 | 98.10% | 0 (0.00) | 1.0031 | 24.9 | 475 kbp | **0.9668** |
| `sim_ont_noisy` (local sim from dev refs, 5x–150x, 3% err, 2% chim) | `ont` | 1.26 Gbp | 56.1 s | 0.95 GB | 561 | 94.38% | 4 (0.13) | 1.0217 | 136.3 | 74.1 kbp | **0.8557** |

### Tradeoffs & Known Limits
- **Conservative vs. aggressive low-coverage short-read bridging**: On the very shallow real `dev/mini` sample (~3x–7x physical fragment coverage with ~0.2–0.3% real ligation chimeras and ~13% adapter read-through), unbounded single-read mercy rescue raised genome fraction to 70.0% but introduced 132 interspecies chimeras (`asm_accuracy = 0.3502`). Restricting unverified mercy to `gap <= 12` k-mers plus `PE-Mercy` reduced misassemblies by 6.6x (to 31, `1.85/Mbp`) and raised `asm_accuracy` to `0.4505` on `dev/mini`, while recovering `96.0%–98.1%` genome fraction with `0–1` misassemblies (`asm_accuracy = 0.9553–0.9805`) on deeper `5x–150x` paired-end libraries (`sim_ill`, `sim_ill_lg`).
- **Extreme-noise ONT at 5x depth**: On synthetic 3%-error ONT (`sim_ont_noisy`), the lowest-abundance 5x genome (*B. subtilis*) recovered 77.2% (vs. 90.4% at 1.5% ONT error and 96.5% on HiFi) and carried most of the residual polishing indels where local depth dropped to 2x–3x. On realistic modern ONT chemistry (~1–2% error) and HiFi, both genome fraction and polished consensus accuracy are high (`96.2%–99.1%`).
- **Short-read RAM scaling**: Peak RAM scales primarily with unique solid k-mers across the community (~4.2 GB for 31 Mbp unique genomes, ~6.5 GB at 2.53 Gbp; ~12–16 GB projected for 23-genome ~80–100 Mbp communities), well within the 64 GiB envelope.
- **No scaffolding across gaps with `N`s**: To keep misassemblies near zero and preserve base accuracy, `StrataAsm` emits gapless contigs and never bridges unresolved repeats without direct read or unambiguous 2-in/2-out paired-end support.
