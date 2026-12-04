# Klein $V_4$ Symmetry on the Double-Stranded Codon Torus

### Self-Clocking Error-Correcting DNA Archives and Zero-RNG Forensic Decomposition of SARS-CoV-2

[![Zero-RNG CI](https://github.com/Dr-Logvinovich/klein-v4-dna-archive-and-forensics/actions/workflows/ci.yml/badge.svg)](https://github.com/Dr-Logvinovich/klein-v4-dna-archive-and-forensics/actions/workflows/ci.yml)
[![Proofs](https://img.shields.io/badge/Zero--RNG%20Proofs-56%2F56%20PASS-brightgreen.svg)](#quick-verification-offline-4-seconds)
[![Parameters](https://img.shields.io/badge/Free%20Parameters-p%20%3D%200-blue.svg)](#overview)
[![License: MIT](https://img.shields.io/badge/License-MIT-teal.svg)](LICENSE)

**Authors:**
**Victor Logvinovich** ([ORCID: 0009-0007-2040-6955](https://orcid.org/0009-0007-2040-6955)) & **Jean-Claude Perez** ([ORCID: 0000-0001-6446-2042](https://orcid.org/0000-0001-6446-2042))

> **Manuscript (18 pages, 300-DPI figures, LaTeX source & compiled PDF):**
> [`manuscript/Logvinovich_Perez_Klein_V4_DNA_Archive_and_Forensics.pdf`](manuscript/Logvinovich_Perez_Klein_V4_DNA_Archive_and_Forensics.pdf) · [`LaTeX Source`](manuscript/Logvinovich_Perez_Klein_V4_DNA_Archive_and_Forensics.tex)

---

## Overview

This repository provides a **100% standalone, clean-room, strictly deterministic (Zero-RNG, $p = 0$)** Python suite implementing the Klein four-group $V_4 = \{I, T, R, S\}$ algebra simultaneously on single-nucleotide character channels $(\chi_{\mathrm{SW}}, \chi_{\mathrm{RY}}, \chi_{\mathrm{KM}})$ and adjacent triplet-pair tensors $B \in \mathbb{R}^{64 \times 64}$ over the discrete codon torus $\mathbb{T}_4^3 = (\mathbb{Z}/4\mathbb{Z})^3$.

The entire codebase consists of **four self-contained Python modules** with zero local external dependencies (`numpy` and `matplotlib` only), verified by **56/56 machine-checked algebraic and forensic assertions** (24 Pillar I + 32 Pillar II) and guaranteed bitwise-invariant across Python hash seeds (`PYTHONHASHSEED=1` vs. `42`):

* **Pillar I — Forward Bio-Information Engineering (`toric_dna_codec_benchmark.py`, `v3.4.1`):** Self-clocking, self-dual DNA archival storage (`CpG = 0`, `APOBEC3 = 0`, `MaxRun <= 2` on both Watson and Crick strands with zero bit-stuffing; **Theorem C1d** proved unimprovable because `MaxRun = 1` is algebraically impossible), exact 192-channel continuous-time Markov chain (CTMC) survival benchmarks on **20,400 live hg38 NCI GDC TCGA SNVs** (16 cohorts) and **60 Human RefSeq genes**, duplex steric-erasure doubling ($2t + e \le d_{\min} - 1$; **Theorems C3a–c**), and reference-free 96/192-channel COSMIC & TC-NER strand-bias dosimetry (**Theorem C2+**).
* **Pillar II — Inverse Viral Forensics (`covid_origin_torus_probe.py`, `v1.3.1`):** Inversion of the identical $V_4$ kernel across **25 complete NCBI Betacoronaviruses** (12 wild cave-bat sarbecoviruses, 2 pangolins, 4 SARS-1 clade genomes, 3 confirmed laboratory controls `WIV1-MA15`, `icSARS-CoV-2`, `MA15`, and 3 natural-FCS Betacoronaviruses) plus live **Human `SCNN1A` (ENaC-$\alpha$)** and **wild-type `MSH3`**. Partitions SARS-CoV-2 into **99.96% wild cave-bat sarbecovirus baseline** (refuting synthetic backbone/chimera, engineered ACE2 binding, serial passaging, and `BsaI/BsmBI` restriction-map engineering) versus a single **0.04% (12-nt) delta-function discontinuity (`PRRAR` / `CTCCTCGGCGGG` / tandem `CGG-CGG`)**, linked back to Pillar I via the **Klein $V_4$ steric-parity lock (Proposition 1)**.

---

## Quick Verification (Offline, < 4 seconds)

```bash
git clone https://github.com/Dr-Logvinovich/klein-v4-dna-archive-and-forensics.git
cd klein-v4-dna-archive-and-forensics
pip install -r requirements.txt

# 1. Instant offline verification of all 56/56 exact Zero-RNG proofs (CI default):
python3 run_all.py --self-test

# 2. Verify strict PYTHONHASHSEED determinism:
PYTHONHASHSEED=1  python3 run_all.py --self-test > /tmp/run1.log
PYTHONHASHSEED=42 python3 run_all.py --self-test > /tmp/run42.log
```

### Full Clean-Room Autonomous Reproduction (~90 seconds, Live NCBI + NCI GDC + Ensembl)

```bash
python3 run_all.py
```

This autonomously downloads and caches all 60 Human RefSeq genes, 16 NCI GDC TCGA cohorts (20,400 Ensembl hg38-verified SNVs), 25 complete NCBI Betacoronavirus genomes, and Human `SCNN1A`/`MSH3` mRNAs, reproduces every JSON ledger, Markdown report, and 300-DPI figure, and seals `MASTER_VERIFICATION_RECEIPT.json`.

---

## Pillar I Highlights: Self-Clocking Toric $V_4$ DNA Archive (`v3.4.1`)

| Live TCGA Regime (20,400 hg38 SNVs) | Ti/Tv | `Toric_Golay` (9,729 bp) vs `Std_Golay` 50/50 Int | `Toric_BCH63` (13,356 bp) vs `Std_BCH31_6` Int (Iso-DNA) | Theorem C3b Duplex Self-Gain | `TorGol` Duplex vs `StdGol` Duplex | `TorB63` Duplex vs `StdB7` Duplex |
|---|---:|---:|---:|---:|---:|---:|
| **Pan-TCGA** (12 cohorts, 18k) | 1.53 | **1.71×** | **1.00×** | 1.67× | **1.92×** | **1.02×** |
| **Benign / Indolent** (4 aging, 2.4k) | 1.88 | **1.76×** | **1.02×** | 1.68× | **2.00×** | **1.05×** |
| **CpG-Clock** (COAD + GBM + PAAD) | 2.27 | **2.29×** | **1.24×** | 1.65× | **2.65×** | **1.29×** |
| **APOBEC-4** (BLCA/CESC/BRCA/HNSC) | 1.47 | **1.88×** | **1.09×** | 1.64× | **2.08×** | **1.11×** |
| **Melanoma UV** (SKCM) | 11.20 | **4.49×** | **2.34×** | 1.67× | **5.44×** | **2.55×** |
| **Smoking Lung** (LUAD + LUSC)* | 0.56 | **1.05×** | 0.65×* | 1.67× | **1.15×** | 0.65×* |

*All ratios are conservative Fréchet lower bounds (`Toric / Std2bit_FréchetUB`) on `Prose_1167ch` with fair embedded CRC-32; `Music_Score_1167ch` confirms payload independence. \*Transversion-dominated physical boundary (`Ti/Tv = 0.56`) reported explicitly.*

![Pillar I Pareto & COSMIC Dosimeter](manuscript/figures/fig_C1_toric_codec_v3_4_1_pareto_dosimeter.png)
![Pillar I Mirror Duplex Doubling](manuscript/figures/fig_C2_toric_codec_v3_4_1_duplex_mirror.png)

---

## Pillar II Highlights: Zero-RNG Forensic Decomposition of SARS-CoV-2 (`v1.3.1`)

| Category | Forensic Finding | Exact Quantitative Proof (Zero-RNG, $p = 0$) |
|---|---|---|
| **Pro-Nature #1** | Klein $V_4$ Torus Cloud | $\cos(W_{--}, \text{BANAL-52}) = +0.8782$, $\mathrm{GC} = 37.97\%$, $\mathrm{CpG\ O/E} = 0.408$ |
| **Pro-Nature #2** | Natural Recombination Mosaic | **61 mosaic switches** across 9 wild caves vs. **2 surgical cuts** in confirmed lab chimera `WIV1-MA15` |
| **Pro-Nature #3** | Natural Human ACE2 Binding | Canonical Spike (1,273 aa) `ACE2-6 = LFQSNY` is **6/6 identical** to wild Laos `BANAL-52/103` & Pangolin `MP789` |
| **Pro-Nature #4** | `BsaI/BsmBI` Cave Inheritance | **5/5 sites** inherited from wild caves; blind 5-enzyme turnover $T = 2$ (29%) $<$ `BANAL-52` (3, 43%), `RaTG13` (5, 43%), `BbsI` (6), `EarI` (5) |
| **Pro-Nature #5** | Wild Purifying Selection | `ORF1ab/Spike` $N/S = 25/287\,(0.087)$ and $6/111\,(0.054)$, `C>T/G>A = 4.71×` (matches caves) vs. serial-passaged `MA15` (`2.500/2.000`) |
| **Pro-Nature #6** | Natural BetaCoV FCS | **3/3** non-sarbeco Betacoronaviruses (`MERS`, `HKU1`, `OC43`) evolved natural S1/S2 furin sites |
| **Anomaly #1** | Unique Sarbeco `PRRAR` FCS | **0/18** wild sarbecoviruses carry S1/S2 FCS; **0** exact 12/12 or 11/12 donors in $\sim 1.5\text{ Mbp}$; **0 bp** ancestral `BANAL-52` RNA hairpin |
| **Anomaly #2** | Tandem `CGG-CGG` & Skyscraper | **0/40** `CGG` outside `PRRAR` ($P_{\mathrm{hyp}} = 1/\binom{42}{2} = 1.16 \times 10^{-3}$; Wild-18 $P = 6.87 \times 10^{-5}$); **6/6** Spike skyscrapers exclusively on `PRRAR`; $+50.0\%$ GC spike at 12 nt collapses to $+1.3\%$ at 300 nt |
| **Human Mimicry** | Live ENaC-$\alpha$ & WT `MSH3` | Human `SCNN1A` shares 8/8 aa (`RRARSVAS`) at 62.5% nt identity (`CGT-CGA`, no `CGG-CGG`); WT `MSH3` lacks both `RRARSVAS` and the 19-mer (max 13/19) |

![Pillar II Forensic Atlas](manuscript/figures/fig_V1_covid_origin_audit.png)
![Pillar II Deep Forensics](manuscript/figures/fig_V2_deep_forensics.png)
![Pillar II Deep Proofs](manuscript/figures/fig_V3_deep_proofs.png)
![Pillar II Cross-Sarbeco Skyscrapers & Pillar I-II Bridge](manuscript/figures/fig_V4_human_mimicry_and_toric_bridge.png)

---

## Repository Structure & SHA-256 Verification Ledger

```text
klein-v4-dna-archive-and-forensics/
├── .github/workflows/ci.yml              # GitHub Actions CI: 56/56 proofs + PYTHONHASHSEED invariance
├── toric_v4_core.py                      # v1.0.0 — Shared Klein V_4 codon-torus & live data kernel
├── toric_dna_codec_benchmark.py          # v3.4.1 — Pillar I DNA Archive & Mirror Duplex engine (24/24)
├── covid_origin_torus_probe.py           # v1.3.1 — Pillar II SARS-CoV-2 Forensic Audit engine (32/32)
├── run_all.py                            # v1.0.0 — Unified clean-room runner & receipt sealer (56/56)
├── requirements.txt                      # numpy, matplotlib
├── CITATION.cff                          # Machine-readable citation metadata
├── LICENSE                               # MIT License
└── manuscript/
    ├── Logvinovich_Perez_Klein_V4_DNA_Archive_and_Forensics.tex
    ├── Logvinovich_Perez_Klein_V4_DNA_Archive_and_Forensics.pdf
    └── figures/                          # All 6 archived 300-DPI publication figures
```

| Artifact / Module | Version / Scope | SHA-256 Prefix (First 24 Hex) |
|---|---|---|
| `toric_v4_core.py` | v1.0.0 (Shared Klein $V_4$ Kernel) | `fcf306f7ce69c8000b51c64d` |
| `toric_dna_codec_benchmark.py` | v3.4.1 (24/24 PASS; 20,400 SNVs, 60 genes) | `a155c67c75d97a64cb7dc73c` |
| `covid_origin_torus_probe.py` | v1.3.1 (32/32 PASS; 25 CoVs + ENaC/MSH3) | `d56ac67b6c355ccfee7b0a6c` |
| `run_all.py` | v1.0.0 (Unified 56/56 Clean-Room Launcher) | `b05609d59b8e55cffd345731` |
| `toric_codec_v3_4_1_results.json` | Pillar I Full Zero-RNG JSON Ledger | `d8bf6eae78f81bfbef805d05` |
| `covid_origin_v1_3_1_results.json` | Pillar II Full Zero-RNG JSON Ledger | `c0b5580539412fc4bffa6721` |
| `fig_C1_toric_codec_v3_4_1_pareto_dosimeter.png` | 300 DPI (Pillar I Pareto & Dosimeter) | `1a1806bb7fa619904ca5db78` |
| `fig_C2_toric_codec_v3_4_1_duplex_mirror.png` | 300 DPI (Mirror Duplex Doubling) | `fabfdfa62f8507f97bea424f` |
| `fig_V1_covid_origin_audit.png` | 300 DPI (Pillar II 25-Genome Atlas) | `4c96e7f56fff9b2373d71f67` |
| `fig_V2_deep_forensics.png` | 300 DPI (Lineage / CGG / Branch Selection) | `27aa76de557bc81f4abdddc6` |
| `fig_V3_deep_proofs.png` | 300 DPI (Radius / Strand Bias / Turnover) | `26a4808f6ecf1fd7e1e1126c` |
| `fig_V4_human_mimicry_and_toric_bridge.png` | 300 DPI (Cross-Sarbeco & Pillar I–II Bridge) | `1959dc79e6b50f6a0ac91010` |

---

## Citation

```bibtex
@misc{LogvinovichPerez2026KleinV4,
  author       = {Logvinovich, Victor and Perez, Jean-Claude},
  title        = {Klein V4 Symmetry on the Double-Stranded Codon Torus: Self-Clocking Error-Correcting DNA Archives and Zero-RNG Forensic Decomposition of SARS-CoV-2},
  year         = {2026},
  month        = dec,
  url          = {https://github.com/Dr-Logvinovich/klein-v4-dna-archive-and-forensics}
}
```
