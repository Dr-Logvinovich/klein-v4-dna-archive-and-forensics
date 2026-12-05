# Klein V₄ Symmetry on the Double-Stranded Codon Torus

### Self-Clocking Error-Correcting DNA Archives, Zero-RNG Forensic Decomposition of SARS-CoV-2 & Interactive 3D Browser Studio

[![Zero-RNG CI](https://github.com/Dr-Logvinovich/klein-v4-dna-archive-and-forensics/actions/workflows/ci.yml/badge.svg)](https://github.com/Dr-Logvinovich/klein-v4-dna-archive-and-forensics/actions/workflows/ci.yml)
[![Python Zero-RNG Proofs](https://img.shields.io/badge/Python%20Proofs-56%2F56%20PASS-brightgreen.svg)](#quick-verification-offline-under-4-seconds)
[![3D Browser Studio Proofs](https://img.shields.io/badge/3D%20Studio%20v2.3-15%2F15%20PASS-06b6d4.svg)](#interactive-3d-browser-studio-klein-v4-torus-theorem-studio-v23)
[![Launch 3D Studio](https://img.shields.io/badge/Launch%203D%20Studio-GitHub%20Pages-ec4899.svg)](https://dr-logvinovich.github.io/klein-v4-dna-archive-and-forensics/klein_v4_torus_theorem_studio_v2_3.html)
[![Zenodo Archive](https://img.shields.io/badge/Zenodo-24833761-1f6feb.svg)](https://zenodo.org/records/24833761)
[![Free Parameters](https://img.shields.io/badge/Free%20Parameters-p%20%3D%200-blue.svg)](#1-unified-mathematical-kernel-the-klein-v4-codon-torus)
[![Hash-Seed Determinism](https://img.shields.io/badge/PYTHONHASHSEED-Bitwise%20Invariant-success.svg)](#quick-verification-offline-under-4-seconds)
[![License: MIT](https://img.shields.io/badge/License-MIT-teal.svg)](CITATION.cff)

**Authors:**  
**Victor Logvinovich** ([ORCID: 0009-0007-2040-6955](https://orcid.org/0009-0007-2040-6955)) — *Master of Physical and Mathematical Sciences, Researcher in Pedagogical Sciences (Mathematics), Kobrin, Belarus*  
**Jean-Claude Perez** ([ORCID: 0000-0001-6446-2042](https://orcid.org/0000-0001-6446-2042)) — *PhD in Mathematics and Computer Science, Retired IBM AI European Research Centre, Montpellier; Luc Montagnier Foundation*

> **Quick Navigation:** [Executive Summary](#executive-summary) · [Interactive 3D Studio v2.3](#interactive-3d-browser-studio-klein-v4-torus-theorem-studio-v23) · [Quick Verification](#quick-verification-offline-under-4-seconds) · [Klein V₄ Kernel](#1-unified-mathematical-kernel-the-klein-v4-codon-torus) · [Pillar I: DNA Archive](#2-pillar-i-self-clocking-toric-v4-dna-archive--duplex-mirror-engine-v341) · [Pillar II: SARS-CoV-2 Forensics](#3-pillar-ii-zero-rng-forensic-decomposition-of-sars-cov-2-v131) · [Unification & Firewall](#4-dual-unification-bridge-anti-overclaim-firewall--falsifiable-roadmap) · [Live Logs & SHA-256 Ledger](#5-live-artifacts-repository-structure--sha-256-ledger)

---

## Executive Summary

**Zero random numbers. Zero fitted parameters (`p = 0`). Zero external local dependencies. 56/56 Python CI proofs + 15/15 browser Zero-RNG proofs (`71/71` total machine-checked assertions).**

This repository unifies **forward bio-information engineering** (ultra-durable, self-clocking DNA data storage), **inverse viral forensic genomics** (complete zero-parameter decomposition of SARS-CoV-2), and a **zero-dependency interactive 3D browser observatory** under a single discrete symmetry: the **Klein four-group** $`V_4 = \{I, T, R, S\} \cong (\mathbb{Z}/2\mathbb{Z})^2`$ acting simultaneously on single-nucleotide character channels $`(\chi_{\mathrm{SW}}, \chi_{\mathrm{RY}}, \chi_{\mathrm{KM}})`$ and adjacent triplet-pair tensors $`B \in \mathbb{R}^{64 \times 64}`$ over the discrete codon torus $`\mathbb{T}_4^3 = (\mathbb{Z}/4\mathbb{Z})^3`$.

Every theorem, empirical benchmark across **20,400 live hg38 NCI GDC TCGA somatic mutations**, **60 Human RefSeq genes**, **25 complete NCBI Betacoronaviruses**, and live **Human `SCNN1A` (ENaC-α) / wild-type `MSH3`**, plus all six 300-DPI figures, is autonomously reproduced from scratch by four self-contained Python modules (`toric_v4_core.py`, `toric_dna_codec_benchmark.py`, `covid_origin_torus_probe.py`, `run_all.py`) — and can be interactively audited in real time in any web browser via the standalone single-file HTML5 studio **`klein_v4_torus_theorem_studio_v2_3.html`**.

### What This Repository Proves

| Component | Engine & Version | Machine-Checked Proofs | Core Quantitative Result |
|---|---|---:|---|
| **Pillar I (Forward Engineering)** | `toric_dna_codec_benchmark.py` (`v3.4.1`) | **24 / 24 PASS** | Proves unimprovable self-dual DNA armor (`CpG = 0`, `APOBEC3 = 0`, `MaxRun ≤ 2` on **both** Watson & Crick strands, zero bit-stuffing; `MaxRun = 1` proved impossible). Beats 50/50 interleaved `Std2bit_Golay23` across **6/6 TCGA regimes** (up to **4.49×** SS / **5.44×** duplex), dominates iso-DNA `t = 7` `Std2bit_BCH31_6` across **5/6 regimes** (up to **2.34×** SS / **2.55×** duplex), doubles Golay[23,12,7] tolerance to $`2t + e \le 6`$ at **zero extra DNA** (**1.64×–1.68×** gain), and delivers reference-free 96/192-ch COSMIC & TC-NER strand-bias dosimetry. |
| **Pillar II (Inverse Forensics)** | `covid_origin_torus_probe.py` (`v1.3.1`) | **32 / 32 PASS** | Partitions SARS-CoV-2 cleanly into **99.96% wild cave-bat sarbecovirus baseline** — refuting synthetic backbone, known-donor chimera, engineered ACE2 binding, serial passaging, and `BsaI/BsmBI` restriction-map engineering — versus a single **0.04% (12-nt) delta-function discontinuity (`PRRAR` / `CTCCTCGGCGGG` / sole in-frame tandem `CGG-CGG`)**, linked back to Pillar I via the **Klein V₄ steric-parity lock (Proposition 1)**. |
| **Interactive 3D Browser Studio** | [`klein_v4_torus_theorem_studio_v2_3.html`](klein_v4_torus_theorem_studio_v2_3.html) (`v2.3`) | **15 / 15 PASS** | Standalone single-file HTML5 Canvas 3D morphing observatory (zero frameworks, zero external CDNs, works 100% offline) implementing FIPS 180-4 SHA-256, IEEE CRC-32, Perfect Golay[23,12,7] (`2t+e ≤ 6`), Viterbi C1d (`RC(L)=L`), 64-codon Synonymous mRNA Compiler (`100.0%` AA lock), live `64×64` Klein V₄ + Theorem D13 heatmaps, **live NCBI RefSeq / EBI ENA CORS full-genome auditing**, **Red-Team Block-0 Tv injector (`e=6` vs `e=7`)**, **4-Act Shock Demo**, and **1280×720 cinema video recorder**. |

### Direct Links to Sealed Clean-Room Outputs in This Repo

- **Interactive 3D Studio (Browser):** [`klein_v4_torus_theorem_studio_v2_3.html`](klein_v4_torus_theorem_studio_v2_3.html) · [▶ Launch Live via GitHub Pages](https://dr-logvinovich.github.io/klein-v4-dna-archive-and-forensics/klein_v4_torus_theorem_studio_v2_3.html) · [Zenodo Record `24833761`](https://zenodo.org/records/24833761)
- **Pillar I Outputs:** [`TORIC_CODEC_v3_4_1_REPORT.md`](results_codec/TORIC_CODEC_v3_4_1_REPORT.md) · [`TORIC_CODEC_FULL_RUN_LOG.txt`](results_codec/TORIC_CODEC_FULL_RUN_LOG.txt) · [`toric_codec_v3_4_1_results.json`](results_codec/toric_codec_v3_4_1_results.json) · [`toric_codec_verification_receipt.json`](results_codec/toric_codec_verification_receipt.json)
- **Pillar II Outputs:** [`COVID_ORIGIN_MASTER_REPORT.md`](results_covid_origin/COVID_ORIGIN_MASTER_REPORT.md) · [`COVID_ORIGIN_FULL_RUN_LOG.txt`](results_covid_origin/COVID_ORIGIN_FULL_RUN_LOG.txt) · [`covid_origin_v1_3_1_results.json`](results_covid_origin/covid_origin_v1_3_1_results.json) · [`covid_origin_verification_receipt.json`](results_covid_origin/covid_origin_verification_receipt.json)

---

## Interactive 3D Browser Studio: Klein V₄ Torus Theorem Studio (`v2.3`)

![Klein V4 Torus Theorem Studio v2.3](scren_klein.png)

**`klein_v4_torus_theorem_studio_v2_3.html`** is a complete, zero-dependency, single-file HTML5/Canvas 3D laboratory (`192 KB`, zero external scripts, zero WebGL shaders required, runs directly from `file://` or GitHub Pages). Every calculation executes live in pure deterministic JavaScript (`Zero-RNG`, `p = 0`) and maps DNA sequences onto the 3D Klein V₄ torus:

- **Major circle ($`\theta`$) = Steric `RY` channel** (`A/G` purines vs. `C/T` pyrimidines — strictly transition-invariant).
- **Minor tube ($`\phi`$) = H-bond `SW` channel** (`G/C` strong vs. `A/T` weak — where transitions whirl without flipping payload bits).
- **Radial spikes ($`\Delta r`$) = Biochemical & forensic anomalies** (`CpG` crimson, `APOBEC3` orange, `Hom3+` yellow, `Ti` amber, `Tv` violet, `12-nt PRRAR` magenta skyscraper).

### Three Interactive Modes Inside the Studio

1. **Pillar I — DNA Armor (`C1d–C3b`) & Red-Team Duplex Lab:**
   - **Arbitrary UTF-8 Payload Compiler:** Type any text and watch the 3D torus morph live across 5 stages: `0. Raw 2-bit Gray+Golay` → `1. Thm C1a RY-Decoupling` → `2. Thm C1d Self-Dual Armor (15-SCC, RC(L)=L)` → `3. Thm C2+ Interactive Stress & COSMIC Dosimeter` → `4. Thm C3a–b Crick Auto-Flip & Duplex 6-Tv Doubling`.
   - **Live Transition Storm Slider (`0% → 60%`) & Stress Presets:** Switch between `⚡ Ti Storm`, `⏳ Aging C>T`, `☀ UV (CC>TT)`, and `🧬 ABE (A>G)`, plus 1-click **Crick (`-`) Strand Flip**. Watch points whirl around the SW minor tube while the RY payload channel stays 100% locked (`0` bit errors, exact reference-free $`x_0`$ reconstruction).
   - **Interactive Red-Team Block-0 Tv Injector (Stage 4):** Independently inject `0..6` Watson and `0..6` Crick transversions into Golay Block 0 (`0 Tv`, `6 Tv Limit ✓`, `7 Tv Break!`) with a live **Golay[23,12,7] 23-bp Block Integrity Micro-Map**. At `4W + 2C = 6 Tv`, single-strand Golay (`t = 3`) fails as proved while Duplex (`2t + e ≤ 6`) recovers 100%; at `4W + 3C = 7 Tv`, the decoder hits the exact sharpness bound $`e > d - 1 = 6`$.
2. **Pillar II — Synonymous 64-Codon mRNA Compiler (`100.0%` Protein Lock):**
   - **Built-in RefSeq Presets & Custom FASTA/RNA Input:** Optimize `Human TP53 Core DBD` (`NM_000546`), `eGFP Reporter Core`, `SARS-CoV-2 Spike S1/S2 PRRAR` (`NC_045512.2`), `HIV-1 HXB2 Gag p24` (`K03455.1`), or paste/drop any `.fasta`/`.fa`/`.fna` file (multi-line FASTA headers `>` are stripped automatically and RNA `U → T` is frame-locked).
   - **Live Official NCBI RefSeq / EBI ENA CORS Fetch:** Pull real genes live from US NIH NCBI (`NM_000546.6`, `NM_000518.5`, `NC_045512.2`, `K03455.1`, or any custom accession) directly into the browser, then compare `WT` → `Thm S1 (ZAP Shield: Global Min CpG)` → `Thm S2 (Full Toric mRNA Armor)` with codon-by-codon diff chips and live KPI percentage delta badges (`Stage 0 → Current`).
3. **Pillar III — SARS-CoV-2 vs. BANAL-52 & Crick (`-`) Mirror Trap:**
   - **3D Morph of the 0.04% Skyscraper:** Morph directly from wild Laos cave `BANAL-52` (`MZ937000.1`, 168 bp, smooth 37.3% GC torus, 0 Spike skyscrapers, `0/40 CGG`) to `SARS-CoV-2` (`NC_045512.2`, 180 bp, `12-nt CTCCTCGGCGGG` skyscraper, `83.3% GC`, `2 CpG`, `CGG-CGG`, $`P = 1/\binom{42}{2} = 1.16 \times 10^{-3}`$) and then flip to the **Crick (`-`) Mirror Trap** (`+CCT CGG CGG GCA CGT` [`+PRRAR`] ⟺ `-TAC GTG CCC GCC GAG GAG` [`-YVPAEE`], `16/21` global BLAST hits on `(-)`).
   - **Live Full-Genome (~60 kb) NCBI Verification:** Click **`🌐 LIVE FETCH NC_045512.2 + MZ937000.1 FROM NCBI`** (or `RaTG13 MN996532.2`) to download both complete ~30 kb genomes directly from NIH NCBI via CORS, compute full-genome 12-mer skyscraper counts, Spike `CGG` outside/inside ratios, sliding 12-mer GC% sparkline, and FIPS 180-4 SHA-256 verification right in the browser.

### Embedded 15/15 Browser Zero-RNG Proof Suite (`SELF-TEST 15/15 PASS`)

Every page load runs 15 synchronous algebraic, cryptographic, coding-theory, and sequence-integrity proofs (click the green **`SELF-TEST 15/15 PASS`** badge in the top bar to inspect all results):

| # | Proof Module | Exact Verified Invariant |
|---:|---|---|
| **1–2** | FIPS 180-4 SHA-256 & IEEE CRC-32 | `sha256("abc") = ba7816bf...20015ad` · `crc32("123456789") = 0xCBF43926` |
| **3** | Perfect Binary Golay[23,12,7] | `2048/2048` syndrome LUT · exact `t = 3` error correction & `2t + e ≤ 6` erasure decoding |
| **4–5** | Theorems C1a & C1d (`RC(L) = L`) | Adversarial `0^32·1^32` → `CpG = 0/0`, `APOBEC3 = 0/0`, `MaxRun ≤ 2` on both Watson & Crick |
| **6–8** | Theorems C2+, C3a & C3b | `50% Ti` storm exact $`x_0`$ recovery · primer-free Crick auto-flip · Duplex `6 Tv` PASS vs SS `4 Tv` FAIL |
| **9** | Synonymous 64-Codon Viterbi | `100.0%` exact protein identity on `Human TP53` & `HIV-1 Gag p24` under full CpG/APOBEC3/U optimization |
| **10–11** | 64×64 Klein V₄ & Theorem D13 | $`|\|M\|_F^2 - \sum\|W\|_F^2| < 10^{-13}`$ · $`|\|W_{-+}\|_F^2 - (\|\mathrm{Env}_{496}\|_F^2 + \|R_{3600}\|_F^2)| < 10^{-13}`$ |
| **12** | Verbatim RefSeq Mirror Check | `MZ937000.1` BANAL-52 (168 bp) · `NC_045512.2` PRRAR@73 · Crick `(-)` `"YVPAEE"` exact |
| **13** | FASTA & mRNA Sanitizer | `>Test_Gene_ATGC\nAUGGGUUGA` → `"ATGGGTTGA"` (`MG*`, frame-locked) |
| **14** | Sharpness of Theorem C3b Bound | Block-0 `e = 6` (`4W+2C`) → `100% PASS` · `e = 7` (`4W+3C`) → strictly rejected |
| **15** | Live FASTA & Skyscraper Auditor | Multi-line FASTA parser + exact 12-mer skyscraper (`GC ≥ 83.3%`, `CpG ≥ 2`) detector |

### Observatory, Presentation & Keyboard Shortcuts

- **Live `64×64` Klein V₄ Matrix Heatmap:** Switch interactively between $`B^{(3)}`$, $`W_{++}`$, $`W_{+-}`$, $`W_{-+}`$, $`W_{--}`$, and the pure Theorem D13 `3600-D` non-envelope residual; hover any cell to inspect exact triplet-pair transition values $`(u \to v)`$.
- **Bidirectional 3D Base Spotlight & Mirror H-Bonds:** Toggle **`⇄ MIRROR`** to render the antiparallel Crick ghost ring connected by translucent Watson–Crick H-bond rungs (`G≡C` cyan, `A=T` emerald). Click any nucleotide in `Live Sequence X-Ray` or on the 3D torus to pin a pulsing 3D reticle displaying `χ_RY`, `χ_SW`, `χ_KM`, Golay block index, or codon/amino acid.
- **1-Click Cinema Video, Hi-Res PNG & Forensic Receipts:** Record narrated **`1280×720` 30-FPS WebM/MP4** clips natively (`⏺ REC` + `⚡ SHOCK DEMO`), export hi-res **`📷 PNG`** figures with a 2-line telemetry + author ORCID footer, or copy/download **`FASTA`**, **`JSON Receipt`**, and **`X / Paper Summary`** with live SHA-256 hashes and instant **`EN ↔ RU`** language switching.

| Shortcut | Action |
|---|---|
| `1` – `5` | Jump directly to Theorem Morphing Stage 0–4 |
| `D` | Start / Stop the 4-Act **`⚡ SHOCK DEMO`** across all three pillars |
| `Space` | Pause / Resume 3D torus auto-rotation |
| `M` | Toggle Crick `(-)` Mirror Ghost & Watson–Crick H-bond rungs |
| `R` | Replay the 3D torus morph animation |
| `P` | Download hi-res presentation **`PNG`** snapshot |
| `V` | Start / Stop **`1280×720` Cinema Video Recording** (`WebM`/`MP4`) |
| `Esc` | Close modals / unpin selected 3D nucleotide spotlight |

---

## Quick Verification (Offline, Under 4 Seconds)

```bash
git clone https://github.com/Dr-Logvinovich/klein-v4-dna-archive-and-forensics.git
cd klein-v4-dna-archive-and-forensics
pip install numpy matplotlib

# 1. Instant offline verification of all 56/56 exact Zero-RNG Python proofs (same as GitHub Actions CI):
python3 run_all.py --self-test

# 2. Verify strict bitwise PYTHONHASHSEED invariance:
PYTHONHASHSEED=1  python3 run_all.py --self-test > /tmp/run1.log
PYTHONHASHSEED=42 python3 run_all.py --self-test > /tmp/run42.log

# 3. Launch the standalone 3D Browser Studio offline (runs 15/15 browser Zero-RNG proofs on load):
open klein_v4_torus_theorem_studio_v2_3.html   # macOS (or xdg-open on Linux / start on Windows)
```

### Full Autonomous Clean-Room Reproduction (~90 seconds, Live NCBI + NCI GDC + Ensembl)

```bash
python3 run_all.py
```

`run_all.py` autonomously fetches and deterministically caches all 60 Human RefSeq genes, 16 NCI GDC TCGA cohorts (20,400 Ensembl hg38-verified SNVs), 25 complete NCBI Betacoronaviruses, and live Human `SCNN1A`/`MSH3` mRNAs, regenerates every JSON ledger, Markdown report, and 300-DPI figure, and seals `MASTER_VERIFICATION_RECEIPT.json`.

---

## 1. Unified Mathematical Kernel: The Klein V₄ Codon Torus

At the **single-nucleotide level**, the three non-trivial characters of $`V_4`$ on $`\Sigma = \{\mathrm{A, C, G, T}\}`$ are:

```math
\chi_{\mathrm{SW}}(\mathrm{G,C}) = +1,\;\; \chi_{\mathrm{SW}}(\mathrm{A,T}) = -1, \qquad
\chi_{\mathrm{RY}}(\mathrm{A,G}) = +1,\;\; \chi_{\mathrm{RY}}(\mathrm{C,T}) = -1, \qquad
\chi_{\mathrm{KM}}(\mathrm{G,T}) = +1,\;\; \chi_{\mathrm{KM}}(\mathrm{A,C}) = -1
```

Stacking all 12 directed single-base substitutions into $`M_{12} \in \mathbb{Z}^{12 \times 3}`$ satisfies exact Gram orthogonality $`M_{12}^{\top} M_{12} = 8 I_3`$, and Watson–Crick base complementation $`b \mapsto \bar{b}`$ acts cleanly on the three characters:

```math
\chi_{\mathrm{SW}}(\bar{b}) = +\chi_{\mathrm{SW}}(b), \qquad
\chi_{\mathrm{RY}}(\bar{b}) = -\chi_{\mathrm{RY}}(b), \qquad
\chi_{\mathrm{KM}}(\bar{b}) = -\chi_{\mathrm{KM}}(b)
```

- **Transitions** ($`\mathrm{C} \leftrightarrow \mathrm{T}`$, $`\mathrm{G} \leftrightarrow \mathrm{A}`$) obey $`\Delta\chi_{\mathrm{RY}} = 0`$ identically — steric purine/pyrimidine parity is strictly blind to spontaneous cytosine deamination, UV `C>T` photolesions, APOBEC3 editing, and ABE `A>G` editing.
- **Triplet-pair tensor level:** On the discrete codon torus $`\mathbb{T}_4^3 = (\mathbb{Z}/4\mathbb{Z})^3`$, normalized lag-3 count matrices $`M = B / N \in \mathbb{R}^{64 \times 64}`$ decompose orthogonally under $`V_4 = \{I, T, R, S\}`$ into four Pythagorean subspaces:

```math
M = W_{++} \oplus W_{+-} \oplus W_{-+} \oplus W_{--}, \qquad
\|M\|_F^2 = \|W_{++}\|_F^2 + \|W_{+-}\|_F^2 + \|W_{-+}\|_F^2 + \|W_{--}\|_F^2
```

verified to $`< 10^{-14}`$ on every sequence, where $`W_{--}`$ yields an exact alignment-free chiral fingerprint $`\cos(W_{--}(x), W_{--}(y))`$ and $`W_{-+}`$ isolates PR2-compliant directionality (decomposed into the rank-496 dinucleotide screen envelope and its rank-3600 orthogonal complement).

---

## 2. Pillar I: Self-Clocking Toric V₄ DNA Archive & Duplex Mirror Engine (`v3.4.1`)

### Core Algebraic Theorems (Machine-Checked in `Track C0`: 24/24 PASS)

- **Theorem 1 (Theorems C1a–d — Causal Frustration vs. Unimprovable Self-Dual Armor):**
  1. *Causal 0-lookahead frustration (C1b–c):* State `TC` followed by logical bit `1` ($`\{\mathrm{A,G}\}`$) forces either `TCA` (APOBEC3) or `TCG` (CpG), collapsing the unconstrained causal automaton to **0/64 states**. Bounding pyrimidine runs to $`\mathrm{RLL}(k)`$ restores a minimal irreducible SCC peaking at $`k = 3`$ (47 states, $`\lambda_{\max} = 3.2143`$, $`C = 1.6845\text{ bits/nt}`$) with a sharp causal threshold at $`k = 6`$ (32 states) $`\to k = 7`$ (**0 states**).
  2. *Unimprovable lookahead self-dual armor (C1d):* With finite-window Viterbi lookahead (or an explicit linear-time constructive lift), **every** binary string $`u \in \{0,1\}^L`$ lifts with **zero bit-stuffing** ($`R_{\mathrm{RY}} = 1.0000\text{ bit/nt}`$) into $`\mathcal{L}_{\mathrm{armor}}^{(2)}`$ (`CpG = 0`, `APOBEC3 = 0`, `MaxRun ≤ 2`; 15-state irreducible SCC, $`\lambda_{\max} = 3.130180`$, $`C = 1.6462\text{ bits/nt}`$).
  3. *Mirror self-duality & sharpness:* Across all 64 trimers, $`\mathrm{RC}(\mathcal{L}_{\mathrm{armor}}^{(2)}) = \mathcal{L}_{\mathrm{armor}}^{(2)}`$ — **automatic simultaneous armor on both Watson and Crick strands**. Furthermore, `MaxRun = 1` is **proved algebraically impossible** even with infinite lookahead ($`0^4 \to \mathrm{CTCT/TCTC} \supset \mathrm{TCT}`$; $`1^4 \to \mathrm{AGAG/GAGA} \supset \mathrm{AGA}`$).
- **Theorem 2 (Theorems C2+ & C3a–c — Self-Certifying Dosimetry & Duplex Erasure Doubling):**
  1. *Reference-free self-clocking (C2+):* Deterministic re-compilation recovers the exact initial sequence $`x_0`$ with zero stored reference, outputting exact 96/192-channel COSMIC spectra, `CC>TT` double-base substitutions, mean H-bond shift $`\overline{\Delta\mathrm{SW}}`$, and Poisson deamination dose $`\hat{\mu}_{\mathrm{deam}} = -\ln(1 - f_{\mathrm{C>T}})`$.
  2. *Primer-free mirror strand auto-orientation (C3a):* Reading the Crick strand in the 5'→3' direction yields $`u(\mathrm{RC}(x)) = \mathbf{1} \oplus \mathrm{rev}(u(x))`$; paired with embedded CRC-32, polarity is auto-detected with $`< 2^{-32}`$ false-orientation risk and zero primers.
  3. *Duplex steric-erasure doubling (C3b–c):* Partitioning all 16 duplex base pairs $`(w,c)`$ by $`\chi_{\mathrm{RY}}(w) + \chi_{\mathrm{RY}}(c)`$ gives:

```math
16 \;=\; \underbrace{4}_{\text{canonical } c=\bar{w}} \;+\; \underbrace{4}_{\text{wobble Ti } (\mathrm{G:T,\,T:G,\,A:C,\,C:A})} \;+\; \underbrace{8}_{\text{steric Tv } (\mathrm{R:R,\,Y:Y})}
```

  Wobble transitions introduce **0 errors and 0 erasures**, while every single-strand transversion is flagged as an **exact located erasure**, doubling Perfect Golay[23,12,7] from $`t = 3`$ to $`2t + e \le 6`$ and BCH[63,24,15] from $`t = 7`$ to $`2t + e \le 14`$ at **zero extra DNA**, while attributing every individual lesion to Watson, Crick, or fixed double-stranded SNVs with 0.00% error.

### Biochemical Armor: 60 Real Human RefSeq Genes vs. Engineered DNA Storage (`Track C4`)

| System / Genomic Class | n | GC% | CpG O/E | APOBEC3/kb | Hom4/kb | Pan All Hazard | Pan RY Hazard | CpG3 All Hazard | A4 RY Hazard |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Human TSG (RefSeq) | 20 | 44.9% | 0.324 | 93.4 | 22.85 | 0.918 | 0.387 | 0.875 | 0.408 |
| Human Oncogene (RefSeq) | 20 | 47.1% | 0.447 | 78.5 | 19.83 | 0.988 | 0.390 | 0.979 | 0.402 |
| Human Essential (RefSeq) | 20 | 52.1% | 0.414 | 78.7 | 14.24 | 1.052 | 0.405 | 1.057 | 0.408 |
| `DNA_CODEC_P1` (4-clone) | 1 | 50.2% | 1.074 | 95.0 | 0.00 | 1.408 | 0.413 | 1.680 | 0.453 |
| `Std2bit_Golay23` (1-clone) | 1 | 50.3% | 1.046 | 60.3 | 21.94 | 1.301 | 0.384 | 1.553 | 0.385 |
| **`Toric_V4_Raw`** | 1 | 52.4% | **0.000** | **0.0** | **0.00** | **0.766** | **0.350** | **0.711** | **0.279** |
| **`Toric_V4_Golay23`** | 1 | 52.5% | **0.000** | **0.0** | **0.00** | **0.772** | **0.353** | **0.709** | **0.284** |
| **`Toric_V4_BCH63_24`** | 1 | 52.6% | **0.000** | **0.0** | **0.00** | **0.772** | **0.353** | **0.709** | **0.284** |

### Exact 192-Channel CTMC Pareto Dominance Across 6 Live TCGA Regimes (20,400 hg38 SNVs)

| Live TCGA Regime (16 Cohorts) | Ti/Tv | `TorGol` μ₅₀ (9,729 bp) | `TorB63` μ₅₀ (13,356 bp) | `StdGolInt` UB | `BCH7Int` UB (13,113 bp) | `TorGol` / `StdGolInt` | `TorB63` / `BCH7Int` (Iso-DNA) | Duplex Self-Gain | `TorGol` Dup / `StdGol` Dup | `TorB63` Dup / `BCH7` Dup |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Pan-TCGA** (12 cohorts, 18k) | 1.53 | `6.49e-2` | `1.15e-1` | `3.79e-2` | `1.15e-1` | **1.71×** | **1.00×** | 1.67× | **1.92×** | **1.02×** |
| **Benign / Indolent** (4 aging, 2.4k) | 1.88 | `6.43e-2` | `1.14e-1` | `3.65e-2` | `1.12e-1` | **1.76×** | **1.02×** | 1.68× | **2.00×** | **1.05×** |
| **CpG-Clock** (COAD + GBM + PAAD) | 2.27 | `8.03e-2` | `1.42e-1` | `3.50e-2` | `1.15e-1` | **2.29×** | **1.24×** | 1.65× | **2.65×** | **1.29×** |
| **APOBEC-4** (BLCA/CESC/BRCA/HNSC) | 1.47 | `8.13e-2` | `1.44e-1` | `4.32e-2` | `1.32e-1` | **1.88×** | **1.09×** | 1.64× | **2.08×** | **1.11×** |
| **Melanoma UV** (SKCM) | 11.20 | `2.51e-1` | `4.43e-1` | `5.60e-2` | `1.89e-1` | **4.49×** | **2.34×** | 1.67× | **5.44×** | **2.55×** |
| **Smoking Lung** (LUAD + LUSC)\* | 0.56 | `3.58e-2` | `6.33e-2` | `3.41e-2` | `9.81e-2` | **1.05×** | 0.65×\* | 1.67× | **1.15×** | 0.65×\* |

*All ratios are conservative Fréchet lower bounds (`Toric / Std2bit_FréchetUB`) on `Prose_1167ch` with fair embedded CRC-32; `Music_Score_1167ch` confirms full payload independence (`1.01×–2.30×` iso-DNA across 5/6 regimes). \*Honest transversion-dominated physical boundary (`Ti/Tv = 0.56`) reported explicitly.*

### Live Self-Certifying COSMIC/DBS & Mirror Duplex Stress Tests (`Tracks C5 & C6B`)

| Stress Scenario (`Toric_V4_Golay23`) | Mode & Polarity | Key Exact Readout (Zero Reference) | Payload & x₀ |
|---|---|---|---:|
| **Aging Deamination (`C:G>T:A`)** | Single-strand (`Watson`) | Top6 `C>T`, Ti = 5.38%, Tv = 0.31%, $`\overline{\Delta\mathrm{SW}} = -0.949`$, `G[C>T]T` (132), $`\hat{\mu}_{\mathrm{deam}} = 0.108`$ | **100% OK** |
| **UV Photodamage (Heavy `C>T`)** | Single-strand (`Watson`) | Top6 `C>T`, Ti = 16.37%, Tv = 0.50%, $`\overline{\Delta\mathrm{SW}} = -0.973`$, **`CC>TT = 86`**, $`\hat{\mu}_{\mathrm{deam}} = 0.374`$ | **100% OK** |
| **Oxidative ROS (`G:C>T:A`)** | Single-strand (`Watson`) | Top6 `C>A`, Ti = 0.87%, Tv = 1.35%, $`\overline{\Delta\mathrm{SW}} = -1.000`$, `G[C>A]T` (33) | **100% OK** |
| **ABE Re-Zipping (`A:T>G:C`)** | Single-strand (`Watson`) | Top6 `T>C`, Ti = 14.49%, Tv = 0.31%, $`\overline{\Delta\mathrm{SW}} = +0.978`$, `C[T>C]A` (306) | **100% OK** |
| **Transition Storm (50% Ti)** | Single-strand (`Watson`) | Ti = 49.99%, Tv = 0.00%, `Ti/Tv = ∞`, `CC>TT = 113`, $`\hat{\mu}_{\mathrm{deam}} = 0.672`$ | **100% OK** |
| **`Het_6Tv_Block0` + 24% Wobble** | Duplex (`Watson_First`) | Single-strand Golay **fails** on 4 Tv in Block 0; Duplex resolves **2,329 wobbles + 6 erasures** (1,169 ssW / 1,166 ssC) | **100% OK** |
| **Crick-First Swapped ABE** | Duplex (**Auto-Flipped!**) | Primer-free Crick orientation auto-detected; resolves **663 wobbles + 146 erasures** (0 ssW / 809 ssC) | **100% OK** |
| **TC-NER Strand Bias (`G>T` vs `C>A`)** | Duplex (`Watson_First`) | 437 fixed dsSNVs; exact transcriptional asymmetry $`\log_2(\mathrm{G>T}/\mathrm{C>A}) = +2.59`$ | **100% OK** |

![Pillar I Master Pareto and COSMIC Dosimeter](results_codec/fig_C1_toric_codec_v3_4_1_pareto_dosimeter.png)

**Figure 1 — Pillar I Master Results (`v3.4.1`, Zero-RNG):** Exact 192-channel CTMC survival on CpG-Clock, rate–lifetime Pareto frontier against stream-separated and 50/50 interleaved `Std2bit`, conservative Fréchet-LB dominance across 5/6 TCGA regimes, and Theorem C2+ live COSMIC/DBS dosimeter.

![Pillar I Mirror Duplex Doubling](results_codec/fig_C2_toric_codec_v3_4_1_duplex_mirror.png)

**Figure 2 — Theorems C3a–c Mirror Duplex Verification (`v3.4.1`):** Uniform 1.64×–1.68× self-doubling at zero extra DNA, up to 5.44× vs. interleaved `Std2bit_Golay`, live 6-Tv block recovery where single-strand Golay fails, primer-free Crick auto-orientation, and exact TC-NER strand bias.

---

## 3. Pillar II: Zero-RNG Forensic Decomposition of SARS-CoV-2 (`v1.3.1`)

Inverting the exact same Klein V₄ kernel across **25 complete NCBI Betacoronaviruses** (12 wild cave-bat sarbecoviruses, 2 pangolins, 4 SARS-1 clade genomes, 3 confirmed laboratory positive controls `WIV1-MA15`, `icSARS-CoV-2`, `MA15`, and 3 natural-FCS Betacoronaviruses) plus live **Human `SCNN1A` (ENaC-α, `NM_001038.6`)** and **wild-type `MSH3` (`NM_002439.5`)** partitions SARS-CoV-2 cleanly into two regimes:

### Part A — 99.96% Wild Cave-Bat Sarbecovirus Baseline (Refuting 4 Lab-Origin Claims)

1. **No Synthetic Backbone or Known-Donor Chimera (`Tracks V1 & V2`):** SARS-CoV-2 (`GC = 37.97%`, `CpG O/E = 0.408`, `PR2 = 80.3%`, `3600D = 29.0%`) sits directly inside the Laos/Yunnan cave cloud ($`\cos(W_{--}, \mathrm{BANAL\text{-}52}) = +0.8782`$, `BANAL-103` `+0.8724`, `RaTG13` `+0.8502`). Sliding 500-bp windows reveal **61 natural mosaic recombination switches** across 9 wild cave lineages (`BANAL-52` wins all 5 Spike RBD windows) versus **exactly 2 surgical cuts** in confirmed lab chimera `WIV1-MA15` (`PZ810323.1`).
2. **Natural Human-ACE2 Receptor Binding (`Track V4`):** Canonical Spike ORF (1,273 aa) carries `ACE2-6 = LFQSNY` — **6/6 identical** to wild Laos cave bats `BANAL-52`/`BANAL-103` and Guangdong Pangolin `MP789`.
3. **No Serial Passaging (`Tracks V8 & V9`):** Deterministic coding-branch polarization proves classic wild purifying selection on SARS-CoV-2 (`ORF1ab` `287/25`, `N/S = 0.087`, `C>T/G>A = 4.71×`, `G>T/C>A = 1.00×`; `Spike` `111/6`, `N/S = 0.054`), indistinguishable from wild `BANAL-52` (`0.134/0.073`) and `RaTG13` (`0.126/0.065`), versus positive-selection explosion in mouse-passaged `MA15` (`2.500/2.000`). Pairwise X-ray of Baric's reverse-genetics clone `icSARS-CoV-2` (`MT461669.1`) isolates 3 natural USA-WA1/2020 SNPs (`8,782`, `18,060`, `28,144`) + 1 synonymous clone mark (`15,102 T>A`, `A551A`).
4. **Closure of the `BsaI/BsmBI` Endonuclease Claim (`Tracks V3, V6A, V6B, V13B`):** All **5/5** `BsaI/BsmBI` sites present in SARS-CoV-2 (`2193`, `9751`, `17329`, `17972`, `24102`) are **ancestrally inherited from wild cave bats** (0 novel gains). Blind 5-enzyme ancestral turnover across sister branches proves `BsaI+BsmBI` turnover on SARS-CoV-2 (`T = 2`, `L = 29%`) is **lower** than wild `BANAL-52` (`T = 3`, `43%`), wild `RaTG13` (`T = 5`, `43%`), and control enzymes `BbsI` (`T = 6`) and `EarI` (`T = 5`).

### Part B — 0.04% Isolated 12-nt Delta-Function Discontinuity (`PRRAR` / `CTCCTCGGCGGG` / `CGG-CGG`)

Against that 99.96% wild cave baseline, `Tracks V4, V7, V11–V13A, V14A–B` isolate a single 12-nucleotide discontinuity at S1/S2:

- **0/18 wild sarbecoviruses** carry an S1/S2 furin cleavage site; **0 exact 12/12 or 11/12 copy-choice donors** exist across all 25 Betacoronaviruses (~1.5 Mbp, both strands); ancestral `BANAL-52` has **0 bp** local RNA hairpin stem (±35 nt).
- **6/6 Spike 12-mer thermodynamic skyscrapers** (`GC ≥ 83.3%`, `CpG ≥ 2`) sit exclusively on `PRRAR` (vs. `17/67,365 = 0.0252%` across 18 wild sarbecovirus Spikes, with **0** in every close relative: `BANAL-52/103/236`, `RaTG13`, `RpYN06`, `ZC45`, `ZXC21`, `MP789`).
- **Razor-sharp 12-nt localization radius (`Track V13A`):** a **+50.0% GC spike** at 12 nt (`83.3%` vs `33.3%` in `BANAL-52`) collapses to `+13.9%` at 36 nt, `+2.0%` at 100 nt, and **`+1.3%` at 300 nt** where CpG densities become identical (`2.01%` vs `2.01%`).
- **Exact combinatorial `CGG-CGG` anomaly (`Tracks V4 & V7`):** `0/40` `CGG` outside `PRRAR` in Spike vs `2/2` inside `PRRAR` ($`P_{\mathrm{hyp}} = 1/\binom{42}{2} = 1.16 \times 10^{-3}`$; Wild-18 background $`P = (6/724)^2 = 6.87 \times 10^{-5}`$, **1 in 14,560**). Sole in-frame tandem `CGG-CGG` across all **23 non-SARS-CoV-2 Spike ORFs** and all **9 controls** in the 10-genome whole-coding (`ORF1ab+Spike`) panel.
- **Live Human `SCNN1A` (ENaC-α) & WT `MSH3` (`Track V14A`):** Human `SCNN1A` shares 8/8 amino acids (`RRARSVAS` @ aa 238) at only **62.5% nucleotide identity** (`15/24`, codons `CGT-CGA`, no `CGG-CGG`, best 12-mer `9/12`, best 19-mer `13/19`), establishing convergent functional mimicry rather than nucleotide transfer. Wild-type Human `MSH3` lacks both `RRARSVAS` and the 19-mer (max `13/19`; closed-form 3.1 Gb haploid human genome null: $`E_{12} = 369.5`$, $`E_{19} = 0.0226`$).

### Unbiased Balanced Forensic Scorecard (`Track V10`)

| Category | Finding | Exact Quantitative Proof (Zero-RNG, `p = 0`) |
|---|---|---|
| **Pro-Nature #1** | Klein V₄ Torus Cloud | $`\cos(W_{--}, \mathrm{BANAL\text{-}52}) = +0.8782`$, `GC = 37.97%`, `CpG O/E = 0.408` |
| **Pro-Nature #2** | Natural Recombination Mosaic | **61 switches** across 9 wild caves vs. **2 surgical cuts** in lab chimera `WIV1-MA15` |
| **Pro-Nature #3** | Natural Human ACE2 Binding | Canonical Spike (1,273 aa) `ACE2-6 = LFQSNY` is **6/6 identical** to `BANAL-52/103` & `MP789` |
| **Pro-Nature #4** | `BsaI/BsmBI` Cave Inheritance | **5/5 sites** inherited from wild caves; turnover `T = 2` (29%) < `BANAL-52` (3, 43%), `RaTG13` (5, 43%), `BbsI` (6), `EarI` (5) |
| **Pro-Nature #5** | Wild Purifying Selection | `ORF1ab/Spike` `N/S = 25/287 (0.087)` / `6/111 (0.054)`, `C>T/G>A = 4.71×` vs. lab `MA15` (`2.500/2.000`) |
| **Pro-Nature #6** | Natural BetaCoV FCS | **3/3** non-sarbeco Betacoronaviruses (`MERS`, `HKU1`, `OC43`) evolved natural S1/S2 furin sites |
| **Anomaly #1** | Unique Sarbeco `PRRAR` FCS | **0/18** wild sarbecoviruses carry S1/S2 FCS; **0** 12/12 or 11/12 donors in ~1.5 Mbp; **0 bp** `BANAL-52` hairpin |
| **Anomaly #2** | Tandem `CGG-CGG` & Skyscraper | **0/40** `CGG` outside `PRRAR` ($`P_{\mathrm{hyp}} = 1.16 \times 10^{-3}`$; Wild-18 $`P = 6.87 \times 10^{-5}`$); **6/6** Spike skyscrapers on `PRRAR` |
| **Anomaly #3\*** | `BsaI/BsmBI` Spacing (`p = 0.053`) | *Closed by Tracks V6A & V13B:* routine ancestral loss (`T = 2`, lower than `BANAL-52`, `RaTG13`, `BbsI`, `EarI`) |

![Pillar II Master 25-Genome Atlas](results_covid_origin/figures/fig_V1_covid_origin_audit.png)

**Figure 3 — Pillar II Master Atlas (`v1.3.1`, Zero-RNG):** Track V1 Klein V₄ atlas, Track V2 natural cave mosaic (61 switches vs. 2 in `WIV1-MA15`), Track V3 `BsaI/BsmBI` spacing, and Track V4 Spike `CGG` rarity & S1/S2 FCS audit.

![Pillar II Deep Forensics](results_covid_origin/figures/fig_V2_deep_forensics.png)

**Figure 4 — Pillar II Deep Forensics (`v1.3.1`):** Track V6B 7-enzyme spacing control, Track V6A site-by-site `BsaI/BsmBI` cave inheritance (5/5 green), Track V7 whole-genome vs. Spike `CGG` usage, and Track V8 polarized branch `N/S` selection.

![Pillar II Deep Proofs](results_covid_origin/figures/fig_V3_deep_proofs.png)

**Figure 5 — Pillar II Deep Proofs (`v1.3.1`):** Track V11B `PRRAR` vs. natural BetaCoV furin sites & wild cave loops, Track V13A razor-sharp 12-nt localization radius, Track V8 12-channel strand asymmetry, and Track V13B blind 5-enzyme turnover.

![Pillar II Cross-Sarbeco Skyscrapers and Pillar I-II Bridge](results_covid_origin/figures/fig_V4_human_mimicry_and_toric_bridge.png)

**Figure 6 — Track V14 Cross-Sarbecovirus Proof & Pillar I–II Bridge (`v1.3.1`):** Track V14B Spike 12-mer skyscraper counts across wild sarbecoviruses and Track V14C unified Pillar I–II armor plane contrasting 25 natural/lab coronaviruses against the Theorem C1d exact origin `(0.0, 0.0)`.

---

## 4. Dual Unification Bridge, Anti-Overclaim Firewall & Falsifiable Roadmap

### Proposition 1 — Klein V₄ Steric-Parity Lock of `CGN` Arginine Codons

The exact same steric invariant $`\chi_{\mathrm{RY}}`$ that immunizes Pillar I archives against transitions ($`\Delta\chi_{\mathrm{RY}} = 0`$) partitions the six Arginine codons strictly into two disjoint parity classes:

```math
\mathcal{R}_{\mathrm{CG}} = \{\mathrm{CGA,\,CGC,\,CGG,\,CGT}\} \;\;(\chi_{\mathrm{RY}}(b_1) = -1), \qquad
\mathcal{R}_{\mathrm{AG}} = \{\mathrm{AGA,\,AGG}\} \;\;(\chi_{\mathrm{RY}}(b_1) = +1)
```

- **Zero transition escape:** No sequence of synonymous transitions ($`\Delta\chi_{\mathrm{RY}} = 0`$) can ever convert `CGG` into a CpG-free Arginine codon (`AGA`/`AGG`).
- **Unique 1-step escape:** All three transitions of `CGG` fail to remove CpG synonymously (`TGG` Trp, `CAG` Gln, `CGA` Arg+CpG). The unique 1-step synonymous CpG escape is the steric transversion **`C>A` (`CGG → AGG`)**, while reaching the canonical sarbecovirus codon `AGA` requires Hamming distance 2.

### Explicit Anti-Overclaim Firewall

1. **Pillar I Transversion Boundary:** Under transversion-dominated smoking lung mutations (`Ti/Tv = 0.56`), iso-DNA 2-bit interleaved `BCH[31,6]` retains higher half-life than `Toric_V4_BCH63_24` (`0.65×`). `Toric_V4` strictly dominates whenever `Ti/Tv ≥ 1.4` (5/6 human mutational regimes).
2. **Pillar II Natural GC-Rich Loops:** Wild Laos cave bats `BANAL-116/247` carry GC-rich S1/S2 loops (`PAAR`, `75.0%` GC, 2 CpG) and `HCoV-HKU1` carries 3 CpG in `RRKRR`. What remains uniquely acute in SARS-CoV-2 is the joint conjunction of 0/18 wild sarbecovirus FCS, the 12-nt `+50.0%` GC impulse inside `BANAL-52` flanks, and the sole in-frame tandem `CGG-CGG` ($`P = 6.87 \times 10^{-5}`$).
3. **Exact Epistemic Limit:** Single-consensus sequence mathematics refutes de novo synthesis, known-donor chimeras, serial passaging, and `BsaI/BsmBI` engineering while isolating the open question to 12 nt (`CTCCTCGGCGGG`). Distinguishing an unsampled wild 12-nt insertion from a targeted 12-nt insertion into a wild cave-bat backbone lies beyond single-consensus comparison alone.

### Three Falsifiable Extensions Beyond Single-Consensus Limits

1. **Flank-Anchored Raw SRA Quasispecies Audit:** Stream pre-pandemic cave-bat SRA libraries (`BANAL`, `RaTG13`, `RpYN06`) and early Huanan market swabs for ≥ 45-nt reads anchored simultaneously on bat-specific flanking SNPs and partial/full S1/S2 insertions (eliminating bare 12-mer false positives and index hopping).
2. **Tree-Based Homoplasy Test of Proposition 1:** Quantify branch-level synonymous escape rates (`CGG → AGG` vs. `CGG → CGA`) across the 2020–2026 UShER SARS-CoV-2 phylogeny at Spike `R682/R683` vs. the 7 `ORF1ab` `CGG` controls.
3. **Flank-Anchored *Rhinolophus* & RefSeq Viral Donor Scan:** Extend Track V12 to all RefSeq viral genomes and *Rhinolophus* transcriptomes using 16–22 nt microhomology-anchored windows under an exact closed-form local-GC/CpG null ($`E[\mathrm{hits}] \ll 10^{-3}`$).

---

## 5. Live Artifacts, Repository Structure & SHA-256 Ledger

```text
klein-v4-dna-archive-and-forensics/
├── .github/workflows/ci.yml                       # GitHub Actions CI: 56/56 proofs + PYTHONHASHSEED invariance
├── klein_v4_torus_theorem_studio_v2_3.html        # v2.3 — Standalone 3D Browser Studio (15/15 proofs + Live NCBI)
├── scren_klein.png                                # Studio v2.3 preview figure embedded in README
├── toric_v4_core.py                               # v1.0.0 — Shared Klein V_4 codon-torus & live data kernel
├── toric_dna_codec_benchmark.py                   # v3.4.1 — Pillar I DNA Archive & Mirror Duplex engine (24/24)
├── covid_origin_torus_probe.py                    # v1.3.1 — Pillar II SARS-CoV-2 Forensic Audit engine (32/32)
├── run_all.py                                     # v1.0.0 — Unified clean-room runner & receipt sealer (56/56)
├── data_onco/cache/                               # Cached 60 Human RefSeq genes & 20,400 hg38 TCGA SNVs
├── data_covid_origin/cache/                       # Cached 25 NCBI Betacoronaviruses + Human SCNN1A/MSH3
├── results_codec/                                 # Pillar I logs, JSON ledger, Markdown report & Fig C1–C2
│   ├── fig_C1_toric_codec_v3_4_1_pareto_dosimeter.png
│   ├── fig_C2_toric_codec_v3_4_1_duplex_mirror.png
│   ├── toric_codec_v3_4_1_results.json
│   └── TORIC_CODEC_v3_4_1_REPORT.md
└── results_covid_origin/                          # Pillar II logs, JSON ledger, Markdown report & Fig V1–V4
    ├── figures/
    │   ├── fig_V1_covid_origin_audit.png
    │   ├── fig_V2_deep_forensics.png
    │   ├── fig_V3_deep_proofs.png
    │   └── fig_V4_human_mimicry_and_toric_bridge.png
    ├── covid_origin_v1_3_1_results.json
    └── COVID_ORIGIN_MASTER_REPORT.md
```

| Artifact / Module | Version / Scope | SHA-256 Prefix (First 24 Hex) |
|---|---|---|
| `klein_v4_torus_theorem_studio_v2_3.html` | v2.3 (15/15 Browser Zero-RNG + Live NCBI 3D Studio) | `26963a1639462972fdc02c00` |
| `toric_v4_core.py` | v1.0.0 (Shared Klein V₄ Kernel) | `fcf306f7ce69c8000b51c64d` |
| `toric_dna_codec_benchmark.py` | v3.4.1 (24/24 PASS; 20,400 SNVs, 60 genes) | `a155c67c75d97a64cb7dc73c` |
| `covid_origin_torus_probe.py` | v1.3.1 (32/32 PASS; 25 CoVs + ENaC/MSH3) | `d56ac67b6c355ccfee7b0a6c` |
| `run_all.py` | v1.0.0 (Unified 56/56 Clean-Room Launcher) | `b05609d59b8e55cffd345731` |
| `results_codec/toric_codec_v3_4_1_results.json` | Pillar I Full Zero-RNG JSON Ledger | `d8bf6eae78f81bfbef805d05` |
| `results_covid_origin/covid_origin_v1_3_1_results.json` | Pillar II Full Zero-RNG JSON Ledger | `c0b5580539412fc4bffa6721` |
| `results_codec/fig_C1_toric_codec_v3_4_1_pareto_dosimeter.png` | 300 DPI (4-Panel Pillar I Pareto & Dosimeter) | `1a1806bb7fa619904ca5db78` |
| `results_codec/fig_C2_toric_codec_v3_4_1_duplex_mirror.png` | 300 DPI (2-Panel Mirror Duplex Doubling) | `fabfdfa62f8507f97bea424f` |
| `results_covid_origin/figures/fig_V1_covid_origin_audit.png` | 300 DPI (4-Panel Pillar II Atlas) | `4c96e7f56fff9b2373d71f67` |
| `results_covid_origin/figures/fig_V2_deep_forensics.png` | 300 DPI (4-Panel Lineage/CGG/Selection) | `27aa76de557bc81f4abdddc6` |
| `results_covid_origin/figures/fig_V3_deep_proofs.png` | 300 DPI (4-Panel Radius/Turnover) | `26a4808f6ecf1fd7e1e1126c` |
| `results_covid_origin/figures/fig_V4_human_mimicry_and_toric_bridge.png` | 300 DPI (2-Panel V14B/V14C Bridge) | `1959dc79e6b50f6a0ac91010` |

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
