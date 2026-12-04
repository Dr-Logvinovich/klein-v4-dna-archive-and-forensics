# SARS-CoV-2 Forensic Origin Audit (v1.3.1, Zero-RNG, p = 0)

> `2026-12-04T10:31:37Z` · Self-Tests: `32/32 PASS` · Canonical Spike: `1273 aa` · 25 Complete Betacoronaviruses.

## Track V6A — Homologous Site-by-Site BsaI/BsmBI Lineage Audit

| Pos | Enzyme | Motif | Lineage Status | Wild Caves | Alt Motif | Coding Effect |
|---:|---|---|---|---:|---|---|
| 2,193 | `BsmBI` | `GAGACG` | **ANCESTRAL_INHERITED** | 5/8 | `GAGATG` | `SYN_SILENT` |
| 9,751 | `BsmBI` | `GAGACG` | **ANCESTRAL_INHERITED** | 7/8 | `AAGGCG` | `SYN_SILENT` |
| 17,329 | `BsmBI` | `GAGACG` | **ANCESTRAL_INHERITED** | 4/8 | `GAGACA` | `SYN_SILENT` |
| 17,972 | `BsaI` | `GAGACC` | **ANCESTRAL_INHERITED** | 4/8 | `GAGATC` | `SYN_SILENT` |
| 24,102 | `BsaI` | `GAGACC` | **ANCESTRAL_INHERITED** | 3/8 | `GAGATC` | `SYN_SILENT` |

## Track V6B — Blind 7-Enzyme Spacing Control

| Enzyme Set | Sites | MaxFrag% | RandExp% | Delta% | Wild <= SARS-2 | emp_p(Delta) | CV | emp_p(CV) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **BsaI+BsmBI** | 5 | 25.3% | 40.8% | -15.5% | 0/18 | 0.053 | 0.53 | 0.105 |
| **BsaI_only** | 2 | 60.1% | 61.1% | -1.0% | 13/18 | 0.737 | 0.57 | 0.158 |
| **BsmBI_only** | 3 | 42.0% | 52.1% | -10.0% | 4/18 | 0.263 | 0.49 | 0.316 |
| **BbsI_only** | 12 | 26.8% | 24.5% | +2.3% | 12/18 | 0.684 | 0.90 | 0.684 |
| **SapI_only** | 8 | 57.1% | 31.4% | +25.7% | 13/18 | 0.737 | 1.57 | 0.737 |
| **EarI_only** | 19 | 24.1% | 18.0% | +6.1% | 8/18 | 0.474 | 1.23 | 0.474 |
| **BglI_only** | 1 | 97.2% | 75.0% | +22.2% | 13/18 | 0.737 | 0.94 | 0.632 |

## Track V8 — 12-Channel Coding Branch Polarization (ORF1ab & Spike)

| Branch | ORF1ab Syn/Mis | ORF1ab N/S | C>T/G>A | G>T/C>A | Spike Syn/Mis | Spike N/S |
|---|---:|---:|---:|---:|---:|---:|
| **SARS2_WuhanHu1** | 423/36 | 0.085 | 4.68x | 1.29x | 152/11 | 0.072 |
| **Laos_BANAL52** | 351/37 | 0.105 | 3.66x | 2.50x | 90/9 | 0.100 |
| **Yunnan_RaTG13** | 568/62 | 0.109 | 3.47x | 1.27x | 167/12 | 0.072 |
| **Lab_MA15 (vs Tor2)** | 2/5 | 2.500 | 4.00x | 0.00x | 1/2 | 2.000 |

## Track V11B — PRRAR vs Natural BetaCoV Furin Sites & Wild Cave Loops

| Genome | Class | Motif | 12-nt | Spike GC% | Motif GC% | Delta GC% | CpG | CGG-CGG |
|---|---|---|---|---:|---:|---:|---:|---|
| **SARS2_WuhanHu1** | Target_PRRAR | `PRRAR` | `CCTCGGCGGGCA` | 37.3% | 83.3% | +46.0% | 2 | YES |
| **NatFCS_MERS_CoV** | Natural_FCS | `PRSVR` | `CCTCGCAGTGTG` | 40.8% | 66.7% | +25.8% | 1 | NO |
| **NatFCS_HCoV_HKU1** | Natural_FCS | `RRKRR` | `CGTCGTAAACGT` | 31.2% | 50.0% | +18.8% | 3 | NO |
| **NatFCS_HCoV_OC43** | Natural_FCS | `RRSRG` | `AGACGAAGTCGT` | 35.7% | 50.0% | +14.3% | 2 | NO |
| **Cave_Laos_BANAL116** | Wild_CaveLoop | `PAAR` | `CCTGCAGCGCGT` | 38.8% | 75.0% | +36.2% | 2 | NO |
| **Cave_Laos_BANAL247** | Wild_CaveLoop | `PAAR` | `CCTGCAGCGCGT` | 39.0% | 75.0% | +36.0% | 2 | NO |
| **Cave_Thai_RacCS203** | Wild_CaveLoop | `PVAR` | `CCTGTAGCACGT` | 38.9% | 58.3% | +19.4% | 1 | NO |

## Track V13A — Razor-Sharp Localization Radius (SARS-CoV-2 vs Laos BANAL-52)

| Window Scale | SARS-2 GC% | BANAL-52 GC% | Delta GC% | SARS-2 CpG% | BANAL-52 CpG% |
|---|---:|---:|---:|---:|---:|
| **12 nt (insert)** | 83.3% | 33.3% | +50.0% | 18.18% | 9.09% |
| **36 nt (±12 flank)** | 55.6% | 41.7% | +13.9% | 8.57% | 2.86% |
| **100 nt (±44)** | 47.0% | 45.0% | +2.0% | 4.04% | 3.03% |
| **300 nt (±144)** | 41.0% | 39.7% | +1.3% | 2.01% | 2.01% |
| **Whole Spike** | 37.3% | 37.3% | +0.0% | 0.76% | 0.76% |

## Track V14 — Live Human ENaC-alpha / WT-MSH3 Audit, Cross-Sarbeco Spike Skyscrapers & Toric V_4 Bridge

- **Wild-18 Sarbecovirus Spike Skyscrapers (`GC >= 83.3% & CpG >= 2`):** `17` / `67,365` windows (`0.0252%`); wild genomes with 0 Spike skyscrapers = `8/18`.
- **Closed-Form 3.1 Gb Human Genome Null:** expected exact 12-mer hits = `369.5` | expected exact 19-mer hits = `0.0226`.
- **Pillar I–II Toric V_4 Armor Bridge:** SARS-CoV-2 (`CpG/kb=14.68, A3/kb=77.8, Hom4/kb=20.37, MaxRun=33`) sits inside Laos BANAL-52 (`CpG/kb=14.51, A3/kb=77.7, Hom4/kb=20.48`), vs Pillar I Theorem C1d exact origin (`CpG/kb=0.00, A3/kb=0.0, Hom4/kb=0.00, MaxRun=2`).

- **Human_SCNN1A_ENaCa (`RRARSVAS` @ aa 238):** Human 24-nt `CGTCGAGCCCGTAGCGTGGCCTCC` vs SARS-2 `CGGCGGGCACGTAGTGTAGCTAGT` (`15/24` = `62.5%`, Arg-Arg=`CGT-CGA`, `CGG-CGG=False`); best 12-mer=`9/12`, best 19-mer=`13/19`.
- **Human_MSH3_WT (`RRARSVAS` = NONE):** best 12-mer=`10/12`, best 19-mer=`13/19`.
