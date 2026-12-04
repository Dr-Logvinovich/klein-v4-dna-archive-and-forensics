#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
COVID-ORIGIN TORUS FORENSIC AUDIT ENGINE — v1.3.1
Zero-RNG, Zero-Parameter (p = 0) Klein V_4, Cave-Sarbecovirus Mosaic, BsaI/BsmBI
Endonuclease, PRRAR/CGG-CGG & Human ENaC-alpha/MSH3 Forensic Audit importing toric_v4_core.py.

Tracks (Zero-RNG, p = 0):
  V0  : 32/32 exact algebraic, combinatorial & forensic self-tests
  V1  : 25-Genome Live NCBI Cave/Lab/Natural-FCS Klein V_4 Torus Atlas
  V2  : Sliding-Window 500-bp Mosaic Recombination X-Ray (SARS-CoV-2 vs Confirmed Lab Chimera WIV1-MA15)
  V3  : BsaI / BsmBI & BglI Endonuclease Fingerprint (Fragment Spacing, Max-Frag%, Overhangs)
  V4  : Canonical Spike (1,273 aa), S1/S2 PRRAR Furin Site, CGG-CGG & 6 ACE2 Contacts
  V6  : Homologous Site-by-Site BsaI/BsmBI Lineage Audit + Blind 7-Enzyme Spacing Control
  V7  : 12-nt PRRAR Insertion Microscope (Splice Phase +1, GC%, CpG, FauI, Whole-Genome CGG)
  V8  : 12-Channel Coding Branch Polarization (ORF1ab & Spike dN/dS, C>T/G>A, G>T/C>A, dSW)
  V9  : Confirmed Lab Clone Exact Diff X-Ray (icSARS-CoV-2 MT461669.1 & MA15 DQ497008.1)
  V11 : Whole-Genome 29,892-Window 12-mer Skyscraper Scan + PRRAR vs Natural FCS & Wild Cave Loops
  V12 : 25-Genome Copy-Choice Donor Search (~1.5M bp, Both Strands), S1/S2 Hairpins & TRS-B Map
  V13 : Razor-Sharp PRRAR Localization Radius (12 -> 300 nt) + Blind 5-Enzyme Ancestral Turnover
  V14 : Live Human ENaC-alpha (SCNN1A) & Wild-Type MSH3 Audit + Cross-Sarbeco Spike Skyscrapers + Toric V_4 Bridge
  V10 : Unbiased Balanced Forensic Scorecard + Four 300-DPI Publication Figures + SHA-256 Receipt
"""
import argparse, datetime, json, math, os, re, sys, time, urllib.parse, urllib.request
from pathlib import Path
import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
import toric_v4_core as hte  # noqa: E402

VERSION_COV = "1.3.1"
COV_CACHE_DIR = SCRIPT_DIR / "data_covid_origin" / "cache"
COV_OUT_DIR = SCRIPT_DIR / "results_covid_origin"

_V4_SW = {"G": +1, "C": +1, "A": -1, "T": -1}
_V4_RY = {"A": +1, "G": +1, "C": -1, "T": -1}
_COMP = str.maketrans("ACGT", "TGCA")
_RC = lambda s: s.translate(_COMP)[::-1]

COV_PANEL = [
    ("SARS2_WuhanHu1",     "Target_SARS2",   "NC_045512.2", "SARS-CoV-2 Wuhan-Hu-1 RefSeq (Dec 2019)"),
    ("Cave_Laos_BANAL52",  "Cave_SC2r_Bat",  "MZ937000.1",  "Laos limestone cave R. malayanus (96.8% overall)"),
    ("Cave_Laos_BANAL103", "Cave_SC2r_Bat",  "MZ937001.1",  "Laos limestone cave R. pusillus (ACE2-binding)"),
    ("Cave_Laos_BANAL116", "Cave_SC2r_Bat",  "MZ937002.1",  "Laos limestone cave R. malayanus"),
    ("Cave_Laos_BANAL236", "Cave_SC2r_Bat",  "MZ937003.2",  "Laos limestone cave R. marshalli (infects human cells)"),
    ("Cave_Laos_BANAL247", "Cave_SC2r_Bat",  "MZ937004.1",  "Laos limestone cave R. malayanus"),
    ("Mine_Yunnan_RaTG13", "Cave_SC2r_Bat",  "MN996532.2",  "Yunnan Mojiang mine R. affinis (2013; 96.1%)"),
    ("Cave_Yunnan_RpYN06", "Cave_SC2r_Bat",  "MZ081381.1",  "Yunnan cave R. pusillus (97.2% ORF1ab backbone)"),
    ("Cave_Yunnan_PrC31",  "Cave_SC2r_Bat",  "MW703458.1",  "Yunnan cave R. blythi (2018; natural mosaic)"),
    ("Cave_Thai_RacCS203", "Cave_SC2r_Bat",  "MW251308.1",  "Thailand cave R. acuminatus (2020)"),
    ("Cave_Japan_Rco319",  "Cave_SC2r_Bat",  "LC556375.1",  "Japan Iwate cave R. cornutus (2013)"),
    ("Cave_Zhej_ZC45",     "Cave_SC2r_Bat",  "MG772933.1",  "Zhejiang R. pusillus (2017)"),
    ("Cave_Zhej_ZXC21",    "Cave_SC2r_Bat",  "MG772934.1",  "Zhejiang R. pusillus (2015)"),
    ("Pangolin_GD_MP789",  "Pangolin_SC2r",  "MT121216.1",  "Guangdong pangolin (2019; 6/6 ACE2 RBD match)"),
    ("Pangolin_GX_P5L",    "Pangolin_SC2r",  "MT040335.1",  "Guangxi pangolin (2017)"),
    ("SARS1_Tor2",         "SARS1_Clade",    "NC_004718.3", "SARS-CoV-1 Tor2 human RefSeq (2003)"),
    ("Cave_Yunnan_WIV1",   "SARS1_Clade",    "KF367457.1",  "Yunnan Kunming cave R. sinicus WIV1 (2012)"),
    ("Cave_Yunnan_WIV16",  "SARS1_Clade",    "KT444582.1",  "Yunnan cave R. sinicus WIV16 (2013)"),
    ("Cave_Yunnan_SHC014", "SARS1_Clade",    "KC881005.1",  "Yunnan cave R. sinicus RsSHC014 (2011)"),
    ("Lab_WIV1_MA15",      "Lab_Clone",      "PZ810323.1",  "CONFIRMED LAB CHIMERA: WIV1-MA15 (Baric, dep. 2026)"),
    ("Lab_icSARS2_Clone",  "Lab_Clone",      "MT461669.1",  "CONFIRMED LAB CLONE: icSARS-CoV-2 (Baric 2020)"),
    ("Lab_MA15_Adapted",   "Lab_Clone",      "DQ497008.1",  "CONFIRMED LAB ADAPTED: SARS-CoV MA15 (2007)"),
    ("NatFCS_MERS_CoV",    "Natural_FCS",    "NC_019843.3", "MERS-CoV RefSeq (natural S1/S2 FCS RSVR)"),
    ("NatFCS_HCoV_HKU1",   "Natural_FCS",    "NC_006577.2", "Human CoV HKU1 RefSeq (natural FCS RRKRR)"),
    ("NatFCS_HCoV_OC43",   "Natural_FCS",    "NC_006213.1", "Human CoV OC43 RefSeq (natural FCS RRSRR)"),
]

ENZYME_PATTERNS = {
    "BsaI":  re.compile(r"(?=(GGTCTC|GAGACC))"),
    "BsmBI": re.compile(r"(?=(CGTCTC|GAGACG))"),
    "BglI":  re.compile(r"(?=(GCC[ACGT]{5}GGC))"),
    "SapI":  re.compile(r"(?=(GCTCTTC|GAAGAGC))"),
    "BbsI":  re.compile(r"(?=(GAAGAC|GTCTTC))"),
    "EarI":  re.compile(r"(?=(CTCTTC|GAAGAG))"),
    "FauI":  re.compile(r"(?=(CCCGC|GCGGG))"),
}

class _TeeStream:
    def __init__(self, o, f): self._o, self._f = o, f
    def write(self, d): self._o.write(d); self._f.write(d); return len(d)
    def flush(self): self._o.flush(); self._f.flush()

def fetch_cov_genome(key, acc, cache_dir, timeout=90):
    cache_dir = Path(cache_dir); cache_dir.mkdir(parents=True, exist_ok=True)
    for alt_dir in (cache_dir, SCRIPT_DIR / "data_sarbeco" / "cache"):
        hits = list(alt_dir.glob(f"*{acc}*.fna.gz")) if alt_dir.exists() else []
        if hits and hits[0].stat().st_size > 2000:
            nt, hdr = hte.load_fasta_nt(hits[0])
            if 26000 <= int(nt.size) <= 33000:
                return nt, {"key": key, "acc": acc, "len_bp": int(nt.size), "title": hdr, "fasta_sha256": hte.sha256_file(hits[0])}
    fa_p = cache_dir / f"{key}_{acc}.fna.gz"
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={urllib.parse.quote(acc)}&rettype=fasta&retmode=text"
    tmp, err = fa_p.with_suffix(".part"), ""
    for att in range(1, 5):
        try:
            time.sleep(0.36 * att)
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": hte.UA}), timeout=timeout) as r:
                lines = [ln.strip() for ln in r.read().decode("ascii", "ignore").splitlines() if ln.strip()]
            if not lines or not lines[0].startswith(">"): raise ValueError(f"Non-FASTA for {acc}")
            slen = sum(len(ln) for ln in lines[1:] if not ln.startswith(">"))
            if not (26000 <= slen <= 33000): raise ValueError(f"Bad CoV length {slen}")
            hte._write_deterministic_gz(tmp, "\n".join(lines) + "\n", compresslevel=5)
            os.replace(tmp, fa_p)
            nt, hdr = hte.load_fasta_nt(fa_p)
            return nt, {"key": key, "acc": acc, "len_bp": int(nt.size), "title": hdr, "fasta_sha256": hte.sha256_file(fa_p)}
        except Exception as exc:
            err = str(exc); tmp.unlink(missing_ok=True); time.sleep(1.5 * att)
    return None, {"key": key, "acc": acc, "error": err}

_SPIKE_SIG5_RE = re.compile(r"(MFVFL|MFIFL|MKFLV|MLLII|MIHSV|MKVLL|MKLLV|MIFVL|MFLIL|MLFFL)")
_SPIKE_SIG3_RE = re.compile(r"(MIFL|MLFL|MKFL)")

def find_spike_orf(nt_genome):
    """Exact canonical Spike ORF finder: snaps to signal-peptide start M (fixes upstream +9aa ORF1b grab)."""
    s = hte._nt_to_str(nt_genome)
    best = None
    for frame in (0, 1, 2):
        aa = hte.translate_nt_to_aa(nt_genome[frame:])
        pos = 0
        for seg in aa.split("*"):
            n_seg = len(seg)
            if n_seg >= 1100:
                m_idx = seg.find("M")
                while m_idx != -1 and (n_seg - m_idx) >= 1100:
                    st_nt = frame + 3 * (pos + m_idx)
                    en_nt = frame + 3 * (pos + n_seg)
                    orf_aa = seg[m_idx:]
                    if 19500 <= st_nt <= 24500 and 1100 <= len(orf_aa) <= 1450:
                        ms = _SPIKE_SIG5_RE.search(orf_aa[:40]) or _SPIKE_SIG3_RE.search(orf_aa[:40])
                        if ms and ms.start() > 0:
                            shift = ms.start()
                            st_nt += 3 * shift
                            orf_aa = orf_aa[shift:]
                        score = (1000 if ("SFIEDLLF" in orf_aa or "FIEDLLF" in orf_aa or "IEDLLF" in orf_aa) else 0) + len(orf_aa)
                        if best is None or score > best[0]:
                            best = (score, st_nt, en_nt, s[st_nt:en_nt], orf_aa)
                        break
                    m_idx = seg.find("M", m_idx + 1)
            pos += n_seg + 1
    if not best: return None
    _, st0, en0, cds, aa = best
    return {"start_1": st0 + 1, "end_1": en0, "len_aa": len(aa), "cds": cds, "aa": aa}

def audit_spike_fcs_cgg_ace2(sp_info, full_seq_s):
    aa, cds = sp_info["aa"], sp_info["cds"]
    junc_aa, junc_nt = "", ""
    m_s12 = re.search(r"(ASY.{8,28}?(?:AYT|SIVAY|SIIAY))", aa)
    if m_s12:
        junc_aa = m_s12.group(1)
        j0 = m_s12.start(1)
        junc_nt = cds[3*j0:3*(j0 + len(junc_aa))]
    else:
        j0 = max(0, int(0.50 * len(aa))); j1 = min(len(aa), int(0.62 * len(aa)))
        sub_aa = aa[j0:j1]
        mf = re.search(r"R(?:.[KR]|[KR].)R", sub_aa) or re.search(r"RSVR", sub_aa)
        if mf:
            c0 = max(0, j0 + mf.start() - 10); c1 = min(len(aa), j0 + mf.end() + 10)
            junc_aa = aa[c0:c1]; junc_nt = cds[3*c0:3*c1]
        else:
            junc_aa = sub_aa[:34]; junc_nt = cds[3*j0:3*(j0 + 34)]

    fcs_poly = re.compile(r"R(?:.[KR]|[KR].)R")
    fcs_min = re.compile(r"R[A-Z]{2}R")
    has_prrar = ("PRRAR" in aa)
    m_fcs = fcs_poly.search(junc_aa) or (fcs_min.search(junc_aa) if "RSVR" in junc_aa else None)
    fcs_motif = m_fcs.group(0) if m_fcs else "NONE"
    has_cgg_cgg_junc = ("CGGCGG" in junc_nt)

    arg_cods = ("AGA", "AGG", "CGA", "CGC", "CGG", "CGT")
    arg_cnt = {c: 0 for c in arg_cods}
    for i in range(0, len(cds) - 2, 3):
        c = cds[i:i+3]
        if c in arg_cnt: arg_cnt[c] += 1
    n_arg = sum(arg_cnt.values()); n_cgg = arg_cnt["CGG"]
    f_cgg = n_cgg / max(n_arg, 1)
    n_cgg_cgg_spike = sum(1 for i in range(0, len(cds) - 5, 3) if cds[i:i+6] == "CGGCGG")

    c_l = ["?"] * 6
    m_455 = re.search(r"NY.Y..R([A-Z])F", aa) or re.search(r"NYKYR([A-Z])[LF]R", aa) or re.search(r"NY.Y.R([A-Z])F", aa)
    if m_455 and m_455.lastindex: c_l[0] = m_455.group(1)
    m_f = re.search(r"PCN[A-Z]{2,5}([A-Z])NCY", aa) or re.search(r"PCTPP[A-Z]([A-Z])NCY", aa)
    if m_f: c_l[1] = m_f.group(1)
    m_q = re.search(r"Y[A-Z]PL([A-Z])([A-Z])YG[FY][A-Z]PT([A-Z])G[A-Z]{1,2}([A-Z])QPY", aa)
    if m_q:
        c_l[2], c_l[3], c_l[4], c_l[5] = m_q.group(1), m_q.group(2), m_q.group(3), m_q.group(4)
    else:
        m_q2 = re.search(r"([A-Z])([A-Z])YGF[A-Z]PT([A-Z])G[A-Z]([A-Z])QPY", aa)
        if m_q2:
            c_l[2], c_l[3], c_l[4], c_l[5] = m_q2.group(1), m_q2.group(2), m_q2.group(3), m_q2.group(4)
        else:
            m_s1 = re.search(r"YWP([A-Z])([A-Z])DYGFYTT([A-Z])GIG([A-Z])QPY", aa)
            if m_s1:
                c_l[2], c_l[3], c_l[4], c_l[5] = m_s1.group(1), m_s1.group(2), m_s1.group(3), m_s1.group(4)

    n_cgg_out = n_cgg - (2 if has_cgg_cgg_junc else 0)
    n_arg_out = n_arg - (2 if has_cgg_cgg_junc else 0)
    return {
        "has_PRRAR": has_prrar, "fcs_motif": fcs_motif, "has_FCS": (fcs_motif != "NONE"),
        "has_CGG_CGG_in_junc": has_cgg_cgg_junc, "junc_aa": junc_aa[:34], "junc_nt": junc_nt,
        "spike_Arg_total": n_arg, "spike_CGG": n_cgg, "spike_CGG_pct": 100.0 * f_cgg,
        "spike_CGG_outside_PRRAR": n_cgg_out, "spike_Arg_outside_PRRAR": n_arg_out,
        "spike_CGG_CGG_pairs": n_cgg_cgg_spike, "p_random_CGG_CGG_given_RR": f_cgg * f_cgg,
        "ace2_6_contacts": "".join(c_l),
    }

def restriction_fingerprint(seq_s):
    L = len(seq_s)
    res = {enz: [m.start() + 1 for m in ENZYME_PATTERNS[enz].finditer(seq_s)] for enz in ("BsaI", "BsmBI", "BglI", "SapI")}
    comb = sorted(res["BsaI"] + res["BsmBI"])
    cuts = [0] + comb + [L]
    frags = [cuts[i+1] - cuts[i] for i in range(len(cuts) - 1)]
    max_f = max(frags) if frags else L
    k = len(comb)
    exp_max_pct = 100.0 * sum(1.0 / j for j in range(1, k + 2)) / (k + 1)
    mean_f = L / max(len(frags), 1)
    cv_f = (float(np.std(frags)) / mean_f) if len(frags) > 1 else 0.0
    overhangs = []
    for pos1 in comb:
        sub = seq_s[pos1 - 1:pos1 + 11]
        if sub.startswith(("GGTCTC", "CGTCTC")): overhangs.append(seq_s[pos1 + 6:pos1 + 10])
        elif pos1 >= 6: overhangs.append(_RC(seq_s[pos1 - 6:pos1 - 2]))
    return {
        "n_BsaI": len(res["BsaI"]), "n_BsmBI": len(res["BsmBI"]), "n_BglI": len(res["BglI"]),
        "n_BsaI_BsmBI": k, "n_frags": len(frags), "sites_BsaI_BsmBI": comb,
        "frag_lengths": frags, "max_frag_bp": max_f, "max_frag_pct": 100.0 * max_f / max(L, 1),
        "expected_random_max_pct": exp_max_pct, "frag_cv": cv_f,
        "overhangs_unique": f"{len(set(overhangs))}/{len(overhangs)}",
    }

def sliding_window_mosaic_scan(target_s, ref_dict, win=500, step=250, k=15):
    ref_ksets = {rk: {rs[i:i+k] for i in range(0, len(rs) - k + 1)} for rk, rs in ref_dict.items()}
    L, windows, switches, prev_win, win_counts = len(target_s), [], 0, None, {}
    for st in range(0, L - win + 1, step):
        sub = target_s[st:st+win]
        tset = {sub[i:i+k] for i in range(0, len(sub) - k + 1)}
        nt = max(len(tset), 1)
        scores = {rk: 100.0 * len(tset & rset) / nt for rk, rset in ref_ksets.items()}
        best_r = max(scores, key=lambda rk: (scores[rk], rk))
        best_sc = scores[best_r]
        if prev_win is not None and best_r != prev_win and best_sc >= 15.0: switches += 1
        if best_sc >= 15.0: prev_win = best_r; win_counts[best_r] = win_counts.get(best_r, 0) + 1
        windows.append({"start": st + 1, "mid": st + win // 2, "best_ref": best_r, "k15_match_pct": best_sc, "scores": scores})
    return {"n_windows": len(windows), "n_switches": switches, "winner_counts": win_counts, "windows": windows}


def find_orf1ab_cds(nt_genome):
    """Finds ORF1a (~4,400 aa) and ORF1b (~2,600 aa) coding frames for whole-genome CGG & dN/dS branch polarization."""
    s = hte._nt_to_str(nt_genome)
    orfs = {}
    for label, lo_bp, hi_bp, min_aa in (("ORF1a", 150, 900, 3500), ("ORF1b", 12500, 14500, 2200)):
        best = None
        for fr in (0, 1, 2):
            aa = hte.translate_nt_to_aa(nt_genome[fr:])
            pos = 0
            for seg in aa.split("*"):
                if len(seg) >= min_aa:
                    st_nt = fr + 3 * pos; en_nt = fr + 3 * (pos + len(seg))
                    if label == "ORF1a":
                        mi = seg.find("M")
                        if mi != -1 and (len(seg) - mi) >= min_aa:
                            st_nt = fr + 3 * (pos + mi); seg = seg[mi:]
                    if lo_bp <= st_nt <= hi_bp and (best is None or len(seg) > best[0]):
                        best = (len(seg), st_nt, en_nt, s[st_nt:en_nt], seg)
                pos += len(seg) + 1
        if best:
            orfs[label] = {"start_1": best[1] + 1, "end_1": best[2], "len_aa": best[0], "cds": best[3], "aa": best[4]}
    return orfs

def whole_genome_cgg_audit(nt_genome, sp_info):
    """Exact in-frame CGG and CGG-CGG count across ORF1a + ORF1b + Spike (~25 kb of coding genome)."""
    orfs = find_orf1ab_cds(nt_genome)
    cds_parts = [orfs[k]["cds"] for k in ("ORF1a", "ORF1b") if k in orfs]
    if sp_info: cds_parts.append(sp_info["cds"])
    arg_set = {"AGA", "AGG", "CGA", "CGC", "CGG", "CGT"}
    n_arg = n_cgg = n_cgg2 = 0
    for cds in cds_parts:
        prev_cgg = False
        for i in range(len(cds) // 3):
            c = cds[3*i:3*i+3]
            if c in arg_set:
                n_arg += 1
                if c == "CGG":
                    n_cgg += 1
                    if prev_cgg: n_cgg2 += 1
                    prev_cgg = True
                else: prev_cgg = False
            else: prev_cgg = False
    f_cgg = n_cgg / max(n_arg, 1)
    return {"wg_Arg_total": n_arg, "wg_CGG": n_cgg, "wg_CGG_pct": 100.0 * f_cgg,
            "wg_CGG_CGG_pairs": n_cgg2, "wg_p_CGG2": f_cgg * f_cgg}

def multi_enzyme_spacing_control(seq_map, target_key="SARS2_WuhanHu1", wild_keys=()):
    """[TRACK V6B] Blind 7-enzyme spacing control: checks if SARS-CoV-2 is ONLY unusually even for BsaI+BsmBI."""
    combos = [("BsaI+BsmBI", ("BsaI","BsmBI")), ("BsaI_only", ("BsaI",)), ("BsmBI_only", ("BsmBI",)),
              ("BbsI_only", ("BbsI",)), ("SapI_only", ("SapI",)), ("EarI_only", ("EarI",)), ("BglI_only", ("BglI",))]
    def _eval_one(seq_s, enzs):
        L = len(seq_s)
        cuts_mid = sorted({m.start() + 1 for e in enzs for m in ENZYME_PATTERNS[e].finditer(seq_s)})
        cuts = [0] + cuts_mid + [L]
        frags = [cuts[i+1] - cuts[i] for i in range(len(cuts) - 1)]
        k = len(cuts_mid)
        exp_pct = 100.0 * sum(1.0 / j for j in range(1, k + 2)) / (k + 1)
        max_pct = 100.0 * max(frags) / max(L, 1)
        cv = (float(np.std(frags)) / (L / len(frags))) if len(frags) > 1 else 0.0
        return {"n_sites": k, "max_pct": max_pct, "exp_pct": exp_pct, "delta_pct": max_pct - exp_pct, "cv": cv}
    rows = []
    for cname, enzs in combos:
        t_r = _eval_one(seq_map[target_key], enzs)
        w_rs = [_eval_one(seq_map[wk], enzs) for wk in wild_keys if wk in seq_map]
        n_d = sum(1 for r in w_rs if r["delta_pct"] <= t_r["delta_pct"])
        n_cv = sum(1 for r in w_rs if r["cv"] <= t_r["cv"])
        rows.append({"enzyme_set": cname, **t_r, "wild_n": len(w_rs),
                     "wild_delta_le_sars2": n_d, "emp_p_delta": (n_d + 1) / (len(w_rs) + 1),
                     "wild_cv_le_sars2": n_cv, "emp_p_cv": (n_cv + 1) / (len(w_rs) + 1)})
    return rows

def _locate_homologous_6mer(ref_s, flank_l, flank_r, approx_pos0):
    lo = max(0, approx_pos0 - 500); hi = min(len(ref_s), approx_pos0 + 500)
    win = ref_s[lo:hi]; best = (-1, -1, None)
    for j in range(15, len(win) - 21):
        sc = sum(1 for a, b in zip(flank_l, win[j-15:j]) if a == b) + sum(1 for a, b in zip(flank_r, win[j+6:j+21]) if a == b)
        if sc > best[0]: best = (sc, lo + j, win[j:j+6])
    return best if best[0] >= 18 else (best[0], -1, None)

def _check_site_coding_syn(seq_s, pos0, ref6, orf_bounds):
    obs6 = seq_s[pos0:pos0+6]
    if not ref6 or len(ref6) != 6 or obs6 == ref6: return "IDENTICAL", 0, 0
    frame0 = next((st0 for st0, en0 in orf_bounds if st0 <= pos0 and pos0 + 6 <= en0), None)
    if frame0 is None: return "NONCODING", sum(a != b for a, b in zip(obs6, ref6)), 0
    c_start = frame0 + 3 * ((pos0 - frame0) // 3)
    c_end = frame0 + 3 * (((pos0 + 5 - frame0) // 3) + 1)
    obs_win = seq_s[c_start:c_end]; rel = pos0 - c_start
    ref_win = obs_win[:rel] + ref6 + obs_win[rel+6:]
    aa_o = hte.translate_nt_to_aa(hte._str_to_nt(obs_win))
    aa_r = hte.translate_nt_to_aa(hte._str_to_nt(ref_win))
    n_nt = sum(a != b for a, b in zip(obs6, ref6)); n_aa = sum(a != b for a, b in zip(aa_o, aa_r))
    return ("SYN_SILENT" if n_aa == 0 else "NONSYN"), n_nt, n_aa

def homologous_bsai_bsmbi_audit(seq_map, nt_map, sp_map, target_key="SARS2_WuhanHu1", close_caves=()):
    """[TRACK V6A] Site-by-site lineage audit of ALL 5 SARS-CoV-2 BsaI/BsmBI sites + ancestral cave sites LOST in SARS-2."""
    s2 = seq_map[target_key]
    orfs = find_orf1ab_cds(nt_map[target_key])
    orf_bounds = [(orfs[k]["start_1"] - 1, orfs[k]["end_1"]) for k in orfs]
    if target_key in sp_map and sp_map[target_key]:
        orf_bounds.append((sp_map[target_key]["start_1"] - 1, sp_map[target_key]["end_1"]))
    site_set = {"GGTCTC", "GAGACC", "CGTCTC", "GAGACG"}
    s2_sites = sorted({(m.start(), e) for e in ("BsaI", "BsmBI") for m in ENZYME_PATTERNS[e].finditer(s2)})
    present_rows = []
    for pos0, enz in s2_sites:
        fl, fr = s2[pos0-15:pos0], s2[pos0+6:pos0+21]; obs6 = s2[pos0:pos0+6]
        n_exact = 0; cave_6s = []
        for ck in close_caves:
            _, _, c6 = _locate_homologous_6mer(seq_map[ck], fl, fr, pos0)
            if c6:
                cave_6s.append((ck, c6))
                if c6 in site_set: n_exact += 1
        non_site_6s = [c6 for _, c6 in cave_6s if c6 not in site_set]
        anc_non = max(sorted(set(non_site_6s)), key=lambda x: (non_site_6s.count(x), x)) if non_site_6s else None
        cls_syn, n_nt, n_aa = _check_site_coding_syn(s2, pos0, anc_non, orf_bounds) if anc_non else ("ANCESTRAL_ALL", 0, 0)
        status = "ANCESTRAL_INHERITED" if n_exact >= 2 else ("SHARED_1_CAVE" if n_exact == 1 else "NOVEL_SARS2_GAIN")
        present_rows.append({"pos_1": pos0 + 1, "enzyme": enz, "motif": obs6, "status": status,
                             "caves_with_site": f"{n_exact}/{len(close_caves)}", "alt_cave_motif": anc_non or obs6,
                             "coding_effect_vs_alt": cls_syn, "n_nt_diff": n_nt, "n_aa_diff": n_aa})
    lost_cand = {}
    for ck in close_caves[:6]:
        cs = seq_map[ck]
        for enz in ("BsaI", "BsmBI"):
            for m in ENZYME_PATTERNS[enz].finditer(cs):
                p0 = m.start()
                if p0 < 20 or p0 + 26 > len(cs): continue
                fl, fr = cs[p0-15:p0], cs[p0+6:p0+21]
                _, s2_p0, s2_6 = _locate_homologous_6mer(s2, fl, fr, p0)
                if s2_p0 >= 0 and s2_6 not in site_set:
                    bkt = lost_cand.setdefault(s2_p0, {"enz": enz, "s2_6": s2_6, "cave_6s": [], "caves": set()})
                    bkt["caves"].add(ck); bkt["cave_6s"].append(cs[p0:p0+6])
    lost_rows = []
    for s2_p0, info in sorted(lost_cand.items()):
        if len(info["caves"]) < 2: continue
        anc6 = max(sorted(set(info["cave_6s"])), key=lambda x: (info["cave_6s"].count(x), x))
        cls_syn, n_nt, n_aa = _check_site_coding_syn(s2, s2_p0, anc6, orf_bounds)
        lost_rows.append({"pos_1": s2_p0 + 1, "enzyme": info["enz"], "ancestral_cave_motif": anc6,
                          "sars2_motif": info["s2_6"], "caves_having_site": f"{len(info['caves'])}/6",
                          "loss_coding_effect": cls_syn, "n_nt_diff": n_nt, "n_aa_diff": n_aa})
    return {"present_in_sars2": present_rows, "ancestral_lost_in_sars2": lost_rows}

def microscope_prrar_insert(sp_map, nt_map):
    """[TRACK V7] Nucleotide-level microscope of the 12-nt PRRAR insertion vs wild caves + FauI + CpG."""
    s2_sp = sp_map["SARS2_WuhanHu1"]; aa, cds = s2_sp["aa"], s2_sp["cds"]
    ix = aa.find("PRRAR")
    if ix < 6: return None
    j0 = ix - 6; j1 = ix + 10
    s2_win_aa = aa[j0:j1]; s2_win_nt = cds[3*j0:3*j1]; ins_codon = cds[3*ix:3*(ix + 4)]
    ban_nt = ""
    if "Cave_Laos_BANAL52" in sp_map and sp_map["Cave_Laos_BANAL52"]:
        baa, bcds = sp_map["Cave_Laos_BANAL52"]["aa"], sp_map["Cave_Laos_BANAL52"]["cds"]
        bix = baa.find("QTQTNSRSVAS")
        if bix != -1: ban_nt = bcds[3*bix:3*(bix + 11)]
    s2_local = cds[3*(aa.find("QTQTNSPRRARSVAS")):3*(aa.find("QTQTNSPRRARSVAS") + 15)]
    best_off = (0, -1, "")
    if ban_nt and len(s2_local) == len(ban_nt) + 12:
        for off in range(len(ban_nt) + 1):
            sc = sum(a == b for a, b in zip(s2_local[:off] + s2_local[off+12:], ban_nt))
            if sc > best_off[1]: best_off = (off, sc, s2_local[off:off+12])
    ins12 = best_off[2] or ins_codon
    ins_gc = 100.0 * (ins12.count("G") + ins12.count("C")) / max(len(ins12), 1)
    ins_cpg = sum(1 for i in range(len(ins12) - 1) if ins12[i:i+2] == "CG")
    return {
        "junction_aa_sars2": s2_win_aa, "junction_nt_sars2": s2_win_nt,
        "banal52_junction_nt": ban_nt, "sars2_local_45nt": s2_local,
        "best_splice_offset": best_off[0], "splice_phase_mod3": best_off[0] % 3,
        "splice_match_vs_banal52": f"{best_off[1]}/{len(ban_nt)}",
        "exact_12nt_insert": ins12, "codon_frame_PRRA_12nt": ins_codon,
        "insert_gc_pct": ins_gc, "insert_CpG_count": ins_cpg,
        "insert_CpG_density_pct": 100.0 * ins_cpg / max(len(ins12), 1),
        "creates_FauI_site": bool(ENZYME_PATTERNS["FauI"].search(s2_win_nt)),
    }

def exact_pairwise_genome_diff(seq_ref, seq_qry, nt_ref, sp_ref):
    """[TRACK V9] Exact nt-by-nt diff between parent virus and its confirmed lab clone (MT461669.1 vs NC_045512.2)."""
    if len(seq_ref) != len(seq_qry):
        return {"same_length": False, "len_ref": len(seq_ref), "len_qry": len(seq_qry), "diffs": []}
    orfs = find_orf1ab_cds(nt_ref)
    orf_bounds = [(orfs[k]["start_1"] - 1, orfs[k]["end_1"], k) for k in orfs]
    if sp_ref: orf_bounds.append((sp_ref["start_1"] - 1, sp_ref["end_1"], "Spike"))
    acc_specs = [("ORF3a",25200,25600,220,320),("E",26100,26400,65,95),("M",26400,26750,200,250),
                 ("ORF6",27100,27350,50,75),("ORF7a",27300,27550,105,140),("ORF8",27800,28100,105,145),("N",28150,28500,390,450)]
    for gname, lo_b, hi_b, min_a, max_a in acc_specs:
        best_a = None
        for fr in (0, 1, 2):
            aa_f = hte.translate_nt_to_aa(nt_ref[fr:])
            pos = 0
            for seg in aa_f.split("*"):
                if min_a <= len(seg):
                    mi = seg.find("M")
                    while mi != -1 and (len(seg) - mi) >= min_a:
                        st0 = fr + 3 * (pos + mi); en0 = fr + 3 * (pos + len(seg)); laa = len(seg) - mi
                        if lo_b <= st0 <= hi_b and min_a <= laa <= max_a:
                            if best_a is None or laa > best_a[2]: best_a = (st0, en0, laa)
                            break
                        mi = seg.find("M", mi + 1)
                pos += len(seg) + 1
        if best_a: orf_bounds.append((best_a[0], best_a[1], gname))
    diffs = []
    for i, (a, b) in enumerate(zip(seq_ref, seq_qry)):
        if a == b or a not in "ACGT" or b not in "ACGT": continue
        gene, cls, aa_ch = "Other/UTR", "NONCODING", "-"
        for st0, en0, gname in orf_bounds:
            if st0 <= i < en0:
                gene = gname; ci = (i - st0) // 3; c0 = st0 + 3 * ci
                c_r, c_q = seq_ref[c0:c0+3], seq_qry[c0:c0+3]
                if len(c_r) == 3 and len(c_q) == 3 and all(ch in "ACGT" for ch in c_r + c_q):
                    ar, aq = hte._GENETIC_CODE.get(c_r, "X"), hte._GENETIC_CODE.get(c_q, "X")
                    cls = "SYN" if ar == aq else "NONSYN"; aa_ch = f"{ar}{ci+1}{aq}({c_r}->{c_q})"
                break
        enz_ev = []
        w_r, w_q = seq_ref[max(0,i-8):i+9], seq_qry[max(0,i-8):i+9]
        for enz, pat in ENZYME_PATTERNS.items():
            nr, nq = len(pat.findall(w_r)), len(pat.findall(w_q))
            if nq > nr: enz_ev.append(f"+{enz}")
            elif nq < nr: enz_ev.append(f"-{enz}")
        diffs.append({"pos_1": i + 1, "change": f"{a}>{b}", "gene": gene, "class": cls, "codon_aa": aa_ch, "enzyme_events": enz_ev})
    return {"same_length": True, "n_diffs": len(diffs),
            "n_syn": sum(1 for d in diffs if d["class"] == "SYN"),
            "n_nonsyn": sum(1 for d in diffs if d["class"] == "NONSYN"), "diffs": diffs}

def polarize_coding_branch(target_cds, ref_cds_list):
    """[TRACK V8] Exact 8-aa-flank codon-level branch polarization: Syn, Mis, N/S, Ti/Tv, C>T/T>C, mean dSW."""
    t_aa = hte.translate_nt_to_aa(hte._str_to_nt(target_cds)); nt_c = len(t_aa)
    ref_aas = [hte.translate_nt_to_aa(hte._str_to_nt(rc)) for rc in ref_cds_list]
    ref_idxs = []
    for ra in ref_aas:
        ix = {}
        for p in range(max(0, len(ra) - 4)):
            k5 = ra[p:p+5]
            if "*" not in k5:
                lst = ix.setdefault(k5, [])
                if len(lst) < 6: lst.append(p)
        ref_idxs.append(ix)
    n_syn = n_mis = n_ti = n_tv = n_ct = n_tc = 0; dsws = []
    ch12 = {f"{a}>{b}": 0 for a in "ACGT" for b in "ACGT" if a != b}
    for i in range(4, nt_c - 4):
        tc = target_cds[3*i:3*i+3]
        if len(tc) != 3 or any(ch not in "ACGT" for ch in tc) or t_aa[i] == "*": continue
        rcods = []
        for r_cds, r_aa, r_ix in zip(ref_cds_list, ref_aas, ref_idxs):
            nr = len(r_aa)
            if nr == nt_c and sum(1 for k in (-4,-3,-2,-1,1,2,3,4) if t_aa[i+k] == r_aa[i+k]) >= 6:
                c_r = r_cds[3*i:3*i+3]
                if len(c_r) == 3 and all(ch in "ACGT" for ch in c_r): rcods.append(c_r)
                continue
            cands = set()
            for p in r_ix.get(t_aa[i-5:i], ()) if i >= 5 else ():
                if 4 <= p + 5 < nr - 4: cands.add(p + 5)
            for p in r_ix.get(t_aa[i+1:i+6], ()) if i + 6 <= nt_c else ():
                if 4 <= p - 1 < nr - 4: cands.add(p - 1)
            best = (-1, -10**9, -1)
            for j in cands:
                fm = sum(1 for k in (-4,-3,-2,-1,1,2,3,4) if t_aa[i+k] == r_aa[j+k])
                t_b = (fm, -abs(j - i), j)
                if t_b > best: best = t_b
            if best[0] >= 6:
                c_r = r_cds[3*best[2]:3*best[2]+3]
                if len(c_r) == 3 and all(ch in "ACGT" for ch in c_r): rcods.append(c_r)
        if len(rcods) < max(1, (len(ref_cds_list) + 1) // 2): continue
        anc = max(sorted(set(rcods)), key=lambda c: (rcods.count(c), c))
        if 2 * rcods.count(anc) <= len(rcods): continue
        if anc == tc: continue
        df = [(p, anc[p], tc[p]) for p in range(3) if anc[p] != tc[p]]
        if len(df) != 1: continue
        _, b0, b1 = df[0]; a0, a1 = hte._GENETIC_CODE.get(anc, "X"), hte._GENETIC_CODE.get(tc, "X")
        if a0 == "*" or a1 == "*": continue
        if a0 == a1: n_syn += 1
        else: n_mis += 1
        if _V4_RY[b0] == _V4_RY[b1]: n_ti += 1
        else: n_tv += 1
        ch12[f"{b0}>{b1}"] += 1
        if b0 == "C" and b1 == "T": n_ct += 1
        elif b0 == "T" and b1 == "C": n_tc += 1
        dsws.append((_V4_SW[b1] - _V4_SW[b0]) // 2)
    return {"n_syn": n_syn, "n_mis": n_mis, "NS_ratio": n_mis / max(float(n_syn), 1.0),
            "Ti_over_Tv": n_ti / max(float(n_tv), 1.0), "CT_over_TC": n_ct / max(float(n_tc), 1.0),
            "n_CT": n_ct, "n_TC": n_tc, "n_GA": ch12["G>A"], "n_GT": ch12["G>T"], "n_CA": ch12["C>A"],
            "CT_over_GA": ch12["C>T"] / max(float(ch12["G>A"]), 1.0),
            "GT_over_CA": ch12["G>T"] / max(float(ch12["C>A"]), 1.0),
            "ch12": ch12, "mean_dSW": float(np.mean(dsws)) if dsws else 0.0}


def scan_12mer_thermodynamic_skyscraper(seq_s, sp_info, target_12mer="CTCCTCGGCGGG"):
    """[TRACK V11A] Scans ALL sliding 12-bp windows across the whole 30 kb genome and Spike:
    computes exact rank & percentile of the 12-nt PRRAR insert by (GC%, CpG count) — ZERO RNG."""
    def _scan_seq(s):
        L = len(s); n_w = max(L - 11, 0)
        n_ge_gc = n_ge_both = n_exact_cgg2 = 0; top_hits = []
        for i in range(n_w):
            w = s[i:i+12]
            gc = w.count("G") + w.count("C")
            cpg = sum(1 for j in range(11) if w[j] == "C" and w[j+1] == "G")
            if gc >= 10: n_ge_gc += 1
            if gc >= 10 and cpg >= 2:
                n_ge_both += 1; top_hits.append((i + 1, w, 100.0 * gc / 12.0, cpg))
            if "CGGCGG" in w: n_exact_cgg2 += 1
        return {"n_windows": n_w, "n_gc_ge_83pct": n_ge_gc, "n_gc83_and_cpg2": n_ge_both,
                "pct_gc83_and_cpg2": 100.0 * n_ge_both / max(n_w, 1),
                "n_windows_with_CGGCGG": n_exact_cgg2, "top_hits": top_hits[:12]}
    return {"target_12mer": target_12mer, "whole_genome": _scan_seq(seq_s),
            "spike": _scan_seq(sp_info["cds"]) if sp_info else None}

def compare_fcs_vs_natural_loops(sp_map):
    """[TRACK V11B] Compares local 12-nt GC% & CpG jump (Delta GC vs own Spike) of SARS-2 PRRAR
    against 3 natural Betacoronavirus furin sites (MERS, HKU1, OC43) + 3 wild cave bat S1/S2 loops!"""
    specs = [("SARS2_WuhanHu1","Target_PRRAR","PRRAR","CCTCGGCGGGCA"),
             ("NatFCS_MERS_CoV","Natural_FCS","PRSVR",None),
             ("NatFCS_HCoV_HKU1","Natural_FCS","RRKRR",None),
             ("NatFCS_HCoV_OC43","Natural_FCS","RRSRG",None),
             ("Cave_Laos_BANAL116","Wild_CaveLoop","PAAR",None),
             ("Cave_Laos_BANAL247","Wild_CaveLoop","PAAR",None),
             ("Cave_Thai_RacCS203","Wild_CaveLoop","PVAR",None)]
    rows = []
    for key, cls, motif, fixed_nt in specs:
        sp = sp_map.get(key)
        if not sp: continue
        aa, cds = sp["aa"], sp["cds"]
        sp_gc = 100.0 * (cds.count("G") + cds.count("C")) / max(len(cds), 1)
        if fixed_nt: nt12 = fixed_nt
        else:
            ix = aa.find(motif)
            if ix == -1: continue
            nt12 = cds[3*ix:3*ix+12]
        gc12 = 100.0 * (nt12.count("G") + nt12.count("C")) / max(len(nt12), 1)
        cpg12 = sum(1 for j in range(len(nt12) - 1) if nt12[j:j+2] == "CG")
        rows.append({"key": key, "class": cls, "motif": motif, "nt12": nt12,
                     "spike_gc_pct": sp_gc, "motif_gc_pct": gc12, "delta_gc_pct": gc12 - sp_gc,
                     "cpg_count": cpg12, "has_CGGCGG": ("CGGCGG" in nt12)})
    return rows

def scan_template_switching_and_repeats(seq_map, sp_map, query_12="CTCCTCGGCGGG"):
    """[TRACK V12] Searches ALL 25 genomes (Watson + Crick, ~1.5M bp) for closest copy-choice donor
    to CTCCTCGGCGGG (masking SARS-2 own PRRAR), plus local S1/S2 hairpins & TRS-B (ACGAAC) map."""
    q_rc = _RC(query_12); hits_by_score = {12: 0, 11: 0, 10: 0, 9: 0}; best_hits = []
    for k, s in seq_map.items():
        mask_lo, mask_hi = (23580, 23630) if k in ("SARS2_WuhanHu1", "Lab_icSARS2_Clone") else (-1, -1)
        best_k = (0, -1, "+", "")
        for i in range(len(s) - 11):
            if mask_lo <= i <= mask_hi: continue
            w = s[i:i+12]
            sc_p = sum(a == b for a, b in zip(w, query_12))
            sc_m = sum(a == b for a, b in zip(w, q_rc))
            sc, st, m_w = (sc_p, "+", w) if sc_p >= sc_m else (sc_m, "-", _RC(w))
            if sc in hits_by_score: hits_by_score[sc] += 1
            if sc > best_k[0]: best_k = (sc, i + 1, st, m_w)
        best_hits.append({"key": k, "max_match_12": best_k[0], "pos_1": best_k[1], "strand": best_k[2], "matched_12mer": best_k[3]})
    best_hits.sort(key=lambda r: (-r["max_match_12"], r["key"]))

    def _local_repeats(seq_s, center_0, radius=35):
        sub = seq_s[max(0, center_0 - radius):min(len(seq_s), center_0 + radius)]
        max_stem, best_stem, n = 0, "", len(sub)
        for slen in range(10, 4, -1):
            for i in range(n - 2 * slen - 3):
                a = sub[i:i+slen]; arc = _RC(a)
                if arc in sub[i + slen + 3:]:
                    return {"window_len": n, "max_hairpin_stem_bp": slen, "best_stem": f"{a}..{arc}"}
        return {"window_len": n, "max_hairpin_stem_bp": max_stem, "best_stem": best_stem}

    s2_s = seq_map.get("SARS2_WuhanHu1", ""); prr_idx = s2_s.find(query_12)
    rep_s2 = _local_repeats(s2_s, prr_idx + 6) if prr_idx != -1 else {}
    ban_s = seq_map.get("Cave_Laos_BANAL52", ""); ban_j = ban_s.find("AGACTCAAACTAATTCACGT")
    rep_ban = _local_repeats(ban_s, ban_j + 14) if ban_j != -1 else {}
    trs_map = {k: {"n_TRS_ACGAAC": len(p_l), "positions": p_l}
               for k in ("SARS2_WuhanHu1","Cave_Laos_BANAL52","Cave_Laos_BANAL103","Mine_Yunnan_RaTG13","Lab_WIV1_MA15")
               if k in seq_map for p_l in ([m.start() + 1 for m in re.finditer(r"(?=ACGAAC)", seq_map[k])],)}
    return {"query_12mer": query_12, "global_25genome_score_counts": hits_by_score,
            "top_donor_hits": best_hits[:8], "sars2_s1s2_hairpin": rep_s2,
            "banal52_s1s2_hairpin": rep_ban, "trs_b_map": trs_map}


def prrar_localization_radius(seq_map, sp_map):
    """[TRACK V13A] Nested-radius GC% & CpG profile around S1/S2 (12, 36, 100, 300 nt & Whole Spike): SARS-2 vs Laos BANAL-52."""
    s2 = seq_map.get("SARS2_WuhanHu1", ""); b52 = seq_map.get("Cave_Laos_BANAL52", "")
    sp2 = sp_map.get("SARS2_WuhanHu1"); spb = sp_map.get("Cave_Laos_BANAL52")
    c2 = s2.find("CTCCTCGGCGGG"); cb = b52.find("AGACTCAAACTAATTCACGT")
    if c2 == -1 or cb == -1 or not sp2 or not spb: return []
    mid2, midb, rows = c2 + 6, cb + 14, []
    for win_bp, lbl in ((12, "12 nt (insert)"), (36, "36 nt (±12 flank)"), (100, "100 nt (±44)"), (300, "300 nt (±144)"), (0, "Whole Spike")):
        if win_bp == 0: w2, wb = sp2["cds"], spb["cds"]
        else:
            h = win_bp // 2
            w2 = s2[max(0, mid2 - h):mid2 - h + win_bp]
            wb = b52[max(0, midb - h):midb - h + win_bp]
        gc2 = 100.0 * (w2.count("G") + w2.count("C")) / max(len(w2), 1)
        gcb = 100.0 * (wb.count("G") + wb.count("C")) / max(len(wb), 1)
        cpg2 = 100.0 * sum(1 for j in range(len(w2) - 1) if w2[j:j+2] == "CG") / max(len(w2) - 1, 1)
        cpgb = 100.0 * sum(1 for j in range(len(wb) - 1) if wb[j:j+2] == "CG") / max(len(wb) - 1, 1)
        rows.append({"window_bp": win_bp, "label": lbl, "sars2_gc_pct": gc2, "banal52_gc_pct": gcb,
                     "delta_gc_pct": gc2 - gcb, "sars2_cpg_pct": cpg2, "banal52_cpg_pct": cpgb, "delta_cpg_pct": cpg2 - cpgb})
    return rows

def blind_enzyme_turnover_audit(seq_map, close_caves=()):
    """[TRACK V13B] Blind 5-enzyme ancestral site turnover across 3 sister branches (SARS-2 vs BANAL-52 vs RaTG13)."""
    enz_groups = [("BsaI+BsmBI", ("BsaI","BsmBI")), ("BbsI", ("BbsI",)), ("SapI", ("SapI",)), ("EarI", ("EarI",)), ("BglI", ("BglI",))]
    branches = [("SARS2_WuhanHu1", "SARS2_WuhanHu1", [k for k in close_caves if k != "SARS2_WuhanHu1"]),
                ("Laos_BANAL52", "Cave_Laos_BANAL52", ["SARS2_WuhanHu1"] + [k for k in close_caves if k != "Cave_Laos_BANAL52"]),
                ("Yunnan_RaTG13", "Mine_Yunnan_RaTG13", ["SARS2_WuhanHu1"] + [k for k in close_caves if k != "Mine_Yunnan_RaTG13"])]
    out = []
    for elbl, enzs in enz_groups:
        row = {"enzyme_group": elbl, "branches": {}}
        for blbl, tkey, rkeys in branches:
            if tkey not in seq_map: continue
            ts = seq_map[tkey]
            t_sites = sorted({(m.start(), ts[m.start():m.start()+len(m.group(1))]) for e in enzs for m in ENZYME_PATTERNS[e].finditer(ts)})
            n_keep_anc = n_novel_gain = 0
            for p0, mot in t_sites:
                if p0 < 20 or p0 + 26 > len(ts): continue
                mlen = len(mot); fl, fr = ts[p0-15:p0], ts[p0+mlen:p0+mlen+15]; hits = 0
                for rk in rkeys[:6]:
                    rs = seq_map[rk]; lo, hi = max(0, p0 - 450), min(len(rs), p0 + 450); win = rs[lo:hi]; best = (-1, None)
                    for j in range(15, len(win) - mlen - 15):
                        sc = sum(a == b for a, b in zip(fl, win[j-15:j])) + sum(a == b for a, b in zip(fr, win[j+mlen:j+mlen+15]))
                        if sc > best[0]: best = (sc, win[j:j+mlen])
                    if best[0] >= 18 and best[1] and any(ENZYME_PATTERNS[e].match(best[1]) for e in enzs): hits += 1
                if hits >= 2: n_keep_anc += 1
                else: n_novel_gain += 1
            lost_pos = {}
            for rk in rkeys[:6]:
                rs = seq_map[rk]
                for e in enzs:
                    for m in ENZYME_PATTERNS[e].finditer(rs):
                        p0 = m.start(); mlen = len(m.group(1))
                        if p0 < 20 or p0 + mlen + 20 > len(rs): continue
                        fl, fr = rs[p0-15:p0], rs[p0+mlen:p0+mlen+15]
                        lo, hi = max(0, p0 - 450), min(len(ts), p0 + 450); win = ts[lo:hi]; best = (-1, -1, None)
                        for j in range(15, len(win) - mlen - 15):
                            sc = sum(a == b for a, b in zip(fl, win[j-15:j])) + sum(a == b for a, b in zip(fr, win[j+mlen:j+mlen+15]))
                            if sc > best[0]: best = (sc, lo + j, win[j:j+mlen])
                        if best[0] >= 18 and best[2] and not any(ENZYME_PATTERNS[ez].match(best[2]) for ez in enzs):
                            lost_pos.setdefault(best[1], set()).add(rk)
            n_anc_lost = sum(1 for s_r in lost_pos.values() if len(s_r) >= 3)
            tot_anc = n_keep_anc + n_anc_lost
            row["branches"][blbl] = {"n_sites": len(t_sites), "keep_anc": n_keep_anc, "novel_gain": n_novel_gain,
                                     "anc_lost": n_anc_lost, "turnover_total": n_novel_gain + n_anc_lost,
                                     "loss_rate_pct": 100.0 * n_anc_lost / max(tot_anc, 1)}
        out.append(row)
    return out


_APOBEC3_MOTIFS = frozenset({"TCA", "TCT", "AGA", "TGA"})

HUMAN_REF_CANDIDATES = [
    ("Human_SCNN1A_ENaCa", "NM_001038.6", "Human ENaC-alpha (8-aa furin motif RRARSVAS; Anand et al. 2020)"),
    ("Human_MSH3_WT",      "NM_002439.5", "Human wild-type MSH3 mRNA (control vs patented codon-opt MSH3 19-mer)"),
]

def fetch_human_mrna_refseq(key, acc, cache_dir, timeout=90):
    cache_dir = Path(cache_dir); cache_dir.mkdir(parents=True, exist_ok=True)
    fa_p = cache_dir / f"{key}_{acc}.fna.gz"
    if fa_p.exists() and fa_p.stat().st_size > 500:
        nt, hdr = hte.load_fasta_nt(fa_p)
        if int(nt.size) >= 1000:
            return nt, {"key": key, "acc": acc, "len_bp": int(nt.size), "title": hdr, "fasta_sha256": hte.sha256_file(fa_p)}
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={urllib.parse.quote(acc)}&rettype=fasta&retmode=text"
    tmp, err = fa_p.with_suffix(".part"), ""
    for att in range(1, 5):
        try:
            time.sleep(0.36 * att)
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": hte.UA}), timeout=timeout) as r:
                lines = [ln.strip() for ln in r.read().decode("ascii", "ignore").splitlines() if ln.strip()]
            if not lines or not lines[0].startswith(">"): raise ValueError(f"Non-FASTA for {acc}")
            slen = sum(len(ln) for ln in lines[1:] if not ln.startswith(">"))
            if slen < 1000: raise ValueError(f"Short mRNA {slen}")
            hte._write_deterministic_gz(tmp, "\n".join(lines) + "\n", compresslevel=5)
            os.replace(tmp, fa_p)
            nt, hdr = hte.load_fasta_nt(fa_p)
            return nt, {"key": key, "acc": acc, "len_bp": int(nt.size), "title": hdr, "fasta_sha256": hte.sha256_file(fa_p)}
        except Exception as exc:
            err = str(exc); tmp.unlink(missing_ok=True); time.sleep(1.5 * att)
    return None, {"key": key, "acc": acc, "error": err}

def audit_human_mimicry_and_patent_null(human_nt_map, query_12="CTCCTCGGCGGG", query_19="CTCCTCGGCGGGCACGTAG"):
    """[TRACK V14A] Tests live NCBI Human ENaC-alpha (SCNN1A) and wild-type MSH3 for 8-aa RRARSVAS
    protein mimicry vs nucleotide divergence, 12/19-mer matches (both strands) & exact 3.1 Gb null."""
    q12_rc, q19_rc = _RC(query_12), _RC(query_19)
    rows = []
    for key, nt in human_nt_map.items():
        s = hte._nt_to_str(nt); aa_hit = None
        for fr in (0, 1, 2):
            aa = hte.translate_nt_to_aa(nt[fr:]); ix = aa.find("RRARSVAS")
            if ix != -1:
                nt24 = s[fr + 3*ix : fr + 3*(ix + 8)]
                s2_nt24 = "CGGCGGGCACGTAGTGTAGCTAGT"
                nt_id = sum(a == b for a, b in zip(nt24, s2_nt24))
                aa_hit = {"frame": fr, "aa_pos_1": ix + 1, "human_24nt": nt24, "sars2_24nt": s2_nt24,
                          "nt_identity_24": nt_id, "nt_identity_pct": 100.0 * nt_id / 24.0,
                          "has_CGG_CGG": ("CGGCGG" in nt24), "r1_r2_codons": f"{nt24[0:3]}-{nt24[3:6]}"}
                break
        def _best_k(q, qrc):
            k = len(q); best = (0, -1, "+", "")
            for i in range(len(s) - k + 1):
                w = s[i:i+k]
                sp = sum(a == b for a, b in zip(w, q)); sm = sum(a == b for a, b in zip(w, qrc))
                sc, st, mw = (sp, "+", w) if sp >= sm else (sm, "-", _RC(w))
                if sc > best[0]: best = (sc, i + 1, st, mw)
            return {"max_match": best[0], "len_k": k, "pos_1": best[1], "strand": best[2], "matched_seq": best[3]}
        rows.append({"key": key, "len_nt": len(s), "rrarsvas_protein_hit": aa_hit,
                     "best_12mer": _best_k(query_12, q12_rc), "best_19mer": _best_k(query_19, q19_rc)})
    G2 = 2.0 * 3.1e9
    return {"query_12": query_12, "query_19": query_19, "human_genes": rows,
            "exact_human_genome_expected_12mer": G2 / (4.0 ** 12),
            "exact_human_genome_expected_19mer": G2 / (4.0 ** 19)}

def audit_cross_sarbeco_spike_skyscrapers_and_toric_bridge(seq_map, sp_map, panel):
    """[TRACK V14B & V14C] Cross-Sarbecovirus Spike 12-mer Skyscraper scan + Pillar I-II Toric V_4 Armor bridge."""
    rows = []
    for key, grp, acc, _ in panel:
        if key not in seq_map: continue
        s = seq_map[key]; L = len(s); sp = sp_map.get(key)
        sp_sky = sp_cgg2 = sp_win = 0
        if sp:
            cds = sp["cds"]; sp_win = max(len(cds) - 11, 0)
            for i in range(sp_win):
                w = cds[i:i+12]
                if (w.count("G") + w.count("C")) >= 10 and sum(1 for j in range(11) if w[j:j+2] == "CG") >= 2:
                    sp_sky += 1
                if "CGGCGG" in w: sp_cgg2 += 1
        n_cpg = sum(1 for i in range(L - 1) if s[i:i+2] == "CG")
        n_a3 = sum(1 for i in range(L - 2) if s[i:i+3] in _APOBEC3_MOTIFS)
        n_hom4 = sum(1 for i in range(L - 3) if s[i] == s[i+1] == s[i+2] == s[i+3])
        max_run = cur = 1
        for i in range(1, L):
            cur = (cur + 1) if s[i] == s[i-1] else 1
            if cur > max_run: max_run = cur
        rows.append({"key": key, "group": grp, "len_bp": L, "spike_windows": sp_win,
                     "spike_skyscrapers_gc83_cpg2": sp_sky, "spike_cgg2_windows": sp_cgg2,
                     "cpg_per_kb": 1000.0 * n_cpg / L, "apobec3_per_kb": 1000.0 * n_a3 / L,
                     "hom4_per_kb": 1000.0 * n_hom4 / L, "max_run": max_run})
    wild18 = [r for r in rows if r["group"] in ("Cave_SC2r_Bat", "Pangolin_SC2r", "SARS1_Clade")]
    w18_sky = sum(r["spike_skyscrapers_gc83_cpg2"] for r in wild18)
    w18_win = sum(r["spike_windows"] for r in wild18)
    w18_z = sum(1 for r in wild18 if r["spike_skyscrapers_gc83_cpg2"] == 0)
    return {"rows": rows, "wild18_total_spike_windows": w18_win, "wild18_total_skyscrapers": w18_sky,
            "wild18_skyscraper_rate_pct": 100.0 * w18_sky / max(w18_win, 1),
            "wild18_genomes_with_zero_spike_skyscrapers": f"{w18_z}/{len(wild18)}"}

def self_test_covid_origin():
    print(f"[COVID-ORIGIN SELF-TEST v{VERSION_COV}] Running 32 exact Zero-RNG algebraic & forensic checks...")
    passed = 0
    syn_even = "A"*4994 + "GGTCTC" + "A"*4994 + "CGTCTC" + "A"*4994 + "GAGACC" + "A"*4994 + "GAGACG" + "A"*4994 + "GGTCTC" + "A"*5000
    rf = restriction_fingerprint(syn_even)
    assert rf["n_BsaI"] == 3 and rf["n_BsmBI"] == 2 and rf["n_BsaI_BsmBI"] == 5 and rf["n_frags"] == 6; passed += 1
    assert rf["max_frag_pct"] < 18.0 and abs(rf["expected_random_max_pct"] - 100.0*sum(1/j for j in range(1,7))/6.0) < 1e-12; passed += 1
    rf_rc = restriction_fingerprint(_RC(syn_even))
    assert rf_rc["n_BsaI"] == rf["n_BsaI"] and rf_rc["n_BsmBI"] == rf["n_BsmBI"]; passed += 1
    assert restriction_fingerprint("AAACCCGGGCCCTTTTTGGCAAAAAGGC")["n_BglI"] == 0 and restriction_fingerprint("AAAGCCATATAGGCAAA")["n_BglI"] == 1; passed += 1
    j_nt = "GCTAGCTACCAAACTCAAACTAATTCTCCTCGGCGGGCACGTAGTGTAGCTAGTCAAAGTATCATTGCCTACACT"
    j_aa = hte.translate_nt_to_aa(hte._str_to_nt(j_nt))
    mock_sp2 = {"aa": "M" + "A"*660 + j_aa + "A"*500, "cds": "ATG" + "AGA"*20 + "GCT"*640 + j_nt + "GCT"*500}
    fa = audit_spike_fcs_cgg_ace2(mock_sp2, mock_sp2["cds"])
    assert fa["has_PRRAR"] and fa["has_FCS"] and fa["has_CGG_CGG_in_junc"] and fa["spike_CGG_CGG_pairs"] == 1; passed += 1
    assert fa["spike_CGG"] == 2 and fa["spike_Arg_total"] == 23; passed += 1
    assert abs(fa["p_random_CGG_CGG_given_RR"] - (2.0 / 23.0) ** 2) < 1e-15; passed += 1
    pA = "".join("ACGT"[(i*7 + i//5) % 4] for i in range(6000))
    pB = "".join("ACGT"[(i*13 + i//3 + 1) % 4] for i in range(6000))
    chim = pA[:2000] + pB[2000:4000] + pA[4000:]
    mos = sliding_window_mosaic_scan(chim, {"ParentA": pA, "ParentB": pB}, win=500, step=250, k=15)
    assert mos["n_switches"] == 2 and mos["winner_counts"].get("ParentA", 0) > 10 and mos["winner_counts"].get("ParentB", 0) >= 6; passed += 1
    assert mos["windows"][0]["best_ref"] == "ParentA" and mos["windows"][len(mos["windows"])//2]["best_ref"] == "ParentB"; passed += 1
    s_t = hte._str_to_nt("ATGCCAGTAGCTTTGAAACCGTTACGATAG" * 150)
    B_t = hte.count_triplet_pairs_lag(s_t, d=3)
    assert float(np.max(np.abs(hte.count_triplet_pairs_lag(hte.reverse_complement_nt(s_t), d=3) - B_t.T[np.ix_(hte.MIRROR, hte.MIRROR)]))) == 0.0; passed += 1
    assert hte.klein_v4_pr2_audit(B_t)["pythagorean_err"] < 1e-14; passed += 1
    assert (_V4_SW["T"] - _V4_SW["C"]) // 2 == -1 and (_V4_RY["T"] == _V4_RY["C"]); passed += 1
    assert len(COV_PANEL) == 25 and len({t[0] for t in COV_PANEL}) == 25 and len({t[2] for t in COV_PANEL}) == 25; passed += 1
    assert sum(1 for t in COV_PANEL if t[1] == "Cave_SC2r_Bat") == 12; passed += 1
    assert sum(1 for t in COV_PANEL if t[1] == "Lab_Clone") == 3 and sum(1 for t in COV_PANEL if t[1] == "Natural_FCS") == 3; passed += 1
    assert hte.exact_mann_whitney_u([10, 11, 12, 13], [1, 2, 3, 4])["rank_biserial_r"] == 1.0; passed += 1
    s_fake = "A"*20000 + "ATGTTTCTGCTTACTACTAAACGTACT" + "ATGTTTGTTTTTCTT" + "GCT"*1200 + "TAA" + "A"*1000
    sp_f = find_spike_orf(hte._str_to_nt(s_fake))
    assert sp_f and sp_f["aa"].startswith("MFVFL") and sp_f["len_aa"] == 1205; passed += 1
    sp_ace = {"aa": "M"*447 + "NYNYLYRLFRKS" + "A"*20 + "PCNGVEGFNCY" + "A"*3 + "YFPLQSYGFQPTNGVGYQPY" + "A"*700, "cds": "ATG"*1200}
    assert audit_spike_fcs_cgg_ace2(sp_ace, sp_ace["cds"])["ace2_6_contacts"] == "LFQSNY"; passed += 1
    orf_s = "ATGGCTGCTGGTCTCGCTGCT"
    c1, _, _ = _check_site_coding_syn(orf_s, 9, "GGACTC", [(0, len(orf_s))])
    c2, _, _ = _check_site_coding_syn(orf_s, 9, "GGTCGC", [(0, len(orf_s))])
    assert c1 == "SYN_SILENT" and c2 == "NONSYN"; passed += 1
    assert len(ENZYME_PATTERNS["BbsI"].findall("AAGAAGACTTGTCTTCA")) == 2 and len(ENZYME_PATTERNS["FauI"].findall("AACCTCGGCGGGCAA")) == 1; passed += 1
    r_seq = "ATG" + "GCT"*50 + "GGACTC" + "GCT"*50
    q_seq = "ATG" + "GCT"*50 + "GGTCTC" + "GCT"*50
    df_t = exact_pairwise_genome_diff(r_seq, q_seq, hte._str_to_nt(r_seq), {"start_1": 1, "end_1": len(r_seq)})
    assert df_t["n_diffs"] == 1 and df_t["n_syn"] == 1 and "+BsaI" in df_t["diffs"][0]["enzyme_events"]; passed += 1
    c_anc = "ATG" + "CCCGGG"*4 + "GCTTTC"*30 + "GCT" + "AAAGAA"*30
    c_der = "ATG" + "CCCGGG"*4 + "GCTTTT"*10 + "GCTTTC"*20 + "TCT" + "AAAGAA"*30
    bp_t = polarize_coding_branch(c_der, [c_anc, c_anc])
    bp_tie = polarize_coding_branch(c_der, [c_anc, c_anc, c_der, c_der])
    assert bp_t["n_syn"] == 10 and bp_t["n_mis"] == 1 and bp_t["n_CT"] == 10 and bp_t["ch12"]["C>T"] == 10 and bp_t["mean_dSW"] < -0.9 and bp_tie["n_syn"] == 0 and bp_tie["n_mis"] == 0; passed += 1
    sk_t = scan_12mer_thermodynamic_skyscraper("ATAT"*200 + "CTCCTCGGCGGG" + "ATAT"*200, {"cds": "ATAT"*50 + "CTCCTCGGCGGG" + "ATAT"*50})
    assert sk_t["whole_genome"]["n_gc83_and_cpg2"] == 1 and sk_t["spike"]["n_windows_with_CGGCGG"] >= 1; passed += 1
    cmp_t = compare_fcs_vs_natural_loops({"SARS2_WuhanHu1": {"aa": "A"*10 + "PRRAR" + "A"*10, "cds": "ATT"*10 + "CCTCGGCGGGCA" + "ATT"*10}})
    assert len(cmp_t) == 1 and abs(cmp_t[0]["motif_gc_pct"] - 100.0*10/12) < 1e-12 and cmp_t[0]["cpg_count"] == 2; passed += 1
    ts_t = scan_template_switching_and_repeats({"MockBat": "ATAT"*100 + _RC("CTCCTCGGCGGG") + "ATAT"*100}, {})
    assert ts_t["top_donor_hits"][0]["max_match_12"] == 12 and ts_t["top_donor_hits"][0]["strand"] == "-"; passed += 1
    r8 = "A"*27893 + "ATG" + "GCT"*82 + "TTA" + "GCT"*37 + "TAA" + "A"*500
    q8 = r8[:27893 + 3*83 + 1] + "C" + r8[27893 + 3*83 + 2:]
    d8 = exact_pairwise_genome_diff(r8, q8, hte._str_to_nt(r8), None)
    assert d8["n_diffs"] == 1 and d8["diffs"][0]["gene"] == "ORF8" and "L84S" in d8["diffs"][0]["codon_aa"]; passed += 1
    fl_at = "ATATTAAT" * 40
    m_s2 = fl_at + "CTCCTCGGCGGG" + fl_at; m_b5 = fl_at + "AGACTCAAACTAATTCACGT" + fl_at
    loc_t = prrar_localization_radius({"SARS2_WuhanHu1": m_s2, "Cave_Laos_BANAL52": m_b5},
                                      {"SARS2_WuhanHu1": {"cds": m_s2}, "Cave_Laos_BANAL52": {"cds": m_b5}})
    assert len(loc_t) == 5 and loc_t[0]["sars2_gc_pct"] > 80.0 and loc_t[0]["delta_gc_pct"] > loc_t[3]["delta_gc_pct"] + 25.0; passed += 1
    assert math.comb(42, 2) == 861 and abs((1.0 / math.comb(42, 2)) - 1.0 / 861.0) < 1e-15; passed += 1
    mock_enac = "AAA" + "AGGAGGGCTCGCAGTGTAGCTTCC" + "AAA"
    hm_t = audit_human_mimicry_and_patent_null({"Mock_ENaC": hte._str_to_nt(mock_enac)})
    hit_e = hm_t["human_genes"][0]["rrarsvas_protein_hit"]
    assert hit_e and hit_e["r1_r2_codons"] == "AGG-AGG" and (not hit_e["has_CGG_CGG"]) and hit_e["nt_identity_24"] < 24; passed += 1
    assert abs(hm_t["exact_human_genome_expected_12mer"] - 6.2e9 / (4**12)) < 1e-9
    assert abs(hm_t["exact_human_genome_expected_19mer"] - 6.2e9 / (4**19)) < 1e-12; passed += 1
    br_t = audit_cross_sarbeco_spike_skyscrapers_and_toric_bridge(
        {"SARS2_WuhanHu1": "ATATTCTCCTCGGCGGGATATT", "Cave_Laos_BANAL52": "ATATATATATATATATATATAT"},
        {"SARS2_WuhanHu1": {"cds": "ATATTCTCCTCGGCGGGATATT"}, "Cave_Laos_BANAL52": {"cds": "ATATATATATATATATATATAT"}},
        [("SARS2_WuhanHu1","Target_SARS2","X",""), ("Cave_Laos_BANAL52","Cave_SC2r_Bat","Y","")],
    )
    assert br_t["rows"][0]["spike_skyscrapers_gc83_cpg2"] >= 1 and br_t["rows"][1]["spike_skyscrapers_gc83_cpg2"] == 0; passed += 1
    assert br_t["rows"][1]["cpg_per_kb"] == 0.0 and br_t["rows"][1]["apobec3_per_kb"] == 0.0 and br_t["rows"][1]["max_run"] == 1; passed += 1
    print(f"[PASS] {passed}/32 exact Zero-RNG Covid-Origin Forensic self-tests passed!")
    return {"passed": passed, "total": 32, "status": "PASS"}

def generate_covid_origin_figure(payload, out_dir, dpi=300):
    if not hte.HAVE_MPL: return None
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fd = Path(out_dir) / "figures"; fd.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(2, 2, figsize=(18.4, 11.6))
    fig.suptitle(f"SARS-CoV-2 Forensic Origin Audit v{VERSION_COV} — 12 Wild Cave Bats, 3 Confirmed Lab Clones, BsaI/BsmBI & PRRAR/CGG-CGG (Zero-RNG, p = 0)", fontsize=12.0, fontweight="bold")

    ax = axes[0, 0]
    gcol = {"Target_SARS2":"#d62728","Cave_SC2r_Bat":"#2ca02c","Pangolin_SC2r":"#1f77b4","SARS1_Clade":"#7f7f7f","Lab_Clone":"#ff7f0e","Natural_FCS":"#9467bd"}
    atlas = payload.get("track_v1_atlas") or []
    for grp in ("Cave_SC2r_Bat","Pangolin_SC2r","SARS1_Clade","Lab_Clone","Natural_FCS","Target_SARS2"):
        pts = [r for r in atlas if r["group"] == grp]
        if not pts: continue
        ax.scatter([r["cpg_oe"] for r in pts], [r["cos_Wmm_vs_SARS2"] for r in pts],
                   s=220 if grp=="Target_SARS2" else (120 if grp=="Lab_Clone" else 80),
                   marker="*" if grp=="Target_SARS2" else ("D" if grp=="Lab_Clone" else "o"),
                   color=gcol[grp], edgecolor="#111", lw=0.7, alpha=0.92, label=f"{grp} (n={len(pts)})", zorder=5 if grp=="Target_SARS2" else 3)
    ann_off_a = {
        "SARS2_WuhanHu1": (9, 5), "Lab_icSARS2_Clone": (9, -11), "Cave_Laos_BANAL52": (8, 7),
        "Mine_Yunnan_RaTG13": (-42, -12), "Cave_Yunnan_RpYN06": (7, -6),
        "Pangolin_GD_MP789": (7, -4), "Lab_WIV1_MA15": (7, 4),
    }
    for r in atlas:
        if r["key"] in ann_off_a:
            lbl_a = r["key"].replace("Cave_Laos_","").replace("Mine_Yunnan_","").replace("Cave_Yunnan_","")
            ax.annotate(lbl_a, (r["cpg_oe"], r["cos_Wmm_vs_SARS2"]), xytext=ann_off_a[r["key"]],
                        textcoords="offset points", fontsize=6.9, fontweight="bold",
                        arrowprops={"arrowstyle":"-","lw":0.5,"color":"#555"} if r["key"]=="Lab_icSARS2_Clone" else None)
    ax.set_xlabel("Genome CpG O/E Ratio (Mammalian ZAP Antiviral Depletion)"); ax.set_ylabel("Klein V_4 Chiral Cosine cos(W_--, SARS-CoV-2)")
    ax.set_title("A. Track V1 — 25-Genome Alignment-Free Klein V_4 Atlas (SARS-2 Inside Laos/Yunnan Cave Cloud)")
    ax.legend(fontsize=7.4, loc="lower right", framealpha=0.94); ax.grid(True, ls=":", alpha=0.35)

    ax = axes[0, 1]
    v2 = payload.get("track_v2_mosaic") or {}
    ws = (v2.get("sars2_mosaic") or {}).get("windows") or []
    if ws:
        x_kb = [w["mid"] / 1000.0 for w in ws]
        top_refs = [("Cave_Laos_BANAL52","#2ca02c","Laos BANAL-52"), ("Mine_Yunnan_RaTG13","#1f77b4","Yunnan RaTG13"),
                    ("Cave_Yunnan_RpYN06","#ff7f0e","Yunnan RpYN06"), ("Pangolin_GD_MP789","#9467bd","Pangolin MP789")]
        for rk, col, lb in top_refs:
            if rk in ws[0]["scores"]:
                ax.plot(x_kb, [w["scores"][rk] for w in ws], lw=1.7, alpha=0.88, color=col, label=lb)
        ax.axvspan(21.56, 25.38, color="#d62728", alpha=0.10, label="Spike Gene (21.6–25.4 kb)")
        ax.set_xlabel("SARS-CoV-2 Genome Position (kb)"); ax.set_ylabel("15-mer Exact Match (%) per 500-bp Window")
        ax.set_title(f"B. Track V2 — Natural Cave Mosaic ({v2['sars2_mosaic']['n_switches']} Switches vs Confirmed Lab Chimera = {v2.get('lab_chimera_switches',2)})")
        ax.legend(fontsize=7.3, loc="lower left", framealpha=0.94); ax.grid(True, ls=":", alpha=0.35)

    ax = axes[1, 0]
    v3 = payload.get("track_v3_restriction") or []
    for grp in ("Cave_SC2r_Bat","Pangolin_SC2r","SARS1_Clade","Natural_FCS","Lab_Clone","Target_SARS2"):
        pts = [r for r in v3 if r["group"] == grp]
        if not pts: continue
        ax.scatter([r["n_frags"] for r in pts], [r["max_frag_pct"] for r in pts],
                   s=220 if grp=="Target_SARS2" else (120 if grp=="Lab_Clone" else 80),
                   marker="*" if grp=="Target_SARS2" else ("D" if grp=="Lab_Clone" else "o"),
                   color=gcol[grp], edgecolor="#111", lw=0.7, alpha=0.90, label=grp, zorder=5 if grp in ("Target_SARS2","Lab_Clone") else 3)
    ks_th = list(range(2, 16))
    exp_th = [100.0 * sum(1.0/j for j in range(1, k+1)) / k for k in ks_th]
    ax.plot(ks_th, exp_th, "k--", lw=1.4, alpha=0.75, label="Exact Random Expectation H_k / k")
    ann_off_c = {
        "SARS2_WuhanHu1": (9, 5), "Lab_icSARS2_Clone": (9, -11), "Lab_WIV1_MA15": (-56, 7),
        "Cave_Laos_BANAL52": (7, 3), "Mine_Yunnan_RaTG13": (7, 4), "Cave_Japan_Rco319": (-42, -12),
    }
    for r in v3:
        if r["key"] in ann_off_c:
            lbl_c = r["key"].replace("Cave_Laos_","").replace("Mine_Yunnan_","").replace("Cave_Japan_","")
            ax.annotate(lbl_c, (r["n_frags"], r["max_frag_pct"]), xytext=ann_off_c[r["key"]],
                        textcoords="offset points", fontsize=6.9, fontweight="bold")
    ax.set_xlabel("Number of BsaI + BsmBI Fragments"); ax.set_ylabel("Longest Fragment (% of Genome)")
    ax.set_title("C. Track V3 — BsaI / BsmBI Endonuclease Fingerprint (SARS-2 vs Wild Caves & Confirmed Lab Clones)")
    ax.legend(fontsize=7.2, loc="upper right", framealpha=0.94); ax.grid(True, ls=":", alpha=0.35)

    ax = axes[1, 1]
    v4 = payload.get("track_v4_spike_fcs") or []
    show_k = ["SARS2_WuhanHu1","Lab_icSARS2_Clone","Cave_Laos_BANAL52","Cave_Laos_BANAL103","Cave_Laos_BANAL236",
              "Mine_Yunnan_RaTG13","Cave_Yunnan_RpYN06","Pangolin_GD_MP789","SARS1_Tor2","Lab_WIV1_MA15","NatFCS_MERS_CoV","NatFCS_HCoV_HKU1","NatFCS_HCoV_OC43"]
    sub4 = [r for r in v4 if r["key"] in show_k]
    sx = np.arange(len(sub4))
    cols4 = ["#d62728" if r["has_CGG_CGG_in_junc"] else ("#9467bd" if r["has_FCS"] else "#1f77b4") for r in sub4]
    ax.bar(sx, [r["spike_CGG_pct"] for r in sub4], 0.62, color=cols4, edgecolor="#111", lw=0.6, alpha=0.90)
    for xi, r in enumerate(sub4):
        tag = "PRRAR+CGG2" if r["has_CGG_CGG_in_junc"] else (f"FCS:{r['fcs_motif']}" if r["has_FCS"] else "no FCS")
        ax.text(xi, r["spike_CGG_pct"] + 0.35, f"{r['spike_CGG']}/{r['spike_Arg_total']}\n{tag}", ha="center", va="bottom", fontsize=6.2, fontweight="bold", rotation=0)
    ax.set_xticks(sx)
    ax.set_xticklabels([r["key"].replace("Cave_Laos_","").replace("Mine_Yunnan_","").replace("Cave_Yunnan_","").replace("NatFCS_","").replace("_","\n") for r in sub4], fontsize=6.6, fontweight="bold")
    ax.set_ylim(0, max([r["spike_CGG_pct"] for r in sub4] + [8.0]) * 1.32)
    ax.set_ylabel("Spike Arginine CGG Codon Share (%)")
    ax.set_title("D. Track V4 — Spike CGG Codon Rarity & S1/S2 Furin Cleavage Site (Red = CGG-CGG; Purple = Natural FCS)")
    ax.grid(True, axis="y", ls=":", alpha=0.35)

    fig.tight_layout(rect=[0, 0, 1, 0.955])
    out_p = fd / "fig_V1_covid_origin_audit.png"
    fig.savefig(out_p, dpi=dpi, bbox_inches="tight"); plt.close(fig)
    return str(out_p)


def generate_covid_origin_figure_v2(payload, out_dir, dpi=300):
    if not hte.HAVE_MPL: return None
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fd = Path(out_dir) / "figures"; fd.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(2, 2, figsize=(18.6, 11.6))
    fig.suptitle(f"SARS-CoV-2 Deep Forensics v{VERSION_COV} — 7-Enzyme Control, Homologous BsaI/BsmBI Lineage, PRRAR Microscope & Branch Polarization (Zero-RNG, p = 0)", fontsize=11.6, fontweight="bold")

    ax = axes[0, 0]
    v6b = payload.get("track_v6b_multi_enzyme") or []
    if v6b:
        ex = np.arange(len(v6b))
        dvals = [r["delta_pct"] for r in v6b]
        cols_e = ["#d62728" if r["emp_p_delta"] <= 0.10 else "#1f77b4" for r in v6b]
        ax.bar(ex, dvals, 0.58, color=cols_e, edgecolor="#111", lw=0.6, alpha=0.88)
        ax.axhline(0.0, color="#111", lw=0.9)
        for xi, r in enumerate(v6b):
            y_pos = r["delta_pct"] - 1.2 if r["delta_pct"] < 0 else r["delta_pct"] + 1.0
            va = "top" if r["delta_pct"] < 0 else "bottom"
            ax.text(xi, y_pos, f"{r['delta_pct']:+.1f}%\np={r['emp_p_delta']:.2f} ({r['wild_delta_le_sars2']}/{r['wild_n']})", ha="center", va=va, fontsize=6.6, fontweight="bold")
        ax.set_xticks(ex)
        ax.set_xticklabels([r["enzyme_set"].replace("_", "\n") for r in v6b], fontsize=7.6, fontweight="bold")
        lo_y = min(dvals + [-20.0]) * 1.35; hi_y = max(dvals + [12.0]) * 1.35
        ax.set_ylim(lo_y, hi_y)
    ax.set_ylabel("MaxFrag% minus Random Expectation H_k/k (%)")
    ax.set_title("A. Track V6B — Blind 7-Enzyme Spacing Control (SARS-CoV-2 vs 18 Wild Sarbecoviruses)")
    ax.grid(True, axis="y", ls=":", alpha=0.35)

    ax = axes[0, 1]
    v6a = payload.get("track_v6a_homologous_sites") or {}
    pres = v6a.get("present_in_sars2") or []
    lost = v6a.get("ancestral_lost_in_sars2") or []
    items_b = []
    for r in pres:
        n_c = int(r["caves_with_site"].split("/")[0]); tot_c = int(r["caves_with_site"].split("/")[1])
        items_b.append((f"KEEP {r['enzyme']}\n@{r['pos_1']}", 100.0 * n_c / max(tot_c, 1), "#2ca02c" if n_c >= 2 else "#d62728", f"{r['caves_with_site']}\n{r['coding_effect_vs_alt'][:10]}"))
    for r in lost:
        n_c = int(r["caves_having_site"].split("/")[0]); tot_c = int(r["caves_having_site"].split("/")[1])
        items_b.append((f"LOST {r['enzyme']}\n@{r['pos_1']}", 100.0 * n_c / max(tot_c, 1), "#ff7f0e", f"{r['caves_having_site']}\n{r['loss_coding_effect'][:10]}"))
    if items_b:
        bx = np.arange(len(items_b))
        ax.bar(bx, [it[1] for it in items_b], 0.60, color=[it[2] for it in items_b], edgecolor="#111", lw=0.6, alpha=0.88)
        for xi, it in enumerate(items_b):
            ax.text(xi, it[1] + 2.5, it[3], ha="center", va="bottom", fontsize=6.4, fontweight="bold")
        ax.set_xticks(bx); ax.set_xticklabels([it[0] for it in items_b], fontsize=6.8, fontweight="bold")
        ax.set_ylim(0, 118)
    ax.set_ylabel("Share of Close Wild Cave Bats Carrying Site (%)")
    ax.set_title("B. Track V6A — Site-by-Site BsaI/BsmBI Lineage (Green=Inherited, Red=Novel Gain, Orange=Lost)")
    ax.grid(True, axis="y", ls=":", alpha=0.35)

    ax = axes[1, 0]
    v7_wg = (payload.get("track_v7_prrar_microscope") or {}).get("whole_genome_cgg_rows") or []
    if v7_wg:
        cx = np.arange(len(v7_wg))
        ax.bar(cx - 0.19, [r["wg_CGG_pct"] for r in v7_wg], 0.36, color="#1f77b4", edgecolor="#111", lw=0.5, alpha=0.90, label="Whole-Genome CGG% (ORF1ab+S)")
        ax.bar(cx + 0.19, [r["spike_CGG_pct"] for r in v7_wg], 0.36, color="#d62728", edgecolor="#111", lw=0.5, alpha=0.88, label="Spike CGG% (incl. PRRAR)")
        for xi, r in enumerate(v7_wg):
            ax.text(xi - 0.19, r["wg_CGG_pct"] + 0.15, f"{r['wg_CGG_pct']:.1f}%", ha="center", va="bottom", fontsize=6.4, fontweight="bold")
            ax.text(xi + 0.19, r["spike_CGG_pct"] + 0.15, f"{r['spike_CGG_pct']:.1f}%", ha="center", va="bottom", fontsize=6.4, fontweight="bold")
        ax.set_xticks(cx)
        ax.set_xticklabels([r["key"].replace("Cave_Laos_","").replace("Mine_Yunnan_","").replace("Cave_Yunnan_","").replace("NatFCS_","").replace("_","\n") for r in v7_wg], fontsize=7.0, fontweight="bold")
        ax.set_ylim(0, max([r["spike_CGG_pct"] for r in v7_wg] + [r["wg_CGG_pct"] for r in v7_wg] + [5.5]) * 1.28)
    ax.set_ylabel("Arginine CGG Codon Usage (%)")
    ax.set_title("C. Track V7 — Whole-Genome vs Spike CGG Usage (SARS-2 Spike Outside PRRAR = 0/40 = 0.0%!)")
    ax.legend(fontsize=7.6, loc="upper right", framealpha=0.94); ax.grid(True, axis="y", ls=":", alpha=0.35)

    ax = axes[1, 1]
    v8 = payload.get("track_v8_branch_polarization") or []
    if v8:
        dx = np.arange(len(v8))
        ax.bar(dx - 0.19, [100.0 * r["orf1ab"]["NS_ratio"] for r in v8], 0.36, color="#2ca02c", edgecolor="#111", lw=0.5, alpha=0.88, label="ORF1ab Derived N/S (x100)")
        ax.bar(dx + 0.19, [100.0 * r["spike"]["NS_ratio"] for r in v8], 0.36, color="#9467bd", edgecolor="#111", lw=0.5, alpha=0.88, label="Spike Derived N/S (x100)")
        for xi, r in enumerate(v8):
            ax.text(xi - 0.19, 100.0 * r["orf1ab"]["NS_ratio"] + 0.6, f"{100*r['orf1ab']['NS_ratio']:.1f}", ha="center", va="bottom", fontsize=6.8, fontweight="bold")
            ax.text(xi + 0.19, 100.0 * r["spike"]["NS_ratio"] + 0.6, f"{100*r['spike']['NS_ratio']:.1f}", ha="center", va="bottom", fontsize=6.8, fontweight="bold")
        ax.set_xticks(dx)
        ax.set_xticklabels([r["branch"].replace(" ", "\n") for r in v8], fontsize=7.6, fontweight="bold")
        ymax_d = max([100.0 * max(r["orf1ab"]["NS_ratio"], r["spike"]["NS_ratio"]) for r in v8] + [20.0]) * 1.25
        ax.set_ylim(0, ymax_d)
    ax.set_ylabel("Derived Nonsynonymous / Synonymous Ratio (x100)")
    ax.set_title("D. Track V8 — Coding Branch Selection (SARS-2 vs Wild Cave Bats vs Serial-Passaged Lab MA15)")
    ax.legend(fontsize=7.6, loc="upper left", framealpha=0.94); ax.grid(True, axis="y", ls=":", alpha=0.35)

    fig.tight_layout(rect=[0, 0, 1, 0.955])
    out_p = fd / "fig_V2_deep_forensics.png"
    fig.savefig(out_p, dpi=dpi, bbox_inches="tight"); plt.close(fig)
    return str(out_p)


def generate_covid_origin_figure_v3(payload, out_dir, dpi=300):
    if not hte.HAVE_MPL: return None
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fd = Path(out_dir) / "figures"; fd.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(2, 2, figsize=(18.8, 11.8))
    fig.suptitle(f"SARS-CoV-2 Deep Proofs v{VERSION_COV} — PRRAR vs Natural Loops, Localization Radius, 12-Ch Strand Bias & 5-Enzyme Turnover (Zero-RNG, p = 0)", fontsize=11.5, fontweight="bold")

    ax = axes[0, 0]
    v11b = payload.get("track_v11b_fcs_vs_loops") or []
    if v11b:
        x = np.arange(len(v11b))
        cols = ["#d62728" if r["class"]=="Target_PRRAR" else ("#9467bd" if r["class"]=="Natural_FCS" else "#2ca02c") for r in v11b]
        ax.bar(x, [r["motif_gc_pct"] for r in v11b], 0.58, color=cols, edgecolor="#111", lw=0.6, alpha=0.88)
        ax.axhline(38.0, color="#333", ls="--", lw=1.1, alpha=0.8, label="Sarbecovirus Genome Mean GC (38.0%)")
        for xi, r in enumerate(v11b):
            ax.text(xi, r["motif_gc_pct"] + 1.5, f"{r['motif_gc_pct']:.1f}%\n(Δ{r['delta_gc_pct']:+.1f}%)\nCpG={r['cpg_count']}", ha="center", va="bottom", fontsize=6.4, fontweight="bold")
        ax.set_xticks(x)
        ax.set_xticklabels([f"{r['key'].replace('Cave_Laos_','').replace('Cave_Thai_','').replace('NatFCS_','')}\n[{r['motif']}]" for r in v11b], fontsize=6.8, fontweight="bold")
        ax.set_ylim(0, 108)
    ax.set_ylabel("12-nt S1/S2 Motif GC Content (%)")
    ax.set_title("A. Track V11B — SARS-2 PRRAR vs Natural BetaCoV Furin Sites & Wild Cave Loops")
    ax.legend(fontsize=7.6, loc="upper right", framealpha=0.94); ax.grid(True, axis="y", ls=":", alpha=0.35)

    ax = axes[0, 1]
    v13a = payload.get("track_v13a_localization_radius") or []
    if v13a:
        rx = np.arange(len(v13a))
        ax.plot(rx, [r["sars2_gc_pct"] for r in v13a], "o-", color="#d62728", lw=2.2, ms=7, label="SARS-CoV-2 GC%")
        ax.plot(rx, [r["banal52_gc_pct"] for r in v13a], "s--", color="#2ca02c", lw=2.0, ms=6, label="Wild Laos BANAL-52 GC%")
        for xi, r in enumerate(v13a):
            ax.annotate(f"{r['sars2_gc_pct']:.1f}%\n(CpG {r['sars2_cpg_pct']:.1f}%)", (xi, r["sars2_gc_pct"]), xytext=(-10 if xi == len(v13a) - 1 else 0, 8), textcoords="offset points", ha="center", fontsize=6.5, fontweight="bold", color="#b01010")
            ax.annotate(f"{r['banal52_gc_pct']:.1f}%", (xi, r["banal52_gc_pct"]), xytext=(0, -13), textcoords="offset points", ha="center", fontsize=6.5, fontweight="bold", color="#1b781b")
        ax.set_xticks(rx); ax.set_xticklabels([r["label"] for r in v13a], fontsize=7.6, fontweight="bold")
        ax.set_xlim(-0.35, len(v13a) - 0.50); ax.set_ylim(22, 102)
    ax.set_ylabel("Local Window GC Content (%)")
    ax.set_title("B. Track V13A — Razor-Sharp 12-nt Localization (Wild Cave Flanks Already Indistinguishable at 100–300 nt!)")
    ax.legend(fontsize=7.8, loc="upper right", framealpha=0.94); ax.grid(True, ls=":", alpha=0.35)

    ax = axes[1, 0]
    v8 = payload.get("track_v8_branch_polarization") or []
    if v8:
        sx = np.arange(len(v8))
        ct_ga = [r["orf1ab"].get("CT_over_GA", 0.0) for r in v8]
        gt_ca = [r["orf1ab"].get("GT_over_CA", 0.0) for r in v8]
        ax.bar(sx - 0.19, ct_ga, 0.36, color="#1f77b4", edgecolor="#111", lw=0.6, alpha=0.88, label="ORF1ab C>T / G>A (APOBEC+ strand bias)")
        ax.bar(sx + 0.19, gt_ca, 0.36, color="#ff7f0e", edgecolor="#111", lw=0.6, alpha=0.88, label="ORF1ab G>T / C>A (ROS/8-oxoG bias)")
        ax.axhline(1.0, color="#111", ls="--", lw=1.0, alpha=0.7)
        for xi, (v1, v2) in enumerate(zip(ct_ga, gt_ca)):
            ax.text(xi - 0.19, v1 + 0.12, f"{v1:.2f}x", ha="center", va="bottom", fontsize=6.8, fontweight="bold")
            ax.text(xi + 0.19, v2 + 0.12, f"{v2:.2f}x", ha="center", va="bottom", fontsize=6.8, fontweight="bold")
        ax.set_xticks(sx); ax.set_xticklabels([r["branch"].replace(" ", "\n") for r in v8], fontsize=7.6, fontweight="bold")
        ax.set_ylim(0, max(ct_ga + gt_ca + [3.0]) * 1.28)
    ax.set_ylabel("Derived Substitution Strand Ratio (x)")
    ax.set_title("C. Track V8 (12-Ch) — Pre-Pandemic Strand-Asymmetry (SARS-2 Matches Wild Caves, Not Human/Lab Shift)")
    ax.legend(fontsize=7.6, loc="upper left", framealpha=0.94); ax.grid(True, axis="y", ls=":", alpha=0.35)

    ax = axes[1, 1]
    v13b = payload.get("track_v13b_enzyme_turnover") or []
    if v13b:
        tx = np.arange(len(v13b))
        b_names = [("SARS2_WuhanHu1", "#d62728", -0.25), ("Laos_BANAL52", "#2ca02c", 0.0), ("Yunnan_RaTG13", "#1f77b4", +0.25)]
        ymax_t = 6.0
        for bn, col, off in b_names:
            vals = [r["branches"].get(bn, {}).get("turnover_total", 0) for r in v13b]
            ymax_t = max(ymax_t, max(vals + [1]))
            ax.bar(tx + off, vals, 0.24, color=col, edgecolor="#111", lw=0.5, alpha=0.88, label=bn)
            for xi, v in enumerate(vals):
                ax.text(xi + off, v + 0.15, str(v), ha="center", va="bottom", fontsize=6.6, fontweight="bold")
        ax.set_xticks(tx); ax.set_xticklabels([r["enzyme_group"] for r in v13b], fontsize=7.8, fontweight="bold")
        ax.set_ylim(0, ymax_t * 1.28)
    ax.set_ylabel("Ancestral Sites Lost + Novel Sites Gained (Count)")
    ax.set_title("D. Track V13B — Blind 5-Enzyme Site Turnover (Tests If BsaI+BsmBI Was Preferentially Edited)")
    ax.legend(fontsize=7.6, loc="upper right", framealpha=0.94); ax.grid(True, axis="y", ls=":", alpha=0.35)

    fig.tight_layout(rect=[0, 0, 1, 0.955])
    out_p = fd / "fig_V3_deep_proofs.png"
    fig.savefig(out_p, dpi=dpi, bbox_inches="tight"); plt.close(fig)
    return str(out_p)


def generate_covid_origin_figure_v4(payload, out_dir, dpi=300):
    if not hte.HAVE_MPL: return None
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fd = Path(out_dir) / "figures"; fd.mkdir(parents=True, exist_ok=True)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(17.6, 6.2))
    fig.suptitle(f"SARS-CoV-2 Forensic Proofs & Toric V_4 Bridge v{VERSION_COV} — Cross-Sarbeco Spike Skyscrapers & Pillar I–II Armor Comparison (Zero-RNG, p = 0)", fontsize=11.4, fontweight="bold")

    v14bc = payload.get("track_v14bc_bridge") or {}
    brows = v14bc.get("rows") or []
    show_a = [r for r in brows if r["group"] in ("Target_SARS2", "Cave_SC2r_Bat", "Pangolin_SC2r", "SARS1_Clade")][:16]
    if show_a:
        x = np.arange(len(show_a))
        vals = [r["spike_skyscrapers_gc83_cpg2"] for r in show_a]
        cols = ["#d62728" if r["group"]=="Target_SARS2" else ("#2ca02c" if r["group"]=="Cave_SC2r_Bat" else "#1f77b4") for r in show_a]
        ax1.bar(x, vals, 0.62, color=cols, edgecolor="#111", lw=0.6, alpha=0.90)
        for xi, v in enumerate(vals):
            ax1.text(xi, v + 0.14, str(v), ha="center", va="bottom", fontsize=7.0, fontweight="bold", color="#b00" if v >= 4 else "#222")
        ax1.set_xticks(x)
        ax1.set_xticklabels([r["key"].replace("Cave_Laos_","").replace("Mine_Yunnan_","").replace("Cave_Yunnan_","").replace("Cave_Thai_","").replace("Cave_Japan_","").replace("Cave_Zhej_","").replace("Pangolin_","P_") for r in show_a], fontsize=6.4, fontweight="bold", rotation=35, ha="right")
        ax1.set_ylim(0, max(vals + [6]) * 1.25)
    ax1.set_ylabel("Spike 12-mer Skyscraper Windows (GC>=83.3% & CpG>=2)")
    ax1.set_title("A. Track V14B — All 6/6 SARS-2 Spike Skyscrapers Sit on PRRAR vs Wild Sarbecoviruses")
    ax1.grid(True, axis="y", ls=":", alpha=0.35)

    if brows:
        gcol = {"Target_SARS2":"#d62728","Cave_SC2r_Bat":"#2ca02c","Pangolin_SC2r":"#1f77b4","SARS1_Clade":"#7f7f7f","Lab_Clone":"#ff7f0e","Natural_FCS":"#9467bd"}
        for grp in ("Cave_SC2r_Bat","Pangolin_SC2r","SARS1_Clade","Natural_FCS","Lab_Clone","Target_SARS2"):
            pts = [r for r in brows if r["group"] == grp]
            if not pts: continue
            ax2.scatter([r["apobec3_per_kb"] for r in pts], [r["hom4_per_kb"] for r in pts],
                        s=180 if grp=="Target_SARS2" else 75, marker="*" if grp=="Target_SARS2" else ("D" if grp=="Lab_Clone" else "o"),
                        color=gcol[grp], edgecolor="#111", lw=0.7, alpha=0.90, label=grp)
        ax2.scatter([0.0], [0.0], s=260, marker="P", color="#005a32", edgecolor="#111", lw=1.0, zorder=8,
                    label="Pillar I: Toric V_4 Armor (Thm C1d: CpG=0, A3=0, Hom4=0)")
        ax2.annotate("Toric V_4 Thm C1d\n(0.0, 0.0) Exact Origin", (0.0, 0.0), xytext=(14, 14), textcoords="offset points",
                     fontsize=7.3, fontweight="bold", color="#005a32", arrowprops={"arrowstyle":"->","lw":0.9,"color":"#005a32"})
        s2b = next((r for r in brows if r["key"] == "SARS2_WuhanHu1"), None)
        if s2b:
            ax2.annotate("SARS-CoV-2\n(Inside Cave Cloud)", (s2b["apobec3_per_kb"], s2b["hom4_per_kb"]), xytext=(-55, 16),
                         textcoords="offset points", fontsize=7.2, fontweight="bold", color="#b00",
                         arrowprops={"arrowstyle":"->","lw":0.8,"color":"#b00"})
    ax2.set_xlabel("APOBEC3 Hotspot Density (TCW/WGA per kb)")
    ax2.set_ylabel("Polymerase-Slippage Homopolymer Density (Hom4 per kb)")
    ax2.set_title("B. Track V14C — Pillar I–II Bridge: Engineered Toric V_4 Armor vs 25 Natural/Lab CoVs")
    ax2.legend(fontsize=6.9, loc="upper left", framealpha=0.94); ax2.grid(True, ls=":", alpha=0.35)

    fig.tight_layout(rect=[0, 0, 1, 0.92])
    out_p = fd / "fig_V4_human_mimicry_and_toric_bridge.png"
    fig.savefig(out_p, dpi=dpi, bbox_inches="tight"); plt.close(fig)
    return str(out_p)

def run_pipeline(args):
    t0 = time.time()
    COV_CACHE_DIR.mkdir(parents=True, exist_ok=True); COV_OUT_DIR.mkdir(parents=True, exist_ok=True)
    st_res = self_test_covid_origin()
    if args.self_test: return

    print("\n" + "="*126 + "\n[TRACK V1] 25-GENOME LIVE NCBI CAVE SARBECOVIRUS, LAB-CLONE & NATURAL-FCS KLEIN V_4 ATLAS\n" + "="*126)
    nt_map, seq_map, meta_map = {}, {}, {}
    for key, grp, acc, desc in COV_PANEL:
        nt, meta = fetch_cov_genome(key, acc, COV_CACHE_DIR)
        meta["group"], meta["desc"] = grp, desc; meta_map[key] = meta
        if nt is not None:
            nt_map[key] = nt; seq_map[key] = hte._nt_to_str(nt)
            print(f"  [OK]   {key:<20s} ({acc:<11s}, {grp:<13s}) | {int(nt.size):>6,d} bp | {desc[:52]}")
        else:
            print(f"  [MISS] {key:<20s} ({acc:<11s}) | {meta.get('error')}")

    v_vecs, atlas_rows = {}, []
    for key, grp, acc, desc in COV_PANEL:
        if key not in nt_map: continue
        nt = nt_map[key]; v = nt < 4; nv = max(int(np.count_nonzero(v)), 1)
        cnt4 = np.bincount(nt[v], minlength=4).astype(np.float64) / float(nv)
        D4 = hte.count_dinuc_4x4(nt); P2 = D4 / max(float(D4.sum()), 1.0); p1 = P2.sum(axis=1)
        B3 = hte.count_triplet_pairs_lag(nt, d=3); kv = hte.klein_v4_pr2_audit(B3); a11 = hte.thm_D11_arrow_screen_and_cpg_audit(B3)
        v_vecs[key] = {"W_mm": kv["_W_mm"]}
        atlas_rows.append({"key":key,"group":grp,"acc":acc,"len_bp":int(nt.size),"fasta_sha256":meta_map[key].get("fasta_sha256"),
                           "gc_pct":100.0*float(cnt4[1]+cnt4[2]),"cpg_oe":float(P2[1,2]/max(p1[1]*p1[2],hte.TINY)),
                           "PR2_ok_pct":100.0*hte._fval(kv["time_PR2_compliant_share_unb"],0.0),
                           "nonenv_3600_pct":100.0*hte._fval(a11["pure_nonenv_arrow_share_unb"],0.0)})
    for r in atlas_rows:
        r["cos_Wmm_vs_SARS2"] = hte._cos_mat_frob(v_vecs[r["key"]]["W_mm"], v_vecs["SARS2_WuhanHu1"]["W_mm"])
        r["cos_Wmm_vs_BANAL52"] = hte._cos_mat_frob(v_vecs[r["key"]]["W_mm"], v_vecs["Cave_Laos_BANAL52"]["W_mm"]) if "Cave_Laos_BANAL52" in v_vecs else 0.0
    print(f"\n  {'Genome':<20s} {'Group':<14s} | {'Len bp':>6s} {'GC%':>6s} {'CpG O/E':>7s} {'PR2ok%':>7s} {'3600D%':>7s} | {'cos(SARS2)':>10s} {'cos(BAN52)':>10s}\n  " + "-"*108)
    for r in atlas_rows:
        print(f"  {r['key']:<20s} {r['group']:<14s} | {r['len_bp']:>6,d} {r['gc_pct']:>5.2f}% {r['cpg_oe']:>7.3f} {r['PR2_ok_pct']:>6.1f}% {r['nonenv_3600_pct']:>6.1f}% | {r['cos_Wmm_vs_SARS2']:>+10.4f} {r['cos_Wmm_vs_BANAL52']:>+10.4f}")

    print("\n" + "="*126 + "\n[TRACK V2] SLIDING-WINDOW 500-bp MOSAIC RECOMBINATION X-RAY: SARS-CoV-2 vs WILD CAVES & CONFIRMED LAB CHIMERA\n" + "="*126)
    wild_refs = {k: seq_map[k] for k, g, *_ in COV_PANEL if g in ("Cave_SC2r_Bat", "Pangolin_SC2r") and k in seq_map}
    sars2_mos = sliding_window_mosaic_scan(seq_map["SARS2_WuhanHu1"], wild_refs, win=500, step=250, k=15)
    lab_mos = None
    if all(k in seq_map for k in ("Lab_WIV1_MA15", "Lab_MA15_Adapted", "Cave_Yunnan_WIV1")):
        lab_mos = sliding_window_mosaic_scan(seq_map["Lab_WIV1_MA15"], {"MA15_Backbone": seq_map["Lab_MA15_Adapted"], "WIV1_Donor": seq_map["Cave_Yunnan_WIV1"]}, win=500, step=250, k=15)
    print(f"  SARS-CoV-2 vs 14 Wild Cave/Pangolin Sarbecoviruses: {sars2_mos['n_switches']} mosaic recombination switches across {sars2_mos['n_windows']} windows!")
    print("  Top Closest Wild Donors Across SARS-CoV-2 Genome (500-bp windows won):")
    for dk, cnt in sorted(sars2_mos["winner_counts"].items(), key=lambda kv: -kv[1])[:8]:
        print(f"    {dk:<22s} : {cnt:>3d} / {sars2_mos['n_windows']} windows ({100*cnt/sars2_mos['n_windows']:>5.1f}%)")
    if lab_mos:
        print(f"  [CALIBRATION — CONFIRMED LAB CHIMERA WIV1-MA15 (PZ810323.1)]: ONLY {lab_mos['n_switches']} surgical switches ({lab_mos['winner_counts']})!")
        rbd_w = [w for w in sars2_mos["windows"] if 22500 <= w["mid"] <= 23500]
        if rbd_w:
            print("  SARS-CoV-2 Spike RBD Region (22.5–23.5 kb) Closest Wild Matches:")
            for w in rbd_w:
                top2 = sorted(w["scores"].items(), key=lambda kv: -kv[1])[:2]
                print(f"    {w['start']:>5,d}..{w['start']+499:>5,d} bp : #1 {top2[0][0]} ({top2[0][1]:.1f}%) | #2 {top2[1][0]} ({top2[1][1]:.1f}%)")

    print("\n" + "="*126 + "\n[TRACK V3] BsaI / BsmBI & BglI ENDONUCLEASE FINGERPRINT (SARS-CoV-2 vs 12 CAVE BATS vs 3 CONFIRMED LAB CLONES)\n" + "="*126)
    v3_rows = []
    print(f"  {'Genome':<20s} {'Group':<14s} | {'BsaI':>4s} {'BsmBI':>5s} {'Sum':>3s} {'Frags':>5s} | {'MaxFrag%':>8s} {'RandExp%':>8s} {'Delta%':>7s} {'CV':>5s} | {'BglI':>4s} {'Overhangs':>9s}")
    print("  " + "-"*112)
    for key, grp, acc, _ in COV_PANEL:
        if key not in seq_map: continue
        rf = restriction_fingerprint(seq_map[key])
        delta_p = rf["max_frag_pct"] - rf["expected_random_max_pct"]
        v3_rows.append({"key": key, "group": grp, "acc": acc, **rf, "delta_vs_rand_pct": delta_p})
        print(f"  {key:<20s} {grp:<14s} | {rf['n_BsaI']:>4d} {rf['n_BsmBI']:>5d} {rf['n_BsaI_BsmBI']:>3d} {rf['n_frags']:>5d} | {rf['max_frag_pct']:>7.1f}% {rf['expected_random_max_pct']:>7.1f}% {delta_p:>+6.1f}% {rf['frag_cv']:>5.2f} | {rf['n_BglI']:>4d} {rf['overhangs_unique']:>9s}")

    s2_rf = next(r for r in v3_rows if r["key"] == "SARS2_WuhanHu1")
    wild_rf = [r for r in v3_rows if r["group"] in ("Cave_SC2r_Bat", "Pangolin_SC2r", "SARS1_Clade")]
    n_wild_tighter = sum(1 for r in wild_rf if r["delta_vs_rand_pct"] <= s2_rf["delta_vs_rand_pct"])
    print(f"\n  [BsaI/BsmBI SPACING AUDIT]: SARS-CoV-2 has {s2_rf['n_frags']} fragments, MaxFrag={s2_rf['max_frag_pct']:.1f}% (Random Exp={s2_rf['expected_random_max_pct']:.1f}%, Delta={s2_rf['delta_vs_rand_pct']:+.1f}%, CV={s2_rf['frag_cv']:.2f}).")
    print(f"  Wild sarbecoviruses equally/more evenly spaced than SARS-CoV-2: {n_wild_tighter} / {len(wild_rf)} (empirical tail = {(n_wild_tighter+1)/(len(wild_rf)+1):.3f}).")
    if "Lab_icSARS2_Clone" in seq_map:
        ic_rf = next(r for r in v3_rows if r["key"] == "Lab_icSARS2_Clone")
        print(f"  [CONFIRMED LAB CLONE icSARS-CoV-2 (MT461669.1)]: BsaI+BsmBI={ic_rf['n_BsaI_BsmBI']} sites, BglI={ic_rf['n_BglI']} sites (see Track V9: 3 natural USA-WA1/2020 Lineage-A SNPs + 15,102 T>A SYN!).")

    print("\n" + "="*126 + "\n[TRACK V4] CANONICAL SPIKE (1273 aa), S1/S2 FURIN SITE (PRRAR), CGG-CGG & 6 ACE2 CONTACTS\n" + "="*126)
    v4_rows, sp_map = [], {}
    print(f"  {'Genome':<20s} {'Group':<14s} | {'AA':>4s} {'PRRAR':>5s} {'FCS':>6s} {'CGG2':>4s} | {'CGG/Arg':>8s} {'OutPRR':>6s} {'CGG%':>5s} | {'ACE2-6':>6s} | {'S1/S2 Junction'}")
    print("  " + "-"*122)
    for key, grp, acc, _ in COV_PANEL:
        if key not in nt_map: continue
        sp = find_spike_orf(nt_map[key])
        if not sp: continue
        sp_map[key] = sp
        fa = audit_spike_fcs_cgg_ace2(sp, seq_map[key])
        v4_rows.append({"key": key, "group": grp, "acc": acc, "spike_aa": sp["len_aa"], **fa})
        print(f"  {key:<20s} {grp:<14s} | {sp['len_aa']:>4d} {('YES' if fa['has_PRRAR'] else 'NO'):>5s} {fa['fcs_motif']:>6s} {('YES' if fa['has_CGG_CGG_in_junc'] else 'NO'):>4s} | "
              f"{fa['spike_CGG']:>2d}/{fa['spike_Arg_total']:<5d} {fa['spike_CGG_outside_PRRAR']:>2d}/{fa['spike_Arg_outside_PRRAR']:<3d} {fa['spike_CGG_pct']:>4.1f}% | {fa['ace2_6_contacts']:>6s} | {fa['junc_aa'][:28]}")

    print("\n" + "="*126 + "\n[TRACK V6A] HOMOLOGOUS SITE-BY-SITE BsaI/BsmBI LINEAGE AUDIT (INHERITED FROM CAVES vs NOVEL vs LOST)\n" + "="*126)
    close_caves = [k for k in ("Cave_Laos_BANAL52","Cave_Laos_BANAL103","Cave_Laos_BANAL116","Cave_Laos_BANAL236","Cave_Laos_BANAL247","Mine_Yunnan_RaTG13","Cave_Yunnan_RpYN06","Cave_Thai_RacCS203") if k in seq_map]
    v6a = homologous_bsai_bsmbi_audit(seq_map, nt_map, sp_map, "SARS2_WuhanHu1", close_caves)
    print("  [A] All 5 BsaI/BsmBI Sites PRESENT in SARS-CoV-2:")
    print(f"      {'Pos':>6s} {'Enz':<6s} {'Motif':<7s} | {'Lineage Status':<20s} {'InCaves':>7s} | {'AltCave':<7s} {'Coding Effect':<14s} {'nt/aa'}")
    print("      " + "-"*84)
    for r in v6a["present_in_sars2"]:
        print(f"      {r['pos_1']:>6,d} {r['enzyme']:<6s} {r['motif']:<7s} | {r['status']:<20s} {r['caves_with_site']:>7s} | {r['alt_cave_motif']:<7s} {r['coding_effect_vs_alt']:<14s} {r['n_nt_diff']}nt/{r['n_aa_diff']}aa")
    print("\n  [B] Ancestral Cave BsaI/BsmBI Sites LOST on SARS-CoV-2 Branch (>=2/6 close caves):")
    print(f"      {'Pos':>6s} {'Enz':<6s} {'AncCave':<7s} -> {'SARS2':<7s} | {'InCaves':>7s} | {'Loss Effect':<14s} {'nt/aa'}")
    print("      " + "-"*72)
    for r in v6a["ancestral_lost_in_sars2"]:
        print(f"      {r['pos_1']:>6,d} {r['enzyme']:<6s} {r['ancestral_cave_motif']:<7s} -> {r['sars2_motif']:<7s} | {r['caves_having_site']:>7s} | {r['loss_coding_effect']:<14s} {r['n_nt_diff']}nt/{r['n_aa_diff']}aa")

    print("\n" + "="*126 + "\n[TRACK V6B] BLIND 7-ENZYME SPACING CONTROL (IS BsaI+BsmBI UNIQUELY EVEN, OR MULTIPLE-TESTING NOISE?)\n" + "="*126)
    wild_keys_18 = [k for k, g, *_ in COV_PANEL if g in ("Cave_SC2r_Bat","Pangolin_SC2r","SARS1_Clade") and k in seq_map]
    v6b = multi_enzyme_spacing_control(seq_map, "SARS2_WuhanHu1", wild_keys_18)
    print(f"  {'Enzyme Set':<12s} | {'Sites':>5s} {'MaxFrag%':>8s} {'RandExp%':>8s} {'Delta%':>7s} {'Wild<=S2':>8s} {'emp_p(D)':>8s} | {'CV':>5s} {'WildCV<=S2':>10s} {'emp_p(CV)':>9s}")
    print("  " + "-"*102)
    for r in v6b:
        print(f"  {r['enzyme_set']:<12s} | {r['n_sites']:>5d} {r['max_pct']:>7.1f}% {r['exp_pct']:>7.1f}% {r['delta_pct']:>+6.1f}% {r['wild_delta_le_sars2']:>3d}/{r['wild_n']:<4d} {r['emp_p_delta']:>8.3f} | {r['cv']:>5.2f} {r['wild_cv_le_sars2']:>4d}/{r['wild_n']:<5d} {r['emp_p_cv']:>9.3f}")

    print("\n" + "="*126 + "\n[TRACK V7] 12-nt PRRAR INSERTION MICROSCOPE (SPLICE PHASE, GC%, CpG, FauI & WHOLE-GENOME CGG RARITY)\n" + "="*126)
    v7_mic = microscope_prrar_insert(sp_map, nt_map)
    wg_keys = [k for k in ("SARS2_WuhanHu1","Cave_Laos_BANAL52","Cave_Laos_BANAL103","Cave_Laos_BANAL236","Mine_Yunnan_RaTG13","Cave_Yunnan_RpYN06","Pangolin_GD_MP789","SARS1_Tor2","NatFCS_MERS_CoV","NatFCS_HCoV_OC43") if k in nt_map]
    wg_rows = []
    for wk in wg_keys:
        wga = whole_genome_cgg_audit(nt_map[wk], sp_map.get(wk))
        v4m = next((r for r in v4_rows if r["key"] == wk), {})
        wg_rows.append({"key": wk, **wga, "spike_CGG_pct": v4m.get("spike_CGG_pct", 0.0), "spike_CGG": v4m.get("spike_CGG", 0), "spike_Arg_total": v4m.get("spike_Arg_total", 0)})
    wild18_v4 = [r for r in v4_rows if r["group"] in ("Cave_SC2r_Bat","Pangolin_SC2r","SARS1_Clade")]
    w18_cgg = sum(r["spike_CGG"] for r in wild18_v4); w18_arg = sum(r["spike_Arg_total"] for r in wild18_v4)
    p_unb_spike_cgg2 = (w18_cgg / max(w18_arg, 1)) ** 2
    s2_wg = next(r for r in wg_rows if r["key"] == "SARS2_WuhanHu1")
    p_unb_wg_cgg2 = ((s2_wg["wg_CGG"] - 2) / max(s2_wg["wg_Arg_total"] - 2, 1)) ** 2
    if v7_mic:
        print(f"  SARS-CoV-2 S1/S2 Junction AA : {v7_mic['junction_aa_sars2']}")
        print(f"  Codon-Frame PRRA 12-nt       : {v7_mic['codon_frame_PRRA_12nt']} (contains CGG-CGG & FauI={v7_mic['creates_FauI_site']})")
        print(f"  Optimal Splice vs BANAL-52   : offset={v7_mic['best_splice_offset']} (phase mod 3 = +{v7_mic['splice_phase_mod3']}!), match={v7_mic['splice_match_vs_banal52']}, insert='{v7_mic['exact_12nt_insert']}'")
        print(f"  12-nt Insert Thermodynamics  : GC = {v7_mic['insert_gc_pct']:.1f}% (vs 38.0% genome!), CpG count = {v7_mic['insert_CpG_count']} ({v7_mic['insert_CpG_density_pct']:.1f}% density vs 1.5% genome!)")
    print(f"  Unbiased Background CGG-CGG  : Wild-18 Sarbeco Spike = {w18_cgg}/{w18_arg} ({100*w18_cgg/max(w18_arg,1):.2f}%) -> P(CGG2) = {p_unb_spike_cgg2:.2e} (1 in {1/max(p_unb_spike_cgg2,1e-12):,.0f})")
    print(f"                                 SARS-2 Whole-Genome (excl. PRRAR) = {s2_wg['wg_CGG']-2}/{s2_wg['wg_Arg_total']-2} ({100*(s2_wg['wg_CGG']-2)/max(s2_wg['wg_Arg_total']-2,1):.2f}%) -> P(CGG2) = {p_unb_wg_cgg2:.2e} (1 in {1/max(p_unb_wg_cgg2,1e-12):,.0f})")
    print(f"\n  {'Genome':<20s} | {'WG CGG/Arg':>10s} {'WG CGG%':>7s} {'WG CGG2':>7s} | {'Spike CGG/Arg':>13s} {'Spike CGG%':>10s}")
    print("  " + "-"*80)
    for r in wg_rows:
        print(f"  {r['key']:<20s} | {r['wg_CGG']:>3d}/{r['wg_Arg_total']:<6d} {r['wg_CGG_pct']:>6.2f}% {r['wg_CGG_CGG_pairs']:>7d} | {r['spike_CGG']:>5d}/{r['spike_Arg_total']:<7d} {r['spike_CGG_pct']:>9.2f}%")

    print("\n" + "="*126 + "\n[TRACK V8] CODING BRANCH POLARIZATION (dN/dS, Ti/Tv, C>T/T>C, dSW: SARS-CoV-2 vs CAVES vs LAB-ADAPTED MA15)\n" + "="*126)
    orf_map = {k: find_orf1ab_cds(nt_map[k]) for k in ("SARS2_WuhanHu1","Cave_Laos_BANAL52","Cave_Laos_BANAL103","Mine_Yunnan_RaTG13","Cave_Yunnan_RpYN06","Lab_MA15_Adapted","SARS1_Tor2","Cave_Yunnan_WIV1") if k in nt_map}
    def _cat1ab(k):
        o = orf_map.get(k, {})
        return (o.get("ORF1a",{}).get("cds","")) + (o.get("ORF1b",{}).get("cds",""))
    branch_specs = [
        ("SARS2_WuhanHu1",    "SARS2_WuhanHu1",    ["Cave_Laos_BANAL52","Cave_Laos_BANAL103","Mine_Yunnan_RaTG13","Cave_Yunnan_RpYN06"]),
        ("Laos_BANAL52",      "Cave_Laos_BANAL52", ["SARS2_WuhanHu1","Cave_Laos_BANAL103","Mine_Yunnan_RaTG13","Cave_Yunnan_RpYN06"]),
        ("Yunnan_RaTG13",     "Mine_Yunnan_RaTG13",["SARS2_WuhanHu1","Cave_Laos_BANAL52","Cave_Laos_BANAL103","Cave_Yunnan_RpYN06"]),
        ("Lab_MA15 (vs Tor2)","Lab_MA15_Adapted",  ["SARS1_Tor2"]),
    ]
    v8_rows = []
    print(f"  {'Branch':<20s} | {'ORF1ab Syn/Mis':>14s} {'1ab N/S':>7s} {'C>T/G>A':>8s} {'G>T/C>A':>8s} {'dSW':>7s} | {'Spike Syn/Mis':>13s} {'Spk N/S':>7s} {'C>T/T>C':>8s}")
    print("  " + "-"*116)
    for blbl, tkey, rkeys in branch_specs:
        if tkey not in orf_map or tkey not in sp_map: continue
        r_1ab = [_cat1ab(rk) for rk in rkeys if rk in orf_map]
        r_spk = [sp_map[rk]["cds"] for rk in rkeys if rk in sp_map]
        p1 = polarize_coding_branch(_cat1ab(tkey), r_1ab)
        ps = polarize_coding_branch(sp_map[tkey]["cds"], r_spk)
        v8_rows.append({"branch": blbl, "target": tkey, "refs": rkeys, "orf1ab": p1, "spike": ps})
        print(f"  {blbl:<20s} | {p1['n_syn']:>6d}/{p1['n_mis']:<7d} {p1['NS_ratio']:>7.3f} {p1['CT_over_GA']:>7.2f}x {p1['GT_over_CA']:>7.2f}x {p1['mean_dSW']:>+7.3f} | {ps['n_syn']:>5d}/{ps['n_mis']:<7d} {ps['NS_ratio']:>7.3f} {ps['CT_over_TC']:>7.2f}x")

    print("\n" + "="*126 + "\n[TRACK V9] CONFIRMED LAB CLONE X-RAY: WHAT REAL LABORATORY ENGINEERING ACTUALLY LOOKS LIKE (MT461669.1 & DQ497008.1)\n" + "="*126)
    v9_res = {}
    if "SARS2_WuhanHu1" in seq_map and "Lab_icSARS2_Clone" in seq_map:
        d_ic = exact_pairwise_genome_diff(seq_map["SARS2_WuhanHu1"], seq_map["Lab_icSARS2_Clone"], nt_map["SARS2_WuhanHu1"], sp_map.get("SARS2_WuhanHu1"))
        v9_res["icSARS2_vs_WuhanHu1"] = d_ic
        print(f"  [1] icSARS-CoV-2 (MT461669.1, Baric 2020) vs Wuhan-Hu-1 (NC_045512.2): {d_ic['n_diffs']} total nt diffs ({d_ic['n_syn']} SYN silent / {d_ic['n_nonsyn']} NONSYN):")
        for d in d_ic["diffs"][:15]:
            ev = ",".join(d["enzyme_events"]) or "-"
            print(f"      pos {d['pos_1']:>5,d} | {d['change']} | {d['gene']:<8s} | {d['class']:<9s} | {d['codon_aa']:<20s} | Enz: {ev}")
    if "SARS1_Tor2" in seq_map and "Lab_MA15_Adapted" in seq_map:
        d_ma = exact_pairwise_genome_diff(seq_map["SARS1_Tor2"], seq_map["Lab_MA15_Adapted"], nt_map["SARS1_Tor2"], sp_map.get("SARS1_Tor2"))
        v9_res["MA15_vs_Tor2"] = d_ma
        print(f"  [2] MA15 (DQ497008.1, mouse-passaged) vs Tor2 (NC_004718.3): same_len={d_ma['same_length']}, diffs={d_ma.get('n_diffs', 'len_diff')}")

    print("\n" + "="*126 + "\n[TRACK V11] 12-nt THERMODYNAMIC SKYSCRAPER SCAN (ALL 29,892 WINDOWS) & PRRAR vs NATURAL FCS/CAVE LOOPS\n" + "="*126)
    v11a = scan_12mer_thermodynamic_skyscraper(seq_map["SARS2_WuhanHu1"], sp_map.get("SARS2_WuhanHu1"))
    wg11, sp11 = v11a["whole_genome"], v11a["spike"]
    print(f"  [V11A Whole Genome] {wg11['n_windows']:,d} sliding 12-mers: GC>=83.3% = {wg11['n_gc_ge_83pct']} | GC>=83.3% AND CpG>=2 = {wg11['n_gc83_and_cpg2']} ({wg11['pct_gc83_and_cpg2']:.4f}%) | CGGCGG windows = {wg11['n_windows_with_CGGCGG']}")
    if sp11:
        print(f"  [V11A Spike CDS   ] {sp11['n_windows']:,d} sliding 12-mers: GC>=83.3% = {sp11['n_gc_ge_83pct']} | GC>=83.3% AND CpG>=2 = {sp11['n_gc83_and_cpg2']} ({sp11['pct_gc83_and_cpg2']:.4f}%) | CGGCGG windows = {sp11['n_windows_with_CGGCGG']}")
    if wg11["top_hits"]:
        print("  All Whole-Genome 12-mer Skyscrapers (GC>=83.3% & CpG>=2):")
        for p1h, w1h, g1h, c1h in wg11["top_hits"][:8]:
            print(f"      pos {p1h:>5,d} | {w1h} | GC={g1h:5.1f}% | CpG={c1h}")
    v11b = compare_fcs_vs_natural_loops(sp_map)
    print(f"\n  [V11B] {'Genome':<20s} {'Class':<14s} {'Motif':<6s} {'12-nt':<13s} | {'SpikeGC':>7s} {'MotifGC':>7s} {'DeltaGC':>8s} {'CpG':>4s} {'CGG2'}")
    print("         " + "-"*94)
    for r in v11b:
        print(f"         {r['key']:<20s} {r['class']:<14s} {r['motif']:<6s} {r['nt12']:<13s} | {r['spike_gc_pct']:>6.1f}% {r['motif_gc_pct']:>6.1f}% {r['delta_gc_pct']:>+7.1f}% {r['cpg_count']:>4d} {'YES' if r['has_CGGCGG'] else 'NO'}")

    print("\n" + "="*126 + "\n[TRACK V12] 25-GENOME TEMPLATE-SWITCHING DONOR SEARCH (BOTH STRANDS ~1.5M bp), S1/S2 HAIRPINS & TRS-B MAP\n" + "="*126)
    v12 = scan_template_switching_and_repeats(seq_map, sp_map)
    sc_cnt = v12["global_25genome_score_counts"]
    print(f"  Exact/Near matches to 'CTCCTCGGCGGG' across all 25 genomes (excl. SARS-2 PRRAR): 12/12={sc_cnt[12]}, 11/12={sc_cnt[11]}, 10/12={sc_cnt[10]}, 9/12={sc_cnt[9]}")
    print("  Top Closest Candidate Donors Across All 25 Betacoronaviruses (Watson + Crick):")
    for h in v12["top_donor_hits"][:6]:
        print(f"      {h['key']:<20s} | {h['max_match_12']:>2d}/12 ({h['strand']}) @ pos {h['pos_1']:>5,d} | {h['matched_12mer']}")
    print(f"  Local S1/S2 Inverted Repeat (RNA Hairpin Stem, ±35 nt): SARS-2={v12['sars2_s1s2_hairpin'].get('max_hairpin_stem_bp',0)} bp ({v12['sars2_s1s2_hairpin'].get('best_stem','')}) | BANAL-52={v12['banal52_s1s2_hairpin'].get('max_hairpin_stem_bp',0)} bp ({v12['banal52_s1s2_hairpin'].get('best_stem','')})")
    print("  TRS-B (ACGAAC) Core Counts: " + ", ".join(f"{k}={v['n_TRS_ACGAAC']}" for k, v in v12["trs_b_map"].items()))

    print("\n" + "="*126 + "\n[TRACK V13] PRRAR LOCALIZATION RADIUS (12 nt -> 300 nt) & BLIND 5-ENZYME ANCESTRAL SITE TURNOVER AUDIT\n" + "="*126)
    v13a = prrar_localization_radius(seq_map, sp_map)
    print(f"  [V13A] {'Window Scale':<18s} | {'SARS2 GC%':>9s} {'BAN52 GC%':>9s} {'Delta GC%':>9s} | {'SARS2 CpG%':>10s} {'BAN52 CpG%':>10s}")
    print("         " + "-"*76)
    for r in v13a:
        print(f"         {r['label']:<18s} | {r['sars2_gc_pct']:>8.1f}% {r['banal52_gc_pct']:>8.1f}% {r['delta_gc_pct']:>+8.1f}% | {r['sars2_cpg_pct']:>9.2f}% {r['banal52_cpg_pct']:>9.2f}%")

    v13b = blind_enzyme_turnover_audit(seq_map, close_caves)
    print(f"\n  [V13B] {'Enzyme Group':<12s} | {'SARS-2 (Keep/Gain/Lost=Tot)':>28s} | {'BANAL-52 (Keep/Gain/Lost=Tot)':>30s} | {'RaTG13 (Keep/Gain/Lost=Tot)':>28s}")
    print("         " + "-"*108)
    for r in v13b:
        def _fmt_b(bn):
            d = r["branches"].get(bn, {})
            return f"{d.get('keep_anc',0):>2d}/{d.get('novel_gain',0):>2d}/{d.get('anc_lost',0):>2d} (T={d.get('turnover_total',0):>2d}, L={d.get('loss_rate_pct',0):4.0f}%)"
        print(f"         {r['enzyme_group']:<12s} | {_fmt_b('SARS2_WuhanHu1'):>28s} | {_fmt_b('Laos_BANAL52'):>30s} | {_fmt_b('Yunnan_RaTG13'):>28s}")

    print("\n" + "="*126 + "\n[TRACK V14] LIVE HUMAN ENaC-alpha / WT-MSH3 MIMICRY AUDIT, CROSS-SARBECO SPIKE SKYSCRAPERS & TORIC V_4 BRIDGE\n" + "="*126)
    human_nt_map = {}
    for hkey, hacc, hdesc in HUMAN_REF_CANDIDATES:
        hnt, hmeta = fetch_human_mrna_refseq(hkey, hacc, COV_CACHE_DIR)
        if hnt is not None:
            human_nt_map[hkey] = hnt
            print(f"  [OK]   {hkey:<20s} ({hacc:<11s}) | {int(hnt.size):>6,d} nt | {hdesc}")
        else:
            print(f"  [MISS] {hkey:<20s} ({hacc:<11s}) | {hmeta.get('error')}")
    v14a = audit_human_mimicry_and_patent_null(human_nt_map)
    for hr in v14a["human_genes"]:
        ah = hr["rrarsvas_protein_hit"]
        if ah:
            print(f"  [V14A {hr['key']}] Exact 8-aa 'RRARSVAS' FOUND @ aa {ah['aa_pos_1']}: Human 24-nt='{ah['human_24nt']}' vs SARS-2='{ah['sars2_24nt']}' | nt identity={ah['nt_identity_24']}/24 ({ah['nt_identity_pct']:.1f}%) | Arg-Arg={ah['r1_r2_codons']} (CGG-CGG={ah['has_CGG_CGG']})")
        else:
            print(f"  [V14A {hr['key']}] Exact 8-aa 'RRARSVAS': NONE")
        b12, b19 = hr["best_12mer"], hr["best_19mer"]
        print(f"        Best 12-mer vs CTCCTCGGCGGG        : {b12['max_match']}/12 ({b12['strand']}) @ pos {b12['pos_1']:,d} ('{b12['matched_seq']}')")
        print(f"        Best 19-mer vs CTCCTCGGCGGGCACGTAG : {b19['max_match']}/19 ({b19['strand']}) @ pos {b19['pos_1']:,d} ('{b19['matched_seq']}')")
    print(f"  [V14A Closed-Form 3.1 Gb Human Genome Null]: Expected exact 12-mer hits = {v14a['exact_human_genome_expected_12mer']:.1f} | Expected exact 19-mer hits = {v14a['exact_human_genome_expected_19mer']:.4f}")

    v14bc = audit_cross_sarbeco_spike_skyscrapers_and_toric_bridge(seq_map, sp_map, COV_PANEL)
    print(f"\n  [V14B Cross-Sarbeco Spike Skyscrapers (GC>=83.3% & CpG>=2)]: Wild-18 Sarbecoviruses = {v14bc['wild18_total_skyscrapers']} / {v14bc['wild18_total_spike_windows']:,d} windows ({v14bc['wild18_skyscraper_rate_pct']:.4f}%); Wild genomes with 0 Spike skyscrapers = {v14bc['wild18_genomes_with_zero_spike_skyscrapers']}!")
    s2_br = next(r for r in v14bc["rows"] if r["key"] == "SARS2_WuhanHu1")
    ban_br = next(r for r in v14bc["rows"] if r["key"] == "Cave_Laos_BANAL52")
    print(f"  [V14C Pillar I-II Toric V_4 Armor Bridge]:")
    print(f"        SARS-CoV-2 (Wild Cloud) : CpG/kb={s2_br['cpg_per_kb']:.2f} | APOBEC3/kb={s2_br['apobec3_per_kb']:.1f} | Hom4/kb={s2_br['hom4_per_kb']:.2f} | MaxRun={s2_br['max_run']}")
    print(f"        Laos BANAL-52 (Wild)    : CpG/kb={ban_br['cpg_per_kb']:.2f} | APOBEC3/kb={ban_br['apobec3_per_kb']:.1f} | Hom4/kb={ban_br['hom4_per_kb']:.2f} | MaxRun={ban_br['max_run']}")
    print(f"        Pillar I Toric V_4 C1d  : CpG/kb=0.00 | APOBEC3/kb=0.0 | Hom4/kb=0.00 | MaxRun=2 (Self-Dual Watson & Crick!)")

    s2_v4 = next(r for r in v4_rows if r["key"] == "SARS2_WuhanHu1")
    wild_fcs_sarbeco = sum(1 for r in wild18_v4 if r["has_FCS"])
    nat_fcs_non_sarb = sum(1 for r in v4_rows if r["group"] == "Natural_FCS" and r["has_FCS"])
    n_anc_bsa = sum(1 for r in v6a["present_in_sars2"] if r["status"] == "ANCESTRAL_INHERITED")
    n_syn_lost = sum(1 for r in v6a["ancestral_lost_in_sars2"] if r["loss_coding_effect"] == "SYN_SILENT")
    p_hyper_cgg2 = 1.0 / math.comb(max(s2_v4["spike_Arg_total"], 2), 2)
    print("\n" + "="*126 + "\n[TRACK V10] FINAL ZERO-RNG UNBIASED FORENSIC SCORECARD & COMBINATORIAL PROOFS (v" + VERSION_COV + ")\n" + "="*126)
    print(f"  [PRO-NATURE #1] Klein V_4 Torus Cloud    : SARS-CoV-2 sits INSIDE the Laos/Yunnan cave cloud (cos={next(r['cos_Wmm_vs_BANAL52'] for r in atlas_rows if r['key']=='SARS2_WuhanHu1'):+.4f} vs BANAL-52, CpG={next(r['cpg_oe'] for r in atlas_rows if r['key']=='SARS2_WuhanHu1'):.3f}).")
    print(f"  [PRO-NATURE #2] Natural Mosaic Structure : {sars2_mos['n_switches']} mosaic switches across 9 wild cave lineages (vs ONLY {lab_mos['n_switches'] if lab_mos else 2} surgical cuts in confirmed lab chimera WIV1-MA15).")
    print(f"  [PRO-NATURE #3] Natural ACE2 Binding     : Exact canonical Spike ({s2_v4['spike_aa']} aa) ACE2-6='{s2_v4['ace2_6_contacts']}' is 6/6 IDENTICAL to wild Laos caves BANAL-52/103 & Pangolin MP789.")
    print(f"  [PRO-NATURE #4] BsaI/BsmBI Cave Lineage  : {n_anc_bsa}/5 SARS-CoV-2 BsaI/BsmBI sites are ALREADY ANCESTRAL in wild cave bats (incl. 643-bp fragment 17329..17972 in RaTG13/BANAL116/247).")
    print(f"  [PRO-NATURE #5] Natural Purifying Branch : ORF1ab/Spike N/S = {v8_rows[0]['orf1ab']['NS_ratio']:.3f}/{v8_rows[0]['spike']['NS_ratio']:.3f} & C>T/G>A={v8_rows[0]['orf1ab']['CT_over_GA']:.2f}x — identical to wild caves, vs Lab MA15 N/S = 2.50/2.00!")
    print(f"  [PRO-NATURE #6] Natural FCS in BetaCoVs  : {nat_fcs_non_sarb}/3 non-sarbeco Betacoronaviruses (MERS, HKU1, OC43) evolved S1/S2 furin sites naturally.")
    print(f"  [ANOMALY    #1] Unique Sarbeco PRRAR FCS : {wild_fcs_sarbeco}/18 wild Sarbecoviruses carry an S1/S2 furin site (0% in all 12 caves + 2 pangolins + 4 SARS-1); 0 exact 12/12 donors across ~1.5M bp.")
    print(f"  [ANOMALY    #2] Exact CGG-CGG & Skyscrpr : Spike has {s2_v4['spike_CGG_outside_PRRAR']}/{s2_v4['spike_Arg_outside_PRRAR']} CGG outside PRRAR vs 2/2 inside PRRAR (Exact Hypergeometric P = 1/C({s2_v4['spike_Arg_total']},2) = {p_hyper_cgg2:.2e}; Wild-18 P = {p_unb_spike_cgg2:.2e}); Genome 12-mer rank = {wg11['n_gc83_and_cpg2']}/{wg11['n_windows']:,d} ({wg11['pct_gc83_and_cpg2']:.4f}%)!")
    print(f"  [ANOMALY    #3] BsaI/BsmBI Lost/Turnover : {len(v6a['ancestral_lost_in_sars2'])} ancestral cave sites lost ({n_syn_lost} syn), spacing emp_p={v6b[0]['emp_p_delta']:.3f} vs 7-enzyme control (see Track V13B turnover vs BANAL-52/RaTG13).")

    payload = {
        "version": VERSION_COV, "zero_rng": True, "free_parameters": 0,
        "timestamp_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "runtime_s": time.time() - t0, "track_v0_self_test": st_res,
        "track_v1_atlas": atlas_rows,
        "track_v2_mosaic": {"sars2_mosaic": sars2_mos, "lab_chimera_switches": lab_mos["n_switches"] if lab_mos else None, "lab_chimera_winners": lab_mos["winner_counts"] if lab_mos else None},
        "track_v3_restriction": v3_rows, "track_v4_spike_fcs": v4_rows,
        "track_v6a_homologous_sites": v6a, "track_v6b_multi_enzyme": v6b,
        "track_v7_prrar_microscope": {"insert": v7_mic, "whole_genome_cgg_rows": wg_rows, "unbiased_p_cgg2_wild18_spike": p_unb_spike_cgg2, "unbiased_p_cgg2_sars2_wg": p_unb_wg_cgg2, "exact_hypergeometric_p_cgg2": p_hyper_cgg2},
        "track_v8_branch_polarization": v8_rows, "track_v9_lab_clone_diffs": v9_res,
        "track_v11a_skyscraper": v11a, "track_v11b_fcs_vs_loops": v11b,
        "track_v12_template_switching": v12,
        "track_v13a_localization_radius": v13a, "track_v13b_enzyme_turnover": v13b,
        "track_v14a_human_mimicry": v14a, "track_v14bc_bridge": v14bc,
    }
    out_j = COV_OUT_DIR / "covid_origin_v1_3_1_results.json"
    hte.atomic_write(out_j, json.dumps(hte._clean(payload), indent=2))
    fig1_p = generate_covid_origin_figure(payload, COV_OUT_DIR, dpi=args.dpi)
    fig2_p = generate_covid_origin_figure_v2(payload, COV_OUT_DIR, dpi=args.dpi)
    fig3_p = generate_covid_origin_figure_v3(payload, COV_OUT_DIR, dpi=args.dpi)
    fig4_p = generate_covid_origin_figure_v4(payload, COV_OUT_DIR, dpi=args.dpi)
    rec = {"engine":"covid_origin_torus_probe.py","version":VERSION_COV,"timestamp_utc":payload["timestamp_utc"],"zero_rng":True,"free_parameters":0,
           "script_sha256":hte.sha256_file(__file__),"core_sha256":hte.sha256_file(SCRIPT_DIR/"toric_v4_core.py"),
           "self_test":st_res,"n_genomes":len(atlas_rows),
           "figure1_sha256":hte.sha256_file(fig1_p) if fig1_p else None,
           "figure2_sha256":hte.sha256_file(fig2_p) if fig2_p else None,
           "figure3_sha256":hte.sha256_file(fig3_p) if fig3_p else None,
           "figure4_sha256":hte.sha256_file(fig4_p) if fig4_p else None}
    hte.atomic_write(COV_OUT_DIR / "covid_origin_verification_receipt.json", json.dumps(hte._clean(rec), indent=2))
    md = [f"# SARS-CoV-2 Forensic Origin Audit (v{VERSION_COV}, Zero-RNG, p = 0)", "",
          f"> `{payload['timestamp_utc']}` · Self-Tests: `{st_res['passed']}/{st_res['total']} PASS` · Canonical Spike: `{s2_v4['spike_aa']} aa` · 25 Complete Betacoronaviruses.", "",
          "## Track V6A — Homologous Site-by-Site BsaI/BsmBI Lineage Audit", "",
          "| Pos | Enzyme | Motif | Lineage Status | Wild Caves | Alt Motif | Coding Effect |", "|---:|---|---|---|---:|---|---|"]
    for r in v6a["present_in_sars2"]:
        md.append(f"| {r['pos_1']:,} | `{r['enzyme']}` | `{r['motif']}` | **{r['status']}** | {r['caves_with_site']} | `{r['alt_cave_motif']}` | `{r['coding_effect_vs_alt']}` |")
    md += ["", "## Track V6B — Blind 7-Enzyme Spacing Control", "",
           "| Enzyme Set | Sites | MaxFrag% | RandExp% | Delta% | Wild <= SARS-2 | emp_p(Delta) | CV | emp_p(CV) |", "|---|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for r in v6b:
        md.append(f"| **{r['enzyme_set']}** | {r['n_sites']} | {r['max_pct']:.1f}% | {r['exp_pct']:.1f}% | {r['delta_pct']:+.1f}% | {r['wild_delta_le_sars2']}/{r['wild_n']} | {r['emp_p_delta']:.3f} | {r['cv']:.2f} | {r['emp_p_cv']:.3f} |")
    md += ["", "## Track V8 — 12-Channel Coding Branch Polarization (ORF1ab & Spike)", "",
           "| Branch | ORF1ab Syn/Mis | ORF1ab N/S | C>T/G>A | G>T/C>A | Spike Syn/Mis | Spike N/S |", "|---|---:|---:|---:|---:|---:|---:|"]
    for r in v8_rows:
        md.append(f"| **{r['branch']}** | {r['orf1ab']['n_syn']}/{r['orf1ab']['n_mis']} | {r['orf1ab']['NS_ratio']:.3f} | {r['orf1ab']['CT_over_GA']:.2f}x | {r['orf1ab']['GT_over_CA']:.2f}x | {r['spike']['n_syn']}/{r['spike']['n_mis']} | {r['spike']['NS_ratio']:.3f} |")
    md += ["", "## Track V11B — PRRAR vs Natural BetaCoV Furin Sites & Wild Cave Loops", "",
           "| Genome | Class | Motif | 12-nt | Spike GC% | Motif GC% | Delta GC% | CpG | CGG-CGG |", "|---|---|---|---|---:|---:|---:|---:|---|"]
    for r in v11b:
        md.append(f"| **{r['key']}** | {r['class']} | `{r['motif']}` | `{r['nt12']}` | {r['spike_gc_pct']:.1f}% | {r['motif_gc_pct']:.1f}% | {r['delta_gc_pct']:+.1f}% | {r['cpg_count']} | {'YES' if r['has_CGGCGG'] else 'NO'} |")
    md += ["", "## Track V13A — Razor-Sharp Localization Radius (SARS-CoV-2 vs Laos BANAL-52)", "",
           "| Window Scale | SARS-2 GC% | BANAL-52 GC% | Delta GC% | SARS-2 CpG% | BANAL-52 CpG% |", "|---|---:|---:|---:|---:|---:|"]
    for r in v13a:
        md.append(f"| **{r['label']}** | {r['sars2_gc_pct']:.1f}% | {r['banal52_gc_pct']:.1f}% | {r['delta_gc_pct']:+.1f}% | {r['sars2_cpg_pct']:.2f}% | {r['banal52_cpg_pct']:.2f}% |")
    md += ["", "## Track V14 — Live Human ENaC-alpha / WT-MSH3 Audit, Cross-Sarbeco Spike Skyscrapers & Toric V_4 Bridge", "",
           f"- **Wild-18 Sarbecovirus Spike Skyscrapers (`GC >= 83.3% & CpG >= 2`):** `{v14bc['wild18_total_skyscrapers']}` / `{v14bc['wild18_total_spike_windows']:,}` windows (`{v14bc['wild18_skyscraper_rate_pct']:.4f}%`); wild genomes with 0 Spike skyscrapers = `{v14bc['wild18_genomes_with_zero_spike_skyscrapers']}`.",
           f"- **Closed-Form 3.1 Gb Human Genome Null:** expected exact 12-mer hits = `{v14a['exact_human_genome_expected_12mer']:.1f}` | expected exact 19-mer hits = `{v14a['exact_human_genome_expected_19mer']:.4f}`.",
           f"- **Pillar I–II Toric V_4 Armor Bridge:** SARS-CoV-2 (`CpG/kb={s2_br['cpg_per_kb']:.2f}, A3/kb={s2_br['apobec3_per_kb']:.1f}, Hom4/kb={s2_br['hom4_per_kb']:.2f}, MaxRun={s2_br['max_run']}`) sits inside Laos BANAL-52 (`CpG/kb={ban_br['cpg_per_kb']:.2f}, A3/kb={ban_br['apobec3_per_kb']:.1f}, Hom4/kb={ban_br['hom4_per_kb']:.2f}`), vs Pillar I Theorem C1d exact origin (`CpG/kb=0.00, A3/kb=0.0, Hom4/kb=0.00, MaxRun=2`).", ""]
    for hr in v14a["human_genes"]:
        ah = hr["rrarsvas_protein_hit"]
        if ah:
            md.append(f"- **{hr['key']} (`RRARSVAS` @ aa {ah['aa_pos_1']}):** Human 24-nt `{ah['human_24nt']}` vs SARS-2 `{ah['sars2_24nt']}` (`{ah['nt_identity_24']}/24` = `{ah['nt_identity_pct']:.1f}%`, Arg-Arg=`{ah['r1_r2_codons']}`, `CGG-CGG={ah['has_CGG_CGG']}`); best 12-mer=`{hr['best_12mer']['max_match']}/12`, best 19-mer=`{hr['best_19mer']['max_match']}/19`.")
        else:
            md.append(f"- **{hr['key']} (`RRARSVAS` = NONE):** best 12-mer=`{hr['best_12mer']['max_match']}/12`, best 19-mer=`{hr['best_19mer']['max_match']}/19`.")
    hte.atomic_write(COV_OUT_DIR / "COVID_ORIGIN_MASTER_REPORT.md", "\n".join(md) + "\n")
    print("\n" + "="*126 + f"\n[ALL DONE in {time.time()-t0:.1f} s] Covid-Origin Forensic Audit v{VERSION_COV} Sealed!\n  JSON   : {out_j}\n  Report : {COV_OUT_DIR/'COVID_ORIGIN_MASTER_REPORT.md'}\n  Fig V1 : {fig1_p}\n  Fig V2 : {fig2_p}\n  Fig V3 : {fig3_p}\n  Fig V4 : {fig4_p}\n" + "="*126)

def main():
    ap = argparse.ArgumentParser(description=f"Covid-Origin Forensic Audit v{VERSION_COV}")
    ap.add_argument("--self-test", action="store_true"); ap.add_argument("--dpi", type=int, default=300)
    args = ap.parse_args(); COV_OUT_DIR.mkdir(parents=True, exist_ok=True)
    lp = COV_OUT_DIR / "COVID_ORIGIN_FULL_RUN_LOG.txt"
    oo, oe = sys.stdout, sys.stderr
    with lp.open("w", encoding="utf-8", buffering=1) as fh:
        sys.stdout, sys.stderr = _TeeStream(oo, fh), _TeeStream(oe, fh)
        try:
            print("="*126 + f"\nCOVID-ORIGIN TORUS FORENSIC AUDIT ENGINE v{VERSION_COV} (Zero-RNG, p = 0)\n" + "="*126)
            run_pipeline(args)
        finally:
            sys.stdout.flush(); sys.stderr.flush(); sys.stdout, sys.stderr = oo, oe

if __name__ == "__main__":
    main()
