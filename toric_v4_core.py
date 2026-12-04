#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
TORIC V_4 KLEIN CODON-TORUS CORE KERNEL — v1.0.0 (Zero-RNG, p = 0)
Minimal, 100% self-contained algebraic & live NCBI/GDC/Ensembl data kernel shared by:
  - Pillar I  : toric_dna_codec_benchmark.py (Self-Clocking Toric V_4 DNA Archive)
  - Pillar II : covid_origin_torus_probe.py  (SARS-CoV-2 25-Genome Forensic Origin Audit)

Dependencies: Python stdlib + NumPy (+ optional Matplotlib for 300-DPI figures).
Zero external local script dependencies.

Authors: Victor Logvinovich (ORCID 0009-0007-2040-6955)
         Jean-Claude Perez  (ORCID 0000-0001-6446-2042)
"""
import gzip
import hashlib
import json
import math
import os
import re
import time
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt  # noqa: F401
    HAVE_MPL = True
except Exception:
    HAVE_MPL = False

VERSION_CORE = "1.0.0"
TINY = 1e-300
UA = f"toric-v4-standalone/{VERSION_CORE} (zero-RNG Klein-V4 DNA archive & forensics)"
SCRIPT_DIR = Path(__file__).resolve().parent
ONCO_CACHE_DIR = SCRIPT_DIR / "data_onco" / "cache"


# =====================================================================
# 1. SAFE I/O, DETERMINISTIC GZIP & CRYPTOGRAPHIC HASHING
# =====================================================================
def _finite(x):
    try:
        return x is not None and math.isfinite(float(x))
    except (TypeError, ValueError):
        return False


def _fval(x, default=np.nan):
    return float(x) if _finite(x) else default


def _clean(o):
    if isinstance(o, dict):
        return {str(k): _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, (np.floating, float)):
        v = float(o)
        return v if math.isfinite(v) else None
    if isinstance(o, np.ndarray):
        return _clean(o.tolist())
    if isinstance(o, (np.bool_, bool)):
        return bool(o)
    return o


def atomic_write(path, text):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, path)


def _write_deterministic_gz(tmp_path, text_ascii, compresslevel=5):
    with open(tmp_path, "wb") as raw_fh:
        with gzip.GzipFile(filename="", mode="wb", compresslevel=compresslevel, fileobj=raw_fh, mtime=0) as gz:
            gz.write(text_ascii.encode("ascii"))


def sha256_file(path, buf_size=4 * 1024 * 1024):
    p = Path(path)
    if not p.exists():
        return None
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        while True:
            chunk = fh.read(buf_size)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


# =====================================================================
# 2. DISCRETE CODON TORUS T_4^3 = (Z/4Z)^3 & KLEIN V_4 ALGEBRA CORE
# =====================================================================
BASES = "ACGT"
TRIPLETS = [a + b + c for a in BASES for b in BASES for c in BASES]
TRIPLET_IDX = {c: i for i, c in enumerate(TRIPLETS)}
NC = 64

NT_LUT = np.full(256, 255, dtype=np.uint8)
for _i, _b in enumerate(BASES):
    NT_LUT[ord(_b)] = _i
    NT_LUT[ord(_b.lower())] = _i

_COMP = str.maketrans("ACGT", "TGCA")
MIRROR = np.array([TRIPLET_IDX[c.translate(_COMP)[::-1]] for c in TRIPLETS], dtype=np.int64)

C_N1 = np.arange(NC) // 16
C_N2 = (np.arange(NC) // 4) % 4
C_N3 = np.arange(NC) % 4
SUF16 = 4 * C_N2 + C_N3
OUT16 = 4 * C_N1 + C_N2

_DS_PROJ = np.zeros((NC, NC), dtype=np.float64)
_DO_PROJ = np.zeros((NC, NC), dtype=np.float64)
for _s in range(16):
    _ix = np.flatnonzero(SUF16 == _s)
    _DS_PROJ[np.ix_(_ix, _ix)] = 1.0 / _ix.size
    _iy = np.flatnonzero(OUT16 == _s)
    _DO_PROJ[np.ix_(_iy, _iy)] = 1.0 / _iy.size
_DC2_PROJ = _DS_PROJ @ _DO_PROJ

_HAS_CG_TRIP = np.array(["CG" in c for c in TRIPLETS], dtype=bool)
_JUNC_CG_MASK = (C_N3[:, None] == 1) & (C_N1[None, :] == 2)
_ANY_CG_PAIR_MASK = _HAS_CG_TRIP[:, None] | _HAS_CG_TRIP[None, :] | _JUNC_CG_MASK

_GENETIC_CODE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}
_CODON_AA_ARR = np.array([_GENETIC_CODE[c] for c in TRIPLETS], dtype="<U1")


def pi_env_project(M):
    """Exact V_4-closed orthogonal screen envelope projector (rank 496; complement 3600)."""
    return _DS_PROJ @ M @ _DO_PROJ + _DO_PROJ @ M @ _DS_PROJ - _DC2_PROJ @ M @ _DC2_PROJ


def _build_wmp_env_diag_tables():
    u = np.arange(NC)[:, None]
    v = np.arange(NC)[None, :]
    ru = MIRROR[u]
    rv = MIRROR[v]
    m_I = (_DS_PROJ[u, u] * _DO_PROJ[v, v]
           + _DO_PROJ[u, u] * _DS_PROJ[v, v]
           - _DC2_PROJ[u, u] * _DC2_PROJ[v, v])
    m_T = 2.0 * _DS_PROJ[v, u] * _DO_PROJ[v, u] - (_DC2_PROJ[v, u] ** 2)
    m_R = (_DS_PROJ[rv, u] * _DO_PROJ[v, ru]
           + _DO_PROJ[rv, u] * _DS_PROJ[v, ru]
           - _DC2_PROJ[rv, u] * _DC2_PROJ[v, ru])
    m_S = (_DS_PROJ[ru, u] * _DO_PROJ[v, rv]
           + _DO_PROJ[ru, u] * _DS_PROJ[v, rv]
           - _DC2_PROJ[ru, u] * _DC2_PROJ[v, rv])
    d_env = 0.25 * (m_I - m_T + m_R - m_S)
    d_wmp = 0.25 * (1.0 - (u == v).astype(np.float64) + (v == ru).astype(np.float64))
    return d_env, d_wmp - d_env


_D_ENV_WMP_DIAG, _D_NONENV_WMP_DIAG = _build_wmp_env_diag_tables()


def _cos_mat_frob(A, B):
    na = float(np.linalg.norm(A, ord="fro"))
    nb = float(np.linalg.norm(B, ord="fro"))
    if na <= 1e-30 or nb <= 1e-30:
        return None
    return float(np.sum(A * B) / (na * nb))


def _str_to_nt(seq_str):
    return np.array([NT_LUT[ord(ch)] for ch in seq_str], dtype=np.uint8)


def _nt_to_str(nt):
    lut = np.array(list("ACGT"), dtype="<U1")
    out = np.full(nt.size, "N", dtype="<U1")
    ok = nt < 4
    out[ok] = lut[nt[ok]]
    return "".join(out.tolist())


def reverse_complement_nt(nt):
    rc = nt[::-1].copy()
    valid = rc < 4
    rc[valid] = 3 - rc[valid]
    return rc


def translate_nt_to_aa(nt):
    n_cod = int(nt.size) // 3
    out = []
    for ci in range(n_cod):
        b0, b1, b2 = int(nt[3 * ci]), int(nt[3 * ci + 1]), int(nt[3 * ci + 2])
        if b0 >= 4 or b1 >= 4 or b2 >= 4:
            out.append("X")
        else:
            out.append(_CODON_AA_ARR[(b0 << 4) | (b1 << 2) | b2])
    return "".join(out)


def load_fasta_nt(path):
    path = Path(path)
    opener = gzip.open if str(path).endswith(".gz") else open
    hdr = ""
    chunks = []
    strip_tbl = bytes.maketrans(b"", b"")
    ws_del = b"\r\n \t"
    started = False
    with opener(path, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if started:
                    break
                hdr = line[1:].decode("utf-8", "ignore").strip()
                started = True
                continue
            cleaned = line.translate(strip_tbl, ws_del)
            if cleaned:
                chunks.append(NT_LUT[np.frombuffer(cleaned, dtype=np.uint8)])
                started = True
    return (np.concatenate(chunks) if chunks else np.empty(0, dtype=np.uint8)), hdr


def count_dinuc_4x4(nt):
    L = int(nt.size)
    D = np.zeros((4, 4), dtype=np.float64)
    if L < 2:
        return D
    a, b = nt[:-1], nt[1:]
    ok = (a < 4) & (b < 4)
    if np.any(ok):
        code = (a[ok].astype(np.int32) << 2) | b[ok].astype(np.int32)
        D += np.bincount(code, minlength=16).reshape(4, 4)
    return D


def count_triplet_pairs_lag(nt, d=3, phase=None):
    L = int(nt.size)
    B = np.zeros((NC, NC), dtype=np.float64)
    if L <= d + 2:
        return B
    max_i = L - d - 2
    a0, a1, a2 = nt[:max_i], nt[1:max_i + 1], nt[2:max_i + 2]
    b0, b1, b2 = nt[d:max_i + d], nt[d + 1:max_i + d + 1], nt[d + 2:max_i + d + 2]
    ok = (a0 < 4) & (a1 < 4) & (a2 < 4) & (b0 < 4) & (b1 < 4) & (b2 < 4)
    if phase is not None:
        idx_p = np.arange(phase, max_i, 3)
        ok_p = ok[idx_p]
        if not np.any(ok_p):
            return B
        ii = idx_p[ok_p]
        u = (a0[ii].astype(np.int32) << 4) | (a1[ii].astype(np.int32) << 2) | a2[ii].astype(np.int32)
        v = (b0[ii].astype(np.int32) << 4) | (b1[ii].astype(np.int32) << 2) | b2[ii].astype(np.int32)
    else:
        if not np.any(ok):
            return B
        u = (a0[ok].astype(np.int32) << 4) | (a1[ok].astype(np.int32) << 2) | a2[ok].astype(np.int32)
        v = (b0[ok].astype(np.int32) << 4) | (b1[ok].astype(np.int32) << 2) | b2[ok].astype(np.int32)
    B += np.bincount((u << 6) | v, minlength=NC * NC).reshape(NC, NC)
    return B


def klein_energy_sd_from_null(P_null, N):
    N = float(N)
    if N <= 1.0:
        return {"W_pm": 0.0, "W_mp": 0.0, "W_mm": 0.0}
    P = np.asarray(P_null, dtype=np.float64)
    s = float(np.sum(P))
    if s <= 0.0:
        return {"W_pm": 0.0, "W_mp": 0.0, "W_mm": 0.0}
    P = P / s
    P_pp = 0.25 * (P + P.T + P.T[np.ix_(MIRROR, MIRROR)] + P[np.ix_(MIRROR, MIRROR)])
    p2 = float(np.sum(P_pp * P_pp))
    d2 = float(np.sum(np.diag(P_pp) ** 2))
    l2 = float(np.sum(P_pp[np.arange(NC), MIRROR] ** 2))
    denom = 2.0 * N * (N - 1.0)
    return {
        "W_pm": math.sqrt(max(p2 + d2 - l2, 0.0) / denom),
        "W_mp": math.sqrt(max(p2 - d2 + l2, 0.0) / denom),
        "W_mm": math.sqrt(max(p2 - d2 - l2, 0.0) / denom),
    }


def klein_v4_pr2_audit(B):
    N = float(np.sum(B))
    if N <= 0:
        return None
    M = np.asarray(B, dtype=np.float64) / N
    TP = M.T
    RP = M.T[np.ix_(MIRROR, MIRROR)]
    SP = M[np.ix_(MIRROR, MIRROR)]
    W_pp = 0.25 * (M + TP + RP + SP)
    W_pm = 0.25 * (M + TP - RP - SP)
    W_mp = 0.25 * (M - TP + RP - SP)
    W_mm = 0.25 * (M - TP - RP + SP)
    n_tot = float(np.sum(M * M))
    n_pp = float(np.sum(W_pp * W_pp))
    n_pm = float(np.sum(W_pm * W_pm))
    n_mp = float(np.sum(W_mp * W_mp))
    n_mm = float(np.sum(W_mm * W_mm))
    time_sum = n_mp + n_mm
    p_diag = float(np.trace(M))
    p_pal = float(np.sum(M[np.arange(NC), MIRROR]))
    if N > 1.0:
        fI = (N * n_tot - 1.0) / (N - 1.0)
        fT = (N * float(np.sum(M * TP)) - p_diag) / (N - 1.0)
        fR = (N * float(np.sum(M * RP)) - p_pal) / (N - 1.0)
        fS = (N * float(np.sum(M * SP))) / (N - 1.0)
        u_pp = 0.25 * (fI + fT + fR + fS)
        u_pm = 0.25 * (fI + fT - fR - fS)
        u_mp = 0.25 * (fI - fT + fR - fS)
        u_mm = 0.25 * (fI - fT - fR + fS)
    else:
        u_pp, u_pm, u_mp, u_mm = n_pp, n_pm, n_mp, n_mm
    u_time = max(u_mp, 0.0) + max(u_mm, 0.0)
    sd = klein_energy_sd_from_null(W_pp, N)
    return {
        "N": int(N), "norm2_total": n_tot,
        "norm2_W_pp": n_pp, "norm2_W_pm": n_pm, "norm2_W_mp": n_mp, "norm2_W_mm": n_mm,
        "norm2_W_pp_unb": float(u_pp), "norm2_W_pm_unb": float(u_pm),
        "norm2_W_mp_unb": float(u_mp), "norm2_W_mm_unb": float(u_mm),
        "z_iid_W_mp": (float(u_mp) / sd["W_mp"]) if sd["W_mp"] > 1e-36 else None,
        "z_iid_W_mm": (float(u_mm) / sd["W_mm"]) if sd["W_mm"] > 1e-36 else None,
        "time_PR2_compliant_share": (n_mp / time_sum) if time_sum > 1e-30 else None,
        "time_PR2_compliant_share_unb": (max(u_mp, 0.0) / u_time) if u_time > 1e-30 else None,
        "A_PR2_L1": 0.5 * float(np.sum(np.abs(M - RP))),
        "A_time_L1": 0.5 * float(np.sum(np.abs(M - TP))),
        "pythagorean_err": abs(n_tot - (n_pp + n_pm + n_mp + n_mm)),
        "_W_pm": W_pm, "_W_mp": W_mp, "_W_mm": W_mm,
    }


def thm_D11_arrow_screen_and_cpg_audit(B):
    kv = klein_v4_pr2_audit(B)
    if kv is None:
        return None
    Wmp = kv["_W_mp"]
    n_tot = float(np.sum(Wmp * Wmp))
    Wmp_env = pi_env_project(Wmp)
    Wmp_nonenv = Wmp - Wmp_env
    n_env = float(np.sum(Wmp_env * Wmp_env))
    n_nonenv = float(np.sum(Wmp_nonenv * Wmp_nonenv))
    N_b = float(kv["N"])
    if N_b > 1.0:
        B_arr = np.asarray(B, dtype=np.float64)
        n_env_unb = (N_b * N_b * n_env - float(np.sum(B_arr * _D_ENV_WMP_DIAG))) / (N_b * (N_b - 1.0))
        n_nonenv_unb = (N_b * N_b * n_nonenv - float(np.sum(B_arr * _D_NONENV_WMP_DIAG))) / (N_b * (N_b - 1.0))
    else:
        n_env_unb, n_nonenv_unb = n_env, n_nonenv
    u_sum = max(n_env_unb, 0.0) + max(n_nonenv_unb, 0.0)
    n_cgfree = float(np.sum(Wmp[~_ANY_CG_PAIR_MASK] ** 2))
    leak_T = float(np.max(np.abs(Wmp_env + Wmp_env.T)))
    leak_R = float(np.max(np.abs(Wmp_env - Wmp_env.T[np.ix_(MIRROR, MIRROR)])))
    return {
        "pure_nonenv_arrow_share": (n_nonenv / n_tot) if n_tot > 1e-30 else None,
        "pure_nonenv_arrow_share_unb": (max(n_nonenv_unb, 0.0) / u_sum) if u_sum > 1e-30 else None,
        "cpg_free_arrow_share": (n_cgfree / n_tot) if n_tot > 1e-30 else None,
        "env_pythagorean_err": abs(n_tot - (n_env + n_nonenv)),
        "env_quadrant_leak_err": max(leak_T, leak_R),
    }


def exact_signature_jacobian(nt, rate_tbl, chunk_size=2_000_000):
    L = int(nt.size)
    B0 = np.zeros((NC, NC), dtype=np.float64)
    J_flat = np.zeros(NC * NC, dtype=np.float64)
    if L < 8:
        return B0, J_flat.reshape(NC, NC), 0.0
    max_i = L - 6
    mut_mass = 0.0
    for s0 in range(1, max_i, int(chunk_size)):
        s1 = min(max_i, s0 + int(chunk_size))
        if s1 <= s0:
            continue
        ok = (
            (nt[s0 - 1:s1 - 1] < 4) & (nt[s0:s1] < 4) & (nt[s0 + 1:s1 + 1] < 4)
            & (nt[s0 + 2:s1 + 2] < 4) & (nt[s0 + 3:s1 + 3] < 4)
            & (nt[s0 + 4:s1 + 4] < 4) & (nt[s0 + 5:s1 + 5] < 4) & (nt[s0 + 6:s1 + 6] < 4)
        )
        if not np.any(ok):
            continue
        idx = np.flatnonzero(ok) + s0
        b_arr = [nt[idx + p].astype(np.int32) for p in range(-1, 7)]
        pair_old = (
            (b_arr[1] << 10) | (b_arr[2] << 8) | (b_arr[3] << 6)
            | (b_arr[4] << 4) | (b_arr[5] << 2) | b_arr[6]
        )
        B0 += np.bincount(pair_old, minlength=NC * NC).reshape(NC, NC)
        for p in range(6):
            ctx = (b_arr[p] << 4) | (b_arr[p + 1] << 2) | b_arr[p + 2]
            shift = 2 * (5 - p)
            clear_mask = ~(3 << shift)
            for b_new in range(4):
                w = rate_tbl[ctx, b_new]
                m = w > 0.0
                if not np.any(m):
                    continue
                wm = w[m]
                po = pair_old[m]
                pn = (po & clear_mask) | (b_new << shift)
                J_flat += np.bincount(pn, weights=wm, minlength=NC * NC)
                J_flat -= np.bincount(po, weights=wm, minlength=NC * NC)
                mut_mass += float(wm.sum())
    return B0, J_flat.reshape(NC, NC), mut_mass / 6.0


def exact_finite_dose_polynomial_v12(nt, rate_tbl, chunk_size=500_000):
    L = int(nt.size)
    C_flat = np.zeros((7, NC * NC), dtype=np.float64)
    if L < 8:
        return C_flat.reshape(7, NC, NC)
    row_nz = np.count_nonzero(rate_tbl > 0.0, axis=1)
    assert int(row_nz.max()) <= 1
    target_b = np.argmax(rate_tbl, axis=1).astype(np.int32)
    target_w = rate_tbl[np.arange(64), target_b]
    max_i = L - 6
    shifts = np.array([10, 8, 6, 4, 2, 0], dtype=np.int32)
    clear_masks = ~(3 << shifts)
    for s0 in range(1, max_i, int(chunk_size)):
        s1 = min(max_i, s0 + int(chunk_size))
        if s1 <= s0:
            continue
        ok = (
            (nt[s0 - 1:s1 - 1] < 4) & (nt[s0:s1] < 4) & (nt[s0 + 1:s1 + 1] < 4)
            & (nt[s0 + 2:s1 + 2] < 4) & (nt[s0 + 3:s1 + 3] < 4)
            & (nt[s0 + 4:s1 + 4] < 4) & (nt[s0 + 5:s1 + 5] < 4) & (nt[s0 + 6:s1 + 6] < 4)
        )
        if not np.any(ok):
            continue
        idx = np.flatnonzero(ok) + s0
        b_arr = [nt[idx + p].astype(np.int32) for p in range(-1, 7)]
        pair_old = (
            (b_arr[1] << 10) | (b_arr[2] << 8) | (b_arr[3] << 6)
            | (b_arr[4] << 4) | (b_arr[5] << 2) | b_arr[6]
        )
        ws = np.empty((idx.size, 6), dtype=np.float64)
        bns = np.empty((idx.size, 6), dtype=np.int32)
        mask6 = np.zeros(idx.size, dtype=np.int32)
        for p in range(6):
            ctx = (b_arr[p] << 4) | (b_arr[p + 1] << 2) | b_arr[p + 2]
            wp = target_w[ctx]
            ws[:, p] = wp
            bns[:, p] = target_b[ctx]
            mask6 |= ((wp > 0.0).astype(np.int32) << p)
        m0 = (mask6 == 0)
        if np.any(m0):
            C_flat[0] += np.bincount(pair_old[m0], minlength=NC * NC)
        for mk in np.unique(mask6[~m0]):
            mk_i = int(mk)
            sel = np.flatnonzero(mask6 == mk_i)
            po_s, ws_s, bns_s = pair_old[sel], ws[sel], bns[sel]
            active = [p for p in range(6) if (mk_i >> p) & 1]
            k_act = len(active)
            for sub in range(1 << k_act):
                mut_pos = [active[j] for j in range(k_act) if (sub >> j) & 1]
                unm_pos = [active[j] for j in range(k_act) if not ((sub >> j) & 1)]
                deg_s = len(mut_pos)
                pair_s = po_s.copy()
                w_prod = np.ones(sel.size, dtype=np.float64)
                for p in mut_pos:
                    pair_s = (pair_s & clear_masks[p]) | (bns_s[:, p] << shifts[p])
                    w_prod *= ws_s[:, p]
                poly = np.zeros((sel.size, k_act + 1), dtype=np.float64)
                poly[:, deg_s] = w_prod
                for q in unm_pos:
                    wq = ws_s[:, q]
                    for d_i in range(k_act, 0, -1):
                        poly[:, d_i] -= wq * poly[:, d_i - 1]
                for m_deg in range(deg_s, k_act + 1):
                    col_w = poly[:, m_deg]
                    if np.any(col_w != 0.0):
                        C_flat[m_deg] += np.bincount(pair_s, weights=col_w, minlength=NC * NC)
    return C_flat.reshape(7, NC, NC)


def exact_mann_whitney_u(x, y):
    xa = np.asarray([float(v) for v in x if _finite(v)], dtype=np.float64)
    ya = np.asarray([float(v) for v in y if _finite(v)], dtype=np.float64)
    n1, n2 = int(xa.size), int(ya.size)
    if n1 < 2 or n2 < 2:
        return None
    all_v = np.concatenate([xa, ya])
    order = np.argsort(all_v, kind="mergesort")
    sv = all_v[order]
    n = n1 + n2
    ranks = np.empty(n, dtype=np.float64)
    tie_cubed = 0.0
    i = 0
    while i < n:
        j = i + 1
        while j < n and sv[j] == sv[i]:
            j += 1
        if j - i > 1:
            tie_cubed += float((j - i) ** 3 - (j - i))
        ranks[order[i:j]] = 0.5 * (i + 1 + j)
        i = j
    U1 = float(np.sum(ranks[:n1])) - 0.5 * n1 * (n1 + 1)
    U2 = float(n1 * n2) - U1
    U_min = min(U1, U2)
    r_rb = (U1 - U2) / float(n1 * n2)
    if tie_cubed == 0.0 and n <= 80:
        u_int = int(round(U_min))
        dp = np.zeros((n1 + 1, u_int + 1), dtype=np.float64)
        dp[0, 0] = 1.0
        for item_idx in range(1, n + 1):
            for k in range(min(item_idx, n1), 0, -1):
                shift = item_idx - k
                if shift <= u_int:
                    dp[k, shift:] += dp[k - 1, :u_int + 1 - shift]
        tail_le = float(np.sum(dp[n1, :])) / float(math.comb(n, n1))
        p_val = min(1.0, 2.0 * tail_le) if u_int * 2 < n1 * n2 else 1.0
        method = "exact_dp"
    else:
        mu_u = 0.5 * n1 * n2
        var_u = (n1 * n2 / 12.0) * ((n + 1.0) - tie_cubed / max(float(n * (n - 1)), 1.0))
        z = (abs(U1 - mu_u) - 0.5) / math.sqrt(max(var_u, 1e-30))
        p_val = min(1.0, math.erfc(max(z, 0.0) / math.sqrt(2.0)))
        method = "tie_corrected_normal"
    return {
        "n1": n1, "n2": n2,
        "median1": float(np.median(xa)), "median2": float(np.median(ya)),
        "rank_biserial_r": float(r_rb), "p_twosided": float(p_val), "method": method,
    }


# =====================================================================
# 3. SBS1 CpG CLOCK OPERATOR, 60-GENE PANEL & LIVE NCBI/GDC/ENSEMBL IO
# =====================================================================
def _build_sbs1_cpg_operator():
    t = np.zeros((64, 4), dtype=np.float64)
    for a in range(4):
        t[(a << 4) | (1 << 2) | 2, 3] = 1.0
    for c in range(4):
        t[(1 << 4) | (2 << 2) | c, 0] = 1.0
    return {"SBS1_CpG_Clock_sym": {"rates": t, "strand_mode": "symmetric", "desc": "COSMIC SBS1 5mC->T aging clock"}}


ONCO_OPERATORS = _build_sbs1_cpg_operator()

HUMAN_GENE_PANEL = [
    ("TP53", "TSG", "NM_000546", "-", "p53 guardian"), ("BRCA1", "TSG", "NM_007294", "-", "HR repair"),
    ("BRCA2", "TSG", "NM_000059", "+", "HR repair"), ("RB1", "TSG", "NM_000321", "+", "Checkpoint"),
    ("APC", "TSG", "NM_000038", "+", "Wnt gatekeeper"), ("PTEN", "TSG", "NM_000314", "+", "PI3K phosphatase"),
    ("CDKN2A", "TSG", "NM_000077", "-", "CDK inhibitor"), ("VHL", "TSG", "NM_000551", "+", "HIF E3 ligase"),
    ("SMAD4", "TSG", "NM_005359", "+", "TGF-beta TSG"), ("ATM", "TSG", "NM_000051", "+", "DNA damage kinase"),
    ("STK11", "TSG", "NM_000455", "+", "LKB1 lung TSG"), ("MLH1", "TSG", "NM_000249", "+", "Mismatch repair"),
    ("NF1", "TSG", "NM_000267", "+", "Neurofibromin"), ("NF2", "TSG", "NM_000268", "+", "Merlin Hippo TSG"),
    ("FBXW7", "TSG", "NM_033632", "-", "SCF ligase"), ("BAP1", "TSG", "NM_004656", "-", "Deubiquitinase"),
    ("MSH2", "TSG", "NM_000251", "+", "MMR"), ("PALB2", "TSG", "NM_024675", "-", "BRCA2 partner"),
    ("CHEK2", "TSG", "NM_007194", "-", "Checkpoint kinase 2"), ("ARID1A", "TSG", "NM_006015", "+", "SWI/SNF"),
    ("KRAS", "Oncogene", "NM_004985", "-", "RAS GTPase"), ("NRAS", "Oncogene", "NM_002524", "-", "RAS GTPase"),
    ("HRAS", "Oncogene", "NM_005343", "-", "RAS GTPase"), ("BRAF", "Oncogene", "NM_004333", "-", "MAPK kinase"),
    ("PIK3CA", "Oncogene", "NM_006218", "+", "PI3K catalytic"), ("EGFR", "Oncogene", "NM_005228", "+", "EGFR TK"),
    ("ERBB2", "Oncogene", "NM_004448", "+", "HER2 TK"), ("MYC", "Oncogene", "NM_002467", "+", "MYC master TF"),
    ("CTNNB1", "Oncogene", "NM_001904", "+", "Beta-catenin"), ("IDH1", "Oncogene", "NM_005896", "-", "IDH1"),
    ("ALK", "Oncogene", "NM_004304", "-", "ALK"), ("FGFR3", "Oncogene", "NM_000142", "+", "FGFR3 RTK"),
    ("MET", "Oncogene", "NM_000245", "+", "MET RTK"), ("RET", "Oncogene", "NM_020975", "+", "RET RTK"),
    ("KIT", "Oncogene", "NM_000222", "+", "KIT RTK"), ("FLT3", "Oncogene", "NM_004119", "-", "FLT3"),
    ("JAK2", "Oncogene", "NM_004972", "+", "JAK2"), ("CCND1", "Oncogene", "NM_053056", "+", "Cyclin D1"),
    ("MDM2", "Oncogene", "NM_002392", "+", "MDM2"), ("ABL1", "Oncogene", "NM_005157", "+", "ABL1"),
    ("GAPDH", "Essential", "NM_002046", "+", "Glycolysis"), ("ACTB", "Essential", "NM_001101", "-", "Beta-actin"),
    ("RPL3", "Essential", "NM_000967", "-", "60S L3"), ("RPS6", "Essential", "NM_001010", "-", "40S S6"),
    ("POLR2A", "Essential", "NM_000937", "+", "RNA Pol II"), ("TUBA1A", "Essential", "NM_006009", "-", "Alpha-tubulin"),
    ("HSP90AA1", "Essential", "NM_005348", "-", "HSP90"), ("EEF1A1", "Essential", "NM_001402", "-", "EF1A"),
    ("TBP", "Essential", "NM_003194", "+", "TBP"), ("HPRT1", "Essential", "NM_000194", "+", "HPRT1"),
    ("PGK1", "Essential", "NM_000291", "+", "PGK1"), ("SDHA", "Essential", "NM_004168", "+", "SDHA"),
    ("PPIA", "Essential", "NM_021130", "+", "Cyclophilin A"), ("LDHA", "Essential", "NM_005566", "+", "LDHA"),
    ("ENO1", "Essential", "NM_001428", "-", "Enolase 1"), ("PKM", "Essential", "NM_002654", "-", "PKM"),
    ("ATP5F1B", "Essential", "NM_001686", "-", "ATP synthase"), ("CS", "Essential", "NM_004077", "-", "Citrate synthase"),
    ("RPL13A", "Essential", "NM_012423", "+", "60S L13a"), ("RPS18", "Essential", "NM_022551", "+", "40S S18"),
]

_ENSEMBL_COORD_RE = re.compile(r"(?:^|:)(?:chr)?([0-9XY]+):(\d+)(?:\.\.|:)(\d+)")
_GDC_HGVS_RE = re.compile(r"^chr([0-9XY]+):g\.(\d+)([ACGT])>([ACGT])$")


def _ncbi_json(endpoint, params, timeout=60, retries=4):
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/" + endpoint + "?" + urllib.parse.urlencode(params)
    for attempt in range(1, retries + 1):
        try:
            time.sleep(0.36 * attempt)
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": UA}), timeout=timeout) as r:
                return json.loads(r.read().decode("utf-8", "ignore"))
        except Exception:
            if attempt == retries:
                raise
            time.sleep(1.5 * attempt)
    return {}


def _download_ncbi_short_fasta(key, acc, cache_dir, min_len=150, timeout=90):
    cache_dir = Path(cache_dir); cache_dir.mkdir(parents=True, exist_ok=True)
    dest = cache_dir / f"{key}_{acc}.fna.gz"
    if dest.exists() and dest.stat().st_size > 120:
        return dest
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={urllib.parse.quote(acc)}&rettype=fasta&retmode=text"
    tmp = dest.with_suffix(".part")
    for attempt in range(1, 5):
        try:
            time.sleep(0.36 * attempt)
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": UA}), timeout=timeout) as r:
                lines = [ln.strip() for ln in r.read().decode("ascii", "ignore").splitlines() if ln.strip()]
            if not lines or not lines[0].startswith(">"):
                raise ValueError(f"Non-FASTA for {acc}")
            if sum(len(ln) for ln in lines[1:] if not ln.startswith(">")) < min_len:
                raise ValueError(f"Short mRNA for {acc}")
            _write_deterministic_gz(tmp, "\n".join(lines) + "\n", compresslevel=5)
            os.replace(tmp, dest)
            return dest
        except Exception as exc:
            tmp.unlink(missing_ok=True)
            if attempt == 4:
                raise RuntimeError(f"Short FASTA fetch failed for {key} ({acc}): {exc}") from exc
            time.sleep(1.5 * attempt)
    return dest


def download_feature_table(key, acc, cache_dir, timeout=90):
    cache_dir = Path(cache_dir); cache_dir.mkdir(parents=True, exist_ok=True)
    dest = cache_dir / f"{key}_{acc}.ft.txt"
    if dest.exists() and dest.stat().st_size > 200:
        return dest
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={urllib.parse.quote(acc)}&rettype=ft&retmode=text"
    for attempt in range(1, 5):
        try:
            time.sleep(0.36 * attempt)
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": UA}), timeout=timeout) as r:
                txt = r.read().decode("utf-8", "ignore")
            if ">Feature" not in txt:
                raise ValueError(f"Non-feature-table for {acc}")
            atomic_write(dest, txt)
            return dest
        except Exception as exc:
            if attempt == 4:
                raise RuntimeError(f"Feature table fetch failed for {acc}: {exc}") from exc
            time.sleep(1.5 * attempt)
    return dest


def _resolve_acc_fallback(symbol):
    term = f'{symbol}[Gene Name] AND "Homo sapiens"[Organism] AND refseq[Filter] AND biomol_mrna[PROP]'
    js = _ncbi_json("esearch.fcgi", {"db": "nuccore", "retmode": "json", "retmax": 5, "term": term}, timeout=30)
    uids = (js.get("esearchresult") or {}).get("idlist") or []
    sjs = _ncbi_json("esummary.fcgi", {"db": "nuccore", "retmode": "json", "id": ",".join(uids)}, timeout=30)
    res = sjs.get("result") or {}
    for uid in uids:
        acc = str((res.get(str(uid)) or {}).get("accessionversion") or "")
        if acc.startswith("NM_"):
            return acc.split(".")[0]
    raise RuntimeError(f"No NM_ accession for {symbol}")


def _fetch_human_refseq_cds(symbol, acc, cache_dir):
    def _load(acc_use):
        fp_fa = _download_ncbi_short_fasta(f"Human_{symbol}", acc_use, cache_dir, min_len=200)
        fp_ft = download_feature_table(f"Human_{symbol}", acc_use, cache_dir)
        nt, hdr = load_fasta_nt(fp_fa)
        s = _nt_to_str(nt)
        best_iv = None
        for raw in fp_ft.read_text(encoding="utf-8").splitlines():
            cols = raw.split("\t")
            if len(cols) >= 3 and cols[2].strip() == "CDS":
                a_s, b_s = cols[0].strip().lstrip("<>"), cols[1].strip().lstrip("<>")
                if a_s.isdigit() and b_s.isdigit():
                    a1, b1 = int(a_s), int(b_s)
                    if a1 < b1 and (best_iv is None or (b1 - a1) > (best_iv[1] - best_iv[0])):
                        best_iv = (a1, b1)
        if best_iv is None:
            raise RuntimeError(f"Could not parse CDS for {symbol} ({acc_use})")
        cds_s = s[best_iv[0] - 1:best_iv[1]]
        cds_s = cds_s[:3 * (len(cds_s) // 3)]
        if cds_s[-3:] in ("TAA", "TAG", "TGA"):
            cds_s = cds_s[:-3]
        return cds_s, _str_to_nt(cds_s), hdr

    for _att in range(1, 4):
        try:
            return _load(acc)
        except Exception:
            if _att < 3:
                time.sleep(0.8 * _att)
    return _load(_resolve_acc_fallback(symbol))


def _http_post_json(url, payload_dict, timeout=60, retries=4):
    data = json.dumps(payload_dict).encode("utf-8")
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(
                url, data=data, method="POST",
                headers={"Content-Type": "application/json", "Accept": "application/json", "User-Agent": UA},
            )
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return json.loads(r.read().decode("utf-8", "ignore"))
        except Exception:
            if attempt == retries:
                raise
            time.sleep(1.2 * attempt)
    return {}


def _fetch_hg38_flanks_batch(snvs):
    verified = []
    n_id_matched = n_ref_ok = 0
    for b0 in range(0, len(snvs), 50):
        batch = snvs[b0:b0 + 50]
        regs = [f"{s['chr']}:{s['pos'] - 5}..{s['pos'] + 5}:1" for s in batch]
        time.sleep(0.15)
        eres = _http_post_json("https://rest.ensembl.org/sequence/region/human", {"regions": regs}, timeout=60)
        by_coord = {}
        if isinstance(eres, list):
            for item in eres:
                if not isinstance(item, dict):
                    continue
                seq_u = str(item.get("seq") or "").upper()
                id_s = str(item.get("id") or item.get("query") or "")
                m = _ENSEMBL_COORD_RE.search(id_s)
                if m and len(seq_u) == 11:
                    by_coord[f"{m.group(1)}:{m.group(2)}:{m.group(3)}"] = seq_u
        for s in batch:
            seq11 = by_coord.get(f"{s['chr']}:{s['pos'] - 5}:{s['pos'] + 5}", "")
            if seq11:
                n_id_matched += 1
                if all(ch in "ACGT" for ch in seq11) and seq11[5] == s["ref"]:
                    n_ref_ok += 1
                    verified.append({**s, "flank11": seq11})
    return verified, n_id_matched, n_ref_ok


def _parse_gdc_occ_hits(hits):
    snvs = []
    for h in hits:
        ssm = h.get("ssm") if isinstance(h.get("ssm"), dict) else h
        m = _GDC_HGVS_RE.match(str(ssm.get("genomic_dna_change") or "").strip())
        if not m:
            continue
        ch, pos_s, ref, alt = m.group(1), m.group(2), m.group(3), m.group(4)
        if ref == alt:
            continue
        gsym, ctype = "", ""
        for c in (ssm.get("consequence") or []):
            tr = c.get("transcript") or {}
            sym = str((tr.get("gene") or {}).get("symbol") or "")
            ct = str(tr.get("consequence_type") or "")
            if sym:
                gsym, ctype = sym, ct
                break
        snvs.append({"chr": ch, "pos": int(pos_s), "ref": ref, "alt": alt, "gene": gsym, "consequence": ctype})
    return snvs


def _fetch_tcga_project_snvs(project_id, n_snvs=1500):
    tag = "v3" if n_snvs == 500 else "v8"
    cache_file = ONCO_CACHE_DIR / f"{project_id}_occ_{n_snvs}_hg38_{tag}.json"
    if cache_file.exists():
        cached = json.loads(cache_file.read_text(encoding="utf-8"))
        if len(cached) >= min(20, n_snvs // 2):
            return cached
    print(f"  [LIVE FETCH] {project_id}: querying NCI GDC ({n_snvs} SNVs) + Ensembl hg38 flanks...", flush=True)
    gdc_req = {
        "filters": {
            "op": "and",
            "content": [
                {"op": "in", "content": {"field": "case.project.project_id", "value": [project_id]}},
                {"op": "in", "content": {"field": "ssm.mutation_subtype", "value": ["Single base substitution"]}},
            ],
        },
        "fields": "ssm.genomic_dna_change,ssm.consequence.transcript.gene.symbol,ssm.consequence.transcript.consequence_type",
        "size": n_snvs, "format": "JSON",
    }
    res = _http_post_json("https://api.gdc.cancer.gov/ssm_occurrences", gdc_req, timeout=90)
    snvs = _parse_gdc_occ_hits((res.get("data") or {}).get("hits") or [])
    verified, _, _ = _fetch_hg38_flanks_batch(snvs)
    ONCO_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    atomic_write(cache_file, json.dumps(verified, indent=2))
    return verified


def _fetch_tcga_project_snvs_aa(project_id, n_snvs=600):
    cache_file = ONCO_CACHE_DIR / f"{project_id}_occ_{n_snvs}_aa_hg38_v10.json"
    if cache_file.exists():
        cached = json.loads(cache_file.read_text(encoding="utf-8"))
        if len(cached) >= 15:
            return cached
    print(f"  [LIVE FETCH] {project_id}: querying NCI GDC ({n_snvs} SNVs + aa_change) + Ensembl hg38...", flush=True)
    gdc_req = {
        "filters": {
            "op": "and",
            "content": [
                {"op": "in", "content": {"field": "case.project.project_id", "value": [project_id]}},
                {"op": "in", "content": {"field": "ssm.mutation_subtype", "value": ["Single base substitution"]}},
            ],
        },
        "fields": "ssm.genomic_dna_change,ssm.consequence.transcript.gene.symbol,ssm.consequence.transcript.consequence_type,ssm.consequence.transcript.aa_change",
        "size": n_snvs, "format": "JSON",
    }
    res = _http_post_json("https://api.gdc.cancer.gov/ssm_occurrences", gdc_req, timeout=90)
    snvs = []
    for h in ((res.get("data") or {}).get("hits") or []):
        ssm = h.get("ssm") if isinstance(h.get("ssm"), dict) else h
        m = _GDC_HGVS_RE.match(str(ssm.get("genomic_dna_change") or "").strip())
        if not m:
            continue
        ch, pos_s, ref, alt = m.group(1), m.group(2), m.group(3), m.group(4)
        if ref == alt:
            continue
        gsym = ctype = aachg = ""
        for c in (ssm.get("consequence") or []):
            tr = c.get("transcript") or {}
            sym = str((tr.get("gene") or {}).get("symbol") or "")
            ct = str(tr.get("consequence_type") or "")
            aac = str(tr.get("aa_change") or "")
            if sym:
                gsym, ctype, aachg = sym, ct, aac
                break
        snvs.append({"chr": ch, "pos": int(pos_s), "ref": ref, "alt": alt, "gene": gsym, "consequence": ctype, "aa_change": aachg})
    verified, _, _ = _fetch_hg38_flanks_batch(snvs)
    ONCO_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    atomic_write(cache_file, json.dumps(verified, indent=2))
    return verified
