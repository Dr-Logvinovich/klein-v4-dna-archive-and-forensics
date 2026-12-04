#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
UNIFIED CLEAN-ROOM LAUNCHER — KLEIN V_4 DNA ARCHIVE & SARS-CoV-2 FORENSICS
Runs Pillar I (toric_dna_codec_benchmark.py, 24/24 proofs) and
     Pillar II (covid_origin_torus_probe.py, 32/32 proofs) = 56/56 Zero-RNG proofs,
plus seals MASTER_VERIFICATION_RECEIPT.json across both pillars and all 6 300-DPI figures.

Usage:
  python3 run_all.py --self-test   # Instant (<2 s) offline 56/56 algebraic self-test (CI/CD)
  python3 run_all.py               # Full autonomous clean-room NCBI + GDC + Ensembl run
"""
import argparse, datetime, json, subprocess, sys, time
from pathlib import Path
import toric_v4_core as core

ROOT = Path(__file__).resolve().parent


def _run(cmd):
    print(f"\n>>> Running: {' '.join(cmd)}", flush=True)
    r = subprocess.run(cmd, cwd=str(ROOT))
    if r.returncode != 0:
        sys.exit(r.returncode)


def main():
    ap = argparse.ArgumentParser(description="Unified Zero-RNG Runner for Klein V_4 DNA Archive & SARS-CoV-2 Forensics")
    ap.add_argument("--self-test", action="store_true", help="Run all 56/56 exact Zero-RNG algebraic proofs offline")
    ap.add_argument("--dpi", type=int, default=300, help="Figure resolution in DPI (default: 300)")
    args = ap.parse_args()
    t0 = time.time()

    if args.self_test:
        _run([sys.executable, "toric_dna_codec_benchmark.py", "--self-test"])
        _run([sys.executable, "covid_origin_torus_probe.py", "--self-test"])
        print(f"\n[ALL 56/56 ZERO-RNG PROOFS PASSED in {time.time() - t0:.2f} s] 100% Standalone Clean-Room Verified!")
        return

    _run([sys.executable, "toric_dna_codec_benchmark.py"])
    _run([sys.executable, "covid_origin_torus_probe.py", "--dpi", str(args.dpi)])

    p1_rec = ROOT / "results_codec" / "toric_codec_verification_receipt.json"
    p2_rec = ROOT / "results_covid_origin" / "covid_origin_verification_receipt.json"
    master = {
        "repository": "klein-v4-dna-archive-and-forensics",
        "timestamp_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "zero_rng": True,
        "free_parameters": 0,
        "runtime_total_s": round(time.time() - t0, 2),
        "code_sha256": {
            "toric_v4_core.py": core.sha256_file(ROOT / "toric_v4_core.py"),
            "toric_dna_codec_benchmark.py": core.sha256_file(ROOT / "toric_dna_codec_benchmark.py"),
            "covid_origin_torus_probe.py": core.sha256_file(ROOT / "covid_origin_torus_probe.py"),
            "run_all.py": core.sha256_file(ROOT / "run_all.py"),
        },
        "pillar_1_codec_receipt": json.loads(p1_rec.read_text(encoding="utf-8")) if p1_rec.exists() else None,
        "pillar_2_covid_receipt": json.loads(p2_rec.read_text(encoding="utf-8")) if p2_rec.exists() else None,
    }
    core.atomic_write(ROOT / "MASTER_VERIFICATION_RECEIPT.json", json.dumps(core._clean(master), indent=2))
    print(f"\n[MASTER CLEAN-ROOM RUN COMPLETE in {time.time() - t0:.1f} s] Sealed -> MASTER_VERIFICATION_RECEIPT.json")


if __name__ == "__main__":
    main()
