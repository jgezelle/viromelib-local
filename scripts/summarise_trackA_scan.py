#!/usr/bin/env python3
"""summarise_trackA_scan.py OUTDIR GROUP [GROUP ...]

Reads OUTDIR/<group>.<model>.tbl (cmsearch --tblout, --toponly -T 10) and writes, per group:
  OUTDIR/<group>.best_hits.tsv  one row per window: best hit per model (bit score, E, cm span, seq span)
and prints a per-group table: for each window, the model with the highest bit score.

Window names are <site_id>/<from>-<to>; the stall sits at window position 21 (fetch was stall -20/+150),
so a hit whose sequence span starts far past 21 is a downstream element, not the stalled one.
"""
import csv
import glob
import os
import sys

out, groups = sys.argv[1], sys.argv[2:]
SHORT = {"CL_Class_1a_xrRNA_final": "1a", "CL_Class_1b_xrRNA_final": "1b", "CL_Class_2_xrRNA_final": "2",
         "cl3_NAR_2025.align.mpkadded.edited.confident.dedup.IDcurated.SS_cons": "cl3",
         "class4_cl4_v9_20260824": "4v9", "dumbbell_RF00525": "db", "class1c": "1c"}

for g in groups:
    names = [l[1:].split()[0] for l in open(os.path.join(out, f"{g}.win171.fa")) if l.startswith(">")]
    best = {n: {} for n in names}
    for tbl in glob.glob(os.path.join(out, f"{g}.*.tbl")):
        model = os.path.basename(tbl)[len(g) + 1:-4]
        for line in open(tbl):
            if line.startswith("#"):
                continue
            f = line.split()
            # tblout: target acc query acc mdl mdl_from mdl_to seq_from seq_to strand trunc pass gc bias score E inc
            t, mfrom, mto, sfrom, sto, score, ev = f[0], int(f[5]), int(f[6]), int(f[7]), int(f[8]), float(f[14]), f[15]
            if t in best and (model not in best[t] or score > best[t][model][0]):
                best[t][model] = (score, ev, f"{mfrom}-{mto}", f"{sfrom}-{sto}", f[16])
    models = sorted({m for v in best.values() for m in v}, key=lambda m: list(SHORT).index(m) if m in SHORT else 99)
    with open(os.path.join(out, f"{g}.best_hits.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["window"] + [f"{SHORT.get(m, m)}_{k}" for m in models for k in ("bits", "E", "cm", "seq", "inc")])
        for n in names:
            w.writerow([n] + [x for m in models for x in (best[n].get(m) or ("",) * 5)])
    print(f"\n### {g}: {len(names)} windows, {sum(1 for v in best.values() if v)} with any hit >= 10 bits")
    print(f"{'window':58s} {'best':>5s} {'bits':>6s} {'E':>9s} {'cm':>8s} {'seq':>8s}  others")
    for n in names:
        if not best[n]:
            print(f"{n[:58]:58s} {'-':>5s}")
            continue
        ranked = sorted(best[n].items(), key=lambda kv: -kv[1][0])
        m, (sc, ev, cm, sq, inc) = ranked[0]
        others = ", ".join(f"{SHORT.get(k, k)} {v[0]:.1f}" for k, v in ranked[1:])
        print(f"{n[:58]:58s} {SHORT.get(m, m):>5s} {sc:6.1f} {ev:>9s} {cm:>8s} {sq:>8s}  {others}")
