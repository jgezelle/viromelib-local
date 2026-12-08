#!/usr/bin/env python3
"""make_trackB_seeds.py --ref REF --pools POOLS --out OUTDIR [--down 100] [--exclude SITE_ID]... (repeat per site) GROUP [GROUP ...]

Writes the seed FASTA for `cm_candidate.sh align` for each Track B group, fetched from the ordered
reference -- NOT from `downstream_seq`, which stops at the 3' end of the stall's 196-nt tile and is
22-80 nt long (a quarter of the 391 sites are <= 53 nt). This is flaviLib decision 37 (truncated
windows remove the 3' partner bases).

Window: the stall position to stall + DOWN (default 100, i.e. 101 nt), cut at the end of the feature
record. The existing models are 42-93 nt.

Per group, in OUTDIR:
  <GROUP>_seed<N>.fetchlist     the windows fetched (esl-sfetch -C format)
  <GROUP>_seed<N>.fa            the seed: header = site_id
  <GROUP>_seed<N>_removed.tsv   every site not carried into the seed, and why

Sites removed, in this order (the one kept is the higher median SF, from priority_family_sites.tsv):
  1. excluded    named with --exclude (a Track A candidate for an existing model, or a comparison site)
  2. adjacent    same feature, stalls within 3 nt: one element read twice (viromelib decision 4)
  3. identical   fetched window >= --max-identity (default 0.95) identical to a kept window, by global
                 alignment (isolates of one virus); adds no covariation and weights the consensus
                 toward that virus. Added 2026-11-23 after NC_027211.1/NC_075418.1 site0 (0.99, differing
                 at one position) passed the exact-match rule into the T1 alignment.

Never overwrites: an existing <GROUP>_seed<N>.fa is reported and the group is skipped.
"""
import argparse
import csv
import os
import subprocess
import sys

ap = argparse.ArgumentParser()
ap.add_argument("--ref", required=True)
ap.add_argument("--pools", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--down", type=int, default=100)
ap.add_argument("--exclude", action="append", default=[], help="repeat once per site")
ap.add_argument("--max-identity", type=float, default=0.95)
ap.add_argument("--only", action="append", default=[], help="keep only these site_ids (repeat); for subgroups")
ap.add_argument("--name", help="output name instead of GROUP (one group only)")
ap.add_argument("groups", nargs="+")
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
N = a.down + 1

info = {}
with open(os.path.join(a.pools, "priority_family_sites.tsv")) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        info[r["site_id"]] = (float(r["sf"]), int(r["offset"]))


def identity(a, b):
    """Global alignment identity (matches / aligned columns), linear gap cost; pure Python."""
    n, m = len(a), len(b)
    prev = [(-j, 0, j) for j in range(m + 1)]          # (score, matches, columns)
    for i in range(1, n + 1):
        cur = [(-i, 0, i)]
        for j in range(1, m + 1):
            d = prev[j - 1]; up = prev[j]; lf = cur[j - 1]
            match = a[i - 1] == b[j - 1]
            cur.append(max((d[0] + (1 if match else -1), d[1] + match, d[2] + 1),
                           (up[0] - 1, up[1], up[2] + 1), (lf[0] - 1, lf[1], lf[2] + 1)))
        prev = cur
    return prev[m][1] / prev[m][2]


def read_fa(path):
    out, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]
            out[name] = ""
        elif name:
            out[name] += line
    return out


if a.name and len(a.groups) != 1:
    sys.exit("--name needs exactly one GROUP")
for g in a.groups:
    tag = a.name or g
    fa = os.path.join(a.out, f"{tag}_seed{N}.fa")
    if os.path.exists(fa):
        print(f"{g}: {fa} exists, skipped")
        continue
    # pool fetchlist lines: <site_id>/<lo>-<hi> <lo> <hi> <feature>; lo = stall-20, hi = min(feature end, stall+150)
    sites, removed = [], []
    for line in open(os.path.join(a.pools, f"{g}.fetchlist")):
        name, lo, hi, feat = line.split()
        sid = name.rsplit("/", 1)[0]
        if any(s[0] == sid for s in sites):
            continue
        stall1 = info[sid][1] + 1                       # 1-based position of the stall in the record
        sites.append((sid, stall1, min(int(hi), stall1 + a.down), feat))
    keep = {s[0]: s for s in sites}
    if a.only:
        missing = [x for x in a.only if x not in keep]
        if missing:
            sys.exit(f"{g}: --only names not in the pool: {missing}")
        for sid in list(keep):
            if sid not in a.only:
                del keep[sid]                          # not a removal: outside the subgroup
    for sid in list(keep):
        if sid in a.exclude:
            removed.append((sid, "excluded", "named with --exclude")); del keep[sid]
    order = sorted(keep.values(), key=lambda s: (s[3], s[1]))
    for i, s in enumerate(order):
        for t in order[i + 1:]:
            if s[0] in keep and t[0] in keep and s[3] == t[3] and abs(s[1] - t[1]) <= 3:
                lose, win = (t[0], s[0]) if info[s[0]][0] >= info[t[0]][0] else (s[0], t[0])
                removed.append((lose, "adjacent", f"{abs(s[1] - t[1])} nt from {win}")); del keep[lose]
    fl = os.path.join(a.out, f"{tag}_seed{N}.fetchlist")
    with open(fl, "w") as fh:
        for sid, lo, hi, feat in keep.values():
            fh.write(f"{sid} {lo} {hi} {feat}\n")
    tmp = fa + ".tmp"
    with open(tmp, "w") as fh:
        r = subprocess.run(["esl-sfetch", "-Cf", a.ref, fl], stdout=fh, stderr=subprocess.PIPE, text=True)
    if r.returncode != 0:
        os.remove(tmp)
        sys.exit(f"esl-sfetch failed for {g}: {r.stderr.strip()}")
    seqs = read_fa(tmp); os.remove(tmp)
    if len(seqs) != len(keep):
        sys.exit(f"{g}: fetched {len(seqs)} windows, expected {len(keep)}")
    kept = []
    for sid in sorted(seqs, key=lambda n: -info[n][0]):
        s = seqs[sid].upper()
        near = [(identity(s, seqs[k].upper()), k) for k in kept]
        best = max(near, default=(0, None))
        if best[0] >= a.max_identity:
            removed.append((sid, "identical", f"{best[0]:.2f} identical to {best[1]}")); del seqs[sid]
        else:
            kept.append(sid)
    with open(fa, "w") as fh:
        for sid, lo, hi, feat in keep.values():
            if sid in seqs:
                fh.write(f">{sid}\n{seqs[sid]}\n")
    with open(os.path.join(a.out, f"{tag}_seed{N}_removed.tsv"), "w") as fh:
        fh.write("site_id\trule\tdetail\n")
        for row in removed:
            fh.write("\t".join(row) + "\n")
    L = [len(v) for v in seqs.values()]
    accs = {k.split("|")[0] for k in seqs}
    print(f"{tag:22s} {len(sites):3d} sites -> seed {len(seqs):3d} ({len(accs)} accessions), "
          f"window {min(L)}-{max(L)} nt; removed {len(removed)}")
    for sid, why, d in removed:
        print(f"    {why:9s} {sid}  ({d})")
