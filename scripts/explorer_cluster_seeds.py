#!/usr/bin/env python3
"""explorer_cluster_seeds.py -- fetchlists and an inventory from a LocARNA cluster explorer.

This is the script that produced the fetchlists; before 2026-12-08 they were made ad hoc and were
not reproducible. It reads the explorer HTML only. No sites table, no reference needed.

  python3 -I explorer_cluster_seeds.py EXPLORER.html OUTDIR [--mode average]
                                       [--clusters 8,10,13 | --priority | --all]
                                       [--families Tombusviridae,Solemoviridae,...]
                                       [--down 100] [--max-identity 0.95] [--min-seqs 3]

Always writes OUTDIR/cluster_inventory_<mode>.tsv: one row per cluster in that set, whether or not a
fetchlist was written, with the reason. So what was skipped is recorded, not implied.

With --clusters / --priority / --all it also writes, per selected cluster:
  OUTDIR/<mode>_c<label>.fetchlist   esl-sfetch -C input: <node_id> <from> <to> <feature>
  OUTDIR/<mode>_c<label>.removed     windows dropped as near-identical, and to what

Window: the stall position to stall + DOWN, cut at the end of the feature record. Node ids are
FEATURE|offset_in_feature (0-based), feature is ACC|start-end_region, and the ordered-reference
records are end - start long, so from = offset + 1 and to = min(end - start, offset + 1 + DOWN).

The candidate name to give cm_candidate.sh is printed per cluster:
  aln_<prefix>_<mode>_c<label>_<yymmdd>    e.g. aln_v75_average_c8_261208
which names the explorer, the cluster set, the cluster and the date -- cluster numbers are not
comparable between explorer versions, so all four are needed.

--priority selects clusters with at least --min-priority (default 2) members in --families and at
least --min-seqs sequences after deduplication. Fold columns are filled only if ViennaRNA's Python
module is importable; otherwise they are left empty and nothing else changes.
"""
import argparse
import collections
import csv
import datetime
import json
import os
import re
import sys

try:
    import RNA
except ImportError:
    RNA = None


def load(path):
    for line in open(path):
        if line.lstrip().startswith("const DATA = "):
            return json.loads(line[line.index("{"):line.rstrip().rindex("}") + 1])
    sys.exit(f"no 'const DATA = ' line in {path}")


def feature_length(feature):
    """Records of the ordered reference are end - start long (0-based, end-exclusive)."""
    m = re.search(r"\|(\d+)-(\d+)", feature)
    if m:
        return int(m.group(2)) - int(m.group(1))
    if feature.endswith("|genome"):
        return None                                  # whole-genome record: no bound from the name
    sys.exit(f"cannot read feature coordinates from {feature}")


def identity(a, b):
    """Global-alignment identity (matches / aligned columns), linear gap cost, no dependencies."""
    n, m = len(a), len(b)
    prev = [(-j, 0, j) for j in range(m + 1)]
    for i in range(1, n + 1):
        cur = [(-i, 0, i)]
        for j in range(1, m + 1):
            d, up, lf = prev[j - 1], prev[j], cur[j - 1]
            eq = a[i - 1] == b[j - 1]
            cur.append(max((d[0] + (1 if eq else -1), d[1] + eq, d[2] + 1),
                           (up[0] - 1, up[1], up[2] + 1), (lf[0] - 1, lf[1], lf[2] + 1)))
        prev = cur
    return prev[m][1] / prev[m][2]


def msa_rows(msa):
    """LocARNA writes blocks with no blank line between them; join them into one row per name."""
    order, seq = [], {}
    for line in msa.splitlines():
        f = line.split()
        if not f or line.startswith(("//", "#")):
            continue
        if len(f) == 2:
            if f[0] not in seq:
                order.append(f[0]); seq[f[0]] = ""
            seq[f[0]] += f[1]
    return [seq[n].upper().replace("T", "U").replace(".", "-") for n in order]


def alifold(rows):
    """RNAalifold with RIBOSUM scoring, as mlocarna runs it. Returns total, energy, covariance, bp."""
    if RNA is None or len({len(r) for r in rows}) != 1:
        return None
    md = RNA.md(); md.ribo = 1
    fc = RNA.fold_compound(rows, md)
    ss, total = fc.mfe()
    cov = -fc.eval_covar_structure(ss)
    return round(total, 2), round(total - cov, 2), round(cov, 2), ss.count("("), ss


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("explorer"); p.add_argument("outdir")
    p.add_argument("--mode", default="average", help="cluster set; default the explorer's own default")
    p.add_argument("--clusters", help="comma-separated cluster labels")
    p.add_argument("--priority", action="store_true")
    p.add_argument("--all", action="store_true")
    p.add_argument("--families", default="Tombusviridae,Solemoviridae,Secoviridae,Sinhaliviridae")
    p.add_argument("--min-priority", type=int, default=2)
    p.add_argument("--min-seqs", type=int, default=3)
    p.add_argument("--down", type=int, default=100)
    p.add_argument("--max-identity", type=float, default=0.95)
    p.add_argument("--date", default=datetime.date.today().strftime("%y%m%d"))
    a = p.parse_args()
    if sum(map(bool, (a.clusters, a.priority, a.all))) > 1:
        sys.exit("--clusters, --priority and --all are mutually exclusive")

    d = load(a.explorer)
    mode = a.mode or d.get("default_mode")
    sets = {s["mode"]: s for s in d["sets"]}
    if mode not in sets:
        sys.exit(f"mode {mode} not in this explorer; available: {', '.join(sets)}")
    s = sets[mode]
    N, prefix = d["nodes"], d.get("prefix", "explorer")
    fams = set(a.families.split(","))
    print(f"explorer {os.path.basename(a.explorer)}  prefix {prefix}  nodes {len(N)}")
    print(f"set {mode} (dated {s['date']}), {len(s['clusters'])} clusters"
          f"{'  [explorer default]' if mode == d.get('default_mode') else ''}")
    if RNA is None:
        print("ViennaRNA's Python module not importable: fold columns left empty")
    os.makedirs(a.outdir, exist_ok=True)

    groups = collections.defaultdict(list)
    for i, c in enumerate(s["cl"]):
        if c >= 0:
            groups[c].append(N[i])
    wanted = set(x.strip() for x in a.clusters.split(",")) if a.clusters else None

    inv, made = [], []
    for c, mem in sorted(groups.items(), key=lambda kv: str(kv[0])):
        label = str(s["clusters"][c]["label"])
        pri = [r for r in mem if r["fam"] in fams]
        nocall = [r for r in mem if r["cls"] == "None found"]
        fold = alifold(msa_rows(s["clusters"][c]["msa"]))
        # deduplicate: keep the higher stall fraction of a near-identical pair
        keep, dropped = [], []
        for r in sorted(mem, key=lambda r: -float(r["sf"])):
            best = max(((identity(r["seq"], k["seq"]), k) for k in keep), key=lambda t: t[0], default=(0, None))
            (dropped if best[0] >= a.max_identity else keep).append(r if best[0] < a.max_identity else (r, best))
        select = bool(a.all) or (wanted is not None and label in wanted) or (
            a.priority and len(pri) >= a.min_priority and len(keep) >= a.min_seqs)
        reason = ("selected" if select else
                  f"not selected: {len(pri)} of {len(mem)} in {'/'.join(sorted(fams))}"
                  if a.priority else "not selected")
        if select and len(keep) < a.min_seqs:
            select, reason = False, f"not selected: {len(keep)} sequences after dedup, fewer than {a.min_seqs}"
        cand = f"aln_{prefix}_{mode}_c{label}_{a.date}"
        if select:
            fl = os.path.join(a.outdir, f"{mode}_c{label}.fetchlist")
            with open(fl, "w") as fh:
                for r in keep:
                    off = int(r["id"].rsplit("|", 1)[1])
                    flen = feature_length(r["acc"])
                    hi = off + 1 + a.down if flen is None else min(flen, off + 1 + a.down)
                    fh.write(f"{r['id']} {off + 1} {hi} {r['acc']}\n")
            with open(os.path.join(a.outdir, f"{mode}_c{label}.removed"), "w") as fh:
                for r, (score, other) in dropped:
                    fh.write(f"{r['id']}\t{score:.2f} identical to\t{other['id']}\n")
            made.append((label, cand, len(keep), len(dropped), fl))
        inv.append(dict(
            cluster=label, n=len(mem), n_after_dedup=len(keep), n_removed=len(dropped),
            n_priority_family=len(pri), n_no_CM_call=len(nocall),
            alifold_total=fold[0] if fold else "", alifold_energy=fold[1] if fold else "",
            alifold_covariance=fold[2] if fold else "", bp=fold[3] if fold else "",
            families=",".join(f"{k}:{v}" for k, v in collections.Counter(r["fam"] for r in mem).most_common()),
            CM_calls=",".join(f"{k}:{v}" for k, v in collections.Counter(r["cls"] for r in mem).most_common()),
            fetchlist=f"{mode}_c{label}.fetchlist" if select else "", candidate_name=cand if select else "",
            reason=reason, node_ids=";".join(r["id"] for r in keep)))

    unassigned = [N[i] for i, c in enumerate(s["cl"]) if c < 0]
    invp = os.path.join(a.outdir, f"cluster_inventory_{mode}.tsv")
    with open(invp, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(inv[0]), delimiter="\t")
        w.writeheader(); w.writerows(inv)
    print(f"\n{len(inv)} clusters -> {invp}")
    print(f"unassigned nodes: {len(unassigned)} of {len(N)}, "
          f"of which {sum(1 for r in unassigned if r['fam'] in fams)} in {'/'.join(sorted(fams))} "
          f"(these cannot be cluster-informed in this set)")
    if not made:
        print("no fetchlist written: pass --clusters, --priority or --all")
        return
    print(f"\n{len(made)} fetchlists written to {a.outdir}:")
    for label, cand, nk, nd, fl in made:
        print(f"  c{label:<4} {nk} seqs" + (f" ({nd} removed)" if nd else "") + f"   candidate name: {cand}")
    print("\nnext, per cluster:")
    label, cand, nk, nd, fl = made[0]
    print(f"  esl-sfetch -Cf \"$REF\" \"$SEEDS/{os.path.basename(fl)}\" > \"$SEEDS/{cand}_seed{a.down + 1}.fa\"")
    print(f"  bash $FLAVISCRIPTS/cm_candidate.sh align {cand} \"$SEEDS/{cand}_seed{a.down + 1}.fa\"")


if __name__ == "__main__":
    main()
