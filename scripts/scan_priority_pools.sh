#!/usr/bin/env bash
# scan_priority_pools.sh -- Track A pre-check for the viromelib priority families (CM_CANDIDATES Part 1).
#
# Fetches each pool's windows (stall -20/+150) from the ordered reference and scores them with every
# model in the annotation set plus class1c, plus strand only, reporting hits down to bit score 10.
# A site with a sub-threshold hit from an existing model is a Track A candidate for that model;
# a site with nothing is Track B.
#
#   bash scan_priority_pools.sh            # check paths, report what would run
#   bash scan_priority_pools.sh --apply    # fetch, search, summarise
#
# Writes only under $OUT. Never overwrites: an existing output file is reported and skipped.
# Refuses a REF whose md5 is not the virome ordered reference (guards against flavi_env.sh's REF).
# Source virome_env.sh first; it sets ROOT, INF, CMDIR, REF, POOLS, OUT and LOG.
set -euo pipefail

APPLY=0; [ "${1:-}" = "--apply" ] && APPLY=1
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=${ROOT:-$HOME/Desktop/viromelib}
INF=${INF:-$ROOT/work/infernal}
CMDIR=${CMDIR:-$INF/cm}
POOLS=${POOLS:-$INF/explorer_scan_261119/pools}       # unzipped priority_family_pools_261119.zip
OUT=${OUT:-$INF/explorer_scan_261119/trackA_scan}
REF=${REF:-$(find "$ROOT" -name 'pilot_library_20260319*ordered*.fa' 2>/dev/null | head -1)}
POOLSET=${POOLSET:-"TOMB_umbraIGR_vs_cl3 TOMB_luteo SOLE_IGR_none SOLE_polero3UTR SECO_none SINH_all"}
MODELS="CL_Class_1a_xrRNA_final CL_Class_1b_xrRNA_final CL_Class_2_xrRNA_final
cl3_NAR_2025.align.mpkadded.edited.confident.dedup.IDcurated.SS_cons
class4_cl4_v9_20260824 dumbbell_RF00525 class1c"

say() { printf '%s\n' "$*"; }
say "== paths"
for v in CMDIR POOLS OUT REF; do printf '  %-6s %s\n' "$v" "${!v:-MISSING}"; done
[ -n "$REF" ] && [ -s "$REF" ] || { say "MISSING ordered reference; set REF=/path/to/pilot_library_20260319.uniqueIDs.ordered.fa"; exit 1; }
[ -d "$POOLS" ] || { say "MISSING $POOLS (unzip priority_family_pools_261119.zip there)"; exit 1; }
for tool in esl-sfetch esl-seqstat cmsearch; do command -v $tool >/dev/null || { say "MISSING $tool (conda activate viromelib)"; exit 1; }; done
REFMD5=$(md5 -q "$REF" 2>/dev/null || md5sum "$REF" | cut -d' ' -f1)
case "$REFMD5" in
  44b72a91*|105c53c8*) say "  ref md5 $REFMD5 (matches the virome ordered reference)" ;;
  *) say "  REFUSED: $REF has md5 $REFMD5, not the virome ordered reference (44b72a91... or 105c53c8...)."
     say "  If REF was left by flavi_env.sh, run: unset REF; source $ROOT/scripts/virome_env.sh"
     exit 1 ;;
esac
for m in $MODELS; do [ -s "$CMDIR/$m.cm" ] && say "  model  $m" || { say "  MISSING model $CMDIR/$m.cm"; exit 1; }; done
for g in $POOLSET; do [ -s "$POOLS/$g.fetchlist" ] || { say "  MISSING $POOLS/$g.fetchlist"; exit 1; }; done

# E-values use the ordered reference's size, so they are comparable with a library search.
Z=$(esl-seqstat "$REF" | awk '/^Total # residues/{printf "%.6f", $4/1e6}')
say "  -Z $Z Mb (ordered reference, one strand; --toponly)"
[ $APPLY = 1 ] || { say "== check only; rerun with --apply"; exit 0; }

mkdir -p "$OUT"
[ -s "$REF.ssi" ] || esl-sfetch --index "$REF"
for g in $POOLSET; do
  fa="$OUT/$g.win171.fa"
  [ -s "$fa" ] && say "exists  $fa" || { esl-sfetch -Cf "$REF" "$POOLS/$g.fetchlist" > "$fa"; say "fetched $fa ($(grep -c '>' "$fa") windows, expected $(wc -l < "$POOLS/$g.fetchlist"))"; }
  for m in $MODELS; do
    tbl="$OUT/$g.$m.tbl"
    [ -s "$tbl" ] && continue
    cmsearch --toponly -T 10 -Z "$Z" --cpu 4 -o /dev/null --tblout "$tbl" "$CMDIR/$m.cm" "$fa"
  done
done
python3 -I "$HERE/summarise_trackA_scan.py" "$OUT" $POOLSET | tee "$OUT/summary.txt"
