# virome_env.sh -- environment for viromelib CM discovery (laptop). Source it; do not execute it.
#
#   source ~/Desktop/viromelib/scripts/virome_env.sh
#
# Works when sourced from zsh or bash. Sets and exports the paths the viromelib CM scripts read,
# replacing any values left by flaviLib's flavi_env.sh (REF, INFERNAL, DOC, CMDIR, FA, ITER).
# V75/SEEDS/LOG/OUT/EXPLORER are the v7.5 explorer's; the v7 ones are SCAN_V7/POOLS_V7/OUT_V7/EXPLORER_V7. Checks every path
# it names and reports what is missing. Writes nothing except creating $LOG if it does not exist.
#
# The ordered reference exists in several copies on the laptop. REF is chosen by md5, not by path:
# the first copy whose md5 matches the cluster copy (44b72a91...) or RZ's copy (105c53c8...) is used.
# Set REF before sourcing to force a particular file.

export ROOT="${ROOT_VIROME:-$HOME/Desktop/viromelib}"
export INF="$ROOT/work/infernal"
export INFERNAL="$INF"                              # name flaviLib scripts use for the same directory
export CMDIR="$INF/cm"
export DOC="$ROOT/workflows/CM_CANDIDATES.md"
export SCRIPTS="$ROOT/scripts"
# ---- current working set: v7.5 explorer (188 nodes, 2026-11-21 model set) ----
export V75="$INF/v75_explorer_261208"               # everything derived from the v7.5 explorer
export SEEDS="$V75/seeds"                           # fetchlists, seed FASTAs, group_members table
export LOG="$V75/logs"
export OUT="$V75/search"                            # cmsearch tblout written outside a build folder
export SCAN="$SEEDS"                                # only read by cm_candidate.sh's "no FASTA given" hint
export EXPLORER="$ROOT/figures/cluster/virome75_explorer.html"
# located by name, like REF: the guessed path was wrong on 2026-12-08. SITES_CSV_VIROME= forces one.
if [ -n "${SITES_CSV_VIROME:-}" ]; then export SITES_CSV="$SITES_CSV_VIROME"
else export SITES_CSV=$(find "$ROOT" -name '123_peaks_canonical_maxsf.v7.5*.csv' 2>/dev/null | head -1); fi

# ---- superseded, kept reachable: v7 explorer (193 nodes, 6-model known6cm table) ----
# v7.5's own notes: "cluster numbering is not comparable between the two". Cluster numbers in any
# path or name under SCAN_V7 are v7 numbers and do not carry over.
export SCAN_V7="$INF/explorer_scan_261119"   # v7-derived; name kept because files already refer to it
export POOLS_V7="$SCAN_V7/pools"                    # family pools from the orderedRef known6cm table
export OUT_V7="$SCAN_V7/trackA_scan"
export EXPLORER_V7="$ROOT/figures/cluster/virome_explorer.html"

_virome_md5() { md5 -q "$1" 2>/dev/null || md5sum "$1" | cut -d' ' -f1; }

if [ -n "${REF_VIROME:-}" ]; then
  export REF="$REF_VIROME"
else
  REF=""
  for _f in $(find "$ROOT" -name 'pilot_library_20260319*ordered*.fa' 2>/dev/null); do
    case "$(_virome_md5 "$_f")" in
      44b72a91*|105c53c8*) REF="$_f"; break ;;
    esac
  done
  export REF
fi

# Variables read by flaviLib's cm_candidate.sh / flavi_env.sh. flavi_env.sh assigns every path with
# : "${VAR:=default}", so these exported values are kept when cm_candidate.sh sources it.
export FA="$REF"                                    # library-search target in cm_candidate.sh build
export ITER="${ITER_VIROME:-iter_v1_seed101}"       # working subdir: seeds are stall to +100 from REF
export FLAVISCRIPTS="$ROOT/flaviLib/scripts"        # cm_candidate.sh, cm_iterate.sh, cm_log.py

mkdir -p "$LOG" "$SEEDS" "$OUT"      # created on first source, so the report below does not show them missing
echo "== virome_env.sh"
for _v in ROOT INF CMDIR DOC SCRIPTS FLAVISCRIPTS V75 SEEDS LOG OUT EXPLORER REF FA SITES_CSV SCAN_V7; do
  eval "_p=\${$_v}"
  if [ -n "$_p" ] && [ -e "$_p" ]; then printf '  %-9s %s\n' "$_v" "$_p"
  else printf '  %-9s MISSING %s\n' "$_v" "$_p"; fi
done
[ -n "$SITES_CSV" ] || echo "  no 123_peaks_canonical_maxsf.v7.5*.csv under $ROOT; set SITES_CSV_VIROME= if you have it"
[ -n "$REF" ] && printf '  REF md5   %s\n' "$(_virome_md5 "$REF")" \
             || echo "  no ordered-reference copy matches 44b72a91.../105c53c8...; set REF_VIROME=/path and re-source"
for _t in cmsearch cmbuild cmalign esl-sfetch esl-seqstat mlocarna; do
  command -v "$_t" >/dev/null 2>&1 || echo "  tool not on PATH: $_t (conda activate viromelib)"
done
echo "  ITER      $ITER"
echo "  log every run with:  <command> 2>&1 | tee \"\$LOG/<yymmdd>_<step>.txt\""
unset _f _v _p
