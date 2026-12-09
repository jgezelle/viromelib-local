# CM expansion for viromelib: candidates, accounting, and procedure

**The single current document for CM discovery on the virome pilot library.** Counterpart of
`flaviLib/workflows/CM_CANDIDATES.md` (the flaviLib document), which remains the authority for
**procedure**: Track A / Track B, the gates, the iteration recipe, shell notes and naming. This file
records only what differs for viromelib and what has been measured on it. Where a section here says
"as flaviLib Part N", the flaviLib text applies unchanged.

Laptop path: `~/Desktop/viromelib/workflows/CM_CANDIDATES.md`. Builds: `~/Desktop/viromelib/work/infernal/build/`.

Last updated 2026-12-08.

## How to read this file

| part | what | dates |
|---|---|---|
| 1 | Status: goal, priority list | 2026-12-08 |
| 2 | Which models annotate the explorer (v7, then v7.5) | 2026-12-08 |
| 3 | Cluster inventories, gap register, GATE 1 previews, Track A results | 2026-12-08 |
| 4 | Model statistics (empty until a candidate is built) | |
| 8 | Methods: what differs from flaviLib, scripts, commands | 2026-12-08 |
| 9 | Reference: naming, family codes, layout | 2026-12-08 |
| 10 | Run log | all |
| 11 | Open items | |

Authoritative tables: the **v7.5 cluster inventory** (Part 3) for what is uncovered and why each
cluster was or was not taken up; the **priority list** (Part 1) for what is next. Anything keyed to a
v7 cluster number is superseded — v7.5's own notes state that cluster numbering is not comparable
between the two explorers.

---

# Part 1. Status — 2026-12-08

## Goal

Every cluster of the virome explorer whose sites carry no CM call is either assigned to an existing
class (Track A, `cmalign --mapali` into that class's seed, no-loss rule) or given a candidate model
(Track B, mlocarna → MATER → cmbuild → GATE 2 → library and RNAvirus DB searches), as in flaviLib.

## State — 2026-12-08

No model has been built. Three alignments have been run (`aln_TOMB_luteo_261123`,
`aln_TOMB_luteoA_261124`, `aln_TOMB_luteoB_261124`), all from v7 family groups that **the v7.5
clustering does not reproduce** (Part 10). Their GATE 1 and R-scape numbers stand as measurements of
those sequence sets; none of the three is a v7.5 cluster, and none has been taken to `build`.

The working basis is now the **v7.5 explorer** (`virome75_explorer.html`, md5
`137b51213cfbe9d8123ec77177e3c1e7`, 188 nodes, 2026-11-21 model set; Part 2). Its default cluster set
`average` has 21 clusters; 10 of them hold two or more sites of the four priority families, and
fetchlists exist for all 10 plus 4 clusters of `average_t049` (Part 3, *v7.5 cluster inventory*).

**The unit of work is a cluster of one named cluster set, not a family group.** The v7 work was
reorganised into family groups on 2026-11-19 and that lost the cluster evidence, which is what the
LocARNA alignment actually establishes. The family priorities decide which clusters come first; the
clustering decides what goes into an alignment.

## Priority — 2026-12-08: v7.5 clusters, in family-priority order

Order follows **Tombusviridae → Solemoviridae → Secoviridae → Sinhaliviridae**, with the Track A
test first because it can only shorten the Track B list. Fetchlists are in `$SEEDS`; candidate names
are `aln_virome75_<set>_c<label>_<yymmdd>`.

| # | cluster | n | composition | alifold | first action |
|---|---|---:|---|---|---|
| 1 | `average` c16 | 5 | **2 class4** (Ethiopian tobacco bushy top off 84, Panax ginseng flexivirus off 102) + Apple luteovirus 1, Air potato 1, Asian prunus 2 | −28.99 = −12.24 + −16.75, 16 bp | **Track A test from the clustering itself**: align, then score the 3 uncalled members with class4_v9 and the 2 class4 members with the candidate, both directions |
| 2 | `average` c13 | 3 | Citrus vein enation (enamovirus, off 66), Ethiopian tobacco bushy top off 196, Patrinia mild mottle off 62 | −50.68 = −9.83 + −40.85, 24 bp | align. Highest covariance term of any cluster in the set, on 3 sequences, so read R-scape power before trusting it |
| 3 | `average` c10 | 4 | Suakwa and Luffa aphid-borne yellows (Polerovirus) + Cherry- and Peach-associated luteovirus | −19.06 = −5.40 + −13.66, 14 bp | align. This is the group the v7 `luteoA` split got wrong |
| 4 | `average` c8 | 5 | 5 Secoviridae: torradovirus ×2, Comovirinae ×2, waikavirus; all None found | −43.98 = −19.80 + −24.18, 24 bp | align. Strongest fold of any uncalled cluster |
| 5 | `average` c18 | 4 | Norway rat pestivirus off 387, White clover mottle (Solemo), Grapevine Tunisian ringspot and Green Sichuan pepper nepovirus (Seco); all None found | −27.43 = −4.85 + −22.58, 20 bp | align. Omitted from the first hand-picked selection |
| 6 | `average_t049` c14 | 6 → 4 | 6 Sinaivirus (Lake Sinai), all None found; 2 removed as ≥ 0.95 identical | −38.56 = −17.22 + −21.34, 25 bp | align. `average` c21 is the wider cluster the six sit inside; run one or the other |
| 7 | `average` c9, c7, c20, c1, c21 | 5–10 | mixed-family, or mostly covered (c1 is 6 class3; c20 folds to 0 bp) | see Part 3 | after 1–6 |

Deferred, unchanged in substance: `average` c14 and c15 are the Picornaviridae megrivirus element,
which is the existing cl5 / picorna seed (Part 3, *c14 + c15 is cl5*, under v7 numbering); c4, c5,
c17, c19 and c3 are Flaviviridae-dominated and belong to flaviLib.

---

## Superseded: priority by family group — 2026-11-19 to 2026-12-08

Everything from here to the end of Part 1 is kept as the record of how the work was organised between
2026-11-19 and 2026-12-08. It is keyed to **v7** cluster numbers and to family groups, and both are
superseded by the table above. The Track A results it produced (Part 3, *Track A pre-check result*)
remain valid as measurements.

Cluster numbers in this subsection are the v7 explorer's **`average_t041`** set.

## Priority — revised 2026-11-19 (JG): families first, in this order

**Tombusviridae → Solemoviridae → Secoviridae → Sinhaliviridae.** All other groups are deferred (see *Deferred items*).
The unit of work is a **family subgroup** of orderedRef sites, not an explorer cluster: the explorer
scatters each family across 6–11 mixed-family clusters and holds only about half of each family's sites
(Part 3, *Priority families*). Pools: `pools/<group>_down80.fa` (80-nt `downstream_seq`, for mlocarna) and
`pools/<group>.fetchlist` (stall −20/+150 in ordered-reference feature coordinates, for `esl-sfetch -Cf`).

| # | group | sites / acc | CM now | track | why / first action |
|---|---|---|---|---|---|
| **T1** | `TOMB_luteo` — *Luteovirus* | 15 / 9 | none | **B** (14); A class4 (1) — 2026-11-23 scan | no class anywhere in the genus; 11 of 15 in 3 reps. Three sub-patterns by LocARNA similarity (3′UTR 557 of NSPaV + NC_076018 261, mean sim 0.64; IGR/3′UTR of cherry / peach / apple luteoviruses, 0.45). Explorer put three of them (NSPaV 557 ×2, NC_031800 192) with two class4 sites in c4 → **score with class4_v9 first** |
| **T2** | `TOMB_umbraIGR_vs_cl3` — *Umbravirus* IGRs | 6 / 6 | 2 class3, 4 none | **B** — 2026-11-23 scan: cl3 < 10 bits on the 4 |  class3 already hits the IGR of NC_027710 and NC_034243; the other four umbravirus IGRs (NC_024808 196, NC_003853 154, NC_055564 62, NC_011515 162) have none. `cmalign --mapali` into the cl3 seed, no-loss rule |
| T3 | `TOMB_other_none` — carmo/pelarspo/tralespe | 5 / 5 | none | deferred | all SF < 0.5, five genera; no coherent group |
| **S1** | `SOLE_polero3UTR` — *Polerovirus* 3′UTRs | 13 / 13 | none | **B** | class3 is the polerovirus **IGR** element; nothing annotates the 3′UTR. Includes NC_031747 (SF 0.84), the Pepper vein yellows offset-414 trio (two are the 16c isolate pair), and NC_034246 3′UTR, which the explorer grouped with class3 IGRs (c10, sim 0.67) → **test against class3 before building** |
| **S2** | `SOLE_IGR_none` — mostly *Enamovirus* IGRs | 5 / 5 | none | **B** — 2026-11-23 scan: no cl3; class4 element 43–68 nt downstream in 2 | four enamovirus IGR stalls sit at offset 60–66, inside the 60–107 offset range of the 16 class3 polerovirus IGR sites (`SOLE_IGR_cl3`, the reference set). Most likely class3 not yet reaching enamoviruses |
| S3 | `SOLE_enamo_sobemo_3UTR` | 5 / 5 | none | deferred | 3 sobemovirus (SF < 0.5), 2 = Grapevine enamovirus 1 isolate pair (identical window) |
| **E1** | `SECO_none` | 29 / 24 | none (1 class4 elsewhere in the family) | **B** | explorer c8 (7 of 8) is its core: torrado/nepo/waika, alifold preview −18.91 with covariance −3.34. Add torradovirus NC_035219 + NC_035214 (identity 0.83) and NC_027926 site1 (0.88). 15 nepovirus sites at 2 reps / SF 0.30–0.49 are the test set, not seed |
| **L1** | `SINH_all` — *Sinaivirus* (Lake Sinai) | 11 / 8 | none | **B** | **one element**: offsets 563–568 and 69–70 are the same genomic position in features with different starts. 6 genomes, SF 0.60–0.80. Identity 0.74–0.86, so covariation power will be limited (the cluster-106 caveat) |

Within each family the order is: Track A checks first, because they require no new alignment and can only reduce the Track B list; then Track B.

**Next step, 2026-11-23:** `scan_priority_pools.sh --apply`. Reading the result: a window whose best hit
is `cl3` (T2, S2) or `4v9` (T1) below the annotation threshold, with its sequence span starting near
position 21, goes to Track A for that model; a window with no hit ≥ 10 bits stays in Track B.

## Deferred items — 2026-11-19

- **cl5 / picorna (megriviruses, explorer c14 + c15 + c3's NC_039004.1 9124).** Existing seed, 13 seqs.
  `cm/cl5.cm` = `cm/picorna.cm` (md5 `a5fa7bae…`), internal NAME `picornaresult`, Infernal 1.1.5:
  **nseq 13, eff_nseq 7.93, clen 53, 6 bp, 0 bifs**. clen 53 cannot come from the 32–35-nt sequences of
  `cl5_manual_jgg.stk` under default `cmbuild`, so the model's source alignment is unidentified; read its
  `COM` lines (Part 3 has the command). 3 seed sequences are no longer orderedRef sites; 8 orderedRef sites
  on these genomes are in no seed.
- **Duplicate model file:** `cm/cl4_v9.cm` is byte-identical to `cm/class4_cl4_v9_20260824.cm`
  (`37cd10be…`). Remove after a grep for references (one copy per model, flaviLib Part 9).
- **Other `cm/` contents not in any set:** `cl5.picorna.merge.dedup.cm` `a0667e47…`, `picornahit1.cm`
  `213e2eb6…`, `picornaPK.cm` `91af80a4…`, `picornaPK2.cm` `84c73098…`, `picornaPKseed.cm` `544247cc…`,
  `picornastem_seed.cm` `f0344452…`, `picornastem.cm` `3c2ad7c4…`, and the flaviLib candidates
  `cand_FJTB_261026.cm`, `cand_PLLG_260915*.cm`. Belong in MANIFEST.tsv once it exists.
- **`known6cm` tables have no class1c column**; add before any class count is quoted.
- Explorer clusters c4/c11 (class4), c17/c7 (Flaviviridae, flaviLib's), c12/c13/c18/c19 (mixed families):
  superseded as work units by the family groups; c18/c19's Sinaivirus members are in L1.

---

# Part 2. Which models annotate the explorer

## v7 explorer — 2026-11-19 (superseded by the section below)

The explorer (`figures/cluster/virome_explorer.html`, md5 `f5210d82e93c3c6827e6536531562773`)
carries two kinds of call:

| source | classes | threshold |
|---|---|---|
| node `cls`, from `work/10_postproc/123_peaks_annotated.csv` | 1a 19, 1b 32, 3 10, 4 6, None found 122 (and 1c 3, dumbbell 1 after local calls) | that table's own; unrecorded here |
| `DATA.local.models`, run by the explorer builder on the windows | `1c` md5 `7e134fdbb724f1e63c37e222359054cf`, `dumbbell` md5 `fe97a305f203ef660518ba94e62ef34b` | E ≤ 0.01; per-node values in `le` |

**Resolved 2026-11-19 from `README_261015-261019_re-run_viromelib.md`:**

- The local `1c` md5 `7e134fdb…` **is `class1c.cm`**, built 2026-09-17 (`cmbuild -F -n class1c` from
  `pesti_20260917_edit.stk`, 46 seqs, CLEN 84) and copied to the cluster and the local CM library on
  2026-10-15 (viromelib log, step 10). The `7e94ee7c…` in flaviLib Part 8 is a later rebuild, not this file.
- The explorer's notes name `work/06_filter_v7` and `work/10_postproc/123_peaks_annotated.csv`. The `cls`
  column therefore comes from the **2026-07-21 table's 5-CM set** (1a, 1b, 2, cl3, and the **old `cl4.cm`**,
  md5 `2128e2db…`, not `class4_cl4_v9`), plus the two local models. Explorer class `4` means old `cl4.cm`.
- **The node set predates the publication run.** The orderedRef run (391 sites) dropped 21 of the 385
  `fullBED` sites as false positives (SF inflated by a fragmented tile denominator; viromelib log 16h). At
  least one is an explorer node: **NC_009041.1 6257** (*Rehmannia mosaic virus*, c5, SF 0.62 → 0.14). The
  other 20 are not named in the log. Every candidate seed must be checked against the orderedRef sites
  table before it is used.
- **Reference for fetches:** `data/refseqs/ordered_ref/pilot_library_20260319.uniqueIDs.ordered.fa` on the
  cluster (1,521 features, md5 `44b72a91…`; RZ's copy `105c53c8…`, same sequences). Record names are
  `ACC|start-end_region`, 0-based end-exclusive, so `fetch` lists from `virome_explorer_scan.py` resolve
  against it directly. Whole-genome records are `ACC|genome`, and their genomic position equals the offset.
- **Library search for Track B** = cmsearch on that ordered reference; step 10 of the orderedRef run used
  default settings, i.e. **both strands and no `--toponly`** (the flaviLib decision-36 issue applies here too).

Class 2 does not occur in the 193 nodes.

## The v7.5 explorer and the 2026-11-21 model set — 2026-12-08

`figures/cluster/virome75_explorer.html`, md5 `137b51213cfbe9d8123ec77177e3c1e7`, prefix `virome75`,
dated 20261121. Its own notes state that it **replaces** `virome_explorer.html` and that **cluster
numbering is not comparable between the two**.

| | v7 (`virome_explorer.html`) | v7.5 (`virome75_explorer.html`) |
|---|---|---|
| md5 | `f5210d82e93c3c6827e6536531562773` | `137b51213cfbe9d8123ec77177e3c1e7` |
| nodes | 193 | 188 deduplicated |
| source | `work/06_filter_v7`, `123_peaks_annotated.csv` | `work/06_filter_v7.5/seq_split_u5`, `123_peaks_canonical_maxsf.v7.5.cm261121.csv` — the canonical table, one row per genomic stall, the covering tile with the highest median treated stall fraction |
| CM set | 5 models of the 2026-07-21 table (1a, 1b, 2, cl3, old `cl4.cm`) + local 1c and dumbbell | the 2026-11-21 set: **`class1b_v2`** in place of class 1b, **class 1d** = `cand_c106-137_pooled_261118`, and class 1c, 3, 4, dumbbell |
| `DATA.local.models` | 1c and dumbbell run by the builder | **empty** — no local models, so nodes carry no `le` |
| cluster sets | 7 (default `average_t041`) | 6: t054, hybrid, hdbscan, **average (default)**, average_t049, clade98 |
| window | ≤ 85 nt | ≤ 85 nt (132 of 188 exactly 85) |

Class calls in v7.5: None found 115, 1b 33, 1a 18, 3 11, 4 6, 1d 2, 1c 2, dumbbell 1. **Class 2 hits
none of the 188.**

Node overlap with v7: 176 shared ids, 17 only in v7, 12 only in v7.5. Two consequences:
- **Class 1d now covers NC_034017.1 off 176 and NC_034204.1 off 169** (Xishuangbanna aedes flavivirus,
  Menghai flavivirus). These are the flaviLib cluster-106 sites recorded on 2026-11-19 as uncovered;
  the pooled c106+c137 candidate was built and deployed in the interval.
- Adjacent-stall pairs are nearly gone: only NC_035467.1 (567/568) and NC_074993.1 (567/568) still
  have two nodes within 3 nt on one feature, against the several in v7. The canonical table's
  one-row-per-stall rule accounts for this.

---

# Part 3. Gap filling

The v7.5 cluster inventory comes first and is the current basis. Everything from *Gap register*
onward is the v7 record: keyed to **v7** cluster numbers (`average_t041`, 193 nodes) and to the
family groups used between 2026-11-19 and 2026-12-08. The Track A pre-check result is still valid as
a measurement; the cluster numbers in it are not comparable with v7.5's.

## v7.5 cluster inventory and the selection rule — 2026-12-08

`explorer_cluster_seeds.py` (md5 `80482f88095c7fe538fda6a7c144b631`) reads the explorer HTML alone —
no sites table, no reference — and writes both the fetchlists and
`$SEEDS/cluster_inventory_<set>.tsv`, one row per cluster **whether or not a fetchlist was written**,
with the reason. The fetchlists sent on 2026-12-08 before this script existed were made by an unsaved
script and are in `$SEEDS/superseded_261208_handpicked/`; they omitted c18.

Selection rule used (`--mode average --priority`): at least **2** members in Tombusviridae,
Solemoviridae, Secoviridae or Sinhaliviridae, and at least **3** sequences left after removing windows
≥ 0.95 identical to one already kept (higher stall fraction kept). Nothing else — no judgement about
fold quality enters the selection, so a weak cluster such as c20 (0 bp) is selected and its weakness
is visible in the table rather than hidden in a decision.

Fold columns: RNAalifold with RIBOSUM scoring (as mlocarna runs it) on each cluster's own embedded
LocARNA alignment, via ViennaRNA's Python module in the sandbox. Not a GATE 1 result; GATE 1 is what
`cm_candidate.sh align` reports from mlocarna on the laptop.

### Set `average` (the explorer's default), 21 clusters, 135 of 188 nodes clustered

| c | n | priority | no CM call | alifold total = energy + cov | bp | families | CM calls | fetchlist |
|---:|---:|---:|---:|---|---:|---|---|---|
| 21 | 9 | 9 | 9 | -26.99 = -11.44 + -15.54 | 13 | Sinhali:6,Seco:2,Tombus:1 | None found:9 | yes |
| 1 | 8 | 6 | 2 | -11.77 = -3.26 + -8.51 | 10 | Solemo:5,Astro:1,Tombus:1,Botourmia:1 | 3:6,None found:2 | yes |
| 20 | 10 | 6 | 3 | 0.0 = 0.0 + -0.0 | 0 | Solemo:4,Flavi:3,Tombus:1,Seco:1,Poty:1 | 3:4,None found:3,1d:2,1c:1 | yes |
| 8 | 5 | 5 | 5 | -43.98 = -19.8 + -24.18 | 24 | Seco:5 | None found:5 | yes |
| 10 | 4 | 4 | 4 | -19.06 = -5.4 + -13.66 | 14 | Solemo:2,Tombus:2 | None found:4 | yes |
| 7 | 9 | 3 | 5 | -7.73 = -0.96 + -6.77 | 7 | Flavi:5,Tombus:1,Unannotated:1,Solemo:1,Seco:1 | None found:5,1b:3,dumbbell:1 | yes |
| 13 | 3 | 3 | 3 | -50.68 = -9.83 + -40.85 | 24 | Tombus:2,Solemo:1 | None found:3 | yes |
| 18 | 4 | 3 | 4 | -27.43 = -4.85 + -22.58 | 20 | Seco:2,Flavi:1,Solemo:1 | None found:4 | yes |
| 9 | 5 | 2 | 4 | -23.52 = -3.34 + -20.18 | 21 | Botourmia:2,Seco:1,Solemo:1,Flavi:1 | None found:4,1a:1 | yes |
| 16 | 5 | 2 | 3 | -28.99 = -12.24 + -16.75 | 16 | Tombus:2,Betaflexi:2,Clostero:1 | None found:3,4:2 | yes |
| 2 | 6 | 1 | 4 | -13.48 = 1.75 + -15.23 | 18 | Virga:1,Beny:1,Marna:1,Tombus:1,Picorna:1,Botourmia:1 | None found:4,4:1,3:1 | — |
| 6 | 3 | 1 | 2 | -40.1 = -10.97 + -29.13 | 19 | Bromo:1,Tombus:1,Botourmia:1 | None found:2,4:1 | — |
| 11 | 3 | 1 | 2 | -37.44 = -4.17 + -33.28 | 20 | Flavi:2,Solemo:1 | None found:2,1b:1 | — |
| 12 | 4 | 1 | 3 | -43.06 = -13.48 + -29.58 | 20 | Flavi:3,Seco:1 | None found:3,1b:1 | — |
| 3 | 6 | 0 | 4 | -11.32 = -0.93 + -10.39 | 17 | Flavi:2,Virga:1,Picorna:1,Dicistro:1,Betaflexi:1 | None found:4,1a:1,1c:1 | — |
| 4 | 18 | 0 | 0 | -32.31 = -13.26 + -19.05 | 15 | Flavi:18 | 1b:18 | — |
| 5 | 16 | 0 | 0 | -34.23 = -11.52 + -22.72 | 20 | Flavi:16 | 1a:16 | — |
| 14 | 3 | 0 | 3 | -14.85 = -9.63 + -5.21 | 7 | Picorna:3 | None found:3 | — |
| 15 | 5 | 0 | 5 | -18.88 = -9.18 + -9.7 | 9 | Picorna:5 | None found:5 | — |
| 17 | 6 | 0 | 2 | -45.52 = -13.8 + -31.72 | 20 | Flavi:6 | 1b:4,None found:2 | — |
| 19 | 3 | 0 | 3 | -53.76 = -22.93 + -30.83 | 20 | Flavi:2,Botourmia:1 | None found:3 | — |

53 nodes are in no cluster in this set, **10 of them in the four priority families**; those cannot be
cluster-informed here. Clusters 14 and 15 are the Picornaviridae megrivirus element (the existing
cl5 / picorna seed); 3, 4, 5, 17 and 19 are Flaviviridae-dominated.

### Set `average_t049`, the 4 selected clusters of 14

| c | n | after dedup | priority | no CM call | alifold | bp | families |
|---:|---:|---:|---:|---:|---|---:|---|
| 3 | 3 | 3 | 3 | 3 | -90.43 = -21.23 + -69.2 | 28 | Seco:3 |
| 10 | 3 | 3 | 2 | 1 | -30.26 = -3.87 + -26.4 | 21 | Tombus:1,Solemo:1,Botourmia:1 |
| 12 | 4 | 3 | 4 | 1 | -22.49 = -7.12 + -15.37 | 17 | Solemo:3,Seco:1 |
| 14 | 6 | 4 | 6 | 6 | -38.56 = -17.22 + -21.34 | 25 | Sinhali:6 |

`average_t049` c14 is the six Sinaivirus sites alone, which `average` c21 holds together with two
Secoviridae and one Tombusviridae. Running both would align the same six sequences twice.

### What the v7.5 clustering changes

- **c16 is a Track A test produced by the clustering**: two class4 sites and three uncalled sites in
  one cluster. Under v7 this question had to be set up by hand from the family groups.
- **The v7 luteovirus split is not reproduced.** Cherry off 192 and Peach off 401, grouped as
  `luteoA`, are in `average` c10 with two poleroviruses. Apple luteovirus 1 off 90, grouped as
  `luteoB`, is in `average` c16 with the class4 sites.
- The Secoviridae group is 5 sequences here, against the 7 of v7 c8: the node set and the cut both
  changed. The sites outside the explorer remain the test set for a library search, not seed material.

## Gap register — v7, 2026-11-19 (superseded)

From `virome_explorer_scan.py register` on set `average_t041` (dated 20261104 in the explorer).
"n_acc" counts distinct accessions; the embedded MSA holds one sequence per accession. Track is
derived mechanically: B where every member is None found, A-or-B where a class is present.

| cluster | nodes | acc | None found | CM classes | families | track |
|---|---:|---:|---:|---|---|---|
| 1 | 5 | 5 | 0 | 3:5 | Solemo 4, Tombus 1 | covered |
| 2 | 22 | 10 | 0 | 1b:22 | Flavi 22 | covered |
| 3 | 5 | 5 | 4 | 3:1 | Virga, Solemo, Marna, Tombus, Picorna | A (3) or B |
| 4 | 8 | 8 | 6 | 4:2 | Tombus 3, Botourmia 3, Beny 1, Bromo 1 | A (4) or B |
| 5 | 9 | 9 | 5 | 1a, dumbbell, 1c, 1b: 1 each | Flavi 4, 5 others | A or B |
| 6 | 16 | 13 | 0 | 1a:16 | Flavi 16 | covered |
| 7 | 5 | 5 | 3 | 1b:2 | Flavi 5 | A (1b) or B |
| **8** | 8 | 8 | **8** | — | **Seco 7**, Tombus 1 | **B** |
| 9 | 7 | 7 | 4 | 1a, 3, 1c: 1 each | Flavi 2, Botourmia 2, 3 others | A or B |
| 10 | 11 | 11 | 8 | 3:3 | Solemo 4, Flavi 3, Seco 2, 2 others | A (3) or B |
| 11 | 4 | 4 | 2 | 4:2 | Betaflexi 2, Tombus 1, Noda 1 | A (4) or B |
| 12 | 4 | 4 | 3 | 1b:1 | Flavi 2, Botourmia 1, Seco 1 | A (1b) or B |
| 13 | 4 | 4 | **4** | — | Flavi 2, Botourmia 1, Dicistro 1 | B |
| **14** | 3 | 3 | **3** | — | **Picorna 3** | **B** |
| **15** | 5 | 5 | **5** | — | **Picorna 5** | **B** |
| 16 | 5 | 5 | 3 | 1b:2 | Flavi 2, Tombus, Solemo, Seco | A (1b) or B |
| 17 | 6 | 4 | 1 | 1b:4, 1c:1 | Flavi 6 | A (1b/1c) |
| 18 | 4 | 4 | **4** | — | Betaflexi, Sinhali, Tombus, Clostero | B |
| 19 | 4 | 4 | **4** | — | Sinhali 2, Seco 2 | B |
| unassigned | 58 | 54 | 55 | 4:2, 1a:1 | 18 families | — |

Totals: 193 nodes, 135 in 19 clusters, 58 unassigned. None found: 122, of which 67 are in a cluster.

## GATE 1 preview — RNAalifold on each cluster's embedded LocARNA MSA

`gate1_preview.py`, ViennaRNA 2.8.0 defaults, sandbox. Columns follow RNAalifold's printout
(total = energy + covariance). The ViennaRNA Python call `eval_covar_structure()` returns the
covariance term with the **opposite sign** to the printout; the script negates it (checked on a
perfectly covarying 4-sequence toy alignment). Reference values from flaviLib GATE 1: hepaci
−24.24, pesti −11.61, pegivirus −3.56 (set aside), pooled-59 −3.25.

| cluster | nmsa | cols | mean pair id | total | energy | covariance | bp |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | 5 | 96 | 0.51 | −10.76 | −7.08 | −3.68 | 16 |
| 2 | 10 | 113 | 0.41 | −13.44 | −9.18 | −4.26 | 13 |
| 3 | 5 | 109 | 0.30 | −5.42 | −3.38 | −2.04 | 16 |
| 4 | 8 | 106 | 0.35 | −10.93 | −7.97 | −2.95 | 9 |
| 5 | 9 | 127 | 0.26 | 0.00 | 0.00 | 0.00 | 0 |
| 6 | 13 | 100 | 0.46 | −11.70 | −10.16 | −1.54 | 15 |
| 7 | 5 | 103 | 0.39 | −3.35 | −2.96 | −0.39 | 12 |
| **8** | 8 | 117 | 0.37 | **−18.91** | −15.56 | **−3.34** | 21 |
| 9 | 7 | 112 | 0.24 | −0.52 | 0.23 | −0.75 | 4 |
| 10 | 11 | 126 | 0.29 | 0.00 | 0.00 | 0.00 | 0 |
| 11 | 4 | 100 | 0.36 | −12.07 | −8.45 | −3.62 | 14 |
| 12 | 4 | 99 | 0.31 | −16.06 | −12.12 | −3.94 | 16 |
| 13 | 4 | 104 | 0.28 | −6.43 | −4.62 | −1.81 | 6 |
| 14 | 3 | 42 | 0.97 | −9.63 | −9.63 | 0.00 | 7 |
| 15 | 5 | 85 | 0.69 | −10.56 | −10.08 | −0.48 | 7 |
| 16 | 5 | 98 | 0.38 | −10.60 | −9.12 | −1.48 | 14 |
| 17 | 4 | 96 | 0.50 | −22.05 | −17.30 | −4.75 | 20 |
| 18 | 4 | 101 | 0.29 | −15.77 | −10.90 | −4.88 | 15 |
| 19 | 4 | 104 | 0.42 | −5.95 | −4.32 | −1.62 | 7 |

Consensus structures of the priority clusters:

```
c8   .........((((........................((((((.......))))))....))))(((.(.......).)))(((((((.......)))))))...............
c14  ....(((((((.......))))))).................
c15  ....(((((((........)))))))...........................................................
```

Reading: c14 has zero covariance because its three sequences are 0.97 identical, not because the
hairpin is unsupported. c14's windows are 42 nt against c15's 59–85, consistent with each c14
window ending where the genome's next stall (62 nt downstream) begins; check against the peak
table before treating the c14 window as the element's full length.

## Cluster stability across the explorer's seven frozen sets

Best Jaccard overlap of each `average_t041` cluster with any cluster of the other sets. A cluster
that exists only in the `average` family of cuts is more likely a cut artefact.

| cluster | n | t054 | hybrid | hdbscan | average | t048 | clade98 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 4 | 8 | 0.00 | 0.50 | 0.38 | 0.62 | 0.38 | 1.00 |
| 7 | 5 | 0.00 | 0.14 | 0.00 | 1.00 | 0.00 | 0.00 |
| 8 | 8 | 0.30 | 0.32 | 0.30 | 0.75 | 0.38 | 1.00 |
| 11 | 4 | 0.00 | 0.40 | 0.40 | 0.00 | 0.00 | 0.00 |
| 12 | 4 | 0.00 | 0.11 | 0.00 | 1.00 | 0.00 | 0.00 |
| 13 | 4 | 0.00 | 0.00 | 0.00 | 1.00 | 0.00 | 0.00 |
| 14 | 3 | 0.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |
| 15 | 5 | 0.80 | 0.56 | 0.62 | 1.00 | 0.80 | 1.00 |
| 17 | 6 | 0.23 | 0.23 | 0.24 | 1.00 | 0.67 | 1.00 |
| 18 | 4 | 0.00 | 0.24 | 0.50 | 1.00 | 0.75 | 1.00 |
| 19 | 4 | 0.29 | 0.24 | 0.29 | 1.00 | 0.00 | 1.00 |

c14 and c15 are the most stable no-CM clusters. c8 is whole in `clade98` but split in the
single-cut, hybrid and HDBSCAN sets, so the Track B alignment should be read for a subgroup
(the 7 Secoviridae without the Tombusviridae window) as well as for all 8.

## Explorer nodes against the orderedRef sites table — 2026-11-19

`xcheck.py` on `261019_re-run_viromelib_orderedRef_orderedRef.known6cm.sites.csv` (391 sites) and
`…peaks_annotated_known6cm.csv` (24,187 candidate rows). A node matches a site on feature + offset within
3 nt. Output: `explorer_vs_orderedRef.tsv`, one row per node.

| status | nodes |
|---|---:|
| kept, same offset | 188 |
| kept, offset shifted 1–2 nt (NC_027703.1, NC_030290.1; both unclustered) | 2 |
| **dropped** (candidate row exists, fails the gates in orderedRef) | **3** |

The three dropped nodes, all None found:

| node | cluster | orderedRef SF | reps |
|---|---|---:|---:|
| NC_009041.1 6257, *Rehmannia mosaic virus* | **c5** | 0.14 | 0 |
| NC_025837.1 5674, *Sauropus yellowing virus* | **c3** | 0.28 | 1 |
| NC_038787.1 8064 | unassigned | 0.21 | 1 |

None of the priority clusters (c8, c14, c15, c4, c11, c18, c12) loses a member. c3 drops to 3 None found +
1 class3; c5 to 4 None found. **Class calls agree on all 193 nodes**: explorer `4` (old `cl4.cm`) =
`class4_cl4_v9` on the same 6 nodes, and the 3 explorer `1c` nodes have no call in the table, because
**the `known6cm` table carries no class1c column** (6 models: 1a, 1b, 2, cl3, class4_v9, dumbbell).

**203 of the 391 sites are not in the explorer.** This is a selection rule, not loss: they are the weaker
sites (median SF 0.38 against 0.68; 145 of 203 pass in only 2 replicates). 195 of the 203 have SF < 0.5,
consistent with `extract_downstream_seqs.py --min-treated-sf 0.5`. The 8 with SF ≥ 0.5 include four
*Sinaivirus* (Lake Sinai virus) sites at SF 0.68–0.80, which are relevant to c18 and c19; why they are absent is
not determined (sequence dedup is the likely cause). Of the 203, **183 have no CM hit**, so the no-hit
pool outside the explorer (183) is larger than inside it (121).

Consequences for the candidates:
- **c14 + c15 (megriviruses)**: the sub-0.5 set holds further copies in the same and related genomes —
  NC_024120.1 (megrivirus A2, 3 sites), NC_033793.1 (megrivirus B3CP-APO, 2), and second sites on
  NC_023858.1, NC_024768.1 and NC_039004.1. These are exactly what the pooled model's library search
  should recover; they are the test of it, not seed material.
- **c8 (Secoviridae)**: 14 no-hit Secoviridae sites outside the explorer, mostly nepoviruses at SF 0.30–0.49.
  Same role: the library search should find them if c8's element is shared.
- The Track B library search is on the ordered reference, so it reaches all 391 sites regardless of the
  explorer's SF cut. Score each candidate's library hits against this table: hits at sites outside the
  explorer are the evidence of generality.

## c14 + c15 is cl5: the existing picorna seed, read against orderedRef — 2026-11-19

Seeds on the laptop (`build/cl5/seed/`, `build/picorna/seed/`): `cl5_manual_jgg.stk`, `picornaPK.stk` and
`picornastem.stk` hold **the same 13 sequences**, 32–35 nt each (the single hairpin), named
`ACC|peakNN|pos=<genomic stall>|len=90`. `cl5coords.txt` is a different, 14-entry 80-nt fetch list: it adds
NC_035110.1 4804 and NC_033793.1 10005 and lacks NC_025432.1 6757. `picornahit1_coords.txt` lists 19
cmsearch hit spans of a first model, including NC_054727.1 30049 and NC_077026.1 11705.

**Every c14 and c15 member is already a seed sequence**, and the seed already holds both array positions
for NC_023858.1 (9412 / 9473), NC_024768.1 (9217 / 9278) and NC_024769.1 (9244 / 9306). The explorer split
the element across three clusters: c14 = 5′ copies, c15 = 3′ copies, and **NC_039004.1 9124 sits in c3**,
so c3's "class3 extension" reading is wrong for that member.

The seed against the 391-site table (`stall_site_genomic_position` within 3 nt):

| | sequences |
|---|---|
| seed sequences that are orderedRef sites | 10 of 13 |
| **seed sequences that are not sites in orderedRef** | **3**: NC_024767.1 6991 (best candidate SF 0.26, 0 reps), NC_025432.1 6757 (0.29, 1 rep), NC_028970.1 7095 (0.27, 0 reps) |
| picornahit1 spans with no candidate row at all | NC_054727.1 30049, NC_077026.1 11705 (not stall sites; model hits only) |

orderedRef sites on these genomes that **no seed holds** — the test set for a library search:

| site | organism | SF | reps |
|---|---|---:|---:|
| NC_024120.1 9388, 9398, 9604, 9605 | megrivirus A2 (genome absent from the seed) | 0.30–0.58 | 2–3 |
| NC_033793.1 9798 | megrivirus B3CP-APO | 0.48 | 3 |
| NC_033793.1 10005 / 10006 | same (in `cl5coords.txt`, not in the `.stk`) | 0.62 / 0.41 | 3 / 2 |
| NC_035110.1 4804 | Fur seal picorna-like virus (explorer c5; in `cl5coords.txt` only) | 0.52 | 3 |
| NC_035110.1 7915 | same | 0.43 | 2 |
| NC_039004.1 9154 | megrivirus E1 | 0.43 | 2 |
| NC_028970.1 7221 | Avisivirus | 0.51 | 3 |

None of the 22 sites on these genomes carries a CM hit in the 6-model table. Pairs 1 nt apart (9473/9474,
9604/9605, 10005/10006) are the adjacent-site question of viromelib decision 4, not separate elements.

**Track:** cl5 has a seed and, on the cluster, a model (`cl5.cm` = `picorna.cm`, identical md5; viromelib
log step 1e) that was never deployed or recorded. So this is not Track B from the explorer clusters. Next:
1. Locate `cl5.cm` / `picorna.cm`, `cmstat` it, and confirm it was built from `cl5_manual_jgg.stk`
   (nseq 13, clen ≈ 33). Rebuild here if it cannot be traced.
2. `cmsearch --toponly` on the ordered reference; score hits against the 22 sites above.
3. Decide the 3 seed sequences that are no longer sites (keep as homologues, or remove). This is a call
   about what the seed means, not a gate.
4. A 33-nt single hairpin has little room for covariation; GATE 1/2 will be weak by construction, and
   the 80/90-nt windows in `cl5coords.txt` are the place to look for a larger element (PK, per
   `picornaPK*.stk`).

## Priority families: orderedRef sites, explorer coverage, subgroups — 2026-11-19

`family_pools.py` → `pools/priority_family_sites.tsv` (one row per orderedRef site of the four families:
genus, region, offset, SF, reps, 6-model class, explorer node/cluster, and for sites outside the explorer
the most similar explorer node of the same family by global identity of the 80-nt `downstream_seq` — a
sequence proxy for triage, not a structural similarity).

| family | sites | acc | no CM hit | of which SF ≥ 0.5 | in explorer | explorer clusters it is spread over |
|---|---:|---:|---:|---:|---:|---|
| Tombusviridae | 31 | 20 | 27 | 13 | 18 | 11 (c1, 3, 4, 5, 8, 9, 10, 11, 16, 18, unassigned) |
| Solemoviridae | 40 | 33 | 24 | 14 | 20 | 5 + unassigned; 16 class3 |
| Secoviridae | 30 | 25 | 29 | 15 | 16 | 7 + unassigned; c8 holds 7 |
| Sinhaliviridae | 11 | 8 | 11 | 8 | 5 | c18, c19, unassigned |

Within-family regrouping of the explorer nodes (average linkage at 0.41 on the explorer's LocARNA
similarities, restricted to the family): Tombusviridae 3 luteovirus groups of 2–3 plus the two class3
umbravirus IGRs; Solemoviridae the two class3 IGR groups (= c1, c10), a 3-site polerovirus 3′UTR group
(NC_018571, NC_027703), a Pepper vein yellows pair, and two enamovirus pairs; Secoviridae the c8 group of 7
and three pairs; Sinhaliviridae the NC_035112/NC_035113 pair (sim 0.79). The subgroups in Part 1 extend these
with the sites outside the explorer.

Taxonomy note: the explorer's `genus` field is the old positional one (luteoviruses read
*Regressovirinae*); the groups use the TaxID `genus` from the sites table.

## Track A pre-check result — 2026-11-23

`scan_priority_pools.sh --apply` (md5 `c8028888…`), log `$LOG/261123_trackA_scan.txt`, outputs
`explorer_scan_261119/trackA_scan/`. Ordered reference md5 44b72a91… (cluster copy), 1,521 records,
`-Z 0.672040`. 79 windows, stall −20/+150, the stall at window position 21. Seven models (six annotation
models + class1c), `--toponly -T 10`.

| group | windows | any hit ≥ 10 bits | hits |
|---|---:|---:|---|
| T2 `TOMB_umbraIGR_vs_cl3` | 6 | 2 | cl3 on the two already-annotated sites only: NC_027710.2 37.0 bits, E 5.2e-07; NC_034243.1 34.4, 2.5e-06; both model 1–52, sequence 21–67 (at the stall). **The four unannotated umbravirus IGRs score < 10 bits with cl3** |
| T1 `TOMB_luteo` | 15 | 1 | class4_v9 on NC_076018.1 3′UTR site0: 16.1 bits, E 0.0088, model 1–42, sequence 22–72 (at the stall) |
| S2 `SOLE_IGR_none` | 5 | 2 | class4_v9 on NC_074968.1 (33.6 bits, E 1.3e-08, sequence 64–109) and NC_029993.1 (20.1, 4.3e-04, 89–133): **43 and 68 nt downstream of the stall**. No cl3 hit on any of the five |
| S1 `SOLE_polero3UTR` | 13 | 0 | — |
| E1 `SECO_none` | 29 | 0 | — |
| L1 `SINH_all` | 11 | 0 | — |

Reading, per group:

- **T2 → Track B.** class3 does not score the four unannotated umbravirus IGRs (NC_003853.1, NC_011515.1,
  NC_024808.1, NC_055564.1) even at 10 bits, so aligning them into the cl3 seed would not be supported by the
  model. They become a 4-sequence Track B group; the two class3 umbravirus sites are the comparison.
- **T1 → Track B for 14 of 15.** NC_076018.1 3′UTR site0 is a **Track A candidate for class4_v9**: hit at the
  stall, but weak (16.1 bits). It carries no class4 call in the `known6cm` table, consistent with the
  annotation search running on both strands (twice the database size, so about E 0.018, above 0.01); not
  verified.
- **S2 → Track B for the stalled element; a class4 element lies downstream.** In the candidate table,
  NC_029993.1 has a separate stall at offset 129/131 (SF 0.15, 1 rep) that **does** carry the class4 call
  (E 0.00086, model 1–45). NC_074968.1 has a weak stall at offset 135, inside its class4 hit, with no call. So in
  these enamovirus IGRs the strong stall (offset 62–66, SF 0.52–0.65) is an unmodelled element **upstream** of a
  class4 element, not class4 itself.
- **S1, E1, L1 → Track B confirmed.** No existing model scores any window ≥ 10 bits.

Window lengths: windows are cut at the end of the feature record. For 3′UTR features that end is the genome
end. For four intergenic features (NC_010806.1, NC_011515.1, NC_024808.1, NC_031800.1) the window ends
81–134 nt after the stall at the feature boundary, while the genome continues; enough for an element of
the size of the existing models (42–93 nt), but an element extending past the boundary would be cut.
Shortest downstream spans: NC_014545.1 and NC_032433.1 site1, 33 nt; NC_015050.1 / NC_075416.1, 37 nt
(all at a genome end).

## Running flaviLib's cm_candidate.sh on viromelib — 2026-11-23

Read from `flaviLib/scripts/flavi_env.sh` (md5 f86b43a3…) and `cm_candidate.sh` (fde33df3…).
`cm_candidate.sh` sources `flavi_env.sh` unconditionally (line 19), and `flavi_env.sh` assigns every
path as `: "${VAR:=default}"`, which **keeps a value already exported**. So `cm_candidate.sh` runs unmodified
on viromelib provided `virome_env.sh` has been sourced. Variables it reads and their viromelib values:

| variable | used for | flaviLib default | viromelib (from `virome_env.sh`) |
|---|---|---|---|
| `INFERNAL` | builds: `$INFERNAL/build/<CAND>/$ITER` | `flaviLib/work/infernal` | `work/infernal` |
| `DOC` | `clog` → `cm_log.py` writes the run log | `flaviLib/workflows/CM_CANDIDATES.md` | `workflows/CM_CANDIDATES.md` (this file) |
| `FA` | `build`: library search target | flavi TRUEordered library | the ordered reference (= REF, md5 44b72a91…) |
| `ITER` | working subdirectory | `iter_v1_explorer80` | `iter_v1_seed101` |
| `DB` | `build`: wider search | `work/infernal/fa/RNAvirus_CompleteAssem_No_CoV-2.fa` | same (shared) |
| `FLAVISCRIPTS` | `cm_iterate.sh`, `cm_log.py` | `flaviLib/scripts` | same |
| `CONDA_ENV` | `flavi_require` activates it | `viromelib` | same |

Verified on a mock tree with `INFERNAL` and `ITER` set to flaviLib values in the calling shell: after
`source virome_env.sh`, all of the above resolve to viromelib.

**Consequence for this file:** `clog` writes into the laptop copy of this document. From the first
`cm_candidate.sh` run on, the laptop copy is the authoritative one; edits made elsewhere must start
from it.

## Seed windows: `downstream_seq` is truncated at the tile end — 2026-11-23

`downstream_seq` in the sites table is the sequence from the stall to the 3′ end of the stall's tile
(196-nt tiles), capped at 80 nt: across the 391 sites it is 22–80 nt, median 80, lower quartile 53. The
`<group>_down80.fa` files in `pools/` are built from it and are **not used for alignment**. Track B seeds are
fetched from the ordered reference by `make_trackB_seeds.py`: stall to +100 (101 nt), cut at the feature
end. This is the flaviLib decision-37 conclusion (truncated windows remove the 3′ partner bases).

Seed decisions:
- T1: `NC_076018.1|4811-5224_3UTR|site0` excluded (Track A candidate for class4_v9, Part 3).
- T2: the two class3 umbravirus sites (NC_027710.2, NC_034243.1) excluded: they are the comparison, and
  including them would pull the consensus toward class3, which the scan showed does not fit the other four.
- **Excluded sites are held out, not discarded.** Each Track B group starts as a separate alignment that
  may later be merged into an existing class. The held-out sites are the test of that: once a candidate
  is built, NC_076018.1 site0 is scored with both the T1 candidate and class4_v9, and the two class3
  umbravirus sites with both the T2 candidate and cl3.
- **Merge test** (as flaviLib Part 8, overlap check; `cm_candidate.sh build` prints it): (1) score each
  seed with the other model, both directions, and compare bit scores (one family scores well both ways;
  related families moderately; unrelated not at all); (2) compare hits by stall position, not accession
  (`hits_at_stall`, `cm_round_stats.py overlap`); (3) if one family, merge by `cmalign --mapali` of the
  candidate's sequences into the existing seed, rebuild under the seed's Infernal version
  (`cm_env_require`), and accept only if every hit of the existing model is retained (no-loss rule).
  Otherwise the candidate stays separate and is named `class<N>` on acceptance.
- S2 is not a merge question for class4: the class4 element there is a second element 43–68 nt
  downstream of the stall (Part 3, *Track A pre-check result*).
- Candidate names: `aln_<CODE>_<group>_<yymmdd>`, e.g. `aln_TOMB_luteo_261123` (group replaces the
  flaviLib `c<N>` member token, since these groups are not explorer clusters).

## Candidate cards

None yet. Cards follow flaviLib Part 3's format.

---

# Part 4. Model statistics

Empty. Columns as flaviLib Part 4: nseq, eff_nseq, clen, bps, bifs, relent.

---

# Part 8. Methods

## What differs from flaviLib, and where each difference is handled

| | flaviLib (flavi150 explorer) | viromelib (virome explorer) | handled by |
|---|---|---|---|
| node `id` stall | **genomic** (`FEATURE\|genomic_stall`) | **offset in the feature**, 0-based (`NC_000874.1\|3404-3697_intergenic\|62` → genomic 3466) | `virome_explorer_scan.py` writes `genomic_stall` = feature start + offset (flaviLib Part 9 convention) |
| whole-genome features | none | 3 nodes, `NC_012532.1\|genome\|<offset>` (Zika virus) | genomic = offset (feature start 0), as the sites table reports it |
| cluster field | `fz` on each node (old) / `DATA.sets` (new) | `DATA.sets[mode].cl` only, 0-based, −1 unassigned; **cluster number = `clusters[cl].label` = cl + 1** | `extract` writes the label into `fz` |
| views | all, 01mM, 10mM | `all` only (no Mg split) | — |
| frozen sets | one (2026-10-28) | seven; explorer default `average_t041` (20261104) | `extract --mode`; default `average_t041` |
| window | ≤ 80 nt | ≤ 85 nt (125 of 193 exactly 85) | iteration directory `iter_v1_explorer85` |
| per-cluster MSA | not embedded | embedded LocARNA MSA, one sequence per accession (`inmsa`) | `msa` subcommand; `seqs --msa-only` gives the matching FASTA |
| MSA blocks | — | some embedded MSAs are two LocARNA blocks with no blank line (c5 seen) — the `duplicate seq name` case of flaviLib's shell notes | `msa` joins blocks, as `stk_oneblock` |
| node fields | `e1c, ev, fam, q, xr` | `fam, le, xr, ev, q` (`le` = local model E-values) | `local_cm` column in `nodes.tsv` |

The table above describes the **v7** explorer, which `virome_explorer_scan.py` was written for. For
v7.5 the differences that matter are in Part 2; `explorer_cluster_seeds.py` reads either file, since
it depends only on `DATA.nodes`, `DATA.sets` and the node id format, which are unchanged.

`nodes.tsv` columns: `node id acc genomic_stall species genus family cls fz inmsa sf det xr ev
local_cm seq_len`. This is a superset in a different order from flaviLib's
(`node id species genus cls fz sf det seq_len`): **any flaviLib reader that indexes columns by
position, not by header name, will read the wrong field.** `explorer_class1b_clusters.py` and
`class1b_arrays.py nodes` are the ones to check before using them here.

## Scripts

| script | md5 | what it does |
|---|---|---|
| `virome_explorer_scan.py` | `d156374a0dcb880bced3dd82057c2a86` | `extract` (data.json, nodes.tsv, nodes.fa, clusters.tsv; backs up existing outputs to `.bak` before writing), `register` (gap_register.tsv), `seqs`, `msa`, `fetch`. Standalone, no helpers. Written 2026-11-19; tested on the virome explorer only |
| `virome_infernal_init.sh` | `91a295a2412968b95c10ba408bf77f45` | check-only by default, `--apply` to write; never overwrites. Reports the layout under `work/infernal`, lists existing `build/` folders, reports the flaviLib Track B helpers with md5s and **whether `flavi_env.sh` lets `INFERNAL` and `DOC` be set by the caller**, then extracts the explorer into `explorer_scan_<yymmdd>/` and writes seeds for the register clusters. Tested on a mock tree |
| `gate1_preview.py` | `2d96e4e584a416a75a574922f293bcd5` | RNAalifold (ViennaRNA Python) on each embedded MSA; preview only |
| `virome_env.sh` | `d48e8e72b0e1b2c2a90032b3ea092aa9` | **source** before any viromelib CM command (zsh or bash). Exports ROOT, INF (= INFERNAL), CMDIR, DOC, SCRIPTS, SCAN, POOLS, OUT, LOG, EXPLORER, REF; replaces values left by flaviLib's `flavi_env.sh`. Chooses REF **by md5** among the laptop copies of the ordered reference; `REF_VIROME=` forces one. Exports `FA` (= REF), `ITER` (`iter_v1_seed101`; `ITER_VIROME=` overrides) and `FLAVISCRIPTS`, so flaviLib's `cm_candidate.sh` builds in the viromelib tree (see *Running flaviLib's cm_candidate.sh on viromelib*). 2026-12-08: repointed at the v7.5 explorer — `V75`, `SEEDS`, `LOG`, `OUT`, `EXPLORER` are v7.5's, the v7 directories stay as `SCAN_V7`/`POOLS_V7`/`OUT_V7`/`EXPLORER_V7`; `SCAN` is kept only because `cm_candidate.sh` prints it in one hint message; `SITES_CSV` is located by name (`123_peaks_canonical_maxsf.v7.5*.csv`, `SITES_CSV_VIROME=` overrides) after the guessed path proved wrong. Creates `$LOG`, `$SEEDS`, `$OUT`. Tested under bash on a mock tree |
| `explorer_cluster_seeds.py` | `80482f88095c7fe538fda6a7c144b631` | fetchlists and a cluster inventory **from the explorer HTML alone**. Per selected cluster: `<set>_c<label>.fetchlist` (stall to +100, cut at the feature end), `<set>_c<label>.removed`. Always `cluster_inventory_<set>.tsv` for every cluster in the set, selected or not, with the reason — so a skip is recorded rather than implied. `--priority` selects by family membership and sequence count only; fold columns are filled when ViennaRNA's Python module is importable and left empty otherwise. Identity is computed in pure Python, no biopython. Prints the candidate name per cluster. Written 2026-12-08 after the first v7.5 fetchlists were made by an unsaved script; reproduces `average_c8.fetchlist` byte for byte |
| `make_trackB_seeds.py` | `72dbb82206d1f81fbd5c3677db453c2f` | Track B seed FASTAs **fetched from the ordered reference** (stall to +100, cut at the feature end), not from `downstream_seq`. Removes, in order: `--exclude` sites, adjacent stalls (≤ 3 nt, same feature), identical fetched windows; the higher-SF site is kept; every removal listed in `<group>_seed101_removed.tsv`. Never overwrites. Tested with a mock reference and a mock `esl-sfetch` |
| `scan_priority_pools.sh` | `c8028888d8a66fb5d771afba78b5ea19` | Track A pre-check for the priority pools: fetches stall −20/+150 windows from the ordered reference, `cmsearch --toponly -T 10 -Z <ordered-ref Mb>` with the six annotation models + class1c, then summarises. Check-only by default, `--apply` to run; writes only under `explorer_scan_261119/trackA_scan/`, never overwrites. Refuses a `REF` whose md5 is not 44b72a91…/105c53c8…. Written 2026-11-23; refusal path tested on a mock tree, search path not run (no Infernal here) |
| `summarise_trackA_scan.py` | `8629f3fd90e9855205c7fed6bd83ba53` | per window, best hit per model (bits, E, cm span, seq span); stall is at window position 21. Tested on mock tblout |

The Track B scripts are flaviLib's (`cm_candidate.sh`, `cm_iterate.sh`, `cm_round_stats.py`,
`cm_log.py`, `flavi_env.sh`), unmodified. **Whether they can write into the viromelib tree without
modification is not yet known**: flaviLib Part 8 says `flavi_env.sh` is overridable for `ROOT=`,
`ITER=` and `CONDA_ENV=`, and does not list `INFERNAL` or `DOC`. If it hard-sets them,
`cm_candidate.sh` will create viromelib builds in `flaviLib/work/infernal` and log into the
flaviLib document. `virome_infernal_init.sh` prints the relevant lines; decide from those whether
a `virome_env.sh` is needed.

## Commands

```bash
# 0. setup (laptop, under bash -- flaviLib Part 8, Invocation)
cp virome_explorer_scan.py virome_infernal_init.sh ~/Desktop/viromelib/scripts/
bash ~/Desktop/viromelib/scripts/virome_infernal_init.sh            # check
bash ~/Desktop/viromelib/scripts/virome_infernal_init.sh --apply    # write

SCAN=~/Desktop/viromelib/work/infernal/explorer_scan_261119
CMSET=~/Desktop/viromelib/work/infernal/cm/cm_set_261021

# priority 0: every current model against the explorer windows
conda activate viromelib
for CM in "$CMSET"/*.cm ~/Desktop/viromelib/work/infernal/cm/class1b_v2_inf112.cm; do
  b=$(basename "$CM" .cm)
  cmsearch --toponly -T 10 --cpu 4 -o /dev/null --tblout "$SCAN/$b.tbl" "$CM" "$SCAN/nodes.fa"
done
# the tblout target is the node id (FEATURE|offset); per node keep the best plus-strand hit
```

The fetch lists from `fetch` give positions **inside a feature record** (stall offset −20 / +150),
as flaviLib's do. They are valid only against a reference FASTA whose records are named by feature
(`NC_000874.1|3404-3697_intergenic`). The virome reference FASTA's path and record naming are not
yet recorded here.

---

# Part 9. Reference

## Naming

As flaviLib Part 9: `<stage>_<CODE>_<members>_<yymmdd>`, stage `aln_` / `cand_` / `conf_` /
`class<N>`, alignment round in the directory (`iter_v1_explorer85`), not the name.

- **Candidates derived from a v7.5 cluster are named `aln_virome75_<set>_c<label>_<yymmdd>`**, e.g.
  `aln_virome75_average_c8_261208`. All four tokens are needed: cluster numbers are not comparable
  between explorer versions, nor between the cluster sets of one explorer. `explorer_cluster_seeds.py`
  prints the name for each cluster it selects. This replaces the `<CODE>_<group>` scheme below for
  anything cluster-derived; the family codes remain useful only as shorthand in prose.
- **A bare `c<N>` in the v7 sections means cluster N of the v7 explorer's `average_t041` set
  (20261104).** It is not flaviLib's `c<N>` (flavi150 frozen cluster, 20261028) and not a v7.5
  cluster. The tree a build sits in says which.
- **CODE** is a four-letter family code, because the virome spans families rather than Mifsud
  sub-clades. A cluster takes a family's code when at least two thirds of its members are in that
  family; otherwise `MIXD`.

| code | family | code | family |
|---|---|---|---|
| FLAV | Flaviviridae | PICO | Picornaviridae |
| SECO | Secoviridae | BOTO | Botourmiaviridae |
| TOMB | Tombusviridae | SINH | Sinhaliviridae |
| SOLE | Solemoviridae | MIXD | no family ≥ 2/3 |

`TOMB` matches the Mifsud outgroup code already in flaviLib Part 9. Add codes as needed.

## Directory layout

```
~/Desktop/viromelib/work/infernal/           shared CM library + viromelib-dataset builds
  cm/                  every .cm, one copy each, + MANIFEST.tsv (shared with flaviLib)
  build/<name>/        viromelib-derived: class4, picorna, cl5 (existing), aln_/cand_ (new)
    seed/ iter_vN_explorer85/ rscape/ tblout/ NOTES.md
  v75_explorer_261208/      v7.5-derived work ($V75)
    seeds/   fetchlists, <candidate>_seed101.fa, cluster_inventory_<set>.tsv,
             superseded_261208_handpicked/
    logs/    one file per command, <yymmdd>_<step>.txt
    search/  cmsearch tblout written outside a build folder
  explorer_scan_261119/     v7-derived work ($SCAN_V7): pools/ trackA_scan/ seeds/ logs/
  fa/                  RNAvirus_CompleteAssem_No_CoV-2.fa + .ssi
  archive/
~/Desktop/viromelib/workflows/CM_CANDIDATES.md   this file
```

Three rules from flaviLib Part 9 hold: a `.cm` lives in the shared `cm/`; a build lives with the
dataset whose stalls produced it; seeds of provided models live in `cm/seeds/`.

The ordered reference itself is **not** under `work/infernal/fa/`: the copy in use is
`work/09_igv/NC_024701/pilot_library_20260319.uniqueIDs.ordered.fa` (md5 `44b72a91…`), one of four on
the laptop, selected by md5 by `virome_env.sh`. It sits in an IGV working folder, so it could be moved
or deleted by unrelated work; a copy under `work/infernal/fa/` would be the stable home.

---

# Part 10. Run log

## Run log

### `explorer`

| date | step | result |
|---|---|---|
| 2026-11-19 | extract `virome_explorer.html` (md5 f5210d82…), set `average_t041` 20261104 | 193 nodes; 135 in 19 clusters, 58 unassigned; cls 1a 19, 1b 32, 1c 3, 3 10, 4 6, dumbbell 1, None found 122 |
| 2026-11-19 | register | B (all None found): c8, c13, c14, c15, c18, c19; A-or-B: c3, c4, c5, c7, c9, c10, c11, c12, c16, c17; covered: c1, c2, c6 |
| 2026-11-19 | GATE 1 preview, ViennaRNA 2.8.0 sandbox | best no-CM: c8 −18.91 = −15.56 + −3.34, 21 bp; c5 and c10 0 bp |
| 2026-11-19 | stability across 7 sets | c14 1.00 in 5 of 6 other sets; c8 1.00 in clade98 only; c7, c12, c13 absent outside the average cuts; c11 at most 0.40 anywhere |


### `laptop setup and runs` — every command given for the laptop is entered here, dated, before it is run

| date | command | result |
|---|---|---|
| 2026-11-23 | `mkdir -p $INF/explorer_scan_261119/pools` | created |
| 2026-11-23 | `unzip -n ~/Downloads/priority_family_pools_261119.zip -d $INF/explorer_scan_261119/pools` | 27 files: 9 group + 4 family `_down80.fa`, 13 `.fetchlist`, `priority_family_sites.tsv` |
| 2026-11-23 | `echo $REF` | `flaviLib/data/reference/flavi_reference_genomes.fa`, left in the shell by flaviLib's environment. **Wrong reference for viromelib**; cleared with `unset REF`. This is why `virome_env.sh` now sets REF by md5 and `scan_priority_pools.sh` refuses any other file |
| 2026-11-23 | `find ~/Desktop/viromelib -name 'pilot_library_20260319*ordered*.fa'` | 4 copies: `work/09_igv/NC_024701/`, `work/09_igv/bundle_NC_024701/`, `figures/fig1/inputs/20261019_rerun_viromelib_ordered/`, `data/FromBOB_20261019_…/`. md5s not yet read; `virome_env.sh` reports the one it selects |
| 2026-11-23 | `unset REF; source ~/Desktop/viromelib/scripts/virome_env.sh` | REF = `work/09_igv/NC_024701/pilot_library_20260319.uniqueIDs.ordered.fa`, md5 **44b72a9135e9f964fb9cac20b1200acb** (= cluster copy). DOC MISSING: this file not yet at `workflows/CM_CANDIDATES.md` |
| 2026-11-23 | `bash $SCRIPTS/scan_priority_pools.sh 2>&1 \| tee $LOG/261123_trackA_scan_check.txt` | all 7 models present; `-Z 0.672040` Mb (ordered reference, one strand). The output line `ref md5 … (cluster copy: …)` shows the **earlier version of the script** ran (`e82768ab…`, no md5 guard), not `c8028888…`; reference correct, so the check result stands |
| 2026-11-23 | `cp ~/Downloads/scan_priority_pools.sh $SCRIPTS/`; CM_CANDIDATES.md to `$ROOT/workflows/`; `md5` of the three scripts | `virome_env.sh` 28e9c50e…, `scan_priority_pools.sh` c8028888…, `summarise_trackA_scan.py` 8629f3fd…: all match Part 8 |
| 2026-11-23 | `bash $SCRIPTS/scan_priority_pools.sh --apply 2>&1 \| tee $LOG/261123_trackA_scan.txt` | md5 guard passed; SSI index written beside the reference (`work/09_igv/NC_024701/…ordered.fa.ssi`); 79/79 windows fetched; results in Part 3, *Track A pre-check result* |
| 2026-11-23 | `grep` assignments in `flaviLib/scripts/flavi_env.sh`; `grep` source/mlocarna/cmbuild/INFERNAL/DOC in `cm_candidate.sh`; `md5` both | `flavi_env.sh` f86b43a35627469f6d4695e81f096fc1, `cm_candidate.sh` fde33df3f5efbe2da82818217123bc60. **No line in `flavi_env.sh` matches `VAR=` at line start for ROOT/INFERNAL/DOC/FA/REF/ITER/CMDIR**, so it sets them another way (not yet read). `cm_candidate.sh` line 19 sources `flavi_env.sh` unconditionally; builds go to `$INFERNAL/build/$CAND/$ITER`; align = `mlocarna --stockholm --consensus-structure=alifold --probabilistic --consistency-transformation`; `clog` writes to `$DOC`; the library search uses `--target "$FA"`, i.e. the flavi reference unless overridden |
| 2026-11-23 | attached `flaviLib/scripts/flavi_env.sh` and `cm_candidate.sh` | read; see Part 3, *Running flaviLib's cm_candidate.sh on viromelib*. Align = `mlocarna --stockholm --consensus-structure=alifold --probabilistic --consistency-transformation`, GATE 1 from the alifold covariance term per bp, then R-scape -s, then the manual MATER step |
| 2026-11-23 | `cp` virome_env.sh, make_trackB_seeds.py, CM_CANDIDATES.md; `unset REF; source $SCRIPTS/virome_env.sh` | DOC now present at `workflows/CM_CANDIDATES.md`; FA = REF (44b72a91…); ITER = iter_v1_seed101 |
| 2026-11-23 | `python3 -I $SCRIPTS/make_trackB_seeds.py --ref "$REF" --pools "$POOLS" --out "$SCAN/seeds" --exclude 'NC_076018.1\|4811-5224_3UTR\|site0' --exclude 'NC_027710.2\|2557-2838_intergenic\|site0' --exclude 'NC_034243.1\|2748-3057_intergenic\|site0' TOMB_luteo TOMB_umbraIGR_vs_cl3 SOLE_IGR_none SOLE_polero3UTR SECO_none SINH_all 2>&1 \| tee $LOG/261123_trackB_seeds.txt` | seeds in `$SCAN/seeds/`, log `$LOG/261123_trackB_seeds.txt`. T1 15 → 13 (9 acc, 69–101 nt): excluded NC_076018.1 site0; identical NC_027211.1 site1 = NC_075418.1 site1. T2 6 → 4 (85–101 nt): two class3 sites excluded. S2 5 → 5 (74–101 nt). S1 13 → 12 (34–101 nt): identical NC_015050.1 = NC_075416.1 (38 nt, genome end); **NC_075422.1 kept but probably the same sequence plus 1 nt** (its window ends 1 nt later); remove before S1 is aligned. E1 29 → 26 (23 acc, 50–101 nt): adjacent NC_027926.1 site1; identical NC_079040.1 = NC_079039.1 and NC_015415.1 site1 = NC_015414.1 site0; NC_078582.1/NC_078583.1, identical over the 80-nt tile window, differ at 101 nt and are both kept. L1 11 → 9 (8 acc, 34–101 nt): adjacent NC_035467.1 site1, NC_074993.1 site1 |
| 2026-11-23 | `bash $FLAVISCRIPTS/cm_candidate.sh align aln_TOMB_luteo_261123 …` | ran; see `### aln_TOMB_luteo_261123` |
| 2026-11-24 | `make_trackB_seeds.py --name TOMB_luteoA / TOMB_luteoB --only …` then `cm_candidate.sh align` on each | 5 seqs each; luteoB dropped NC_075418.1 off 326 (0.99 identical to NC_027211.1). Results in their own sections |
| 2026-12-08 | attached `virome75_explorer.html` | md5 137b5121…; parsed in the sandbox, not on the laptop. Basis changed; see `### explorer_virome75` and Parts 2–3 |
| 2026-12-08 | `mv` the 6 hand-picked fetchlists + `v75_group_members_261208.tsv` to `$SEEDS/superseded_261208_handpicked/` | done on the first attempt; the second attempt reported `zsh: no matches found` because they were already moved |
| 2026-12-08 | `cp ~/Downloads/virome_env.sh ~/Downloads/explorer_cluster_seeds.py $SCRIPTS/` | the `cp` failed (neither file was in `~/Downloads` at that moment), but **both were already in `$SCRIPTS`**, verified by `md5`: `explorer_cluster_seeds.py` 80482f88095c7fe538fda6a7c144b631, `virome_env.sh` d48e8e72b0e1b2c2a90032b3ea092aa9. Both match Part 8 |
| 2026-12-08 | `unzip -o ~/Downloads/v75_cluster_seeds_261208.zip -d $SEEDS/` | 30 files: 14 fetchlists (10 `average`, 4 `average_t049`), 14 `.removed`, 2 `cluster_inventory_*.tsv` |
| 2026-12-08 | `unset REF; source $SCRIPTS/virome_env.sh` | V75/SEEDS/LOG/OUT created; EXPLORER found; REF md5 44b72a91…; ITER iter_v1_seed101. **`SITES_CSV` not found anywhere under the project**: no `123_peaks_canonical_maxsf.v7.5*.csv` on the laptop. Nothing in the current step needs it — `explorer_cluster_seeds.py` reads only the explorer — but any check of a candidate's hits against the v7.5 site table does |
| 2026-12-08 | 4 × `clog` for the v7.5 switch, paths, cluster seeds, and the superseded luteovirus split | written; see `### explorer_virome75` and `### aln_TOMB_luteoB_261124`. One error introduced and corrected: the `cluster seeds` row first carried a **fabricated** md5 for `explorer_cluster_seeds.py` (`2ecd1b57…`); the file's md5 is `80482f88095c7fe538fda6a7c144b631` |
| pending | `esl-sfetch -Cf "$REF" "$SEEDS/average_c16.fetchlist" > "$SEEDS/aln_virome75_average_c16_261208_seed101.fa"` then `cm_candidate.sh align aln_virome75_average_c16_261208 …` | |

### `aln_TOMB_luteo_261123`

| date | step | result |
|---|---|---|
| 2026-11-23 | mlocarna --probabilistic --consistency-transformation, 13 seqs from /Users/jeaninegezelle/Desktop/viromelib/work/infernal/explorer_scan_261119/seeds/TOMB_luteo_seed101.fa | alifold .(.(((((........))))).)...................................................................................................................................... ( -7.74 =  -4.54 +  -3.20); 6 bp; R-scape -s: <significant pairs>, power <range> |
| 2026-11-24 | MATER + CaCoFold | SS_cons: hairpin 3-22 (6 bp), domain 40-85 (11 bp), domain 86-139 (19 bp). R-scape -s: 36 bp, 4 covarying, all in hairpin 1 (5-20 E 3.5e-08, 6-19 8.5e-07, 4-21 0.013, 8-17 0.041); expected 8.4 +/- 2.4; domains 40-85 and 86-139 0 covarying |

### `aln_TOMB_luteoA_261124`

| date | step | result |
|---|---|---|
| 2026-11-24 | mlocarna --probabilistic --consistency-transformation, 5 seqs from /Users/jeaninegezelle/Desktop/viromelib/work/infernal/explorer_scan_261119/seeds/TOMB_luteoA_seed101.fa | alifold .((((((......)))))).......((.((...((((..........................((((.......))))))))...)).))....................................... (-15.09 =  -4.88 + -10.21); 18 bp; R-scape -s: <significant pairs>, power <range> |
| 2026-11-24 | R-scape -s (cm_candidate align) | 4 of 18 bp covary: 5-16 E 8.6e-05, 4-17 1.1e-03, 7-14 0.012 (hairpin 1); 30-88 0.032 (nseff 0.69, power 0.04). Power 0.00-0.10 |

### `aln_TOMB_luteoB_261124`

| date | step | result |
|---|---|---|
| 2026-11-24 | mlocarna --probabilistic --consistency-transformation, 5 seqs from /Users/jeaninegezelle/Desktop/viromelib/work/infernal/explorer_scan_261119/seeds/TOMB_luteoB_seed101.fa | alifold ((((((((..........)))))).)).......................................((((.(((((....((((.......))))....))).))))))............................. (-17.44 =  -7.50 +  -9.94); 21 bp; R-scape -s: <significant pairs>, power <range> |
| 2026-11-24 | R-scape -s (cm_candidate align) | 4 of 21 bp covary, all in the downstream helix: 74-102 E 4.4e-03, 75-101 7.3e-03 (nseff 0.00), 69-107 0.025, 68-108 0.030. None in hairpin 1. Power 0.10 |
| 2026-12-08 | superseded by the v7.5 clustering | the v7 luteovirus split is not reproduced: Cherry off 192 + Peach off 401 (luteoA) now cluster with 2 Polerovirus in average c10; Apple luteovirus 1 off 90 (luteoB) clusters with the 2 class4 sites in average c16. The luteoA/luteoB GATE 1 and R-scape numbers stand as measurements of those sequence sets, but neither is a v7.5 cluster |

### `explorer_virome75`

| date | step | result |
|---|---|---|
| 2026-12-08 | explorer switched to v7.5 | virome75_explorer.html (md5 137b5121...), 188 nodes from work/06_filter_v7.5/seq_split_u5, annotated with the 2026-11-21 models: class1b_v2 replaces class 1b, class 1d = cand_c106-137_pooled_261118 (annotates NC_034017 off 176 and NC_034204 off 169), class 2 hits none. Replaces virome_explorer.html (v7, 193 nodes, md5 f5210d82...); per its own notes CLUSTER NUMBERING IS NOT COMPARABLE between the two. Default set: average, 21 clusters, 135 clustered, 53 unassigned. v7 vs v7.5 nodes: 176 shared, 17 only v7, 12 only v7.5 |
| 2026-12-08 | paths | v7.5 work in work/infernal/v75_explorer_261208 (V75), seeds/ logs/ search/. virome_env.sh md5 d48e8e72...: SCAN kept only for cm_candidate.sh;  v7 directories remain as SCAN_V7/POOLS_V7/OUT_V7/EXPLORER_V7. SITES_CSV now located by name (123_peaks_canonical_maxsf.v7.5*.csv); the guessed path work/10_postproc/ was wrong |
| 2026-12-08 | cluster seeds, reproducible | explorer_cluster_seeds.py (md5 80482f88095c7fe538fda6a7c144b631; the 2ecd1b57... first written in this row was fabricated, corrected 2026-12-08) --mode average --priority: 10 of 21 clusters selected (>=2 members in Tombus/Solemo/Seco/Sinhali, >=3 seqs after 0.95 dedup) -> seeds/average_c{1,7,8,9,10,13,16,18,20,21}.fetchlist, plus average_t049 c{3,10,12,14}; every cluster and every skip reason in seeds/cluster_inventory_average.tsv. Supersedes 6 hand-picked fetchlists made by an unsaved script, which OMITTED c18 (4 nodes, all None found, alifold -27.43, 20 bp); moved to seeds/superseded_261208_handpicked/ |

### `aln_virome75_average_c16_261208`

| date | step | result |
|---|---|---|
| 2026-12-08 | mlocarna --probabilistic --consistency-transformation, 5 seqs from /Users/jeaninegezelle/Desktop/viromelib/work/infernal/v75_explorer_261208/seeds/aln_virome75_average_c16_261208_seed101.fa | alifold .....((((((.........))))))................(((((.......).))))...........(((..((((((((((.....)))))..)))))........)))........... (-28.93 = -12.92 + -16.01); 24 bp; R-scape -s: <significant pairs>, power <range> |
| 2026-12-08 | R-scape -s (cm_candidate align) | 10 of 23 bp covary, PPV 100, Sen 43.5; in all three helices. Hairpin 1 (cols 6-26): 8-24 E 0.014 nseff 2.07, 9-23 0.017 nseff 4.00, 11-21 0.021 nseff 1.93. Element 2 (42-60): 45-58 0.019 and 44-59 0.035, both nseff 5.00 (100 pct). Element 3 (72-115): 85-93 0.0012 nseff 5.00, 77-103 0.0091 nseff 3.03. Power 0.00-0.19. The 5.00-nseff pairs mean the 3 uncalled members form them too, not only the 2 class4 members |
| 2026-12-08 | MATER manual edit + CaCoFold | 33 bp in 2 structures (SS_cons 27, SS_cons_tr_1 6). R-scape -s: expected to covary 2.7 +/- 1.5, OBSERVED 11, PPV 100, Sen 33.3. H1 2-11/21-28: 3 of 8 (8-24 E 4.5e-04, 9-23 0.0076, 11-21 0.014). H2 42-46/57-61: 3 of 5 (45-58 3.5e-04, 44-59 0.013, 46-57 0.022 -- 46-57 new since the unrefined alignment). H3 inner 74-86/94-107: 3 of 12 (86-94 0.0012, 78-104 0.014, 82-100 0.034). H3 outer 72-73/114-115: 1 of 2 (72-115 0.026, new). TRIPLET 52-57/59-64: 1 of 6, but 53-63 E 1.9e-04 nseff 5.00 is the best-scoring pair in the alignment. Note R-scape prints alen 116 = the 115 non-dash SS_cons columns, and its positions ARE the 126-column alignment positions. Low canonical fraction, as drawn: 52-64 47.9, 56-60 47.9, 55-61 52.2, 57-59 57.5 (triplet edges), 75-106 and 77-105 40.7 (H3) |
| 2026-12-08 | r0 cmsearch vs library, --toponly --incE 1e-10 | aln_virome75_average_c16_261208.cm: nseq=5 eff_nseq=5.00 clen=104 bps=25 bifs=2 relent_cm=0.564.        1 ! hits /        1 accessions; 1 pass coverage >= 0.85; **0 novel** vs seed (5 seqs). SATURATED on library -- a cmalign round would only re-fit seed (5 seqs). Detail: /Users/jeaninegezelle/Desktop/viromelib/work/infernal/build/aln_virome75_average_c16_261208/iter_v1_seed101/search_library/r0/hits.novel.tsv |
| 2026-12-08 | class4_v9 on the 5 seed windows | cmsearch --toponly -T 0 -Z 0.672040, log 261208_c16_vs_class4v9.txt. ONLY the 2 motif-carrying members hit: NC_040643.1 off 102 cm 1-42 seq 2-43 53.3 bits E 3.3e-15; NC_024808.1 off 84 cm 1-42 seq 2-45 37.4 bits E 7e-10. The 3 uncalled members (NC_040680.1, NC_028868.1, NC_055177.1) give NO hit even at 0 bits, although H1 and H2 pairs are 100 pct canonical with nseff 4.07-5.00 in all 5 sequences -- so class4_v9 is under-sensitive without AAACUAC, consistent with the motif note in 260720-260824_cm_class4_development.md. Span: both hits end at residues 43/45 = alignment columns 63/65, so class4 covers H1 + spacer + H2 + the triplet edge and NOT H3 (cols 72-115, 14 bp, 4 covarying). Relation is containment: this candidate is the longer element, class4 a motif-restricted model of its 5-prime half |
| 2026-12-08 | r0 cmsearch vs library, --toponly --incE 1e-10 | aln_virome75_average_c16_261208.cm: nseq=5 eff_nseq=5.00 clen=104 bps=25 bifs=2 relent_cm=0.564.        1 ! hits /        1 accessions; 1 pass coverage >= 0.85; **0 novel** vs seed (5 seqs). SATURATED on library -- a cmalign round would only re-fit seed (5 seqs). Detail: /Users/jeaninegezelle/Desktop/viromelib/work/infernal/build/aln_virome75_average_c16_261208/iter_v1_seed101/search_library/r0/hits.novel.tsv |
| 2026-12-08 | GATE 2 + build note | cmbuild reported NO #=GC RF in the MATER/CaCoFold file (it carries SS_cons and SS_cons_tr_1 only), so plain cmbuild re-inferred match columns: clen 104 from a 126-column alignment, and MODEL COORDINATES DO NOT EQUAL ALIGNMENT COLUMNS -- the H1/H2/H3 column numbers logged above are alignment columns only. cmstat: nseq 5, eff_nseq 5.00 (no downweighting at all, against the 24->1.55 rejection case), clen 104, bps 25, bifs 2, relent_cm 0.564. Library search r0 --toponly --incE 1e-10: 1 included hit / 1 accession, 0 novel, reported SATURATED -- but that is 1 of its own 5 seeds, so most self-scores are above E 1e-10. Diagnostic at -T 0 pending before the RNAvirus DB run |

---

# Part 11. Open items

### Current — 2026-12-08

1. **`123_peaks_canonical_maxsf.v7.5.cm261121.csv` is not on the laptop.** It is the table the v7.5
   explorer was annotated from, and the equivalent of the `known6cm` sites table for checking a
   candidate's hits by stall position. Copy it from the cluster, or set `SITES_CSV_VIROME=`.
2. **The ordered reference lives in an IGV working folder** (Part 9). Decide whether to copy it to
   `work/infernal/fa/` and repoint `virome_env.sh`.
3. **The 10 priority-family nodes unassigned in `average`** (Part 3): check whether any are clustered
   in `hdbscan`, `clade98` or `t054`, since a node in no cluster cannot be cluster-informed.
4. **No MANIFEST.tsv in `cm/`** — eleven `.cm` files there are in no recorded set (see *Deferred
   items*), and `cl4_v9.cm` duplicates `class4_cl4_v9_20260824.cm`.
5. **`cm_round_stats.py stk2fa` has not been read.** `cm_iterate.sh` uses the seed only as sequence
   (line 70 → `seed_ungapped.fa`; novelty at line 90 is a 15-mer comparison), so MATER's renamed
   sequences should not matter at `build`. That rests on `stk2fa` not parsing names.

### Earlier, resolved or still open

6. Done: 190 of 193 v7 nodes kept, 3 dropped (Part 3). class1c is absent from the `known6cm` table and should be added before any class count is quoted from it.
7. Resolved: `7e134fdb…` is `class1c.cm` (Part 2).
8. Resolved: `flavi_env.sh` assigns every path as `: "${VAR:=default}"`, so caller-set `INFERNAL` and `DOC` are honoured (Part 3, *Running flaviLib's cm_candidate.sh on viromelib*).
9. Resolved: ordered reference, feature-named records (Part 2).
10. `build/picorna/` and `build/cl5/` hold seeds only. **Every one of their files names at least one c14/c15/sub-0.5 megrivirus accession** (grep 2026-11-19), so c14 + c15 is the existing cl5 / picorna element, not a new candidate. The cluster copy `cl5.cm` = `picorna.cm` (identical md5, viromelib log step 1e) is exploratory and not in the annotation set. Next: compare the seed coordinates with the c14/c15 stalls to decide whether c14 + c15 extends `cl5_manual_jgg.stk` (Track A) or replaces it.
11. Whether the v7 c14 42-nt windows are cut at the next stall (Part 3).
