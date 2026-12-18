# Repository audit — 2026-12-14

Multi-agent audit of the whole `bulk-rna-seq` repository (8 projects: `raw_reads_processing`,
`bulk_rna_seq_tximport`, `analysis_from_geo_data/{GSE178812, GSE236404, GSE267844, GSE325554, GSE216146}`,
`meta_analysis`; `analysis_from_geo_systemic/` is empty and was not audited). Priority set by the user:
**scientific validity**, plus a list of valuable analyses that were not done.

The audit was **read-only**: no pipeline file, table, figure or report was changed. This folder holds the
consolidated report (this file), each agent's full findings (`agents/`), the ad-hoc check scripts they ran
(`agents/<agent>/checks/`, run from the repository root; not part of any pipeline) and the orchestrator's
independent re-runs of the critical checks (`verification/`).

## Contents

1. [Method](#1-method)
2. [Executive summary](#2-executive-summary)
3. [Independent verification of critical findings](#3-independent-verification-of-critical-findings)
4. [Consolidated findings](#4-consolidated-findings)
5. [Conflicts and severity changes](#5-conflicts-and-severity-changes)
6. [User decisions (2026-12-14)](#6-user-decisions-2026-12-14)
7. [Missing analyses worth doing](#7-missing-analyses-worth-doing)
8. [Figure panels](#8-figure-panels)
9. [Remediation plan](#9-remediation-plan)
10. [Checks that found no problem](#10-checks-that-found-no-problem)
11. [Agent files](#11-agent-files)

## 1. Method

| Agent | Role | Finding prefix |
|---|---|---|
| code-reviewer | Code & pipeline (8 Snakefiles, `scripts/de`, `scripts/raw`, `scripts/meta`, `html_report.py`) | COD |
| data-auditor | Data & metadata (inputs, sample sheets, identifiers, library QC, sex, confounders) | DAT |
| statistics-reviewer-de | Scientific/statistical review of the six DE projects | SCI-0xx |
| statistics-reviewer-raw-meta | Scientific/statistical review of raw processing, meta-analysis and cross-dataset questions | SCI-1xx |
| figure-reviewer-de | Figures of the six DE projects + panel proposal | VIS-0xx |
| figure-reviewer-raw-meta | Raw QC and meta figures, figure presentation in the HTML reports + panel proposal | VIS-1xx |
| reproducibility-checker | Reproducibility (dry-runs, environments), report numbers vs tables, repository conventions | REP |
| Orchestrator | Plan, hand-offs, independent re-runs of critical findings, de-duplication, this report | AUD |

Order: phase 1 (code-reviewer, data-auditor, figure-reviewer-de, figure-reviewer-raw-meta, reproducibility-checker in parallel) → phase 2 (statistics-reviewer-de, statistics-reviewer-raw-meta, reading code-reviewer's description of what the
code actually does and data-auditor's data profile) → orchestrator verification and consolidation.

**Severity scale**

| Level | Meaning |
|---|---|
| Critical | Invalidates a result or conclusion that is currently published |
| High | Materially distorts results, misleads the reader of a report, or blocks reproduction |
| Medium | Affects robustness or interpretation without reversing conclusions |
| Low | Maintainability, documentation, good practice |
| Cosmetic | Form only |

Each consolidated finding below (AUD-nn) lists the agent findings it merges; evidence is in the agent files.

## 2. Executive summary

1. **The main DE results of three datasets are driven, entirely or largely, by tissue or sample-quality
   differences that line up with the groups, not (demonstrably) by the drug.**
   - GSE295281 (AC-T): the DE signal is a tissue-composition axis of the punch (thalamic vs hippocampal
     markers). Even among saline animals the down DEGs co-vary with it, so they measure punch content. With the
     score as a covariate, 2,350 genes at padj < 0.05 become 21. Whether the group shift along that axis comes
     from dissection or from treatment-related tissue loss cannot be decided from these data (AUD-01).
   - GSE236404 (DOX, rat): the headline "ribosome and OXPHOS down" follows the mitochondrial read share. Its
     direction flips when that share is a covariate (AUD-03).
   - GSE178812 (DOX): the down DEGs and the ECM enrichment look like meningeal tissue present more in vehicle
     samples (AUD-14).
   - GSE216146 (cisplatin): the angiogenesis signal matches a 1.6× higher endothelial share in treated samples (AUD-15).
   - No project checks regional/cellular content before DE (AUD-16).
2. **Preranked GSEA is at null level in four of six projects.** Random relabelling of samples gives as many
   "significant" KEGG sets as the real labels in GSE178812, GSE236404, GSE267844 and GSE325554. A
   correlation-aware test (camera) finds no set in any project (AUD-02). The hundreds of GO/KEGG terms reported
   for the four no-signal datasets are not evidence of a treatment effect.
3. **The meta-analysis list is mostly not replication.** About 19 of the 29 meta DEGs are expected under a
   null that breaks gene matching between studies. 28 of 29 include GSE295281 (the confounded dataset) and 24 are
   dominated by one study. With Knapp-Hartung, no gene survives BH (AUD-04, AUD-12). Gene-level effects are
   essentially uncorrelated across studies. At pathway level the six datasets split into two anti-correlated
   blocks (bulk vs pseudobulk), so the reports should not present them as one "chemobrain" signature (AUD-13).
4. **Bugs that change published numbers or figures, all with simple fixes:**
   - Stale Reactome/WikiPathways figures from a discarded run are shown in the GSE236404 report (AUD-05).
   - Every STRING edge count in all six reports and the docs is doubled (AUD-06).
   - The "p-value histogram" shows adjusted p-values (AUD-08).
   - MA plots colour genes by p only (AUD-09).
   - cnet colour scales are reversed: blue means up (AUD-10).
   - Ridge plots are described as fold changes but show the ranking statistic (AUD-11).
5. **Reproducibility is good but not complete.**
   - Numbers in the reports match the tables, apart from the stale figures.
   - Changing `config.yaml` reruns only the report, which then mixes new cut-offs with old tables (AUD-07).
   - The `seed` key does not control GSEA (AUD-20).
   - The plain dry-run of `raw_reads_processing` would redo all 73 jobs (AUD-17).
   - Raw downloads are not workflow steps and have no checksums (AUD-22).
6. **The most valuable missing analyses** (section 7):
   - region/contamination marker QC, correlation-aware gene-set tests and covariate sensitivity runs (cheap, and they gate everything else);
   - a cross-dataset concordance analysis before any pooling;
   - per-cell-type pseudobulk in GSE216146;
   - pre-specified senescence/neuroinflammation signatures;
   - a **rescue analysis of the treatment arms that were dropped** (ABT-263, MitoQ, edaravone, GENUS, senolytics): the data are already downloaded.

Counts after de-duplication: **4 Critical, 13 High, 28 Medium**, plus Low and Cosmetic items grouped in
section 4.4.

## 3. Independent verification of critical findings

The orchestrator re-ran the agents' check scripts in a separate folder (outputs in `verification/`).

| Finding | Re-run | Result |
|---|---|---|
| AUD-01 (thalamic confound, GSE295281) | `statistics-reviewer-de/checks/wg.R`, `thal.R` | Reproduced exactly. Score > 0 in all 6 saline, < 0 in all 5 AC-T. Down DEGs: median within-group r = 0.48 (48% with r > 0.5) vs 0.00 (10%) for all genes. Up DEGs: 33% with r < −0.5. `~ score + group`: padj < 0.05 2,350 → 21; 4 of 662 non-marker DEGs kept. |
| AUD-01, follow-up (user: GEO says hippocampus; treated brains lose tissue) | `verification/within.R` | GEO extract protocol: "Hippocampal samples were collected from coronal slices using a 0.2mm tissue punch". Within saline only (n = 6): down DEGs median r = 0.62 with the thalamic score (61% > 0.5), up DEGs −0.43, expression-matched genes −0.03; down DEGs vs hippocampal score −0.54. Within AC-T (n = 5): 0.39 / −0.15 / 0.00. The axis exists without drug, so it is composition; its group shift may still be treatment-caused. (In `within.txt` the group means are printed in the order ACT, Saline.) |
| AUD-02 (GSEA null level) | `statistics-reviewer-de/checks/rob.R g178` | Reproduced for GSE178812: 21 significant KEGG sets observed vs relabelling median 18 (max 93, 39% of relabellings ≥ observed); camera/fry: 0 sets. |
| AUD-03 (mito share, GSE236404) | `statistics-reviewer-de/checks/mito.R` | Reproduced: ribosome NES −2.87 → +2.69, OXPHOS −2.10 → +2.31 with mt share as covariate. **Nuance added by the orchestrator:** with PC1 as covariate the direction stays negative (−2.13 / −1.58). The correct conclusion is "the direction is not robust to the choice of nuisance covariate", not "it reverses". |
| AUD-04 (meta null) | `statistics-reviewer-raw-meta/checks/null.py` | Reproduced: SE-stratified permutation 19.0 meta DEGs on average vs 29 observed (P(null ≥ obs) = 0.02: some real excess, but ~65% of the list expected by chance); HKSJ: 0 genes; 24 of 29 with one study ≥ 50% weight; without GSE295281 only 9 meta DEGs. |
| AUD-05 (stale figures) | timestamps, log, table | Confirmed: `reactome.png`/`wikipathways.png` 2026-11-19 02:33, STRING table 05:38 with no RCTM/WikiPathways rows, log "skipping plot". |
| AUD-10 (cnet colours) | figure | Confirmed on `GSE178812/plots/cnet_kegg.png`: positive fold change is blue, negative red. |
| AUD-09 (MA mask) | code | Confirmed: `02_differential_expression_and_qc.R:239-240` colours by `sig_col < sig_cut` only. |

## 4. Consolidated findings

### 4.1 Critical

| ID | Projects | Finding | Recommendation | Sources |
|---|---|---|---|---|
| AUD-01 | bulk_rna_seq_tximport, meta_analysis | **Interpretation confound of undetermined cause** (reclassified 2026-12-14, see section 6). The DE signal is dominated by a tissue-composition axis of the hippocampal punch: thalamic/diencephalic markers (Tcf7l2, Shox2, Gbx2, Prkcd, Lef1, Zic1, Irx3/5, Isl1) are higher in every saline sample. Within the saline group alone (no drug), the down DEGs co-vary with the thalamic score (median r = 0.62 vs −0.03 for expression-matched genes) and against the hippocampal score (r = −0.54), so the DEG list mostly measures what tissue the punch contains, not expression change inside hippocampal cells. Why AC-T samples sit lower on that axis is not determined by these data: dissection variability, or a treatment effect such as the brain-tissue loss the user observes in treated animals. The original paper's "neurodevelopment" genes are the same markers. | Region-marker QC; report the score-adjusted model (expression change within tissue) next to the main one; discuss both causes; mention the punch dissection and the analysed n (SCI-014). | SCI-001, SCI-012, SCI-014 |
| AUD-02 | all 6 DE (shared `03_enrichment.R`, `report.py`) | Preranked GSEA (gene permutation) treats genes as independent. In GSE178812, GSE236404, GSE267844 and GSE325554 the number of significant sets equals what random sample labels give; camera finds 0 sets in all six. GSE295281 and GSE216146 exceed the null, but see AUD-01/AUD-15. | Add a correlation-aware set test (camera/fry; sample-label permutation where n allows) and present preranked GSEA as descriptive; withdraw pathway claims for the four null datasets. | SCI-002 |
| AUD-03 | GSE236404, meta_analysis | PC1 = mitochondrial transcript share (VEH 11.9% vs DOX 8.5%). The headline "ribosome and OXPHOS down in DOX" depends on the nuisance covariate: it flips with mt share, stays with PC1, and both sets are at null level by AUD-02. No gene passes FDR in any model. | Withdraw the direction claim; show PCA coloured by mt share; record mt share as a QC variable. | SCI-003, DAT-003 |
| AUD-04 | meta_analysis | The 29 meta DEGs are mostly not cross-study agreement: 22 have k = 2, 28 include GSE295281, 24 are dominated by one study, 21 fail leave-one-out, and ~19 are expected under a gene-matching null. Several are AUD-01 thalamic markers (Shox2, Prkg2, Gabrq). The report's "small but consistent changes that no single study detected" is unsupported. | Present concordance first; require k ≥ 3 and a replication condition; add the permutation FDR and the maximum study weight; rerun without GSE295281 and with marker-adjusted estimates. | SCI-101, SCI-012 |

### 4.2 High

| ID | Projects | Finding | Recommendation | Sources |
|---|---|---|---|---|
| AUD-05 | GSE236404 (all 6 exposed) | The published report shows Reactome/WikiPathways plots left over from an earlier run (probably the rejected arrayWeights fit). The current run has no such terms. Cause: optional plots of step 03 are not rule outputs, are never deleted, and `report.py` embeds any file present. | Delete both PNGs; make `03_enrichment.R` remove its optional plots at start (or declare them as outputs); make enrichment figures inputs of `report`. | COD-001, REP-001, REP-004, VIS-013 |
| AUD-06 | all 6 DE | Every STRING edge is written twice (`edges_PPI.csv`), so every report, README and CLAUDE.md edge count is doubled (e.g. 470 → 235 real, 986 → 493). | Deduplicate unordered pairs; rerun enrichment + report; fix docs. | COD-002, DAT-002, VIS-005 |
| AUD-07 | all 6 DE | Changing analysis keys in `config.yaml` (padj, lfc, exclude_samples, string_score) reruns only `report`, which then applies new cut-offs to old tables. `00_common.R` edits are probably invisible too. | Pass config sections as rule `params` (or `config.yaml` as input) and `00_common.R` as input. | COD-003 |
| AUD-08 | all 6 DE | `fdr_histogram.png` plots **adjusted** p-values but is described as a p-value histogram that "should be flat". | Plot raw p-values. | COD-004, VIS-004 |
| AUD-09 | all 6 DE | MA plot colours Up/Down by the p cut-off only, ignoring \|log2FC\| > lfc (e.g. GSE295281: 1,328/1,022 coloured vs 262/408 real DEGs). | Use the DEG mask; draw ±lfc lines. | VIS-001 |
| AUD-10 | all 6 DE | cnet plots: blue = up, red = down, the reverse of every other figure. | Explicit blue-grey-red gradient labelled "log2FC, treated vs control". | VIS-002 |
| AUD-11 | all 6 DE | Ridge plots are described as fold-change distributions but show the GSEA ranking statistic (Wald / moderated t). | Fix axis label and captions. | VIS-003 |
| AUD-12 | meta_analysis | Per-gene REML with a z test at k = 2–5: τ² is not estimable (0 in 83% of meta DEGs), the z test is anti-conservative under heterogeneity (6–11% type I at nominal 5%), and with Knapp-Hartung **no gene** survives BH. | State it; treat the z list as a ranking, or borrow τ² across genes (empirical-Bayes prior). | SCI-102 |
| AUD-13 | meta_analysis, framing of all reports | Datasets do not share a transcriptomic signature. GO BP NES correlations form two anti-correlated blocks: four bulk datasets vs the two pseudobulk ones (Visium, scRNA). Platform is confounded with drug/sex/time. Designs differ in drug, species, sex, age, region, time and platform. | Concordance section and design table **before** pooled results; describe the pooled estimate as an average over heterogeneous exposures. | SCI-103 |
| AUD-14 | GSE178812, meta_analysis | Down DEGs (Fmod, Col1a1/2, Ogn, Slc6a13, Slc22a6, Aldh1a2) and the ECM/coagulation enrichment look like more meninges in vehicle samples (marker score separates groups). The two top DEGs (Rn45s, Mir6236) are rRNA-derived and 2.5× higher in all vehicle libraries. | Caveat; marker QC; do not interpret ECM terms as hippocampal biology; flag rRNA features. | SCI-004, DAT-006 |
| AUD-15 | GSE216146 | Top result (angiogenesis, vessel development up) matches the endothelial share (11.6% CIS vs 7.2% PBS); pan-endothelial markers move by the same log2FC. Vwf (2.27) exceeds it. | Caveat next to the results; per-cell-type pseudobulk or composition covariate. | DAT-004 |
| AUD-16 | all 6 DE | No step checks regional/cellular content before DE, and no report has a limitations section. The only marker plot (GSE295281) cannot detect these problems. | Rule `marker_qc` with `qc.marker_sets` in config, group test, warning in the report. | SCI-005 |
| AUD-17 | raw_reads_processing (→ tximport, meta) | The documented plain dry-run schedules 73 jobs (downloads, index, Salmon) because env files changed after the run; only `--rerun-triggers mtime` is safe. | Record the env state or document the required flag. | REP-002, REP-003 |

### 4.3 Medium

| ID | Projects | Finding | Sources |
|---|---|---|---|
| AUD-18 | GSE178812, meta | 27 Excel-date-corrupted symbols (Sept*, March*, Marc*); 22 tested genes published as numbers ("44442" = Sept3, baseMean 21,668) and missing from GSEA/STRING/meta; March1/Marc1 collision kept the low-count row. No DEG affected. | DAT-001, COD-006 |
| AUD-19 | GSE178812, GSE216146 | Outdated symbols not alias-mapped before GO/KEGG (884 / 430 recoverable; 21 of 35 unmapped GSE216146 DEGs, Ctgf in GSE178812); `gene_map.R` already has the logic. | COD-007, DAT-005 |
| AUD-20 | all 6 DE | `seed = TRUE` in DOSE seeds with a constant (10403), not with `config.seed`; results reproducible but the documented control is false. | COD-005 |
| AUD-21 | meta | `collect_degs.R` crashes when a dataset has zero DEGs (`ifelse` on empty input). | COD-008 |
| AUD-22 | GSE325554, GSE216146 (+ GEO projects) | Raw downloads are not workflow steps (`raw_url` unread), `prepare` declares no raw inputs, no checksums or download dates. | COD-009, REP-006 |
| AUD-23 | all 6 DE | DEG = test of LFC = 0 plus a post-hoc cut on unshrunk MLE log2FC; `lfcThreshold = 0.5` would give 38 genes instead of 670 in GSE295281; apeglm values computed but unused. *Decision to reconsider.* | SCI-007 |
| AUD-24 | GSE236404, GSE267844, meta | Exploratory p < 0.01 lists are flagged in the DE text but then feed STRING ORA (FDR 1e-12 on a list of mostly false positives), heatmaps and meta overlap as "DEGs". In GSE267844 fewer genes pass p < 0.01 than chance. *Decision to reconsider (2026-11-19).* | SCI-008, VIS-011, VIS-103 |
| AUD-25 | GSE236404, GSE267844 | limma-trend on log2(FPKM + 1) / deposited normalized values is a last resort (no library-size information, +1 compression, no between-sample normalization); raw reads are public and the Salmon workflow exists. | SCI-009, DAT-013 |
| AUD-26 | GSE216146 | Wrong citation: PMID 38446899 is Kim et al. 2024 (Sci Transl Med), not "Park et al." (README, Snakefile params, report). | SCI-010 |
| AUD-27 | all 6 DE | No report compares its results with the original study (only GSE267844 states its non-replication). | SCI-011 |
| AUD-28 | GSE325554, meta | n = 2 + 2, weak Ctrl1, habenula/meninges/choroid/blood markers all higher in PTX: no interpretable signal, yet README lists pathway results and the dataset enters the meta-analysis unflagged. | SCI-006 |
| AUD-29 | meta | Pairwise overlap tests ignore direction and multiplicity and mix FDR/p-value DEG sets (GSE295281–GSE178812 "p = 0.039" with 3 of 5 shared genes discordant). | SCI-104 |
| AUD-30 | meta | Effects are not one estimand (DESeq2 MLE vs limma on log(x+1)); limma SEs used with a normal z (GSE267844: 139 vs 5 genes at p < 0.001). Effect on the list is moderate (29 → 27). | SCI-105 |
| AUD-31 | raw, tximport, meta | SRR33247678 (no Xist, no Y genes, single-X escapee dosage) is probably an XO female; exclusion changes 15% of the DEG list; neither version is reported. | SCI-106, DAT profile |
| AUD-32 | meta | No written inclusion criteria; GSE216146 left out while GSE325554 is in; adding GSE216146 changes 29 → 21 meta DEGs. *Decision to reconsider.* | SCI-107 |
| AUD-33 | all 6 DE | Ridge/cnet/emaplot pick top terms regardless of direction (all-activated panels hide suppressed OXPHOS); network plots unreadable with silently dropped labels; STRING image green = down without legend. | VIS-006, VIS-007, VIS-010 |
| AUD-34 | all 6 DE | Heatmaps lack a z-score label; under the p-value fallback the groups separate by construction without a warning. | VIS-011 |
| AUD-35 | all 6 DE | Figure legibility: volcano titles cut, GSE236404 density legend overflows, `enrichment_combined` strip clipped and pools up/down without saying so. | VIS-008, VIS-009, VIS-012 |
| AUD-36 | all 6 DE | Pathview default `node.sum = "sum"` colours gene-family nodes by the sum of log2FC; "Coronavirus disease"/"Type II diabetes" maps shown among the top 3. | VIS-014, SCI-013 |
| AUD-37 | GSE216146 | PCA and sample-distance plots ignore batch although it is in the model. | VIS-015 |
| AUD-38 | raw | "Adapter content" of Read 2 is PolyG (max over all FastQC columns); same reads explain the 100% GC spike. Not material for Salmon, but mislabelled. | VIS-101, SCI-108 |
| AUD-39 | meta | Volcano labels 190 padj < 0.05 genes "not significant"; DEG-count and shared-DEG figures do not mark exploratory sets; blank heatmap cells mix "not DEG" and "not tested". | VIS-102, VIS-103, VIS-104 |
| AUD-40 | GSE236404, GSE267844 | Sample-weights chart (all 1.0, weights off) captioned as used in the fit. | VIS-108, VIS-025, REP-013 |
| AUD-41 | all 6 DE | No DE/enrichment caption names the contrast or the group sizes. | VIS-109 |
| AUD-42 | all 8 | 12 env files without pin lock (`report.yaml` everywhere, `qc`, `salmon`, `sratools`, `tximport`). | REP-005 |
| AUD-43 | all 6 DE, meta | KEGG/org.db snapshot dates only in logs; STRING results fetched live; a rerun is not byte-identical. | REP-007, COD-016 |
| AUD-44 | GSE178812 | Choroid-plexus content varies 100× between samples (not group-aligned: adds variance, not bias). Lowered from Medium by statistics-reviewer-de. | DAT-007 (→ Low in effect, kept here for the caveat) |
| AUD-45 | all 6 DE | Seven-plus redundant figures per report and no summary figure (see section 8). | VIS-113, VIS-017 |

### 4.4 Low and Cosmetic (grouped)

| Area | Items | Sources |
|---|---|---|
| Hard-coded values / prose | STRING version, score, fitType, GSEA cutoff hard-coded in `report.py`; typed numbers in report prose (currently true); raw-read scripts hard-code Saline/AC-T | COD-010, COD-011, COD-018, REP-012 |
| Outputs | `GSEA_*_full.csv` contain only significant sets (blocks cross-study pathway comparison) | COD-012 |
| Config | `visium.region`, `input.raw_url` unread; `de.method` does not choose the script | COD-013 |
| Meta details | low-confidence 1:1 orthologs not filtered (`is_high_confidence`); 10 genes split in two meta rows (Compara IDs); STRING network p-value uses a genome background | COD-014, DAT-008, COD-015 |
| Edge cases | empty shared-DEG matrix, 7th dataset colour, zero-variance Visium marker, empty STRING response | COD-017 |
| Data docs | GSE267844 is mRatBN7.2 not rn6; GSE325554 mice are male (GEO); sex per dataset missing in meta; GSE216146 D20 "one mouse" vs GEO "two pooled"; 134 not 49 "-1" duplicates; 20 duplicated rows summed in GSE236404 | DAT-009–DAT-012 |
| Methods docs | no-trimming / no-decoy rationale and the comparison with the authors' matrix (368 vs 670 DEGs, 305 shared) not reported; planned meta steps 3–5 should be reordered | SCI-108, SCI-109, SCI-013 (GO redundancy, STRING up+down pooled) |
| Figures | Reactome/WikiPathways gradient; placeholder `marker_genes.png` in 5 projects; two "down" blues; MA ylim ±3 hides points; dotplot/GSEA-curve details; base-R QQ/Cook's; GSE178812 vehicle labelled `DOX_SH*`; forest plot without weights/k/CI text; dataset palette not colourblind-safe; no pairwise-overlap figure; reports 13–18 MB; alt text = file name; empty STRING section in GSE267844; cosmetic layout items; `rede_PPI.png` Portuguese file name | VIS-016–VIS-028, VIS-105–VIS-107, VIS-110–VIS-116, COD-019 |
| Docs / repo | stale text in CLAUDE.md/READMEs, no README in `raw_reads_processing`; DE reports do not link to `meta_analysis`; 79 tracked logs with user/host names and absolute paths; `meta/report.py` not an input of its rule; `.git` 318 MB growing with report rebuilds | REP-008–REP-011, REP-014 |

## 5. Conflicts and severity changes

| Topic | Agents | Resolution |
|---|---|---|
| Stale GSE236404 figures | code-reviewer Critical, reproducibility-checker High | **High.** Tables and conclusions are correct; two report figures mislead (scale: "misleading claim in report" = High). |
| Mito share in GSE236404 | data-auditor High, statistics-reviewer-de Critical | **Critical**, with the orchestrator's nuance (direction depends on the covariate: flips with mt share, not with PC1) and AUD-02 (null-level GSEA). |
| Excel-date genes | data-auditor High, code-reviewer Medium | **Medium**: no DEG affected; undocumented gene loss. |
| Choroid plexus in GSE178812 | data-auditor Medium, statistics-reviewer-de Low | statistics-reviewer-de accepted: not group-aligned (score p = 0.64); the group-aligned problem is meningeal (AUD-14). |
| PolyG in Read 2 | figure-reviewer-raw-meta hand-off | statistics-reviewer-de/statistics-reviewer-raw-meta: no material effect on Salmon; documentation and label issue only. |
| Duplicates merged | — | COD-002 = DAT-002 = VIS-005; COD-004 = VIS-004; COD-001 = REP-001 (+ VIS-013 = REP-004); COD-006 = DAT-001; COD-007 = DAT-005; COD-019 = VIS-019; VIS-025 = VIS-108 = REP-013 (part). |

## 6. User decisions (2026-12-14)

The audit listed seven scientific choices; the user decided them on 2026-12-14.

| # | Topic | Decision | Findings |
|---|---|---|---|
| 1 | DEG criterion | **One rule for every analysis: padj < 0.05 and \|log2FC\| > 0.5.** The exploratory p < 0.01 fallback (decision 2026-11-19) is removed: a dataset with no gene at FDR < 0.05 has 0 DEGs, its report says so and shows only the ranked table; STRING, DEG heatmaps and the meta DEG overlap are skipped for it. The meta-analysis still uses every tested gene. | AUD-24 |
| 2 | Effect size used for the cut | DESeq2 projects: the apeglm-shrunken log2FC (already computed). limma projects: the limma logFC. The cut is documented as a magnitude filter, not a tested hypothesis. | AUD-23 |
| 3 | GSE295281 | **SRR33247678 (probable XO female) is excluded** from the DE analysis (5 saline vs 5 AC-T). Counts stay those of the existing Salmon/tximport quantification (no reprocessing; the authors' matrix is not used). The tissue-composition axis gets a marker-QC rule, a score-adjusted sensitivity model and report text discussing both causes (dissection vs treatment-related tissue loss). | AUD-01, AUD-31 |
| 4 | GSE325554 | Stays in the meta-analysis, flagged, by the inclusion criteria below; leave-one-dataset-out is reported. | AUD-28 |
| 5 | Meta-analysis | **Inclusion criteria:** rodent; systemic chemotherapy vs vehicle (intervention/rescue arms are out of scope: the aim is the effect of chemotherapy alone); hippocampus or a hippocampal subregion; gene-level data; n ≥ 2 per group; time after treatment recorded as a moderator. GSE216146 (CIS vs PBS) enters. **Primary analysis:** genes in ≥ 3 datasets, Knapp-Hartung p-value; "replicated" = same sign and nominal p < 0.05 in ≥ 2 studies; permutation FDR; a concordance section before any pooled result. | AUD-04, AUD-12, AUD-13, AUD-32 |
| 6 | Rat datasets / reads | **No reprocessing from reads now.** Only count tables already available (repository or `$DATA`) are used. `$DATA` holds no raw counts for the rat datasets, so GSE236404/GSE267844 stay on limma-trend with their limitation stated. | AUD-25 |
| 7 | raw_reads_processing state | The env files changed only by a `name:` line and a translated comment (commit bc3547e): refresh the provenance with `snakemake --cleanup-metadata` on the affected outputs (no mtime change, so downstream projects do not rerun), checked by dry-runs before and after. | AUD-17 |

Pushes happen at the end of each verified stage.

**Progress:** stage 0 done (decisions recorded). Stage 1 done (2026-12-14): every DE `top_table.csv` and
`de_summary.tsv` is identical to before; STRING edges are halved (AUD-06); GSEA term counts moved only because the
config seed now really controls the permutations (e.g. GSE295281 GO 1,064 → 1,174; GSE216146 1,528 → 1,637),
which itself illustrates the instability of preranked GSEA p-values near the cut-off (AUD-02).
Stage 2 done (2026-12-15): one DEG rule everywhere (padj < 0.05, |log2FC| > 0.5 on the apeglm LFC for DESeq2 /
limma logFC), fallback removed, SRR33247678 excluded. DEGs: GSE295281 670 → 489, GSE178812 58 → 42,
GSE216146 723 → 534, GSE325554 4 → 4, GSE236404 169 → 0 and GSE267844 65 → 0 (their former lists were the
exploratory p < 0.01 fallback). Meta-analysis rerun: 29 → 26 meta DEGs (23 shared).
Stage 3 done (2026-12-15): GSE178812 Excel-date symbols restored (23 of 27; the 4 rows of 1-Mar/2-Mar are
ambiguous and dropped), outdated symbols updated through unique aliases in GSE178812 and GSE216146
(`results/symbol_updates.csv`), GSE236404 exact duplicate rows dropped, rat orthologs with a stale Compara mouse
ID re-keyed by symbol in the meta-analysis. DEG counts unchanged; meta DEGs unchanged (26).
Stage 4 done (2026-12-15): rules `sample_qc` (marker scores, mitochondrial fraction, PCs, cell-type fractions)
and `robustness` (camera with estimated and fixed 0.01 inter-gene correlation; sensitivity models) in the six DE
projects, plus report sections for composition QC, camera, sensitivity, limitations and the comparison with the
original study. camera with the estimated correlation finds no KEGG or GO BP set in any dataset; with the fixed
correlation a few datasets keep some sets (GSE216146 the most). The covariate-adjusted models remove most DEGs
of GSE295281 (thalamic score) and GSE216146 (endothelial fraction).
Stage 5 done (2026-12-16; DE reports rerun with wrapped volcano titles, all DE tables identical): inclusion criteria,
GSE216146 in the meta-analysis, concordance step, Knapp-Hartung primary rule with replication, permutation null and
leave-one-dataset-out.
Stage 6 done in part (2026-12-16): per-project summary panel (P1) at the top of every DE report; the other panels
of section 8 are deferred.
Stage 7 done in part (2026-12-16): env pins for every env file, annotation snapshot table in every report appendix,
no personal paths in the reports, raw logs untracked. The download rules with checksums (AUD-22) are prepared as
patches in `proposals/download_rules/` but not applied, because they would rerun every project.
Stage 8 in part (2026-12-17): cell-type-resolved pseudobulk of GSE216146 (the vascular signal is partly composition,
partly a change inside endothelial cells), pre-specified signatures across the six datasets (none replicates), and
the minimum detectable effect of each dataset. Deconvolution of the bulk datasets with GSE216146 as
reference was added on the same day (no treated-vs-control difference survives BH).
Small fixes (2026-12-18): pathview nodes show the family member with the largest |log2FC| instead of the sum, in the
red/blue scale of the other figures (AUD-36); batch shown in the GSE216146 PCA, distance and expression heatmaps
(AUD-37); PolyG and PolyA separated from the adapters (AUD-38); z-score label on the heatmaps (AUD-34); contrast
and group sizes in the DE and enrichment captions (AUD-41); sample-weights figure shown only when the weights are
used (AUD-40); placeholder `marker_genes.png` no longer written; README for
`raw_reads_processing`. Still open: panels F1-F7 and P2-P4 (with the figure
items of AUD-33, 35, 39 and 45 not covered by earlier stages), disease maps among the top pathview pathways (AUD-36), report size, the
DAM/homeostatic/neurogenesis signature lists, and the optional analyses of section 7.
Download rules (2026-12-18, AUD-22): applied to the five GEO projects. Each raw file has a download rule, defined only
while the file is missing (so `-F` cannot delete raw data), and `download_provenance` writes `data/<accession>_download.tsv`
(URL, sha256, size, date). No analysis step was rerun. The patches in `proposals/download_rules/` are superseded.

## 7. Missing analyses worth doing

Merged from `agents/statistics-reviewer-de/missing_analyses.md` and `agents/statistics-reviewer-raw-meta/missing_analyses.md` (both have implementation
sketches following the repository conventions). Effort: S ≤ 1 day, M 2–4 days, L > 1 week.

| Rank | Analysis | Why it matters here | Effort | Scope |
|---|---|---|---|---|
| 1 | Region/contamination marker QC (thalamus, hypothalamus, habenula, meninges, choroid, blood, hippocampus) | Would have exposed AUD-01/14/28; gates every other result | S | all DE |
| 2 | Correlation-aware gene-set tests (camera/fry; label-permutation GSEA when n allows) | Preranked GSEA at null level in 4 projects (AUD-02) | S | all DE |
| 3 | Sensitivity runs: thalamic score (GSE295281), mt share (GSE236404), meningeal score (GSE178812), without SRR33247678 | Shows which conclusions survive | S | DE |
| 4 | Cross-dataset concordance: gene-level and NES correlation matrices, directional overlap, RRHO2 | The direct answer to "is this one phenotype?"; should precede pooling | S | meta |
| 5 | Meta permutation null + replication filter (partial conjunction, k ≥ 3) | Gives the list a real false-replication rate (AUD-04) | S | meta |
| 6 | **Per-cell-type pseudobulk in GSE216146** (endothelial, microglia, oligodendrocyte, astrocyte, OPC) + composition test (propeller) | Only dataset that can separate composition from cell-intrinsic change; matches the paper's oligodendrocyte claim | S–M | GSE216146 |
| 7 | **Pre-specified signatures**: senescence (SenMayo), DAM/homeostatic microglia, reactive astrocytes, oligodendrocyte/myelin, neurogenesis, interferon | Two source studies are senolytic studies (GSE236404 ABT-263, GSE325554 p16-3MR); few tests, real power, cross-species | S–M | all + meta |
| 8 | ~~Rescue analysis of the dropped arms~~ | **Out of scope (user decision 2026-12-14):** the aim is the effect of chemotherapy alone, so intervention arms are not analysed | — | — |
| 9 | Pathway-level meta-analysis on one common gene-set collection (save all sets, not only significant ones) | More robust than gene-level pooling; replaces planned step 5 (GSEA on meta z) | M | meta |
| 10 | Cell-type deconvolution of the bulk datasets with GSE216146 as reference | Separates composition from expression across studies | M | all bulk |
| 11 | Comparison with each original study's claims (small table of authors' genes/pathways) | Lets readers tell replication from contradiction (AUD-27) | S–M | all DE |
| 12 | Power / minimum detectable log2FC per dataset | Stops "no DEG" from being read as "no effect" (n = 2–3) | S–M | all DE |
| 13 | SVA/RUVg hidden-factor sensitivity (k fixed a priori) | GSE236404 and GSE178812 have strong hidden factors | S–M | DE |
| 14 | TF/pathway activity (decoupleR: CollecTRI, PROGENy) | Compact, directional, comparable across species | M | where signal exists |
| 15 | Moderator view by drug class (anthracycline / taxane / platinum), descriptive | Doxorubicin-containing subset (GSE295281, GSE178812, GSE236404) may be more homogeneous | S | meta |
| 16 | Rank-based meta (RRA / RankProd) as scale-free sensitivity | Robust to the DESeq2/limma scale mismatch (AUD-30) | S | meta |
| 17 | ~~Reprocess GSE236404, GSE267844, GSE178812 from SRA~~ | **Deferred (user decision 2026-12-14):** no reprocessing from reads for now; only existing count tables are used | L | — |

Not recommended: region-specific Visium pseudobulk (n = 2; covered by the spatial repository) and a sex-aware
model (sex is fully confounded with regimen: the only female bulk dataset is AC-T).

**Recommended order:** 1 → 2 → 3 (they decide what is interpretable), then 4 → 5, then the biology: 6, 7.

## 8. Figure panels

Full proposals: `agents/figure-reviewer-de/panels.md` (DE projects) and `agents/figure-reviewer-raw-meta/panels.md` (raw QC, meta, report layout).
Panels are to be redrawn from tables with `patchwork` (already pinned) / matplotlib `subplot_mosaic`, not
stitched from PNGs, at 180 mm width.

| Panel | Contents | Replaces |
|---|---|---|
| F1 sample QC (2×2 + dataset row) | boxplot, density, PCA (shape = batch), sample distances; row E: region_spots / cell composition / marker QC | 4–5 figures |
| F2 model QC | dispersion, Cook's, **raw** p-value histogram, QQ (limma: mean-variance, p histogram, QQ) | 4–5 figures |
| F3 DE | volcano + MA (same DEG mask, counts annotated) + heatmap (z-score label, fallback warning) | 3 figures |
| F4 GSEA overview (2×2) | signed-NES lollipops for GO BP, CC, MF, KEGG, top 6 per direction | dotplot_GO, dotplot_kegg |
| F5 GSEA detail | running-score curves GO/KEGG + ridges (axis = ranking statistic) | 4 figures |
| F6 network | STRING network redrawn with ggraph (legend, connected nodes) + ORA dot plot | rede_PPI, enrichment_combined |
| F7 supplement | emaplot and cnet, GO BP and KEGG only (direction-balanced) | 8 figures (CC/MF dropped) |
| P1 per-project summary | PCA, volcano, top-30 heatmap, GO BP and KEGG NES bars; first section of each report | new |
| P2 raw QC | mapping, detected genes, per-base quality R1/R2, GC, adapter **and PolyG separately**, PCA, correlation | 7 figures |
| P3 meta | DEG counts (FDR vs exploratory), 5×5 overlap heatmap, three-class volcano, shared-DEG heatmap (untested hatched), weighted forest plot | 5 figures |
| P4 cross-project | KEGG NES dot matrix across datasets (species/drug/region under each label) | new |

To drop: `reactome.png`/`wikipathways.png` (subsets of `enrichment_combined`), placeholder `marker_genes.png`,
`sample_weights.png` when weights are off, CC/MF cnet and emaplot. Reports: downscale embedded images (71 → 27 MB
over the 8 reports), collapse secondary figures, caption template naming contrast and n.

## 9. Remediation plan

One verified commit (and push) per stage, following the repository rule (rerun, compare before/after, rebuild
reports). Updated with the user decisions of section 6. Stage 1 changes no DEG number; stage 2 applies the new
DEG rule and the sample exclusion; stage 4 changes what the reports claim.

| Stage | Content | Findings |
|---|---|---|
| 1. Correctness fixes in shared scripts | unlink optional plots + declare enrichment figures; deduplicate STRING edges; raw p-value histogram; MA mask; cnet gradient; ridge labels; GSEA seed from config; `collect_degs` empty-set guard; config sections as `params` and `00_common.R` as input; fix the GSE216146 citation; refresh raw_reads_processing provenance (`--cleanup-metadata`). Rerun the 6 DE projects + meta; record before/after. | AUD-05–11, 17, 20, 21, 26 |
| 2. Unified DEG rule + exclusion | padj < 0.05 and \|log2FC\| > 0.5 everywhere (apeglm LFC for DESeq2, limma logFC), fallback removed; SRR33247678 excluded; reports and docs say "no gene at FDR < 0.05" where that is the result | AUD-23, 24, 31 |
| 3. Data fixes | Excel-date symbols; alias mapping before enrichment; meta key reconciliation; GSE236404 duplicate rows | AUD-18, 19; DAT-008, DAT-011 |
| 4. Interpretation gates | `marker_qc` rule; camera/fry set tests; sensitivity runs (thalamic score, mt share, meningeal score); limitations section and caveats in reports/READMEs/CLAUDE.md; comparison with the original studies | AUD-01–03, 14–16, 27, 28 |
| 5. Meta-analysis revision | inclusion criteria (section 6) and GSE216146; concordance first; permutation FDR; k ≥ 3 + replication; HKSJ primary; directional overlap; limma SE from t; design table; leave-one-dataset-out | AUD-04, 12, 13, 29, 30, 32 |
| 6. Figures and reports | panels F1–F7, P1–P4; captions; report size | AUD-33–41, 45 |
| 7. Reproducibility | env pins; download rules with checksums; annotation dates in reports; untrack logs with personal paths | AUD-22, 42, 43; REP-010 |
| 8. New analyses | section 7, in the recommended order | — |

## 10. Checks that found no problem

- **Inputs and labels:** DESeq2 gets integer counts everywhere. `tximport` with `countsFromAbundance = "no"` and `DESeqDataSetFromTximport` is used correctly. Pseudobulk sums are integers and consistent. Sample ↔ GSM ↔ group mapping and the excluded arms match GEO in all datasets. The 11 GSE295281 runs match ENA and the authors' matrix.
- **Sex:** no sex mix-up. Batch in GSE216146 is crossed with group, so the `~ batch + group` design is appropriate.
- **DE logic:** reference levels, coefficient names and the fallback rule are consistent across steps 02, 03, `report.py` and `de_summary.tsv`. KEGG Entrez deduplication keeps the largest \|stat\|. The STRING background is the tested genes.
- **Methods:** GSEA ranking by Wald / moderated t is reasonable (the problem is the null model). Filters and independent filtering at α = 0.05 are appropriate.
- **Meta-analysis implementation:** 1:1 ortholog logic, alias mapping (no ambiguous alias), random-effects fit, BH and leave-one-out match their description. An independent REML reproduces the metafor table. Meta inputs equal the upstream tables, and the sign convention is correct.
- **Raw processing:** one Salmon version and index for all samples; ISR library type; 91.6–93.5% mapping.
- **Reports:**
  - Every headline number in the 8 reports matches its source table (apart from the doubled STRING edges, AUD-06, and the stale figures, AUD-05).
  - All reports have the appendix and resolving links.
  - Every script-made figure has code folding and matching `# <figure>` markers.
  - Volcano thresholds match the configs, including the fallback axis.
  - Group colours are consistent with the configs.
  - The text is in English.
- **Repository and environments:**
  - The repository layout follows the convention: results hold only tables, plots hold only images, `*.rds` and `CLAUDE*` are ignored, and no heavy files are tracked.
  - Env names match their files, existing pins agree with the YAMLs and `sessionInfo`, and copied envs are identical.
  - Seven of the eight projects have nothing to rerun under either trigger set.
- **Robustness:** dropping SRR33247678 keeps 567 of 662 GSE295281 DEGs. In GSE295281, the hippocampus, cortex, striatum, meninges and choroid scores do not differ by group.

## 11. Agent files

| Agent | Files |
|---|---|
| code-reviewer | `agents/code-reviewer/findings.md`, `config_map.md` (config key → code → projects), `de_logic.md` (what the DE code actually does) |
| data-auditor | `agents/data-auditor/findings.md`, `profile.md`, `samples_<project>.tsv`, `GSE178812_excel_dates.tsv` |
| statistics-reviewer-de | `agents/statistics-reviewer-de/findings.md`, `missing_analyses.md` |
| statistics-reviewer-raw-meta | `agents/statistics-reviewer-raw-meta/findings.md`, `missing_analyses.md` |
| figure-reviewer-de | `agents/figure-reviewer-de/findings.md`, `panels.md` |
| figure-reviewer-raw-meta | `agents/figure-reviewer-raw-meta/findings.md`, `panels.md` |
| reproducibility-checker | `agents/reproducibility-checker/findings.md`, `report_vs_tables.md` |
| Orchestrator | `verification/*.txt` (re-runs of `wg.R`, `thal.R`, `mito.R`, `rob.R g178`, `null.py`) and `verification/within.R` + `within.txt` (within-group composition test, AUD-01 follow-up) |

Check scripts are in `agents/<agent>/checks/`; paths were made relative to the repository root, and some
scripts expect to be run from a specific project folder (see the header of each agent's findings).
