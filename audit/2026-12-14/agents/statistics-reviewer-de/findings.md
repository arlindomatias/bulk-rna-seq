# statistics-reviewer-de findings: scientific / statistical review of the six DE projects

Paths relative to .. Scripts in this folder (statistics-reviewer-de/): `rob.R` (label
permutation, camera, fry), `markers.py` (region/contamination marker scores), `thal.R`, `wg.R`, `thg.R`
(GSE295281 thalamus checks), `mito.R` (GSE236404), `strip.py` (report prose). Repository not modified.

## Critical

[SCI-001] Agent: statistics-reviewer-de | Severity: Critical | Confidence: High
Category: data / interpretation
Projects affected: bulk_rna_seq_tximport (GSE295281); meta_analysis
Location: bulk_rna_seq_tximport/results/{normalized_counts.csv, top_table.csv, GSEA_*}; reports/report.html (all DE/enrichment sections)
Description: The AC-T vs saline contrast is confounded with tissue dissection. Saline samples carry 2-3x more
thalamus / diencephalon transcripts than every AC-T sample. GEO/paper state the hippocampus was taken with a
0.2 mm tissue punch from coronal slices, so this is the expected failure mode. The DEG list, GSEA ("synaptic
terms up in AC-T") and STRING results largely reflect the punch, not the drug. The project reports it nowhere.
Evidence:
- Tcf7l2 (normalized counts) saline 1,932-4,279 vs AC-T 730-1,525; Shox2 875-1,517 vs 313-589; Lef1 510-896
  vs 295-477: no overlap. Score of 8 thalamic markers (Tcf7l2, Shox2, Gbx2, Prkcd, Lef1, Slc17a6, Synpo2,
  Zic1): all 6 saline > 0, all 5 AC-T < 0 (Welch p = 1.6e-4). Hippocampus, cortex, striatum, meninges, choroid
  scores do not differ (all p > 0.5).
- Markers log2FC: Gbx2 -1.94, Tcf7l2 -1.47, Shox2 -1.39, Zic1 -1.24, Irx3 -1.24, Prkcd -1.23, Irx5 -1.19,
  Isl1 -1.18 (all padj < 0.05).
- Independent of the group labels: within-group correlation with the thalamic score (group means removed,
  marker genes excluded): median r = 0.48 for the 400 down DEGs (48% with r > 0.5; all genes: median 0.00, 10%),
  median r = -0.30 for the 262 up DEGs (33% with r < -0.5; all genes 9%). (wg.R)
- DESeq2 `~ thalamic_score + group`: 2,350 -> 21 genes at padj < 0.05; only 4 of 662 original non-marker DEGs
  remain; their median |log2FC| goes 0.75 -> 0.38. KEGG sets 91 -> 46 (limma t on VST). (thal.R, thg.R)
  Caveat: score and group are strongly collinear, so this cannot prove that no drug effect exists; it shows
  the present data cannot separate the two.
- Original paper (PMID 41519984) highlights Irx3, Irx5, Isl1, Pou4f1 as altered "neurodevelopment" genes,
  which are diencephalic markers: consistent with contamination.
Recommendation: state the confound at the top of the report and README; add a region-marker QC panel
(thalamus, hypothalamus, choroid, meninges) to the shared report; report the covariate-adjusted analysis as a
sensitivity result; treat GSE295281 DEGs as not interpretable for drug effect where they track the score.
Related: SCI-012

[SCI-002] Agent: statistics-reviewer-de | Severity: Critical | Confidence: High
Category: method / interpretation
Projects affected: all 6 (shared scripts/de/03_enrichment.R, report.py); READMEs; conclusions of GSE236404, GSE267844, GSE325554, GSE178812
Location: scripts/de/03_enrichment.R:46-57, 144-160 (preranked gseGO/GSEA); README "Results" of GSE267844 ("GSEA is more consistent"), GSE236404, GSE325554
Description: Preranked GSEA permutes genes, so it assumes genes are independent. With correlated genes and
n = 2-10 per group it returns many "significant" sets with no treatment effect at all. In four of the six
projects the number of significant KEGG sets is what random labels give. The hundreds of GO/KEGG terms
reported for GSE236404, GSE267844, GSE325554 and GSE178812 are not evidence of a treatment effect.
Evidence (rob.R; same cached KEGG sets, ranking = limma moderated t, on VST for DESeq2 projects, so the
observed count differs somewhat from the pipeline's):

| Project | n | pipeline KEGG sig | observed (rob.R) | relabelled median (max) | relabellings >= observed | camera (estimated correlation) FDR<0.05 | fry FDR<0.05 |
|---|---|---|---|---|---|---|---|
| GSE236404 | 10+8 | 27 | 26 | 27.5 (104) | 53% of 100 | 0 | 0 |
| GSE267844 | 3+3 | 46 | 45 | 17.5 (58) | 3/18 | 0 | 0 |
| GSE325554 | 2+2 | 44 | 34 | 30.5 (49) | 2/4 | 0 | 0 |
| GSE178812 | 3+3 | 29 | 16 | 19 (92) | 12/18 | 0 | 0 |
| GSE295281 | 6+5 | 81 | 89 | 30 (113) | 3% of 100 | 0 | 41 |
| GSE216146 | 3+3 (batch) | 133 | 132 | 43 (99) | 0/18 | 0 | 0 |

Limits: with 3+3 / 2+2 there are few relabellings (and they share samples with the true split), relabellings
ignore the batch blocks of GSE216146, camera/fry have little power at these n, KEGG only (GO not re-run).
Even so, 97-100% of relabellings produced at least one "significant" set. GSE295281 and GSE216146 exceed the
null (but see SCI-001 and DAT-004 for what drives them).
Recommendation: add a correlation-aware test (limma camera/fry on the voom/limma fit, or label-permutation
GSEA when n allows) next to the preranked result; call preranked GSEA "descriptive"; remove pathway claims from
GSE236404/267844/325554/178812 READMEs and reports; new rule `enrichment_camera` writing
results/camera_{GO,KEGG}.csv, config `enrichment.set_test: camera`.

[SCI-003] Agent: statistics-reviewer-de | Severity: Critical | Confidence: High
Category: data / interpretation
Projects affected: GSE236404; meta_analysis
Location: analysis_from_geo_data/GSE236404 reports/report.html GSEA section; README.md "Results" ("Ribosome, oxidative phosphorylation ... lower in DOX"); CLAUDE.md GSE236404 note
Description: Confirms and strengthens DAT-003. The headline pathway result changes sign when the mitochondrial
transcript share (the main axis of variation) is put in the model.
Evidence (mito.R): mt share VEH 11.9% vs DOX 8.5% (t-test p = 0.026), r(PC1, mt) = -0.71.
| model | KEGG sig | rno03010 ribosome NES | rno00190 OXPHOS NES |
|---|---|---|---|
| ~group (published) | 26 | -2.87 (padj 2e-19) | -2.10 (1.5e-4) |
| ~mt + group | 54 | +2.69 (1e-16) | +2.31 (3e-7) |
| ~PC1 + group | 37 | -2.13 (3e-7) | -1.58 (0.04) |
Also camera and fry find no set at all and random labels give as many sets (SCI-002). No gene passes FDR in any
model. Ribosome/OXPHOS genes have inter-gene correlation 0.54/0.43, so their preranked p-values are meaningless.
Recommendation: withdraw the direction claim for ribosome/OXPHOS; show PCA coloured by mt share; record it in
colData as a QC variable; report all three models if anything is kept.
Related: DAT-003, SCI-002

## High

[SCI-004] Agent: statistics-reviewer-de | Severity: High | Confidence: Medium
Category: data / interpretation
Projects affected: GSE178812; meta_analysis
Location: analysis_from_geo_data/GSE178812/results/top_table.csv (down DEGs), STRING ("extracellular matrix" FDR 5e-9), GSEA (ECM, angiogenesis, coagulation down)
Description: The down DEGs look like meninges / leptomeningeal tissue present more in vehicle samples:
Slc6a13, Slc22a6, Fmod, Col1a1, Col1a2, Ogn, Aldh1a2 are DEGs and drive the ECM/vascular enrichment. The
report has no caveat. This is a different problem from DAT-007 (choroid plexus), whose markers do NOT differ by
group (score p = 0.64) and is the smaller issue.
Evidence: CPM VEH vs CHEM: Fmod 13-16 vs 3.6-6.3; Col1a1 9-12 vs 3.7-5.4; Slc22a6 4.8-6.1 vs 1.5-2.7; 8-marker
score separates the groups completely (Welch p = 0.0014). 50 of 51 down DEGs correlate r > 0.8 with that score
(partly circular: both follow group). Within-group check (44 non-marker down DEGs): median r = 0.35 vs 0.07 for
all genes, weaker evidence than in SCI-001, hence Medium confidence. A drug effect on meningeal/vascular cells
cannot be excluded.
Recommendation: caveat in report/README; marker QC panel; do not interpret ECM/coagulation enrichment as
hippocampal biology.

[SCI-005] Agent: statistics-reviewer-de | Severity: High | Confidence: High
Category: interpretation
Projects affected: all 6 (shared report.py) and project READMEs
Location: scripts/de/report.py (no QC/limitations step before DE); README "Results" sections
Description: No project checks whether samples have comparable regional/cellular content before DE, although
this is the dominant artefact in at least three datasets (SCI-001, SCI-004, SCI-006) and was handled by hand in
only one (GSE216146 choroid plexus). The single marker plot shows Xist, Ddx3y, Gfap, Aif1, Mbp (tximport only),
none of which can detect it. Reports contain no limitations section; GSE178812 and GSE295281 carry no caveat at all.
Evidence: markers.py output; report prose (strip.py) of the two projects.
Recommendation: config key `qc.marker_sets` (thalamus, hypothalamus, habenula, striatum, meninges, choroid,
blood, hippocampus) and a rule `marker_qc` -> results/marker_scores.tsv + plots/marker_scores.png with a
group test; print a warning in the report when a set separates the groups.

## Medium

[SCI-006] Agent: statistics-reviewer-de | Severity: Medium | Confidence: High
Category: data / interpretation
Projects affected: GSE325554
Location: results/region_spots.csv selection; top_table.csv; README.md "Results"
Description: Marker sets of habenula, meninges, choroid plexus and blood are all higher in both PTX sections than
in both controls (median log2FC +3.1, +0.9, +0.6, +3.7), so the spot selection / blood content differs by group,
in addition to the weak Ctrl1. With n = 2+2 nothing can be adjusted. Confirms the README caveats on haemoglobin,
Tac2 and Ctrl1, but the README still lists ribosome/OXPHOS up and synapse down as results, which are at null
level (SCI-002). "Exploratory" understates it: this dataset cannot support any pathway statement.
It should be excluded from, or flagged in, the meta-analysis.
Evidence: markers.py; rob.R (g325).
Recommendation: word as "no interpretable signal"; no GSEA/STRING figures or an explicit banner; exclude blood
genes; meta-analysis leave-this-dataset-out.

[SCI-007] Agent: statistics-reviewer-de | Severity: Medium | Confidence: High
Category: method
Projects affected: all 6 (shared 02 scripts, deg_criterion)
Location: scripts/de/02_differential_expression_and_qc.R (results(lfcThreshold = 0)); 00_common.R deg_criterion
Description: DEGs are "padj < 0.05 (test of LFC = 0) and |MLE log2FC| > 0.5". The post-hoc cut does not test
that the effect exceeds 0.5 and does not control FDR for that claim; the unshrunk MLE inflates low-count genes,
which also top fold-change-ordered lists, while the apeglm column is computed and not used.
Evidence: GSE295281: 670 DEGs, but lfcThreshold = 0.5 test gives 38 genes (log2(1.2): 212); 178 of 670 have
|apeglm LFC| <= 0.5 (GSE216146: 189 of 723; GSE178812: 16 of 58). Largest GSE295281 "down" genes have
baseMean 13-40.
Recommendation: rank and filter on shrunk LFC, or offer `de.lfc_test: threshold`; at minimum describe the
cut as descriptive.

[SCI-008] Agent: statistics-reviewer-de | Severity: Medium | Confidence: High
Category: decision to reconsider
Projects affected: GSE236404, GSE267844; meta_analysis
Location: CLAUDE.md "No significant FDR -> unadjusted p < 0.01" (2026-11-19); GSE236404/267844 report Top genes, heatmap, STRING sections
Description: The fallback is well flagged in the DE paragraph and in the STRING paragraph's preamble text of
the DE section, but the lists then enter STRING ORA, heatmaps, figures and the meta-analysis "DEG" overlap as
if they were DEGs. In GSE267844 fewer genes pass p < 0.01 than chance (86 vs ~139), so its 65 "DEGs" have no
content; in GSE236404 the expected false positives (~146 before the LFC cut) are about half of the 294 observed.
The STRING section of GSE236404 reports FDR down to 1e-12 ("Disulfide bond", "Signal", "Extracellular region"):
ORA significance says nothing about the validity of the input list. The data-dependent switch also means
"DEG" has a different meaning per dataset in cross-study counts and hypergeometric tests (10 pairs, no
correction).
Evidence: de_summary.tsv, top_table.csv p-value counts, enrichment_STRING_full.csv.
Recommendation: keep the list as a ranked "candidate genes" table, but do not call it DEG, skip STRING when
p < 0.01 hits do not exceed expectation, and exclude exploratory lists from meta overlap (or report separately).

[SCI-009] Agent: statistics-reviewer-de | Severity: Medium | Confidence: High
Category: method
Projects affected: GSE236404, GSE267844
Location: scripts/de/02_differential_expression_limma.R; GSE267844/config.yaml (FPKM)
Description: limma-trend on log2(FPKM + 1) (and on deposited normalized counts + 1 of unknown processing) is a
last-resort option: FPKM carries no library-size/precision information, has composition and length biases (mito
24-34% of FPKM, DAT-013), and the +1 offset compresses low genes. It is defensible as a screen, not for calling
genes. The raw reads are public and the repository already has a working SRA -> Salmon -> tximport workflow, so
the two rat datasets could be analysed like the others. The GSE236404 authors used DESeq2 with p < 0.01
(PMID 38225896).
Evidence: input files; README statements "raw reads are only in SRA".
Recommendation: make raw_reads_processing dataset-configurable (rat GENCODE/Ensembl reference, single-end Ion
Torrent for GSE236404) and switch both to tximport + DESeq2 or voom. Also gives mapping/rRNA/mito QC.

[SCI-010] Agent: statistics-reviewer-de | Severity: Medium | Confidence: High
Category: docs
Projects affected: GSE216146 (report, README, root README via PMID)
Location: analysis_from_geo_data/GSE216146/README.md:4; report.html "Study design"
Description: Wrong citation: "Park et al. 2024, PMID 38446899". PMID 38446899 is Kim T, James BT, Kahn MC, ...
Tsai LH, "Gamma entrainment using audiovisual stimuli alleviates chemobrain pathology...", Sci Transl Med 2024.
Evidence: NCBI efetch of PMID 38446899.
Recommendation: cite Kim et al. 2024; check the Snakefile report params for the same string.

[SCI-011] Agent: statistics-reviewer-de | Severity: Medium | Confidence: High
Category: interpretation / missing analysis
Projects affected: all 6
Location: reports and READMEs
Description: No report compares its results with the original study, so a reader cannot tell replication from
contradiction (only GSE267844 says its paper's genes are not reproduced).
Evidence / current status:
- GSE295281: paper 460 DEGs (FDR<0.05, FC>1.5: 170 up / 290 down, Salmon + IPA); here 262 / 408 at FC>1.41:
  concordant in scale, but both affected by SCI-001.
- GSE178812: paper 31 up / 72 down at p<0.005 & FDR<0.2 (STAR + DESeq2), "synaptic transmission altered",
  aging-like; here 7/51 at FDR<0.05; synaptic terms are up in CHEM but at null level (SCI-002).
- GSE236404: paper p<0.01 lists, synaptic genes down, immune/senescence up, rescued by ABT-263; here Cdkn1a up
  (p=0.008), Gfap/Aif1 down (p<0.01), nothing at FDR.
- GSE267844: paper genes (Dbh, Fgb, Muc6, Tnfrsf9) not reproduced (stated).
- GSE325554: paper (PMID 37243381) is about endothelial senescence; not testable in the hippocampus pseudobulk;
  no senescence signature is examined.
- GSE216146: paper reports inflammation, DNA damage, synaptic and oligodendrocyte loss; here synapse terms down,
  C4b and Cdkn1a up, Mki67/Dcx down: broadly concordant (the best-supported dataset).
Recommendation: short "Comparison with the original study" report section fed by a small config/table of the
authors' claims.

[SCI-012] Agent: statistics-reviewer-de | Severity: Medium | Confidence: Medium
Category: interpretation
Projects affected: meta_analysis (hand-off)
Location: meta_analysis/results/meta_random_effects.csv (29 meta DEGs)
Description: Meta DEGs inherit the dissection confounds. Many are k = 2 GSE295281-driven or GSE295281 +
GSE178812 (the two datasets with group-aligned tissue differences): Shox2 (thalamus; loo p 0.86, opposite sign
in GSE325554), Shh, Gabrq, Dgkk, Slc22a6 (meningeal marker, GSE178812/236404), Prkg2 (thalamus-enriched, 5
datasets). "Robust to leave-one-out" does not protect against this.
Evidence: table of the 29 with per-dataset log2FC; SCI-001, SCI-004.
Recommendation: rerun with marker-score-adjusted per-dataset estimates and without GSE295281; annotate
region-marker genes.

## Low

[SCI-013] Agent: statistics-reviewer-de | Severity: Low | Confidence: High
Category: method
Projects affected: all 6
Location: scripts/de/03_enrichment.R (gseGO ont="ALL", no simplify; STRING get_enrichment on up+down)
Description: GO output is highly redundant (1,528 terms GSE216146, 1,064 GSE295281; top-up lists are near
synonyms), BH is pooled over three ontologies, and STRING ORA pools up and down DEGs so direction is lost.
KEGG disease maps that are only ribosomal proteins ("Coronavirus disease", GSE236404/216146/325554) are shown
as findings.
Recommendation: rrvgo/simplify or clusterProfiler::simplify; ORA per direction; drop KEGG "Human Diseases" class
(config `enrichment.kegg_exclude_classes`).

[SCI-014] Agent: statistics-reviewer-de | Severity: Low | Confidence: High
Category: docs
Projects affected: bulk_rna_seq_tximport
Location: report "Study design"; Snakefile params
Description: GEO states punch dissection and 6 samples per group; 5 AC-T runs are analysed. Neither is mentioned
(the first is central to SCI-001).
Recommendation: state both.

## Assessment of other agents' scientific claims
- DAT-003 (mito confounding GSE236404): confirmed, raise to Critical (SCI-003).
- DAT-004 (endothelial composition GSE216146): agree, High. The GSEA count exceeds all relabellings, so there is
  a real group difference, but composition and cell-intrinsic change are not separated. Fibroblast/meningeal
  markers are also higher and cortical markers lower in CIS (MWU p = 0.1, n = 3).
- DAT-006 (rRNA GSE178812): agree, Medium; two genes, but they signal a processing difference aligned with group.
- DAT-007 (choroid plexus GSE178812): lower to Low for bias (choroid score not different between groups, p 0.64;
  adds variance only). The group-aligned problem is meningeal (SCI-004).
- DAT-007-like Ctrl1/haemoglobin (GSE325554): confirmed (SCI-006).
- COD-004/VIS-004 (padj histogram captioned as p-values): agree.
- figure-reviewer-raw-meta PolyG: no evidence that it matters for DE (mapping 91.6-93.5% in all samples); not tested per group.

## Checks with no problem found
- GSE295281 without SRR33247678: 567 of 662 DEGs retained (256 up / 415 down): result not driven by it.
- GSE295281 sex/hippocampus/choroid/meninges/cortex/striatum marker scores: no group difference.
- GSE216146: hippocampus, blood, striatum, thalamus, habenula marker scores not different; batch in the model is
  appropriate (crossed design); more significant KEGG sets than any relabelling.
- GSEA ranking by Wald / moderated t is a reasonable choice; the problem is the null model (SCI-002).
- Pseudobulk + DESeq2 on summed counts is the right method family for GSE216146 and GSE325554.
- Filtering thresholds and independent filtering with alpha = 0.05: appropriate.
- GSE267844 report states correctly that fewer genes than expected pass p < 0.01 and that the paper's genes are
  not reproduced.
- ~group designs: no other measured covariate (sex) is mixed within a dataset (data-auditor profile).
