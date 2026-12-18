# code-reviewer config map: key -> where used -> projects that set it
Projects: TX=bulk_rna_seq_tximport, 178=GSE178812, 216=GSE216146, 236=GSE236404, 267=GSE267844, 325=GSE325554, META, RAW. ALL6 = TX,178,216,236,267,325.
Scripts relative to scripts/.

| key | used in | set by | note |
|---|---|---|---|
| dataset | Snakefiles (report params title) | ALL6 | ok |
| title | de/02 volcano (156/183), Snakefile params subtitle | ALL6 | ok |
| input.txi / samples / tx2gene | TX Snakefile, de/01_prepare_tximport.R | TX | ok |
| input.geo_accession | de/01_prepare_geo.R:31, 216 Snakefile:48 | 178,216,236,267,325 | unread for 236,267,325 (informational) |
| input.counts_url / counts_file / series_matrix | de/01_prepare_geo.R | 178 | downloads not declared as rule outputs |
| input.expression_url / expression_file / expression_sheet / gene_id_column / symbol_column / sample_column_prefix | de/01_prepare_geo_normalized.R | 236,267 (sheet, prefix: 267) | ok |
| input.samples_url / samples_file | de/01_prepare_geo_normalized.R:37-38 | 236 | ok |
| input.value_name | de/02_limma.R:26, de/report.py:26 | 267 | ok |
| input.raw_dir | de/01_prepare_visium.R:33, 01_prepare_scrna.R:27 | 216,325 | ok |
| input.matrix_file / genes_file / cells_file / series_matrix_url | de/01_prepare_scrna.R, 216 Snakefile | 216 | ok |
| input.raw_url | **not read** | 325 | no rule downloads the raw tar (COD-009) |
| gene_id_type | de/00_common.R:37 | ALL6 | ok |
| samples.id_column / condition_column / label_column | de/00_common.R:59-61 | ALL6 | ok |
| groups.labels / reference / treatment / colors | de/00_common.R, Snakefile params | ALL6 | ok (raw/qc_plots.py hard-codes its own groups/colors) |
| covariates | de/00_common.R:99,110 | ALL6 (216: [batch]) | ok |
| exclude_samples | de/00_common.R:80 (all prepare scripts via build_coldata) | ALL6 (all empty) | ok; change does not trigger rerun (COD-003) |
| filter.min_count / min_samples | de/02_*.R | ALL6 | ok |
| de.method | de/report.py:25 only | 236,267 | does NOT select the 02 script (Snakefile does) |
| de.fit_type | de/02_deseq:24 | TX,178,216,325 | report text hard-codes "local" |
| de.padj | 00_common.deg_criterion, 02 (alpha), report params | ALL6 | ok |
| de.pvalue_fallback | 00_common.R:47, report.py:50 | ALL6 | ok |
| de.lfc | 02, 03, report params | ALL6 | ok |
| de.trend / robust / array_weights | de/02_limma.R:41-49 | 236,267 | ok; report text hard-codes trend=TRUE, robust=TRUE |
| plots.heatmap_max_genes | 02_*.R | ALL6 | ok |
| plots.marker_genes | 02_*.R, report.py:141 | ALL6 | ok |
| enrichment.organism_kegg / orgdb / min_gs_size / max_gs_size / pvalue_cutoff | de/03, Snakefiles | ALL6 | ok; report.sig() hard-codes 0.05 |
| enrichment.species_name | de/report.py:28 | 236,267 | default "Mus musculus" |
| enrichment.string_version / string_score | de/03:248-249 | ALL6 | report hard-codes "v12.0" and ">= 700" |
| enrichment.string_species / string_cache | de/03 | ALL6 | ok |
| enrichment.pathview_pathways / pathview_top_n / gsea_plot_top_n | de/03 | ALL6 | ok |
| seed | de/00_common.R:29 | ALL6 | NOT honoured by GSEA (COD-005) |
| scrna.* (sample/condition/batch/cell_type columns, exclude_cell_types) | de/01_prepare_scrna.R | 216 | ok |
| geo.title_patterns / exclude_title_pattern | de/01_prepare_geo.R | 178 | ok |
| geo.sample_patterns | 01_prepare_visium.R, 01_prepare_geo_normalized.R | 267,325 | ok |
| geo.exclude_conditions | scrna, visium, normalized prepare scripts | 216,236,267,325 | ok |
| visium.markers / score_threshold / min_component / dilate | de/01_prepare_visium.R | 325 | ok |
| visium.region | **not read** (label only) | 325 | COD-013 |
| datasets.*.project / species / orgdb / gene_id_type / method / stat_type / description / report / treatment | meta/*.R, meta/report.py | META | duplicates project configs (drift risk) |
| orthologs.key_species / url / files | meta/gene_map.R, meta Snakefile | META | ok |
| orthologs.release | meta/report.py:120 only | META | release also hard-coded in url/file names |
| meta.method / min_datasets / padj / lfc / forest_top_n | meta/meta_random_effects.R, plots.py, report.py | META | ok |
| data_subdir, samples, gencode_release, transcriptome_url, min_mapping_rate, fastq_scratch, threads.* | RAW Snakefile / raw/report.py | RAW | ok |

Hard-coded values that should be config (or derived): STRING fdr<0.05 and top-n (15/8) in de/03; GO dotplot top 10 and showCategory 10/20; PCA 500 genes (limma); MA ylim +-3; report.py padj<0.05 for GSEA; raw/qc_plots.py GROUP_ORDER/GROUP_COL, ">=10 counts", 1000 PCA genes.
