# Report numbers vs tables (reproducibility-checker)
Method: base64 images stripped from each report.html (strip.py), numbers recomputed with recompute.py / meta.py / pandas.
DEG rule: padj<0.05 (or pvalue<0.01 when none) and |log2FC|>0.5.

| Report | Number in report | Source table | Recomputed | Match |
|---|---|---|---|---|
| raw | 11 samples; 409 M pairs | results/qc_summary.tsv | 409.2 M | yes |
| raw | mapping 91.6-93.5%, all ISR | qc_summary.tsv | 91.64-93.51, ISR | yes |
| raw | 56,065 genes; 16,805 with >=10 in all | counts_gene.tsv | 56,065; 16,805 | yes |
| raw | duplication fails 22/22; per-base quality fails 11 | fastqc_module_status.tsv | 22; 11 | yes |
| raw | protein coding 83-87%, mito 10-15%, rRNA <=0.18% | count_composition.tsv | 82.6-87.1 (rounds to 83-87), 10.3-14.6, 0.182 | yes |
| raw | 12 of top 20 mitochondrial | top_expressed_genes.tsv | 12 | yes |
| raw | correlation 0.984-0.997 | sample_correlation_logcpm.tsv | 0.9838-0.9967 | yes |
| bulk_rna_seq_tximport | genes tested: 18,767 | results/*.csv, de_summary.tsv | same | yes |
| bulk_rna_seq_tximport | DEG up/down: 262/408 (670) | results/*.csv, de_summary.tsv | same | yes |
| bulk_rna_seq_tximport | padj<0.05: 2,350 | results/*.csv, de_summary.tsv | same | yes |
| bulk_rna_seq_tximport | GSEA GO (up/down): 1,064 (880/184) | results/*.csv, de_summary.tsv | same | yes |
| bulk_rna_seq_tximport | GSEA KEGG: 81 (71/10) | results/*.csv, de_summary.tsv | same | yes |
| bulk_rna_seq_tximport | STRING mapped/linked/edges: 541/190/470 | results/*.csv, de_summary.tsv | same | yes |
| bulk_rna_seq_tximport | pathview = top 3 KEGG: mmu04144, 04728, 05100 | results/*.csv, de_summary.tsv | same | yes |
| GSE178812 | genes tested: 15,139 | results/*.csv, de_summary.tsv | same | yes |
| GSE178812 | DEG up/down: 7/51 (58) | results/*.csv, de_summary.tsv | same | yes |
| GSE178812 | padj<0.05: 123 | results/*.csv, de_summary.tsv | same | yes |
| GSE178812 | GSEA GO: 292 (159/133) | results/*.csv, de_summary.tsv | same | yes |
| GSE178812 | GSEA KEGG: 29 (18/11) | results/*.csv, de_summary.tsv | same | yes |
| GSE178812 | STRING: 56/8/22 | results/*.csv, de_summary.tsv | same | yes |
| GSE178812 | pathview: mmu03010, 04080, 04930 | results/*.csv, de_summary.tsv | same | yes |
| GSE236404 | genes tested: 14,569 | results/*.csv, de_summary.tsv | same | yes |
| GSE236404 | DEG up/down (p<0.01): 49/120 | results/*.csv, de_summary.tsv | same | yes |
| GSE236404 | min padj: 0.156 | results/*.csv, de_summary.tsv | same | yes |
| GSE236404 | p<0.01 observed/expected: 294/146 | results/*.csv, de_summary.tsv | same | yes |
| GSE236404 | GSEA GO: 293 (105/188) | results/*.csv, de_summary.tsv | same | yes |
| GSE236404 | GSEA KEGG: 27 (4/23) | results/*.csv, de_summary.tsv | same | yes |
| GSE236404 | STRING: 163/42/84 | results/*.csv, de_summary.tsv | same | yes |
| GSE236404 | Reactome/WikiPathways figures: shown; current table has 0 RCTM/WikiPathways terms: **NO MATCH (stale figures)** | results/*.csv, de_summary.tsv | same | **no** |
| GSE267844 | genes tested: 13,869 | results/*.csv, de_summary.tsv | same | yes |
| GSE267844 | DEG up/down (p<0.01): 31/34 | results/*.csv, de_summary.tsv | same | yes |
| GSE267844 | min padj: 0.938 | results/*.csv, de_summary.tsv | same | yes |
| GSE267844 | p<0.01 observed/expected: 86/139 | results/*.csv, de_summary.tsv | same | yes |
| GSE267844 | GSEA GO: 689 (71/618) | results/*.csv, de_summary.tsv | same | yes |
| GSE267844 | GSEA KEGG: 46 (6/40) | results/*.csv, de_summary.tsv | same | yes |
| GSE267844 | STRING: 50/4/6 | results/*.csv, de_summary.tsv | same | yes |
| GSE325554 | genes tested: 11,632 | results/*.csv, de_summary.tsv | same | yes |
| GSE325554 | DEG up/down: 3/1 | results/*.csv, de_summary.tsv | same | yes |
| GSE325554 | padj<0.05: 4 | results/*.csv, de_summary.tsv | same | yes |
| GSE325554 | GSEA GO: 362 (182/180) | results/*.csv, de_summary.tsv | same | yes |
| GSE325554 | GSEA KEGG: 44 (18/26) | results/*.csv, de_summary.tsv | same | yes |
| GSE325554 | STRING: 4/2/2 | results/*.csv, de_summary.tsv | same | yes |
| GSE216146 | genes tested: 14,789 | results/*.csv, de_summary.tsv | same | yes |
| GSE216146 | DEG up/down: 413/310 (723) | results/*.csv, de_summary.tsv | same | yes |
| GSE216146 | padj<0.05: 1,329 | results/*.csv, de_summary.tsv | same | yes |
| GSE216146 | GSEA GO: 1,528 (1009/519) | results/*.csv, de_summary.tsv | same | yes |
| GSE216146 | GSEA KEGG: 133 (115/18) | results/*.csv, de_summary.tsv | same | yes |
| GSE216146 | STRING: 667/294/986 | results/*.csv, de_summary.tsv | same | yes |
| meta_analysis | rows / distinct genes: 966 / 941 (keys + rows without key) | results/*.csv, de_summary.tsv | same | yes |
| meta_analysis | DEG in >1 dataset (2/3 datasets): 24 (23/1); 14 same, 10 opposite | results/*.csv, de_summary.tsv | same | yes |
| meta_analysis | rows without Entrez / Ensembl / key: 99 / 2 / 49 | results/*.csv, de_summary.tsv | same | yes |
| meta_analysis | keys tested in all 5: 9,684 | results/*.csv, de_summary.tsv | same | yes |
| meta_analysis | meta genes (k=2..5): 15,254 (1,983/2,113/1,476/9,682) | results/*.csv, de_summary.tsv | same | yes |
| meta_analysis | meta DEGs up/down; padj<0.05: 29 (8/21); 219 | results/*.csv, de_summary.tsv | same | yes |
| meta_analysis | in no project / same sign / I2>50: 3 / 26 / 1 | results/*.csv, de_summary.tsv | same | yes |
| meta_analysis | LOO robust (k>=3): 8 (3 of 7) | results/*.csv, de_summary.tsv | same | yes |
| meta_analysis | Knapp-Hartung p<0.05: 12 | results/*.csv, de_summary.tsv | same | yes |
| meta_analysis | meta DEGs by dataset; mouse only: 28/22/8/4/10; 21 | results/*.csv, de_summary.tsv | same | yes |

## CLAUDE.md / README numbers
Current results in CLAUDE.md, root README and project READMEs (DEG, GSEA, STRING, meta counts; GSE216146 cells 965-2,612,
endothelial 9.6-14.7 vs 5.4-9.4%, choroid 2-38%, neurons 4.6-7.0%; GSE325554 spots 123-205, 0.7-4.2 M UMIs; Xist 15 counts)
all match the tables. Stale statements are method/scope text only (see REP-008).
