# From raw reads to a gene count table (GSE295281)

Processing of the public dataset **GSE295281** (NCBI GEO, BioProject PRJNA1254109) from the SRA runs to a
gene × sample count table: hippocampus of female C57BL/6J mice, one month after AC-T chemotherapy (doxorubicin +
cyclophosphamide, then paclitaxel; n = 5) or saline (n = 6), paired-end, NextSeq 2000. Differential expression is
done downstream, in [`../bulk_rna_seq_tximport`](../bulk_rna_seq_tximport).

**Report:** [arlindomatias.github.io/omics-analyses/bulk-rna-seq/raw_reads_processing/reports/report.html](https://arlindomatias.github.io/omics-analyses/bulk-rna-seq/raw_reads_processing/reports/report.html)

## Repository structure

```
.
├── Snakefile              # Snakemake workflow that runs the whole pipeline
├── config.yaml            # Dataset settings (samples, GENCODE release, minimum mapping rate, threads)
├── envs/                  # qc, salmon, sratools, tximport, report (+ linux-64 pins)
├── data/
│   ├── samples.tsv        # Sample sheet (one row per SRA run)
│   ├── tx2gene.tsv        # Transcript -> gene table from the GENCODE FASTA headers
│   └── txi_gene.rds       # tximport object used by ../bulk_rna_seq_tximport (generated, not versioned)
├── results/               # Gene counts, TPM, lengths and QC tables
├── plots/                 # QC figures
└── reports/               # report.html, multiqc_report.html, sessionInfo.txt
```

Large files (SRA, FastQC, transcriptome, Salmon index and outputs) go to `$DATA/GSE295281/`. The temporary FASTQ
files go to a local SSD folder (`fastq_scratch` in `config.yaml`) and are deleted after FastQC and Salmon.

## Pipeline

| Rule | Tool or script (`../../scripts/raw/`) | Main outputs |
|---|---|---|
| `download_sra` | curl, `vdb-validate` | `.sra` files from the NCBI mirror on AWS |
| `fasterq_dump` | sra-tools | Temporary FASTQ |
| `download_transcriptome`, `salmon_index` | curl, Salmon | GENCODE M35 transcriptome and index (k = 31, no decoys) |
| `fastqc`, `multiqc` | FastQC, MultiQC | `reports/multiqc_report.html` |
| `salmon_quant` | Salmon (`-l A --gcBias --seqBias`) | Transcript quantification per sample |
| `check_mapping_rate` | (Python) | Stops if a sample maps below `min_mapping_rate` |
| `tx2gene`, `qc_summary` | `tx2gene.py`, `qc_summary.py` | `data/tx2gene.tsv`, `results/qc_summary.tsv` |
| `tximport` | `tximport.R` | `data/txi_gene.rds`, `results/counts_gene.tsv`, `results/counts_gene_lengthScaledTPM.tsv`, `results/tpm_gene.tsv`, `results/length_gene.tsv` |
| `qc_plots`, `session_info`, `report` | `qc_plots.py`, `report.py` | QC figures and tables, `reports/report.html` |

## Notes

- Reads are not trimmed: Salmon uses selective alignment, and the mean base quality stays high along the reads,
  except at the last cycle of read 2.
- The index has no genome decoys, because a decoy-aware index does not fit in the 15 GB of RAM of the machine used.
- For DESeq2 use `data/txi_gene.rds` (`DESeqDataSetFromTximport`), not a rounded copy of `results/counts_gene.tsv`
  (its values are estimated, non-integer counts).
- SRR33247678 (saline) has almost no *Xist* and no *Ddx3y* or *Eif2s3y* counts (probable XO female). It is processed
  here, but excluded from the downstream differential expression.

## Running

```bash
conda activate genomic-variants      # Snakemake 9
export DATA=/path/to/large/files
cd bulk-rna-seq/raw_reads_processing
snakemake -n --use-conda             # dry-run
snakemake --use-conda --cores 8 --resources download=3 scratch_dump=1
```

## Data and citation

The analysis uses the public dataset [GSE295281](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE295281)
from NCBI GEO (PMID 41519984). Please cite the original authors when using these data.
