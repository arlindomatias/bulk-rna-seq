#!/bin/bash
# Dry-run every project (read-only: -n only)
OUT=audit/2026-12-14/agents/reproducibility-checker
R=.
for p in raw_reads_processing bulk_rna_seq_tximport analysis_from_geo_data/GSE178812 analysis_from_geo_data/GSE236404 analysis_from_geo_data/GSE267844 analysis_from_geo_data/GSE325554 analysis_from_geo_data/GSE216146 meta_analysis; do
  name=$(basename $p)
  cd $R/$p || continue
  {
    echo "### default triggers"
    conda run -n genomic-variants snakemake -n --use-conda 2>&1
    echo "### --rerun-triggers mtime"
    conda run -n genomic-variants snakemake -n --use-conda --rerun-triggers mtime 2>&1
  } > $OUT/dryrun_${name}.txt
done
echo done > $OUT/dryrun.done
