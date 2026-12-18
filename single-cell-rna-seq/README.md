# Single-cell RNA-seq analyses

Scanpy-based single-cell RNA-seq analyses of public GEO datasets on chemotherapy-induced
changes in the mouse nervous system. Each project lives in its own folder with its own
notebooks, configuration and README.

| Folder | Dataset | What it does | Status |
|---|---|---|---|
| [`single_cell_notebook/`](single_cell_notebook) | [GSE216146](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE216146) | Cisplatin vs control mouse brain: QC, Harmony integration, CellTypist annotation, composition, pseudobulk DE, GSEA incl. SenMayo, senescence scores (SenePy, SenMayo), cell-cell communication (LIANA+), pseudotime and RNA velocity of oligodendrocyte maturation | Complete (10 notebooks) |

## Running

Each project is self-contained: its notebooks, helper functions, configuration and conda environments are inside its folder, and its
README explains how to run it. There is no pipeline. Raw data are not versioned: they are read from the folder in the `DATA`
environment variable.

## License

[MIT](../LICENSE)
