# Cortical proteomics after aircraft noise exposure

Analysis code for the cortical proteomics figure (Figure 6) of the manuscript on aircraft noise exposure and behavior (Nardi, Horta, Bicker, Maier et al.).

`MS4_Proteomics_Analysis.R` reproduces, in one linear script:

1. quality filtering of the directLFQ protein-group matrix (mean CV between technical replicates > 0.30; protein groups with >= 30% missing values in every group),
2. differential abundance with proDA (one model, Wald test of each exposure group versus control, BH correction),
3. preranked gene set enrichment with fgsea (MSigDB 2024.1.Hs Hallmark + Reactome, human sets converted to mouse orthologs with msigdbr, sets of 15-500 genes),
4. Figure 6 (`Results/Figures/Figure_Omics.pdf/.png`) and the plotted values (`Results/Figure_Omics_plotted_values.xlsx`).

## Running

R 4.6.1 with tidyverse, openxlsx, proDA 1.26.0, fgsea 1.38.0, ggh4x 0.3.1, ragg and scales. From the folder containing `Data/`:

```
Rscript MS4_Proteomics_Analysis.R
```

Expected console output: 6,533 protein groups in the report, 113 removed for high replicate CV, 8 removed for missing values, 6,412 analysed, 1,143 gene sets of 15-500 genes.

Two switches at the top of the script:

- `recompute_proDA` refits the proDA model (about 25 min) and compares it with the stored table.
- `recompute_enrichment` recomputes fgsea and compares it with the stored tables. fgsea is permutation based, so NES and FDR vary slightly between runs (maximum |dNES| 0.08, a few gene sets around the FDR 0.05 threshold); the stored tables are the inputs of record for the figure.

The random seed is 111; `Results/sessionInfo_MS4_Proteomics.txt` is written at the end of each run.

## Data

The raw data are not part of this repository and are available from the authors on reasonable request. The script expects:

```
Data/Proteomics/P03_directLFQ_unfiltered_corrected.tsv   directLFQ protein-group intensities
Data/Proteomics/P03_sdrf_metadata.tsv                    sample sheet
Data/Proteomics/idmapping_2025_08_26_v20.tsv             UniProt accession -> gene symbol
Data/Proteomics/DiffExpr_ProDA_v20_Br.xlsx               proDA results (all contrasts versus control)
Data/Enrichment/MSIG_REACTOME_Br_No_4D.xlsx              fgsea results, 4 days versus control
Data/Enrichment/MSIG_REACTOME_Br_No_4w.xlsx              fgsea results, 28 days (4 weeks) versus control
Data/GeneSets/pathway_database.rds                       MSigDB 2024.1.Hs Hallmark/Reactome, mouse symbols
```

## Notes

- The proteomics cohort contains five groups (control and four exposure durations; 5 animals each, 2 technical replicates). They are processed and modelled together; the 4-day and the 28-day (4-week) contrasts are reported.
- The 13 gene sets in Figure 6 were selected post hoc for their relevance to the behavioral and synaptic findings; all gene sets with FDR < 0.05 are given in the supplementary tables.
