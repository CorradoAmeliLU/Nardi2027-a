# ==============================================================================
# Cortical proteomics after aircraft noise exposure (Figure 6 of the manuscript)
#
# Input : directLFQ protein-group intensities (Spectronaut 20, Astral DIA),
#         sample sheet (SDRF), UniProt ID mapping, MSigDB Hallmark + Reactome
# Steps : 1) quality filtering   2) differential abundance (proDA)
#         3) preranked gene set enrichment (fgsea)   4) Figure 6
#
# Run from the folder that contains Data/ :  Rscript MS4_Proteomics_Analysis.R
# Outputs are written to Results/ and Results/Figures/
#
# The proteomics cohort contains five groups (control, 4 d, 1 w, 2 w, 4 w of
# noise; 5 animals each, 2 technical replicates). The groups are processed and
# modelled together; the 4-day and the 28-day (4-week) contrasts versus control
# are reported in the manuscript.
# ==============================================================================

set.seed(111)

# ================================= LIBRARIES ==================================

library(tidyverse)
library(openxlsx)
library(proDA)
library(fgsea)
library(ggh4x)
library(ragg)
library(scales)

# ================================ PARAMETERS ==================================

input_file_proteomics <-
  "./Data/Proteomics/P03_directLFQ_unfiltered_corrected.tsv"

input_file_SampleInfo <-
  "./Data/Proteomics/P03_sdrf_metadata.tsv"

input_file_GeneSymbolMapping <-
  "./Data/Proteomics/idmapping_2025_08_26_v20.tsv"

# proDA result table of the manuscript (all contrasts versus control)
input_file_proDA <-
  "./Data/Proteomics/DiffExpr_ProDA_v20_Br.xlsx"

# fgsea results of the manuscript (fgsea p values and NES are permutation based,
# so these stored tables are the inputs of record for the figure)
input_file_enrichment <-
  c(Protein_4D = "./Data/Enrichment/MSIG_REACTOME_Br_No_4D.xlsx",
    Protein_4W = "./Data/Enrichment/MSIG_REACTOME_Br_No_4w.xlsx")

# MSigDB release 2024.1.Hs (human gene sets) converted to mouse orthologs
# with msigdbr; Hallmark + Reactome
input_file_GeneSets <-
  "./Data/GeneSets/pathway_database.rds"

res_folder <- "./Results/"
fig_folder <- "./Results/Figures/"

# TRUE refits proDA (about 25 min) and compares it with the stored table
recompute_proDA = FALSE

# TRUE recomputes the fgsea tables and compares them with the stored tables
recompute_enrichment = FALSE

# Mean coefficient of variation between technical replicates above which a
# protein group is removed
cv_threshold = 0.3

dir.create(res_folder, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_folder, showWarnings = FALSE, recursive = TRUE)

options(width = 200)

# ================================ PROTEOMICS ==================================

# ---- Importing data ----

P_raw = read.csv(input_file_proteomics, sep = "\t") %>%
  pivot_longer(cols = 2:51,
               names_to = "Sample",
               values_to = "n")

colnames(P_raw)[1] = "protein"

P_raw = P_raw %>%
  separate(Sample, into = c("Sample", "Replicate"), sep = "_") %>%
  mutate(Replicate = as.numeric(Replicate)) %>%
  mutate(Sample = paste0(Sample, "_", Replicate)) %>%
  select(-Replicate)

cat("\nProtein groups in the directLFQ report:", n_distinct(P_raw$protein), "\n")

# ---- Assigning metadata ----

SampleInfo = read.csv(input_file_SampleInfo, sep = "\t")
SampleInfo$SampleReplicate = paste(SampleInfo$source.name,
                                   SampleInfo$comment.technical.replicate.,
                                   sep = "_")

P_raw$Condition = SampleInfo$characteristics.disease.[match(P_raw$Sample, SampleInfo$SampleReplicate)]

P_raw = P_raw %>%
  separate(Sample, into = c("Sample", "Replicate"), sep = "_")

# zero intensities are missing values
P_raw$n[P_raw$n == 0] = NA

P_raw$Condition = str_replace(P_raw$Condition, pattern = "4d Noise", replacement = "4D")
P_raw$Condition = str_replace(P_raw$Condition, pattern = "1 week Noise", replacement = "1W")
P_raw$Condition = str_replace(P_raw$Condition, pattern = "2 week Noise", replacement = "2W")
P_raw$Condition = str_replace(P_raw$Condition, pattern = "4 week Noise", replacement = "4W")

# ---- Mean CV between technical replicates, per protein group ----

P_CoV = P_raw %>%
  group_by(protein, Sample, Condition) %>%
  summarise(
    cv_n = ifelse(sum(!is.na(n)) > 1, sd(n, na.rm = TRUE) / mean(n, na.rm = TRUE), NA_real_),
    .groups = "drop"
  ) %>%
  group_by(protein) %>%
  summarise(
    mean_cv = mean(cv_n, na.rm = TRUE),
    .groups = "drop"
  )

# ---- Removing protein groups with high technical variation ----

to_remove = P_CoV %>% filter(mean_cv > cv_threshold) %>% pull(protein)

P_raw = P_raw %>% filter(!protein %in% to_remove)

cat("Removed", length(to_remove), "protein groups due to high replicate CV\n")

# ---- Averaging technical replicates ----
#(one numeric value and one NA: the numeric value is kept)

P = P_raw %>%
  group_by(protein, Sample, Condition) %>%
  summarise(n = if (all(is.na(n))) {
    NA_real_
  } else if (any(is.na(n))) {
    n[!is.na(n)][1]
  } else {
    mean(n)
  }, .groups = "drop")

# ---- Removing protein groups with too many missing values ----
#(removed if >= 30% of the values are missing in every group)

P_missing = P %>%
  group_by(protein, Condition) %>%
  summarise(na_prop = mean(is.na(n)), .groups = "drop") %>%
  group_by(protein) %>%
  summarise(remove = all(na_prop >= 0.3), .groups = "drop")

cat("Removed", sum(P_missing$remove), "protein groups due to >= 30% missing values in all groups\n")

P = P %>%
  left_join(P_missing, by = "protein") %>%
  filter(!remove) %>%
  select(-remove)

# ---- Pivoting data ----

P_spread = P %>% pivot_wider(names_from = protein, values_from = n)

protein_idxs = 3:ncol(P_spread)

cat("Protein groups analysed:", length(protein_idxs), "\n")

# ---- Gene symbol mapping ----
#(UniProt accessions of a protein group are mapped one by one and joined by
#";"; accessions without a gene name keep the accession as identifier)

ProteinToGene = read.csv(input_file_GeneSymbolMapping, sep = "\t")
protein_to_gene = setNames(ProteinToGene$To, ProteinToGene$From)

gene_map = tibble(name = colnames(P_spread)[protein_idxs]) %>%
  mutate(protein_id = name) %>%
  separate_rows(protein_id, sep = ";") %>%
  mutate(gene = unname(protein_to_gene[protein_id]),
         gene = ifelse(is.na(gene), protein_id, gene)) %>%
  group_by(name) %>%
  summarise(GeneSymbol = paste(gene, collapse = ";"),
            .groups = "drop")

# ---- Differential abundance with proDA ----
#(log2 intensities, median normalisation, one model on all groups, Wald test of
#each exposure group versus control, BH correction within each contrast)

expr_matrix = P_spread %>%
  select(-Condition, -Sample) %>%
  as.matrix() %>%
  t() %>%
  log2()

expr_matrix = expr_matrix[which(rowSums(is.na(expr_matrix)) != dim(expr_matrix)[2]), ]

expr_matrix = proDA::median_normalization(expr_matrix)

colnames(expr_matrix) = P_spread$Sample

sample_info = P_spread %>%
  select(Condition)

sample_info$Condition = factor(sample_info$Condition,
                               levels = c("Control", "4D", "1W", "2W", "4W"))

# proDA results of the manuscript

DAPS = read.xlsx(input_file_proDA)

stopifnot(setequal(DAPS$name, rownames(expr_matrix)))

if (recompute_proDA) {

  fit = proDA(
    data = expr_matrix,
    design = ~ Condition,
    col_data = sample_info,
    reference_level = "Control"
  )

  DEG_4D = test_diff(fit, "Condition4D")
  DEG_4D$ident.1 = "4D"
  DEG_4D$ident.2 = "Control"

  DEG_1W = test_diff(fit, "Condition1W")
  DEG_1W$ident.1 = "1W"
  DEG_1W$ident.2 = "Control"

  DEG_2W = test_diff(fit, "Condition2W")
  DEG_2W$ident.1 = "2W"
  DEG_2W$ident.2 = "Control"

  DEG_4W = test_diff(fit, "Condition4W")
  DEG_4W$ident.1 = "4W"
  DEG_4W$ident.2 = "Control"

  DAPS_new = rbind(DEG_4D, DEG_1W, DEG_2W, DEG_4W) %>%
    left_join(gene_map, by = "name") %>%
    arrange(adj_pval)

  write.xlsx(DAPS_new, file = paste0(res_folder, "Proteomics_DiffExpr_ProDA_Cortex_recomputed.xlsx"))

  cmp = inner_join(DAPS, DAPS_new, by = c("name", "ident.1"), suffix = c("", "_new"))

  cat(sprintf("\nproDA refit vs stored table: max |d log2 diff| %.3g; |d p| > 1e-4 for %d of %d tests; median |d p| %.2g\n",
              max(abs(cmp$diff - cmp$diff_new)), sum(abs(cmp$pval - cmp$pval_new) > 1e-4),
              nrow(cmp), median(abs(cmp$pval - cmp$pval_new))))
}

# ============================ GENE SET ENRICHMENT =============================

# ---- Gene sets (MSigDB Hallmark + Reactome, mouse symbols, 15-500 genes) ----

msig_combined = readRDS(input_file_GeneSets) %>%
  filter(gs_collection == "H" | gs_subcollection == "CP:REACTOME") %>%
  select(gs_name, gene_symbol)

msig_sets = msig_combined %>%
  group_by(gs_name) %>%
  summarise(genes = list(unique(gene_symbol)), .groups = "drop") %>%
  mutate(size = lengths(genes)) %>%
  filter(size >= 15, size <= 500)

msig_all = setNames(msig_sets$genes, msig_sets$gs_name)

cat("\nGene sets with 15-500 genes:", length(msig_all), "\n")

# ---- Optional: recompute enrichment ----
#(proteins ranked by the proDA t statistic of the 4D or 4W contrast versus
#control; duplicated symbols keep the entry with the largest |t|)

if (recompute_enrichment) {

  dir.create(paste0(res_folder, "Enrichment_recomputed"), showWarnings = FALSE)

  for (an in names(input_file_enrichment)) {

    ranks_tbl = DAPS %>%
      filter(ident.1 == sub("Protein_", "", an), !is.na(GeneSymbol), !is.na(t_statistic)) %>%
      transmute(gene_symbol = GeneSymbol, t = t_statistic) %>%
      group_by(gene_symbol) %>%
      slice_max(abs(t), n = 1, with_ties = FALSE) %>%
      ungroup() %>%
      arrange(desc(t))

    ranks = setNames(ranks_tbl$t, ranks_tbl$gene_symbol)

    res = fgsea(pathways = msig_all, stats = ranks) %>%
      as_tibble() %>%
      arrange(padj, desc(abs(NES)))

    write.xlsx(res, paste0(res_folder, "Enrichment_recomputed/", an, ".xlsx"))

    frozen = read.xlsx(input_file_enrichment[an]) %>%
      inner_join(res %>% select(pathway, NES_new = NES, padj_new = padj), by = "pathway")

    cat(sprintf("%s: %d gene sets tested (stored %d); %d shared; max |dNES| %.3f; FDR<0.05 agreement %d / %d\n",
                an, nrow(res), nrow(read.xlsx(input_file_enrichment[an])), nrow(frozen),
                max(abs(frozen$NES - frozen$NES_new)),
                sum((frozen$padj < 0.05) == (frozen$padj_new < 0.05)), nrow(frozen)))
  }
}

# ---- Load enrichment results of the manuscript ----

E_p4d = read.xlsx(input_file_enrichment["Protein_4D"])
E_p4w = read.xlsx(input_file_enrichment["Protein_4W"])

# ============================= FIGURE 6 (PLOT) ================================

# ---- Style ----

fig_width_mm  = 150
fig_height_mm = 104

col_nes_low  = "#008585"
col_nes_mid  = "#fbf2c4"
col_nes_high = "#c7522a"

nes_limits = c(-3.5, 3.5)
nlp_cap    = 15
nlp_breaks = c(2, 5, 10, 15)
size_range = c(1.2, 5.2)

fdr_levels = c("FDR < 0.05", "FDR ≥ 0.05")

theme_panel = theme_classic(base_size = 9) +
  theme(
    plot.margin = margin(t = 3, r = 4, b = 2, l = 3, unit = "mm"),
    axis.text = element_text(colour = "black"),
    strip.background = element_blank(),
    strip.text = element_text(size = 7.5, face = "bold"),
    strip.text.y.left = element_text(angle = 0, hjust = 1),
    strip.placement = "outside",
    legend.key.size = unit(3.5, "mm"),
    legend.title = element_text(size = 8),
    legend.text = element_text(size = 7.5)
  )

# ---- Gene sets shown (selected post hoc, see Methods) ----

A_spec = tribble(
  ~category, ~pathway, ~label,
  "Synaptic", "REACTOME_TRANSMISSION_ACROSS_CHEMICAL_SYNAPSES", "Transmission across chemical synapses (R)",
  "Synaptic", "REACTOME_NEURONAL_SYSTEM", "Neuronal system (R)",
  "Synaptic", "REACTOME_ACTIVATION_OF_NMDA_RECEPTORS_AND_POSTSYNAPTIC_EVENTS", "NMDA receptor activation & postsynaptic events (R)",
  "Synaptic", "REACTOME_ACTIVATION_OF_AMPK_DOWNSTREAM_OF_NMDARS", "AMPK activation downstream of NMDARs (R)",
  "Connectivity", "REACTOME_L1CAM_INTERACTIONS", "L1CAM interactions (R)",
  "Connectivity", "REACTOME_SEMAPHORIN_INTERACTIONS", "Semaphorin interactions (R)",
  "Proteostasis", "REACTOME_AUTOPHAGY", "Autophagy (R)",
  "Proteostasis", "REACTOME_PINK1_PRKN_MEDIATED_MITOPHAGY", "PINK1/PRKN-mediated mitophagy (R)",
  "Proteostasis", "REACTOME_MITOCHONDRIAL_TRANSLATION", "Mitochondrial translation (R)",
  "Inflammation\n& redox", "HALLMARK_INTERFERON_GAMMA_RESPONSE", "Interferon-γ response (H)",
  "Inflammation\n& redox", "HALLMARK_TNFA_SIGNALING_VIA_NFKB", "TNFα signaling via NF-κB (H)",
  "Inflammation\n& redox", "REACTOME_KEAP1_NFE2L2_PATHWAY", "KEAP1–NFE2L2 pathway (R)",
  "Inflammation\n& redox", "HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY", "Reactive oxygen species pathway (H)"
)

# (the chronic exposure is called "28 days" throughout the manuscript)

assay_levels = c("Protein 4 d", "Protein 28 d")
assay_strips = c(`Protein 4 d` = "Protein\n4 days", `Protein 28 d` = "Protein\n28 days")

A_file = bind_rows(
  E_p4d %>% mutate(assay = "Protein 4 d"),
  E_p4w %>% mutate(assay = "Protein 28 d")
) %>% select(assay, pathway, NES, padj, size)

A_dat = A_spec %>%
  crossing(assay = assay_levels) %>%
  left_join(A_file, by = c("assay", "pathway"))

stopifnot(!any(is.na(A_dat$NES)))

A_dat = A_dat %>%
  mutate(nlp = -log10(padj),
         fdr = factor(ifelse(padj < 0.05, fdr_levels[1], fdr_levels[2]), levels = fdr_levels),
         assay = factor(assay, levels = assay_levels),
         category = factor(category, levels = unique(A_spec$category)),
         label = factor(label, levels = rev(A_spec$label)))

# ---- Plot: filled bubbles FDR < 0.05 (NES as fill); hollow bubbles FDR >= 0.05
#(NES as rim colour); size = -log10(FDR), capped at 15 ----

panel_omics = ggplot(A_dat, aes(x = NES, y = label)) +
  geom_vline(xintercept = 0, colour = "grey55", linewidth = 0.3, linetype = "dashed") +
  geom_point(data = filter(A_dat, padj < 0.05),
             aes(size = pmin(nlp, nlp_cap), fill = NES, shape = fdr),
             colour = "grey20", stroke = 0.3) +
  geom_point(data = filter(A_dat, padj >= 0.05),
             aes(size = pmin(nlp, nlp_cap), colour = NES, shape = fdr),
             fill = "white", stroke = 1.0) +
  scale_fill_gradient2(low = col_nes_low, mid = col_nes_mid, high = col_nes_high,
                       midpoint = 0, limits = nes_limits, oob = squish,
                       breaks = c(-3, 0, 3), name = "NES") +
  scale_colour_gradient2(low = col_nes_low, mid = col_nes_mid, high = col_nes_high,
                         midpoint = 0, limits = nes_limits, oob = squish,
                         guide = "none") +
  scale_size(range = size_range, limits = c(0, nlp_cap), breaks = nlp_breaks,
             labels = c(head(nlp_breaks, -1), paste0("≥", nlp_cap)),
             name = expression(-log[10] * "(FDR)")) +
  scale_shape_manual(values = setNames(c(21, 21), fdr_levels), drop = FALSE,
                     name = NULL) +
  guides(
    fill = guide_colourbar(order = 1, direction = "horizontal",
                           barwidth = unit(16, "mm"), barheight = unit(2.5, "mm"),
                           title.vjust = 0.9),
    size = guide_legend(order = 2, override.aes = list(shape = 21, fill = "grey70",
                                                       colour = "grey20", stroke = 0.3)),
    shape = guide_legend(order = 3, override.aes = list(
      size = 3, fill = c("grey55", "white"), colour = c("grey20", "grey40"),
      stroke = c(0.3, 1.0)))
  ) +
  scale_x_continuous(limits = nes_limits, breaks = seq(-3, 3, 1.5),
                     labels = c("-3", "", "0", "", "3")) +
  scale_y_discrete(position = "right") +
  facet_nested(category ~ assay, scales = "free_y", space = "free_y", switch = "y",
               labeller = labeller(assay = assay_strips),
               nest_line = element_line(colour = "grey30", linewidth = 0.4)) +
  coord_cartesian(clip = "off") +
  labs(x = "NES (noise vs control)", y = NULL) +
  theme_panel +
  theme(
    legend.box = "vertical",
    legend.box.just = "left",
    legend.spacing.x = unit(1.5, "mm"),
    legend.spacing.y = unit(0.5, "mm"),
    legend.margin = margin(0, 2, 0, 0, unit = "mm"),
    panel.grid.major.y = element_line(colour = "grey93", linewidth = 0.3),
    axis.text.y.right = element_text(size = 6.8, hjust = 0),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    strip.text.x = element_text(size = 7.5, face = "bold"),
    strip.text.y.left = element_text(size = 7.5, face = "bold", angle = 0, hjust = 1),
    panel.spacing.x = unit(2.5, "mm"),
    panel.spacing.y = unit(2.0, "mm"),
    panel.border = element_rect(colour = "grey80", fill = NA, linewidth = 0.3),
    legend.position = "right",
    legend.justification = c(0, 0.5),
    legend.box.margin = margin(0, 0, 0, 4, unit = "mm")
  )

ggsave(paste0(fig_folder, "Figure_Omics.pdf"), panel_omics,
       width = fig_width_mm / 25.4, height = fig_height_mm / 25.4, units = "in",
       device = cairo_pdf, bg = "white", limitsize = FALSE)
ggsave(paste0(fig_folder, "Figure_Omics.png"), panel_omics,
       width = fig_width_mm / 25.4, height = fig_height_mm / 25.4, units = "in",
       dpi = 600, device = ragg::agg_png, bg = "white", limitsize = FALSE)

# ---- Plotted values ----

wb = createWorkbook()

addWorksheet(wb, "A_pathways")
writeData(wb, "A_pathways", A_dat %>%
            arrange(category, desc(label), assay) %>%
            transmute(category = str_replace_all(category, "\n", " "), pathway,
                      label = as.character(label), assay = as.character(assay),
                      NES, FDR = padj, size, neg_log10_FDR = nlp))

saveWorkbook(wb, paste0(res_folder, "Figure_Omics_plotted_values.xlsx"), overwrite = TRUE)

# ---- Session information ----

writeLines(capture.output(sessionInfo()), paste0(res_folder, "sessionInfo_MS4_Proteomics.txt"))

cat("\nAll outputs written to:", normalizePath(res_folder), "\n")
