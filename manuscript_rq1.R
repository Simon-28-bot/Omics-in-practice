#Initialise packages
library(data.table)
library(DESeq2)
library(dplyr)
library(enrichR)
library(extrafont)
library(fs)
library(ggh4x)
library(ggplot2)
library(ggplotify)
library(ggrepel)
library(ggtext)
library(Hmisc)
library(limma)
library(org.Hs.eg.db)
library(patchwork)
library(pheatmap)
library(RColorBrewer)
library(readxl)
library(Seurat)
library(stringr)
library(svglite)
library(systemfonts)
library(tidyr)
library(tidyverse)
library(eulerr)

#Setting seed and working directory
set.seed(42)
source_folder <- rstudioapi::selectDirectory(caption = "Select source folder")
if (is.na(source_folder)) stop("No folder selected — please re-run and choose a folder.")
setwd(source_folder)

#Creating directories within the current working directory
dir.create("Figures")
dir.create("Figures/Enrichment")
dir.create("Gene_lists")
dir.create("Enrichment")
dir.create("Enrichment/GO_Biological_Process")
dir.create("Enrichment/GO_Cellular_Component")
dir.create("Enrichment/GO_Molecular_Function")
dir.create("Enrichment/KEGG")
dir.create("Enrichment/Reactome_Pathways")



#Research Question 1: PCA####
#Loading the gene-count matrix
data.raw <- fread("Data/rna_results.txt", 
                  sep="\t", 
                  header = T, 
                  data.table = F)
rownames(data.raw) <- data.raw[,1]
data.raw <- data.raw[,-1]

#Computing depth per sample (not required)
data.meta <- data.frame(samples =colnames(data.raw), depth = colSums(data.raw))

#Assign column names ranging from 1-24
colnames(data.raw) <- c('D3_R3','D7_R1','D8_R2', #h = hour; D = day; R = replicate
                        'D4_R3', 'D7_R2', '0h_R2',
                        'D7_R3', 'D8_R1', 'D1_R1',
                        'D3_R1', 'D3_R2', 'D2_R3', 
                        '0h_R3', '6h_R3', 'D1_R2',
                        'D2_R1', 'D4_R2', '6h_R1',
                        'D1_R3', 'D2_R2', 'D4_R1',
                        'D8_R3', '0h_R1', '6h_R2')

#Normalizing using limma-voom
data.norm <- voom(counts = data.raw, 
                  normalize.method="quantile")$E

#Performing PCA
pca <- prcomp(t(data.norm),   #Transpose columns and rows
              center = TRUE,  #Centers the data before applying PCA (subtracts the mean). 
              scale. = FALSE) #No scale can be applied due to a constant/zero column to unit variance
data.pca <- data.frame(pca$x)

#Adding sample labels
data.pca$Sample <- colnames(data.raw)

#Explaining variation  
var_expl <- 100 * pca$sdev^2/sum(pca$sdev^2)

#Visualizing the principal components based on time point
timepoints <- c("0h", "6h", "D1", "D2", "D3", "D4", "D7", "D8")
tint_cols  <- c("#FCC6BB", "#FAA18F", "#F87C63", "#F54927", "#F4320B", "#C82909", "#9C2007", "#701705")
colour_map <- setNames(rep(tint_cols, times = 3), 
                       paste0(rep(timepoints, times = 3), "_R", rep(1:3, each = length(timepoints))))

#Plotting PCA
pca.plot <- ggplot(data.pca, aes(x = PC1, y = PC2)) +
  geom_point(aes(colour = Sample),
             shape = 1,
             stroke = 0.9,
             size = 3) +
  xlab(paste0("PC1 (", round(var_expl[1], 1), "%)")) +
  ylab(paste0("PC2 (", round(var_expl[2], 1), "%)")) +
  geom_text_repel(data = subset(data.pca, grepl("_R1$", Sample)),   # only the R1 samples
                  aes(label = sub("_R1$", "", Sample)),             # "0h_R1" -> "0h"
                  family = "Aptos",
                  box.padding = 0.5,
                  point.padding = 0.3,
                  max.overlaps = Inf) +
  scale_colour_manual(
    values = colour_map,
    breaks = paste0(timepoints, "_R3"),
    labels = timepoints) +
    theme(
    text                   = element_text(family = "Aptos"),
    axis.title.x           = element_markdown(size = 10), #x-axis label size
    axis.title.y           = element_markdown(size = 10), #y-axis label size
    axis.text.y            = element_markdown(size = 10, colour = "black"), #axis tick label size
    axis.text.x            = element_markdown(size = 10), #axis tick label size
    legend.position        = "none",
    #legend.position.inside = c(.88, .1),
    legend.text            = element_markdown(size = 10), #legend text size
    legend.title           = element_blank(),  #legend title size (if any)
    #plot.title             = element_text(face = "bold", hjust = 0.5, size = 21), # plot title size (if any)
    #plot.title.position    = "panel", # Title position (plot vs panel)
    axis.line              = element_line(colour = "black", linewidth = 0.5), #Axis line (if any)
    axis.ticks             = element_line(colour = "black", linewidth = 0.5), #Axis line tick size (if any)
    panel.background       = element_rect(fill = "transparent", colour = NA), #Panel background (if any)
    plot.background        = element_rect(fill = "transparent", colour = NA), #Plot background (if any)
    #panel.grid.major      = element_line(fill_alpha("black", 0.15)),
    legend.background      = element_rect(fill = "transparent", colour = NA), #Legend background (if any)
    legend.key             = element_rect(fill = "transparent", colour = NA)  #Legend background (if any)
  )

#Exporting PCA plot as .svg and .png files
ggsave("Figures/pca_plot.svg", # Make sure to not use \ / : * ? " < > |.
       plot   = pca.plot,
       width  = 10,
       height = 10,
       units  = "cm", 
       dpi = 300)
ggsave("Figures/pca_plot.png", # Make sure to not use \ / : * ? " < > |.
       plot   = pca.plot,
       width  = 10,
       height = 10,
       units  = "cm", 
       dpi = 300)



#Research Question 1: Heatmap####
#Running DESeq2
coldata <- data.frame(condition = factor(c('D3','D7','D8',
                                           'D4','D7','0h',
                                           'D7','D8','D1',
                                           'D3','D3','D2', 
                                           '0h','6h','D1',
                                           'D2','D4','6h',
                                           'D1','D2','D4',
                                           'D8','0h','6h')))
dds <- DESeqDataSetFromMatrix(countData = data.raw, 
                              colData = coldata, 
                              design = ~ condition)
dds <- DESeq(dds)
ntd <- normTransform(dds)
vsd <- vst(dds, blind=FALSE)
rld <- rlog(dds, blind=FALSE)

#Comparing the different time points to 0h
timepoints <- c("6h", "D1", "D2", "D3", "D4", "D7", "D8")
all_res <- do.call(rbind, lapply(timepoints, function(tp) {
  res <- results(dds, contrast = c("condition", tp, "0h"))
  df <- na.omit(as.data.frame(res))
  df$gene <- rownames(df)
  df$comparison <- paste0("0h vs ", tp)
  return(df)
}))
all_res$comparison <- factor(all_res$comparison, levels = paste0("0h vs ", timepoints))

#Converting all Ensembl gene identifiers to official gene symbols
clean_ensg <- sub("\\..*", "", all_res$gene)
symbol_map <- mapIds(org.Hs.eg.db, keys = unique(clean_ensg), column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")
all_res$symbol <- symbol_map[clean_ensg]
all_res$symbol <- ifelse(is.na(all_res$symbol), all_res$gene, all_res$symbol)

#Extracting variance-stabilized normalized counts from your DESeq2 object
vsd_mat <- assay(vst(dds, blind = T))

#Reuse your existing symbol_map from the volcano plot step to name the rows
symbols <- symbol_map[sub("\\..*", "", rownames(vsd_mat))]
rownames(vsd_mat) <- ifelse(is.na(symbols), rownames(vsd_mat), symbols)

#Collect the top 30 DEGs (lowest padj) from each comparison against 0h
top_per_tp <- unlist(lapply(timepoints, function(tp) {
  res_tp <- na.omit(as.data.frame(results(dds, contrast = c("condition", tp, "0h"))))
  res_tp$symbol <- symbol_map[sub("\\..*", "", rownames(res_tp))]
  res_tp$symbol <- ifelse(is.na(res_tp$symbol), rownames(res_tp), res_tp$symbol)
  head(res_tp[order(res_tp$padj), "symbol"], 30)
}))

#Matching against the matrix
present <- intersect(top_per_tp, rownames(vsd_mat))

#Computing row z-scores so each gene is shown relative to its own average
heat_mat <- vsd_mat[present, , drop = FALSE]
heat_z <- t(scale(t(heat_mat)))
heat_z <- heat_z[complete.cases(heat_z), , drop = FALSE]

#Sorting columns chronologically
time_order <- c("0h", "6h", "D1", "D2", "D3", "D4", "D7", "D8")
sample_time <- factor(sub("_.*", "", colnames(heat_z)), levels = time_order)
col_order <- order(sample_time, colnames(heat_z))
heat_z <- heat_z[, col_order]

#Preparing colour-coded time point annotation
ann_col <- data.frame(
  Timepoint = sample_time[col_order],
  row.names = colnames(heat_z))

ann_colors <- list(Timepoint = c("0h" = "#FCC6BB", "6h" = "#FAA18F", "D1" = "#F87C63", "D2" = "#F54927",
                                 "D3" = "#F4320B", "D4" = "#C82909", "D7" = "#9C2007", "D8" = "#701705"))

#Plotting the heatmap
heatmap.plot <- pheatmap(heat_z,
                         color = colorRampPalette(c("#67a9cf", "#f7f7f7", "#ef8a62"))(100), # Blue - White - Red palette
                         breaks = seq(-2, 2, length.out = 101),                             # Centers pure white strictly at 0
                         border_color = NA, 
                         cluster_rows = TRUE,
                         cluster_cols = F,
                         annotation_col = ann_col,
                         annotation_colors = ann_colors,
                         show_colnames = TRUE,
                         #labels_row = custom_row_labels,
                         fontsize_row = 6.5, # Slightly smaller font so 60-80 unique gene names fit cleanly
                         legend_breaks = c(-2, -1, 0, 1, 2),
                         legend_labels = c("-2", "-1", "0", "1", "2"))

#Exporting heatmap as .svg and .png files
ggsave('Figures/heatmap_plot.svg', # Make sure to not use \ / : * ? " < > |.
       plot = heatmap.plot, 
       width = 15, 
       height = 18, 
       units = "cm", 
       dpi = 300)
ggsave('Figures/heatmap_plot.png', # Make sure to not use \ / : * ? " < > |.
       plot = heatmap.plot, 
       width = 15, 
       height = 18, 
       units = "cm", 
       dpi = 300)



#Research Question 1: Enrichr analysis RNA####
enrichment <- c()
enrichment_background <- c()

#Writing differentially expressed genes (log2FC (-)1, adjusted p-value <0.05) to a text-file
for (time in timepoints) {
  
  #Subsetting differentially expressed genes per time point and direction
  intermediate_upregulated <- subset(all_res,
                                     comparison %in% paste0('0h vs ', time) & 
                                       padj < 0.05 & 
                                       log2FoldChange > 1)
  intermediate_downregulated <- subset(all_res,
                                       comparison %in% paste0('0h vs ', time) & 
                                       padj < 0.05 & 
                                       log2FoldChange < -1)
  
  #Specifying file path
  file_path <- paste0('Gene_lists/rq1_diff_expr_enrichment_0h_vs_', time)
  
  #Writing the differentially expressed genes per time point per direction into a text-file
  write_lines(intermediate_upregulated$symbol,
              paste0(file_path, '_up_rna.txt'))
  write_lines(intermediate_downregulated$symbol,
              paste0(file_path, '_down_rna.txt'))
  
  #Copying the file paths into an empty list
  if (!(file_path %in% enrichment)) {
    enrichment <- append(enrichment, paste0(file_path, '_up_rna.txt'))
    enrichment <- append(enrichment, paste0(file_path, '_down_rna.txt'))
    enrichment_background <- append(enrichment_background, paste0('0h vs ', time)) #Twice for both up- and downregulated
    enrichment_background <- append(enrichment_background, paste0('0h vs ', time))
  }
}

#Determine whether a connection to the Enrichr database (Kuleshov et al. 2016) is established
websiteLive <- getOption("enrichR.live")
if (websiteLive) {
  dbs <- listEnrichrDbs()
  listEnrichrSites()
  setEnrichrSite("Enrichr") # Human genes
}

#Specifying pathway analyses
dbs <- c("GO_Molecular_Function_2026", 
         "GO_Cellular_Component_2026", 
         "GO_Biological_Process_2026", 
         "Reactome_Pathways_2024", 
         "KEGG_2026")

#Running Enrichr on differentially expressed genes per time point and direction
for (directory in seq_along(enrichment)) {
  
  #Initialising input and the background specific for the time point (e.g., 0h and 6h)
  input <- readLines(enrichment[directory])
  background <- subset(all_res, comparison %in% enrichment_background[directory])
  background <- background$symbol
  
  #Ensuring that the connection to Enrichr is established
  if (websiteLive) {
    
    #Running Enrichr 
    enriched <- enrichr(input, 
                        dbs, 
                        background = background, 
                        include_overlap = TRUE) #Calculating the annotated genes in each term from GMT files
    
    #Exporting Enrichr results as text files
    printEnrich(enriched,
                prefix = paste0('Enrichment/', 
                                tools::file_path_sans_ext(basename(enrichment[directory])),
                                '_enriched_rna')
    )
  }
}

#Moving files from the 'Enrichment' directory into new subdirectories 
base_dir <- "Enrichment"
categories <- c("GO_Biological_Process",
                "GO_Cellular_Component",
                "GO_Molecular_Function",
                "KEGG",
                "Reactome_Pathways")

for (cat in categories) {
  target_dir <- dir_create(path(base_dir, cat))
  files <- dir_ls(base_dir, type = "file", regexp = cat)
  file_move(files, target_dir)
}

time_points <- c("0h_vs_6h",
                 "0h_vs_D1",
                 "0h_vs_D2",
                 "0h_vs_D3",
                 "0h_vs_D4",
                 "0h_vs_D7",
                 "0h_vs_D8")

#Creating a figure for enriched differentially expressed genes per time point and direction
for (cat in categories) {
  
  dir.create(paste0('Figures/Enrichment/', cat))
  
  #Looping over the different time points
  for (time in time_points) {
    
    #Initialising variable which will hold the file of per time point per direction
    up <- ""
    down <- ""
    
    #Looping over the files per category
    for (file in dir_ls(paste0('Enrichment/', cat))) {
      
      #Appending the file path if coinciding with the time point per direction
      if (grepl(time, file, fixed = TRUE)) {
        if (grepl("up", file, fixed = TRUE)) {
          up <- file
          } else if (grepl("down", file, fixed = TRUE)) {
            down <- file
          }
      }
    }
    #Loading the enrichment files 
    up <- fread(up, sep="\t", header = T, data.table = F) %>%
      #Top ten upregulated genes according to adjusted p-value
      slice_min(order_by = Adjusted.P.value, n = 10, with_ties = FALSE) %>%
      mutate(Direction = "Upregulated")
    
    down <- fread(down, sep="\t", header = T, data.table = F)%>%
      #Top ten downregulated genes according to adjusted p-value
      slice_min(order_by = Adjusted.P.value, n = 10, with_ties = FALSE) %>%
      mutate(Direction = "Downregulated")
    
    #Combining top upregulated and downregulated terms, calculate RichFactor, and create the signed x-axis column
    plot <- bind_rows(up, down) %>%
      separate(Overlap, into = c("hits", "term_size"), 
               sep = "/", 
               convert = TRUE, 
               remove = FALSE) %>%
      mutate(
        RichFactor = hits / term_size, # Fixed lowercase 'term_size'
        Signed_RichFactor = ifelse(Direction == "Downregulated", -RichFactor, RichFactor),
        Term = reorder(Term, Signed_RichFactor)
      )
    
    #Determining the maximum Rich factor
    max_rf <- max(plot$RichFactor, na.rm=T)
    
    #Generating the dotplot
    dotplot <- ggplot(plot, aes(x = Signed_RichFactor, y = Term)) + 
      geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
      geom_hline(yintercept = nrow(down) + 0.5, linetype = "dashed", color = "grey50") +
      geom_point(aes(color = -log10(Adjusted.P.value), size = hits)) +
      scale_x_continuous(limits = c(-max_rf, max_rf)) + # Forces identical scale on negative and positive sides
      scale_color_viridis_c(name = "-log10(Adj. P-value)") +
      scale_size_continuous(range = c(3, 8), name = "Count") +
      guides(color = guide_colorbar(order = 1),
             size  = guide_legend(order = 2)) +
      theme_bw() +
      labs(title = paste0(cat, " (",time, ")"),
           x = "Rich Factor",
           y = NULL) +
      theme(text                   = element_text(family = "Aptos", size = 10, colour = 'black'),
            panel.grid.minor       = element_blank(),
            axis.line              = element_line(colour = "black", linewidth = 0.5), #Axis line (if any)
            axis.ticks             = element_line(colour = "black", linewidth = 0.5), #Axis line tick size (if any)
            panel.background       = element_rect(fill = "transparent", colour = NA), #Panel background (if any)
            plot.background        = element_rect(fill = "transparent", colour = NA), #Plot background (if any)
            panel.grid.major       = element_line(fill_alpha("black", 0.15)),
            plot.title.position    = "panel", # Title position (plot vs panel),
            plot.title             = element_text(hjust = 0.5),
            legend.background      = element_rect(fill = "transparent", colour = NA), #Legend background (if any)
            legend.key             = element_rect(fill = "transparent", colour = NA)  #Legend background (if any)
            )
    
    ggsave(paste0('Figures/Enrichment/', cat, '/', cat, '_',time, '_rna.svg'), # Make sure to not use \ / : * ? " < > |.
           plot = dotplot, 
           width = 27.5, 
           height = 10, 
           units = "cm")
  }
}



#Research Question 1: Enrichr analysis protein####
#Loading protein data and removing the first two rows
protein <- fread("Data/prot_results.txt")
protein <- protein[3:nrow(protein),]

#Transmuting data frame columns
protein <- protein |>
  
  #Renaming columns
  transmute(protein_group = Protein.Group,
            protein_name = Protein.Names,
            gene_symbol = str_trim(Genes),
            protein_description = First.Protein.Description,
            int_DMSO_1,
            int_DMSO_2,
            int_DMSO_3,
            int_DMSO_drug_1,
            int_DMSO_drug_2,
            int_DMSO_drug_3,
            protein_sig_flag = `Student's T-test Significant Drug_DMSO`,
            protein_neglog10p = `-Log Student's T-test p-value Drug_DMSO`,
            protein_q = `Student's T-test q-value Drug_DMSO`,
            protein_log2FC = `Student's T-test Difference Drug_DMSO`,
            protein_t = `Student's T-test Test statistic Drug_DMSO`) |>
  
  #Mutating character columns to numeric columns
  mutate(protein_p = 10^(-as.numeric(gsub(",", ".", protein_neglog10p))),
         protein_q = as.numeric(gsub(",", ".", protein_q)),
         protein_log2FC = as.numeric(gsub(",", ".", protein_log2FC)),
         protein_t = as.numeric(gsub(",", ".", protein_t)))

#Flag ambiguous and duplicate mappings
prot <- protein |>
  mutate(is_ambiguous = str_detect(gene_symbol, '[;,]'),
         is_blank_gene = is.na(gene_symbol) | gene_symbol == '')
prot_one <- prot |>
  filter(!is_ambiguous, !is_blank_gene) |>
  add_count(gene_symbol, name = 'protein_rows_per_gene') |>
  filter(protein_rows_per_gene == 1)

#Subsetting differentially expressed proteins per time point and direction
intermediate_up_prot <- subset(prot_one,
                               protein_p < 0.05 & protein_log2FC > 1)
intermediate_down_prot <- subset(prot_one,
                                 protein_p < 0.05 & protein_log2FC < -1)
prot_background <- prot_one$gene_symbol

#Writing the differentially expressed proteins per direction and background into a text-file
write_lines(intermediate_up_prot$gene_symbol,
            "Gene_lists/rq1_diff_expr_enrichment_up_prot.txt")
write_lines(intermediate_down_prot$gene_symbol,
            "Gene_lists/rq1_diff_expr_enrichment_down_prot.txt")
write_lines(prot_background,
            "Gene_lists/rq1_diff_expr_enrichment_background_prot.txt")

#Ensuring that the connection to Enrichr is established
websiteLive <- getOption("enrichR.live")
if (websiteLive) {
  
  #Running Enrichr 
  enriched_up_prot <- enrichr(intermediate_up_prot$gene_symbol, 
                              dbs, 
                              background = prot_background, 
                              include_overlap = TRUE) #Calculating the annotated genes in each term from GMT files
  
  enriched_down_prot <- enrichr(intermediate_down_prot$gene_symbol, 
                              dbs, 
                              background = prot_background, 
                              include_overlap = TRUE) #Calculating the annotated genes in each term from GMT files
  
  #Exporting Enrichr results as text files
  printEnrich(enriched_up_prot,
              prefix = 'Enrichment/rq1_diff_expr_enrichment_up_enriched_prot')
  
  printEnrich(enriched_down_prot,
              prefix = 'Enrichment/rq1_diff_expr_enrichment_down_enriched_prot')
}

#Moving files from the 'Enrichment' directory into the subdirectories 
base_dir <- "Enrichment"
categories <- c("GO_Biological_Process",
                "GO_Cellular_Component",
                "GO_Molecular_Function",
                "KEGG",
                "Reactome_Pathways")

for (cat in categories) {
  target_dir <- dir_create(path(base_dir, cat))
  files <- dir_ls(base_dir, type = "file", regexp = cat)
  file_move(files, target_dir)
}

#Creating a figure for enriched differentially expressed genes per time point and direction
for (cat in categories) {
  
  dir.create(paste0('Figures/Enrichment/', cat))
  
  #Initialising variable which will hold the file per direction
  up <- ""
  down <- ""
  
  #Looping over the files per category
  for (file in dir_ls(paste0('Enrichment/', cat))) {
    
    #Appending the file path if coinciding with the time point per direction
    if (grepl('prot', file, fixed = TRUE)) {
      if (grepl("up", file, fixed = TRUE)) {
        up <- file
      } else if (grepl("down", file, fixed = TRUE)) {
        down <- file
        }
      }
    }
    #Loading the enrichment files 
    up <- fread(up, sep="\t", header = T, data.table = F) %>%
      #Top ten upregulated genes according to adjusted p-value
      slice_min(order_by = Adjusted.P.value, n = 10, with_ties = FALSE) %>%
      mutate(Direction = "Upregulated")
    
    down <- fread(down, sep="\t", header = T, data.table = F)%>%
      #Top ten downregulated genes according to adjusted p-value
      slice_min(order_by = Adjusted.P.value, n = 10, with_ties = FALSE) %>%
      mutate(Direction = "Downregulated")
    
    #Combining top upregulated and downregulated terms, calculate RichFactor, and create the signed x-axis column
    plot <- bind_rows(up, down) %>%
      separate(Overlap, into = c("hits", "term_size"), 
               sep = "/", 
               convert = TRUE, 
               remove = FALSE) %>%
      mutate(
        RichFactor = hits / term_size, # Fixed lowercase 'term_size'
        Signed_RichFactor = ifelse(Direction == "Downregulated", -RichFactor, RichFactor),
        Term = reorder(Term, Signed_RichFactor)
      )
    
    #Determining the maximum Rich factor
    max_rf <- max(plot$RichFactor, na.rm=T)
    
    #Generating the dotplot
    dotplot <- ggplot(plot, aes(x = Signed_RichFactor, y = Term)) + 
      geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
      geom_hline(yintercept = nrow(down) + 0.5, linetype = "dashed", color = "grey50") +
            geom_point(aes(color = -log10(Adjusted.P.value), size = hits)) +
      scale_x_continuous(limits = c(-max_rf, max_rf)) + # Forces identical scale on negative and positive sides
      scale_color_viridis_c(name = "-log10(Adj. P-value)") +
      scale_size_continuous(range = c(3, 8), name = "Count") +
      guides(color = guide_colorbar(order = 1),
             size  = guide_legend(order = 2)) +
      theme_bw() +
      labs(title = cat,
           x = "Rich Factor",
           y = NULL) +
      theme(text                   = element_text(family = "Aptos", size = 10, colour = 'black'),
            panel.grid.minor       = element_blank(),
            axis.line              = element_line(colour = "black", linewidth = 0.5), #Axis line (if any)
            axis.ticks             = element_line(colour = "black", linewidth = 0.5), #Axis line tick size (if any)
            panel.background       = element_rect(fill = "transparent", colour = NA), #Panel background (if any)
            plot.background        = element_rect(fill = "transparent", colour = NA), #Plot background (if any)
            panel.grid.major       = element_line(fill_alpha("black", 0.15)),
            plot.title.position    = "panel", # Title position (plot vs panel),
            plot.title             = element_text(hjust = 0.5),
            legend.background      = element_rect(fill = "transparent", colour = NA), #Legend background (if any)
            legend.key             = element_rect(fill = "transparent", colour = NA)  #Legend background (if any)
            )
    
    ggsave(paste0('Figures/Enrichment/', cat, '/', cat, '_prot.svg'), # Make sure to not use \ / : * ? " < > |.
           plot = dotplot, 
           width = 27.5, 
           height = 10, 
           units = "cm")
}
