library(pheatmap)
library(ggplot2)
library(tidyverse)
library(xlsx)
library(scales)

#### Fig.1
dat <- read.xlsx("total.static_GCF_016772045.2_ARS-UI_Ramb_v3.0_genomic.fna.xlsx",sheetIndex = 1)
plot_data <- dat %>%
  transmute(
    sample_id = sample_id,
    `Reads (10^7)` = clean_reads / 10000000,        
    `Yield (Gb)`   = clean_bases / 1000000000,       
    `Depth (X)`    = AverageDepth,      
    `GC (%)`       = clean_gc...,
    `Q20 (%)`      = clean_q20_percent...,
    `Q30 (%)`      = clean_q30_percent...
  ) %>%
  gather(key = "Metric", value = "Value", -sample_id)
  
metric_order <- c("Reads (10^7)", "Yield (Gb)", "Depth (X)", "GC (%)", "Q20 (%)", "Q30 (%)")
plot_data$Metric <- factor(plot_data$Metric, levels = metric_order)
my_colors <- c(
  "Reads (10^7)" = "#ff6f3c", 
  "Yield (Gb)"   = "#ffb938", 
  "Depth (X)"    = "#a100ff", 
  "GC (%)"       = "#4deeea", 
  "Q20 (%)"      = "#00b159", 
  "Q30 (%)"      = "#00aedb"
)

p_qc <- ggplot(plot_data, aes(x = Metric, y = Value, color = Metric, fill = Metric)) +
  geom_jitter(width = 0.25, alpha = 0.6, size = 2, shape = 21, stroke = 0.4, fill = "white") +
  geom_boxplot(
    width = 0.4, 
    alpha = 0.4, 
    outlier.shape = NA,       
    color = "black",        
    size = 0.6,
    errorbar.draw = TRUE  
  ) +
  theme_classic() +
  scale_color_manual(values = my_colors) +
  scale_fill_manual(values = my_colors) +
  labs(
    title = paste0("Statistics of sequencing data (n=", length(unique(dat$sample_id)), ")"),
    x = NULL,  
    y = NULL    
  ) +
  
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5, margin = margin(b = 15)),
    legend.position = "none",
    axis.text.x = element_text(size = 11, color = "black", face = "bold"),
    axis.text.y = element_text(size = 10, color = "black"),
    axis.ticks = element_line(color = "black", size = 0.5),
    panel.spacing = unit(0.5, "lines"), 
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, size = 0.8) 
  )
ggsave("sequencing_qc_boxplot.pdf", plot = p_qc, width = 11, height = 3.5)


#### Fig.2
#SNP
df <- data.frame(
  Position = c("Intronic", "Exonic", "UTR3", "UTR5", "Upstream", "Downstream", "Intergenic"),
  Number   = c(17723787, 922940, 517995, 374967, 333256, 362554, 25321103)
)
#INDEL
df <- data.frame(
  Position = c("Intergenic", "Intronic", "Exonic", "UTR3", "Downstream", "Upstream", "UTR5"),
  Number = c(4768980, 3497837, 133923, 128488, 84457, 81225, 81207)
)
df <- df %>%
  arrange(desc(Number)) %>%
  mutate(
    Fraction   = Number / sum(Number),
    Position   = factor(Position, levels = Position),
    legend_lab = paste0(Position, "  ",
                        percent(Fraction, accuracy = 0.1),
                        " (", comma(Number), ")")
  )
cols <- c(
  "Intergenic" = "#2F5597", 
  "Intronic"   = "#8FAADC", 
  "Exonic"     = "#C55A11", 
  "UTR3"       = "#F4B183", 
  "UTR5"       = "#FFD966", 
  "Upstream"   = "#A5A5A5", 
  "Downstream" = "#D9D9D9"  
)

p_donut <- ggplot(df, aes(x = 2, y = Fraction, fill = Position)) +
  geom_col(width = 0.9, color = "white", linewidth = 1) +
  coord_polar(theta = "y") +
  xlim(0.6, 2.5) +
  scale_fill_manual(
    values = cols,
    labels = df$legend_lab,
    guide = guide_legend(title = "Genomic position")
  ) +
  annotate(
    "text",
    x = 0, y = 0,
    label = paste0("Total SNPs\n", comma(sum(df$Number))),
    size = 5.5,
    fontface = "bold",
    lineheight = 1.1
  ) +
  labs(title = "Genomic distribution of SNPs") +
  theme_void(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    legend.title = element_text(face = "bold", size = 12),
    legend.text = element_text(size = 10),
    legend.position = "right",
    plot.margin = margin(10, 20, 10, 10)
  )
ggsave("Indel_Position.pdf", plot = p_donut, width = 7, height = 5)

#### Fig.3
snp <- read.table("SNP.filter.genotype.matrix.txt",header = TRUE )
result <- data.frame(
  N_00 = apply(snp, 1, function(x) sum(x == "0|0")),
  N_01 = apply(snp, 1, function(x) sum(x == "0|1")),
  N_11 = apply(snp, 1, function(x) sum(x == "1|1")),
  N_missing = apply(snp, 1, function(x) sum(x == ".|."))
)
result$N_called <- result$N_00 + result$N_01 + result$N_11 ## no-missing samples
result$Freq_00 <- result$N_00 / result$N_called
result$Freq_01 <- result$N_01 / result$N_called
result$Freq_11 <- result$N_11 / result$N_called
#ALT allele frequency
result$ALT_AF <- (result$N_01 + 2 * result$N_11) / (2 * result$N_called)
result[, c("Freq_00", "Freq_01", "Freq_11", "ALT_AF")] <-
  round(result[, c("Freq_00", "Freq_01", "Freq_11", "ALT_AF")], 4)
write.table(result, file = "R_genotype_frequency.txt", sep = "\t", quote = FALSE,row.names = FALSE)

p <- ggplot(result, aes(x = ALT_AF)) +
  geom_histogram(
    aes(y = after_stat(density)),
    bins = 40,
    fill = "#A6CEE3",
    color = "white",
    linewidth = 0.3
  ) +
  geom_density(
    linewidth = 1.1,
    color = "black"
  ) +
  scale_x_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.1)
  ) +
  labs(
    title = "Distribution of ALT allele frequency",
    x = "ALT allele frequency",
    y = "Density"
  ) +
  theme_bw(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    panel.grid.minor = element_blank()
  )
ggsave("ALT_AF_distribution.pdf", p, width = 7, height = 5)

#### Fig.4
pi <- read.table("90sheep.windowed.pi", header = TRUE, stringsAsFactors = FALSE)
df <- pi
df <- df[!grepl("^NW", df$CHROM), ]
df <- df[!df$CHROM %in% c("NC_001941.1"),] 
df$BP <- (df$BIN_START + df$BIN_END) / 2

data_cum <- df %>% 
  group_by(CHROM) %>% 
  summarise(chrom_len = max(BP)) %>% 
  mutate(tot = cumsum(as.numeric(chrom_len)) - chrom_len) %>% 
  select(-chrom_len) %>% 
  left_join(df, ., by = c("CHROM" = "CHROM")) %>% 
  arrange(CHROM, BP) %>% 
  mutate(BP_cum = BP + tot)

axis_df <- data_cum %>% 
  group_by(CHROM) %>% 
  summarize(center = (max(BP_cum) + min(BP_cum)) / 2)

p_genome <- ggplot(data_cum, aes(x = BP_cum, y = PI, color = CHROM)) +
  geom_point(alpha = 0.6, size = 1) +
  scale_color_manual(values = rep(c("#1f77b4", "#aec7e8"), length(unique(df$CHROM)))) +
  geom_smooth(aes(group = 1), method = "gam", formula = y ~ s(x, bs = "cs", k = 100), color = "#e31a1c", se = FALSE, size = 1) +
  theme_classic() +
  scale_x_continuous(label = axis_df$CHROM, breaks = axis_df$center) +
  labs(x = "Chromosome", y = "Nucleotide Diversity (π)", title = "Genome-wide Nucleotide Diversity Profile") +
  theme(
    legend.position = "none", 
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8, color = "black"), 
    axis.text.y = element_text(size = 11, color = "black"),
    axis.title = element_text(size = 13, face = "bold")
  )
print(p_genome)
ggsave("pi_genome_wide.pdf", plot = p_genome, width = 14, height = 5)

#### Fig.5a
kin_matrix <- as.matrix(read.table("gemma.cXX.txt", header = FALSE))
fam_info <- read.table("90sheep.fam", header = FALSE, stringsAsFactors = FALSE)
sample_ids <- fam_info$V2 
rownames(kin_matrix) <- sample_ids
colnames(kin_matrix) <- sample_ids

pheatmap(
  kin_matrix,
  filename = paste0("/opt/synData2/xlliang/2026/ScientificData/Joint_VCF/kinship/kinship.heatmap.pdf"),
  #annotation_col = sample_groups,     
  #annotation_row = sample_groups,     
  treeheight_col = 0,    
  #annotation_names_row = FALSE, 
  border=FALSE,
  show_rownames = TRUE,               
  show_colnames = FALSE,             
  clustering_method = "average",       
  color = colorRampPalette(c("#8ecae6", "#ffeda0", "#feb24c", "#f03b20"))(100),
  main = "Genomic Kinship Matrix (GEMMA)"
)

#### Fig.5b
kin_vector <- kin_matrix[lower.tri(kin_matrix, diag = FALSE)]
q90 <- round(quantile(kin_vector, 0.90), 3)
q95 <- round(quantile(kin_vector, 0.95), 3)
plot_data <- data.frame(Kinship = kin_vector)
hist_info <- hist(kin_vector, plot = FALSE, breaks = 60)
max_freq <- max(hist_info$counts)
p <- ggplot(plot_data, aes(x = Kinship)) +
  geom_histogram(bins = 60, fill = "#8ecae6", color = "black", size = 0.4, closed = "left") +
  theme_classic() +
  labs(
    x = "Kinship",
    y = "Frequency"
  ) +
  annotate("text", x = 0.03, y = max_freq * 0.45, label = paste0("90% < ", q90), hjust = 0, size = 4.5, fontface = "plain") +
  annotate("text", x = 0.03, y = max_freq * 0.35, label = paste0("95% < ", q95), hjust = 0, size = 4.5, fontface = "plain") +
  theme(
    axis.title.x = element_text(size = 14, margin = margin(t = 10)),
    axis.title.y = element_text(size = 14, margin = margin(r = 10)),
    axis.text = element_text(size = 12, color = "black"),
    axis.tick.length = unit(0.2, "cm")
  )
ggsave("90sheep_kinship_histogram.pdf", plot = p, width = 5.5, height = 5.5)
