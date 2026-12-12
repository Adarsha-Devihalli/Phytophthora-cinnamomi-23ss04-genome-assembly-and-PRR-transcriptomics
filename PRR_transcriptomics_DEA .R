library(DESeq2)


# metadata
meta <- read.table("metadata.txt", header = TRUE, sep = "\t",
                   strip.white = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
colnames(meta) <- trimws(colnames(meta))
rownames(meta) <- meta$SampleID

meta$Species   <- factor(meta$Species)
meta$TimePoint <- factor(meta$TimePoint, levels = c("0_hpi", "6_hpi", "24_hpi", "72_hpi"))
meta$Condition <- factor(meta$Condition,
                         levels = c("Mycelium_T0",
                                    "Fraser_T1", "Fraser_T2", "Fraser_T3",
                                    "Momi_T1",   "Momi_T2",   "Momi_T3",
                                    "Trojan_T1", "Trojan_T2", "Trojan_T3"))
table(meta$Condition)   # 4 per group

# featureCounts output
fc <- read.table("DE_PC_2023.txt", header = TRUE, sep = "\t",
                 comment.char = "#", check.names = FALSE)
lane <- fc[, 7:ncol(fc)]
rownames(lane) <- fc$Geneid
colnames(lane) <- sub("_Pcreads\\.bam$", "", basename(colnames(lane)))   

sample <- sub("_L00[0-9]$", "", colnames(lane))                         
counts <- sapply(split(seq_along(sample), sample),
                 function(i) rowSums(lane[, i, drop = FALSE]))
counts <- counts[, rownames(meta)]            # same order as metadata
storage.mode(counts) <- "integer"
stopifnot(identical(colnames(counts), rownames(meta)), ncol(counts) == 40)
sort(colSums(counts))
data.frame(total = colSums(counts),
           genes_detected = colSums(counts > 0),
           genes_ge10 = colSums(counts >= 10))[order(colSums(counts)), ]


dds <- DESeqDataSetFromMatrix(countData = counts, colData = meta, design = ~ Condition)

# filter by group
keep <- rowSums(counts(dds) >= 10) >= 3
dds <- dds[keep, ]

dds <- estimateSizeFactors(dds, type = "poscounts")  
dds <- DESeq(dds)

vsd <- vst(dds, blind = TRUE)
plotPCA(vsd, intgroup = c("Species", "TimePoint"))

library(ggplot2)

pcaData <- plotPCA(vsd, intgroup = c("Species", "TimePoint"), returnData = TRUE)
percentVar <- round(100 * attr(pcaData, "percentVar"))

ggplot(pcaData, aes(PC1, PC2, colour = Species, shape = TimePoint)) +
  geom_point(size = 4, alpha = 0.85) +
  scale_colour_manual(values = c("Fraser" = "#1b9e77",
                                 "Momi" = "#d95f02",
                                 "Trojan" = "#7570b3",
                                 "Pure_culture" = "#666666")) +
  scale_shape_manual(values = c("0_hpi" = 15,     # square
                                "6_hpi" = 16,     # circle
                                "24_hpi" = 17,    # triangle
                                "72_hpi" = 18)) + # diamond
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  theme_bw(base_size = 14) +
  theme(panel.grid = element_blank())

  contrasts <- list(
  # host vs host at each time point
  c("Momi_T1","Fraser_T1"),  c("Trojan_T1","Fraser_T1"),  c("Trojan_T1","Momi_T1"),
  c("Momi_T2","Fraser_T2"),  c("Trojan_T2","Fraser_T2"),  c("Trojan_T2","Momi_T2"),
  c("Momi_T3","Fraser_T3"),  c("Trojan_T3","Fraser_T3"),  c("Trojan_T3","Momi_T3"),
  # time course within each host
  c("Fraser_T2","Fraser_T1"), c("Fraser_T3","Fraser_T2"),
  c("Momi_T2","Momi_T1"),     c("Momi_T3","Momi_T2"),
  c("Trojan_T2","Trojan_T1"), c("Trojan_T3","Trojan_T2"),
  # infection vs mycelium
  c("Fraser_T1","Mycelium_T0"), c("Fraser_T2","Mycelium_T0"), c("Fraser_T3","Mycelium_T0"),
  c("Momi_T1","Mycelium_T0"),   c("Momi_T2","Mycelium_T0"),   c("Momi_T3","Mycelium_T0"),
  c("Trojan_T1","Mycelium_T0"), c("Trojan_T2","Mycelium_T0"), c("Trojan_T3","Mycelium_T0")
)
dir.create("DEA_results", showWarnings = FALSE)
summary_tab <- data.frame()
padj_cut <- 0.01
lfc_cut  <- 1
install.packages("ashr")
library(ashr)
for (cc in contrasts) {
  name <- paste0(cc[1], "_vs_", cc[2])
  res  <- results(dds, contrast = c("Condition", cc[1], cc[2]), alpha = padj_cut)
  shr  <- lfcShrink(dds, contrast = c("Condition", cc[1], cc[2]), res = res, type = "ashr")
  
  out <- as.data.frame(shr)
  out$stat <- res$stat
  out$gene <- rownames(out)
  write.csv(out, file.path("DEA_results", paste0(name, ".csv")), row.names = FALSE)
  
  sig <- !is.na(out$padj) & out$padj < padj_cut & abs(out$log2FoldChange) >= lfc_cut
  summary_tab <- rbind(summary_tab, data.frame(
    contrast = name,
    up   = sum(sig & out$log2FoldChange > 0),
    down = sum(sig & out$log2FoldChange < 0)))
}

summary_tab
write.csv(summary_tab, "DEA_results/summary_DEG_counts.csv", row.names = FALSE)
