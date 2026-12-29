# Library loading
Sys.setenv(LANG="en")
library(tidyverse)
library(plotly)
library(caret)
library(vegan)
library(heatmaply)
library(dplyr)
library(readr)
library(stringr)
library(tidyr)
library(tibble)
library(ggplot2)
library(ggbeeswarm)
library(pheatmap)
library(grid)
library(microbiome)
library(ape)
library(vegan)
library(useful)
library(kableExtra)
library(ggtree)
library(arrow)
library(yaml)
library(phyloseq)
library(tidytree)
library(microViz)
library(tidyverse)
library(ANCOMBC)
library(DESeq2)
library(eoffice)
library(rhdf5)
library(clusterProfiler)
library(KEGGREST)

#bakground gene
all_pathways <- keggList("pathway")

pathway_info <- data.frame(
  pathway = sub("path:", "", names(all_pathways)),
  name = as.character(all_pathways),
  stringsAsFactors = FALSE
)

pathway2ko <- keggLink("ko", "pathway") 

pathway2ko_df <- data.frame(
  pathway = sub("path:", "", names(pathway2ko)),
  ko = sub("ko:", "", pathway2ko),
  stringsAsFactors = FALSE
)

pathway2ko_df <- subset(pathway2ko_df, grepl("^map", pathway2ko_df$pathway))

merged_df <- left_join(pathway2ko_df, pathway_info, by = "pathway")
merged_df<-merged_df[,-c(1)]
colnames(merged_df) <- c("gene","term")
merged_df <- merged_df[, c("term","gene")]

#use unnorm data and start from here
setwd("C:/Users/rcj140/OneDrive - University of Copenhagen/Chapter3-Clinical trial/5.GM data/")
load("cleandataKO_unnorm.RData")

#phyloseq
metadata <- read.csv(file.path("atlas_zhuqing/metadata.csv"), sep = ";",
                     header = TRUE)
metadata<-metadata[1:160,]

rownames(metadata)<-metadata$sequencing.name

rownames(annot.df3)<-annot.df3$KO

KO = otu_table(as.matrix(filt_ko.df), taxa_are_rows = TRUE)
anno = tax_table(as.matrix(annot.df3))
SAMPLE <- sample_data(metadata)

ps <- phyloseq(KO, anno, SAMPLE)

#deseq2 based on only one diet
ps <- subset_samples(ps, Diet == "NP")

#deseq2 & heatmap
sample_data(ps)$Time <- as.factor(sample_data(ps)$Time)
ps.taxa <- tax_glom(ps, taxrank = 'KO', NArm = FALSE)

# diet comparison
# filter sparse features, with > 90% zeros
ps.taxa.pse.sub <- prune_taxa(rowSums(otu_table(ps.taxa) == 0) < ncol(otu_table(ps.taxa)) * 0.9, ps.taxa)
ps_ds = phyloseq_to_deseq2(ps.taxa.pse.sub, ~ Time)
# use alternative estimator on a condition of "every gene contains a sample with a zero"
ds <- estimateSizeFactors(ps_ds, type="poscounts")
ds = DESeq(ds, test="Wald",fitType="parametric")
alpha = 0.05 
res = results(ds,contrast=c("Time", "After", "Before"),alpha=alpha)
res = res[order(res$padj, na.last=NA), ]
summary(res)
table(res$padj<0.05)

#enrich all the K number found. 
KO_sig = rownames(res[1:47, ])
KO_sig<-str_replace(KO_sig,"ko:","")

x <- enricher(KO_sig, TERM2GENE = merged_df)

library(enrichplot)

dotplot(x)

#divide the analysis into up or down

#up
res = results(ds,contrast=c("Time", "After", "Before"), alpha=alpha)
res<-as.data.frame(res)
res<-res%>%mutate(diffexpressed=case_when(
  log2FoldChange>0&padj<0.05~'UP',
  log2FoldChange<0&padj<0.05~'DOWN',
  padj>0.05~"NO"
))
res <- res %>% filter(diffexpressed == "UP")

KO_sig = rownames(res[1:31, ])
KO_sig<-str_replace(KO_sig,"ko:","")

##load background file
#
x <- enricher(KO_sig, TERM2GENE = merged_df)

library(enrichplot)

dotplot(x)

#down_no results
res = results(ds,contrast=c("Time", "After", "Before"), alpha=alpha)
res<-as.data.frame(res)
res<-res%>%mutate(diffexpressed=case_when(
  log2FoldChange>0&padj<0.05~'UP',
  log2FoldChange<0&padj<0.05~'DOWN',
  padj>0.05~"NO"
))
res <- res %>% filter(diffexpressed == "DOWN")

KO_sig = rownames(res[1:16, ])
KO_sig<-str_replace(KO_sig,"ko:","")

#
x <- enricher(KO_sig, TERM2GENE = merged_df)

library(enrichplot)

dotplot(x)
topptx(file="plot in ppt/function.pptx", width=8, height=10,append=T)

#RP
ps <- subset_samples(ps, Diet == "RP")

#deseq2 & heatmap
sample_data(ps)$Time <- as.factor(sample_data(ps)$Time)
ps.taxa <- tax_glom(ps, taxrank = 'KO', NArm = FALSE)

# diet comparison
# filter sparse features, with > 90% zeros
ps.taxa.pse.sub <- prune_taxa(rowSums(otu_table(ps.taxa) == 0) < ncol(otu_table(ps.taxa)) * 0.9, ps.taxa)
ps_ds = phyloseq_to_deseq2(ps.taxa.pse.sub, ~ Time)
# use alternative estimator on a condition of "every gene contains a sample with a zero"
ds <- estimateSizeFactors(ps_ds, type="poscounts")
ds = DESeq(ds, test="Wald",fitType="parametric")
alpha = 0.05 
res = results(ds,contrast=c("Time", "After", "Before"),alpha=alpha)
res = res[order(res$padj, na.last=NA), ]
summary(res)
table(res$padj<0.05)

#enrich all the K number found. 
KO_sig = rownames(res[1:549, ])
KO_sig<-str_replace(KO_sig,"ko:","")

#
x <- enricher(KO_sig, TERM2GENE = merged_df)

library(enrichplot)
#contains35 
dotplot(x)

topptx(file="plot in ppt/function.pptx", width=8, height=10,append=T)


#divide the analysis into up or down

#up
res = results(ds,contrast=c("Time", "After", "Before"), alpha=alpha)
res<-as.data.frame(res)
res<-res%>%mutate(diffexpressed=case_when(
  log2FoldChange>0&padj<0.05~'UP',
  log2FoldChange<0&padj<0.05~'DOWN',
  padj>0.05~"NO"
))
res <- res %>% filter(diffexpressed == "UP")

KO_sig = rownames(res[1:333, ])
KO_sig<-str_replace(KO_sig,"ko:","")

#
x <- enricher(KO_sig, TERM2GENE = merged_df)

library(enrichplot)

dotplot(x)
topptx(file="plot in ppt/function.pptx", width=8, height=10,append=T)

#down
res = results(ds,contrast=c("Time", "After", "Before"), alpha=alpha)
res<-as.data.frame(res)
res<-res%>%mutate(diffexpressed=case_when(
  log2FoldChange>0&padj<0.05~'UP',
  log2FoldChange<0&padj<0.05~'DOWN',
  padj>0.05~"NO"
))
res <- res %>% filter(diffexpressed == "DOWN")

KO_sig = rownames(res[1:216, ])
KO_sig<-str_replace(KO_sig,"ko:","")

#
x <- enricher(KO_sig, TERM2GENE = merged_df)

library(enrichplot)

dotplot(x)





#focus on propionate or tryptophan metabolism
#KEGG Pathway-KO information
get_kegg_ko_info <- function(pathway_id) {
  ko_list <- keggLink("ko", pathway_id)
  ko_df <- data.frame(
    pathway = pathway_id,                             
    KO = str_remove(unname(ko_list), "ko:"),         
    gene_name = str_remove(names(ko_list), "path:")
  )
  
  return(ko_df)
}

#add the abbreviation of the gene name
get_ko_gene_symbol <- function(ko_id) {
  ko_info <- keggGet(ko_id)[[1]]
  
  if ("SYMBOL" %in% names(ko_info)) {
    return(ko_info$SYMBOL)
  }
  definition <- ko_info$DEFINITION
  abbrev <- str_extract(definition, "^[A-Za-z0-9_-]+")  
  return(abbrev)
}

#Propanoate metabolism (map00640) tryptophan metabolism (map00380)
propanoate_ko <- get_kegg_ko_info("map00640")
propanoate_ko$gene_name <- sapply(propanoate_ko$KO, get_ko_gene_symbol)
K <- propanoate_ko$KO
#K1 <- c("K00838","K14265","K04103","K00128","K01501","K00179","K00180","K01593","K23876","K20903","K23110","K20904","K23111","K13607","K24016")
#K2 <- unique(c(K1, K))

#use unnorm data and start from here
setwd("C:/Users/rcj140/OneDrive - University of Copenhagen/Chapter3-Clinical trial/5.GM data/")
load("cleandataKO_unnorm.RData")

annot.df3$KO<-str_replace(annot.df3$KO,"ko:","")
rownames(filt_ko.df) <- gsub("ko:", "", rownames(filt_ko.df))

#phyloseq
metadata <- read.csv(file.path("atlas_zhuqing/metadata.csv"), sep = ";",
                     header = TRUE)
metadata<-metadata[1:160,]
rownames(metadata)<-metadata$sequencing.name

#phyloseq
rownames(annot.df3)<-annot.df3$KO

KO = otu_table(as.matrix(filt_ko.df), taxa_are_rows = TRUE)
anno = tax_table(as.matrix(annot.df3))
SAMPLE <- sample_data(metadata)

ps <- phyloseq(KO, anno, SAMPLE)

ps<-prune_taxa(rownames(otu_table(ps)) %in% K,ps)

#deseq2 on NP or RP respectively, after vs before
ps_NP <- subset_samples(ps, Diet == "NP")
ps_RP <- subset_samples(ps, Diet == "RP")

sample_data(ps_NP)$Time <- as.factor(sample_data(ps_NP)$Time)
sample_data(ps_RP)$Time <- as.factor(sample_data(ps_RP)$Time)

ps.taxa.NP <- tax_glom(ps_NP, taxrank = 'KO', NArm = FALSE)
ps.taxa.RP <- tax_glom(ps_RP, taxrank = 'KO', NArm = FALSE)

ps.taxa.pse.sub.NP <- prune_taxa(rowSums(otu_table(ps.taxa.NP) == 0) < ncol(otu_table(ps.taxa.NP)) * 0.9, ps.taxa.NP)
ps.taxa.pse.sub.RP <- prune_taxa(rowSums(otu_table(ps.taxa.RP) == 0) < ncol(otu_table(ps.taxa.RP)) * 0.9, ps.taxa.RP)

ps_ds_NP <- phyloseq_to_deseq2(ps.taxa.pse.sub.NP, ~ Time)
ps_ds_RP <- phyloseq_to_deseq2(ps.taxa.pse.sub.RP, ~ Time)

ds_NP <- estimateSizeFactors(ps_ds_NP, type="poscounts")
ds_RP <- estimateSizeFactors(ps_ds_RP, type="poscounts")

ds_NP <- DESeq(ds_NP, test="Wald", fitType="parametric", sfType="poscounts")
ds_RP <- DESeq(ds_RP, test="Wald", fitType="parametric", sfType="poscounts")

res_NP <- results(ds_NP,contrast=c("Time", "After", "Before"),alpha=0.05)
res_NP <- res_NP[order(res_NP$padj, na.last=NA), ]

res_RP <- results(ds_RP,contrast=c("Time", "After", "Before"),alpha=0.05)
res_RP <- res_RP[order(res_RP$padj, na.last=NA), ]

# 筛选显著性 KO
sig_NP_df <- subset(res_NP, padj < 0.05)
sig_RP_df <- subset(res_RP, padj < 0.05)

# 添加 "Diet" 信息
sig_NP_df$Diet <- "NP"
sig_RP_df$Diet <- "RP"

# 合并 NP 和 RP 显著性 KO 结果
sig_df <- rbind(sig_NP_df, sig_RP_df)

# 确保 sig_df 是一个 data.frame
sig_df <- as.data.frame(sig_df)

# 把 KO 号作为一列
sig_df <- sig_df %>% 
  rownames_to_column(var = "KO")

# 确保 KO 是字符型，避免 join 失败
propanoate_ko$KO <- as.character(propanoate_ko$KO)
sig_df$KO <- as.character(sig_df$KO)

# 关联 KO 和基因名
sig_df <- sig_df %>%
  left_join(propanoate_ko %>% select(KO, gene_name), by = "KO")

# 创建 Gene 列，优先显示基因名，找不到就显示 KO 号
sig_df$Gene <- ifelse(!is.na(sig_df$gene_name), 
                      paste0(sig_df$KO, " ", sig_df$gene_name, ""), 
                      sig_df$KO)

# 画横向柱状图
ggplot(sig_df, aes(x = log2FoldChange, y = reorder(Gene, log2FoldChange), fill = Diet)) +
  geom_col(position = "dodge") +
  geom_text(aes(label = ifelse(padj < 0.05, "*", "")), hjust = -0.2, size = 5) +
  scale_fill_manual(values = c("NP" = "#1f77b4", "RP" = "#ff7f0e")) +
  theme_minimal() +
  labs(title = "Differentially Expressed Genes", x = "log2 Fold Change", y = "Genes")

setwd("C:/Users/rcj140/OneDrive - University of Copenhagen/Chapter3-Clinical trial/10.manuscript Rcode update/pptx")
topptx(file="Figure5_GM function1.pptx", width=8, height=10,append=T)

#Tryptophan each gene
#tryptophan-after ps _KEGG数据库没有的基因信息_有3个，单独计算，lme不可，deseq2也不可，wilcox可
#use norm data and start from here
setwd("C:/Users/rcj140/OneDrive - University of Copenhagen/Chapter3-Clinical trial/5.GM data/")
setwd("E:/UCPH backup/Chapter3-Clinical trial/5.GM data/")
load("cleandataKO.RData")

annot.df3$KO<-str_replace(annot.df3$KO,"ko:","")
rownames(filt_ko.df) <- gsub("ko:", "", rownames(filt_ko.df))

#phyloseq
metadata <- read.csv(file.path("atlas_zhuqing/metadata.csv"), sep = ";",
                     header = TRUE)
metadata<-metadata[1:160,]
rownames(metadata)<-metadata$sequencing.name

#phyloseq
rownames(annot.df3)<-annot.df3$KO

KO = otu_table(as.matrix(filt_ko.df), taxa_are_rows = TRUE)
anno = tax_table(as.matrix(annot.df3))
SAMPLE <- sample_data(metadata)

ps <- phyloseq(KO, anno, SAMPLE)

#？
#K <- c("K00838","K14265","K04103","K00128","K01501","K00179","K00180","K01593","K23876","K20903","K23110","K20904","K23111","K13607","K24016")
#ps2<-prune_taxa(rownames(otu_table(ps)) %in% K,ps)

#
ps2 = transform_sample_counts(ps, function(x) x/sum(x)*100)

# 转置 OTU 表，让样品作为行
otu_df <- as.data.frame(otu_table(ps2))
otu_df_t <- as.data.frame(t(otu_df))
otu_df_t$SampleID <- rownames(otu_df_t)

# 确保 meta_df 也有 SampleID
meta_df <- as.data.frame(sample_data(ps2))
meta_df$SampleID <- rownames(meta_df)

# 合并 OTU 丰度表和样本分组信息
otu_meta <- inner_join(otu_df_t, meta_df, by = "SampleID")

# 分别筛选 NP 和 RP 组
otu_meta_NP <- otu_meta %>% filter(Diet == "NP")  # NP 组
otu_meta_RP <- otu_meta %>% filter(Diet == "RP")  # RP 组

wilcox.test(K00128 ~ Time, data=otu_meta_RP)
wilcox.test(K00179 ~ Time, data=otu_meta_RP)
wilcox.test(K00180 ~ Time, data=otu_meta_RP)
wilcox.test(K01501 ~ Time, data=otu_meta_RP)
wilcox.test(K01593 ~ Time, data=otu_meta_RP)
wilcox.test(K13607 ~ Time, data=otu_meta_RP)
wilcox.test(K20903 ~ Time, data=otu_meta_RP)
wilcox.test(K20904 ~ Time, data=otu_meta_RP)

wilcox.test(K00128 ~ Time, data=otu_meta_NP)
wilcox.test(K00179 ~ Time, data=otu_meta_NP)
wilcox.test(K00180 ~ Time, data=otu_meta_NP)
wilcox.test(K01501 ~ Time, data=otu_meta_NP)
wilcox.test(K01593 ~ Time, data=otu_meta_NP)
wilcox.test(K13607 ~ Time, data=otu_meta_NP)
wilcox.test(K20903 ~ Time, data=otu_meta_NP)
wilcox.test(K20904 ~ Time, data=otu_meta_NP)

library(ggpubr)
ggboxplot(otu_meta_NP, 
          x = "Time", 
          y = "K00180", 
          color = "black",             # jitter 点的颜色为黑色
          fill = "Time",               # box 的填充颜色按 Time 分组
          add = "jitter", 
          add.params = list(color = "black", size = 1.2),  # 控制 jitter 样式
          title = "NP") +
  stat_compare_means(method = "wilcox.test",size = 5) +
  scale_fill_manual(values = c("Before" = "grey", "After" = "#1f77b4")) +
  ylab("K00180 iorB (relative abundance)")+
  theme_classic() +
  theme(
    legend.position = "none",
    plot.title = element_text(size = 22),
    axis.text.x = element_text(color = "black", size = 12),
    axis.text.y = element_text(color = "black", size = 12),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14),
    axis.line.x = element_line(size = 0.8),
    axis.line.y = element_line(size = 0.8)
  )

ggboxplot(otu_meta_RP, 
          x = "Time", 
          y = "K20903", 
          color = "black",             # jitter 点的颜色为黑色
          fill = "Time",               # box 的填充颜色按 Time 分组
          add = "jitter", 
          add.params = list(color = "black", size = 1.2),  # 控制 jitter 样式
          title = "RP") +
  stat_compare_means(method = "wilcox.test",size = 5) +
  scale_fill_manual(values = c("Before" = "grey", "After" = "#ff7f0e")) +
  ylab("K20903 hgdA (relative abundance)")+
  theme_classic() +
  theme(
    legend.position = "none",
    plot.title = element_text(size = 22),
    axis.text.x = element_text(color = "black", size = 12),
    axis.text.y = element_text(color = "black", size = 12),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14),
    axis.line.x = element_line(size = 0.8),
    axis.line.y = element_line(size = 0.8)
  )
