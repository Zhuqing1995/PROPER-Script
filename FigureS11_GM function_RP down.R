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