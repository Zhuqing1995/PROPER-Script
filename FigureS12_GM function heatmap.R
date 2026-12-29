#library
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

#use norm data and start from here
setwd("C:/Users/rcj140/OneDrive - University of Copenhagen/Chapter3-Clinical trial/5.GM data/")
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

ps2<-prune_taxa(rownames(otu_table(ps)) %in% K,ps)

#heatmap
otu2<-data.frame(otu_table(ps2),check.names = F)


library(ComplexHeatmap)
library(circlize)

metadata$Group <- factor(metadata$Group, levels = c("NPw.-1","NPw.0","NPw.1","NPw.2","NPw.3","NPw.4","NPw.5","NPw.6",
                                                    "RPw.-1","RPw.0","RPw.1","RPw.2","RPw.3","RPw.4","RPw.5","RPw.6"))

meta_order <- metadata[order(metadata$Group),]

meta_order$Diet<-factor(meta_order$Diet,levels=c("NP","RP"))
meta_order$Week<-factor(meta_order$Week,levels=c("w.-1","w.0","w.1","w.2","w.3","w.4","w.5","w.6"))

otu2 <- as.matrix(otu2[,rownames(meta_order)])

base_mean = rowMeans(otu2)
mat_scaled = t(scale(t(otu2)))

tax_heatmap2 <- anno[rownames(mat_scaled),]
tax_heatmap2 <- as.data.frame(tax_heatmap2)

tax_heatmap2 <- tax_heatmap2 %>%
  select(-Name) %>% 
  left_join(propanoate_ko %>% select(KO, gene_name), by = "KO")

tax_heatmap2 <- cbind(tax_heatmap2, gene = paste(tax_heatmap2$KO, tax_heatmap2$gene_name, sep = " "))

library(RColorBrewer)
my_palette <- c("#F5EDBC","#DBD7D3","#FFF5E0","#B0AAA7")

pvalue_col_fun = colorRamp2(c(0, 6, 12), c("#F7BB8A", "#F7BB8A", "#F7BB8A"))

ha_row_txt <- rowAnnotation(labels = anno_text(tax_heatmap2$gene, which = "row",gp = gpar(fontsize = 10)))

col_top=list(Week=c("w.-1"="#A8E2F4", "w.0"="#99DDF5", 
                    "w.1"="#78D7F5","w.2"="#61CBF5", 
                    "w.3"="#4DC3F5", "w.4"="#33BEF5","w.5"="#1BB7F5", "w.6"="#009DDB"))

ha = columnAnnotation(df = data.frame(Week=meta_order$Week),col = col_top)

ht<-Heatmap(mat_scaled,column_split = data.frame(meta_order$Diet),
            cluster_columns = FALSE, cluster_rows = TRUE,
            name="Z-score", col=colorRamp2(c(-0.6,0,0.6), c("lightblue", "white", "tomato")),
            top_annotation = ha,
            right_annotation = ha_row_txt,
            show_row_names = FALSE, show_column_names = FALSE,
            heatmap_legend_param = list(legend_direction = "vertical"),
            #rect_gp = gpar(col = "white", lwd = 2),
            border_gp = gpar(col = "white", lty = 1),
            width = unit(7, "cm"))
draw(ht, column_title = "Propionate metabolism", column_title_gp = gpar(fontsize = 14, fontface = "bold"))