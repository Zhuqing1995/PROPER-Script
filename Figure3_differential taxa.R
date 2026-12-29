#packages
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

bioconductor_packages <- c("phyloseq", "microbiome", "ComplexHeatmap", "ggtree")
BiocManager::install(setdiff(bioconductor_packages, rownames(installed.packages())), update = F)

if (!requireNamespace("microViz", quietly = TRUE)) {
  install.packages("microViz", repos = c(
    microviz = "https://david-barnett.r-universe.dev/",
    CRAN = "https://cloud.r-project.org"
  ))
}

knitr::opts_chunk$set(
  echo = TRUE, eval = TRUE,
  message = FALSE,
  warning = FALSE,
  cache = FALSE, include = TRUE
)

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

#theme
mytheme<-theme(plot.title=element_text(colour="black",family="Arial",size = 16,vjust=2.5,hjust = 0.5),
               axis.title.x = element_text(colour="black",family="Arial",size = 14),
               axis.title.y = element_text(colour="black",family="Arial",size = 14),
               axis.text.x=element_text(colour="black",family="Arial",size=14),
               axis.text.y=element_text(colour="black",family="Arial",size=14),
               panel.border = element_rect(color="black",fill=NA,size=1),
               legend.title =element_text(colour="black",family="Arial",size = 14), 
               legend.text=element_text(colour="black",family="Arial",size = 14))

#read parquet file in R
getwd()
setwd("C:/Users/rcj140/OneDrive - University of Copenhagen/Chapter3-Clinical trial/5.GM data/")

data_dir <- "atlas_zhuqing/"
atlas_version <- "v2.17"

files <- yaml::yaml.load_file("C:/Users/rcj140/OneDrive - University of Copenhagen/Chapter3-Clinical trial/5.GM data/atlas_zhuqing/atlas_output_files.yaml")[[atlas_version]]

for (key1 in names(files)) {
  value1 <- files[[key1]]
  if (is.character(value1)) {
    # It's a direct path
    files[[key1]] <- file.path(data_dir, value1)
  } else if (is.list(value1)) {
    # It's a nested list, go deeper
    for (key2 in names(value1)) {
      value2 <- value1[[key2]]
      files[[key1]][[key2]] <- file.path(data_dir, value2)
    }
  }
}

taxonomy_file <- files[["genomes"]][["taxonomy"]]
tree_file <- files[["genomes"]][["tree_bacteria"]]
quality_file <- files[["genomes"]][["quality"]]
counts_file <- files[["genomes"]][["counts"]]
abundance_file <- files[["genomes"]][["coverage"]]
readstats_file <- files[["readcounts"]]
keggmodules_file <- files[["genomes"]][["keggmodules"]]

#feature table
MAG <- arrow::read_parquet(abundance_file, show_col_types = FALSE) %>%
  column_to_rownames("index") %>%
  as.matrix()
MAG<-t(MAG)
MAG<-as.data.frame(MAG)

#taxonomy
Tax <- read_tsv(taxonomy_file, show_col_types = FALSE)
kable(Tax)

Tax <- Tax %>%
  mutate(Label = ifelse(is.na(species) & is.na(genus), paste0(family, " ", user_genome), species)) %>%
  mutate(Label = ifelse(is.na(Label), paste0(genus, " ", user_genome), Label)) %>%
  mutate(species = Label, Label=NULL) 

rownames(Tax)<-Tax$user_genome

#deseq2 & volcano diagram
#post-w5&6
metadata <- read.csv(file.path(data_dir, "metadata.csv"), sep = ";",
                     header = TRUE)
metadata<-metadata[1:160,]
rownames(metadata)<-metadata$sequencing.name
metadata<-metadata[metadata$Intervention=="Pre",]

#phyloseq
OTU = otu_table(as.matrix(MAG), taxa_are_rows = TRUE)
TAX = tax_table(as.matrix(Tax))
SAMPLE <- sample_data(metadata)

ps <- phyloseq(OTU, TAX, SAMPLE)

sample_data(ps)$Diet <- as.factor(sample_data(ps)$Diet)
ps.taxa <- tax_glom(ps, taxrank = 'species', NArm = FALSE)

# diet comparison
# filter sparse features, with > 90% zeros
ps.taxa.pse.sub <- prune_taxa(rowSums(otu_table(ps.taxa) == 0) < ncol(otu_table(ps.taxa)) * 0.9, ps.taxa)
ps_ds = phyloseq_to_deseq2(ps.taxa.pse.sub, ~ Diet)
# use alternative estimator on a condition of "every gene contains a sample with a zero"
ds <- estimateSizeFactors(ps_ds, type="poscounts")
ds = DESeq(ds, test="Wald",fitType="parametric",sfType="poscounts")
alpha = 0.05 
res = results(ds, alpha=alpha)
res = res[order(res$padj, na.last=NA), ]
summary(res)
table(res$padj<0.05)

diff_OTU_deseq2<-subset(res,padj<0.05&abs(log2FoldChange)>1)

resdata<-merge(as.data.frame(res),as.data.frame(counts(ds,normalize=TRUE)),by="row.names",sort=FALSE)

resdata<-mutate(resdata,select_pvalue=if_else(padj<0.05,"y","n"),
                select_change1=if_else(log2FoldChange>=1,"y1","n"),
                select_change2=if_else(log2FoldChange<=-1,"y2","n"))

resdata<-mutate(resdata,select=paste(resdata[,'select_pvalue'],
                                     resdata[,'select_change1'],
                                     resdata[,'select_change2'],
                                     sep=''))
table(resdata$select)

resdata$select<-factor(resdata$select,levels=c('nnn','nny2','ny1n','ynn','yny2','yy1n'),
                       labels=c('p>=0.05','p>=0.05,FC<-2','p>=0.05,FC>2',
                                'p<0.05','p<0.05,FC<-2','p<0.05,FC>2'))

rownames(resdata)=resdata[,1]

tax <- Tax[rownames(resdata),]

resdata$label=ifelse(resdata$padj < 0.05 & abs(resdata$log2FoldChange) >= 1,tax$species,"")

library(ggrepel)
ggplot(resdata, aes(log2FoldChange,-log10(padj)))+
  geom_point(aes(color=select),alpha=0.6,size=5)+
  scale_color_manual(values=c('gray30','gray30','gray30','gray30','blue2','red2'))+
  geom_vline(xintercept=c(-1,1),color='gray',size=0.5,linetype=2)+
  geom_hline(yintercept=-log(0.05,10),color='gray',size=0.5,linetype=2)+
  geom_text_repel(data =resdata, aes(x = log2FoldChange,y = -log10(padj),label = label),size = 2,
                  box.padding = unit(0.5, "lines"),point.padding = unit(0.8, "lines"),
                  segment.color = "black",show.legend = FALSE)+
  theme_classic()+mytheme

#post-w5&6
metadata <- read.csv(file.path(data_dir, "metadata.csv"), sep = ";",
                     header = TRUE)
metadata<-metadata[1:160,]
rownames(metadata)<-metadata$sequencing.name
metadata<-metadata[metadata$Intervention=="Post",]

#phyloseq
OTU = otu_table(as.matrix(MAG), taxa_are_rows = TRUE)
TAX = tax_table(as.matrix(Tax))
SAMPLE <- sample_data(metadata)

ps <- phyloseq(OTU, TAX, SAMPLE)

sample_data(ps)$Diet <- as.factor(sample_data(ps)$Diet)
ps.taxa <- tax_glom(ps, taxrank = 'species', NArm = FALSE)

# diet comparison
# filter sparse features, with > 90% zeros
ps.taxa.pse.sub <- prune_taxa(rowSums(otu_table(ps.taxa) == 0) < ncol(otu_table(ps.taxa)) * 0.9, ps.taxa)
ps_ds = phyloseq_to_deseq2(ps.taxa.pse.sub, ~ Diet)
# use alternative estimator on a condition of "every gene contains a sample with a zero"
ds <- estimateSizeFactors(ps_ds, type="poscounts")
ds = DESeq(ds, test="Wald",fitType="parametric",sfType="poscounts")
alpha = 0.05 
res = results(ds, alpha=alpha)
res = res[order(res$padj, na.last=NA), ]
summary(res)
table(res$padj<0.05)

diff_OTU_deseq2<-subset(res,padj<0.05&abs(log2FoldChange)>1)

resdata<-merge(as.data.frame(res),as.data.frame(counts(ds,normalize=TRUE)),by="row.names",sort=FALSE)

resdata<-mutate(resdata,select_pvalue=if_else(padj<0.05,"y","n"),
                select_change1=if_else(log2FoldChange>=1,"y1","n"),
                select_change2=if_else(log2FoldChange<=-1,"y2","n"))

resdata<-mutate(resdata,select=paste(resdata[,'select_pvalue'],
                                     resdata[,'select_change1'],
                                     resdata[,'select_change2'],
                                     sep=''))
table(resdata$select)

resdata$select<-factor(resdata$select,levels=c('nnn','nny2','ny1n','ynn','yny2','yy1n'),
                       labels=c('p>=0.05','p>=0.05,FC<-2','p>=0.05,FC>2',
                                'p<0.05','p<0.05,FC<-2','p<0.05,FC>2'))

rownames(resdata)=resdata[,1]

tax <- Tax[rownames(resdata),]

resdata$label=ifelse(resdata$padj < 0.05 & abs(resdata$log2FoldChange) >= 1,tax$species,"")

library(ggrepel)
ggplot(resdata, aes(log2FoldChange,-log10(padj)))+
  geom_point(aes(color=select),alpha=0.6,size=5)+
  scale_color_manual(values=c('gray30','gray30','gray30','gray30','blue2','red2'))+
  geom_vline(xintercept=c(-1,1),color='gray',size=0.5,linetype=2)+
  geom_hline(yintercept=-log(0.05,10),color='gray',size=0.5,linetype=2)+
  geom_text_repel(data =resdata, aes(x = log2FoldChange,y = -log10(padj),label = label),size = 2,
                   box.padding = unit(0.5, "lines"),point.padding = unit(0.8, "lines"),
                   segment.color = "black",show.legend = FALSE)+
  theme_classic()+mytheme

#select all different species (based on post) to trace the week effect
taxa_sig = rownames(res[1:27, ])

metadata1 <- read.csv(file.path(data_dir, "metadata.csv"), sep = ";",
                     header = TRUE)
metadata1<-metadata1[1:160,]
rownames(metadata1)<-metadata1$sequencing.name
OTU = otu_table(as.matrix(MAG), taxa_are_rows = TRUE)
TAX = tax_table(as.matrix(Tax))
SAMPLE1 <- sample_data(metadata1)
ps1 <- phyloseq(OTU, TAX, SAMPLE1)
ps1.rel = transform_sample_counts(ps1, function(x) x/sum(x)*100)

ps2<-prune_taxa(rownames(otu_table(ps1.rel)) %in% taxa_sig,ps1.rel)

glom <- tax_glom(ps2, taxrank = 'species', NArm = FALSE)
ps.melt <- psmelt(glom)
ps.melt$species <- as.character(ps.melt$species)

ps.melt <- ps.melt %>%
  group_by(Group,species) %>%
  mutate(median=median(Abundance))

ps.melt <- ps.melt %>%
  group_by(sample.name,Group,Diet,Week,Subject,species) %>%
  summarise(Abundance=sum(Abundance))

ps.melt_group<-aggregate(x=ps.melt$Abundance,
                                  by=list(ps.melt$Group,ps.melt$Diet,
                                          ps.melt$Week,
                                          ps.melt$species),FUN=mean)

colnames(ps.melt_group) <- c("Group","Diet","Week","Species","Abundance")

table<-as.data.frame(ps2@tax_table)
name<-table$species

ps.melt1<-ps.melt_group[ps.melt_group$Species=="Clostridium_A leptum",]
p1<- ggplot(data=ps.melt1,aes(x=Week,y=Abundance,group=Diet,color=Diet))+
  geom_point()+
  stat_smooth(aes(fill=Diet), method = "loess", size=1) +
  scale_color_manual(values = c("#1b9e77","#d95f02")) +
  scale_fill_manual(values = c("#1b9e77","#d95f02"))+
  labs(y="Relative abundance (%)",title="Clostridium_A leptum")+
  scale_x_discrete(labels=c("-1","0","1","2","3","4","5","6"))+
  theme_classic()+
  theme(legend.position="none",
        legend.title = element_text(size=18),
        legend.text = element_text(size=16),
        plot.title = element_text(size=18,vjust=2.5,hjust = 0.5,face="italic"),
        axis.text.x = element_text(color="black",size=14),
        axis.text.y = element_text(color="black",size=14),
        axis.title.x = element_text(size=16),
        axis.title.y = element_text(size=16,angle = 90),
        axis.line.x= element_line(size = 0.8),
        axis.line.y=element_line(size=0.8))
ps.melt2<-ps.melt_group[ps.melt_group$Species=="CAG-41 sp900066215",]
p2<- ggplot(data=ps.melt2,aes(x=Week,y=Abundance,group=Diet,color=Diet))+
  geom_point()+
  stat_smooth(aes(fill=Diet), method = "loess", size=1) +
  scale_color_manual(values = c("#1b9e77","#d95f02")) +
  scale_fill_manual(values = c("#1b9e77","#d95f02"))+
  labs(y="Relative abundance (%)",title="CAG-41 sp900066215")+
  scale_x_discrete(labels=c("-1","0","1","2","3","4","5","6"))+
  theme_classic()+
  theme(legend.position="none",
        legend.title = element_text(size=18),
        legend.text = element_text(size=16),
        plot.title = element_text(size=18,vjust=2.5,hjust = 0.5,face="italic"),
        axis.text.x = element_text(color="black",size=14),
        axis.text.y = element_text(color="black",size=14),
        axis.title.x = element_text(size=16),
        axis.title.y = element_text(size=16,angle = 90),
        axis.line.x= element_line(size = 0.8),
        axis.line.y=element_line(size=0.8))
ps.melt3<-ps.melt_group[ps.melt_group$Species=="Parabacteroides distasonis",]
p3<- ggplot(data=ps.melt3,aes(x=Week,y=Abundance,group=Diet,color=Diet))+
  geom_point()+
  stat_smooth(aes(fill=Diet), method = "loess", size=1) +
  scale_color_manual(values = c("#1b9e77","#d95f02")) +
  scale_fill_manual(values = c("#1b9e77","#d95f02"))+
  labs(y="Relative abundance (%)",title="Parabacteroides distasonis")+
  scale_x_discrete(labels=c("-1","0","1","2","3","4","5","6"))+
  theme_classic()+
  theme(legend.position="none",
        legend.title = element_text(size=18),
        legend.text = element_text(size=16),
        plot.title = element_text(size=18,vjust=2.5,hjust = 0.5,face="italic"),
        axis.text.x = element_text(color="black",size=14),
        axis.text.y = element_text(color="black",size=14),
        axis.title.x = element_text(size=16),
        axis.title.y = element_text(size=16,angle = 90),
        axis.line.x= element_line(size = 0.8),
        axis.line.y=element_line(size=0.8))
ps.melt4<-ps.melt_group[ps.melt_group$Species=="Roseburia inulinivorans",]
p4<- ggplot(data=ps.melt4,aes(x=Week,y=Abundance,group=Diet,color=Diet))+
  geom_point()+
  stat_smooth(aes(fill=Diet), method = "loess", size=1) +
  scale_color_manual(values = c("#1b9e77","#d95f02")) +
  scale_fill_manual(values = c("#1b9e77","#d95f02"))+
  labs(y="Relative abundance (%)",title="Roseburia inulinivorans")+
  scale_x_discrete(labels=c("-1","0","1","2","3","4","5","6"))+
  theme_classic()+
  theme(legend.position="none",
        legend.title = element_text(size=18),
        legend.text = element_text(size=16),
        plot.title = element_text(size=18,vjust=2.5,hjust = 0.5,face="italic"),
        axis.text.x = element_text(color="black",size=14),
        axis.text.y = element_text(color="black",size=14),
        axis.title.x = element_text(size=16),
        axis.title.y = element_text(size=16,angle = 90),
        axis.line.x= element_line(size = 0.8),
        axis.line.y=element_line(size=0.8))
ps.melt5<-ps.melt_group[ps.melt_group$Species=="Bacteroides ovatus",]
p5<- ggplot(data=ps.melt5,aes(x=Week,y=Abundance,group=Diet,color=Diet))+
  geom_point()+
  stat_smooth(aes(fill=Diet), method = "loess", size=1) +
  scale_color_manual(values = c("#1b9e77","#d95f02")) +
  scale_fill_manual(values = c("#1b9e77","#d95f02"))+
  labs(y="Relative abundance (%)",title="Bacteroides ovatus")+
  scale_x_discrete(labels=c("-1","0","1","2","3","4","5","6"))+
  theme_classic()+
  theme(legend.position="none",
        legend.title = element_text(size=18),
        legend.text = element_text(size=16),
        plot.title = element_text(size=18,vjust=2.5,hjust = 0.5,face="italic"),
        axis.text.x = element_text(color="black",size=14),
        axis.text.y = element_text(color="black",size=14),
        axis.title.x = element_text(size=16),
        axis.title.y = element_text(size=16,angle = 90),
        axis.line.x= element_line(size = 0.8),
        axis.line.y=element_line(size=0.8))
ps.melt6<-ps.melt_group[ps.melt_group$Species=="Roseburia hominis",]
p6<- ggplot(data=ps.melt6,aes(x=Week,y=Abundance,group=Diet,color=Diet))+
  geom_point()+
  stat_smooth(aes(fill=Diet), method = "loess", size=1) +
  scale_color_manual(values = c("#1b9e77","#d95f02")) +
  scale_fill_manual(values = c("#1b9e77","#d95f02"))+
  labs(y="Relative abundance (%)",title="Roseburia hominis")+
  scale_x_discrete(labels=c("-1","0","1","2","3","4","5","6"))+
  theme_classic()+
  theme(legend.position="none",
        legend.title = element_text(size=18),
        legend.text = element_text(size=16),
        plot.title = element_text(size=18,vjust=2.5,hjust = 0.5,face="italic"),
        axis.text.x = element_text(color="black",size=14),
        axis.text.y = element_text(color="black",size=14),
        axis.title.x = element_text(size=16),
        axis.title.y = element_text(size=16,angle = 90),
        axis.line.x= element_line(size = 0.8),
        axis.line.y=element_line(size=0.8))
ps.melt7<-ps.melt_group[ps.melt_group$Species=="Enterocloster sp900541315",]
p7<- ggplot(data=ps.melt7,aes(x=Week,y=Abundance,group=Diet,color=Diet))+
  geom_point()+
  stat_smooth(aes(fill=Diet), method = "loess", size=1) +
  scale_color_manual(values = c("#1b9e77","#d95f02")) +
  scale_fill_manual(values = c("#1b9e77","#d95f02"))+
  labs(y="Relative abundance (%)",title="Enterocloster sp900541315")+
  scale_x_discrete(labels=c("-1","0","1","2","3","4","5","6"))+
  theme_classic()+
  theme(legend.position="none",
        legend.title = element_text(size=18),
        legend.text = element_text(size=16),
        plot.title = element_text(size=18,vjust=2.5,hjust = 0.5,face="italic"),
        axis.text.x = element_text(color="black",size=14),
        axis.text.y = element_text(color="black",size=14),
        axis.title.x = element_text(size=16),
        axis.title.y = element_text(size=16,angle = 90),
        axis.line.x= element_line(size = 0.8),
        axis.line.y=element_line(size=0.8))
ps.melt8<-ps.melt_group[ps.melt_group$Species=="RUG115 sp900066395",]
p8<- ggplot(data=ps.melt8,aes(x=Week,y=Abundance,group=Diet,color=Diet))+
  geom_point()+
  stat_smooth(aes(fill=Diet), method = "loess", size=1) +
  scale_color_manual(values = c("#1b9e77","#d95f02")) +
  scale_fill_manual(values = c("#1b9e77","#d95f02"))+
  labs(y="Relative abundance (%)",title="RUG115 sp900066395")+
  scale_x_discrete(labels=c("-1","0","1","2","3","4","5","6"))+
  theme_classic()+
  theme(legend.position="none",
        legend.title = element_text(size=18),
        legend.text = element_text(size=16),
        plot.title = element_text(size=18,vjust=2.5,hjust = 0.5,face="italic"),
        axis.text.x = element_text(color="black",size=14),
        axis.text.y = element_text(color="black",size=14),
        axis.title.x = element_text(size=16),
        axis.title.y = element_text(size=16,angle = 90),
        axis.line.x= element_line(size = 0.8),
        axis.line.y=element_line(size=0.8))
ps.melt9<-ps.melt_group[ps.melt_group$Species=="Blautia_A sp000436615",]
p9<- ggplot(data=ps.melt9,aes(x=Week,y=Abundance,group=Diet,color=Diet))+
  geom_point()+
  stat_smooth(aes(fill=Diet), method = "loess", size=1) +
  scale_color_manual(values = c("#1b9e77","#d95f02")) +
  scale_fill_manual(values = c("#1b9e77","#d95f02"))+
  labs(y="Relative abundance (%)",title="Blautia_A sp000436615")+
  scale_x_discrete(labels=c("-1","0","1","2","3","4","5","6"))+
  theme_classic()+
  theme(legend.position="none",
        legend.title = element_text(size=18),
        legend.text = element_text(size=16),
        plot.title = element_text(size=17,vjust=2.5,hjust = 0.5,face="italic"),
        axis.text.x = element_text(color="black",size=14),
        axis.text.y = element_text(color="black",size=14),
        axis.title.x = element_text(size=16),
        axis.title.y = element_text(size=16,angle = 90),
        axis.line.x= element_line(size = 0.8),
        axis.line.y=element_line(size=0.8))
ps.melt10<-ps.melt_group[ps.melt_group$Species=="Streptococcus thermophilus",]
p10<- ggplot(data=ps.melt10,aes(x=Week,y=Abundance,group=Diet,color=Diet))+
  geom_point()+
  stat_smooth(aes(fill=Diet), method = "loess", size=1) +
  scale_color_manual(values = c("#1b9e77","#d95f02")) +
  scale_fill_manual(values = c("#1b9e77","#d95f02"))+
  labs(y="Relative abundance (%)",title="Streptococcus thermophilus")+
  scale_x_discrete(labels=c("-1","0","1","2","3","4","5","6"))+
  theme_classic()+
  theme(legend.position="none",
        legend.title = element_text(size=18),
        legend.text = element_text(size=16),
        plot.title = element_text(size=18,vjust=2.5,hjust = 0.5,face="italic"),
        axis.text.x = element_text(color="black",size=14),
        axis.text.y = element_text(color="black",size=14),
        axis.title.x = element_text(size=16),
        axis.title.y = element_text(size=16,angle = 90),
        axis.line.x= element_line(size = 0.8),
        axis.line.y=element_line(size=0.8))
ps.melt11<-ps.melt_group[ps.melt_group$Species=="Faecalibacterium prausnitzii_E",]
p11<- ggplot(data=ps.melt11,aes(x=Week,y=Abundance,group=Diet,color=Diet))+
  geom_point()+
  stat_smooth(aes(fill=Diet), method = "loess", size=1) +
  scale_color_manual(values = c("#1b9e77","#d95f02")) +
  scale_fill_manual(values = c("#1b9e77","#d95f02"))+
  labs(y="Relative abundance (%)",title="Faecalibacterium prausnitzii_E")+
  scale_x_discrete(labels=c("-1","0","1","2","3","4","5","6"))+
  theme_classic()+
  theme(legend.position="none",
        legend.title = element_text(size=18),
        legend.text = element_text(size=16),
        plot.title = element_text(size=18,vjust=2.5,hjust = 0.5,face="italic"),
        axis.text.x = element_text(color="black",size=14),
        axis.text.y = element_text(color="black",size=14),
        axis.title.x = element_text(size=16),
        axis.title.y = element_text(size=16,angle = 90),
        axis.line.x= element_line(size = 0.8),
        axis.line.y=element_line(size=0.8))
ps.melt12<-ps.melt_group[ps.melt_group$Species=="Faecalibacillus intestinalis",]
p12<- ggplot(data=ps.melt12,aes(x=Week,y=Abundance,group=Diet,color=Diet))+
  geom_point()+
  stat_smooth(aes(fill=Diet), method = "loess", size=1) +
  scale_color_manual(values = c("#1b9e77","#d95f02")) +
  scale_fill_manual(values = c("#1b9e77","#d95f02"))+
  labs(y="Relative abundance (%)",title="Faecalibacillus intestinalis")+
  scale_x_discrete(labels=c("-1","0","1","2","3","4","5","6"))+
  theme_classic()+
  theme(legend.position="none",
        legend.title = element_text(size=18),
        legend.text = element_text(size=16),
        plot.title = element_text(size=18,vjust=2.5,hjust = 0.5,face="italic"),
        axis.text.x = element_text(color="black",size=14),
        axis.text.y = element_text(color="black",size=14),
        axis.title.x = element_text(size=16),
        axis.title.y = element_text(size=16,angle = 90),
        axis.line.x= element_line(size = 0.8),
        axis.line.y=element_line(size=0.8))
ps.melt13<-ps.melt_group[ps.melt_group$Species=="Faecalibacterium prausnitzii_A",]
p13<- ggplot(data=ps.melt13,aes(x=Week,y=Abundance,group=Diet,color=Diet))+
  geom_point()+
  stat_smooth(aes(fill=Diet), method = "loess", size=1) +
  scale_color_manual(values = c("#1b9e77","#d95f02")) +
  scale_fill_manual(values = c("#1b9e77","#d95f02"))+
  labs(y="Relative abundance (%)",title="Faecalibacterium prausnitzii_A")+
  scale_x_discrete(labels=c("-1","0","1","2","3","4","5","6"))+
  theme_classic()+
  theme(legend.position="none",
        legend.title = element_text(size=18),
        legend.text = element_text(size=16),
        plot.title = element_text(size=18,vjust=2.5,hjust = 0.5,face="italic"),
        axis.text.x = element_text(color="black",size=14),
        axis.text.y = element_text(color="black",size=14),
        axis.title.x = element_text(size=16),
        axis.title.y = element_text(size=16,angle = 90),
        axis.line.x= element_line(size = 0.8),
        axis.line.y=element_line(size=0.8))
ps.melt14<-ps.melt_group[ps.melt_group$Species=="Eubacterium_F sp003491505",]
p14<- ggplot(data=ps.melt14,aes(x=Week,y=Abundance,group=Diet,color=Diet))+
  geom_point()+
  stat_smooth(aes(fill=Diet), method = "loess", size=1) +
  scale_color_manual(values = c("#1b9e77","#d95f02")) +
  scale_fill_manual(values = c("#1b9e77","#d95f02"))+
  labs(y="Relative abundance (%)",title="Eubacterium_F sp003491505")+
  scale_x_discrete(labels=c("-1","0","1","2","3","4","5","6"))+
  theme_classic()+
  theme(legend.position="none",
        legend.title = element_text(size=18),
        legend.text = element_text(size=16),
        plot.title = element_text(size=16,vjust=2.5,hjust = 0.5,face="italic"),
        axis.text.x = element_text(color="black",size=14),
        axis.text.y = element_text(color="black",size=14),
        axis.title.x = element_text(size=16),
        axis.title.y = element_text(size=16,angle = 90),
        axis.line.x= element_line(size = 0.8),
        axis.line.y=element_line(size=0.8))
ps.melt15<-ps.melt_group[ps.melt_group$Species=="ER4 sp000765235",]
p15<- ggplot(data=ps.melt15,aes(x=Week,y=Abundance,group=Diet,color=Diet))+
  geom_point()+
  stat_smooth(aes(fill=Diet), method = "loess", size=1) +
  scale_color_manual(values = c("#1b9e77","#d95f02")) +
  scale_fill_manual(values = c("#1b9e77","#d95f02"))+
  labs(y="Relative abundance (%)",title="ER4 sp000765235")+
  scale_x_discrete(labels=c("-1","0","1","2","3","4","5","6"))+
  theme_classic()+
  theme(legend.position="none",
        legend.title = element_text(size=18),
        legend.text = element_text(size=16),
        plot.title = element_text(size=18,vjust=2.5,hjust = 0.5,face="italic"),
        axis.text.x = element_text(color="black",size=14),
        axis.text.y = element_text(color="black",size=14),
        axis.title.x = element_text(size=16),
        axis.title.y = element_text(size=16,angle = 90),
        axis.line.x= element_line(size = 0.8),
        axis.line.y=element_line(size=0.8))
ps.melt16<-ps.melt_group[ps.melt_group$Species=="Streptococcus ilei",]
p16<- ggplot(data=ps.melt16,aes(x=Week,y=Abundance,group=Diet,color=Diet))+
  geom_point()+
  stat_smooth(aes(fill=Diet), method = "loess", size=1) +
  scale_color_manual(values = c("#1b9e77","#d95f02")) +
  scale_fill_manual(values = c("#1b9e77","#d95f02"))+
  labs(y="Relative abundance (%)",title="Streptococcus ilei")+
  scale_x_discrete(labels=c("-1","0","1","2","3","4","5","6"))+
  theme_classic()+
  theme(legend.position="bottom",
        legend.title = element_text(size=18),
        legend.text = element_text(size=16),
        plot.title = element_text(size=18,vjust=2.5,hjust = 0.5,face="italic"),
        axis.text.x = element_text(color="black",size=14),
        axis.text.y = element_text(color="black",size=14),
        axis.title.x = element_text(size=16),
        axis.title.y = element_text(size=16,angle = 90),
        axis.line.x= element_line(size = 0.8),
        axis.line.y=element_line(size=0.8))
library(ggpubr)
ggarrange(p1,p2,p3,p4,
          p5,p6,p7,p8,
          p9,p10,p11,p12,
          p13,p14,p15,p16,
          ncol=4, nrow = 4,common.legend = TRUE)