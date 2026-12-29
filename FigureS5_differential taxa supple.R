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

#select all different species (based on post) to trace the week effect
metadata <- read.csv(file.path(data_dir, "metadata.csv"), sep = ";",
                     header = TRUE)
metadata<-metadata[1:160,]
rownames(metadata)<-metadata$sequencing.name
metadata<-metadata[metadata$Intervention=="Post",]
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

#not real changed bacteria (n=9)
ps.melt<-ps.melt_group[ps.melt_group$Species=="Ligilactobacillus ruminis",]
ggplot(data=ps.melt,aes(x=Week,y=Abundance,group=Diet,color=Diet))+
  geom_point()+
  stat_smooth(aes(fill=Diet), method = "loess", size=1) +
  scale_color_manual(values = c("#1b9e77","#d95f02")) +
  scale_fill_manual(values = c("#1b9e77","#d95f02"))+
  labs(y="Relative abundance (%)",title="Ligilactobacillus ruminis")+
  scale_x_discrete(labels=c("-1","0","1","2","3","4","5","6"))+
  theme_classic()+
  theme(legend.position="right",
        legend.title = element_text(size=18),
        legend.text = element_text(size=16),
        plot.title = element_text(size=18,vjust=2.5,hjust = 0.5,face="italic"),
        axis.text.x = element_text(color="black",size=14),
        axis.text.y = element_text(color="black",size=14),
        axis.title.x = element_text(size=16),
        axis.title.y = element_text(size=16,angle = 90),
        axis.line.x= element_line(size = 0.8),
        axis.line.y=element_line(size=0.8))

ps.melt<-ps.melt_group[ps.melt_group$Species=="Bifidobacterium catenulatum",]
ggplot(data=ps.melt,aes(x=Week,y=Abundance,group=Diet,color=Diet))+
  geom_point()+
  stat_smooth(aes(fill=Diet), method = "loess", size=1) +
  scale_color_manual(values = c("#1b9e77","#d95f02")) +
  scale_fill_manual(values = c("#1b9e77","#d95f02"))+
  labs(y="Relative abundance (%)",title="Bifidobacterium catenulatum")+
  scale_x_discrete(labels=c("-1","0","1","2","3","4","5","6"))+
  theme_classic()+
  theme(legend.position="right",
        legend.title = element_text(size=18),
        legend.text = element_text(size=16),
        plot.title = element_text(size=18,vjust=2.5,hjust = 0.5,face="italic"),
        axis.text.x = element_text(color="black",size=14),
        axis.text.y = element_text(color="black",size=14),
        axis.title.x = element_text(size=16),
        axis.title.y = element_text(size=16,angle = 90),
        axis.line.x= element_line(size = 0.8),
        axis.line.y=element_line(size=0.8))

ps.melt<-ps.melt_group[ps.melt_group$Species=="Ruminococcus_E sp003526955",]
ggplot(data=ps.melt,aes(x=Week,y=Abundance,group=Diet,color=Diet))+
  geom_point()+
  stat_smooth(aes(fill=Diet), method = "loess", size=1) +
  scale_color_manual(values = c("#1b9e77","#d95f02")) +
  scale_fill_manual(values = c("#1b9e77","#d95f02"))+
  labs(y="Relative abundance (%)",title="Ruminococcus_E sp003526955")+
  scale_x_discrete(labels=c("-1","0","1","2","3","4","5","6"))+
  theme_classic()+
  theme(legend.position="right",
        legend.title = element_text(size=18),
        legend.text = element_text(size=16),
        plot.title = element_text(size=18,vjust=2.5,hjust = 0.5,face="italic"),
        axis.text.x = element_text(color="black",size=14),
        axis.text.y = element_text(color="black",size=14),
        axis.title.x = element_text(size=16),
        axis.title.y = element_text(size=16,angle = 90),
        axis.line.x= element_line(size = 0.8),
        axis.line.y=element_line(size=0.8))

ps.melt<-ps.melt_group[ps.melt_group$Species=="Ruminococcus_D bicirculans",]
ggplot(data=ps.melt,aes(x=Week,y=Abundance,group=Diet,color=Diet))+
  geom_point()+
  stat_smooth(aes(fill=Diet), method = "loess", size=1) +
  scale_color_manual(values = c("#1b9e77","#d95f02")) +
  scale_fill_manual(values = c("#1b9e77","#d95f02"))+
  labs(y="Relative abundance (%)",title="Ruminococcus_D bicirculans")+
  scale_x_discrete(labels=c("-1","0","1","2","3","4","5","6"))+
  theme_classic()+
  theme(legend.position="right",
        legend.title = element_text(size=18),
        legend.text = element_text(size=16),
        plot.title = element_text(size=18,vjust=2.5,hjust = 0.5,face="italic"),
        axis.text.x = element_text(color="black",size=14),
        axis.text.y = element_text(color="black",size=14),
        axis.title.x = element_text(size=16),
        axis.title.y = element_text(size=16,angle = 90),
        axis.line.x= element_line(size = 0.8),
        axis.line.y=element_line(size=0.8))

ps.melt<-ps.melt_group[ps.melt_group$Species=="Coprococcus eutactus_A",]
ggplot(data=ps.melt,aes(x=Week,y=Abundance,group=Diet,color=Diet))+
  geom_point()+
  stat_smooth(aes(fill=Diet), method = "loess", size=1) +
  scale_color_manual(values = c("#1b9e77","#d95f02")) +
  scale_fill_manual(values = c("#1b9e77","#d95f02"))+
  labs(y="Relative abundance (%)",title="Coprococcus eutactus_A")+
  scale_x_discrete(labels=c("-1","0","1","2","3","4","5","6"))+
  theme_classic()+
  theme(legend.position="right",
        legend.title = element_text(size=18),
        legend.text = element_text(size=16),
        plot.title = element_text(size=18,vjust=2.5,hjust = 0.5,face="italic"),
        axis.text.x = element_text(color="black",size=14),
        axis.text.y = element_text(color="black",size=14),
        axis.title.x = element_text(size=16),
        axis.title.y = element_text(size=16,angle = 90),
        axis.line.x= element_line(size = 0.8),
        axis.line.y=element_line(size=0.8))

ps.melt<-ps.melt_group[ps.melt_group$Species=="Vescimonas sp000435555",]
ggplot(data=ps.melt,aes(x=Week,y=Abundance,group=Diet,color=Diet))+
  geom_point()+
  stat_smooth(aes(fill=Diet), method = "loess", size=1) +
  scale_color_manual(values = c("#1b9e77","#d95f02")) +
  scale_fill_manual(values = c("#1b9e77","#d95f02"))+
  labs(y="Relative abundance (%)",title="Vescimonas sp000435555")+
  scale_x_discrete(labels=c("-1","0","1","2","3","4","5","6"))+
  theme_classic()+
  theme(legend.position="right",
        legend.title = element_text(size=18),
        legend.text = element_text(size=16),
        plot.title = element_text(size=18,vjust=2.5,hjust = 0.5,face="italic"),
        axis.text.x = element_text(color="black",size=14),
        axis.text.y = element_text(color="black",size=14),
        axis.title.x = element_text(size=16),
        axis.title.y = element_text(size=16,angle = 90),
        axis.line.x= element_line(size = 0.8),
        axis.line.y=element_line(size=0.8))

ps.melt<-ps.melt_group[ps.melt_group$Species=="Agathobacter sp000434275",]
ggplot(data=ps.melt,aes(x=Week,y=Abundance,group=Diet,color=Diet))+
  geom_point()+
  stat_smooth(aes(fill=Diet), method = "loess", size=1) +
  scale_color_manual(values = c("#1b9e77","#d95f02")) +
  scale_fill_manual(values = c("#1b9e77","#d95f02"))+
  labs(y="Relative abundance (%)",title="Agathobacter sp000434275")+
  scale_x_discrete(labels=c("-1","0","1","2","3","4","5","6"))+
  theme_classic()+
  theme(legend.position="right",
        legend.title = element_text(size=18),
        legend.text = element_text(size=16),
        plot.title = element_text(size=18,vjust=2.5,hjust = 0.5,face="italic"),
        axis.text.x = element_text(color="black",size=14),
        axis.text.y = element_text(color="black",size=14),
        axis.title.x = element_text(size=16),
        axis.title.y = element_text(size=16,angle = 90),
        axis.line.x= element_line(size = 0.8),
        axis.line.y=element_line(size=0.8))

ps.melt<-ps.melt_group[ps.melt_group$Species=="Blautia_A sp900548245",]
ggplot(data=ps.melt,aes(x=Week,y=Abundance,group=Diet,color=Diet))+
  geom_point()+
  stat_smooth(aes(fill=Diet), method = "loess", size=1) +
  scale_color_manual(values = c("#1b9e77","#d95f02")) +
  scale_fill_manual(values = c("#1b9e77","#d95f02"))+
  labs(y="Relative abundance (%)",title="Blautia_A sp900548245")+
  scale_x_discrete(labels=c("-1","0","1","2","3","4","5","6"))+
  theme_classic()+
  theme(legend.position="right",
        legend.title = element_text(size=18),
        legend.text = element_text(size=16),
        plot.title = element_text(size=18,vjust=2.5,hjust = 0.5,face="italic"),
        axis.text.x = element_text(color="black",size=14),
        axis.text.y = element_text(color="black",size=14),
        axis.title.x = element_text(size=16),
        axis.title.y = element_text(size=16,angle = 90),
        axis.line.x= element_line(size = 0.8),
        axis.line.y=element_line(size=0.8))

ps.melt<-ps.melt_group[ps.melt_group$Species=="Acetatifactor intestinalis",]
ggplot(data=ps.melt,aes(x=Week,y=Abundance,group=Diet,color=Diet))+
  geom_point()+
  stat_smooth(aes(fill=Diet), method = "loess", size=1) +
  scale_color_manual(values = c("#1b9e77","#d95f02")) +
  scale_fill_manual(values = c("#1b9e77","#d95f02"))+
  labs(y="Relative abundance (%)",title="Acetatifactor intestinalis")+
  scale_x_discrete(labels=c("-1","0","1","2","3","4","5","6"))+
  theme_classic()+
  theme(legend.position="right",
        legend.title = element_text(size=18),
        legend.text = element_text(size=16),
        plot.title = element_text(size=18,vjust=2.5,hjust = 0.5,face="italic"),
        axis.text.x = element_text(color="black",size=14),
        axis.text.y = element_text(color="black",size=14),
        axis.title.x = element_text(size=16),
        axis.title.y = element_text(size=16,angle = 90),
        axis.line.x= element_line(size = 0.8),
        axis.line.y=element_line(size=0.8))
