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

mytheme<-theme(strip.text.x = element_text(color="black",size=10),
               strip.placement = "outside",
               axis.line=element_line(colour="black",linewidth=1),plot.title = element_text(hjust = 0.5),
               axis.title.x = element_blank(),
               axis.title.y = element_text(colour="black",family="Arial",size = 16),
               axis.text.x.bottom = element_text(colour="black",family="Arial",size=10),
               axis.text.y=element_text(colour="black",family="Arial",size=14),
               axis.ticks.x=element_blank(),
               legend.title =element_text(colour="black",family="Arial",size = 16), 
               legend.text=element_text(colour="black",family="Arial",size = 11,face='italic'),
               title=element_text(colour="black",family="Arial",size = 16),
               legend.position = "none")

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
Tax<-as.data.frame(Tax)
rownames(Tax)<-Tax$user_genome
Tax<-Tax[,-1]

#metadata
metadata <- read.csv(file.path(data_dir, "metadata.csv"), sep = ";",
                     header = TRUE)
metadata<-metadata[1:160,]
rownames(metadata)<-metadata$sequencing.name
metadata$Week<-factor(metadata$Week,levels=c("w.-1","w.0","w.1","w.2","w.3","w.4","w.5","w.6"))
metadata$Diet<-factor(metadata$Diet,levels=c("NP","RP"))
metadata$Subject<-factor(metadata$Subject,levels=c("1","3","5","7","9","11","13","15","17","19","4","6","8","10","12","14","16","18","20","22"))
metadata$Group<-factor(metadata$Group,levels=c("NPw.-1","NPw.0","NPw.1","NPw.2","NPw.3","NPw.4","NPw.5","NPw.6",
                                               "RPw.-1","RPw.0","RPw.1","RPw.2","RPw.3","RPw.4","RPw.5","RPw.6"))  
#phyloseq
OTU = otu_table(as.matrix(MAG), taxa_are_rows = TRUE)
TAX = tax_table(as.matrix(Tax))
SAMPLE <- sample_data(metadata)

ps <- phyloseq(OTU, TAX, SAMPLE)

#phylum
ps.rel = transform_sample_counts(ps, function(x) x/sum(x)*100)
glom <- tax_glom(ps.rel, taxrank = 'phylum', NArm = FALSE)
ps.melt <- psmelt(glom)
ps.melt$phylum <- as.character(ps.melt$phylum)

ps.melt <- ps.melt %>%
  group_by(Group,phylum) %>%
  mutate(median=median(Abundance))

keep <- unique(ps.melt$phylum[ps.melt$median > 1])
ps.melt$phylum[!(ps.melt$phylum %in% keep)] <- "< 1%"

ps.melt_phylum1 <- ps.melt %>%
  group_by(sample.name,Group,Diet,Week,Subject,phylum) %>%
  summarise(Abundance=sum(Abundance))

ps.melt_phylum1$phylum <- factor(ps.melt_phylum1$phylum)

levels(ps.melt_phylum1$phylum)
ps.melt_phylum1$phylum <- factor(ps.melt_phylum1$phylum,
                                 levels = c("Bacillota_A","Actinomycetota","Bacillota","Bacteroidota",    
                                            "Bacillota_C","< 1%" ))

#phylum_single
ps.melt_phylum1_NP<-ps.melt_phylum1[ps.melt_phylum1$Diet=="NP",]
ps.melt_phylum1_RP<-ps.melt_phylum1[ps.melt_phylum1$Diet=="RP",]

p1<-ggplot(ps.melt_phylum1_NP, aes(x = sample.name, y = Abundance, fill = phylum)) +
  scale_fill_manual(values=c("#836A94","#E6B260","#1F78B4","#33A02C","#B2DF8A","#B15928",
                             "#A6CEE3","#FB9A99","#B8B8B8"))+
  geom_bar(stat = "identity", aes(fill=phylum)) +
  facet_wrap(~Subject, scales= "free_x", nrow=1)+
  labs(X="",y="%",title="NP")  + labs(fill = "Phylum")+
  theme_classic()+
  scale_y_continuous(expand = c(0, 2))+
  theme(strip.text.x = element_text(color="black",size=10),
        strip.placement = "outside",
        axis.line=element_line(colour="black",size=1),plot.title = element_text(hjust = 0.5),
        axis.title.x = element_blank(),
        axis.title.y = element_text(colour="black",family="Arial",size = 16),
        axis.text.x.bottom = element_blank(),
        axis.text.y=element_text(colour="black",family="Arial",size=14),
        axis.ticks.x=element_blank(),
        legend.title =element_text(colour="black",family="Arial",size = 16), 
        legend.text=element_text(colour="black",family="Arial",size = 13,face='italic'),
        title=element_text(colour="black",family="Arial",size = 16),
        legend.position = "none")

p2<-ggplot(ps.melt_phylum1_RP, aes(x = sample.name, y = Abundance, fill = phylum)) +
  scale_fill_manual(values=c("#836A94","#E6B260","#1F78B4","#33A02C","#B2DF8A","#B15928",
                             "#A6CEE3","#FB9A99","#B8B8B8"))+
  geom_bar(stat = "identity", aes(fill=phylum)) +
  facet_wrap(~Subject, scales= "free_x", nrow=1)+
  labs(X="",y="%",title="RP")  + labs(fill = "Phylum")+
  theme_classic()+
  scale_y_continuous(expand = c(0, 2))+
  theme(strip.text.x = element_text(color="black",size=10),
        strip.placement = "outside",
        axis.line=element_line(colour="black",size=1),plot.title = element_text(hjust = 0.5),
        axis.title.x = element_blank(),
        axis.title.y = element_text(colour="black",family="Arial",size = 16),
        axis.text.x.bottom = element_blank(),
        axis.text.y=element_text(colour="black",family="Arial",size=14),
        axis.ticks.x=element_blank(),
        legend.title =element_text(colour="black",family="Arial",size = 16), 
        legend.text=element_text(colour="black",family="Arial",size = 13,face='italic'),
        title=element_text(colour="black",family="Arial",size = 16),
        legend.position = "none")
library(ggpubr)
ggarrange(p1,p2,
          ncol = 1, nrow = 2,
          common.legend = TRUE, legend = "bottom")

#species
ps.rel = transform_sample_counts(ps, function(x) x/sum(x)*100)
glom <- tax_glom(ps.rel, taxrank = 'species', NArm = FALSE)
ps.melt <- psmelt(glom)
ps.melt$species <- as.character(ps.melt$species)

ps.melt <- ps.melt %>%
  group_by(Group,species) %>%
  mutate(median=median(Abundance))

keep <- unique(ps.melt$species[ps.melt$median > 1])
ps.melt$species[!(ps.melt$species %in% keep)] <- "<1%"

ps.melt_species1 <- ps.melt %>%
  group_by(sample.name,Group,Diet,Week,Subject,species) %>%
  summarise(Abundance=sum(Abundance))

ps.melt_species1$species <- as.factor(ps.melt_species1$species)
levels(ps.melt_species1$species)

ps.melt_species1$species <- factor(ps.melt_species1$species,
                                         levels = c("Blautia_A wexlerae","Fusicatenibacter saccharivorans",
                                                    "Anaerostipes hadrus",            
                                                    "Agathobacter rectalis","Ruminococcus_E bromii_B","Anaerobutyricum hallii",         
                                                    "Bifidobacterium adolescentis","Anaerostipes hadrus_A", "Streptococcus thermophilus",  
                                                    "Blautia_A massiliensis","Bifidobacterium longum",              
                                                    "Blautia_A sp900066335", "Faecalibacterium prausnitzii_E",
                                                    "Blautia_A sp000436615",  "Dorea_A longicatena", "Faecalibacterium prausnitzii_D",           
                                                    "CAG-41 sp900066215","Coprococcus eutactus_A",         
                                                    "Faecalibacillus intestinalis",   
                                                    "Faecalibacterium duncaniae","Faecalibacterium prausnitzii_A", 
                                                    "Faecalibacterium sp900539945",
                                                    "Gemmiger qucibialis","KLE1615 sp900066985", "Prevotella copri_B",           
                                                    "Mediterraneibacter faecis","Oliverpabstia intestinalis",     
                                                    "Streptococcus salivarius", "Bariatricus comes_A","Agathobacter faecis","Blautia_A faecis","<1%"))

#species_single
ps.melt_species1_NP<-ps.melt_species1[ps.melt_species1$Diet=="NP",]
ps.melt_species1_RP<-ps.melt_species1[ps.melt_species1$Diet=="RP",]

p1<-ggplot(ps.melt_species1_NP, aes(x = sample.name, y = Abundance, fill = species)) +
  scale_fill_manual(values=c("#33A02C","#A6CEE3","#1F78B4","#B2DF8A","#FB9A99","#E31A1C",
                             "#FDBF6F","#FF7F00","#CAB2D6","#6A3D9A","#FFFF99","#B15928",
                             "#33A02C","#A6CEE3","#1F78B4","#B2DF8A","#FB9A99","#E31A1C",
                             "#FDBF6F","#FF7F00","#CAB2D6","#6A3D9A","#FFFF99","#B15928",
                             "#33A02C","#A6CEE3","#1F78B4","#B2DF8A","#FB9A99","#E31A1C",
                             "#FDBF6F","#B8B8B8"))+
  geom_bar(stat = "identity", aes(fill=species)) +
  facet_wrap(~Subject, scales= "free_x", nrow=1)+
  labs(X="",y="%",title="NP")  + labs(fill = "Species")+
  theme_classic()+
  scale_y_continuous(expand = c(0, 2))+
  theme(strip.text.x = element_text(color="black",size=10),
        strip.placement = "outside",
        axis.line=element_line(colour="black",size=1),plot.title = element_text(hjust = 0.5),
        axis.title.x = element_blank(),
        axis.title.y = element_text(colour="black",family="Arial",size = 16),
        axis.text.x.bottom = element_blank(),
        axis.text.y=element_text(colour="black",family="Arial",size=14),
        axis.ticks.x=element_blank(),
        legend.title =element_text(colour="black",family="Arial",size = 16), 
        legend.text=element_text(colour="black",family="Arial",size = 10,face='italic'),
        title=element_text(colour="black",family="Arial",size = 16),
        legend.position = "none")

#RP
ps.melt_species1_RP$species <- factor(ps.melt_species1_RP$species)
levels(ps.melt_species1_RP$species)

p2<-ggplot(ps.melt_species1_RP, aes(x = sample.name, y = Abundance, fill = species)) +
  scale_fill_manual(values=c("#33A02C","#A6CEE3","#1F78B4","#B2DF8A","#FB9A99","#E31A1C",
                             "#FDBF6F","#FF7F00","#CAB2D6","#6A3D9A","#FFFF99","#B15928",
                             "#33A02C","#A6CEE3","#1F78B4","#B2DF8A","#FB9A99","#E31A1C",
                             "#FDBF6F","#FF7F00","#CAB2D6","#6A3D9A","#FFFF99","#B15928",
                             "#33A02C","#A6CEE3","#1F78B4","#B2DF8A","#FB9A99","#E31A1C",
                             "#FDBF6F","#B8B8B8"))+
  geom_bar(stat = "identity", aes(fill=species)) +
  facet_wrap(~Subject, scales= "free_x", nrow=1)+
  labs(X="",y="%",title="RP")  + labs(fill = "Species")+
  theme_classic()+
  scale_y_continuous(expand = c(0, 2))+
  theme(strip.text.x = element_text(color="black",size=10),
        strip.placement = "outside",
        axis.line=element_line(colour="black",size=1),plot.title = element_text(hjust = 0.5),
        axis.title.x = element_blank(),
        axis.title.y = element_text(colour="black",family="Arial",size = 16),
        axis.text.x.bottom = element_blank(),
        axis.text.y=element_text(colour="black",family="Arial",size=14),
        axis.ticks.x=element_blank(),
        legend.title =element_text(colour="black",family="Arial",size = 16), 
        legend.text=element_text(colour="black",family="Arial",size = 10,face='italic'),
        title=element_text(colour="black",family="Arial",size = 16),
        legend.position = "none")
library(ggpubr)
ggarrange(p1,p2,
          ncol = 1, nrow = 2,
          common.legend = TRUE, legend = "bottom")
