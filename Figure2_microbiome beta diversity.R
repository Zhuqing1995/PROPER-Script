Sys.setenv(LANG="en")
topptx(file="Figure_microbiome beta diversity.pptx", width=6, height=4,append=T)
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
library(ggalt)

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

#metadata
metadata <- read.csv(file.path(data_dir, "metadata.csv"), sep = ";",
                     header = TRUE)
metadata<-metadata[1:160,]

del<-which(metadata$Week==c("w.-1"))
metadata<-metadata[-del,]
del<-which(metadata$Week==c("w.0"))
metadata<-metadata[-del,]

rownames(metadata)<-metadata$sequencing.name

#phyloseq
OTU = otu_table(as.matrix(MAG), taxa_are_rows = TRUE)
TAX = tax_table(as.matrix(Tax))
SAMPLE <- sample_data(metadata)

ps <- phyloseq(OTU, TAX, SAMPLE)

#beta diversity
#bray distance
min(sample_sums(ps))
ps.rarefied = rarefy_even_depth(ps, rngseed=1, sample.size=1300, replace=F)

dist_bray = phyloseq::distance(ps.rarefied, method="bray")
ordination_bray = ordinate(ps.rarefied, method="PCoA", distance=dist_bray)
metadata <- data.frame(sample_data(ps.rarefied))
test.adonis<-adonis2(dist_bray ~ Diet+Week+Subject, data = metadata,by="term")

r2table<-data.frame(var=c("Diet", "Week", "Subject", "Residuals"), Adj_R2=test.adonis$R2[1:4])
head(r2table)
r2table$var <- factor(r2table$var, levels = c("Residuals","Week","Diet","Subject"))

ptable<-data.frame(var=c("Diet", "Week", "Subject", "Residuals"), pvalue=test.adonis$`Pr(>F)`[1:4])
ptable$var <- factor(ptable$var, levels = c("Residuals","Week","Diet","Subject"))

#bar plot
ggplot(data = r2table, aes(x= var, y= Adj_R2)) +
  geom_bar(stat = "identity", color="lightblue", fill="lightblue", position=position_dodge()) +
  labs(x = "", y = "", title = "Adjusted R-squared") +
  geom_text(aes(label = paste0("P=", signif(ptable$pvalue, 3),", R2=", round(Adj_R2, 3)),
                y = Adj_R2 + 0.04),
            vjust=0.5, color="black", size=4)+
  coord_flip() + 
  theme_classic() +
  theme(plot.title=element_text(colour="black",family="Arial",size = 16,vjust=2.5,hjust = 0.5),
        axis.text.x=element_text(colour="black",family="Arial",size=14),
        axis.text.y=element_text(colour="black",family="Arial",size=14),
        legend.position = "none")

#PCoA with center_diet
#bray
dist = phyloseq::distance(ps.rarefied, method="bray")
adonis2(dist ~ Diet, data = metadata)

pcoa<-cmdscale(dist,k=3,eig=T)
pcs<-as.data.frame(pcoa$points)
colnames(pcs)<-c("x","y","z")
eig<-pcoa$eig

points<-merge(pcs,metadata,by="row.names")
var_color<-eval(substitute(get("Diet")),points)

centroids<-aggregate(cbind(x,y)~var_color,data=points,mean)
colnames(centroids)<-c("Diet","x","y")
points<-merge(points,centroids,by="Diet",suffixes=c("",".centroid"))
points$Diet<-factor(points$Diet,levels=c("NP","RP"))

var_color<-eval(substitute(get("Diet")),points)

ggplot(points,aes(x=x,y=y,fill=Diet,color=Diet))+xlim(-0.35, 0.35)+ylim(-0.3, 0.3)+
  geom_segment(aes(x=x.centroid,y=y.centroid,xend=x,yend=y))+
  geom_point(alpha=0.8,size=2.5,aes(color=Diet))+
  scale_fill_manual(values=c("#1b9e77","#d95f02"))+
  scale_color_manual(values=c("#1b9e77","#d95f02"))+
  geom_text(aes(label = "P=0.001,R2=0.064"),x = -0.18, y = -0.25, color = "red",family = "Arial",size=4)+
  labs(x=paste0("PCoA 1(",round(100*eig[1]/sum(eig),1)," %)"),
       y=paste0("PCoA 2(",round(100*eig[2]/sum(eig),1)," %)"),title="Bray Curtis
(w.1~w.6)")+
  theme_classic()+mytheme+stat_ellipse(level=0.6,geom="polygon",alpha=1/12)

#jaccard
dist = phyloseq::distance(ps.rarefied, method="jaccard",binary=TRUE)
adonis2(dist ~ Diet, data = metadata)

pcoa<-cmdscale(dist,k=3,eig=T)
pcs<-as.data.frame(pcoa$points)
colnames(pcs)<-c("x","y","z")
eig<-pcoa$eig

points<-merge(pcs,metadata,by="row.names")
var_color<-eval(substitute(get("Diet")),points)

centroids<-aggregate(cbind(x,y)~var_color,data=points,mean)
colnames(centroids)<-c("Diet","x","y")
points<-merge(points,centroids,by="Diet",suffixes=c("",".centroid"))
points$Diet<-factor(points$Diet,levels=c("NP","RP"))

var_color<-eval(substitute(get("Diet")),points)

ggplot(points,aes(x=x,y=y,fill=Diet,color=Diet))+xlim(-0.5, 0.2)+ylim(-0.4, 0.2)+
  geom_segment(aes(x=x.centroid,y=y.centroid,xend=x,yend=y))+
  geom_point(alpha=0.8,size=2.5,aes(color=Diet))+
  scale_fill_manual(values=c("#1b9e77","#d95f02"))+
  scale_color_manual(values=c("#1b9e77","#d95f02"))+
  geom_text(aes(label = "P=0.001,R2=0.052"),x = -0.3, y = -0.25, color = "red",family = "Arial",size=4)+
  labs(x=paste0("PCoA 1(",round(100*eig[1]/sum(eig),1)," %)"),
       y=paste0("PCoA 2(",round(100*eig[2]/sum(eig),1)," %)"),title="Binary Jaccard
(w.1~w.6)")+
  theme_classic()+mytheme+stat_ellipse(level=0.6,geom="polygon",alpha=1/12)

#PCoA bray curtis_each week
metadata <- read.csv(file.path(data_dir, "metadata.csv"), sep = ";",
                     header = TRUE)
metadata<-metadata[1:160,]
rownames(metadata)<-metadata$sequencing.name

OTU = otu_table(as.matrix(MAG), taxa_are_rows = TRUE)
TAX = tax_table(as.matrix(Tax))
SAMPLE <- sample_data(metadata)

ps <- phyloseq(OTU, TAX, SAMPLE)

min(sample_sums(ps))
ps.rarefied = rarefy_even_depth(ps, rngseed=1, sample.size=1300, replace=F)

ps.rarefiedweek <- subset_samples(ps.rarefied, Week == "w.-1")
dist_bray = phyloseq::distance(ps.rarefiedweek, method="bray")
metadata <- data.frame(sample_data(ps.rarefiedweek))
adonis2(dist_bray ~ Diet, data = metadata)

ordination_bray = ordinate(ps.rarefiedweek, method="PCoA", distance=dist_bray)
plot_ordination(ps.rarefiedweek, ordination_bray, color="Diet")+xlim(-0.4, 0.4)+ylim(-0.4, 0.4)+
  geom_text(aes(label = "P=0.841,R2=0.042"),x = -0.2, y = -0.35, color = "black",family = "Arial",size=4)+
  theme_classic()+
  theme(strip.background = element_blank(),legend.position = "none")+
  scale_color_brewer(palette="Dark2")+
  geom_point(size = 3)+geom_vline(xintercept=0,lty=2,col="grey50")+
  geom_hline(yintercept=0,lty=2,col="grey50")+labs(title="week-1") +
  mytheme+
  stat_ellipse(level=0.8)

ps.rarefiedweek <- subset_samples(ps.rarefied, Week == "w.0")
dist_bray = phyloseq::distance(ps.rarefiedweek, method="bray")
metadata <- data.frame(sample_data(ps.rarefiedweek))
adonis2(dist_bray ~ Diet, data = metadata)

ordination_bray = ordinate(ps.rarefiedweek, method="PCoA", distance=dist_bray)
plot_ordination(ps.rarefiedweek, ordination_bray, color="Diet")+xlim(-0.4, 0.4)+ylim(-0.4, 0.4)+
  geom_text(aes(label = "P=0.565,R2=0.049"),x = -0.2, y = -0.35, color = "black",family = "Arial",size=4)+
  theme_classic()+
  theme(strip.background = element_blank(),legend.position = "none")+
  scale_color_brewer(palette="Dark2")+
  geom_point(size = 3)+geom_vline(xintercept=0,lty=2,col="grey50")+
  geom_hline(yintercept=0,lty=2,col="grey50")+labs(title="week0") +
  mytheme+
  stat_ellipse(level=0.8)

ps.rarefiedweek <- subset_samples(ps.rarefied, Week == "w.1")
dist_bray = phyloseq::distance(ps.rarefiedweek, method="bray")
metadata <- data.frame(sample_data(ps.rarefiedweek))
adonis2(dist_bray ~ Diet, data = metadata)

ordination_bray = ordinate(ps.rarefiedweek, method="PCoA", distance=dist_bray)
plot_ordination(ps.rarefiedweek, ordination_bray, color="Diet")+xlim(-0.4, 0.4)+ylim(-0.4, 0.4)+
  geom_text(aes(label = "P=0.073,R2=0.07"),x = -0.2, y = -0.35, color = "black",family = "Arial",size=4)+
  theme_classic()+
  theme(strip.background = element_blank(),legend.position = "none")+
  scale_color_brewer(palette="Dark2")+
  geom_point(size = 3)+geom_vline(xintercept=0,lty=2,col="grey50")+
  geom_hline(yintercept=0,lty=2,col="grey50")+labs(title="week1") +
  mytheme+
  stat_ellipse(level=0.8)

ps.rarefiedweek <- subset_samples(ps.rarefied, Week == "w.2")
dist_bray = phyloseq::distance(ps.rarefiedweek, method="bray")
metadata <- data.frame(sample_data(ps.rarefiedweek))
adonis2(dist_bray ~ Diet, data = metadata)

ordination_bray = ordinate(ps.rarefiedweek, method="PCoA", distance=dist_bray)
plot_ordination(ps.rarefiedweek, ordination_bray, color="Diet")+xlim(-0.4, 0.4)+ylim(-0.4, 0.4)+
  geom_text(aes(label = "P=0.033,R2=0.077"),x = -0.2, y = -0.35, color = "red",family = "Arial",size=4)+
  theme_classic()+
  theme(strip.background = element_blank(),legend.position = "none")+
  scale_color_brewer(palette="Dark2")+
  geom_point(size = 3)+geom_vline(xintercept=0,lty=2,col="grey50")+
  geom_hline(yintercept=0,lty=2,col="grey50")+labs(title="week2") +
  mytheme+
  stat_ellipse(level=0.8)

ps.rarefiedweek <- subset_samples(ps.rarefied, Week == "w.3")
dist_bray = phyloseq::distance(ps.rarefiedweek, method="bray")
metadata <- data.frame(sample_data(ps.rarefiedweek))
adonis2(dist_bray ~ Diet, data = metadata)

ordination_bray = ordinate(ps.rarefiedweek, method="PCoA", distance=dist_bray)
plot_ordination(ps.rarefiedweek, ordination_bray, color="Diet")+xlim(-0.4, 0.4)+ylim(-0.4, 0.4)+
  geom_text(aes(label = "P=0.109,R2=0.067"),x = -0.2, y = -0.35, color = "black",family = "Arial",size=4)+
  theme_classic()+
  theme(strip.background = element_blank(),legend.position = "none")+
  scale_color_brewer(palette="Dark2")+
  geom_point(size = 3)+geom_vline(xintercept=0,lty=2,col="grey50")+
  geom_hline(yintercept=0,lty=2,col="grey50")+labs(title="week3") +
  mytheme+
  stat_ellipse(level=0.8)

ps.rarefiedweek <- subset_samples(ps.rarefied, Week == "w.4")
dist_bray = phyloseq::distance(ps.rarefiedweek, method="bray")
metadata <- data.frame(sample_data(ps.rarefiedweek))
adonis2(dist_bray ~ Diet, data = metadata)

ordination_bray = ordinate(ps.rarefiedweek, method="PCoA", distance=dist_bray)
plot_ordination(ps.rarefiedweek, ordination_bray, color="Diet")+xlim(-0.4, 0.4)+ylim(-0.4, 0.4)+
  geom_text(aes(label = "P=0.065,R2=0.072"),x = -0.2, y = -0.35, color = "black",family = "Arial",size=4)+
  theme_classic()+
  theme(strip.background = element_blank(),legend.position = "none")+
  scale_color_brewer(palette="Dark2")+
  geom_point(size = 3)+geom_vline(xintercept=0,lty=2,col="grey50")+
  geom_hline(yintercept=0,lty=2,col="grey50")+labs(title="week4") +
  mytheme+
  stat_ellipse(level=0.8)

ps.rarefiedweek <- subset_samples(ps.rarefied, Week == "w.5")
dist_bray = phyloseq::distance(ps.rarefiedweek, method="bray")
metadata <- data.frame(sample_data(ps.rarefiedweek))
adonis2(dist_bray ~ Diet, data = metadata)

ordination_bray = ordinate(ps.rarefiedweek, method="PCoA", distance=dist_bray)
plot_ordination(ps.rarefiedweek, ordination_bray, color="Diet")+xlim(-0.4, 0.4)+ylim(-0.4, 0.4)+
  geom_text(aes(label = "P=0.014,R2=0.084"),x = -0.2, y = -0.35, color = "red",family = "Arial",size=4)+
  theme_classic()+
  theme(strip.background = element_blank(),legend.position = "none")+
  scale_color_brewer(palette="Dark2")+
  geom_point(size = 3)+geom_vline(xintercept=0,lty=2,col="grey50")+
  geom_hline(yintercept=0,lty=2,col="grey50")+labs(title="week5") +
  mytheme+
  stat_ellipse(level=0.8)

ps.rarefiedweek <- subset_samples(ps.rarefied, Week == "w.6")
dist_bray = phyloseq::distance(ps.rarefiedweek, method="bray")
metadata <- data.frame(sample_data(ps.rarefiedweek))
adonis2(dist_bray ~ Diet, data = metadata)

ordination_bray = ordinate(ps.rarefiedweek, method="PCoA", distance=dist_bray)
plot_ordination(ps.rarefiedweek, ordination_bray, color="Diet")+xlim(-0.4, 0.4)+ylim(-0.4, 0.4)+
  geom_text(aes(label = "P=0.019,R2=0.078"),x = -0.2, y = -0.35, color = "red",family = "Arial",size=4)+
  theme_classic()+
  theme(strip.background = element_blank())+
  scale_color_brewer(palette="Dark2")+
  geom_point(size = 3)+geom_vline(xintercept=0,lty=2,col="grey50")+
  geom_hline(yintercept=0,lty=2,col="grey50")+labs(title="week6") +
  mytheme+
  stat_ellipse(level=0.8)
