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

install.packages("rlang")

#read parquet file in R
getwd()
setwd("C:/Users/rcj140/OneDrive - University of Copenhagen/Chapter3-Clinical trial/5.GM data/")
setwd("E:/UCPH backup/Chapter3-Clinical trial/5.GM data/")

data_dir <- "atlas_zhuqing/"
atlas_version <- "v2.17"

files <- yaml::yaml.load_file("E:/UCPH backup/Chapter3-Clinical trial/5.GM data/atlas_zhuqing/atlas_output_files.yaml")[[atlas_version]]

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

#alpha figure with line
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
rich = estimate_richness(ps.rarefied, measures = c("Observed","Shannon"))
rich<-data.frame(rich,ps.rarefied@sam_data[,2:5])

rich1 <- unite(rich, "group", Diet,Week, sep = "_", remove = FALSE)
Observed_mean <- aggregate(rich1$Observed, by = list(rich1$group), FUN = mean)
names(Observed_mean)<-  c('sample','Observed_mean' )
Observed_mean_sd<-aggregate(rich1$Observed, by = list(rich1$group), FUN = sd)
names(Observed_mean_sd)<-  c('sample','Observed_mean_sd' )
Observed <- merge(Observed_mean, Observed_mean_sd, by = 'sample')
Observed<-separate(Observed, sample, into=c("Diet","Week"), sep="_",remove=FALSE)
Observed$Week<-str_replace(Observed$Week,"w.","")

ggplot(Observed,aes(x=Week,y=Observed_mean,colour=Diet,group=Diet))+
  geom_line(size=1)+geom_point(size=2)+
  geom_errorbar(aes(ymin=Observed_mean-Observed_mean_sd, 
                    ymax=Observed_mean+Observed_mean_sd),size=0.6,width=0.2)+ylim(50,125)+
  scale_color_manual(values=c("#1b9e77","#d95f02"))+
  theme_classic()+labs(y="Observed")+
  theme(legend.position="right",legend.text=element_text(size=14),legend.title =element_text(size=16),
        axis.text.x = element_text(color="black",size=14),
        axis.text.y = element_text(color="black",size=14),
        axis.title.x = element_text(size=16),
        axis.title.y = element_text(size=16,angle = 90),
        axis.line.x= element_line(linewidth = 0.6),
        axis.line.y=element_line(linewidth=0.6))

Shannon_mean <- aggregate(rich1$Shannon, by = list(rich1$group), FUN = mean)
names(Shannon_mean)<-  c('sample','Shannon_mean' )
Shannon_mean_sd<-aggregate(rich1$Shannon, by = list(rich1$group), FUN = sd)
names(Shannon_mean_sd)<-  c('sample','Shannon_mean_sd' )
Shannon <- merge(Shannon_mean, Shannon_mean_sd, by = 'sample')
Shannon<-separate(Shannon, sample, into=c("Diet","Week"), sep="_",remove=FALSE)
Shannon$Week<-str_replace(Shannon$Week,"w.","")

ggplot(Shannon,aes(x=Week,y=Shannon_mean,colour=Diet,group=Diet))+
  geom_line(size=1)+geom_point(size=2)+
  geom_errorbar(aes(ymin=Shannon_mean-Shannon_mean_sd, 
                    ymax=Shannon_mean+Shannon_mean_sd),size=0.6,width=0.2)+ylim(3,4.3)+
  scale_color_manual(values=c("#1b9e77","#d95f02"))+
  theme_classic()+labs(y="Shannon")+
  theme(legend.position="right",legend.text=element_text(size=14),legend.title =element_text(size=16),
        axis.text.x = element_text(color="black",size=14),
        axis.text.y = element_text(color="black",size=14),
        axis.title.x = element_text(size=16),
        axis.title.y = element_text(size=16,angle = 90),
        axis.line.x= element_line(linewidth = 0.6),
        axis.line.y=element_line(linewidth=0.6))

#alpha diversity wilcox.test
metadata <- read.csv(file.path(data_dir, "metadata.csv"), sep = ";",
                     header = TRUE)
metadata<-metadata[1:160,]
rownames(metadata)<-metadata$sequencing.name

#diet or week effect
metadata<-metadata[metadata$Diet=="RP",]

OTU = otu_table(as.matrix(MAG), taxa_are_rows = TRUE)
TAX = tax_table(as.matrix(Tax))
SAMPLE <- sample_data(metadata)

ps <- phyloseq(OTU, TAX, SAMPLE)

min(sample_sums(ps))
ps.rarefied = rarefy_even_depth(ps, rngseed=1, sample.size=1300, replace=F)
rich = estimate_richness(ps.rarefied, measures = c("Observed","Shannon"))
rich<-data.frame(rich,ps.rarefied@sam_data[,2:5])

pairwise.wilcox.test(rich$Observed,rich$Diet)

#alpha diversity lme-week effect
Sys.setenv(LANG="en")
install.packages("nlme")
library(nlme)
library(magrittr)

rich$Diet<-factor(rich$Diet,levels=c("NP","RP"))
rich$Week <- str_replace(rich$Week, "w.", "")
rich$Week<-factor(rich$Week,levels=c("-1","0","1","2","3","4","5","6"))
richfromzero <- rich[rich$Week != "-1", ]

#NP as example
rich1<-subset(richfromzero,grepl("NP", Diet))
rich2<-subset(rich,grepl("NP", Diet))

rich1$Week %<>% as.character %<>% as.integer

model<-lme(Observed ~ Week,data=rich1,random=~1|Subject)
summary(model)
anova(model)

#dbRDA-week effect
MAG_table<-data.frame(otu_table(ps.rarefied))
MAG_table <- MAG_table[rowSums(MAG_table)>0,]
MAG_table<-data.frame(t(MAG_table))
MAG_table_h<-decostand(MAG_table,method = 'hellinger')
decorana(MAG_table_h)
MAG_table_h <- as.matrix(MAG_table_h)

env<-data.frame(sample_data(ps.rarefied))
env$Subject<-as.factor(env$Subject)
env$Diet<-as.factor(env$Diet)
env$Week<-as.factor(env$Week)
env$Intervention<-as.factor(env$Intervention)
env$Time<-as.factor(env$Time)
env <- subset(env, select = c(Subject,Diet, Week,Intervention,Time))

dis_bray <- vegdist(MAG_table_h, method = 'bray')

#week
db_rda <- capscale(MAG_table_h~Week+Condition(Subject), env, distance = 'bray', add = TRUE)
anova.cca(db_rda,by="term",permutations = 999)


db_rda_vp <- varpart(dis_bray, env['Week'], 
                     env['Subject'],scale = FALSE, add = TRUE)
db_rda_vp

#dbRDA-plot
db_rda.scaling1 <- summary(db_rda, scaling = 1)
db_rda.site <- data.frame(db_rda.scaling1$sites)[1:2]
db_rda.env <- data.frame(db_rda.scaling1$biplot)[1:2]

#add names and groups
rownames(db_rda.env)

rownames(db_rda.site)
db_rda.site$name <- rownames(db_rda.site)
index <- match(db_rda.site$name, rownames(env))
db_rda.site$Diet <- env$Diet[index]
db_rda.site$Week <- env$Week[index]
db_rda.site$Intervention <- env$Intervention[index]
db_rda.site$Time <- env$Time[index]

#calculate the adujsted r squared
exp_adj <- db_rda$CCA$eig/sum(db_rda$CCA$eig)
rda1_exp <- paste('db-RDA1:', round(exp_adj[1]*100, 2), '%')
rda2_exp <- paste('db-RDA2:', round(exp_adj[2]*100, 2), '%')

# get ggplto2 default colors
gg_color_hue <- function(n) {
  hues = seq(15, 375, length = n + 1)
  hcl(h = hues, l = 65, c = 100)[1:n]
}
cols = gg_color_hue(5)


library(ggalt)
mytheme<-theme(panel.background=element_blank(),
        panel.border  = element_rect(fill=NA,size=1,colour = "black"),
        axis.ticks = element_line(size = 1),
        plot.title=element_text(colour="black",family="Arial",size = 16,vjust=2.5,hjust = 0.5),
        axis.title.x = element_text(colour="black",family="Arial",size = 14),
        axis.title.y = element_text(colour="black",family="Arial",size = 14),
        axis.text.x=element_text(colour="black",family="Arial",size=14),
        axis.text.y=element_text(colour="black",family="Arial",size=14),
        legend.title =element_text(colour="black",family="Arial",size = 14), 
        legend.text=element_text(colour="black",family="Arial",size = 11))
#all
ggplot(db_rda.site, aes(CAP1, CAP2)) +
  geom_point(aes(shape=Diet,color = Week),size=5) +
  scale_color_brewer("Set3") +
  labs(x = rda1_exp, y = rda2_exp,title="")+
  geom_vline(xintercept=0,lty=2,col="grey50") + 
  geom_hline(yintercept=0,lty=2,col="grey50") +
  theme_classic() + mytheme

#all-only shown NP or RP
db_rda.site.np<-db_rda.site[db_rda.site$Diet=="NP",]
ggplot(db_rda.site.np, aes(CAP1, CAP2)) + ylim(-0.2, 0.1)+
  geom_point(aes(color = Week),size=5) +
  scale_color_manual(values = c("#C2CCD1","#A4ACB0","#9DD1A4","#81D173",
                                "#79C46C","#6DB061","#528549","#32522D")) +
  labs(x = rda1_exp, y = rda2_exp,title="NP")+
  geom_vline(xintercept=0,lty=2,col="grey50") + 
  geom_hline(yintercept=0,lty=2,col="grey50") +
  theme_classic() + mytheme

db_rda.site.rp<-db_rda.site[db_rda.site$Diet=="RP",]
ggplot(db_rda.site.rp, aes(CAP1, CAP2)) + ylim(-0.2, 0.1)+
  geom_point(aes(color = Week),size=5) +
  scale_color_manual(values = c("#C2CCD1","#A4ACB0","#D1B7A1","#D19D84",
                                "#D1926A","#D18050","#D16B30","#AB450E")) +
  labs(x = rda1_exp, y = rda2_exp,title="RP")+
  geom_vline(xintercept=0,lty=2,col="grey50") + 
  geom_hline(yintercept=0,lty=2,col="grey50") +
  theme_classic() + mytheme