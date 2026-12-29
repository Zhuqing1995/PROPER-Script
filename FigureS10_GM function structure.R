#now use small data to construct phyloseq
# Library loading
library(tidyverse)
library(plotly)
library(caret)
library(vegan)
library(heatmaply)
library(dplyr) # dpyr masks select from plotly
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
library(tidytree)# overwrites tree from phyloseq
library(microViz)
library(tidyverse)
library(ANCOMBC)
library(DESeq2)
library(eoffice)

setwd("C:/Users/rcj140/OneDrive - University of Copenhagen/Chapter3-Clinical trial/5.GM data/")
load("cleandataKO.RData")

metadata <- read.csv(file.path("atlas_zhuqing/metadata.csv"), sep = ";",
                     header = TRUE)
metadata<-metadata[1:160,]

#
del<-which(metadata$Week==c("w.-1"))
metadata<-metadata[-del,]
del<-which(metadata$Week==c("w.0"))
metadata<-metadata[-del,]

rownames(metadata)<-metadata$sequencing.name

#phyloseq
rownames(annot.df3)<-annot.df3$KO

KO = otu_table(as.matrix(filt_ko.df), taxa_are_rows = TRUE)
anno = tax_table(as.matrix(annot.df3))
SAMPLE <- sample_data(metadata)

ps <- phyloseq(KO, anno, SAMPLE)

#barplot
#bray
min(sample_sums(ps))
ps.rarefied = rarefy_even_depth(ps, rngseed=1, sample.size=400000, replace=F)
dist_bray = phyloseq::distance(ps.rarefied, method="bray")
ordination_bray = ordinate(ps.rarefied, method="PCoA", distance=dist_bray)

metadata <- data.frame(sample_data(ps.rarefied))
adonis2(dist_bray ~ Diet, data = metadata)
#order is important
test.adonis<-adonis2(dist_bray ~ Diet+Week+Subject, data = metadata,by="term")
#examine each one and order is not important
adonis2(dist_bray ~ Week+Subject+Diet, data = metadata,by="margin")

r2table<-data.frame(var=c("Diet", "Week", "Subject", "Residuals"), Adj_R2=test.adonis$R2[1:4])
head(r2table)
r2table$var <- factor(r2table$var, levels = c("Residuals","Week","Diet","Subject"))

#bar plot
ggplot(data = r2table, aes(x= var, y= Adj_R2)) +
  geom_bar(stat = "identity", color="lightblue", fill="lightblue", position=position_dodge()) +
  labs(x = "", y = "", title = "Adjusted R-squared") +
  geom_text(aes(label=Adj_R2, y=Adj_R2 + 0.04), vjust=1, color="black",
            position = position_dodge(0.9), size=3.5)+
  coord_flip() + 
  theme_classic() +
  theme(plot.title=element_text(colour="black",family="Times",size = 16,vjust=2.5,hjust = 0.5),
        axis.text.x=element_text(colour="black",family="Times",size=14),
        axis.text.y=element_text(colour="black",family="Times",size=14),
        legend.position = "none")

topptx(file="plot in ppt/function.pptx", width=6, height=4,append=T)

#beta diversity_diet
#bray
#beta diversity with center_diet
dist = phyloseq::distance(ps.rarefied, method="bray")
dist = phyloseq::distance(ps.rarefied, method="jaccard",binary=TRUE)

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

library(ggalt)

mytheme<-theme(plot.title=element_text(colour="black",family="Times",size = 16,vjust=2.5,hjust = 0.5),
               axis.title.x = element_text(colour="black",family="Times",size = 14),
               axis.title.y = element_text(colour="black",family="Times",size = 14),
               axis.text.x=element_text(colour="black",family="Times",size=14),
               axis.text.y=element_text(colour="black",family="Times",size=14),
               panel.border = element_rect(color="black",fill=NA,size=1),
               legend.title =element_text(colour="black",family="Times",size = 14), 
               legend.text=element_text(colour="black",family="Times",size = 14))

ggplot(points,aes(x=x,y=y,fill=Diet,color=Diet))+
  geom_segment(aes(x=x.centroid,y=y.centroid,xend=x,yend=y))+
  scale_fill_manual(values=c("#1b9e77","#d95f02"))+
  scale_color_manual(values=c("#1b9e77","#d95f02"))+
  geom_point(alpha=0.8,size=2.5,aes(color=Diet))+
  labs(x=paste0("PCoA 1(",round(100*eig[1]/sum(eig),1)," %)"),
       y=paste0("PCoA 2(",round(100*eig[2]/sum(eig),1)," %)"),title="Binary Jaccard")+
  theme_classic()+mytheme+stat_ellipse(level=0.6,geom="polygon",alpha=1/12)

topptx(file="plot in ppt/function.pptx", width=6, height=4,append=T)

adonis2(dist ~ Diet, data = metadata,by="term")

#beta_each weak or each diet_all no difference
metadata <- read.csv(file.path("atlas_zhuqing/metadata.csv"), sep = ";",
                     header = TRUE)
metadata<-metadata[1:160,]
rownames(metadata)<-metadata$sequencing.name

metadata<-metadata[metadata$Week=="w.6",]
KO = otu_table(as.matrix(filt_ko.df), taxa_are_rows = TRUE)
anno = tax_table(as.matrix(annot.df3))
SAMPLE <- sample_data(metadata)

ps <- phyloseq(KO, anno, SAMPLE)

min(sample_sums(ps))
ps.rarefied = rarefy_even_depth(ps, rngseed=1, sample.size=400000, replace=F)

dist_bray = phyloseq::distance(ps.rarefied, method="bray")
ordination_bray = ordinate(ps.rarefied, method="PCoA", distance=dist_bray)

adonis2(dist_bray ~ Diet, data = metadata)

plot_ordination(ps.rarefied, ordination_bray, color="Diet",shape="Diet") + 
  theme_classic()  +
  theme(strip.background = element_blank())+scale_color_brewer(palette="Dark2")+
  #scale_shape_manual(values = c(16,17))+
  geom_point(size = 3)+geom_vline(xintercept=0,lty=2,col="grey50")+
  geom_hline(yintercept=0,lty=2,col="grey50")+labs( 
    title="week6") +
  theme(plot.title=element_text(colour="black",family="Times",size = 16,vjust=2.5,hjust = 0.5),
        axis.title.x = element_text(colour="black",family="Times",size = 14),
        axis.title.y = element_text(colour="black",family="Times",size = 14),
        axis.text.x=element_text(colour="black",family="Times",size=14),
        axis.text.y=element_text(colour="black",family="Times",size=14),
        panel.border = element_rect(color="black",fill=NA,size=1),
        legend.title =element_text(colour="black",family="Times",size = 14), 
        legend.text=element_text(colour="black",family="Times",size = 14))+
  stat_ellipse(level=0.8)
topptx(file="plot in ppt/function.pptx", width=6, height=4,append=T)

#dbrda_week
min(sample_sums(ps))
ps.rarefied = rarefy_even_depth(ps, rngseed=1, sample.size=400000, replace=F)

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
#all
ggplot(db_rda.site, aes(CAP1, CAP2)) +
  geom_point(aes(shape=Diet,color = Week),size=5) +
  scale_color_brewer("Set3") +
  labs(x = rda1_exp, y = rda2_exp,title="")+
  geom_vline(xintercept=0,lty=2,col="grey50") + 
  geom_hline(yintercept=0,lty=2,col="grey50") +
  theme_classic() +
  theme(panel.background=element_blank(),
        panel.border  = element_rect(fill=NA,size=1,colour = "black"),
        axis.ticks = element_line(size = 1),
        plot.title=element_text(colour="black",family="Times",size = 16,vjust=2.5,hjust = 0.5),
        axis.title.x = element_text(colour="black",family="Times",size = 14),
        axis.title.y = element_text(colour="black",family="Times",size = 14),
        axis.text.x=element_text(colour="black",family="Times",size=14),
        axis.text.y=element_text(colour="black",family="Times",size=14),
        legend.title =element_text(colour="black",family="Times",size = 14), 
        legend.text=element_text(colour="black",family="Times",size = 14))#+
stat_ellipse(aes(color=week),linetype = 3, linewidth = 0.6)

#all-only shown NP or RP
db_rda.site.np<-db_rda.site[db_rda.site$Diet=="NP",]
ggplot(db_rda.site.np, aes(CAP1, CAP2)) + ylim(-0.2, 0.1)+
  geom_point(aes(color = Week),size=5) +
  scale_color_manual(values = c("#C2CCD1","#A4ACB0","#9DD1A4","#81D173",
                                "#79C46C","#6DB061","#528549","#32522D")) +
  labs(x = rda1_exp, y = rda2_exp,title="NP")+
  geom_vline(xintercept=0,lty=2,col="grey50") + 
  geom_hline(yintercept=0,lty=2,col="grey50") +
  theme_classic() +
  theme(panel.background=element_blank(),
        panel.border  = element_rect(fill=NA,size=1,colour = "black"),
        axis.ticks = element_line(size = 1),
        plot.title=element_text(colour="black",family="Times",size = 16,vjust=2.5,hjust = 0.5),
        axis.title.x = element_text(colour="black",family="Times",size = 14),
        axis.title.y = element_text(colour="black",family="Times",size = 14),
        axis.text.x=element_text(colour="black",family="Times",size=14),
        axis.text.y=element_text(colour="black",family="Times",size=14),
        legend.title =element_text(colour="black",family="Times",size = 14), 
        legend.text=element_text(colour="black",family="Times",size = 14))#+
stat_ellipse(aes(color=Week),linetype = 3, linewidth = 0.6)

db_rda.site.rp<-db_rda.site[db_rda.site$Diet=="RP",]
ggplot(db_rda.site.rp, aes(CAP1, CAP2)) + ylim(-0.2, 0.1)+
  geom_point(aes(color = Week),size=5) +
  scale_color_manual(values = c("#C2CCD1","#A4ACB0","#D1B7A1","#D19D84",
                                "#D1926A","#D18050","#D16B30","#AB450E")) +
  labs(x = rda1_exp, y = rda2_exp,title="RP")+
  geom_vline(xintercept=0,lty=2,col="grey50") + 
  geom_hline(yintercept=0,lty=2,col="grey50") +
  theme_classic() +
  theme(panel.background=element_blank(),
        panel.border  = element_rect(fill=NA,size=1,colour = "black"),
        axis.ticks = element_line(size = 1),
        plot.title=element_text(colour="black",family="Times",size = 16,vjust=2.5,hjust = 0.5),
        axis.title.x = element_text(colour="black",family="Times",size = 14),
        axis.title.y = element_text(colour="black",family="Times",size = 14),
        axis.text.x=element_text(colour="black",family="Times",size=14),
        axis.text.y=element_text(colour="black",family="Times",size=14),
        legend.title =element_text(colour="black",family="Times",size = 14), 
        legend.text=element_text(colour="black",family="Times",size = 14))#+
stat_ellipse(aes(color=Week),linetype = 3, linewidth = 0.6)
