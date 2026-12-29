#packages and data import
p1 <- c("tidyverse", "vegan", "BiocManager")
p2 <- c("phyloseq", "ANCOMBC", "DESeq2", "ComplexHeatmap")
load_package <- function(p) {
  if (!requireNamespace(p, quietly = TRUE)) {
    ifelse(p %in% p1, 
           install.packages(p, repos = "http://cran.us.r-project.org/"), 
           BiocManager::install(p))
  }
  library(p, character.only = TRUE, quietly = TRUE)
}
invisible(lapply(c(p1,p2), load_package))

getwd()
setwd("C:/Users/rcj140/OneDrive - University of Copenhagen/Chapter3-Clinical trial/8.metabolomic data/")

#PCOA_use that data file (replace ND with 0)
plasma<-read.csv("plasma metabolite without ND.csv",sep = ";")
plasma<-subset(plasma,week!="-1")
plasma<-subset(plasma,week!="0")

plasma$diet<-factor(plasma$diet,levels=c("NP","RP"))
plasma$week<-factor(plasma$week,levels=c("1","2","3","4","5","6"))

#dist&adonis
plasma1<-plasma[,-c(1:6)]
dist.df <- dist(plasma1[rownames(plasma1) %in% rownames(plasma),])
permanova <- vegan::adonis2(dist.df ~ diet+week+subject,
                            data = plasma,
                            by = "terms",
                            method="euc",
                            permutations = 999)

#R2 barplot
r2table<-data.frame(var=c("Diet", "Week", "Subject", "Residuals"), Adj_R2=permanova$R2[1:4])
head(r2table)
r2table$var <- factor(r2table$var, levels = c("Residuals","Diet","Week","Subject"))

#bar plot
ggplot(data = r2table, aes(x= var, y= Adj_R2)) +
  geom_bar(stat = "identity", color="grey", fill="grey", position=position_dodge()) +
  labs(x = "", y = "", title = "Adjusted R-squared") +
  geom_text(aes(label=Adj_R2, y=Adj_R2 + 0.04), vjust=1, color="black",
            position = position_dodge(0.9), size=3.5)+
  coord_flip() + 
  theme_classic() +
  theme(plot.title=element_text(colour="black",family="Times",size = 16,vjust=2.5,hjust = 0.5),
        axis.text.x=element_text(colour="black",family="Times",size=14),
        axis.text.y=element_text(colour="black",family="Times",size=14),
        legend.position = "none")
library(eoffice)
topptx(file="metabolite data.pptx", width=6, height=4,append=T)

#PCA_use that data file (replace NA with average number)
com1 <- prcomp(plasma[,7:23], center = TRUE,scale. = TRUE)
df1<-com1$x
head(df1)
df1<-data.frame(df1)
df1<-data.frame(df1,plasma[,2:6])
head(df1)

summ<-summary(com1)
xlab<-paste0("PC1(",round(summ$importance[2,1]*100,2),"%)")
ylab<-paste0("PC2(",round(summ$importance[2,2]*100,2),"%)")
ggplot(data = df1,aes(x=PC1,y=PC2,color=diet))+geom_point(size = 3.0)+ylim(-8,4)+xlim(-16,7)+
  scale_color_brewer(palette="Set2")+stat_ellipse(aes(fill=diet),type="norm",geom="polygon",alpha=0.25,color=NA,level=0.9)+
  labs(x =xlab,y =ylab,title = "Metabolite production",subtitle="P=0.001,R2=0.063")+
  geom_point(size = 1)+
  geom_vline(xintercept=0,lty=2,col="grey50")+
  geom_hline(yintercept=0,lty=2,col="grey50")+
  theme_classic()+
  theme(plot.title=element_text(colour="black",family="Times",size = 16,vjust=2.5,hjust = 0.5),
        axis.title.x = element_text(colour="black",family="Times",size = 14),
        axis.title.y = element_text(colour="black",family="Times",size = 14),
        axis.text.x=element_text(colour="black",family="Times",size=14),
        axis.text.y=element_text(colour="black",family="Times",size=14),
        panel.border = element_rect(color="black",fill=NA,size=1),
        legend.title =element_text(colour="black",family="Times",size = 14), 
        legend.text=element_text(colour="black",family="Times",size = 14))
library(eoffice)
topptx(file="metabolite data.pptx", width=5, height=4,append=T)


#PCA_each week(diet effect)
plasma<-read.csv("plasma metabolite without ND.csv",sep = ";")
plasma<-plasma[plasma$week=="6",]

com1 <- prcomp(plasma[,7:23], center = TRUE,scale. = TRUE)
df1<-com1$x
head(df1)
df1<-data.frame(df1)
df1<-data.frame(df1,plasma[,2:6])
head(df1)

summ<-summary(com1)
xlab<-paste0("PC1(",round(summ$importance[2,1]*100,2),"%)")
ylab<-paste0("PC2(",round(summ$importance[2,2]*100,2),"%)")
ggplot(data = df1,aes(x=PC1,y=PC2,color=diet))+geom_point(size = 3.0)+ylim(-8,4)+xlim(-16,7)+
  scale_color_brewer(palette="Set2")+stat_ellipse(level=0.8)+
  labs(x =xlab,y =ylab,title = "Week6")+
  geom_point(size = 1)+
  geom_vline(xintercept=0,lty=2,col="grey50")+
  geom_hline(yintercept=0,lty=2,col="grey50")+
  theme_classic()+
  theme(plot.title=element_text(colour="black",family="Times",size = 16,vjust=2.5,hjust = 0.5),
        axis.title.x = element_text(colour="black",family="Times",size = 14),
        axis.title.y = element_text(colour="black",family="Times",size = 14),
        axis.text.x=element_text(colour="black",family="Times",size=14),
        axis.text.y=element_text(colour="black",family="Times",size=14),
        panel.border = element_rect(color="black",fill=NA,size=1),
        legend.title =element_text(colour="black",family="Times",size = 14), 
        legend.text=element_text(colour="black",family="Times",size = 14))
topptx(file="metabolite data.pptx", width=6, height=4,append=T)

plasma1<-plasma[,-c(1:6)]
dist.df <- dist(plasma1[rownames(plasma1) %in% rownames(plasma),])
adonis2(dist.df ~ diet,
        data = plasma,
        by = "terms",
        method="euc",
        permutations = 999)

#dbRDA_each diet (week effect)
plasma<-read.csv("plasma metabolite without ND.csv",sep = ";")
#plasma<-plasma[plasma$diet=="NP",]
plasma$week<-factor(plasma$week,levels=c("-1","0","1","2","3","4","5","6"))
plasma1<-plasma[,-c(1:6)]
plasma1<-t(plasma1)
plasma1 <- plasma1[rowSums(plasma1)>0,]

plasma1<-data.frame(t(plasma1))
plasma1_h<-decostand(plasma1,method = 'hellinger')
decorana(plasma1_h)
plasma1_h <- as.matrix(plasma1_h)

env<-data.frame(plasma[,1:6])
env$subject<-as.factor(env$subject)
env$diet<-as.factor(env$diet)
env$week<-as.factor(env$week)
env <- subset(env, select = c(subject,diet, week))

dis_euc <- vegdist(plasma1_h, method = 'euclidean')

db_rda <- capscale(plasma1_h~week+Condition(subject), env, distance = 'euclidean', add = TRUE)
anova.cca(db_rda,by="term",permutations = 999)


db_rda_vp <- varpart(dis_euc, env['week'], 
                     env['subject'],scale = FALSE, add = TRUE)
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
db_rda.site$diet <- env$diet[index]
db_rda.site$week <- env$week[index]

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
  geom_point(aes(shape=diet,color = week),size=5)+ylim(-0.5,0.5)+xlim(-0.5,0.5)+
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
        legend.text=element_text(colour="black",family="Times",size = 14))
topptx(file="metabolite data.pptx.pptx", width=6, height=4,append=T)
#all-only shown NP or RP
db_rda.site.np<-db_rda.site[db_rda.site$diet=="NP",]
ggplot(db_rda.site.np, aes(CAP1, CAP2))+
  geom_point(aes(color = week),size=5) +ylim(-0.5,0.5)+xlim(-0.5,0.5)+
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
        legend.text=element_text(colour="black",family="Times",size = 14))

db_rda.site.rp<-db_rda.site[db_rda.site$diet=="RP",]
ggplot(db_rda.site.rp, aes(CAP1, CAP2))+
  geom_point(aes(color = week),size=5) +ylim(-0.5,0.5)+xlim(-0.5,0.5)+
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
        legend.text=element_text(colour="black",family="Times",size = 14))
