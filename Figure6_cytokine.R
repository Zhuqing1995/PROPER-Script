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
#
setwd("C:/Users/rcj140/OneDrive - University of Copenhagen/Chapter3-Clinical trial/6.cytokine data")
setwd("E:/UCPH backup/Chapter3-Clinical trial/6.cytokine data/")

#linear mixed effects model
Sys.setenv(LANG="en")
library(nlme)
library(magrittr)

cytokine<-read.csv("cytokine12032024-use average.csv",sep = ";")

#20251026
cytokine$week <- replace(cytokine$week, cytokine$week == -1, 0)
cytokine$diet<-factor(cytokine$diet,levels=c("NP","RP"))
cytokine$week<-factor(cytokine$week,levels=c("0","1","2","3","4","5","6"))

#
cytokine$diet<-factor(cytokine$diet,levels=c("NP","RP"))
cytokine$week<-factor(cytokine$week,levels=c("-1","0","1","2","3","4","5","6"))

cytokinefromzero <- cytokine[cytokine$week != "-1", ]


#NP
cytokine1<-subset(cytokine,grepl("NP", diet))
cytokine2<-subset(cytokine,grepl("NP", diet))

cytokine1$week %<>% as.character %<>% as.integer

model<-lme(IFN.r ~ week,data=cytokine1,random=~1|subject)
summary(model)
anova(model)

ggplot(cytokine2,aes(x=week,y=cytokine2$IFN.r))+geom_boxplot(lwd=1.2,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=1.2)+
  ylim(0,40)+
  labs(title="IFN-γ",subtitle = "(slope=-3.260,p=0.360)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=34,),
        plot.subtitle=element_text(hjust = 0.5,size=28,color="black"),
        axis.text.y = element_text(color="black",size=24),
        axis.line.x= element_line(size = 1.2),
        axis.line.y=element_line(size=1.2))

model<-lme(IL.10 ~ week,data=cytokine1,random=~1|subject)
summary(model)
anova(model)
ggplot(cytokine2,aes(x=week,y=cytokine2$IL.10))+geom_boxplot(lwd=1.2,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=1.2)+
  ylim(0,2)+
  labs(title="IL-10",subtitle = "(slope=0.015,p=0.305)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=34,),
        plot.subtitle=element_text(hjust = 0.5,size=28,color="black"),
        axis.text.y = element_text(color="black",size=24),
        axis.line.x= element_line(size = 1.2),
        axis.line.y=element_line(size=1.2))


model<-lme(IL.15 ~ week,data=cytokine1,random=~1|subject)
summary(model)
anova(model)
ggplot(cytokine2,aes(x=week,y=cytokine2$IL.15))+geom_boxplot(lwd=1.2,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=1.2)+
  ylim(1,2.5)+
  labs(title="IL-15",subtitle = "(slope=-0.038,p=0.004)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=34,),
        plot.subtitle=element_text(hjust = 0.5,size=28,color="darkred"),
        axis.text.y = element_text(color="black",size=24),
        axis.line.x= element_line(size = 1.2),
        axis.line.y=element_line(size=1.2))

model<-lme(IL.1RA ~ week,data=cytokine1,random=~1|subject)
summary(model)
anova(model)
ggplot(cytokine2,aes(x=week,y=cytokine2$IL.1RA))+geom_boxplot(lwd=1.2,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=1.2)+
  ylim(50,100)+
  labs(title="IL-1RA",subtitle = "(slope=0.714,p=0.760)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=34,),
        plot.subtitle=element_text(hjust = 0.5,size=28,color="black"),
        axis.text.y = element_text(color="black",size=24),
        axis.line.x= element_line(size = 1.2),
        axis.line.y=element_line(size=1.2))

model<-lme(IL.1b ~ week,data=cytokine1,random=~1|subject)
summary(model)
anova(model)
ggplot(cytokine2,aes(x=week,y=cytokine2$IL.1b))+geom_boxplot(lwd=1.2,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=1.2)+
  ylim(0,1.25)+
  labs(title="IL-1\u03B2",subtitle = "(slope=0.024,p=0.058)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=34,),
        plot.subtitle=element_text(hjust = 0.5,size=28,color="black"),
        axis.text.y = element_text(color="black",size=24),
        axis.line.x= element_line(size = 1.2),
        axis.line.y=element_line(size=1.2))

model<-lme(IL.6 ~ week,data=cytokine1,random=~1|subject)
summary(model)
anova(model)
ggplot(cytokine2,aes(x=week,y=cytokine2$IL.6))+geom_boxplot(lwd=1.2,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=1.2)+
  ylim(1,4)+
  labs(title="IL-6",subtitle = "(slope=-0.058,p=0.101)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=34,),
        plot.subtitle=element_text(hjust = 0.5,size=28,color="black"),
        axis.text.y = element_text(color="black",size=24),
        axis.line.x= element_line(size = 1.2),
        axis.line.y=element_line(size=1.2))

model<-lme(IL.8 ~ week,data=cytokine1,random=~1|subject)
summary(model)
anova(model)
ggplot(cytokine2,aes(x=week,y=cytokine2$IL.8))+geom_boxplot(lwd=1.2,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=1.2)+
  ylim(4,10)+
  labs(title="IL-8",subtitle = "(slope=-0.185,p=0.177)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=34,),
        plot.subtitle=element_text(hjust = 0.5,size=28,color="black"),
        axis.text.y = element_text(color="black",size=24),
        axis.line.x= element_line(size = 1.2),
        axis.line.y=element_line(size=1.2))

model<-lme(Insulin ~ week,data=cytokine1,random=~1|subject)
summary(model)
anova(model)
ggplot(cytokine2,aes(x=week,y=cytokine2$Insulin))+geom_boxplot(lwd=1.2,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=1.2)+
  ylim(5,9)+
  labs(title="Insulin",subtitle = "(slope=0.013,p=0.874)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=34,),
        plot.subtitle=element_text(hjust = 0.5,size=28,color="black"),
        axis.text.y = element_text(color="black",size=24),
        axis.line.x= element_line(size = 1.2),
        axis.line.y=element_line(size=1.2))

model<-lme(Leptin ~ week,data=cytokine1,random=~1|subject)
summary(model)
anova(model)
ggplot(cytokine2,aes(x=week,y=cytokine2$Leptin))+geom_boxplot(lwd=1.2,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=1.2)+
  ylim(0,800)+
  labs(title="Leptin",subtitle = "(slope=1.640,p=0.825)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=34,),
        plot.subtitle=element_text(hjust = 0.5,size=28,color="black"),
        axis.text.y = element_text(color="black",size=24),
        axis.line.x= element_line(size = 1.2),
        axis.line.y=element_line(size=1.2))

model<-lme(TNF.a ~ week,data=cytokine1,random=~1|subject)
summary(model)
anova(model)
ggplot(cytokine2,aes(x=week,y=cytokine2$TNF.a))+geom_boxplot(lwd=1.2,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=1.2)+
  ylim(0.5,4)+
  labs(title="TNF-\u03B1",subtitle = "(slope=-0.019,p=0.123)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=34,),
        plot.subtitle=element_text(hjust = 0.5,size=28,color="black"),
        axis.text.y = element_text(color="black",size=24),
        axis.line.x= element_line(size = 1.2),
        axis.line.y=element_line(size=1.2))

#RP
cytokine1<-subset(cytokine,grepl("RP", diet))
cytokine2<-subset(cytokine,grepl("RP", diet))

cytokine1$week %<>% as.character %<>% as.integer

model<-lme(IFN.r ~ week,data=cytokine1,random=~1|subject)
summary(model)
anova(model)
ggplot(cytokine2,aes(x=week,y=cytokine2$IFN.r))+geom_boxplot(lwd=1.2,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=1.2)+
  ylim(0,40)+
  labs(title="IFN-γ",subtitle = "(slope=-0.261,p=0.792)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=34,),
        plot.subtitle=element_text(hjust = 0.5,size=28,color="black"),
        axis.text.y = element_text(color="black",size=24),
        axis.line.x= element_line(size = 1.2),
        axis.line.y=element_line(size=1.2))

model<-lme(IL.10 ~ week,data=cytokine1,random=~1|subject)
summary(model)
anova(model)
ggplot(cytokine2,aes(x=week,y=cytokine2$IL.10))+geom_boxplot(lwd=1.2,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=1.2)+
  ylim(0,2)+
  labs(title="IL-10",subtitle = "(slope=-0.002,p=0.949)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=34,),
        plot.subtitle=element_text(hjust = 0.5,size=28,color="black"),
        axis.text.y = element_text(color="black",size=24),
        axis.line.x= element_line(size = 1.2),
        axis.line.y=element_line(size=1.2))

model<-lme(IL.15 ~ week,data=cytokine1,random=~1|subject)
summary(model)
anova(model)
ggplot(cytokine2,aes(x=week,y=cytokine2$IL.15))+geom_boxplot(lwd=1.2,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=1.2)+
  ylim(1,2.5)+
  labs(title="IL-15",subtitle = "(slope=-0.062,p=0.001)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=34,),
        plot.subtitle=element_text(hjust = 0.5,size=28,color="darkred"),
        axis.text.y = element_text(color="black",size=24),
        axis.line.x= element_line(size = 1.2),
        axis.line.y=element_line(size=1.2))

model<-lme(IL.1RA ~ week,data=cytokine1,random=~1|subject)
summary(model)
anova(model)
ggplot(cytokine2,aes(x=week,y=cytokine2$IL.1RA))+geom_boxplot(lwd=1.2,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=1.2)+
  ylim(50,100)+
  labs(title="IL-1RA",subtitle = "(slope=-0.259,p=0.823)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=34,),
        plot.subtitle=element_text(hjust = 0.5,size=28,color="black"),
        axis.text.y = element_text(color="black",size=24),
        axis.line.x= element_line(size = 1.2),
        axis.line.y=element_line(size=1.2))

model<-lme(IL.1b ~ week,data=cytokine1,random=~1|subject)
summary(model)
anova(model)
ggplot(cytokine2,aes(x=week,y=cytokine2$IL.1b))+geom_boxplot(lwd=1.2,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=1.2)+
  ylim(0,1.25)+
  labs(title="IL-1\u03B2",subtitle = "(slope=0.006,p=0.751)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=34,),
        plot.subtitle=element_text(hjust = 0.5,size=28,color="black"),
        axis.text.y = element_text(color="black",size=24),
        axis.line.x= element_line(size = 1.2),
        axis.line.y=element_line(size=1.2))

model<-lme(IL.6 ~ week,data=cytokine1,random=~1|subject)
summary(model)
anova(model)
ggplot(cytokine2,aes(x=week,y=cytokine2$IL.6))+geom_boxplot(lwd=1.2,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=1.2)+
  ylim(1,4)+
  labs(title="IL-6",subtitle = "(slope=-0.062,p=0.041)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=34,),
        plot.subtitle=element_text(hjust = 0.5,size=28,color="darkred"),
        axis.text.y = element_text(color="black",size=24),
        axis.line.x= element_line(size = 1.2),
        axis.line.y=element_line(size=1.2))

model<-lme(IL.8 ~ week,data=cytokine1,random=~1|subject)
summary(model)
anova(model)
ggplot(cytokine2,aes(x=week,y=cytokine2$IL.8))+geom_boxplot(lwd=1.2,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=1.2)+
  ylim(4,10)+
  labs(title="IL-8",subtitle = "(slope=0.168,p=0.167)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=34,),
        plot.subtitle=element_text(hjust = 0.5,size=28,color="black"),
        axis.text.y = element_text(color="black",size=24),
        axis.line.x= element_line(size = 1.2),
        axis.line.y=element_line(size=1.2))

model<-lme(Insulin ~ week,data=cytokine1,random=~1|subject)
summary(model)
anova(model)
ggplot(cytokine2,aes(x=week,y=cytokine2$Insulin))+geom_boxplot(lwd=1.2,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=1.2)+
  ylim(5,9)+
  labs(title="Insulin",subtitle = "(slope=-0.067,p=0.389)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=34,),
        plot.subtitle=element_text(hjust = 0.5,size=28,color="black"),
        axis.text.y = element_text(color="black",size=24),
        axis.line.x= element_line(size = 1.2),
        axis.line.y=element_line(size=1.2))

model<-lme(Leptin ~ week,data=cytokine1,random=~1|subject)
summary(model)
anova(model)
ggplot(cytokine2,aes(x=week,y=cytokine2$Leptin))+geom_boxplot(lwd=1.2,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=1.2)+
  ylim(0,800)+
  labs(title="Leptin",subtitle = "(slope=51.758,p=0.003)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=34,),
        plot.subtitle=element_text(hjust = 0.5,size=28,color="darkred"),
        axis.text.y = element_text(color="black",size=24),
        axis.line.x= element_line(size = 1.2),
        axis.line.y=element_line(size=1.2))

model<-lme(TNF.a ~ week,data=cytokine1,random=~1|subject)
summary(model)
anova(model)
ggplot(cytokine2,aes(x=week,y=cytokine2$TNF.a))+geom_boxplot(lwd=1.2,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=1.2)+
  ylim(0.5,4)+
  labs(title="TNF-\u03B1",subtitle = "(slope=-0.067,p=0.548)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=34,),
        plot.subtitle=element_text(hjust = 0.5,size=28,color="black"),
        axis.text.y = element_text(color="black",size=24),
        axis.line.x= element_line(size = 1.2),
        axis.line.y=element_line(size=1.2))
