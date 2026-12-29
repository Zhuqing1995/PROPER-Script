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
setwd("E:/UCPH backup/Chapter3-Clinical trial/8.metabolomic data/")
#linear mixed effects model
#plasma
Sys.setenv(LANG="en")
library(nlme)
library(magrittr)

plasma<-read.csv("plasma metabolite without ND.csv",sep = ";")

#initial
plasma$diet<-factor(plasma$diet,levels=c("NP","RP"))
plasma$week<-factor(plasma$week,levels=c("-1","0","1","2","3","4","5","6"))
plasmafromzero <- plasma[plasma$week != "-1", ]

#20251026
plasma$week <- replace(plasma$week, plasma$week == -1, 0)
plasma$diet<-factor(plasma$diet,levels=c("NP","RP"))
plasma$week<-factor(plasma$week,levels=c("0","1","2","3","4","5","6"))

#NP
plasma1<-subset(plasma,grepl("NP", diet))
plasma2<-subset(plasma,grepl("NP", diet))

plasma1$week %<>% as.character %<>% as.integer

#
Formic.acid
Acetic.acid
Propionic.acid
Butyric.acid
IsoButyric.acid
Succinic.acid
Valeric.acid
Isovaleric.acid
Caproic.acid
X2HydroxyButyric.acid
X2MethylButyric.acid
Heptanoic.acid
IsoCaproic.acid
Lactic.acid
Indole.3.Propionic..acid
Indole.3.Lactic.acid
Indole.3.Acetic.acid 

model<-lme(Formic.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)

model<-lme(Acetic.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)

model<-lme(Propionic.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)

model<-lme(Butyric.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)

model<-lme(IsoButyric.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)

model<-lme(Succinic.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)

model<-lme(Valeric.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)

model<-lme(Isovaleric.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)

model<-lme(Caproic.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)

model<-lme(X2HydroxyButyric.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)

model<-lme(X2MethylButyric.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)

model<-lme(Heptanoic.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)

model<-lme(IsoCaproic.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)

model<-lme(Lactic.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)

model<-lme(Indole.3.Propionic..acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)

model<-lme(Indole.3.Lactic.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)

model<-lme(Indole.3.Acetic.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)



ggplot(plasma2,aes(x=week,y=plasma2$Propionic.acid))+geom_boxplot(lwd=0.6,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,22)+
  labs(title="Propionic.acid",subtitle = "(slope=0.520,p=0.024)",  x="week",y = "µM")+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="darkred"),
        axis.title.x = element_text(colour="black",family="Arial",size = 14),
        axis.title.y = element_text(colour="black",family="Arial",size = 14),
        axis.text.x=element_text(colour="black",family="Arial",size=14),
        axis.text.y=element_text(colour="black",family="Arial",size=14),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(X2HydroxyButyric.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)
ggplot(plasma2,aes(x=week,y=plasma2$X2HydroxyButyric.acid))+geom_boxplot(lwd=0.6,fill="#79C46C")+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,60)+
  labs(title="2-HydroxyButyric.acid",subtitle = "(slope=0.334,p=0.512)",  x="week",y = "µM")+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.title.x = element_text(colour="black",family="Arial",size = 14),
        axis.title.y = element_text(colour="black",family="Arial",size = 14),
        axis.text.x=element_text(colour="black",family="Arial",size=14),
        axis.text.y=element_text(colour="black",family="Arial",size=14),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Indole.3.Propionic..acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)
ggplot(plasma2,aes(x=week,y=plasma2$Indole.3.Propionic..acid))+geom_boxplot(lwd=0.6,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,25)+
  labs(title="Indole.3.Propionic.acid",subtitle = "(slope=0.237,p=0.114)",  x="week",y = "µM")+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.title.x = element_text(colour="black",family="Arial",size = 14),
        axis.title.y = element_text(colour="black",family="Arial",size = 14),
        axis.text.x=element_text(colour="black",family="Arial",size=14),
        axis.text.y=element_text(colour="black",family="Arial",size=14),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

#RP
plasma1<-subset(plasma,grepl("RP", diet))
plasma2<-subset(plasma,grepl("RP", diet))


plasma1$week %<>% as.character %<>% as.integer

model<-lme(Propionic.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)
ggplot(plasma2,aes(x=week,y=plasma2$Propionic.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,22)+
  labs(title="Propionic.acid",subtitle = "(slope=-0.224,p=0.163)",  x="week",y = "µM")+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.title.x = element_text(colour="black",family="Arial",size = 14),
        axis.title.y = element_text(colour="black",family="Arial",size = 14),
        axis.text.x=element_text(colour="black",family="Arial",size=14),
        axis.text.y=element_text(colour="black",family="Arial",size=14),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(X2HydroxyButyric.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)
ggplot(plasma2,aes(x=week,y=plasma2$X2HydroxyButyric.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,60)+
  labs(title="2-HydroxyButyric.acid",subtitle = "(slope=-2.459,p=0.0001)",  x="week",y = "µM")+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="darkred"),
        axis.title.x = element_text(colour="black",family="Arial",size = 14),
        axis.title.y = element_text(colour="black",family="Arial",size = 14),
        axis.text.x=element_text(colour="black",family="Arial",size=14),
        axis.text.y=element_text(colour="black",family="Arial",size=14),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Indole.3.Propionic..acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)
ggplot(plasma2,aes(x=week,y=plasma2$Indole.3.Propionic..acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,25)+
  labs(title="Indole.3.Propionic.acid",subtitle = "(slope=1.248,p=0.0001)",  x="week",y = "µM")+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="darkred"),
        axis.title.x = element_text(colour="black",family="Arial",size = 14),
        axis.title.y = element_text(colour="black",family="Arial",size = 14),
        axis.text.x=element_text(colour="black",family="Arial",size=14),
        axis.text.y=element_text(colour="black",family="Arial",size=14),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

#Feces
feces<-read.csv("feces metabolite without ND.csv",sep = ";")
#20251026
feces$week <- replace(feces$week, feces$week == -1, 0)
feces$diet<-factor(feces$diet,levels=c("NP","RP"))
feces$week<-factor(feces$week,levels=c("0","1","2","3","4","5","6"))

#
feces$diet<-factor(feces$diet,levels=c("NP","RP"))
feces$week<-factor(feces$week,levels=c("-1","0","1","2","3","4","5","6"))
fecesfromzero <- feces[feces$week != "-1", ]

#NP
feces1<-subset(feces,grepl("NP", diet))
feces2<-subset(feces,grepl("NP", diet))

feces1$week %<>% as.character %<>% as.integer

model<-lme(Acetic.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)

model<-lme(Propionic.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)

model<-lme(Butyric.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)

model<-lme(IsoButyric.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)

model<-lme(Succinic.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)

model<-lme(Valeric.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)

model<-lme(Isovaleric.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)

model<-lme(Caproic.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)

model<-lme(X2HydroxyButyric.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)

model<-lme(X2MethylButyric.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)

model<-lme(Heptanoic.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)

model<-lme(IsoCaproic.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)

model<-lme(Lactic.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)

model<-lme(Indole.3.Propionic..acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)




model<-lme(Succinic.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$Succinic.acid))+geom_boxplot(lwd=0.6,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,45)+
  labs(title="Succinic.acid",subtitle = "(slope=3.138,p=0.086)",  x="week",y = "µmol/g")+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.title.x = element_text(colour="black",family="Arial",size = 14),
        axis.title.y = element_text(colour="black",family="Arial",size = 14),
        axis.text.x=element_text(colour="black",family="Arial",size=14),
        axis.text.y=element_text(colour="black",family="Arial",size=14),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Caproic.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$Caproic.acid))+geom_boxplot(lwd=0.6,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,40)+
  labs(title="Caproic.acid",subtitle = "(slope=0.180,p=0.041)",  x="week",y = "µmol/g")+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="darkred"),
        axis.title.x = element_text(colour="black",family="Arial",size = 14),
        axis.title.y = element_text(colour="black",family="Arial",size = 14),
        axis.text.x=element_text(colour="black",family="Arial",size=14),
        axis.text.y=element_text(colour="black",family="Arial",size=14),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Heptanoic.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$Heptanoic.acid))+geom_boxplot(lwd=0.6,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,10)+
  labs(title="Heptanoic.acid",subtitle = "(slope=0.024,p=0.723)",  x="week",y = "µmol/g")+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.title.x = element_text(colour="black",family="Arial",size = 14),
        axis.title.y = element_text(colour="black",family="Arial",size = 14),
        axis.text.x=element_text(colour="black",family="Arial",size=14),
        axis.text.y=element_text(colour="black",family="Arial",size=14),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(IsoCaproic.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$IsoCaproic.acid))+geom_boxplot(lwd=0.6,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,5)+
  labs(title="IsoCaproic.acid",subtitle = "(slope=0.180,p=0.041)",  x="week",y = "µmol/g")+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="darkred"),
        axis.title.x = element_text(colour="black",family="Arial",size = 14),
        axis.title.y = element_text(colour="black",family="Arial",size = 14),
        axis.text.x=element_text(colour="black",family="Arial",size=14),
        axis.text.y=element_text(colour="black",family="Arial",size=14),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

#RP
feces1<-subset(feces,grepl("RP", diet))
feces2<-subset(feces,grepl("RP", diet))

feces1$week %<>% as.character %<>% as.integer

model<-lme(Succinic.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$Succinic.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,45)+
  labs(title="Succinic.acid",subtitle = "(slope=-2.501,p=0.033)",  x="week",y = "µmol/g")+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="darkred"),
        axis.title.x = element_text(colour="black",family="Arial",size = 14),
        axis.title.y = element_text(colour="black",family="Arial",size = 14),
        axis.text.x=element_text(colour="black",family="Arial",size=14),
        axis.text.y=element_text(colour="black",family="Arial",size=14),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Caproic.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$Caproic.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,40)+
  labs(title="Caproic.acid",subtitle = "(slope=0.625,p=0.018)",  x="week",y = "µmol/g")+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="darkred"),
        axis.title.x = element_text(colour="black",family="Arial",size = 14),
        axis.title.y = element_text(colour="black",family="Arial",size = 14),
        axis.text.x=element_text(colour="black",family="Arial",size=14),
        axis.text.y=element_text(colour="black",family="Arial",size=14),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Heptanoic.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$Heptanoic.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,10)+
  labs(title="Heptanoic.acid",subtitle = "(slope=-0.200,p=0.024)",  x="week",y = "µmol/g")+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="darkred"),
        axis.title.x = element_text(colour="black",family="Arial",size = 14),
        axis.title.y = element_text(colour="black",family="Arial",size = 14),
        axis.text.x=element_text(colour="black",family="Arial",size=14),
        axis.text.y=element_text(colour="black",family="Arial",size=14),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(IsoCaproic.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$IsoCaproic.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,5)+
  labs(title="IsoCaproic.acid",subtitle = "(slope=0.625,p=0.018)",  x="week",y = "µmol/g")+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="darkred"),
        axis.title.x = element_text(colour="black",family="Arial",size = 14),
        axis.title.y = element_text(colour="black",family="Arial",size = 14),
        axis.text.x=element_text(colour="black",family="Arial",size=14),
        axis.text.y=element_text(colour="black",family="Arial",size=14),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))
