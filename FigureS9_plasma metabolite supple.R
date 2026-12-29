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

#linear mixed effects model
Sys.setenv(LANG="en")
library(nlme)
library(magrittr)

plasma<-read.csv("plasma metabolite without ND.csv",sep = ";")

#old
plasma$diet<-factor(plasma$diet,levels=c("NP","RP"))
plasma$week<-factor(plasma$week,levels=c("-1","0","1","2","3","4","5","6"))

#20251202
plasma$week <- replace(plasma$week, plasma$week == -1, 0)
plasma$diet<-factor(plasma$diet,levels=c("NP","RP"))
plasma$week<-factor(plasma$week,levels=c("0","1","2","3","4","5","6"))

#NP
plasma1<-subset(plasma,grepl("NP", diet))
plasma2<-subset(plasma,grepl("NP", diet))

plasma1$week %<>% as.character %<>% as.integer

Formic.acid
Acetic.acid
Butyric.acid
IsoButyric.acid
Succinic.acid
Valeric.acid
Isovaleric.acid
Caproic.acid
X2MethylButyric.acid
Heptanoic.acid
IsoCaproic.acid
Lactic.acid
Indole.3.Lactic.acid
Indole.3.Acetic.acid 

model<-lme(Formic.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)
ggplot(plasma2,aes(x=week,y=plasma2$Formic.acid))+geom_boxplot(lwd=0.6,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,500)+
  labs(title="Formic.acid",subtitle = "(slope=0.513,p=0.899)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Acetic.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)
ggplot(plasma2,aes(x=week,y=plasma2$Acetic.acid))+geom_boxplot(lwd=0.6,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,200)+
  labs(title="Acetic.acid",subtitle = "(slope=3.647,p=0.127)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Butyric.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)
ggplot(plasma2,aes(x=week,y=plasma2$Butyric.acid))+geom_boxplot(lwd=0.6,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,5)+
  labs(title="Butyric.acid",subtitle = "(slope=0.072,p=0.157)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(IsoButyric.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)
ggplot(plasma2,aes(x=week,y=plasma2$IsoButyric.acid))+geom_boxplot(lwd=0.6,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,5)+
  labs(title="IsoButyric.acid",subtitle = "(slope=-0.029,p=0.655)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Succinic.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)
ggplot(plasma2,aes(x=week,y=plasma2$Succinic.acid))+geom_boxplot(lwd=0.6,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,12)+
  labs(title="Succinic.acid",subtitle = "(slope=0.098,p=0.250)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Valeric.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)
ggplot(plasma2,aes(x=week,y=plasma2$Valeric.acid))+geom_boxplot(lwd=0.6,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,1)+
  labs(title="Valeric.acid",subtitle = "(slope=-0.002,p=0.880)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Isovaleric.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)
ggplot(plasma2,aes(x=week,y=plasma2$Isovaleric.acid))+geom_boxplot(lwd=0.6,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,10)+
  labs(title="Isovaleric.acid",subtitle = "(slope=0.039,p=0.764)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Caproic.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)
ggplot(plasma2,aes(x=week,y=plasma2$Caproic.acid))+geom_boxplot(lwd=0.6,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,8)+
  labs(title="Caproic.acid",subtitle = "(slope=0.037,p=0.706)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(X2MethylButyric.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)
ggplot(plasma2,aes(x=week,y=plasma2$X2MethylButyric.acid))+geom_boxplot(lwd=0.6,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,2)+
  labs(title="2-MethylButyric.acid",subtitle = "(slope=0.015,p=0.747)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Heptanoic.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)
ggplot(plasma2,aes(x=week,y=plasma2$Heptanoic.acid))+geom_boxplot(lwd=0.6,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,2)+
  labs(title="Heptanoic.acid",subtitle = "(slope=0.006,p=0.841)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(IsoCaproic.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)
ggplot(plasma2,aes(x=week,y=plasma2$IsoCaproic.acid))+geom_boxplot(lwd=0.6,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,1)+
  labs(title="IsoCaproic.acid",subtitle = "(slope=0.008,p=0.709)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Lactic.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)
ggplot(plasma2,aes(x=week,y=plasma2$Lactic.acid))+geom_boxplot(lwd=0.6,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(200,1000)+
  labs(title="Lactic.acid",subtitle = "(slope=5.119,p=0.503)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Indole.3.Lactic.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)
ggplot(plasma2,aes(x=week,y=plasma2$Indole.3.Lactic.acid))+geom_boxplot(lwd=0.6,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,8)+
  labs(title="Indole.3.Lactic.acid",subtitle = "(slope=0.156,p=0.108)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Indole.3.Acetic.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)
ggplot(plasma2,aes(x=week,y=plasma2$Indole.3.Acetic.acid))+geom_boxplot(lwd=0.6,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,4)+
  labs(title="Indole.3.Acetic.acid",subtitle = "(slope=-0.008,p=0.847)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

#RP
#20251202
plasma$week <- replace(plasma$week, plasma$week == -1, 0)
plasma$diet<-factor(plasma$diet,levels=c("NP","RP"))
plasma$week<-factor(plasma$week,levels=c("0","1","2","3","4","5","6"))

#RP

Formic.acid
Acetic.acid
Butyric.acid
IsoButyric.acid
Succinic.acid
Valeric.acid
Isovaleric.acid
Caproic.acid
X2MethylButyric.acid
Heptanoic.acid
IsoCaproic.acid
Lactic.acid
Indole.3.Lactic.acid
Indole.3.Acetic.acid 

plasma1<-subset(plasma,grepl("RP", diet))
plasma2<-subset(plasma,grepl("RP", diet))

plasma1$week %<>% as.character %<>% as.integer

model<-lme(Formic.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)
ggplot(plasma2,aes(x=week,y=plasma2$Formic.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,500)+
  labs(title="Formic.acid",subtitle = "(slope=0.085,p=0.985)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Acetic.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)
ggplot(plasma2,aes(x=week,y=plasma2$Acetic.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,200)+
  labs(title="Acetic.acid",subtitle = "(slope=0.145,p=0.948)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Butyric.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)
ggplot(plasma2,aes(x=week,y=plasma2$Butyric.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,5)+
  labs(title="Butyric.acid",subtitle = "(slope=0.028,p=0.561)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(IsoButyric.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)
ggplot(plasma2,aes(x=week,y=plasma2$IsoButyric.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,5)+
  labs(title="IsoButyric.acid",subtitle = "(slope=0.138,p=0.536)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Succinic.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)
ggplot(plasma2,aes(x=week,y=plasma2$Succinic.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,12)+
  labs(title="Succinic.acid",subtitle = "(slope=0.037,p=0.745)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Valeric.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)
ggplot(plasma2,aes(x=week,y=plasma2$Valeric.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,1)+
  labs(title="Valeric.acid",subtitle = "(slope=0.015,p=0.556)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Isovaleric.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)
ggplot(plasma2,aes(x=week,y=plasma2$Isovaleric.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,10)+
  labs(title="Isovaleric.acid",subtitle = "(slope=0.298,p=0.468)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Caproic.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)
ggplot(plasma2,aes(x=week,y=plasma2$Caproic.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,8)+
  labs(title="Caproic.acid",subtitle = "(slope=0.150,p=0.374)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(X2MethylButyric.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)
ggplot(plasma2,aes(x=week,y=plasma2$X2MethylButyric.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,2)+
  labs(title="2-MethylButyric.acid",subtitle = "(slope=0.105,p=0.619)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Heptanoic.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)
ggplot(plasma2,aes(x=week,y=plasma2$Heptanoic.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,2)+
  labs(title="Heptanoic.acid",subtitle = "(slope=0.013,p=0.593)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(IsoCaproic.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)
ggplot(plasma2,aes(x=week,y=plasma2$IsoCaproic.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,1)+
  labs(title="IsoCaproic.acid",subtitle = "(slope=0.015,p=0.533)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Lactic.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)
ggplot(plasma2,aes(x=week,y=plasma2$Lactic.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(200,1000)+
  labs(title="Lactic.acid",subtitle = "(slope=11.943,p=0.229)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Indole.3.Lactic.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)
ggplot(plasma2,aes(x=week,y=plasma2$Indole.3.Lactic.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,8)+
  labs(title="Indole.3.Lactic.acid",subtitle = "(slope=-0.017,p=0.837)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Indole.3.Acetic.acid ~ week,data=plasma1,random=~1|subject)
summary(model)
anova(model)
ggplot(plasma2,aes(x=week,y=plasma2$Indole.3.Acetic.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,4)+
  labs(title="Indole.3.Acetic.acid",subtitle = "(slope=-0.041,p=0.311)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))
