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

feces<-read.csv("feces metabolite without ND.csv",sep = ";")

#old
feces$diet<-factor(feces$diet,levels=c("NP","RP"))
feces$week<-factor(feces$week,levels=c("-1","0","1","2","3","4","5","6"))

#20251202
feces$week <- replace(feces$week, feces$week == -1, 0)
feces$diet<-factor(feces$diet,levels=c("NP","RP"))
feces$week<-factor(feces$week,levels=c("0","1","2","3","4","5","6"))

#NP
feces1<-subset(feces,grepl("NP", diet))
feces2<-subset(feces,grepl("NP", diet))

feces1$week %<>% as.character %<>% as.integer

Formic.acid
Acetic.acid
Propionic.acid
Butyric.acid
IsoButyric.acid
Valeric.acid
Isovaleric.acid
Caproic.acid
X2HydroxyButyric.acid
X2MethylButyric.acid
Heptanoic.acid
Lactic.acid
Indole.3.Propionic..acid
Indole.3.Lactic.acid
Indole.3.Acetic.acid 


model<-lme(Acetic.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$Acetic.acid))+geom_boxplot(lwd=0.6,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,800)+
  labs(title="Acetic.acid",subtitle = "(slope=4.645,p=0.525)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Propionic.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$Propionic.acid))+geom_boxplot(lwd=0.6,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,200)+
  labs(title="Propionic.acid",subtitle = "(slope=2.865,p=0.175)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Butyric.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$Butyric.acid))+geom_boxplot(lwd=0.6,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,200)+
  labs(title="Butyric.acid",subtitle = "(slope=2.778,p=0.234)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(IsoButyric.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$IsoButyric.acid))+geom_boxplot(lwd=0.6,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,30)+
  labs(title="IsoButyric.acid",subtitle = "(slope=0.303,p=0.370)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Valeric.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$Valeric.acid))+geom_boxplot(lwd=0.6,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,40)+
  labs(title="Valeric.acid",subtitle = "(slope=0.878,p=0.058)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Isovaleric.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$Isovaleric.acid))+geom_boxplot(lwd=0.6,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,30)+
  labs(title="Isovaleric.acid",subtitle = "(slope=0.479,p=0.287)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Caproic.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$Caproic.acid))+geom_boxplot(lwd=0.6,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,30)+
  labs(title="Caproic.acid",subtitle = "(slope=0.179,p=0.710)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(X2HydroxyButyric.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$X2HydroxyButyric.acid))+geom_boxplot(lwd=0.6,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,3)+
  labs(title="2-HydroxyButyric.acid",subtitle = "(slope=-0.005,p=0.895)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(X2MethylButyric.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$X2MethylButyric.acid))+geom_boxplot(lwd=0.6,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,30)+
  labs(title="2-MethylButyric.acid",subtitle = "(slope=0.354,p=0.273)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Heptanoic.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$Heptanoic.acid))+geom_boxplot(lwd=0.6,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,6)+
  labs(title="Heptanoic.acid",subtitle = "(slope=0.021,p=0.775)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Lactic.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$Lactic.acid))+geom_boxplot(lwd=0.6,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,80)+
  labs(title="Lactic.acid",subtitle = "(slope=0.525,p=0.363)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Indole.3.Propionic..acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$Indole.3.Propionic..acid))+geom_boxplot(lwd=0.6,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,3)+
  labs(title="Indole.3.Propionic.acid",subtitle = "(slope=0.033,p=0.079)",  x="",y = "")+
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
feces1<-subset(feces,grepl("RP", diet))
feces2<-subset(feces,grepl("RP", diet))

feces1$week %<>% as.character %<>% as.integer






model<-lme(Acetic.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$Acetic.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,800)+
  labs(title="Acetic.acid",subtitle = "(slope=4.122,p=0.452)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Propionic.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$Propionic.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,200)+
  labs(title="Propionic.acid",subtitle = "(slope=2.007,p=0.240)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Butyric.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$Butyric.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,200)+
  labs(title="Butyric.acid",subtitle = "(slope=-0.039,p=0.977)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(IsoButyric.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$IsoButyric.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,30)+
  labs(title="IsoButyric.acid",subtitle = "(slope=-0.133,p=0.676)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Valeric.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$Valeric.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,40)+
  labs(title="Valeric.acid",subtitle = "(slope=-0.388,p=0.400)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Isovaleric.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$Isovaleric.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,30)+
  labs(title="Isovaleric.acid",subtitle = "(slope=-0.267,p=0.504)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(X2HydroxyButyric.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$X2HydroxyButyric.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,3)+
  labs(title="2-HydroxyButyric.acid",subtitle = "(slope=-0.045,p=0.074)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(X2MethylButyric.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$X2MethylButyric.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,30)+
  labs(title="2-MethylButyric.acid",subtitle = "(slope=-0.201,p=0.548)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Lactic.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$Lactic.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,80)+
  labs(title="Lactic.acid",subtitle = "(slope=-0.901,p=0.346)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Indole.3.Propionic..acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$Indole.3.Propionic..acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,3)+
  labs(title="Indole.3.Propionic.acid",subtitle = "(slope=0.072,p=0.138)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))


#20251202
model<-lme(Acetic.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$Acetic.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,800)+
  labs(title="Acetic.acid",subtitle = "(slope=5.684,p=0.340)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Propionic.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$Propionic.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,200)+
  labs(title="Propionic.acid",subtitle = "(slope=2.415,p=0.193)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Butyric.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$Butyric.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,200)+
  labs(title="Butyric.acid",subtitle = "(slope=0.200,p=0.893)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(IsoButyric.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$IsoButyric.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,30)+
  labs(title="IsoButyric.acid",subtitle = "(slope=-0.015,p=0.966)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Valeric.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$Valeric.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,40)+
  labs(title="Valeric.acid",subtitle = "(slope=-0.191,p=0.704)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Isovaleric.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$Isovaleric.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,30)+
  labs(title="Isovaleric.acid",subtitle = "(slope=-0.094,p=0.830)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Caproic.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$Caproic.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,30)+
  labs(title="Caproic.acid",subtitle = "(slope=-0.958,p=0.058)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(X2HydroxyButyric.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$X2HydroxyButyric.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,3)+
  labs(title="2-HydroxyButyric.acid",subtitle = "(slope=-0.037,p=0.183)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(X2MethylButyric.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$X2MethylButyric.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,30)+
  labs(title="2-MethylButyric.acid",subtitle = "(slope=-0.060,p=0.869)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Heptanoic.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$Heptanoic.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,6)+
  labs(title="Heptanoic.acid",subtitle = "(slope=-0.173,p=0.074)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Lactic.acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$Lactic.acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,80)+
  labs(title="Lactic.acid",subtitle = "(slope=-0.644,p=0.536)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

model<-lme(Indole.3.Propionic..acid ~ week,data=feces1,random=~1|subject)
summary(model)
anova(model)
ggplot(feces2,aes(x=week,y=feces2$Indole.3.Propionic..acid))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(0,3)+
  labs(title="Indole.3.Propionic.acid",subtitle = "(slope=0.091,p=0.081)",  x="",y = "")+
  scale_x_discrete(labels=c("","","","",
                            "","","",""))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="black"),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))
