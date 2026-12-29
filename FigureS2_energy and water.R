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
setwd("C:/Users/rcj140/OneDrive - University of Copenhagen/Chapter3-Clinical trial/7.energy and water data/")
setwd("E:/UCPH backup/Chapter3-Clinical trial/7.energy and water data/")

#linear mixed effects model
Sys.setenv(LANG="en")
#install.packages("nlme")
library(nlme)
library(magrittr)

energy<-read.csv("energy data KJg.csv",sep = ";")
#old
energy$diet<-factor(energy$diet,levels=c("NP","RP"))
energy$week<-factor(energy$week,levels=c("-1","0","1","2","3","4","5","6"))
energyfromzero <- energy[energy$week != "-1", ]
#20251202
energy$week <- replace(energy$week, energy$week == -1, 0)
energy$diet<-factor(energy$diet,levels=c("NP","RP"))
energy$week<-factor(energy$week,levels=c("0","1","2","3","4","5","6"))

#NP
energy1<-subset(energy,grepl("NP", diet))
energy2<-subset(energy,grepl("NP", diet))

energy1$week %<>% as.character %<>% as.integer

model<-lme(energy ~ week,data=energy1,random=~1|subject)
summary(model)
anova(model)

ggplot(energy2,aes(x=week,y=energy2$energy))+geom_boxplot(lwd=0.6,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(17.5,25)+
  labs(title="NP",subtitle = "(slope=-0.058,p=0.523)",  x="Week",y = "Fecal energy (KJ/g)")+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=12,color="black"),
        axis.text.x = element_text(color="black",size=10),
        axis.text.y = element_text(color="black",size=10),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))


#RP
energy1<-subset(energy,grepl("RP", diet))
energy2<-subset(energy,grepl("RP", diet))

energy1$week %<>% as.character %<>% as.integer

model<-lme(energy ~ week,data=energy1,random=~1|subject)
summary(model)
anova(model)

ggplot(energy2,aes(x=week,y=energy2$energy))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(17.5,25)+
  labs(title="RP",subtitle = "(slope=0.058,p=0.439)",  x="Week",y = "Fecal energy (KJ/g)")+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=12,color="black"),
        axis.text.x = element_text(color="black",size=10),
        axis.text.y = element_text(color="black",size=10),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

#water data
water<-read.csv("water data.csv",sep = ";")
#old
water$diet<-factor(water$diet,levels=c("NP","RP"))
water$week<-factor(water$week,levels=c("-1","0","1","2","3","4","5","6"))
waterfromzero <- water[water$week != "-1", ]
#20251203
water$week <- replace(water$week, water$week == -1, 0)
water$diet<-factor(water$diet,levels=c("NP","RP"))
water$week<-factor(water$week,levels=c("0","1","2","3","4","5","6"))

#NP
water1<-subset(water,grepl("NP", diet))
water2<-subset(water,grepl("NP", diet))

water1$week %<>% as.character %<>% as.integer

model<-lme(water ~ week,data=water1,random=~1|subject)
summary(model)
anova(model)

ggplot(water2,aes(x=week,y=water2$water))+geom_boxplot(lwd=0.6,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  #ylim(17.5,25)+
  labs(title="NP",subtitle = "(slope=0.001,p=0.658)",  x="Week",y = "Fecal water")+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=12,color="black"),
        axis.text.x = element_text(color="black",size=10),
        axis.text.y = element_text(color="black",size=10),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))


#RP
water1<-subset(water,grepl("RP", diet))
water2<-subset(water,grepl("RP", diet))

water1$week %<>% as.character %<>% as.integer

model<-lme(water ~ week,data=water1,random=~1|subject)
summary(model)
anova(model)

ggplot(water2,aes(x=week,y=water2$water))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  #ylim(17.5,25)+
  labs(title="RP",subtitle = "(slope=0.001,p=0.931)",  x="Week",y = "Fecal water")+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=12,color="black"),
        axis.text.x = element_text(color="black",size=10),
        axis.text.y = element_text(color="black",size=10),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))
