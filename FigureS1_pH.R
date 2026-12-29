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
library(nlme)
library(magrittr)

getwd()
setwd("C:/Users/rcj140/OneDrive - University of Copenhagen/Chapter3-Clinical trial/5.GM data/")
setwd("E:/UCPH backup/Chapter3-Clinical trial/5.GM data/")

data_dir <- "atlas_zhuqing/"

#pH
pH <- read.csv(file.path(data_dir, "pH1.csv"), sep = ";",
               header = TRUE)


#old
pH$diet.group<-factor(pH$diet.group,levels=c("NP","RP"))
pH$week<-factor(pH$week,levels=c("-1","0","1","2","3","4","5","6"))
pHfromzero <- pH[pH$week != "-1", ]
#20251202
pH$week <- replace(pH$week, pH$week == -1, 0)
pH$diet<-factor(pH$diet,levels=c("NP","RP"))
pH$week<-factor(pH$week,levels=c("0","1","2","3","4","5","6"))

#RP
pH1<-subset(pH,grepl("RP", diet.group))
pH2<-subset(pH,grepl("RP", diet.group))

pH1$week %<>% as.character %<>% as.integer

model<-lme(pH ~ week,data=pH1,random=~1|subject.number)
summary(model)
anova(model)

ggplot(pH2,aes(x=week,y=pH))+geom_boxplot(lwd=0.6,fill="#D18050")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(6,8)+
  labs(title="RP",subtitle = "(slope=0.051,p=0.021)",  x="week",y = "pH")+
  scale_x_discrete(labels=c("0","1","2",
                            "3","4","5","6"))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15,color="darkred"),
        axis.title.x = element_text(color="black",size=14),
        axis.title.y = element_text(color="black",size=14),
        axis.text.x = element_text(color="black",size=12),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

#NP
pH1<-subset(pH,grepl("NP", diet.group))
pH2<-subset(pH,grepl("NP", diet.group))

pH1$week %<>% as.character %<>% as.integer

model<-lme(pH ~ week,data=pH1,random=~1|subject.number)
summary(model)
anova(model)

ggplot(pH2,aes(x=week,y=pH))+geom_boxplot(lwd=0.6,fill="#79C46C")+
  #geom_jitter(aes(fill=diet),width=0.2,shape=21,size=1.8)+
  geom_abline(slope = summary(model)$tTable[2,1],
              intercept = summary(model)$tTable[1,1],size=0.8)+
  ylim(6,8)+
  labs(title="NP",subtitle = "(slope=-0.015,p=0.368)",  x="week",y = "pH")+
  scale_x_discrete(labels=c("0","1","2",
                            "3","4","5","6"))+
  theme_classic()+
  theme(legend.position ="none",
        plot.title = element_text(hjust = 0.5,size=16,),
        plot.subtitle=element_text(hjust = 0.5,size=15),
        axis.title.x = element_text(color="black",size=14),
        axis.title.y = element_text(color="black",size=14),
        axis.text.x = element_text(color="black",size=12),
        axis.text.y = element_text(color="black",size=12),
        axis.line.x= element_line(size = 1),
        axis.line.y=element_line(size=1))

#single person
pHsingle<-pH[pH$subject.number=="22",]
pHsingle$week<-factor(pHsingle$week)

ggplot(pHsingle, aes(x=week,y=pH,group=1))+
  geom_line(size=1,color='#d95f02')+
  theme_classic()+labs(y="Fecal pH")+ylim(5.2,8)+labs(title="Subject22")+
  theme(title = element_text(size=16),
        axis.text.x = element_text(color="black",size=14),
        axis.text.y = element_text(color="black",size=14),
        axis.title.x = element_text(size=16),
        axis.title.y = element_text(size=16,angle = 90))