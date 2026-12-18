##Read in packages
library(ggplot2); library(dplyr)

setwd("/Users/aconith/Library/CloudStorage/OneDrive-DePaulUniversity/DePaul/Research/Research/Width/Writing/GitHub/Expression")
SmadData<-read.csv("SMAD.csv")

SmadData$Gene<-as.factor(SmadData$Gene)


####SMADs####
#Calculates mean, sd, se and IC
SpeciesOJPJ <- SmadData %>% 
  filter(Taxa == "Labeotropheus" | Taxa == "Tropheops") %>% 
  select(Taxa, Gene, dCT) 

# Calculates mean, sd, se and IC
my_sum_OJPJ <- SpeciesOJPJ %>%
  group_by(Taxa, Gene) %>%
  dplyr::summarize( 
    n=n(),
    mean=mean(dCT, na.rm = T),
    sd=sd(dCT, na.rm = T)
  ) %>%
  mutate( se=sd/sqrt(n))  %>%
  mutate( ic=se * qt((1-0.05)/2 + .5, n-1))

# Standard error
OJChart <- ggplot(my_sum_OJPJ, aes(x=Gene, y=mean, fill=factor(Taxa))) +
  geom_bar(stat="identity", position='dodge', alpha=0.5) +
  geom_point(data=SpeciesOJPJ,aes(y=dCT, x=Gene, group = factor(Taxa), color=factor(Taxa)), position = position_dodge(1))+
  scale_color_manual(values=c("#0571b0","#ca0020"), name="Clade", labels=c("Labeotropheus", "Tropheops")) +
  scale_fill_manual(values=c("#0571b0","#ca0020"), name="Clade", labels=c("Labeotropheus", "Tropheops")) +
  geom_errorbar(aes(x=Gene, ymin=mean-se, ymax=mean+se), position = position_dodge(.9), width=0.4, colour="orange", alpha=0.9, size=1.5) +
  ggtitle("Expression Level (±se)") + labs(y = "Relative Expression", x = "Taxa", fill = "Taxa") +
  theme_bw() + theme(aspect.ratio=1, legend.position = "none") +
  facet_wrap(~Gene, scales = "free", ncol = 4) #+ coord_fixed() 

OJChart


####ID - MSX####
BMPData<-read.csv("ID_MSX.csv")

SpeciesOJPJ <- BMPData %>% 
  filter(Taxa == "Labeotropheus" | Taxa == "Tropheops") %>% 
  filter(Gene == "ID1" | Gene == "MSX2") %>% 
  #filter(Gene == "ID1") %>% 
  select(Taxa, Gene, dCT) 

# Calculates mean, sd, se and IC
my_sum_OJPJ <- SpeciesOJPJ %>%
  group_by(Taxa, Gene) %>%
  dplyr::summarize( 
    n=n(),
    mean=mean(dCT, na.rm = T),
    sd=sd(dCT, na.rm = T)
  ) %>%
  mutate( se=sd/sqrt(n))  %>%
  mutate( ic=se * qt((1-0.05)/2 + .5, n-1))

# Standard error
OJChart <- ggplot(my_sum_OJPJ, aes(x=Gene, y=mean, fill=factor(Taxa))) +
  geom_bar(stat="identity", position='dodge', alpha=0.5) +
  geom_point(data=SpeciesOJPJ,aes(y=dCT, x=Gene, group = factor(Taxa), color=factor(Taxa)), position = position_dodge(1))+
  scale_color_manual(values=c("#0571b0","#ca0020"), name="Clade", labels=c("Labeotropheus", "Tropheops")) +
  scale_fill_manual(values=c("#0571b0","#ca0020"), name="Clade", labels=c("Labeotropheus", "Tropheops")) +
  geom_errorbar(aes(x=Gene, ymin=mean-se, ymax=mean+se), position = position_dodge(.9), width=0.4, colour="orange", alpha=0.9, size=1.5) +
  ggtitle("Expression Level (±se)") + labs(y = "Relative Expression", x = "Taxa", fill = "Taxa") +
  theme_bw() + theme(aspect.ratio=1, legend.position = "none") +
  facet_wrap(~Gene, scales = "free") #+ coord_fixed()

OJChart



####Statistics####
#Smad1
SmadData %>% filter(Gene=="SMAD1") %>%
{t.test(.$dCT ~ .$Taxa, var.equal = TRUE)}
#Smad2
SmadData %>% filter(Gene=="SMAD2") %>%
{t.test(.$dCT ~ .$Taxa, var.equal = TRUE)}
#Smad3
SmadData %>% filter(Gene=="SMAD3") %>%
{t.test(.$dCT ~ .$Taxa, var.equal = TRUE)}
#Smad4
SmadData %>% filter(Gene=="SMAD4") %>%
{t.test(.$dCT ~ .$Taxa, var.equal = TRUE)}
#Smad5
SmadData %>% filter(Gene=="SMAD5") %>%
{t.test(.$dCT ~ .$Taxa, var.equal = TRUE)}
#Smad6b
SmadData %>% filter(Gene=="SMAD6b") %>%
{t.test(.$dCT ~ .$Taxa, var.equal = TRUE)}
#Smad7
SmadData %>% filter(Gene=="SMAD7") %>%
{t.test(.$dCT ~ .$Taxa, var.equal = TRUE)}
#Smad9
SmadData %>% filter(Gene=="SMAD9") %>%
{t.test(.$dCT ~ .$Taxa, var.equal = TRUE)}

#ID1
BMPData %>% filter(Gene=="ID1") %>%
{t.test(.$dCT ~ .$Taxa, var.equal = TRUE)}
#MS2
BMPData %>% filter(Gene=="MSX2") %>%
{t.test(.$dCT ~ .$Taxa, var.equal = TRUE)}
