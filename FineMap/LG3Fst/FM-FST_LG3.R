library(qtl); library(plyr); library(plotrix)
setwd("/Users/aconith/Library/CloudStorage/OneDrive-DePaulUniversity/DePaul/Research/Research/Width/Writing/GitHub/FineMap/LG3Fst/")
CombinedDataEffectEo<-read.csv("LG3FineMapDataT_WingWidth_Stringent_noaug_red.csv")

MapPP<-CombinedDataEffectEo
MapP<-MapPP[complete.cases(MapPP$AA.BB) & complete.cases(MapPP$AA_se) & complete.cases(MapPP$BB_se),]

par(pty='s', mar = c(5,5,2,5))
plot(MapP$Pos, MapP$AA.BB+MapP$AA_se, ylim = range(c(MapP$AA.BB,MapP$AA.BB+MapP$AA_se,MapP$AA.BB+MapP$BB_se,MapP$AA.BB-MapP$AA_se,MapP$AA.BB-MapP$BB_se), na.rm = T), type='n', lwd=1, lty=2, xlab = 'LG3', ylab = 'Avg. Pheno. Effect')
polygon(c(MapP$Pos,rev(MapP$Pos)),c(MapP$AA.BB+MapP$BB_se,rev(MapP$AA.BB-MapP$BB_se)), col = "dark blue", border = "dark blue", lwd=2)
polygon(c(MapP$Pos,rev(MapP$Pos)),c(MapP$AA.BB+MapP$AA_se,rev(MapP$AA.BB-MapP$AA_se)), col = "purple", border = "purple", lwd=2)
lines(MapP$Pos, MapP$AA.BB, col="light blue", lwd=1.5)

abline(h=0)
abline(v=19853387, col="red") #Bayes Int (scaffold_83.361075)
abline(v=29534837, col="red") #Bayes Int (scaffold_209.450133)
abline(v=27205482, col="orange") #Bayes Peak (scaffold_37.1533667)

abline(v=27406377, col="blue") #Fine Map Peak #1

FstMerge<-read.csv("LG3_LiftoverEd_red.csv")
par(new = T)
plot(FstMerge$start, FstMerge$Fst, cex=1, ylim=c(0,1), col="gray",  ylab="", xlab="", axes=F, pch=19)
par(new = T)
plot(FstMerge$start, FstMerge$Fst, cex=1, ylim=c(0,1), col="black",  ylab="", xlab="", axes=F, pch=1)

X<-seq(0,1,0.2)
axis(4, at=X, labels=X, col= "gray", col.axis="gray", las=2, lwd=1.9)
mtext("Fst", side=4, line=3, cex.lab=1, col="gray")

box(which = "plot", lty = "solid", lwd=2)

abline(v=26730103, col="pink") #sepsecs
abline(v=26745878, col="pink")

abline(v=26607981, col="pink") #ccdc149a
abline(v=26622826, col="pink")

abline(v=27117086, col="pink") #ADAMTSL1
abline(v=27016966, col="pink")


####GGPlot####
library(ggplot2); library(dplyr)
setwd("/Users/aconith/Library/CloudStorage/OneDrive-DePaulUniversity/DePaul/Research/Research/Width/Writing/GitHub/FineMap/LG3Fst/")
CombinedDataEffectEo<-read.csv("LG3FineMapDataT_WingWidth_Stringent_noaug_red.csv")

MapPP<-CombinedDataEffectEo
FullMap<-MapPP[complete.cases(MapPP$AA.BB) & complete.cases(MapPP$AA_se) & complete.cases(MapPP$BB_se),]

FineMap_Plot <- ggplot(FullMap, aes(x=Pos, y=AA.BB, fill = "#ca0020")) +
  geom_hline(yintercept = 0) +
  scale_color_manual(values=c("#ca0020")) +
  scale_fill_manual(values=c("#ca0020")) +
  coord_fixed(ratio=0.9)
#  facet_wrap(~ Trait, scales = "free", labeller=labeller(Trait = MyLabels), nrow = 1)

FineMap_PlotSE <- FineMap_Plot + theme_bw() + annotate("rect", xmin = 19853387, xmax = 29534837, ymin = -Inf, ymax = Inf, fill = "#404040", alpha = 0.1) +
  geom_ribbon(data = FullMap, alpha=0.3, aes(ymin=AA.BB-pmax(AA_se,BB_se), ymax=AA.BB+pmax(AA_se,BB_se)), col=NA) +
  geom_line(size=0.9, col="#ca0020") +
  labs(x = "Marker position on LG3 (Mbs)", y = "Average Phenotypic Effect") +
  theme(legend.position = "none", aspect.ratio = 1, legend.key=element_blank(), axis.ticks = element_blank(), panel.border = element_rect(colour = "dark gray", fill=NA, size=1))

FineMap_PlotSElg3 <- FineMap_PlotSE +
  geom_vline(xintercept = 19853387, col="black", linetype="dotted") +
  geom_vline(xintercept = 29534837, col="black", linetype="dotted")

####Fst Plot####
#Read in data
FstMerge<-read.csv("LG3_LiftoverEd_red.csv")

p <- ggplot(FstMerge, aes(x=start, y=Fst)) +
  labs(x = "Marker position on LG3 (Mbs)", y = "Average Phenotypic Effect") +
  theme_bw()

D <- p + geom_point(size=2.5) +
  theme(legend.key=element_blank(), axis.ticks = element_blank(), panel.border = element_rect(colour = "dark gray", fill=NA, size=1)) +
  theme(aspect.ratio=1, legend.position="none")

FineMap_FstPointGene <- D + 
  geom_vline(xintercept = 19853387, col="black", linetype="dotted") +
  geom_vline(xintercept = 29534837, col="black", linetype="dotted") +
  geom_hline(yintercept = 0.6, col="dark gray", linetype="dashed") #Fst threshold


####Combined Plot####
library(cowplot)
plot_grid(FineMap_PlotSElg3, FineMap_FstPointGene, nrow = 1)
