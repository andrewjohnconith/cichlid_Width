library(qtl); library(plyr); library(plotrix)
setwd("/Users/aconith/Library/CloudStorage/OneDrive-DePaulUniversity/DePaul/Research/Research/Width/Writing/GitHub/FineMap/LG12/")
Width<-read.csv("F5OutputData_20250723.csv")
Map<-read.csv("LG12_Stringent_HYBstringent.csv")
WidthMap<-merge(Width, Map, by="HybridID", all=F)

write.csv(WidthMap, "LG12Map_TrueWidth.csv")

LG12 <- read.cross(format="csv",file="LG12Map_TrueWidth.csv",
                           na.strings="NA",genotypes=c("AA","AB","BB"),
                           alleles=c("A","B"),convertXdata=TRUE)

#Check sample sizes
apply(LG12$geno$`12`$data, 2, table)
  #

#ScafNames<-names(LG1$geno$`1`$map)
ScafNames<-rownames(geno.table(LG12))[as.logical(apply(X = geno.table(LG12,12)[,3:5]>=10,MARGIN = 1,FUN = mean)==1)]
EffResult<-matrix(data = NA, nrow = length(ScafNames), ncol = 6)
         
for (i in 1:length(ScafNames)){
  effect<-effectplot(LG12, pheno.col=2, mname1=ScafNames[i], var.flag=c("group"), draw = F) #effect plot at qtl
  EffResult[i,]<-c(effect$Means, effect$SEs)
}


CombinedDataEffectE<-cbind.data.frame(ScafNames,as.numeric(sub("^[^_]*_", "", ScafNames)), EffResult,EffResult[,3]-EffResult[,1])
colnames(CombinedDataEffectE)<-c("Scaff", "Pos", "AA_mean", "AB_mean", "BB_mean", "AA_se", "AB_se", "BB_se", "AA.BB")

CombinedDataEffectEo<-CombinedDataEffectE[order(CombinedDataEffectE$Pos),]

write.csv(CombinedDataEffectEo,"LG12FineMapDataT_TrueWidth_Stringent_noaug.csv", quote = F, row.names = F)


##Plot
setwd("/Users/aconith/Library/CloudStorage/OneDrive-DePaulUniversity/DePaul/Research/Research/Width/Writing/GitHub/FineMap/LG12/")
CombinedDataEffectEo<-read.csv("LG12FineMapDataT_TrueWidth_Stringent_noaug.csv")

MapPP<-CombinedDataEffectEo
MapP<-MapPP[complete.cases(MapPP$AA.BB) & complete.cases(MapPP$AA_se) & complete.cases(MapPP$BB_se),]

par(pty='s', mar = c(5,5,2,5))
plot(MapP$Pos, MapP$AA.BB+MapP$AA_se, ylim = range(c(MapP$AA.BB,MapP$AA.BB+MapP$AA_se,MapP$AA.BB+MapP$BB_se,MapP$AA.BB-MapP$AA_se,MapP$AA.BB-MapP$BB_se), na.rm = T), type='n', lwd=1, lty=2, xlab = 'LG12', ylab = 'Avg. Pheno. Effect')
polygon(c(MapP$Pos,rev(MapP$Pos)),c(MapP$AA.BB+MapP$BB_se,rev(MapP$AA.BB-MapP$BB_se)), col = "dark blue", border = "dark blue", lwd=2)
polygon(c(MapP$Pos,rev(MapP$Pos)),c(MapP$AA.BB+MapP$AA_se,rev(MapP$AA.BB-MapP$AA_se)), col = "purple", border = "purple", lwd=2)
lines(MapP$Pos, MapP$AA.BB, col="light blue", lwd=1.5)


abline(h=0)
abline(v=17793994, col="red") #Bayes Int (Ast Cal 18057509)
abline(v=24284003, col="red") #(Ast Cal 10674474)
abline(v=17793994, col="orange") #Bayes Peak

#abline(v=9309817, col="blue") #Fine Map Peak #1
#abline(v=13917455, col="blue") #Fine Map Peak #2

abline(v=19735378, col="pink") #Smad4 (Ast Cal 15228213)
abline(v=19751125, col="pink") #(Ast Cal 15212350)

####GGPlot####
library(ggplot2); library(dplyr)
setwd("/Users/aconith/Library/CloudStorage/OneDrive-DePaulUniversity/DePaul/Research/Research/Width/Writing/GitHub/FineMap/LG12/")
CombinedDataEffectEo<-read.csv("LG12FineMapDataT_TrueWidth_Stringent_noaug.csv")

MapPP<-CombinedDataEffectEo
FullMap<-MapPP[complete.cases(MapPP$AA.BB) & complete.cases(MapPP$AA_se) & complete.cases(MapPP$BB_se),]

FineMap_Plot <- ggplot(FullMap, aes(x=Pos, y=AA.BB, fill = "#0571b0")) +
  geom_hline(yintercept = 0) +
  scale_color_manual(values=c("#0571b0")) +
  scale_fill_manual(values=c("#0571b0")) +
  coord_fixed(ratio=0.9)
#  facet_wrap(~ Trait, scales = "free", labeller=labeller(Trait = MyLabels), nrow = 1)

FineMap_PlotSE <- FineMap_Plot + theme_bw() + annotate("rect", xmin = 17793994, xmax = 24284003, ymin = -Inf, ymax = Inf, fill = "#404040", alpha = 0.1) +
  geom_ribbon(data = FullMap, alpha=0.3, aes(ymin=AA.BB-pmax(AA_se,BB_se), ymax=AA.BB+pmax(AA_se,BB_se)), col=NA) +
  geom_line(size=0.9, col="#0571b0") +
  labs(x = "Marker position on LG12 (Mbs)", y = "Average Phenotypic Effect") +
  theme(legend.position = "none", aspect.ratio = 1, legend.key=element_blank(), axis.ticks = element_blank(), panel.border = element_rect(colour = "dark gray", fill=NA, size=1))

FineMap_PlotSE +
  geom_vline(xintercept = 17793994, col="black", linetype="dotted") +
  geom_vline(xintercept = 24284003, col="black", linetype="dotted")

