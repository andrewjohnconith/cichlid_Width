library(qtl); library(plyr); library(plotrix)
setwd("/Users/aconith/Library/CloudStorage/OneDrive-DePaulUniversity/DePaul/Research/Research/Width/Writing/GitHub/FineMap/LG3/")
Width<-read.csv("F5OutputData_20241209.csv")
Map<-read.csv("LG3_Stringent_HYBstringent.csv")
WidthMap<-merge(Width, Map, by="HybridID", all=F)

write.csv(WidthMap, "LG3Map_WingWidth.csv")

LG3 <- read.cross(format="csv",file="LG3Map_WingWidth.csv",
                           na.strings="NA",genotypes=c("AA","AB","BB"),
                           alleles=c("A","B"),convertXdata=TRUE)

#Check sample sizes
apply(LG3$geno$`3`$data, 2, table)
  #

#ScafNames<-names(LG1$geno$`1`$map)
ScafNames<-rownames(geno.table(LG3))[as.logical(apply(X = geno.table(LG3,3)[,3:5]>=10,MARGIN = 1,FUN = mean)==1)]
EffResult<-matrix(data = NA, nrow = length(ScafNames), ncol = 6)
         
for (i in 1:length(ScafNames)){
  effect<-effectplot(LG3, pheno.col=2, mname1=ScafNames[i], var.flag=c("group"), draw = F) #effect plot at qtl
  EffResult[i,]<-c(effect$Means, effect$SEs)
}


CombinedDataEffectE<-cbind.data.frame(ScafNames,as.numeric(sub("^[^_]*_", "", ScafNames)), EffResult,EffResult[,3]-EffResult[,1])
colnames(CombinedDataEffectE)<-c("Scaff", "Pos", "AA_mean", "AB_mean", "BB_mean", "AA_se", "AB_se", "BB_se", "AA.BB")

CombinedDataEffectEo<-CombinedDataEffectE[order(CombinedDataEffectE$Pos),]

write.csv(CombinedDataEffectEo,"LG3FineMapDataT_WingWidth_Stringent_noaug.csv", quote = F, row.names = F)


##Plot
setwd("/Users/aconith/Library/CloudStorage/OneDrive-DePaulUniversity/DePaul/Research/Research/Width/Writing/GitHub/FineMap/LG3/")
CombinedDataEffectEo<-read.csv("LG3FineMapDataT_WingWidth_Stringent_noaug.csv")

MapPP<-CombinedDataEffectEo
MapP<-MapPP[complete.cases(MapPP$AA.BB) & complete.cases(MapPP$AA_se) & complete.cases(MapPP$BB_se),]

par(pty='s', mar = c(5,5,2,5))
plot(MapP$Pos, MapP$AA.BB+MapP$AA_se, ylim = range(c(MapP$AA.BB,MapP$AA.BB+MapP$AA_se,MapP$AA.BB+MapP$BB_se,MapP$AA.BB-MapP$AA_se,MapP$AA.BB-MapP$BB_se), na.rm = T), type='n', lwd=1, lty=2, xlab = 'LG3', ylab = 'Avg. Pheno. Effect')
polygon(c(MapP$Pos,rev(MapP$Pos)),c(MapP$AA.BB+MapP$AA_se,rev(MapP$AA.BB-MapP$AA_se)), col = "purple", border = "purple", lwd=2)
polygon(c(MapP$Pos,rev(MapP$Pos)),c(MapP$AA.BB+MapP$BB_se,rev(MapP$AA.BB-MapP$BB_se)), col = "dark blue", border = "dark blue", lwd=2)
lines(MapP$Pos, MapP$AA.BB, col="light blue", lwd=1.5)


abline(h=0)
abline(v=19853387, col="red") #Bayes Int (scaffold_83.361075)
abline(v=29534837, col="red") #Bayes Int (scaffold_209.450133)
abline(v=27205482, col="orange") #Bayes Peak (scaffold_37.1533667)

abline(v=27406377, col="blue") #Fine Map Peak #1

abline(v=26730103, col="pink") #sepsecs
abline(v=26745878, col="pink")

abline(v=26607981, col="pink") #ccdc149a
abline(v=26622826, col="pink")

abline(v=27117086, col="pink") #ADAMTSL1
abline(v=27016966, col="pink")



####GGPlot####
library(ggplot2); library(dplyr)
setwd("/Users/aconith/Library/CloudStorage/OneDrive-DePaulUniversity/DePaul/Research/Research/Width/Writing/GitHub/FineMap/LG3/")
CombinedDataEffectEo<-read.csv("LG3FineMapDataT_WingWidth_Stringent_noaug.csv")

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

FineMap_PlotSE +
  geom_vline(xintercept = 19853387, col="black", linetype="dotted") +
  geom_vline(xintercept = 29534837, col="black", linetype="dotted")
