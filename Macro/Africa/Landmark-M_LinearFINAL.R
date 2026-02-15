library(geomorph); library(abind); library(plyr); library(geiger)

#Set WD
setwd("/Users/aconith/Library/CloudStorage/OneDrive-DePaulUniversity/DePaul/Research/Research/Width/Writing/GitHub/Macro/Africa/")

#Read in data and TPS file
  #Correct scaling
NaturalInds1<-readland.tps("MacroLOJ_20210518.tps", specID = "imageID", readcurves = F)
RefInd<-c("Labful-01_LOJ", "Labful-14_LOJ", "Labful-N2_LOJ", "Mayaur-25_LOJ", "Mayaur-26_LOJ", "Mayaur-28_LOJ", "Maybar-01_LOJ", "Maybar-1593_LOJ", "Maybar-1600_LOJ", "Mayben-1603_LOJ", "Mayben-1604_LOJ", "Mayben-1605_LOJ", "Mayben-1609_LOJ", "MayzebMu-03_LOJ", "MayzebMU-07_LOJ", "MayzebMU-19_LOJ", "Nimlin_LOJ", "Petnig_LOJ", "TrograDI_08_LOJ", "TrograDI_10_LOJ", "TrograDI_27_LOJ", "TrograOI_109_LOJ", "TrograOI_124_LOJ", "TrograOI_131_LOJ", "TromacTW-160_LOJ", "TromacTW-161_LOJ", "TromacTW-163_LOJ", "TromicOI-0322_LOJ", "TromicOI-1147_LOJ")
NaturalInds1[,,RefInd]<-NaturalInds1[,,RefInd]/1000
RefInd<-c("Chibel_LOJ")
NaturalInds1[,,RefInd]<-NaturalInds1[,,RefInd]/10

#Removed Boulengerochromis_microlepis
NaturalInds2<-readland.tps("MacroLOJ_20241127.tps", specID = "imageID", readcurves = F)
RefInd<-c("Boulengerochromis_microlepis")
RefInc<-dimnames(NaturalInds2)[[3]][!dimnames(NaturalInds2)[[3]]%in%RefInd]
NaturalInds2<-NaturalInds2[,,RefInc]

NaturalInds3<-readland.tps("MacroLOJ_20241202.tps", specID = "imageID", readcurves = F)

NaturalInds <- abind(NaturalInds1, NaturalInds2, NaturalInds3, along = 3)

#Procrustes
Y.gpa<-gpagen(NaturalInds)
Y.gpa$Csize

PCA_Macro<-gm.prcomp(Y.gpa$coords)
plot(PCA_Macro, pch=19, cex=0.8)
text(PCA_Macro$x, pos = 4, label = dimnames(Y.gpa$coords)[[3]], cex=0.4)
picknplot.shape(plot(PCA_Macro),method = "points", mag = 2)

adj.shape<-NaturalInds

####Calculate quadrate rotation####
#(x1+x2)/2,(y1+y2 )/2,(z1+z2 )/2
MidPointQuadrateL<-array(matrix(data = NA, nrow = 1, ncol = dim(adj.shape)[2]),c(1,dim(adj.shape)[2],dim(adj.shape)[3]))
for(i in 1:dim(adj.shape)[3]){
  MidPointQuadrateL[,,i]<-c((adj.shape[7,1,i]+adj.shape[8,1,i])/2, (adj.shape[7,2,i]+adj.shape[8,2,i])/2, (adj.shape[7,3,i]+adj.shape[8,3,i])/2)
}

#adj.shape.Q<-abind(adj.shape,MidPointQuadrateL,along = 1)

MidPointQuadrateR<-array(matrix(data = NA, nrow = 1, ncol = dim(adj.shape)[2]),c(1,dim(adj.shape)[2],dim(adj.shape)[3]))
for(i in 1:dim(adj.shape)[3]){
  MidPointQuadrateR[,,i]<-c((adj.shape[16,1,i]+adj.shape[17,1,i])/2, (adj.shape[16,2,i]+adj.shape[17,2,i])/2, (adj.shape[16,3,i]+adj.shape[17,3,i])/2)
}

adj.shape.Q<-abind(adj.shape,MidPointQuadrateL,MidPointQuadrateR,along = 1)

MidPointJaw<-array(matrix(data = NA, nrow = 1, ncol = dim(adj.shape.Q)[2]),c(1,dim(adj.shape.Q)[2],dim(adj.shape.Q)[3]))
for(i in 1:dim(adj.shape.Q)[3]){
  MidPointJaw[,,i]<-c((adj.shape.Q[21,1,i]+adj.shape.Q[22,1,i])/2, (adj.shape.Q[21,2,i]+adj.shape.Q[22,2,i])/2, (adj.shape.Q[21,3,i]+adj.shape.Q[22,3,i])/2)
}

adj.shape.QJ<-abind(adj.shape.Q,MidPointJaw,along = 1)

###Check LM positions###
lmk<- matrix(c(1,2,2,4,4,5,5,6,6,7,7,8,8,9,9,3,3,4,3,10,10,11,11,1,
               1,20,20,19,19,12,12,13,2,13,13,14,14,15,15,16,16,17,17,18,18,12),
             ncol=2, byrow = TRUE)

define.links(adj.shape.QJ[,,"Stigmatochromis_macrorhyncos"], ptsize = 1,  links = lmk)
define.links(adj.shape.QJ[,,"Petpol_LOJ"], ptsize = 1,  links = lmk)
define.links(adj.shape.QJ[,,"Permin_LOJ"], ptsize = 1,  links = lmk)


####Calculate Bone Lengths####
#Raw bone lengths
lmk<- matrix(c(9,21,6,21,23,1,11,20,9,6,3,12,10,19,9,18),ncol=2, byrow = TRUE,
             dimnames=list(c("M_cInlever", "M_oInlever", "M_Outlever", "Width_AntWings", "JawDepth", "Width_DentArtic", "Width_DentWings", "Width_AscArmArtic"),c("start","end")))

CichlidM<-as.data.frame(interlmkdist(A = adj.shape.QJ, lmks = lmk))
CichlidM$MAc<-CichlidM$M_cInlever/CichlidM$M_Outlever
CichlidM$MAo<-CichlidM$M_oInlever/CichlidM$M_Outlever
CichlidM$WL_Ratio<-CichlidM$Width_AntWings/CichlidM$M_Outlever
CichlidM$DL_Ratio<-CichlidM$JawDepth/CichlidM$M_Outlever

CichlidM$Width_DentArticSUB<-CichlidM$Width_AntWings-CichlidM$Width_DentArtic
CichlidM$Width_DentWingsSUB<-CichlidM$Width_AntWings-CichlidM$Width_DentWings
CichlidM$Width_AscArmArticSUB<-CichlidM$Width_AntWings-CichlidM$Width_AscArmArtic

CData<-cbind.data.frame(Y.gpa$Csize,CichlidM)
#write.csv(CData, "MacroOutputData_20250801.csv", row.names = T)


MacroDat<-read.csv("MacroOutputData_20250801.csv")
MeanMacroDat<-aggregate(x = cbind(as.factor(Lake), as.factor(Group), Csize, M_cInlever, M_oInlever, M_Outlever, Width_AntWings, JawDepth, Width_DentArtic, Width_DentWings, Width_AscArmArtic, MAc, MAo, WL_Ratio, DL_Ratio, Width_DentArticSUB, Width_DentWingsSUB, Width_AscArmArticSUB)~TaxaID, FUN="mean", data = MacroDat)
#write.csv(MeanMacroDat, "MeanMacroOutputData_20250801.csv", row.names = T)

####PCM####
Tree<-read.tree("CichlidTreeNature2020.tre")
TaxaIDData<-read.csv("MeanMacroOutputData_20250801.csv", row.names = 1)

Pruning<-treedata(Tree, TaxaIDData)
Ftree<-Pruning$phy
FTree<-ladderize(Ftree)
FData<-Pruning$data

FData <- FData[match(FTree$tip.label, rownames(FData)),]
FData<-as.data.frame(FData)

plot(FTree, label.offset = 0.5, cex = 0.25)

library(caper)
Tree<-read.tree("CichlidTreeNature2020.tre")
TaxaIDData<-read.csv("MeanMacroOutputData_20250801.csv")
ComData<-comparative.data(Tree, TaxaIDData, 'TaxaID')

COLVEC<-c("#ff7f00", "#e41a1c", "#4daf4a", "#377eb8", "#984ea3")
ComData$data$Group<-as.factor(ComData$data$Group)

##MAc##
MAc <- pgls(M_cInlever ~ M_Outlever, data=ComData, lambda='ML')
summary(MAc)
coef(MAc) 

p <- ggplot(ComData$data, aes(x=M_Outlever, y=M_cInlever, fill=factor(Group))) +
  labs(colour = "Clade", x = "Jaw Length (mm)", y = "Asc. Arm. Height (mm)") +
  theme_bw()

A <- p + geom_abline(intercept = coef(MAc)[1], slope = coef(MAc)[2]) +
  geom_point(size=2.5,aes(colour = factor(Group))) +
  scale_colour_manual(values=COLVEC) +
  theme(legend.key=element_blank(), axis.ticks = element_blank(), panel.border = element_rect(colour = "dark gray", fill=NA, size=1))

A


##MAo##
MAo <- pgls(M_oInlever ~ M_Outlever, data=ComData, lambda='ML')
summary(MAo)
coef(MAo) 

p <- ggplot(ComData$data, aes(x=M_Outlever, y=M_oInlever, fill=factor(Group))) +
  labs(colour = "Clade", x = "Jaw Length (mm)", y = "RA Height (mm)") +
  theme_bw()

B <- p + geom_abline(intercept = coef(MAo)[1], slope = coef(MAo)[2]) +
  geom_point(size=2.5,aes(colour = factor(Group))) +
  scale_colour_manual(values=COLVEC) +
  theme(legend.key=element_blank(), axis.ticks = element_blank(), panel.border = element_rect(colour = "dark gray", fill=NA, size=1))

B


##Full Width##
JWidth <- pgls(Width_AntWings ~ M_Outlever, data=ComData, lambda='ML')
summary(JWidth)
coef(JWidth)

p <- ggplot(ComData$data, aes(x=M_Outlever, y=Width_AntWings, fill=factor(Group))) +
  labs(colour = "Clade", x = "Jaw Length (mm)", y = "Dentary Width (mm)") +
  theme_bw()

C <- p + geom_abline(intercept = coef(JWidth)[1], slope = coef(JWidth)[2]) +
  geom_point(size=2.5,aes(colour = factor(Group))) +
  scale_colour_manual(values=COLVEC) +
  theme(legend.key=element_blank(), axis.ticks = element_blank(), panel.border = element_rect(colour = "dark gray", fill=NA, size=1)) +
  theme(aspect.ratio=1, legend.position="none")
C


##True Width##
TWidth <- pgls(Width_DentArtic ~ M_Outlever, data=ComData, lambda='ML')
summary(TWidth)
coef(TWidth)

p <- ggplot(ComData$data, aes(x=M_Outlever, y=Width_DentArtic, fill=factor(Group))) +
  labs(colour = "Clade", x = "Jaw Length (mm)", y = "Dentary-Articular Suture Width (mm)") +
  theme_bw()

D <- p + geom_abline(intercept = coef(TWidth)[1], slope = coef(TWidth)[2]) +
  geom_point(size=2.5,aes(colour = factor(Group))) +
  scale_colour_manual(values=COLVEC) +
  theme(legend.key=element_blank(), axis.ticks = element_blank(), panel.border = element_rect(colour = "dark gray", fill=NA, size=1)) +
  theme(aspect.ratio=1, legend.position="none")
D


##Wing Width##
WWidth <- pgls(Width_DentArticSUB ~ M_Outlever, data=ComData, lambda='ML')
summary(WWidth)
coef(WWidth)

p <- ggplot(ComData$data, aes(x=M_Outlever, y=Width_DentArticSUB, fill=factor(Group))) +
  labs(colour = "Clade", x = "Jaw Length (mm)", y = "Dentary Wing Width (mm)") +
  theme_bw()

E <- p + geom_abline(intercept = coef(WWidth)[1], slope = coef(WWidth)[2]) +
  geom_hline(yintercept = 0, linewidth = 0.25) +
  geom_point(size=2.5,aes(colour = factor(Group))) +
  scale_colour_manual(values=COLVEC) +
  theme(legend.key=element_blank(), axis.ticks = element_blank(), panel.border = element_rect(colour = "dark gray", fill=NA, size=1)) +
  theme(aspect.ratio=1, legend.position="none")
E

library(cowplot)
plot_grid(C, D, E, nrow = 1)


##Length##
Length <- pgls(M_Outlever ~ Csize, data=ComData, lambda='ML')
summary(Length)
coef(Length) 

p <- ggplot(ComData$data, aes(x=Csize, y=M_Outlever, fill=factor(Group), , label = rownames(ComData$data))) +
  labs(colour = "Clade", x = "Centroid Size (mm)", y = "Jaw Length (mm)") +
  theme_bw()

G <- p + geom_abline(intercept = coef(Length)[1], slope = coef(Length)[2]) +
  geom_point(size=2.5,aes(colour = factor(Group))) +
  scale_colour_manual(values=COLVEC) +
  theme(legend.key=element_blank(), axis.ticks = element_blank(), panel.border = element_rect(colour = "dark gray", fill=NA, size=1))

G #+geom_text(size=2)
