####F5 Cichlid Data####
#Load packages
library(geomorph); library(plyr); library(abind)
setwd("/Users/aconith/Library/CloudStorage/OneDrive-DePaulUniversity/DePaul/Research/Research/Width/Writing/GitHub/Hybrids/")

AllInds<-readland.tps("20241125_All.tps", specID = "ID")

#Procrustes superimposition
Y.gpa<-gpagen(AllInds)

#Confirm reflections with PCA
FishPCA<-gm.prcomp(Y.gpa$coords)
plot(FishPCA)
text(FishPCA$x, pos = 4, label = dimnames(Y.gpa$coords)[[3]])
picknplot.shape(plot(FishPCA))

adj.shape<-AllInds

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

define.links(adj.shape.QJ[,,21], ptsize = 1,  links = lmk)



####Calculate Bone Lengths####
#Raw bone lengths
lmk<- matrix(c(9,21,6,21,23,1,11,20,9,6,4,10,3,12,10,19,9,18),ncol=2, byrow = TRUE,
             dimnames=list(c("M_cInlever", "M_oInlever", "M_Outlever", "Width_AntWings", "JawDepth", "DentDepth", "Width_DentArtic", "Width_DentWings", "Width_AscArmArtic"),c("start","end")))

CichlidM<-as.data.frame(interlmkdist(A = adj.shape.QJ, lmks = lmk))
CichlidM$MAc<-CichlidM$M_cInlever/CichlidM$M_Outlever
CichlidM$MAo<-CichlidM$M_oInlever/CichlidM$M_Outlever
CichlidM$WL_Ratio<-CichlidM$Width_AntWings/CichlidM$M_Outlever
CichlidM$DL_Ratio<-CichlidM$JawDepth/CichlidM$M_Outlever

CichlidM$Width_DentArticSUB<-CichlidM$Width_AntWings-CichlidM$Width_DentArtic
CichlidM$Width_DentWingsSUB<-CichlidM$Width_AntWings-CichlidM$Width_DentWings
CichlidM$Width_AscArmArticSUB<-CichlidM$Width_AntWings-CichlidM$Width_AscArmArtic

par(pty='s', mfrow=c(1,3))
FitWidth<-lm(CichlidM$Width_AntWings~CichlidM$M_Outlever)
plot(CichlidM$Width_AntWings~CichlidM$M_Outlever, pch = 20, col="gray", xlab= "Jaw Length (um)", ylab = "Full Width (um)")
points(CichlidM$Width_AntWings~CichlidM$M_Outlever,col="black")
CichlidM$WLantwings_Resid<-FitWidth$residuals
abline(FitWidth, lwd=1)
summary(FitWidth)
coef(FitWidth)

FitWidth<-lm(CichlidM$Width_DentArtic~CichlidM$M_Outlever)
plot(CichlidM$Width_DentArtic~CichlidM$M_Outlever, pch = 20, col="gray", xlab= "Jaw Length (um)", ylab = "True Width (um)")
points(CichlidM$Width_DentArtic~CichlidM$M_Outlever,col="black")
CichlidM$WLdentartic_Resid<-FitWidth$residuals
abline(FitWidth, lwd=1)
summary(FitWidth)
coef(FitWidth)

FitWidth<-lm(CichlidM$Width_DentArticSUB~CichlidM$M_Outlever)
plot(CichlidM$Width_DentArticSUB~CichlidM$M_Outlever, pch = 20, col="gray", xlab= "Centroid Size (um)", ylab = "Wing Width (um)")
points(CichlidM$Width_DentArticSUB~CichlidM$M_Outlever,col="black")
CichlidM$Width_DentArticSUB_Resid<-FitWidth$residuals
abline(FitWidth, lwd=1)
abline(h=0, lwd=1)
summary(FitWidth)
coef(FitWidth)

par(pty='s', mfrow=c(1,1))
FitWidth<-lm(CichlidM$M_Outlever~Y.gpa$Csize)
CichlidM$Length<-FitWidth$residuals

FitWidth<-lm(CichlidM$JawDepth~CichlidM$M_Outlever)
CichlidM$ProcessDepth<-FitWidth$residuals

FitWidth<-lm(CichlidM$DentDepth~CichlidM$M_Outlever)
CichlidM$DentaryDepth<-FitWidth$residuals

CData<-cbind.data.frame(Y.gpa$Csize,CichlidM)
#write.csv(CData, "F5OutputData_20250731.csv", row.names = T)



####Hybrid Regressions####
library(ggplot2)
CichlidHybM<-read.csv(file = "F5OutputData_20250731.csv", row.names = 1)

##M_Outlever-Width_AntWings##
p <- ggplot(CichlidHybM, aes(x=M_Outlever/1000, y=Width_AntWings/1000)) +
  labs(colour = "Clade", x = "Jaw Length (mm)", y = "Dentary Width (mm)") +
  theme_bw()

A <- p + stat_smooth(method = "lm", formula = y ~ x, color="black") +
  geom_point(size=2.5) +
  theme(legend.key=element_blank(), axis.ticks = element_blank(), panel.border = element_rect(colour = "dark gray", fill=NA, size=1)) +
  theme(aspect.ratio=1, legend.position="none")

A


##M_Outlever-Width_DentArtic##
p <- ggplot(CichlidHybM, aes(x=M_Outlever/1000, y=Width_DentArtic/1000)) +
  labs(colour = "Clade", x = "Jaw Length (mm)", y ="Dentary-Articular Suture Width (mm)") +
  theme_bw()

B <- p + stat_smooth(method = "lm", formula = y ~ x, color="black") +
  geom_point(size=2.5) +
  theme(legend.key=element_blank(), axis.ticks = element_blank(), panel.border = element_rect(colour = "dark gray", fill=NA, size=1)) +
  theme(aspect.ratio=1, legend.position="none")

B


##M_Outlever-Width_DentArticSUB##
p <- ggplot(CichlidHybM, aes(x=M_Outlever/1000, y=Width_DentArticSUB/1000)) +
  labs(colour = "Clade", x = "Jaw Length (mm)", y ="Dentary Wing Width (mm)") +
  theme_bw()

C <- p + stat_smooth(method = "lm", formula = y ~ x, color="black") +
  geom_point(size=2.5) +
  theme(legend.key=element_blank(), axis.ticks = element_blank(), panel.border = element_rect(colour = "dark gray", fill=NA, size=1)) +
  theme(aspect.ratio=1, legend.position="none")

C


library(cowplot)
plot_grid(A,B,C, nrow = 1)
