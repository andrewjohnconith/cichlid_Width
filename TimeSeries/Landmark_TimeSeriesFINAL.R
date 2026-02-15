####F5 Cichlid Data####
#Load in packages
library(geomorph); library(plyr); library(abind); library(ggplot2)
setwd("/Users/aconith/Library/CloudStorage/OneDrive-DePaulUniversity/DePaul/Research/Research/Width/Writing/GitHub/TimeSeries/")

####Data Engineering####
AllIndsA<-readland.tps("LOJ_p_20201105.tps", specID = "imageID")
AllIndsAz<-AllIndsA/1000

AllIndsB<-readland.tps("LFTRC_TimeSeries.tps", specID = "imageID")
RefInd<-c("TRC_36dpf_e07", "LF_32dpf_e22", "LF_36dpf_e06", "TRC_60dpf_j01", "LF_46dpf_e12")
AllIndsB[,,RefInd]<-AllIndsB[,,RefInd]/1000

AllIndsC<-readland.tps("CombinedP1.tps", specID = "ID")

AllIndsD<-readland.tps("20230428-Orig-F2.tps", specID = "imageID")
AllIndsDz<-AllIndsD/100

AllIndsE<-readland.tps("20241125_All.tps", specID = "ID")
AllIndsEz<-AllIndsE/1000



AllIndsFinal<-abind(AllIndsB, AllIndsAz, AllIndsC, AllIndsDz, AllIndsEz, along=3)
#writeland.tps(A = AllIndsB, file = "testland.tps")

#Procrustes superimposition
Y.gpa<-gpagen(AllIndsFinal)
Y.gpa$Csize

#Confirm reflections with PCA
FishPCA<-gm.prcomp(Y.gpa$coords)
plot(FishPCA)
text(FishPCA$x, pos = 4, label = dimnames(Y.gpa$coords)[[3]])
picknplot.shape(plot(FishPCA))

####Calculate quadrate rotation####
#(x1+x2)/2,(y1+y2 )/2,(z1+z2 )/2
adj.shape<-AllIndsFinal

MidPointQuadrateL<-array(matrix(data = NA, nrow = 1, ncol = dim(adj.shape)[2]),c(1,dim(adj.shape)[2],dim(adj.shape)[3]))
for(i in 1:dim(adj.shape)[3]){
  MidPointQuadrateL[,,i]<-c((adj.shape[7,1,i]+adj.shape[8,1,i])/2, (adj.shape[7,2,i]+adj.shape[8,2,i])/2, (adj.shape[7,3,i]+adj.shape[8,3,i])/2)
}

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


####Check LM positions####
lmk<- matrix(c(1,2,2,4,4,5,5,6,6,7,7,8,8,9,9,3,3,4,3,10,10,11,11,1,
               1,20,20,19,19,12,12,13,2,13,13,14,14,15,15,16,16,17,17,18,18,12),
             ncol=2, byrow = TRUE)
define.links(adj.shape.QJ[,,1], ptsize = 1,  links = lmk)


####Calculate Bone Lengths####
#Raw bone lengths
#Raw bone lengths
#Grab a few linear measures
lmk<- matrix(c(9,21,6,21,23,1,11,20,9,6,3,12,10,19,9,18),ncol=2, byrow = TRUE,
             dimnames=list(c("M_cInlever", "M_oInlever", "M_Outlever", "Width_AntWings", "JawDepth", "Width_DentArtic", "Width_DentWings", "Width_AscArmArtic"),c("start","end")))

CichlidM<-as.data.frame(interlmkdist(A = adj.shape.QJ, lmks = lmk))
CichlidM$MAc<-CichlidM$M_cInlever/CichlidM$M_Outlever
CichlidM$MAo<-CichlidM$M_oInlever/CichlidM$M_Outlever
CichlidM$WL_Ratio<-CichlidM$Width_AntWings/CichlidM$M_Outlever
CichlidM$DL_Ratio<-CichlidM$JawDepth/CichlidM$M_Outlever

CichlidM$Width_DentArticSUB<-CichlidM$Width_AntWings-CichlidM$Width_DentArtic

##Not Run
#Set residuals
plot(CichlidM$Width_AntWings~CichlidM$M_Outlever)
FitWidth<-lm(CichlidM$Width_AntWings~CichlidM$M_Outlever)
CichlidM$WLantwings_Resid<-FitWidth$residuals

plot(CichlidM$Width_DentArtic~CichlidM$M_Outlever)
FitWidth<-lm(CichlidM$Width_DentArtic~CichlidM$M_Outlever)
CichlidM$WLdentartic_Resid<-FitWidth$residuals

plot(CichlidM$Width_DentArticSUB~CichlidM$M_Outlever)
FitWidth<-lm(CichlidM$Width_DentArticSUB~CichlidM$M_Outlever)
CichlidM$Width_DentArticSUB_Resid<-FitWidth$residuals

CData<-cbind.data.frame(Y.gpa$Csize,CichlidM)
#write.csv(CData, "TimeseriesOutputData_20241203.csv", row.names = T)



####ALL LM####
library(ggplot2)
CichlidMdata<-read.csv("TimeseriesOutputData_20241203.csv")

gp.Taxa <- as.factor(CichlidMdata$Taxa)
gp.DPF <- as.factor(CichlidMdata$DPF)
gp.TaxaDPF <- as.factor(CichlidMdata$TaxaDPF)

DPFVec<-c("#33000f","#e7e1ef", "#d4b9da", "#c994c7", "#df65b0", "#e7298a", "#ce1256", "#980043", "#67001f")
DPFVec2<-c("#000000","#ffffd9", "#edf8b1", "#c7e9b4", "#7fcdbb", "#41b6c4", "#1d91c0", "#225ea8", "#253494", "#081d58")
DPFVecX<-c("#bdbdbd","#636363",DPFVec,DPFVec2)
TaxaVec<-c(16,16,17,15)


##M_Outlever-Width_AntWings##
p <- ggplot(CichlidMdata, aes(x=M_Outlever, y=Width_AntWings, fill=factor(Taxa))) +
  labs(colour = "Clade", x = "Jaw Length (mm)", y = "Dentary Width (mm)") +
  theme_bw()

A <- p + stat_smooth(aes(group=factor(Taxa)), method = "lm", formula = y ~ x, color="black") +
  scale_colour_manual(values=DPFVecX) +
  scale_fill_manual(values = c("gray","black","red","seagreen3")) +
  geom_point(size=2.5,aes(colour = factor(TaxaDPF), shape = factor(Taxa))) +
  scale_shape_manual(values=TaxaVec) +
  theme(legend.key=element_blank(), axis.ticks = element_blank(), panel.border = element_rect(colour = "dark gray", fill=NA, size=1))

A


##M_Outlever-Width_DentArtic##
p <- ggplot(CichlidMdata, aes(x=M_Outlever, y=Width_DentArtic, fill=factor(Taxa))) +
  labs(colour = "Clade", x = "Jaw Length (mm)", y = "Dentary-Articular Suture Width (mm)") +
  theme_bw()

B <- p + stat_smooth(aes(group=factor(Taxa)), method = "lm", formula = y ~ x, color="black") +
  scale_colour_manual(values=DPFVecX) +
  scale_fill_manual(values = c("gray","black","red","seagreen3")) +
  geom_point(size=2.5,aes(colour = factor(TaxaDPF), shape = factor(Taxa))) +
  scale_shape_manual(values=TaxaVec) +
  theme(legend.key=element_blank(), axis.ticks = element_blank(), panel.border = element_rect(colour = "dark gray", fill=NA, size=1))

B


##M_Outlever-Width_DentArticSUB##
p <- ggplot(CichlidMdata, aes(x=M_Outlever, y=Width_DentArticSUB, fill=factor(Taxa))) +
  labs(colour = "Clade", x = "Jaw Length (mm)", y = "Dentary Wing Width (mm)") +
  theme_bw()

C <- p + stat_smooth(aes(group=factor(Taxa)), method = "lm", formula = y ~ x, color="black") +
  scale_colour_manual(values=DPFVecX) +
  scale_fill_manual(values = c("gray","black","red","seagreen3")) +
  geom_point(size=2.5,aes(colour = factor(TaxaDPF), shape = factor(Taxa))) +
  scale_shape_manual(values=TaxaVec) +
  theme(legend.key=element_blank(), axis.ticks = element_blank(), panel.border = element_rect(colour = "dark gray", fill=NA, size=1))

C


library(cowplot)
plot_grid(A,B,C, nrow = 1)



####ALL LM Color 2####
library(ggplot2)
CichlidMdata<-read.csv("TimeseriesOutputData_20241203.csv")

gp.Taxa <- as.factor(CichlidMdata$Taxa)
gp.DPF <- as.factor(CichlidMdata$DPF)
gp.TaxaDPF <- as.factor(CichlidMdata$TaxaDPF)

DPFVec<-c("#ce1256")
DPFVec2<-c("#1d91c0")
#DPFVecX<-c("#bdbdbd","#636363",DPFVec,DPFVec2)
DPFVecX<-c("#bdbdbd","#636363",DPFVec,DPFVec2)
TaxaVec<-c(16,16,17,15)


##M_Outlever-Width_AntWings##
p <- ggplot(CichlidMdata, aes(x=M_Outlever, y=Width_AntWings, fill=factor(gp.Taxa))) +
  labs(colour = "Clade", x = "Jaw Length (mm)", y = "Dentary Width (mm)") +
  theme_bw()

A <- p + stat_smooth(aes(group=factor(gp.Taxa)), method = "lm", formula = y ~ x, color="black") +
  scale_colour_manual(values=DPFVecX) +
  scale_fill_manual(values = c("gray","black","red","lightblue")) +
  geom_point(size=2.5,aes(colour = factor(gp.Taxa), shape = factor(gp.Taxa))) +
  scale_shape_manual(values=TaxaVec) +
  theme(legend.key=element_blank(), axis.ticks = element_blank(), panel.border = element_rect(colour = "dark gray", fill=NA, size=1)) +
  theme(aspect.ratio=1, legend.position="none")

A


##M_Outlever-Width_DentArtic##
p <- ggplot(CichlidMdata, aes(x=M_Outlever, y=Width_DentArtic, fill=factor(Taxa))) +
  labs(colour = "Clade", x = "Jaw Length (mm)", y = "Dentary-Articular Suture Width (mm)") +
  theme_bw()

B <- p + stat_smooth(aes(group=factor(gp.Taxa)), method = "lm", formula = y ~ x, color="black") +
  scale_colour_manual(values=DPFVecX) +
  scale_fill_manual(values = c("gray","black","red","lightblue")) +
  geom_point(size=2.5,aes(colour = factor(gp.Taxa), shape = factor(gp.Taxa))) +
  scale_shape_manual(values=TaxaVec) +
  theme(legend.key=element_blank(), axis.ticks = element_blank(), panel.border = element_rect(colour = "dark gray", fill=NA, size=1)) +
  theme(aspect.ratio=1, legend.position="none")

B


##M_Outlever-Width_DentArticSUB##
p <- ggplot(CichlidMdata, aes(x=M_Outlever, y=Width_DentArticSUB, fill=factor(Taxa))) +
  labs(colour = "Clade", x = "Jaw Length (mm)", y = "Dentary Wing Width (mm)") +
  theme_bw()

C <- p + stat_smooth(aes(group=factor(gp.Taxa)), method = "lm", formula = y ~ x, color="black") +
  scale_colour_manual(values=DPFVecX) +
  scale_fill_manual(values = c("gray","black","red","lightblue")) +
  geom_point(size=2.5,aes(colour = factor(gp.Taxa), shape = factor(gp.Taxa))) +
  scale_shape_manual(values=TaxaVec) +
  theme(legend.key=element_blank(), axis.ticks = element_blank(), panel.border = element_rect(colour = "dark gray", fill=NA, size=1)) +
  theme(aspect.ratio=1, legend.position="none")

C


library(cowplot)
plot_grid(A,B,C, nrow = 1)



####No Hybrids####
library(ggplot2)
CichlidMdata<-read.csv("TimeseriesOutputData_20250731.csv")

gp.Taxa <- as.factor(CichlidMdata$Taxa)
gp.DPF <- as.factor(CichlidMdata$DPF)
gp.TaxaDPF <- as.factor(CichlidMdata$TaxaDPF)

DPFVec<-c("#ce1256")
DPFVec2<-c("#1d91c0")
DPFVecX<-c(DPFVec,DPFVec2)
TaxaVec<-c(17,15)





##M_Outlever-Width_AntWings##
p <- ggplot(CichlidMdata, aes(x=M_Outlever, y=Width_AntWings, fill=factor(Taxa))) +
  labs(colour = "Clade", x = "Jaw Length (mm)", y = "Dentary Width (mm)") +
  theme_bw()

A <- p + stat_smooth(aes(group=factor(gp.Taxa)), method = "lm", formula = y ~ x, color="black") +
  scale_colour_manual(values=DPFVecX) +
  scale_fill_manual(values = c("red","lightblue")) +
  geom_point(size=2.5,aes(colour = factor(gp.Taxa), shape = factor(gp.Taxa))) +
  scale_shape_manual(values=TaxaVec) +
  theme(legend.key=element_blank(), axis.ticks = element_blank(), panel.border = element_rect(colour = "dark gray", fill=NA, size=1)) +
  theme(aspect.ratio=1, legend.position="none")

A


##M_Outlever-Width_DentArtic##
p <- ggplot(CichlidMdata, aes(x=M_Outlever, y=Width_DentArtic, fill=factor(Taxa))) +
  labs(colour = "Clade", x = "Jaw Length (mm)", y = "Dentary-Articular Suture Width (mm)") +
  theme_bw()

B <- p + stat_smooth(aes(group=factor(gp.Taxa)), method = "lm", formula = y ~ x, color="black") +
  scale_colour_manual(values=DPFVecX) +
  scale_fill_manual(values = c("red","lightblue")) +
  geom_point(size=2.5,aes(colour = factor(gp.Taxa), shape = factor(gp.Taxa))) +
  scale_shape_manual(values=TaxaVec) +
  theme(legend.key=element_blank(), axis.ticks = element_blank(), panel.border = element_rect(colour = "dark gray", fill=NA, size=1)) +
  theme(aspect.ratio=1, legend.position="none")

B


##M_Outlever-Width_DentArticSUB##
p <- ggplot(CichlidMdata, aes(x=M_Outlever, y=Width_DentArticSUB, fill=factor(Taxa))) +
  labs(colour = "Clade", x = "Jaw Length (mm)", y = "Dentary Wing Width (mm)") +
  theme_bw()

C <- p + stat_smooth(aes(group=factor(gp.Taxa)), method = "lm", formula = y ~ x, color="black") +
  scale_colour_manual(values=DPFVecX) +
  scale_fill_manual(values = c("red","lightblue")) +
  geom_point(size=2.5,aes(colour = factor(gp.Taxa), shape = factor(gp.Taxa))) +
  scale_shape_manual(values=TaxaVec) +
  theme(legend.key=element_blank(), axis.ticks = element_blank(), panel.border = element_rect(colour = "dark gray", fill=NA, size=1)) +
  theme(aspect.ratio=1, legend.position="none")

C


library(cowplot)
plot_grid(A,B,C, nrow = 1)



####No F2 Hybrids####
library(ggplot2)
CichlidMdata<-read.csv("TimeseriesOutputData_20250718.csv")

gp.Taxa <- as.factor(CichlidMdata$Taxa)
gp.DPF <- as.factor(CichlidMdata$DPF)
gp.TaxaDPF <- as.factor(CichlidMdata$TaxaDPF)

DPFVec<-c("#ce1256")
DPFVec2<-c("#1d91c0")
DPFVecX<-c("#636363",DPFVec,DPFVec2)
TaxaVec<-c(16,17,15)


##M_Outlever-Width_AntWings##
p <- ggplot(CichlidMdata, aes(x=M_Outlever, y=Width_AntWings, fill=factor(Taxa))) +
  labs(colour = "Clade", x = "Jaw Length (mm)", y = "Dentary Width (mm)") +
  theme_bw()

A <- p + stat_smooth(aes(group=factor(gp.Taxa)), method = "lm", formula = y ~ x, color="black") +
  scale_colour_manual(values=DPFVecX) +
  scale_fill_manual(values = c("gray","red","lightblue")) +
  geom_point(size=2.5,aes(colour = factor(gp.Taxa), shape = factor(gp.Taxa))) +
  scale_shape_manual(values=TaxaVec) +
  theme(legend.key=element_blank(), axis.ticks = element_blank(), panel.border = element_rect(colour = "dark gray", fill=NA, size=1)) +
  theme(aspect.ratio=1, legend.position="none")

A


##M_Outlever-Width_DentArtic##
p <- ggplot(CichlidMdata, aes(x=M_Outlever, y=Width_DentArtic, fill=factor(Taxa))) +
  labs(colour = "Clade", x = "Jaw Length (mm)", y = "Dentary-Articular Suture Width (mm)") +
  theme_bw()

B <- p + stat_smooth(aes(group=factor(gp.Taxa)), method = "lm", formula = y ~ x, color="black") +
  scale_colour_manual(values=DPFVecX) +
  scale_fill_manual(values = c("gray","red","lightblue")) +
  geom_point(size=2.5,aes(colour = factor(gp.Taxa), shape = factor(gp.Taxa))) +
  scale_shape_manual(values=TaxaVec) +
  theme(legend.key=element_blank(), axis.ticks = element_blank(), panel.border = element_rect(colour = "dark gray", fill=NA, size=1)) +
  theme(aspect.ratio=1, legend.position="none")

B


##M_Outlever-Width_DentArticSUB##
p <- ggplot(CichlidMdata, aes(x=M_Outlever, y=Width_DentArticSUB, fill=factor(Taxa))) +
  labs(colour = "Clade", x = "Jaw Length (mm)", y = "Dentary Wing Width (mm)") +
  theme_bw()

C <- p + stat_smooth(aes(group=factor(gp.Taxa)), method = "lm", formula = y ~ x, color="black") +
  scale_colour_manual(values=DPFVecX) +
  scale_fill_manual(values = c("gray","red","lightblue")) +
  geom_point(size=2.5,aes(colour = factor(gp.Taxa), shape = factor(gp.Taxa))) +
  scale_shape_manual(values=TaxaVec) +
  theme(legend.key=element_blank(), axis.ticks = element_blank(), panel.border = element_rect(colour = "dark gray", fill=NA, size=1)) +
  theme(aspect.ratio=1, legend.position="none")

C


library(cowplot)
plot_grid(A,B,C, nrow = 1)



####Larval Fish####
library(ggplot2)
CichlidMdata<-read.csv("TimeseriesOutputLarva_20241203.csv")

gp.Taxa <- as.factor(CichlidMdata$Taxa)
gp.DPF <- as.factor(CichlidMdata$DPF)
gp.TaxaDPF <- as.factor(CichlidMdata$TaxaDPF)

DPFVec<-c("#ce1256")
DPFVec2<-c("#1d91c0")
DPFVecX<-c(DPFVec,DPFVec2)
TaxaVec<-c(17,15)

##M_Outlever-Width_AntWings##
p <- ggplot(CichlidMdata, aes(x=M_Outlever, y=Width_AntWings, fill=factor(Taxa))) +
  labs(colour = "Clade", x = "Jaw Length (mm)", y = "Dentary Width (mm)") +
  theme_bw()

A1  <- p + stat_smooth(aes(group=factor(gp.Taxa)), method = "lm", formula = y ~ x, color="black") +
  scale_colour_manual(values=DPFVecX) +
  scale_fill_manual(values = c("red","lightblue")) +
  geom_point(size=2.5,aes(colour = factor(gp.Taxa), shape = factor(gp.Taxa))) +
  scale_shape_manual(values=TaxaVec) +
  theme(legend.key=element_blank(), axis.ticks = element_blank(), panel.border = element_rect(colour = "dark gray", fill=NA, size=1)) +
  theme(aspect.ratio=1, legend.position="none")

A1

##M_Outlever-Width_DentArtic##
p <- ggplot(CichlidMdata, aes(x=M_Outlever, y=Width_DentArtic, fill=factor(Taxa))) +
  labs(colour = "Clade", x = "Jaw Length (mm)", y = "Dentary-Articular Suture Width (mm)") +
  theme_bw()

B1  <- p + stat_smooth(aes(group=factor(gp.Taxa)), method = "lm", formula = y ~ x, color="black") +
  scale_colour_manual(values=DPFVecX) +
  scale_fill_manual(values = c("red","lightblue")) +
  geom_point(size=2.5,aes(colour = factor(gp.Taxa), shape = factor(gp.Taxa))) +
  scale_shape_manual(values=TaxaVec) +
  theme(legend.key=element_blank(), axis.ticks = element_blank(), panel.border = element_rect(colour = "dark gray", fill=NA, size=1)) +
  theme(aspect.ratio=1, legend.position="none")

B1


##M_Outlever-Width_DentArticSUB##
p <- ggplot(CichlidMdata, aes(x=M_Outlever, y=Width_DentArticSUB, fill=factor(Taxa))) +
  labs(colour = "Clade", x = "Jaw Length (mm)", y = "Dentary Wing Width (mm)") +
  theme_bw()

C1  <- p + stat_smooth(aes(group=factor(gp.Taxa)), method = "lm", formula = y ~ x, color="black") +
  scale_colour_manual(values=DPFVecX) +
  scale_fill_manual(values = c("red","lightblue")) +
  geom_point(size=2.5,aes(colour = factor(gp.Taxa), shape = factor(gp.Taxa))) +
  scale_shape_manual(values=TaxaVec) +
  theme(legend.key=element_blank(), axis.ticks = element_blank(), panel.border = element_rect(colour = "dark gray", fill=NA, size=1)) +
  theme(aspect.ratio=1, legend.position="none")

C1


library(cowplot)
cowplot:::plot_grid(A1,B1,C1, nrow = 1)


####F2 Statistics####
library(ggplot2)
CichlidMdata<-read.csv("TimeseriesOutputData_20241203.csv")
F2only<-CichlidMdata[CichlidMdata$Taxa=="HYB_F2",]


par(pty='s', mfrow=c(1,3))
FitWidth<-lm(F2only$Width_AntWings~F2only$M_Outlever)
plot(F2only$Width_AntWings~F2only$M_Outlever, pch = 20, col="gray", xlab= "Jaw Length (um)", ylab = "Full Width (um)")
points(F2only$Width_AntWings~F2only$M_Outlever,col="black")
F2only$WLantwings_Resid<-FitWidth$residuals
abline(FitWidth, lwd=1)
summary(FitWidth)
coef(FitWidth)

FitWidth<-lm(F2only$Width_DentArtic~F2only$M_Outlever)
plot(F2only$Width_DentArtic~F2only$M_Outlever, pch = 20, col="gray", xlab= "Jaw Length (um)", ylab = "True Width (um)")
points(F2only$Width_DentArtic~F2only$M_Outlever,col="black")
F2only$WLdentartic_Resid<-FitWidth$residuals
abline(FitWidth, lwd=1)
summary(FitWidth)
coef(FitWidth)

FitWidth<-lm(F2only$Width_DentArticSUB~F2only$M_Outlever)
plot(F2only$Width_DentArticSUB~F2only$M_Outlever, pch = 20, col="gray", xlab= "Centroid Size (um)", ylab = "Wing Width (um)")
points(F2only$Width_DentArticSUB~F2only$M_Outlever,col="black")
F2only$Width_DentArticSUB_Resid<-FitWidth$residuals
abline(FitWidth, lwd=1)
abline(h=0, lwd=1)
summary(FitWidth)
coef(FitWidth)


####ANCOVA Statistics####
CichlidMdata<-read.csv("TimeseriesOutputData_20241203.csv") #[1] "LF" "TRC" "HYB_F5" "HYB_F2"
CichlidMdata<-read.csv("TimeseriesOutputData_20250718.csv") #[1] "LF" "TRC" "HYB_F5"
CichlidMdata<-read.csv("TimeseriesOutputData_20250731.csv") #[1] "LF" "TRC"
CichlidF2Data<-CichlidMdata[CichlidMdata$Taxa == "HYB_F2",]
unique(CichlidMdata$Taxa)

LFs<-CichlidMdata[CichlidMdata$Taxa == "LF",]
TRCs<-CichlidMdata[CichlidMdata$Taxa == "TRC",]

Fit1lf<-lm(LFs$Width_AntWings~LFs$M_Outlever)
plot(LFs$Width_AntWings~LFs$M_Outlever)
summary(Fit1lf)
coef(Fit1lf)

Fit1trc<-lm(TRCs$Width_AntWings~TRCs$M_Outlever)
plot(TRCs$Width_AntWings~TRCs$M_Outlever)
summary(Fit1trc)
coef(Fit1trc)

Model1 <- lm(Width_AntWings ~ M_Outlever * Taxa, data = CichlidMdata)
summary(Model1) #M_Outlever:TaxaTRC, -24.873 < 2e-16

Fit2lf<-lm(LFs$Width_DentArtic~LFs$M_Outlever)
plot(LFs$Width_DentArtic~LFs$M_Outlever)
summary(Fit2lf)
coef(Fit2lf)

Fit2trc<-lm(TRCs$Width_DentArtic~TRCs$M_Outlever)
plot(TRCs$Width_DentArtic~TRCs$M_Outlever)
summary(Fit2trc)
coef(Fit2trc)

Model2 <- lm(Width_DentArtic ~ M_Outlever * Taxa, data = CichlidMdata)
summary(Model2) #M_Outlever:TaxaTRC, -20.226 < 2e-16


Fit3lf<-lm(LFs$Width_DentArticSUB~LFs$M_Outlever)
plot(LFs$Width_DentArticSUB~LFs$M_Outlever)
summary(Fit3lf)
coef(Fit3lf)

Fit3trc<-lm(TRCs$Width_DentArticSUB~TRCs$M_Outlever)
plot(TRCs$Width_DentArticSUB~TRCs$M_Outlever)
summary(Fit3trc)
coef(Fit3trc)

Model3 <- lm(Width_DentArticSUB ~ M_Outlever * Taxa, data = CichlidMdata)
summary(Model3) #M_Outlever:TaxaTRC, -13.489 < 2e-16


##M_Outlever-Width_AntWings##
p <- ggplot(CichlidF2Data, aes(x=M_Outlever, y=Width_AntWings)) +
  labs(colour = "Clade", x = "Jaw Length (mm)", y = "Dentary Width (mm)") +
  theme_bw()

A <- p + stat_smooth(method = "lm", formula = y ~ x, color="black") +
  geom_point(size=2.5) +
  theme(legend.key=element_blank(), axis.ticks = element_blank(), panel.border = element_rect(colour = "dark gray", fill=NA, size=1)) +
  theme(aspect.ratio=1, legend.position="none")

A


##M_Outlever-Width_DentArtic##
p <- ggplot(CichlidF2Data, aes(x=M_Outlever, y=Width_DentArtic)) +
  labs(colour = "Clade", x = "Jaw Length (mm)", y ="Dentary-Articular Suture Width (mm)") +
  theme_bw()

B <- p + stat_smooth(method = "lm", formula = y ~ x, color="black") +
  geom_point(size=2.5) +
  theme(legend.key=element_blank(), axis.ticks = element_blank(), panel.border = element_rect(colour = "dark gray", fill=NA, size=1)) +
  theme(aspect.ratio=1, legend.position="none")

B


##M_Outlever-Width_DentArticSUB##
p <- ggplot(CichlidF2Data, aes(x=M_Outlever, y=Width_DentArticSUB)) +
  labs(colour = "Clade", x = "Jaw Length (mm)", y ="Dentary Wing Width (mm)") +
  theme_bw()

C <- p + stat_smooth(method = "lm", formula = y ~ x, color="black") +
  geom_point(size=2.5) +
  theme(legend.key=element_blank(), axis.ticks = element_blank(), panel.border = element_rect(colour = "dark gray", fill=NA, size=1)) +
  theme(aspect.ratio=1, legend.position="none")

C


library(cowplot)
plot_grid(A,B,C, nrow = 1)
