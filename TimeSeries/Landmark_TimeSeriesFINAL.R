####F5 Cichlid Data####
#Load in packages
library(geomorph); library(plyr); library(abind); library(ggplot2)
setwd("/Users/aconith/Library/CloudStorage/OneDrive-DePaulUniversity/DePaul/Research/Research/Width/Writing/GitHub/TimeSeries/")

####Data Engineering####
AllInds<-readland.tps("Timeseries_20261217.tps", specID = "ID")

#Procrustes superimposition
Y.gpa<-gpagen(AllInds)

#Confirm reflections with PCA
FishPCA<-gm.prcomp(Y.gpa$coords)
plot(FishPCA)
text(FishPCA$x, pos = 4, label = dimnames(Y.gpa$coords)[[3]])
picknplot.shape(plot(FishPCA))

####Calculate quadrate rotation####
#(x1+x2)/2,(y1+y2 )/2,(z1+z2 )/2
adj.shape<-AllInds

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

####All Individuals####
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


####ANCOVA/LM Statistics####
CichlidMdata<-read.csv("TimeseriesOutputData_20241203.csv") #[1] "LF" "TRC" "HYB_F5" "HYB_F2"
CichlidMdata<-CichlidMdata[CichlidMdata$Taxa == "LF" | CichlidMdata$Taxa == "TRC",]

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
anova(Model1) #M_Outlever:TaxaTRC, 367.50 < 2.2e-16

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
anova(Model2) #M_Outlever:TaxaTRC, 276.50 < 2e-16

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
anova(Model3) #M_Outlever:TaxaTRC, 195.89 < 2e-16


####Hybrid Stats####
CichlidMdata<-read.csv("TimeseriesOutputData_20241203.csv") #[1] "LF" "TRC" "HYB_F5" "HYB_F2"
HYB_F2s<-CichlidMdata[CichlidMdata$Taxa == "HYB_F2",]
HYB_F5s<-CichlidMdata[CichlidMdata$Taxa == "HYB_F5",]

##F2
Fit1F2<-lm(HYB_F2s$Width_AntWings~HYB_F2s$M_Outlever)
plot(HYB_F2s$Width_AntWings~HYB_F2s$M_Outlever)
summary(Fit1F2)
coef(Fit1F2)

Fit2F2<-lm(HYB_F2s$Width_DentArtic~HYB_F2s$M_Outlever)
plot(HYB_F2s$Width_DentArtic~HYB_F2s$M_Outlever)
summary(Fit2F2)
coef(Fit2F2)

Fit3F2<-lm(HYB_F2s$Width_DentArticSUB~HYB_F2s$M_Outlever)
plot(HYB_F2s$Width_DentArticSUB~HYB_F2s$M_Outlever)
summary(Fit3F2)
coef(Fit3F2)

##F5
Fit1F5<-lm(HYB_F5s$Width_AntWings~HYB_F5s$M_Outlever)
plot(HYB_F5s$Width_AntWings~HYB_F5s$M_Outlever)
summary(Fit1F5)
coef(Fit1F5)

Fit2F5<-lm(HYB_F5s$Width_DentArtic~HYB_F5s$M_Outlever)
plot(HYB_F5s$Width_DentArtic~HYB_F5s$M_Outlever)
summary(Fit2F5)
coef(Fit2F5)

Fit3F5<-lm(HYB_F5s$Width_DentArticSUB~HYB_F5s$M_Outlever)
plot(HYB_F5s$Width_DentArticSUB~HYB_F5s$M_Outlever)
summary(Fit3F5)
coef(Fit3F5)
