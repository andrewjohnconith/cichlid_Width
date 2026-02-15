library(geomorph); library(abind); library(plyr); library(geiger)

#Set WD
setwd("/Users/aconith/Library/CloudStorage/OneDrive-DePaulUniversity/DePaul/Research/Research/Width/Writing/GitHub/Macro/Malawi/")

####PCM####
Tree<-read.tree("CichlidTreeNature2020.tre")
TaxaIDData<-read.csv("MeanMalawiOutputData_20250801M.csv", row.names = 1)

Pruning<-treedata(Tree, TaxaIDData)
Ftree<-Pruning$phy
FTree<-ladderize(Ftree)
FData<-Pruning$data

FData <- FData[match(FTree$tip.label, rownames(FData)),]
FData<-as.data.frame(FData)

plot(FTree, label.offset = 0.5, cex = 0.25)

library(caper)
Tree<-read.tree("CichlidTreeNature2020.tre")
TaxaIDData<-read.csv("MeanMalawiOutputData_20250801M.csv")
ComData<-comparative.data(Tree, TaxaIDData, 'TaxaID')

COLVEC<-c("#e41a1c", "#377eb8")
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
