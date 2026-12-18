####F2 Cichlid Data####
#Load in packages
library(geomorph); library(plyr); library(abind); library(ggplot2)
setwd("/Users/aconith/Library/CloudStorage/OneDrive-DePaulUniversity/DePaul/Research/Research/Width/Writing/GitHub/TimeSeries/_SexF2")

####Data Engineering####
Sex<-read.csv("F2Data_Width_Sex.csv")

str(Sex)
Sex$Sex<-as.factor(Sex$Sex)

MyVec<-c("black", "red")

####Full Width####
plot(Sex$M_Outlever, Sex$Width_AntWings, pch=19,
     col=MyVec[unclass(Sex$Sex)])
FullWidthResid<-lm(Sex$Width_AntWings~Sex$M_Outlever)
abline(FullWidthResid, lwd=2)


####True Width####
plot(Sex$M_Outlever, Sex$Width_DentArtic, pch=19,
     col=MyVec[unclass(Sex$Sex)])
TrueWidthResid<-lm(Sex$Width_DentArtic~Sex$M_Outlever)
abline(TrueWidthResid, lwd=2)

####Wing Width####
plot(Sex$M_Outlever, Sex$Width_DentArticSUB, pch=19,
     col=MyVec[unclass(Sex$Sex)])
WingWidthResid<-lm(Sex$Width_DentArticSUB~Sex$M_Outlever)
abline(WingWidthResid, lwd=2)


####Boxplots####
Sex$FullWidthResids <- FullWidthResid$residuals
Sex$TrueWidthResids <- TrueWidthResid$residuals
Sex$WingWidthResids <- WingWidthResid$residuals

boxplot(Sex$FullWidthResids~Sex$Sex)
boxplot(Sex$TrueWidthResids~Sex$Sex)
boxplot(Sex$WingWidthResids~Sex$Sex)

t.test(Sex$FullWidthResids~Sex$Sex, var.equal = T)
t.test(Sex$TrueWidthResids~Sex$Sex, var.equal = T)
t.test(Sex$WingWidthResids~Sex$Sex, var.equal = T)
