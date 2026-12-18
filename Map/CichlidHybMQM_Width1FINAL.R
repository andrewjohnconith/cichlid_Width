rm(list = ls(all = TRUE)) 
#load qtl library
library(qtl)

setwd("/Users/aconith/Library/CloudStorage/OneDrive-DePaulUniversity/DePaul/Research/Research/Width/Writing/GitHub/Map/")
MyMap<-read.csv("F5Map_noNAIndsLGd.csv")
MyData<-read.csv("F5OutputData_20250723.csv")

Combine<-merge(MyData,MyMap,by="HybridID",all=F)

write.csv(Combine,"F5Map_wData_noNAIndsLGd_Width2.csv")
#Width 2 is regressed by length, width 1 is by centroid size

#load data
setwd("/Users/aconith/Library/CloudStorage/OneDrive-DePaulUniversity/DePaul/Research/Research/Width/Writing/GitHub/Map/")

F5All <- read.cross(format="csv",file="F5Map_wData_noNAIndsLGd_Width2.csv",
                    na.strings="NA",genotypes=c("AA","AB","BB"),
                    alleles=c("A","B"),convertXdata=TRUE)


gt <- geno.table(F5All)
todrop3 <- rownames(gt[gt$P.value < 1e-323,])
F5Omit <- drop.markers(F5All, todrop3)


augdata1<-fill.geno(F5Omit)
#write.cross(cross = augdata1, format = "csv", filestem = "AugCrossF5_WIDTH-2027")

##Read in augmented data
augdata1 <- read.cross(format="csv",file="AugCrossF5_WIDTH-2027.csv",
                    na.strings="NA",genotypes=c("AA","AB","BB"),
                    alleles=c("A","B"),convertXdata=TRUE)

####Full Width####
scan1<-mqmscan(augdata1,pheno.col=2,plot=T,model="dominance")  #Step 1: scan without cofactors
summary(scan1)

cofactorsindex<-NULL
cofactorsindex<-c(696, 442, 651, 180, 258, 450, 514, 720, 362, 810, 565, 697, 383, 646, 753, 503, 456, 111, 611, 303, 310, 369, 315, 707, 233, 433, 329, 322, 417, 548, 68, 90, 428, 596, 348, 725, 215, 655, 307, 775, 636, 569, 4, 32, 53, 80, 122, 165, 426, 600)

homemadecofactors<-mqmsetcofactors(augdata1,cofactors=c(cofactorsindex)) #Step 3: designate cofactors for multivariate scan.

#using a dominance model tests for both additive effects and dominance, i.e., AA+AB vs BB and BB+AB vs AA, default is additive only
homescan1<-mqmscan(cross=augdata1,cofactors=homemadecofactors,pheno.col=2,cofactor.significance=0.02,verbose=T,plot=F,model="dominance")
plot(homescan1)
summary(homescan1)

find.markerindex(augdata1,find.marker(augdata1,chr=2,pos=10))
bayesint(homescan1,2,qtl.index=45,prob=0.95,lodcolumn=1, expandtomarkers=T)
find.marker(augdata1,chr=2,pos=10)
EP<-effectplot(F5All, pheno.col=2, mname1="scaffold_29_1933214",var.flag=c("group"))
EP

find.markerindex(augdata1,find.marker(augdata1,chr=3,pos=40))
bayesint(homescan1,3,qtl.index=80,prob=0.95,lodcolumn=1, expandtomarkers=T)
find.marker(augdata1,chr=3,pos=40)
EP<-effectplot(F5All, pheno.col=2, mname1="scaffold_83_1876892",var.flag=c("group"))
EP

find.markerindex(augdata1,find.marker(augdata1,chr=4,pos=35))
bayesint(homescan1,4,qtl.index=122,prob=0.95,lodcolumn=1, expandtomarkers=T)
find.marker(augdata1,chr=4,pos=35)
EP<-effectplot(F5All, pheno.col=2, mname1="scaffold_55_1047278",var.flag=c("group"))
EP

find.markerindex(augdata1,find.marker(augdata1,chr=7,pos=20))
bayesint(homescan1,7,qtl.index=237,prob=0.95,lodcolumn=1, expandtomarkers=T)
find.marker(augdata1,chr=7,pos=20)
EP<-effectplot(F5All, pheno.col=2, mname1="scaffold_21_2195347",var.flag=c("group"))
EP

find.markerindex(augdata1,find.marker(augdata1,chr=12,pos=35))
bayesint(homescan1,12,qtl.index=426,prob=0.95,lodcolumn=1, expandtomarkers=T)
find.marker(augdata1,chr=12,pos=35)
EP<-effectplot(F5All, pheno.col=2, mname1="scaffold_9_9277793",var.flag=c("group"))
EP

find.markerindex(augdata1,find.marker(augdata1,chr=17,pos=20))
bayesint(homescan1,17,qtl.index=599,prob=0.95,lodcolumn=1, expandtomarkers=T)
find.marker(augdata1,chr=17,pos=20)
EP<-effectplot(F5All, pheno.col=2, mname1="scaffold_102_1562998",var.flag=c("group"))
EP

find.marker(augdata1,chr=12,pos=35)
effectplot(F5All, pheno.col=2, mname1="scaffold_9_9277793",var.flag=c("group"))

library(snow)
resultsFW <- mqmpermutation(augdata1, pheno.col=2, scanfunction=mqmscan, cofactors=homemadecofactors,
                            n.perm=1000, multicore=T, n.cluster=2, plot=F)
sig.results <- mqmprocesspermutation(resultsFW)
summary(sig.results)
mqmplot.permutations(results)

#LOD thresholds (1000 permutations)
#LOD WLantwings_Resid
#5%                   2.95
#10%                  2.62

####True Width####
scan1<-mqmscan(augdata1,pheno.col=3,plot=T,model="dominance")  #Step 1: scan without cofactors
summary(scan1)

cofactorsindex<-NULL
cofactorsindex<-c(707, 337, 665, 292, 302, 139, 679, 370, 235, 97, 753, 61, 18, 564, 307, 247, 299, 182, 687, 353, 332, 547, 172, 668, 474, 515, 315, 312, 65, 721, 783, 519, 706, 727, 260, 102, 243, 11, 432, 35, 795, 294, 37, 88, 153, 208, 296, 388, 405, 636)

homemadecofactors<-mqmsetcofactors(augdata1,cofactors=c(cofactorsindex)) #Step 3: designate cofactors for multivariate scan.

#using a dominance model tests for both additive effects and dominance, i.e., AA+AB vs BB and BB+AB vs AA, default is additive only
homescan1<-mqmscan(cross=augdata1,cofactors=homemadecofactors,pheno.col=3,cofactor.significance=0.02,verbose=T,plot=F,model="dominance")
plot(homescan1)
summary(homescan1)

find.markerindex(augdata1,find.marker(augdata1,chr=5,pos=40))
bayesint(homescan1,5,qtl.index=165,prob=0.95,lodcolumn=1, expandtomarkers=T)
find.marker(augdata1,chr=5,pos=40)
EP<-effectplot(F5All, pheno.col=3, mname1="scaffold_18_1911839",var.flag=c("group"))
EP

find.markerindex(augdata1,find.marker(augdata1,chr=7,pos=20))
bayesint(homescan1,7,qtl.index=237,prob=0.95,lodcolumn=1, expandtomarkers=T)
find.marker(augdata1,chr=7,pos=20)
EP<-effectplot(F5All, pheno.col=3, mname1="scaffold_21_2195347",var.flag=c("group"))
EP

find.markerindex(augdata1,find.marker(augdata1,chr=11,pos=65))
bayesint(homescan1,11,qtl.index=387,prob=0.95,lodcolumn=1, expandtomarkers=T)
find.marker(augdata1,chr=11,pos=65)
EP<-effectplot(F5All, pheno.col=3, mname1="scaffold_123_1856536",var.flag=c("group"))
EP

find.markerindex(augdata1,find.marker(augdata1,chr=12,pos=35))
bayesint(homescan1,12,qtl.index=426,prob=0.95,lodcolumn=1, expandtomarkers=T)
find.marker(augdata1,chr=12,pos=35)
EP<-effectplot(F5All, pheno.col=3, mname1="scaffold_9_9277793",var.flag=c("group"))
EP

find.markerindex(augdata1,find.marker(augdata1,chr=17,pos=0))
bayesint(homescan1,17,qtl.index=583,prob=0.95,lodcolumn=1, expandtomarkers=T)
find.marker(augdata1,chr=17,pos=0)
EP<-effectplot(F5All, pheno.col=3, mname1="scaffold_179_14604",var.flag=c("group"))
EP

find.marker(augdata1,chr=12,pos=35)
effectplot(F5All, pheno.col=3, mname1="scaffold_9_9277793",var.flag=c("group"))

library(snow)
resultsTW <- mqmpermutation(augdata1, pheno.col=3, scanfunction=mqmscan, cofactors=homemadecofactors,
                                n.perm=1000, multicore=T, n.cluster=2, plot=F)
sig.results <- mqmprocesspermutation(resultsTW)
summary(sig.results)
mqmplot.permutations(results)

#LOD thresholds (1000 permutations)
#LOD WLdentartic_Resid
#5%                   2.99
#10%                  2.68


####Wing Width####
scan1<-mqmscan(augdata1,pheno.col=4,plot=T,model="dominance")  #Step 1: scan without cofactors
summary(scan1)

cofactorsindex<-NULL
cofactorsindex<-c(90, 80, 76, 682, 382, 443, 268, 305, 77, 659)

homemadecofactors<-mqmsetcofactors(augdata1,cofactors=c(cofactorsindex)) #Step 3: designate cofactors for multivariate scan.

#using a dominance model tests for both additive effects and dominance, i.e., AA+AB vs BB and BB+AB vs AA, default is additive only
homescan1<-mqmscan(cross=augdata1,cofactors=homemadecofactors,pheno.col=4,cofactor.significance=0.02,verbose=T,plot=F,model="dominance")
plot(homescan1)
summary(homescan1)

find.markerindex(augdata1,find.marker(augdata1,chr=3,pos=25))
bayesint(homescan1,3,qtl.index=77,prob=0.95,lodcolumn=1, expandtomarkers=T)
find.marker(augdata1,chr=3,pos=25)
EP<-effectplot(F5All, pheno.col=4, mname1="scaffold_37_1533667",var.flag=c("group"))
EP

find.markerindex(augdata1,find.marker(augdata1,chr=8,pos=60))
bayesint(homescan1,8,qtl.index=305,prob=0.95,lodcolumn=1, expandtomarkers=T)
find.marker(augdata1,chr=8,pos=60)
EP<-effectplot(F5All, pheno.col=4, mname1="scaffold_171_303063",var.flag=c("group"))
EP

find.markerindex(augdata1,find.marker(augdata1,chr=11,pos=55))
bayesint(homescan1,11,qtl.index=382,prob=0.95,lodcolumn=1, expandtomarkers=T)
find.marker(augdata1,chr=11,pos=55)
EP<-effectplot(F5All, pheno.col=4, mname1="scaffold_189_295714",var.flag=c("group"))
EP

find.markerindex(augdata1,find.marker(augdata1,chr="13a",pos=40))
bayesint(homescan1,"13a",qtl.index=443,prob=0.95,lodcolumn=1, expandtomarkers=T)
find.marker(augdata1,chr="13a",pos=40)
EP<-effectplot(F5All, pheno.col=4, mname1="scaffold_38_2111260",var.flag=c("group"))
EP

find.markerindex(augdata1,find.marker(augdata1,chr=18,pos=55))
bayesint(homescan1,18,qtl.index=659,prob=0.95,lodcolumn=1, expandtomarkers=T)
find.marker(augdata1,chr=18,pos=55)
EP<-effectplot(F5All, pheno.col=4, mname1="scaffold_326_108181",var.flag=c("group"))
EP

find.markerindex(augdata1,find.marker(augdata1,chr=19,pos=30))
bayesint(homescan1,19,qtl.index=682,prob=0.95,lodcolumn=1, expandtomarkers=T)
find.marker(augdata1,chr=19,pos=30)
EP<-effectplot(F5All, pheno.col=4, mname1="scaffold_3_2777527",var.flag=c("group"))
EP

find.marker(augdata1,chr=3,pos=25)
effectplot(F5All, pheno.col=4, mname1="scaffold_37_1533667",var.flag=c("group"))
find.marker(augdata1,chr=19,pos=30)
effectplot(F5All, pheno.col=4, mname1="scaffold_3_2777527",var.flag=c("group"))


library(snow)
resultsWW <- mqmpermutation(augdata1, pheno.col=4, scanfunction=mqmscan, cofactors=homemadecofactors,
                               n.perm=1000, multicore=T, n.cluster=2, plot=F)
sig.results <- mqmprocesspermutation(resultsWW)
summary(sig.results)
mqmplot.permutations(results)

#LOD thresholds (1000 permutations)
#LOD Width_DentArticSUB_Resid
#5%                          2.90
#10%                         2.59
