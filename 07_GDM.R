library(gdm)

#Load distance matrices

locs <- read.table(file.choose(), header = TRUE)
locs

fst <- read.table(file.choose(), header = TRUE)

dist <- read.table(file.choose(), header = TRUE)

rest <- read.table(file.choose(), header = TRUE)

temp <- read.table(file.choose(), header = TRUE)

pp <- read.table(file.choose(), header = TRUE)

d_preds <- list(dist,rest,temp,pp)

mat <- formatsitepair(bioData=fst, 
                             bioFormat=3, #diss matrix 
                             XColumn="long", 
                             YColumn="lat", 
                             predData = locs[,1:3],
                             distPreds=d_preds, 
                             siteColumn="Code")

head(gdmTab.dis)

#Rund the GDM

gdm.1 <- gdm(data=mat, geo=FALSE)
summary(gdm.1)

length(gdm.1$predictors)
plot(gdm.1, plot.layout=c(2,3))

varSet <- vector("list", 3)
names(varSet) <- c("physical", "t", "pp")

varSet$physical <- c("matrix_1", "matrix_2")
varSet$t <- c("matrix_3")
varSet$pp <- c("matrix_4")


#Estimate deviance

gdm.partition.deviance(gdmTab.dis,varSet, partSpace=FALSE)

modTest <- gdm.varImp(gdmTab.dis, geo=F, nPerm=100, parallel=T, cores=8, predSelect=F)
modTest
barplot(sort(modTest$`Predictor Importance`[,1], decreasing=T))
