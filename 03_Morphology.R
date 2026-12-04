#Load Uta_morphology.txt

datos <-read.table(file.choose(), header=T) 
names(datos)

total <- datos [, 7:13]
names(total)
head(total)

######Predict missing tail values

library(missMDA)
complete <- imputePCA(total, npc = 3)
total2 <- as.data.frame(complete$completeObs)


###PCA

pca1 <- princomp(total2, cor = TRUE, scores = TRUE, scale = TRUE, center = TRUE)
pca1$scores
summary(pca1)

scores <- as.data.frame(pca1$scores)

scores$Sex <- datos$Sex
scores$Region <- datos$Region

library(ggplot2)
library(ggfortify)

autoplot(pca1, x = 1, y = 2, data = datos, colour = 'Region', shape = 'Sex',
         loadings = TRUE, loadings.colour = 'black',
         loadings.label = TRUE, loadings.label.size = 3) +
  geom_point(aes(shape = Sex, colour = Region), size=2) +
  scale_shape_manual(values=c(4,16)) +
  scale_colour_manual(values=c("deeppink2", "deepskyblue2")) +
  stat_ellipse(level=0.95,show.legend=TRUE, aes(colour = Region)) +
  theme_minimal()

ggplot(datos, aes(x = Sex, y = SVL, fill = Region)) + geom_boxplot() + 
  theme_minimal()

ggplot(datos, aes(x = SVL, y = AGD, col = Region, shape = Sex)) + geom_point(size = 3, alpha = 0.75) + 
  scale_color_manual(values = c("deeppink2", "deepskyblue2")) + scale_shape_manual(values=c(4,16)) + 
  geom_smooth(method=lm, se = FALSE) +
  theme_minimal()

ggplot(datos, aes(x = SVL, y = HL, col = Region, shape = Sex)) + geom_point(size = 3, alpha = 0.75) + 
  scale_color_manual(values = c("deeppink2", "deepskyblue2")) + scale_shape_manual(values=c(4,16)) + 
  geom_smooth(method=lm, se = FALSE) +
  theme_minimal()

ggplot(datos, aes(x = SVL, y = HW, col = Region, shape = Sex)) + geom_point(size = 3, alpha = 0.75) + 
  scale_color_manual(values = c("deeppink2", "deepskyblue2")) + scale_shape_manual(values=c(4,16)) + 
  geom_smooth(method=lm, se = FALSE) +
  theme_minimal()

ggplot(datos, aes(x = SVL, y = AL, col = Region, shape = Sex)) + geom_point(size = 3, alpha = 0.75) + 
  scale_color_manual(values = c("deeppink2", "deepskyblue2")) + scale_shape_manual(values=c(4,16)) + 
  geom_smooth(method=lm, se = FALSE) +
  theme_minimal()

ggplot(datos, aes(x = SVL, y = FL, col = Region, shape = Sex)) + geom_point(size = 3, alpha = 0.75) + 
  scale_color_manual(values = c("deeppink2", "deepskyblue2")) + scale_shape_manual(values=c(4,16)) + 
  geom_smooth(method=lm, se = FALSE) +
  theme_minimal()

ggplot(total2, aes(x = SVL, y = TL, col = datos$Region, shape = datos$Sex)) + geom_point(size = 3, alpha = 0.75) + 
  scale_color_manual(values = c("deeppink2", "deepskyblue2")) + scale_shape_manual(values=c(4,16)) + 
  geom_smooth(method=lm, se = FALSE) +
  theme_minimal()

####MANOVA

manova1<-manova(as.matrix(total2[,2:7])~datos$Region*datos$Sex*total2$SVL)
summary(manova1)

summary.aov(manova1)

library(energy)

mvnorm.etest(total2[,2:7], R=100)

library(vegan)

dune.div <- adonis2(total2[,2:7]~ datos$Region*datos$Sex*total2$SVL, data = datos, permutations = 999, method="bray")
dune.div

modelo <- lm(datos$SVL ~ datos$Sex*datos$Region)
summary(aov(modelo))
shapiro.test(modelo$residuals)

