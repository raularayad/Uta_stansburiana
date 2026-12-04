library(raster)
library(ggplot2)
library(ggfortify)

#Load Uta_climate data

datos <- read.csv(file.choose(), header = TRUE)
head(datos)

total <- datos[, 6:24]
names(total)

#Perform PCA

pca1 <- princomp(total, cor = TRUE, scores = TRUE, scale = TRUE, center = TRUE)
pca1$scores
summary(pca1)

autoplot(pca1, x = 1, y = 2, data = datos,
         loadings = TRUE, loadings.colour = 'black',
         loadings.label = TRUE, loadings.label.size = 3) +
  geom_point(aes(colour = group), size=2) +
  scale_colour_manual(values=c("deeppink2", "deepskyblue2")) +
  theme_minimal()
