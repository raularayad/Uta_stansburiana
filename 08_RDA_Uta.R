library(vegan)
library(ggplot2)
library(SNPRelate)
library(missMDA)


#Cargar datos genéticos formato genepop

#snpgdsVCF2GDS("Usta_LDfilt.vcf", "data.gds")
genofile <- snpgdsOpen("data.gds")
samp.id <- read.gdsn(index.gdsn(genofile, "sample.id"))
samp.id


geno <- snpgdsGetGeno(genofile)


dim(geno)

geno[is.na(geno)] <- rowMeans(geno, na.rm = TRUE)[row(geno)[is.na(geno)]]

complete <- imputePCA(geno, npc = 3)
snp_rda <- as.data.frame(complete)
dim(snp_rda)

###Ambiente

#Cargar matriz de atributos

env <- read.csv("../Uta_bioclim.csv",header= TRUE)
names(env)
env2 <- env[,4:22]
names(env)
env$id

row.names(env2) <- env$id
row.names(geno) <- env$id

#Correr RDA

rda_fus <- rda(snp_rda ~ bio15 + bio18 + bio19, data = env2, scale = TRUE) #No corre por falta de memoria
rda_sum <- summary(rda_fus) #corregir que elige s?lo 3 variables
rda_sum
RsquareAdj(rda_fus)
screeplot(rda_fus)

## Plot of SNPs and variables in the RDA space
coord_snps <- rda_fus$CCA$v[, 1:2]
coord_env <- rda_fus$CCA$biplot[, 1:2]
coord_id <- rda_fus$CCA$u


tail(coord_id)

ggplot() +
  geom_point(aes(x=coord_snps[,1], y=coord_snps[,2]), col = "gray86") +
  geom_point(aes(x=coord_id[,1], y=coord_id[,2]), col = "red") +
  geom_segment(aes(xend=coord_env[,1]/10, yend=coord_env[,2]/10, x=0, y=0), colour="black", size=0.5, linetype=1, arrow=arrow(length = unit(0.02, "npc"))) +
  geom_text(aes(x=1.2*coord_env[,1]/10, y=1.2*coord_env[,2]/10, label = row.names(coord_env)), size=3) +
  xlab("RDA 1") + ylab("RDA 2") +
  theme_bw() +
  theme(legend.position="none")

#Write RDA Values

write.table(coord_snps, "rda_fijos_env.txt")


rda1_scores <- scores(rda_fus, choices = 1, display = "species")[, 1]
head(rda1_scores)

# 2. Compute mean, SD, and Z-scores
mean_rda1 <- mean(rda1_scores)
sd_rda1 <- sd(rda1_scores)

z_scores <- (rda1_scores - mean_rda1) / sd_rda1

outliers_3sd <- rda1_scores[abs(z_scores) > 3]

outlier_df <- data.frame(
  Gene_ID = names(outliers_3sd),
  Loading = as.numeric(outliers_3sd),
  Z_Score = z_scores[names(outliers_3sd)]
)

outlier_df <- outlier_df[order(-abs(outlier_df$Loading)), ]
print(head(outlier_df))

write.table(outlier_df, "outlier_rda1_3sd.txt")

