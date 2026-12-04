library(ggplot2)

#Load microhabitat data

datos <- read.table(file.choose(), header = TRUE)

names(datos)

#Visualize and compare substrate temperature

ggplot(datos, aes(x = Clade, y = T_subs, fill = Clade)) + geom_boxplot(alpha = 0.5) + 
  scale_fill_manual(values = c("#ee1289", "#00b2ee")) +
  theme_minimal()

hist(datos$T_subs)

model <- glm(datos$T_subs ~ datos$Clade * datos$Sex, family = Gamma)
summary(aov(model))

#Visualize and compare air temperature

ggplot(datos, aes(x = Clade, y = T_air, fill = Clade)) + geom_boxplot(alpha = 0.5) + 
  scale_fill_manual(values = c("#ee1289", "#00b2ee")) +
  theme_minimal()

model <- glm(datos$T_air ~ datos$Clade * datos$Sex, family = Gamma)
summary(aov(model))

#Visualize and compare relative humidity

ggplot(datos, aes(x = Clade, y = RH, fill = Clade)) + geom_boxplot(alpha = 0.5) + 
  scale_fill_manual(values = c("#ee1289", "#00b2ee")) +
  theme_minimal()



#Load activity times data

datos2 <- read.table(file.choose(), header = TRUE)
head(datos2)

datos2$time <- as.factor(datos2$time)

#Visualize and compare activity times

ggplot(datos2, aes(x = time, y = hours, fill = population)) + geom_bar(stat = "identity", position = position_dodge()) +
  theme_minimal()

ggplot(datos2, aes(x = time, y = hours, col = population)) + geom_smooth() +
  theme_minimal()
