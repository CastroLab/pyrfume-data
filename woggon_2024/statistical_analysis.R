# 1. Retest reliability

data_retest <- read.csv("data_retestreliability.csv", sep=";")

#for intensity
cor.test(data_retest$Int_1, data_retest$Int_2, use = "pairwise.complete.obs")

#for valence
cor.test(data_retest$Val_1, data_retest$Val_2, use = "pairwise.complete.obs")

#for stress
cor.test(data_retest$Str_1, data_retest$Str_2, use = "pairwise.complete.obs")

# 2. intraclasscorrelation

data <- read.csv2("complete_data.csv")
library(DescTools)

#for intensity
data_icc_int <- subset(data, select = c(Int_1, Int_2, Int_3, Int_4, Int_5, Int_6, Int_7, Int_8, Int_9, Int_10, Int_11,
                                     Int_12, Int_13, Int_14, Int_15, Int_16, Int_17, Int_18, Int_19, Int_20))

ICC(data_icc_int)               

#for valence
data_icc_val <- subset(data, select = c(Val_1, Val_2, Val_3, Val_4, Val_5, Val_6, Val_7, Val_8, Val_9, Val_10, Val_11,
                                     Val_12, Val_13, Val_14, Val_15, Val_16, Val_17, Val_18, Val_19, Val_20))

ICC(data_icc_val)                  

#for stress
data_icc_str <- subset(data, select = c(Str_1, Str_2, Str_3, Str_4, Str_5, Str_6, Str_7, Str_8, Str_9, Str_10, Str_11,
                                     Str_12, Str_13, Str_14, Str_15, Str_16, Str_17, Str_18, Str_19, Str_20))

ICC(data_icc_str)


# 3. Retest reliability by gender
gruppe_m <- data_retest[data_retest$Geschlecht == "0",] # Men
gruppe_w <- data_retest[data_retest$Geschlecht == "1",] # Women

#for intensity
cor.test(gruppe_m$Int_1, gruppe_m$Int_2, use = "pairwise.complete.obs")

cor.test(gruppe_w$Int_1, gruppe_w$Int_2, use = "pairwise.complete.obs")

png("Geschlechtsunterschiede_Retestrel_Int.png")
plot(gruppe_w$Int_1~gruppe_w$Int_2, col="lightgreen", xlim=c(0, 120), xlab="rating run 2", ylab="rating run 1", pch=20, cex=1.3, cex.lab=1.5, font.lab=7)
abline(lm(gruppe_w$Int_1~gruppe_w$Int_2), col="lightgreen", lwd=2.5)
points(gruppe_m$Int_1~gruppe_m$Int_2, col="springgreen4", pch=20, cex=1.3)
abline(lm(gruppe_m$Int_1~gruppe_m$Int_2), col="springgreen4", lwd=2.5)
legend("bottomright", legend=c("women", "men"), col=c("lightgreen", "springgreen4"), pch=20, cex=1.4, text.font=6)
dev.off()

#for valence
cor.test(gruppe_m$Val_1, gruppe_m$Val_2, use = "pairwise.complete.obs")

cor.test(gruppe_w$Val_1, gruppe_w$Val_2, use = "pairwise.complete.obs")

png("Geschlechtsunterschiede_Retestrel_Val.png")
plot(gruppe_w$Val_1~gruppe_w$Val_2, col="lightgreen", xlim=c(0, 120), xlab="rating run 2", ylab="rating run 1", pch=20, cex=1.3, cex.lab=1.5, font.lab=7)
abline(lm(gruppe_w$Val_1~gruppe_w$Val_2), col="lightgreen", lwd=2.5)
points(gruppe_m$Val_1~gruppe_m$Val_2, col="springgreen4", pch=20, cex=1.3)
abline(lm(gruppe_m$Val_1~gruppe_m$Val_2), col="springgreen4", lwd=2.5)
legend("bottomright", legend=c("women", "men"), col=c("lightgreen", "springgreen4"), pch=20, cex=1.4, text.font=6)
dev.off()

#for stress
cor.test(gruppe_m$Str_1, gruppe_m$Str_2, use = "pairwise.complete.obs")

cor.test(gruppe_w$Str_1, gruppe_w$Str_2, use = "pairwise.complete.obs")

png("Geschlechtsunterschiede_Retestrel_Str.png")
plot(gruppe_w$Str_1~gruppe_w$Str_2, col="lightgreen", xlim=c(0, 120), xlab="rating run 2", ylab="rating run 1", pch=20, cex=1.3, cex.lab=1.5, font.lab=7)
abline(lm(gruppe_w$Str_1~gruppe_w$Str_2), col="lightgreen", lwd=2.5)
points(gruppe_m$Str_1~gruppe_m$Str_2, col="springgreen4", pch=20, cex=1.3)
abline(lm(gruppe_m$Str_1~gruppe_m$Str_2), col="springgreen4", lwd=2.5)
legend("bottomright", legend=c("women", "men"), col=c("lightgreen", "springgreen4"), pch=20, cex=1.4, text.font=6)
dev.off()


# 4. intraclass correlation by gender

ICC_Sex <- read.csv("data_ICC_Sex.csv", sep=";")
library(DescTools)

#for intensity
data_icc_int_w <- subset(ICC_Sex, select = c(Int_w_1, Int_w_2, Int_w_3, Int_w_4, Int_w_5, Int_w_6, Int_w_7, Int_w_8, Int_w_9, Int_w_10, Int_w_11,
                                     Int_w_12, Int_w_13, Int_w_14))
ICC(data_icc_int_w)  #female

data_icc_int_m <- subset(ICC_Sex, select = c(Int_m_1, Int_m_2, Int_m_3, Int_m_4, Int_m_5, Int_m_6, Int_m_7, Int_m_8, Int_m_9, Int_m_10))
ICC(data_icc_int_m)  #male

#for valence
data_icc_val_w <- subset(ICC_Sex, select = c(Val_w_1, Val_w_2, Val_w_3, Val_w_4, Val_w_5, Val_w_6, Val_w_7, Val_w_8, Val_w_9, Val_w_10, Val_w_11,
                                         Val_w_12, Val_w_13, Val_w_14))
ICC(data_icc_val_w)  #female               

data_icc_val_m <- subset(ICC_Sex, select = c(Val_m_1, Val_m_2, Val_m_3, Val_m_4, Val_m_5, Val_m_6, Val_m_7, Val_m_8, Val_m_9, Val_m_10))
ICC(data_icc_val_m)  #male

#for stress
data_icc_str_w <- subset(ICC_Sex, select = c(Str_w_1, Str_w_2, Str_w_3, Str_w_4, Str_w_5, Str_w_6, Str_w_7, Str_w_8, Str_w_9, Str_w_10, Str_w_11,
                                         Str_w_12, Str_w_13, Str_w_14))
ICC(data_icc_str_w)  #female

data_icc_str_m <- subset(ICC_Sex, select = c(Str_m_1, Str_m_2, Str_m_3, Str_m_4, Str_m_5, Str_m_6, Str_m_7, Str_m_8, Str_m_9, Str_m_10))
ICC(data_icc_str_m)  #male


# 5. correlations between rating scales

#scale means
for(i in 1:dim(data)[1])
{data$int_mean[i]=mean(c(data$Int_1[i], data$Int_2[i], data$Int_3[i], data$Int_4[i], data$Int_5[i], data$Int_6[i], data$Int_7[i], data$Int_8[i], data$Int_9[i], data$Int_10[i],
                          data$Int_11[i], data$Int_12[i], data$Int_13[i], data$Int_14[i], data$Int_15[i], data$Int_16[i], data$Int_17[i], data$Int_18[i], data$Int_19[i], data$Int_20[i]), na.rm=TRUE)} #intensity

for(i in 1:dim(data)[1])
{data$val_mean[i]=mean(c(data$Val_1[i], data$Val_2[i], data$Val_3[i], data$Val_4[i], data$Val_5[i], data$Val_6[i], data$Val_7[i], data$Val_8[i], data$Val_9[i], data$Val_10[i],
                          data$Val_11[i], data$Val_12[i], data$Val_13[i], data$Val_14[i], data$Val_15[i], data$Val_16[i], data$Val_17[i], data$Val_18[i], data$Val_19[i], data$Val_20[i]), na.rm=TRUE)} #valence

for(i in 1:dim(data)[1])
{data$str_mean[i]=mean(c(data$Str_1[i], data$Str_2[i], data$Str_3[i], data$Str_4[i], data$Str_5[i], data$Str_6[i], data$Str_7[i], data$Str_8[i], data$Str_9[i], data$Str_10[i],
                          data$Str_11[i], data$Str_12[i], data$Str_13[i], data$Str_14[i], data$Str_15[i], data$Str_16[i], data$Str_17[i], data$Str_18[i], data$Str_19[i], data$Str_20[i]), na.rm=TRUE)} #stress

#correlations
cor.test(data$int_mean, data$val_mean, use="pairwise.complete.obs")  # intensity and valence
cor.test(data$int_mean, data$str_mean, use="pairwise.complete.obs")  # intensity and stress
cor.test(data$val_mean, data$str_mean, use="pairwise.complete.obs")  # valence and stress

# 6. correlations between rating scales by gender of odor donors
gruppe_m <- data[data$Geschlecht == "m",] # men
gruppe_w <- data[data$Geschlecht == "w",] # women

# intensity - valence
cor.test(gruppe_m$int_mean, gruppe_m$val_mean, use="pairwise.complete.obs")  
cor.test(gruppe_w$int_mean, gruppe_w$val_mean, use="pairwise.complete.obs")  

png("Geschlechtsunterschiede_Korr_Int_Val_total_raters.png")
plot(gruppe_w$int_mean~gruppe_w$val_mean, col="lightgreen", xlim=c(0, 100), xlab="Valence", ylab="Intensity", pch=20, cex=1.3, cex.lab=1.5, font.lab=7)
abline(lm(gruppe_w$int_mean~gruppe_w$val_mean), col="lightgreen", lwd=2.5)
points(gruppe_m$int_mean~gruppe_m$val_mean, col="springgreen4", pch=20, cex=1.3)
abline(lm(gruppe_m$int_mean~gruppe_m$val_mean), col="springgreen4", lwd=2.5)
abline(lm(data4$int_mean~data4$val_mean), col="black", lwd=2.5)
legend("bottomleft", legend=c("women", "men", "total"), col=c("lightgreen", "springgreen4", "black"), pch=20, cex=1.4, text.font=6)
dev.off()

# intensity - stress
cor.test(gruppe_m$int_mean, gruppe_m$str_mean, use="pairwise.complete.obs") 
cor.test(gruppe_w$int_mean, gruppe_w$str_mean, use="pairwise.complete.obs")  

png("Geschlechtsunterschiede_Korr_Int_Str_total_raters.png")
plot(gruppe_w$int_mean~gruppe_w$str_mean, col="lightgreen", xlim=c(0, 100), xlab="Stress", ylab="Intensity", pch=20, cex=1.3, cex.lab=1.5, font.lab=7)
abline(lm(gruppe_w$int_mean~gruppe_w$str_mean), col="lightgreen", lwd=2.5)
points(gruppe_m$int_mean~gruppe_m$str_mean, col="springgreen4", pch=20, cex=1.3)
abline(lm(gruppe_m$int_mean~gruppe_m$str_mean), col="springgreen4", lwd=2.5)
abline(lm(data4$int_mean~data4$str_mean), col="black", lwd=2.5)
legend("bottomright", legend=c("women", "men", "total"), col=c("lightgreen", "springgreen4", "black"), pch=20, cex=1.4, text.font=6)
dev.off()

#valence - stress
cor.test(gruppe_m$val_mean, gruppe_m$str_mean, use="pairwise.complete.obs")  
cor.test(gruppe_w$val_mean, gruppe_w$str_mean, use="pairwise.complete.obs")  

png("Geschlechtsunterschiede_Korr_Str_Val_total_raters.png")
plot(gruppe_w$val_mean~gruppe_w$str_mean, col="lightgreen", xlim=c(0, 100), xlab="Stress", ylab="Valence", pch=20, cex=1.3, cex.lab=1.5, font.lab=7)
abline(lm(gruppe_w$val_mean~gruppe_w$str_mean), col="lightgreen", lwd=2.5)
points(gruppe_m$val_mean~gruppe_m$str_mean, col="springgreen4", pch=20, cex=1.3)
abline(lm(gruppe_m$val_mean~gruppe_m$str_mean), col="springgreen4", lwd=2.5)
abline(lm(data4$val_mean~data4$str_mean), col="black", lwd=2.5)
legend("bottomleft", legend=c("women", "men", "total"), col=c("lightgreen", "springgreen4", "black"), pch=20, cex=1.4, text.font=6)
dev.off()


#6. correlations between rating scales by gender of odor raters
#scale means by gender
for(i in 1:dim(ICC_Sex)[1])
{ICC_Sex$int_mean_w[i]=mean(c(ICC_Sex$Int_w_1[i], ICC_Sex$Int_w_2[i], ICC_Sex$Int_w_3[i], ICC_Sex$Int_w_4[i], ICC_Sex$Int_w_5[i], ICC_Sex$Int_w_6[i], ICC_Sex$Int_w_7[i], ICC_Sex$Int_w_8[i], ICC_Sex$Int_w_9[i], ICC_Sex$Int_w_10[i],
                            ICC_Sex$Int_w_11[i], ICC_Sex$Int_w_12[i], ICC_Sex$Int_w_13[i], ICC_Sex$Int_w_14[i]), na.rm=TRUE)} #intensity, female raters

for(i in 1:dim(ICC_Sex)[1])
{ICC_Sex$int_mean_m[i]=mean(c(ICC_Sex$Int_m_1[i], ICC_Sex$Int_m_2[i], ICC_Sex$Int_m_3[i], ICC_Sex$Int_m_4[i], ICC_Sex$Int_m_5[i], ICC_Sex$Int_m_6[i], ICC_Sex$Int_m_7[i], ICC_Sex$Int_m_8[i], ICC_Sex$Int_m_9[i], ICC_Sex$Int_m_10[i]), na.rm=TRUE)} #intensity, male raters

for(i in 1:dim(ICC_Sex)[1])
{ICC_Sex$val_mean_w[i]=mean(c(ICC_Sex$Val_w_1[i], ICC_Sex$Val_w_2[i], ICC_Sex$Val_w_3[i], ICC_Sex$Val_w_4[i], ICC_Sex$Val_w_5[i], ICC_Sex$Val_w_6[i], ICC_Sex$Val_w_7[i], ICC_Sex$Val_w_8[i], ICC_Sex$Val_w_9[i], ICC_Sex$Val_w_10[i],
                              ICC_Sex$Val_w_11[i], ICC_Sex$Val_w_12[i], ICC_Sex$Val_w_13[i], ICC_Sex$Val_w_14[i]), na.rm=TRUE)} #valence, female raters

for(i in 1:dim(ICC_Sex)[1])
{ICC_Sex$val_mean_m[i]=mean(c(ICC_Sex$Val_m_1[i], ICC_Sex$Val_m_2[i], ICC_Sex$Val_m_3[i], ICC_Sex$Val_m_4[i], ICC_Sex$Val_m_5[i], ICC_Sex$Val_m_6[i], ICC_Sex$Val_m_7[i], ICC_Sex$Val_m_8[i], ICC_Sex$Val_m_9[i], ICC_Sex$Val_m_10[i]), na.rm=TRUE)} #valence, male raters

for(i in 1:dim(ICC_Sex)[1])
{ICC_Sex$str_mean_w[i]=mean(c(ICC_Sex$Str_w_1[i], ICC_Sex$Str_w_2[i], ICC_Sex$Str_w_3[i], ICC_Sex$Str_w_4[i], ICC_Sex$Str_w_5[i], ICC_Sex$Str_w_6[i], ICC_Sex$Str_w_7[i], ICC_Sex$Str_w_8[i], ICC_Sex$Str_w_9[i], ICC_Sex$Str_w_10[i],
                              ICC_Sex$Str_w_11[i], ICC_Sex$Str_w_12[i], ICC_Sex$Str_w_13[i], ICC_Sex$Str_w_14[i]), na.rm=TRUE)} #stress, female raters

for(i in 1:dim(ICC_Sex)[1])
{ICC_Sex$str_mean_m[i]=mean(c(ICC_Sex$Str_m_1[i], ICC_Sex$Str_m_2[i], ICC_Sex$Str_m_3[i], ICC_Sex$Str_m_4[i], ICC_Sex$Str_m_5[i], ICC_Sex$Str_m_6[i], ICC_Sex$Str_m_7[i], ICC_Sex$Str_m_8[i], ICC_Sex$Str_m_9[i], ICC_Sex$Str_m_10[i]), na.rm=TRUE)} #stress, male raters

#intensity - valence
cor.test(ICC_Sex$int_mean_m, ICC_Sex$val_mean_m, use="pairwise.complete.obs") 

png("Geschlechtsunterschiede_Korr_Int_Val_male_raters.png")
plot(gruppe_w$int_mean_m~gruppe_w$val_mean_m, col="lightgreen", xlim=c(0, 100), xlab="Valence", ylab="Intensity", pch=20, cex=1.3, cex.lab=1.5, font.lab=7)
abline(lm(gruppe_w$int_mean_m~gruppe_w$val_mean_m), col="lightgreen", lwd=2.5)
points(gruppe_m$int_mean_m~gruppe_m$val_mean_m, col="springgreen4", pch=20, cex=1.3)
abline(lm(gruppe_m$int_mean_m~gruppe_m$val_mean_m), col="springgreen4", lwd=2.5)
abline(lm(ICC_Sex$int_mean_m~ICC_Sex$val_mean_m), col="black", lwd=2.5)
legend("bottomleft", legend=c("women", "men", "total"), col=c("lightgreen", "springgreen4", "black"), pch=20, cex=1.4, text.font=6)
dev.off()

cor.test(ICC_Sex$int_mean_w, ICC_Sex$val_mean_w, use="pairwise.complete.obs")  

png("Geschlechtsunterschiede_Korr_Int_Val_female_raters.png")
plot(gruppe_w$int_mean_w~gruppe_w$val_mean_w, col="lightgreen", xlim=c(0, 100), xlab="Valence", ylab="Intensity", pch=20, cex=1.3, cex.lab=1.5, font.lab=7)
abline(lm(gruppe_w$int_mean_w~gruppe_w$val_mean_w), col="lightgreen", lwd=2.5)
points(gruppe_m$int_mean_w~gruppe_m$val_mean_w, col="springgreen4", pch=20, cex=1.3)
abline(lm(gruppe_m$int_mean_w~gruppe_m$val_mean_w), col="springgreen4", lwd=2.5)
abline(lm(ICC_Sex$int_mean_w~ICC_Sex$val_mean_w), col="black", lwd=2.5)
legend("bottomleft", legend=c("women", "men", "total"), col=c("lightgreen", "springgreen4", "black"), pch=20, cex=1.4, text.font=6)
dev.off()

#intensity - stress
cor.test(ICC_Sex$int_mean_m, ICC_Sex$str_mean_m, use="pairwise.complete.obs")  

png("Geschlechtsunterschiede_Korr_Int_Str_male_raters.png")
plot(gruppe_w$int_mean_m~gruppe_w$str_mean_m, col="lightgreen", xlim=c(0, 100), xlab="Stress", ylab="Intensity", pch=20, cex=1.3, cex.lab=1.5, font.lab=7)
abline(lm(gruppe_w$int_mean_m~gruppe_w$str_mean_m), col="lightgreen", lwd=2.5)
points(gruppe_m$int_mean_m~gruppe_m$str_mean_m, col="springgreen4", pch=20, cex=1.3)
abline(lm(gruppe_m$int_mean_m~gruppe_m$str_mean_m), col="springgreen4", lwd=2.5)
abline(lm(ICC_Sex$int_mean_m~ICC_Sex$str_mean_m), col="black", lwd=2.5)
legend("bottomright", legend=c("women", "men", "total"), col=c("lightgreen", "springgreen4", "black"), pch=20, cex=1.4, text.font=6)
dev.off()

cor.test(ICC_Sex$int_mean_w, ICC_Sex$str_mean_w, use="pairwise.complete.obs")  

png("Geschlechtsunterschiede_Korr_Int_Str_female_raters.png")
plot(gruppe_w$int_mean_w~gruppe_w$str_mean_w, col="lightgreen", xlim=c(0, 100), xlab="Stress", ylab="Intensity", pch=20, cex=1.3, cex.lab=1.5, font.lab=7)
abline(lm(gruppe_w$int_mean_w~gruppe_w$str_mean_w), col="lightgreen", lwd=2.5)
points(gruppe_m$int_mean_w~gruppe_m$str_mean_w, col="springgreen4", pch=20, cex=1.3)
abline(lm(gruppe_m$int_mean_w~gruppe_m$str_mean_w), col="springgreen4", lwd=2.5)
abline(lm(ICC_Sex$int_mean_w~ICC_Sex$str_mean_w), col="black", lwd=2.5)
legend("bottomright", legend=c("women", "men", "total"), col=c("lightgreen", "springgreen4", "black"), pch=20, cex=1.4, text.font=6)
dev.off()

#valence - stress
cor.test(ICC_Sex$val_mean_m, ICC_Sex$str_mean_m, use="pairwise.complete.obs") 

png("Geschlechtsunterschiede_Korr_Str_Val_male_raters.png")
plot(gruppe_w$val_mean_m~gruppe_w$str_mean_m, col="lightgreen", xlim=c(0, 100), xlab="Stress", ylab="Valence", pch=20, cex=1.3, cex.lab=1.5, font.lab=7)
abline(lm(gruppe_w$val_mean_m~gruppe_w$str_mean_m), col="lightgreen", lwd=2.5)
points(gruppe_m$val_mean_m~gruppe_m$str_mean_m, col="springgreen4", pch=20, cex=1.3)
abline(lm(gruppe_m$val_mean_m~gruppe_m$str_mean_m), col="springgreen4", lwd=2.5)
abline(lm(ICC_Sex$val_mean_m~ICC_Sex$str_mean_m), col="black", lwd=2.5)
legend("bottomleft", legend=c("women", "men", "total"), col=c("lightgreen", "springgreen4", "black"), pch=20, cex=1.4, text.font=6)
dev.off()

cor.test(ICC_Sex$val_mean_w, ICC_Sex$str_mean_w, use="pairwise.complete.obs")  

png("Geschlechtsunterschiede_Korr_Str_Val_female_raters.png")
plot(gruppe_w$val_mean_w~gruppe_w$str_mean_w, col="lightgreen", xlim=c(0, 100), xlab="Stress", ylab="Valence", pch=20, cex=1.3, cex.lab=1.5, font.lab=7)
abline(lm(gruppe_w$val_mean_w~gruppe_w$str_mean_w), col="lightgreen", lwd=2.5)
points(gruppe_m$val_mean_w~gruppe_m$str_mean_w, col="springgreen4", pch=20, cex=1.3)
abline(lm(gruppe_m$val_mean_w~gruppe_m$str_mean_w), col="springgreen4", lwd=2.5)
abline(lm(ICC_Sex$val_mean_w~ICC_Sex$str_mean_w), col="black", lwd=2.5)
legend("bottomleft", legend=c("women", "men", "total"), col=c("lightgreen", "springgreen4", "black"), pch=20, cex=1.4, text.font=6)
dev.off()

# 7. correlation between rating scales by both gender of odor donors and raters
gruppe_m <- ICC_Sex[ICC_Sex$Geschlecht == "m",] # men
gruppe_w <- ICC_Sex[ICC_Sex$Geschlecht == "w",] # women

#donors: men, raters: men
cor.test(gruppe_m$int_mean_m, gruppe_m$val_mean_m, use="pairwise.complete.obs") # intensity - valence
cor.test(gruppe_m$int_mean_m, gruppe_m$str_mean_m, use="pairwise.complete.obs") # intensity - stress
cor.test(gruppe_m$val_mean_m, gruppe_m$str_mean_m, use="pairwise.complete.obs") # valence - stress

#donors: men, raters: women
cor.test(gruppe_m$int_mean_w, gruppe_m$val_mean_w, use="pairwise.complete.obs") # intensity - valence
cor.test(gruppe_m$int_mean_w, gruppe_m$str_mean_w, use="pairwise.complete.obs") # intensity - stress
cor.test(gruppe_m$str_mean_w, gruppe_m$val_mean_w, use="pairwise.complete.obs") # valence - stress

#donors: women, raters: men
cor.test(gruppe_w$int_mean_m, gruppe_w$val_mean_m, use="pairwise.complete.obs") # intensity - valence
cor.test(gruppe_w$int_mean_m, gruppe_w$str_mean_m, use="pairwise.complete.obs") # intensity - stress
cor.test(gruppe_w$val_mean_m, gruppe_w$str_mean_m, use="pairwise.complete.obs") # valence - stress

#donors: women, raters: women
cor.test(gruppe_w$int_mean_w, gruppe_w$val_mean_w, use="pairwise.complete.obs") # intensity - valence
cor.test(gruppe_w$int_mean_w, gruppe_w$str_mean_w, use="pairwise.complete.obs") # intensity - stress
cor.test(gruppe_w$str_mean_w, gruppe_w$val_mean_w, use="pairwise.complete.obs") # valence - stress

# 8. ANOVAs for adrenaline, cortisole and heart rate
library(tidyr)

# adrenaline
AD_long <- gather(data, Zeit, Adrenalin, Adrenalin_1:Adrenalin_4)
AD_long$Gruppe <- as.factor(AD_long$Gruppe)
AD_long$Zeit <- as.factor(AD_long$Zeit)
AD_long$Geschlecht <- as.factor(AD_long$Geschlecht)

anova1 <- aov(AD_long$Adrenalin ~ AD_long$Zeit + Error(AD_long$ID))                          
summary(anova1)                              

# cortisole
data_Cort <- subset(data, select=c(ID, Cortisol_1, Cortisol_2, Cortisol_3, Cortisol_4, Cortisol_5, Cortisol_6))
Cort_long <- gather(data_Cort, Zeit, Cortisol, Cortisol_1:Cortisol_6)
Cort_long$Zeit <- as.factor(Cort_long$Zeit)
Cort_long$ID <- as.factor(Cort_long$ID)

anova2 <- aov(Cort_long$Cortisol ~ Cort_long$Zeit + Error(Cort_long$ID))
summary(anova2)                    

# heart rate
data_HR <- subset(data, select=c(ID, baseline1_HR, baseline2_HR, TSST_anticipation_HR, TSST_job_HR, TSST_math_HR, recovery1_HR, recovery2_HR))
HR_long <- gather(data_HR, Zeit, HR, baseline1_HR:recovery2_HR)
HR_long$Zeit <- as.factor(HR_long$Zeit)
HR_long$ID <- as.factor(HR_long$ID)

anova3 <- aov(HR_long$HR ~ HR_long$Zeit + Error(HR_long$ID))
summary(anova3)

# 9. correlations between rating scales and adrenaline
for(i in 1:dim(data)[1])
  data$deltaAD[i] <- (max(c(data$Adrenalin_2[i], data$Adrenalin_3[i], data$Adrenalin_4[i])) - data$Adrenalin_1[i])

cor.test(data$int_mean, data$deltaAD) #intensity
cor.test(data$val_mean, data$deltaAD) #valence
cor.test(data$str_mean, data$deltaAD) #stress

# 10. correlations between rating scales and cortisole
for(i in 1:dim(data)[1])
  data$deltaCor[i] <- (max(c(data$Cortisol_2[i], data$Cortisol_3[i], data$Cortisol_4[i], data$Cortisol_5[i], data$Cortisol_6[i])) - data$Cortisol_1[i])

cor.test(data$int_mean, data$deltaCor) # intensity
cor.test(data$val_mean, data$deltaCor) # valence
cor.test(data$str_mean, data$deltaCor) # stress

# 11. correlations between rating scales and heart rate
for(i in 1:dim(data)[1])
  data$deltaHR[i] <- (max(c(data$TSST_anticipation_HR[i], data$TSST_job_HR[i], data$TSST_math_HR[i], data$recovery1_HR[i], data$recovery2_HR[i])) - data$baseline1_HR[i])

cor.test(data$int_mean, data$deltaHR) # intensity
cor.test(data$val_mean, data$deltaHR) # valence
cor.test(data$str_mean, data$deltaHR) # stress
