library(survival)
library(caret)
library(randomForestSRC)
library(dplyr)
library(tidyr)
library(tibble)
library(ggpubr)
library(ggsci)
library(survminer)
library(ggplot2)
library(grid)
library(gridExtra)
library(timeROC)
library(rms)
library(dcurves)
library(rsample)
library(see)

mydata <- read.csv(
  "input.csv",
  header = TRUE,
  check.names = FALSE
)

rownames(mydata) <- mydata[[1]]

mydata <- mydata[, -1]

colnames(mydata)[1:2] <- c("OS.time", "OS")

mydata$OS.time <- as.numeric(mydata$OS.time)
mydata$OS      <- as.numeric(mydata$OS)

for (col in names(mydata)) {
  if (is.integer(mydata[[col]])) {
    mydata[[col]] <- as.double(mydata[[col]])
  }
}

set.seed(3895)

index <- createDataPartition(
  mydata$OS,
  p = 0.7,
  list = FALSE
)

train <- mydata[index, ]
test  <- mydata[-index, ]

train <- as.data.frame(train)
test  <- as.data.frame(test)

str(train)
head(train)


trainlist <- list(
  Train = train,
  Test  = test
)

mm <- trainlist

est_data <- mm$Train

pre_var <- colnames(est_data)[-c(1, 2)]

est_dd <- est_data[, c("OS.time", "OS", pre_var)]

val_dd_list <- lapply(mm, function(x) {
  x[, c("OS.time", "OS", pre_var)]
})


formula <- as.formula(paste("Surv(OS.time, OS) ~", paste(c("ECOG","NLR","MYD88"), collapse = " + ")))
print(formula)

set.seed(5201314)
fit <- rfsrc(formula, 
             data = est_dd, 
             ntree = 1000, 
             nodesize = 5, 
             splitrule = 'logrank', 
             importance = TRUE, 
             proximity = TRUE, 
             forest = TRUE, 
             seed = 5201314)

print(fit)

predicted_scores <- predict(fit, newdata = val_dd_list$Train)$predicted
score_t <- data.frame(est_dd[,c(1,2)],Score=fit$predicted)
score_t <- data.frame(val_dd_list$Train[, c("OS.time", "OS")], Score = predicted_scores)
library(survival)
library(survminer)

cut <- surv_cutpoint(score_t,'OS.time','OS','Score')
cut
score_t$RiskGroup <- ifelse(score_t$Score < 6.17, "High Risk", "Low Risk")

fit_km <- survfit(Surv(OS.time, OS) ~ RiskGroup, data = score_t)

ggsurvplot(fit_km, 
           data = score_t, 
           pval = TRUE, 
           conf.int = TRUE,
           risk.table = TRUE, 
           risk.table.col = "strata",
           legend.labs = c("High Risk", "Low Risk"),
           title = "Kaplan-Meier Survival Curves by Risk Group",
           surv.median.line = "hv")
custom_table_theme <- theme_cleantable() +
  theme(
    plot.title = element_text(hjust = -0.05, size = 6),  
    axis.text.y = element_text(size = 12)  
  )

plot<-ggsurvplot(fit_km, 
                 data = score_t, 
                 pval=TRUE,        
                 pval.method=T, 
                 palette = "lancet",
                 risk.table = TRUE, 
                 conf.int = F,legend.title="Risk (Train)",surv.median.line="hv",
                 legend.labs=c("Low","High"),
                 tables.theme=custom_table_theme,
                 xlim = c(0,62), break.x.by = 12,  
                 ylim = c(0,1), break.y.by = 0.2, 
                 xlab = "Time(months)",  
                 ylab = "Overall Survival",
                 surv.scale="percent",
                 axes.offset=F, risk.table.y.text = T,
                 risk.table.title="No. at risk",
                 risk.table.height=0.20,
                 font.tickslab = 15,  
                 font.legend = 15,  
                 font.x = 15,  
                 font.y = 15,  
                 font.main = 15,  
                 pval.size = 6,
                 risk.table.fontsize = 5
) 

plot$plot <- plot$plot + theme(
  plot.margin = unit(c(0, 0, 0, 0), "cm")  
)

plot$table <- plot$table + theme(
  plot.margin = unit(c(0, 0, 0, 1), "cm"),
  plot.title = element_text(hjust = -0.05, size = 15) 
)

plot

tiff("Train-KM.tiff", width = 6, height = 6, units = "in", res = 300)
grid.arrange(plot$plot, plot$table, ncol = 1,heights = c(8, 2))
dev.off()


predicted_scores <- predict(fit, newdata = val_dd_list$Test)$predicted
score_t2 <- data.frame(val_dd_list$Test[, c("OS.time", "OS", "NLR", "ECOG", "MYD88")], Score = predicted_scores)
library(survival)
library(survminer)

score_t2$RiskGroup <- ifelse(score_t2$Score < 6.17, "High Risk", "Low Risk")

fit_km <- survfit(Surv(OS.time, OS) ~ RiskGroup, data = score_t2)


ggsurvplot(fit_km, 
           data = score_t2, 
           pval = TRUE, 
           conf.int = TRUE,
           risk.table = TRUE, 
           risk.table.col = "strata",
           legend.labs = c("High Risk", "Low Risk"),
           title = "Kaplan-Meier Survival Curves by Risk Group",
           surv.median.line = "hv")
custom_table_theme <- theme_cleantable() +
  theme(
    plot.title = element_text(hjust = -0.05, size = 6), 
    axis.text.y = element_text(size = 12)  
  )
p_txt <- surv_pvalue(fit_km, data = score_t2)$pval.txt

p_txt <- sub("^p", "P", p_txt)
plot<-ggsurvplot(fit_km, 
                 data = score_t2, 
                 pval = p_txt,       
                 pval.method=T, 
                 palette = "lancet",
                 risk.table = TRUE, 
                 conf.int = F,legend.title="Risk (Test)",surv.median.line="hv",
                 legend.labs=c("Low","High"),
                 tables.theme=custom_table_theme,
                 xlim = c(0,62), break.x.by = 12,  
                 ylim = c(0,1), break.y.by = 0.2, 
                 xlab = "Time(months)",  
                 ylab = "Overall Survival",
                 surv.scale="percent",
                 axes.offset=F, risk.table.y.text = T,
                 risk.table.title="No. at risk",
                 risk.table.height=0.20,
                 font.tickslab = 15, 
                 font.legend = 15, 
                 font.x = 15,  
                 font.y = 15, 
                 font.main = 15, 
                 font.subtitle =15, pval.size = 6,
                 risk.table.fontsize = 5
)  

plot$plot <- plot$plot + theme(
  plot.margin = unit(c(0, 0, 0, 0), "cm")
)

plot$table <- plot$table + theme(
  plot.margin = unit(c(0, 0, 0, 1), "cm"),
  plot.title = element_text(hjust = -0.05, size = 15) 
)


plot

tiff("Test-KM.tiff", width = 6, height = 6, units = "in", res = 300)
grid.arrange(plot$plot, plot$table, ncol = 1,heights = c(8, 2))
dev.off()


predicted_scores <- predict(fit, newdata = mydata)$predicted
score_t3 <- data.frame(mydata[, c("OS.time", "OS")], Score = predicted_scores)
library(survival)
library(survminer)

score_t3$RiskGroup <- ifelse(score_t3$Score < 6.17, "High Risk", "Low Risk")

fit_km <- survfit(Surv(OS.time, OS) ~ RiskGroup, data = score_t3)

ggsurvplot(fit_km, 
           data = score_t3, 
           pval = TRUE, 
           conf.int = TRUE,
           risk.table = TRUE, 
           risk.table.col = "strata",
           legend.labs = c("High Risk", "Low Risk"),
           title = "Kaplan-Meier Survival Curves by Risk Group",
           surv.median.line = "hv")
custom_table_theme <- theme_cleantable() +
  theme(
    plot.title = element_text(hjust = -0.05, size = 6),  
    axis.text.y = element_text(size = 12)
  )
p_txt <- surv_pvalue(fit_km, data = score_t3)$pval.txt

p_txt <- sub("^p", "P", p_txt)
plot<-ggsurvplot(fit_km, 
                 data = score_t3, 
                 pval=p_txt,        
                 pval.method=T, 
                 palette = "lancet",
                 risk.table = TRUE, 
                 conf.int = F,legend.title="Risk (All)",surv.median.line="hv",
                 legend.labs=c("Low","High"),
                 tables.theme=custom_table_theme,
                 xlim = c(0,62), break.x.by = 12, 
                 ylim = c(0,1), break.y.by = 0.2, 
                 xlab = "Time(months)", 
                 ylab = "Overall Survival",
                 surv.scale="percent",
                 axes.offset=F, risk.table.y.text = T,
                 risk.table.title="No. at risk",
                 risk.table.height=0.20,
                 font.tickslab = 15,  
                 font.legend = 15, 
                 font.x = 15,  
                 font.y = 15, 
                 font.main = 15, 
                 font.subtitle =15, pval.size = 6,
                 risk.table.fontsize = 5
) 

plot$plot <- plot$plot + theme(
  plot.margin = unit(c(0, 0, 0, 0), "cm") 
)

plot$table <- plot$table + theme(
  plot.margin = unit(c(0, 0, 0, 1), "cm"),
  plot.title = element_text(hjust = -0.05, size = 15) 
)

plot

tiff("All-KM.tiff", width = 6, height = 6, units = "in", res = 300)
grid.arrange(plot$plot, plot$table, ncol = 1,heights = c(8, 2))
dev.off()


#####ROC#####
score_t <- data.frame(train[,c(1,2)],Score=fit$predicted)

col <- c("#0099B4FF","#925E9FFF","#FDAF91FF")
ROC_rt <- timeROC(score_t$OS.time,score_t$OS,score_t$Score,
                  cause = 1,weighting = 'marginal',
                  times=c(12,24,36), ROC=TRUE)#,iid = T
ROC_rt

tiff("Train-ROC.tiff", width=1600, height=1600, compression="lzw", units="px", res=300)
par(cex.axis=1.2,cex.lab=1.2,font.axis=1,font.lab=1)
plot(ROC_rt,time=12,col="#00468BFF",title=F,lwd=3)
plot(ROC_rt,time=24,col="#ED0000FF",add=TRUE,title=FALSE,lwd=3)
plot(ROC_rt,time=36,col="#42B540FF",add=TRUE,title=FALSE,lwd=3)
legend('bottomright',
       c(paste0('AUC at 1 years: ',sprintf("%.02f",ROC_rt$AUC[1])), 
         paste0('AUC at 2 years: ',sprintf("%.02f",ROC_rt$AUC[2])),
         paste0('AUC at 3 years: ',sprintf("%.02f",ROC_rt$AUC[3]))), 
       col=c("#00468BFF", "#ED0000FF", "#42B540FF"),lwd=3,bty = 'n',text.font=1, cex=1.2)
title(main = "Train", cex.main = 1.5, font.main = 1)
dev.off()


col <- c("#0099B4FF","#925E9FFF","#FDAF91FF") 
ROC_rt <- timeROC(score_t2$OS.time,score_t2$OS,score_t2$Score,
                  cause = 1,weighting = 'marginal',
                  times=c(12,24,36), ROC=TRUE)#,iid = T
ROC_rt

tiff("Test-ROC.tiff", width=1600, height=1600, compression="lzw", units="px", res=300)
par(cex.axis=1.2,cex.lab=1.2,font.axis=1,font.lab=1)
plot(ROC_rt,time=12,col="#00468BFF",title=F,lwd=3)
plot(ROC_rt,time=24,col="#ED0000FF",add=TRUE,title=FALSE,lwd=3)
plot(ROC_rt,time=36,col="#42B540FF",add=TRUE,title=FALSE,lwd=3)
legend('bottomright',
       c(paste0('AUC at 1 years: ',sprintf("%.02f",ROC_rt$AUC[1])), 
         paste0('AUC at 2 years: ',sprintf("%.02f",ROC_rt$AUC[2])),
         paste0('AUC at 3 years: ',sprintf("%.02f",ROC_rt$AUC[3]))), 
       col=c("#00468BFF", "#ED0000FF", "#42B540FF"),lwd=3,bty = 'n',text.font=1, cex=1.2)
title(main = "Test", cex.main = 1.5, font.main = 1)
dev.off() 


col <- c("#0099B4FF","#925E9FFF","#FDAF91FF") 
ROC_rt <- timeROC(score_t3$OS.time,score_t3$OS,score_t3$Score,
                  cause = 1,weighting = 'marginal',
                  times=c(12,24,36), ROC=TRUE)
ROC_rt

tiff("all-ROC.tiff", width=1600, height=1600, compression="lzw", units="px", res=300)
par(cex.axis=1.2,cex.lab=1.2,font.axis=1,font.lab=1)
plot(ROC_rt,time=12,col="#00468BFF",title=F,lwd=3)
plot(ROC_rt,time=24,col="#ED0000FF",add=TRUE,title=FALSE,lwd=3)
plot(ROC_rt,time=36,col="#42B540FF",add=TRUE,title=FALSE,lwd=3)
legend('bottomright',
       c(paste0('AUC at 1 years: ',sprintf("%.02f",ROC_rt$AUC[1])), 
         paste0('AUC at 2 years: ',sprintf("%.02f",ROC_rt$AUC[2])),
         paste0('AUC at 3 years: ',sprintf("%.02f",ROC_rt$AUC[3]))), 
       col=c("#00468BFF", "#ED0000FF", "#42B540FF"),lwd=3,bty = 'n',text.font=1, cex=1.2)
title(main = "All", cex.main = 1.5, font.main = 1)
dev.off()


####DCA###
formula <- as.formula(paste("Surv(OS.time, OS) ~", paste(c("ECOG","NLR","MYD88"), collapse = " + ")))
print(formula)

set.seed(5201314)
fit <- rfsrc(formula, 
             data = est_dd, 
             ntree = 1000, 
             nodesize = 5, 
             splitrule = 'logrank', 
             importance = TRUE, 
             proximity = TRUE, 
             forest = TRUE, 
             seed = 5201314)

mydata$RSF_prob <- 1 - predict(fit_rsf, newdata = mydata)$survival[, 24]  
fit_nlr <- cph(Surv(OS.time,OS) ~ NLR, data=mydata, x=TRUE, y=TRUE, surv=TRUE)
fit_ecog <- cph(Surv(OS.time,OS) ~ ECOG, data=mydata, x=TRUE, y=TRUE, surv=TRUE)
fit_ielsg <- cph(Surv(OS.time,OS) ~ IELSG, data=mydata, x=TRUE, y=TRUE, surv=TRUE)
fit_mskcc <- cph(Surv(OS.time,OS) ~ MSKCC, data=mydata, x=TRUE, y=TRUE, surv=TRUE)
fit_SII <- cph(Surv(OS.time,OS) ~ SII_MSKCC, data=mydata, x=TRUE, y=TRUE, surv=TRUE)
fit_able <- cph(Surv(OS.time,OS) ~ ABLE, data=mydata, x=TRUE, y=TRUE, surv=TRUE)
fit_men <- cph(Surv(OS.time,OS) ~ Risk, data=mydata, x=TRUE, y=TRUE, surv=TRUE)

mydata$NLR <- c(1-(summary(survfit(fit_nlr, newdata=mydata), times=24)$surv))
mydata$ECOG <- c(1-(summary(survfit(fit_ecog, newdata=mydata), times=24)$surv))
mydata$IELSG <- c(1-(summary(survfit(fit_ielsg, newdata=mydata), times=24)$surv))
mydata$MSKCC <- c(1-(summary(survfit(fit_mskcc, newdata=mydata), times=24)$surv))
mydata$SII_MSKCC <- c(1-(summary(survfit(fit_SII, newdata=mydata), times=24)$surv))
mydata$ABLE <- c(1-(summary(survfit(fit_able, newdata=mydata), times=24)$surv))
mydata$MEN <- c(1-(summary(survfit(fit_men, newdata=mydata), times=24)$surv))
mydata$None <- 0
mydata$All <- 1

tiff("DCA.tiff", width=1600, height=1200, compression="lzw", units="px", res=300)
dca1 <- dcurves::dca(Surv(OS.time,OS) ~ NLR + ECOG + IELSG + MSKCC + SII_MSKCC+ABLE+ MEN,
                     data = mydata, 
                     time = 24,
                     label = list(all="ALL",
                                  NLR="NLR",
                                  ECOG="ECOG",
                                  IELSG = "IELSG",
                                  MSKCC= "MSKCC",
                                  SII_MSKCC= "SII-MSKCC",ABLE= "ABLE",
                                  MEN = "MEN",
                                  none="None")) %>% dcurves::as_tibble()

ggplot(dca1, aes(x=threshold, y=net_benefit, color=label)) +
  stat_smooth(method = "loess", se = FALSE, formula = "y ~ x", span = 0.2) + 
  coord_cartesian(ylim = c(0, 0.6)) + 
  scale_x_continuous(labels = scales::label_percent(accuracy = 1)) + 
  labs(x = "Risk Threshold", y = "Net Benefit", color = "") + 
  theme_bw() +
  scale_color_manual(values = c("grey", "black", "lightgreen", "blue", "orange", "purple", "red","brown", "darkgreen")) +
  theme(
    legend.position = c(0.85, 0.7),
    legend.key = element_blank(),
    legend.background = element_blank())
dev.off()


####Rain cloud###
set.seed(123)
str(mydata)
mydata$NLR<-as.numeric(mydata$NLR)

k <- 10
cv_splits <- vfold_cv(mydata, v = k,repeats = 100)
cindex_results <- numeric(k)

for (i in seq_len(k * 100)) {
  train_data <- training(cv_splits$splits[[i]])
  test_data <- testing(cv_splits$splits[[i]])
  
  if (nrow(train_data) == 0 || nrow(test_data) == 0) {
    stop("set empty")
  }
  
  fit_rsf <- rfsrc(formula, 
                   data = train_data, 
                   ntree = 1000, 
                   nodesize = 5, 
                   splitrule = 'logrank', 
                   importance = TRUE, 
                   proximity = TRUE, 
                   forest = TRUE, 
                   seed = 585)
  
  if (is.null(fit_rsf)) {
    stop("fit fail")
  }
  
  
  predicted_risk <- predict(fit_rsf, newdata = test_data, type = "risk", time = 24)$predicted
  
  
  if (length(predicted_risk) != nrow(test_data)) {
    stop("no pair")
  }
  surv_concordance <- survConcordance(Surv(OS.time,OS == 1) ~ predicted_risk, data = test_data)
  cindex_results[i] <- surv_concordance$concordance
}
RSF <- data.frame(cindex_results)

set.seed(123)
k <- 10
cv_splits <- vfold_cv(mydata, v = k, repeats = 100)   
cindex_results <- numeric(k * 100)

for (i in seq_along(cv_splits$splits)) {
  train_data <- training(cv_splits$splits[[i]])
  test_data  <- testing(cv_splits$splits[[i]])
  cph_model <- coxph(Surv(OS.time,OS == 1) ~ NLR, data = train_data)
  test_data$predicted_risk <- predict(cph_model, newdata = test_data, type = "risk", time = 24)
  cindex_results[i] <- survConcordance(Surv(OS.time,OS == 1) ~ predicted_risk,
                                       data = test_data)$concordance
}

mean_cindex <- mean(cindex_results, na.rm = TRUE)
print(mean_cindex)
NLR<-data.frame(cindex_results)


set.seed(123)
k <- 10
cv_splits <- vfold_cv(mydata, v = k, repeats = 100)
cindex_results <- numeric(k * 100)
for (i in seq_along(cv_splits$splits)) {
  train_data <- training(cv_splits$splits[[i]])
  test_data  <- testing(cv_splits$splits[[i]])
  cph_model <- coxph(Surv(OS.time,OS == 1) ~ ECOG, data = train_data)
  test_data$predicted_risk <- predict(cph_model, newdata = test_data, type = "risk", time = 24)
  cindex_results[i] <- survConcordance(Surv(OS.time,OS == 1) ~ predicted_risk,
                                       data = test_data)$concordance
}

mean_cindex <- mean(cindex_results, na.rm = TRUE)
print(mean_cindex)
ECOG<-data.frame(cindex_results)


set.seed(123)
k <- 10
cv_splits <- vfold_cv(mydata, v = k, repeats = 100) 
cindex_results <- numeric(k * 100)
for (i in seq_along(cv_splits$splits)) {
  train_data <- training(cv_splits$splits[[i]])
  test_data  <- testing(cv_splits$splits[[i]])
  cph_model <- coxph(Surv(OS.time,OS == 1) ~ MSKCC, data = train_data)
  test_data$predicted_risk <- predict(cph_model, newdata = test_data, type = "risk", time = 24)
  cindex_results[i] <- survConcordance(Surv(OS.time,OS == 1) ~ predicted_risk,
                                       data = test_data)$concordance
}

mean_cindex <- mean(cindex_results, na.rm = TRUE)
print(mean_cindex)
MSKCC<-data.frame(cindex_results)

set.seed(123)
k <- 10
cv_splits <- vfold_cv(mydata, v = k, repeats = 100)  
cindex_results <- numeric(k * 100)

for (i in seq_along(cv_splits$splits)) {
  train_data <- training(cv_splits$splits[[i]])
  test_data  <- testing(cv_splits$splits[[i]])
  cph_model <- coxph(Surv(OS.time,OS == 1) ~ IELSG, data = train_data)
  test_data$predicted_risk <- predict(cph_model, newdata = test_data, type = "risk", time = 24)
  cindex_results[i] <- survConcordance(Surv(OS.time,OS == 1) ~ predicted_risk,
                                       data = test_data)$concordance
}

mean_cindex <- mean(cindex_results, na.rm = TRUE)
print(mean_cindex)
IELSG<-data.frame(cindex_results)

set.seed(123)
k <- 10
cv_splits <- vfold_cv(mydata, v = k, repeats = 100)
cindex_results <- numeric(k * 100)
for (i in seq_along(cv_splits$splits)) {
  train_data <- training(cv_splits$splits[[i]])
  test_data  <- testing(cv_splits$splits[[i]])
  cph_model <- coxph(Surv(OS.time,OS == 1) ~SII_MSKCC, data = train_data)
  test_data$predicted_risk <- predict(cph_model, newdata = test_data, type = "risk", time = 24)
  cindex_results[i] <- survConcordance(Surv(OS.time,OS == 1) ~ predicted_risk,
                                       data = test_data)$concordance
}

mean_cindex <- mean(cindex_results, na.rm = TRUE)
print(mean_cindex)
SII_MSKCC<-data.frame(cindex_results)

set.seed(123)
k <- 10
cv_splits <- vfold_cv(mydata, v = k, repeats = 100)
cindex_results <- numeric(k * 100)
for (i in seq_along(cv_splits$splits)) {
  train_data <- training(cv_splits$splits[[i]])
  test_data  <- testing(cv_splits$splits[[i]])
  cph_model <- coxph(Surv(OS.time,OS == 1) ~ ABLE, data = train_data)
  test_data$predicted_risk <- predict(cph_model, newdata = test_data, type = "risk", time = 24)
  cindex_results[i] <- survConcordance(Surv(OS.time,OS == 1) ~ predicted_risk,
                                       data = test_data)$concordance
}

mean_cindex <- mean(cindex_results, na.rm = TRUE)
print(mean_cindex)
ABLE<-data.frame(cindex_results)

NLR$source   <- "NLR"
ECOG$source  <- "ECOG"
IELSG$source <- "IELSG"
MSKCC$source <- "MSKCC"
RSF$source   <- "RSF"
ABLE$source   <- "ABLE"
SII_MSKCC$source <- "SII_MSKCC"

cols <- c("cindex_results", "source")
NLR   <- NLR[cols]
ECOG  <- ECOG[cols]
IELSG <- IELSG[cols]
MSKCC <- MSKCC[cols]
RSF   <- RSF[cols]
ABLE   <- ABLE[cols]
SII_MSKCC <- SII_MSKCC[cols]

combined_data <- rbind(NLR, ECOG, IELSG, MSKCC, RSF, ABLE,SII_MSKCC)

head(combined_data)
table(combined_data$source) 
write.csv(combined_data, "raindata.csv", row.names = FALSE)

str(iris)
str(df)
df$model <- factor(df$model)
model_order <- c("NLR", "ECOG", "IELSG", "MSKCC", "SII-MSKCC","ABLE","MEN model")
model_colors <- c("NLR" = "lightgreen", "ECOG"="blue", "IELSG"="orange", "MSKCC"="purple","SII-MSKCC"="red","ABLE"="brown","MEN model"="darkgreen") 

ggplot(df,aes(x=factor(model,levels=model_order),
              y=value,
              fill=model))+
  geom_violindot(dots_size = 0.01)+ 
  theme_modern()

tiff("Rainplot.tiff", width=2000, height=1600, compression="lzw", units="px", res=300)
ggplot(df,aes(x=factor(model,levels=model_order),
              y=value,
              fill=model))+
  geom_violindot(dots_size = 0.01)+
  scale_fill_manual(values = model_colors) + 
  theme_modern()+
  coord_flip()+
  xlab("Predictive Model") + 
  ylab("Accuracy") +
  theme(,
        axis.title = element_text(size = 12), 
        axis.text = element_text(size = 12),  
        legend.title = element_text(size = 12), 
        legend.text = element_text(size = 12))

dev.off()

####ROC###
predict_2_year<- 2*12 
ROC6<-timeROC(T=TARGET$OS.time,delta=TARGET$OS,
              marker=TARGET$Risk,cause=1,
              weighting="marginal",
              times=predict_2_year,ROC=T)
ROC3<-timeROC(T=TARGET$OS.time,delta=TARGET$OS,
              marker=TARGET$IELSG,cause=1,
              weighting="marginal",
              times=predict_2_year,ROC=T)
ROC4<-timeROC(T=TARGET$OS.time,delta=TARGET$OS,
              marker=TARGET$MSKCC,cause=1,
              weighting="marginal",
              times=predict_2_year,ROC=T)
ROC1<-timeROC(T=TARGET$OS.time,delta=TARGET$OS,
              marker=TARGET$NLR,cause=1,
              weighting="marginal",
              times=predict_2_year,ROC=T)
ROC2<-timeROC(T=TARGET$OS.time,delta=TARGET$OS,
              marker=TARGET$ECOG,cause=1,
              weighting="marginal",
              times=predict_2_year,ROC=T)
ROC5<-timeROC(T=TARGET$OS.time,delta=TARGET$OS,
              marker=TARGET$SII_MSKCC,cause=1,
              weighting="marginal",
              times=predict_2_year,ROC=T)
ROC7<-timeROC(T=TARGET$OS.time,delta=TARGET$OS,
              marker=TARGET$ABLE,cause=1,
              weighting="marginal",
              times=predict_2_year,ROC=T)
plot(ROC1,time = predict_2_year, col = "lightgreen", title=F,lwd = 2) 
plot(ROC2,time = predict_2_year, col = "blue", add = TRUE, lwd = 2) 
plot(ROC3, time = predict_2_year, col = "orange", add = TRUE, lwd = 2)
plot(ROC4, time = predict_2_year, col = "purple", add = TRUE, lwd = 2)
plot(ROC5, time = predict_2_year, col = "red", add = TRUE, lwd = 2)
plot(ROC6, time = predict_2_year, col = "darkgreen", add = TRUE, lwd = 2)
plot(ROC7, time = predict_2_year, col = "brown", add = TRUE, lwd = 2)
legend(title = "Predictive Ability for OS",
       "bottomright",
       c(paste0("NLR: AUC=", round(ROC1[["AUC"]][2], 2)),
         paste0("ECOG: AUC=", round(ROC2[["AUC"]][2], 2)),
         paste0("IELSG: AUC=", round(ROC3[["AUC"]][2], 2)),
         paste0("MSKCC: AUC=", round(ROC4[["AUC"]][2], 2)),
         paste0("SII-MSKCC: AUC=", round(ROC5[["AUC"]][2], 2)),
         paste0("ABLE: AUC=", round(ROC7[["AUC"]][2], 2)),
         paste0("MEN: AUC=", round(ROC6[["AUC"]][2], 2))),
       col = c("lightgreen", "blue", "orange", "purple","red","darkgreen","brown"),
       lty = 1, lwd = 2, bty = "n")


tiff("ROC.tiff", width=1600, height=1600, compression="lzw", units="px", res=300)
par(cex.axis = 1)  
par(cex.lab = 1) 
plot(ROC1, time = predict_2_year, col = "lightgreen", title = F, lwd = 2)
plot(ROC2, time = predict_2_year, col = "blue", add = TRUE, lwd = 2)
plot(ROC3, time = predict_2_year, col = "orange", add = TRUE, lwd = 2)
plot(ROC4, time = predict_2_year, col = "purple", add = TRUE, lwd = 2)
plot(ROC5, time = predict_2_year, col = "red", add = TRUE, lwd = 2)
plot(ROC6, time = predict_2_year, col = "darkgreen", add = TRUE, lwd = 2)
plot(ROC7, time = predict_2_year, col = "brown", add = TRUE, lwd = 2)
legend_text <- c(paste0("NLR: AUC=", round(ROC1[["AUC"]][2], 2)),
                 paste0("ECOG: AUC=", round(ROC2[["AUC"]][2], 2)),
                 paste0("IELSG: AUC=", round(ROC3[["AUC"]][2], 2)),
                 paste0("MSKCC: AUC=", round(ROC4[["AUC"]][2], 2)),
                 paste0("SII-MSKCC: AUC=", round(ROC5[["AUC"]][2], 2)),
                 paste0("ABLE: AUC=", round(ROC7[["AUC"]][2], 2)),
                 paste0("MEN model: AUC=", round(ROC6[["AUC"]][2], 2)))
legend_colors <- c("lightgreen", "blue", "orange", "purple","red","brown","darkgreen")
legend("bottomright", 
       legend = legend_text, 
       col = legend_colors, 
       lwd=3,bty = 'n',text.font=1, cex=1.0)
title(main = "Predictive Ability for 2 years OS", cex.main = 1.5, font.main = 1)
dev.off()