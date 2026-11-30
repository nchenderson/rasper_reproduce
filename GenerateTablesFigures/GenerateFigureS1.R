library(ggplot2)
library(patchwork)

setwd("~/Library/Mobile Documents/com~apple~CloudDocs/Documents/RankDataIntegration/rasper_reproduce")
source("ExternalFunctions.R")

## Create overall design matrix
ProstateICI <- read.csv("DataAnalysis/MSKProstateICI.csv")
load("DataAnalysis/AllFittedValues.RData")
load("DataAnalysis/EstimatedRegressionCoefficients.RData")

## Create centered design matrix used for each risk model:
risk_mod_form <- ypseudo_3yr ~ psa + VISCERAL + ecog + chemo_dur + MSI_STATUS + lnTMB + mmrd + TSG + CDK12
XX <- model.matrix(risk_mod_form, data=ProstateICI)
Xs <- scale(XX, scale=FALSE)[,-1]

rank_external <- rank(FitValMat[,"External"])

rank_ols_fitted <- rank(Xs%*%RegCoefs[,"OLS"])
rank_ridge_fitted <- rank(Xs%*%RegCoefs[,"Ridge"])
rank_angle_fitted <- rank(Xs%*%RegCoefs[,"ATL"])
rank_rasps_fitted <- rank(Xs%*%RegCoefs[,"RASPERS"])
rank_raspk_fitted <- rank(Xs%*%RegCoefs[,"RASPERK"])

RASPKDiff <- rank_raspk_fitted - rank_external
RASPSDiff <- rank_rasps_fitted - rank_external
ATLDiff <- rank_angle_fitted - rank_external
RidgeDiff <- rank_ridge_fitted - rank_external

DiffDat <- data.frame(RASPKDiff=RASPKDiff,
                      RASPSDiff=RASPSDiff,
                      ATLDiff=ATLDiff,
                      RidgeDiff=RidgeDiff,
                      lnTMB=ProstateICI$lnTMB)

# Create a scatterplot with a LOESS smoothing line (default)
p1 <- ggplot(DiffDat, aes(x = lnTMB, y = RASPKDiff)) +
  geom_point(color = "steelblue", size = 0.7) +
  geom_smooth(method = "loess", se = FALSE, 
              linewidth = 0.7, color = "steelblue") +
  xlab("log of Tumor Mutational Burden") +
  ylab("Difference in Ranking") +
  ylim(-33, 52) +
  labs(title = "Differences in RASPER(K) Rankings and External Rankings") +
  theme_minimal() +
  theme(plot.title = element_text(size = 5),
        axis.title = element_text(size = 7))

p2 <- ggplot(DiffDat, aes(x = lnTMB, y = RASPSDiff)) +
  geom_point(color = "steelblue", size = 0.7) +
  geom_smooth(method = "loess", se = FALSE, 
              linewidth = 0.7, color = "steelblue") +
  xlab("log of Tumor Mutational Burden") +
  ylab("Difference in Ranking") +
  ylim(-33, 52) +
  labs(title = "Differences in RASPER(S) Rankings and External Rankings") +
  theme_minimal() +
  theme(plot.title = element_text(size = 5),
        axis.title = element_text(size = 7))

p3 <- ggplot(DiffDat, aes(x = lnTMB, y = ATLDiff)) +
  geom_point(color = "steelblue", size = 0.7) +
  geom_smooth(method = "loess", se = FALSE, 
              linewidth = 0.7, color = "steelblue") +
  xlab("log of Tumor Mutational Burden") +
  ylab("Difference in Ranking") +
  ylim(-33, 52) +
  labs(title = "Differences in ATL Rankings and External Rankings") +
  theme_minimal() +
  theme(plot.title = element_text(size = 5),
        axis.title = element_text(size = 7))

p4 <- ggplot(DiffDat, aes(x = lnTMB, y = RidgeDiff)) +
  geom_point(color = "steelblue", size = 0.7) +
  geom_smooth(method = "loess", se = FALSE, 
              linewidth = 0.7, color = "steelblue") +
  xlab("log of Tumor Mutational Burden") +
  ylab("Difference in Ranking") +
  ylim(-33, 52) +
  labs(title = "Differences in Ridge Regression Rankings and External Rankings") +
  theme_minimal() +
  theme(plot.title = element_text(size = 5),
        axis.title = element_text(size = 7))

pdf("TablesFigures/FigureS1.pdf",width=5.5, height=4.0)
p1 + p2 + p3 + p4
dev.off()