
setwd("~/Library/Mobile Documents/com~apple~CloudDocs/Documents/RankDataIntegration/rasper_reproduce")
load("SimulationResults/Simulation1b_n100.RData")

Tab2 <- Results
OLS_MSE <- Tab2[,5]
Tab2[,4] <- Tab2[,4]/OLS_MSE
#Tab2[,5] <- colMeans(MSERPENKendall)/OLS_MSE
Tab2[,5] <- Tab2[,11]/OLS_MSE
for(k in 6:10) {
  Tab2[,k] <- Tab2[,k]/OLS_MSE
}
Tab2 <- Tab2[,-11]
colnames(Tab2)[5] <- "Rank Pen Kendall"
TabS4 <- Tab2

fname <- "TablesFigures/TableS4.RData"
save(TabS4, file=fname)

library(xtable)
cap <- "Simulation Study 1(b) with  n_I = 100."
xtab <- xtable(TabS4, digits=c(0, 0, 2, 1, rep(2, 7)), caption=cap)

print(xtab, include.rownames = FALSE)
