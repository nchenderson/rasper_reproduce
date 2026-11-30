setwd("~/Library/Mobile Documents/com~apple~CloudDocs/Documents/RankDataIntegration/rasper_reproduce")
load("SimulationResults/Simulation2a_n100.RData")

Tab3 <- Results
OLS_MSE <- Tab3[,5]
Tab3[,4] <- Tab3[,4]/OLS_MSE
#Tab2[,5] <- colMeans(MSERPENKendall)/OLS_MSE
Tab3[,5] <- Tab3[,11]/OLS_MSE
for(k in 6:10) {
  Tab3[,k] <- Tab3[,k]/OLS_MSE
}
Tab3 <- Tab3[,-11]
colnames(Tab3)[5] <- "Rank Pen Kendall"
TabS6 <- Tab3

fname <- "TablesFigures/TableS6.RData"
save(TabS6, file=fname)

library(xtable)
cap <- "Simulation Study 2. n_I = 100"
xtab <- xtable(TabS6, digits=c(0, 0, 2, 1, rep(2, 7)), caption=cap)

print(xtab, include.rownames = FALSE)
