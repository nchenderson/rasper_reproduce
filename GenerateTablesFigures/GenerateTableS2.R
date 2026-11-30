
setwd("~/Library/Mobile Documents/com~apple~CloudDocs/Documents/RankDataIntegration/rasper_reproduce")

load("SimulationResults/Simulation1a_n100.RData")

Tab1 <- Results
OLS_MSE <- Tab1[,5]
Tab1[,4] <- Tab1[,4]/OLS_MSE
#Tab1[,5] <- colMeans(MSERPENKendall)/OLS_MSE
Tab1[,5] <- Tab1[,11]/OLS_MSE
for(k in 6:10) {
  Tab1[,k] <- Tab1[,k]/OLS_MSE
}
Tab1 <- Tab1[,-11]

colnames(Tab1)[5] <- "Rank Pen Kendall"
TabS2 <- Tab1

fname <- "TablesFigures/TableS2.RData"
save(TabS2, file=fname)

library(xtable)
cap <- "Simulation Study 1(a) with n_I = 100"
xtab <- xtable(TabS2, digits=c(0, 0, 2, 1, rep(2, 7)), caption=cap)
print(xtab, include.rownames = FALSE)

