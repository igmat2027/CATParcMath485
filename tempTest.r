library(CATParc)

cat("R version:", R.version.string, "\n")
cat("CATParc version:", as.character(packageVersion("CATParc")), "\n")

set.seed(42)

x <- rnorm(1000)

pdf("test_plot.pdf")
hist(x, main = "R Environment Test")
dev.off()

cat("Setup test completed successfully.\n")