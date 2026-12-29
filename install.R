# Install the platform design databases only after their runtime is usable.
options(timeout = max(600, getOption("timeout")))
if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager", repos = "https://cloud.r-project.org")
}
install_checked <- function(packages) {
    BiocManager::install(packages, ask = FALSE, update = FALSE)
    for (pkg in packages) loadNamespace(pkg)
}
install_checked(c("DelayedArray", "oligoClasses", "Biobase", "oligo",
                  "affy", "affyio", "preprocessCore"))
install_checked(c("pd.clariom.d.human", "hgu133plus2cdf"))
