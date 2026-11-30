# Run Rscript src/dependencies.R to install missing packages.
# Run Rscript src/dependencies.R versions to print the current environment.
packages <- c("haven","pbapply","nprobust","splines2","gbm","caret","glmnet",
 "mvtnorm","mgcv","future.apply","ranger","ggplot2","dplyr","tidyr","patchwork")
args <- commandArgs(trailingOnly=TRUE)
if(length(args) && args[1]=="versions") {
 print(sessionInfo())
 print(data.frame(package=packages,version=vapply(packages,function(p)
   if(requireNamespace(p,quietly=TRUE)) as.character(packageVersion(p)) else "not installed",character(1))))
} else {
 missing <- packages[!vapply(packages,requireNamespace,logical(1),quietly=TRUE)]
 if(length(missing)) install.packages(missing,repos="https://cloud.r-project.org")
}
