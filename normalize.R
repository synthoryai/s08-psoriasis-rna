# Normalize two primary sets separately and repeat for the 220-array extension.
options(digits=17)
readtab <- function(p) read.delim(p,colClasses="character",quote="",check.names=FALSE)
ft <- subset(readtab("feature-map.tsv"),included=="1")
stopifnot(nrow(ft)==17, !anyDuplicated(ft$feature_id))
for (phase in c("original","extension")) {
  roster <- readtab(file.path("work",paste0(phase,".tsv")))
  for (series in unique(roster$cohort)) {
    s <- subset(roster,cohort==series)
    cl <- series=="GSE137218"
    stopifnot(nrow(s)==if(cl) 42L else if(phase=="extension") 220L else 108L)
    paths <- file.path("work",s$member)
    fm <- subset(ft,platform==s$platform[1])
    s$day <- vapply(paths,function(path){
      h <- affyio::read.celfile.header(path,info="full")
      stopifnot(nzchar(h$ScanDate))
      if (cl) {
        stopifnot(h$cdfName=="Clariom_D_Human",h[["CEL dimensions"]][["Cols"]]==2680,h[["CEL dimensions"]][["Rows"]]==2572)
      } else stopifnot(h$cdfName=="HG-U133_Plus_2",all(h[["CEL dimensions"]]==1164))
      substr(h$ScanDate,1,10)
    },character(1))
    for (k in if(cl) "day" else c("day","block")) {
      nuisance <- model.matrix(~factor(s$donor)+factor(s[[k]]))
      contrast <- model.matrix(~interaction(s$arm,s$role,drop=TRUE))
      gain <- qr(cbind(nuisance,contrast))$rank - qr(nuisance)$rank
      stopifnot(gain==if(phase=="extension") 6L else 2L)
    }
    if (cl) {
      stopifnot(requireNamespace("pd.clariom.d.human",quietly=TRUE))
      obj <- oligo::read.celfiles(paths,pkgname="pd.clariom.d.human",sampleNames=s$gsm,verbose=FALSE)
      normalized <- oligo::rma(obj,target="core",background=TRUE,normalize=TRUE)
      rm(obj)
    } else {
      stopifnot(requireNamespace("hgu133plus2cdf",quietly=TRUE))
      normalized <- affy::justRMA(filenames=paths,sampleNames=s$gsm,widget=FALSE,cdfname="HG-U133_Plus_2",normalize=TRUE,background=TRUE,bgversion=2,compress=TRUE,verbose=TRUE)
    }
    y <- Biobase::exprs(normalized)
    stopifnot(identical(colnames(y),s$gsm),nrow(y)==if(cl) 138745L else 54675L,
              !anyDuplicated(rownames(y)),all(is.finite(y)),all(fm$feature_id %in% rownames(y)))
    path <- file.path("work",paste0(phase,"-",series,".tsv"))
    write.table(data.frame(gsm=s$gsm,day=s$day,t(y[fm$feature_id,,drop=FALSE]),check.names=FALSE),path,sep="\t",quote=FALSE,row.names=FALSE)
    cat("Rebuilt",path,"\n")
    rm(normalized,y)
    gc()
  }
}
capture.output(sessionInfo(),file="work/R-session.txt")
