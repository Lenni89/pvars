

####################
###  UNIT TESTS  ###
####################
#
# For the exported S3 methods.


test_that("print/summary/toLatex/plot.*() run for single-unit objects and print.*() returns its input invisibly", {
  # prepare data #
  data("PCAP")
  names_k = c("g", "k", "l", "y")  # variable names
  R.data  = ts(PCAP[PCAP$id_i==levels(PCAP$id_i)[1], names_k], start=1960, end=2019, frequency=1)
  
  # create single-unit objects #
  R.vars  = vars::VAR(R.data, p=2, type="const")
  R.svars = svars::id.chol(R.vars)
  R.vecm  = VECM(y=R.data, dim_p=2, dim_r=1, type="Case4")
  R.coint = coint.JO(y=R.data, dim_p=2, type="Case4")
  R.speci = speci.VAR(R.vars, lag_set=2:3, dim_m=0)
  R.rboot = rboot.normality(R.vars, n.boot=5)
  R.pplot = as.pplot(PP=suppressWarnings(plot(PP.system(R.vecm, n.ahead=5))), n.rows=4)  # svars:::plot.svarirf() uses the deprecated ggplot2::aes_()
  R.fevd  = fevd.varx(R.svars, n.ahead=5)
  R.hd    = hd.exact(R.svars)
  
  # check 'varx' #
  expect_output(expect_identical(print(R.vecm), R.vecm), "VAR model")
  expect_output(summary(R.vecm), "Specifications")
  
  # check 'coint' #
  expect_output(expect_identical(print(R.coint), R.coint), "Cointegration Rank")
  expect_output(summary(R.coint), "Specifications")
  expect_s3_class(toLatex(R.coint), "Latex")
  
  # check 'speci' and 'rboot' #
  expect_output(expect_identical(print(R.speci), R.speci), "Optimal")
  expect_output(expect_identical(print(R.rboot), R.rboot), "Test on")
  expect_output(summary(R.rboot))
  
  # check 'pplot' and 'svarfevd' #
  expect_identical(print(R.pplot), R.pplot)
  expect_s3_class(plot(R.pplot), "ggplot")
  expect_s3_class(plot(R.fevd), "ggplot")
  
  # check 'svarhd' #
  expect_output(expect_identical(print(R.hd), R.hd), "Max. deviation")
  expect_s3_class(plot(R.hd), "ggplot")
  expect_s3_class(plot(R.hd, type="areas", dtr=FALSE), "ggplot")
  expect_s3_class(plot(R.hd, type="bars", selection=list(2, 1)), "ggplot")
  expect_s3_class(plot(R.hd, type="steps"), "ggplot")
})


test_that("print/summary/toLatex.*() run for panel and bootstrap objects, print.*() returns its input invisibly, and pcoint.BR() matches pvarx.VEC() in beta", {
  # prepare data #
  data("PCAP")
  names_k = c("g", "k", "l", "y")  # variable names
  names_i = levels(PCAP$id_i)[1:3]  # country names
  L.data  = sapply(names_i, FUN=function(i) 
    ts(PCAP[PCAP$id_i==i, names_k], start=1960, end=2019, frequency=1), simplify=FALSE)
  
  # create panel and bootstrap objects #
  L.vars   = lapply(L.data, FUN=function(x) vars::VAR(x, p=2, type="const"))
  R.pcoint = pcoint.BR(L.data, lags=2, type="Case4")
  L.pvarx  = lapply(0:2, FUN=function(r) pvarx.VEC(L.data, lags=2, dim_r=r, idx_pool=1:4, type="Case4"))  # common cointegrating vectors
  R.pvarx  = L.pvarx[[3]]
  R.pid    = pid.chol(L.vars)
  set.seed(23211)
  R.sboot  = sboot.mb(svars::id.chol(L.vars[[1]]), b.length=1, n.ahead=5, n.boot=5, n.cores=1)
  
  # check 'pvarx' #
  expect_output(expect_identical(print(R.pvarx), R.pvarx), "Panel VAR")
  expect_output(summary(R.pvarx))
  
  # check common cointegrating vectors under r_H0 = r #
  for(r in 0:2){
    for(i in 1:length(names_i)){
      expect_equal(R.pcoint$beta_H0[[i, r+1]], L.pvarx[[r+1]]$L.varx[[i]]$beta)
    }
  }
  
  # check 'pcoint' #
  expect_output(expect_identical(print(R.pcoint), R.pcoint), "Cointegration Rank")
  expect_output(summary(R.pcoint), "Number of iterations:  0")
  expect_s3_class(toLatex(R.pcoint), "Latex")

  # check identical summary of the mean-group cointegrating vectors under r_H0 = 2 #
  out_pvarx  = capture.output(summary(R.pvarx))
  out_pcoint = capture.output(summary(R.pcoint))
  n.rows     = nrow(R.pvarx$beta) + 1  # matrix rows plus column header
  idx_pvarx  = which(out_pvarx  == "Cointegrating vectors: ") + 1:n.rows
  idx_pcoint = which(out_pcoint == "Cointegrating vectors under r_H0 = 2: ") + 1:n.rows
  expect_length(c(idx_pvarx, idx_pcoint), 2*n.rows)  # both headers found once
  expect_identical(out_pcoint[idx_pcoint], out_pvarx[idx_pvarx])
  
  # check 'pid' #
  expect_output(summary(R.pid))
  expect_s3_class(toLatex(R.pid), "Latex")
  
  # check 'sboot2' #
  expect_output(expect_identical(print(R.sboot), R.sboot), "sboot2")
  expect_output(summary(R.sboot, idx_par="A"))
  expect_output(summary(R.sboot, idx_par="B"))
  expect_s3_class(toLatex(R.sboot, idx_par="B"), "Latex")
})
