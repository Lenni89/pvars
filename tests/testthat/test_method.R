

####################
###  UNIT TESTS  ###
####################
#
# For the exported S3 methods.


test_that("hd.exact() rejects reduced-form VAR models and print/plot.svarhd() runs", {
  # VAR and SVAR #
  R.vars = vars::VAR(USA, p=2, type="const")
  R.hd   = hd.exact(svars::id.chol(R.vars))
  
  # check #
  expect_error(hd.exact(R.vars), "orthogonal shocks")
  expect_output(print(R.hd), "Max. deviation")
  expect_s3_class(plot(R.hd), "ggplot")
  expect_s3_class(plot(R.hd, type="areas", dtr=FALSE), "ggplot")
  expect_s3_class(plot(R.hd, type="bars", selection=list(2, 1)), "ggplot")
  expect_s3_class(plot(R.hd, type="steps"), "ggplot")
})


