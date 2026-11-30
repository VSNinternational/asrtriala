data.wheat.preds <- ASRtriala::pheno.wheat.preds
met.model.fa4 <- fit.met(
  data = data.wheat.preds, trial = "location",
  gen = "gen", resp = "predicted.value", weight = "weight",
  type.gen = "random", type.trial = "fixed", vc.model = "fa4")
#####################################
test_that("fa.summary simple call", {
  expect_no_error(
    fa.summary(
      mod.met = met.model.fa4, gen.id = "Freeman",
      factor.loading = 1, type.resp = "blup", type.plot = "regression.plot",
      rotation = "svd", trend = "coefficient")
    )
  expect_no_error(
    fa.summary(
      mod.met = met.model.fa4, gen.id = "Freeman",
      factor.loading = 1, type.resp = "prediction", type.plot = "added.plot",
      rotation = "none", trend = "regression", center.y.axis = FALSE, trial.label = FALSE)
  )
  expect_no_error(
    fa.summary(
      mod.met = met.model.fa4, gen.id = "Freeman",
      factor.loading = 1, type.resp = "prediction", type.plot = "added.plot",
      rotation = "varimax", trend = "regression", center.y.axis = TRUE, trial.label = TRUE)
  )
})
######################################
test_that("test traps on fa.summary", {
  expect_error(
    fa.summary(
      mod.met = as.matrix(met.model.fa4), gen.id = "Freeman",
      factor.loading = 1, type.resp = "blup", type.plot = "regression.plot",
      rotation = "svd", trend = "coefficient")
    )
  expect_error(
    fa.summary(
      mod.met = met.model.fa4, gen.id = 1,
      factor.loading = 1, type.resp = "blup", type.plot = "regression.plot",
      rotation = "svd", trend = "coefficient")
    )
  expect_error(
    fa.summary(
      mod.met = met.model.fa4, gen.id = "Freeman",
      factor.loading = "", type.resp = "blup", type.plot = "regression.plot",
      rotation = "svd", trend = "coefficient")
    )
  expect_error(
    fa.summary(
      mod.met = met.model.fa4, gen.id = "Freeman",
      factor.loading = 100, type.resp = "blup", type.plot = "regression.plot",
      rotation = "svd", trend = "coefficient")
  )
  expect_error(
    fa.summary(
      mod.met = met.model.fa4, gen.id = "Freeman",
      factor.loading = 1, type.resp = "", type.plot = "regression.plot",
      rotation = "svd", trend = "coefficient")
    )
  expect_error(
    fa.summary(
      mod.met = met.model.fa4, gen.id = "Freeman",
      factor.loading = 1, type.resp = "blup", type.plot = "",
      rotation = "svd", trend = "coefficient")
    )
  expect_error(
    fa.summary(
      mod.met = met.model.fa4, gen.id = "Freeman",
      factor.loading = 1, type.resp = "blup", type.plot = "regression.plot",
      rotation = "", trend = "coefficient")
    )
  expect_error(
    fa.summary(
      mod.met = met.model.fa4, gen.id = "Freeman",
      factor.loading = 1, type.resp = "blup", type.plot = "regression.plot",
      rotation = "svd", trend = "")
    )
})
####################################
fa.extras <- fa.summary(
  mod.met = met.model.fa4, gen.id = "Freeman",
  factor.loading = 1, type.resp = "blup", type.plot = "regression.plot",
  rotation = "svd", trend = "coefficient")
test_that("outputs on fa.summary", {
  expect_type(
    fa.extras,
    "list"
  )
  expect_equal(
    class(fa.extras$cum.var.trial.rot),
    c("matrix", "array")
  )
  expect_equal(
    dim(fa.extras$cum.var.trial.rot),
    c(8, 5)
  )
  expect_equal(
    class(fa.extras$cum.var.rot),
    c("matrix", "array")
  )
  expect_equal(
    dim(fa.extras$cum.var.rot),
    c(4, 2)
  )
  expect_equal(
    class(fa.extras$cum.var.trial),
    c("matrix", "array")
  )
  expect_equal(
    dim(fa.extras$cum.var.trial),
    c(8, 5)
  )
  expect_equal(
    class(fa.extras$cum.var),
    c("matrix", "array")
  )
  expect_equal(
    dim(fa.extras$cum.var),
    c(4, 2)
  )
  expect_equal(
    class(fa.extras$fa.loadings.rot),
    c("matrix", "array")
  )
  expect_equal(
    dim(fa.extras$fa.loadings.rot),
    c(8, 4)
  )
  expect_equal(
    class(fa.extras$fa.loadings),
    c("matrix", "array")
  )
  expect_equal(
    dim(fa.extras$fa.loadings),
    c(8, 4)
  )
  expect_equal(
    class(fa.extras$comp.gen.rot),
    "data.frame"
  )
  expect_equal(
    dim(fa.extras$comp.gen.rot),
    c(4, 3)
  )
  expect_equal(
    class(fa.extras$comp.gen.rot),
    "data.frame"
  )
  expect_equal(
    dim(fa.extras$comp.gen),
    c(4, 3)
  )
  expect_equal(
    class(fa.extras$fa.gen),
    "data.frame"
  )
  expect_equal(
    dim(fa.extras$fa.gen),
    c(8, 6)
  )
  expect_equal(
    class(fa.extras$fa.plot),
    c("gg", "ggplot")
  )
})
