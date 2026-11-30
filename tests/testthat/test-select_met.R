data.wheat.preds <- ASRtriala::pheno.wheat.preds
test_that("select.met simple call", {
  expect_no_error(
    met.stats <- select.met(
      data = data.wheat.preds, trial = "location", gen = "gen",
      resp = "predicted.value", weight = "weight", type.trial = "fixed",
      vc.models = c("corv", "corh", "fa1", "fa2", "fa3", "fa4"),
      criteria = "AIC")
  )
})
test_that("test traps on select.met", {
  expect_error(
    met.stats <- select.met(
      data = as.matrix(data.wheat.preds), trial = "location", gen = "gen",
      resp = "predicted.value", weight = "weight", type.trial = "fixed",
      vc.models = c("corv", "corh", "fa1", "fa2", "fa3", "fa4"),
      criteria = "AIC")
  )
  expect_error(
    met.stats <- select.met(
      data = data.wheat.preds, trial = "", gen = "gen",
      resp = "predicted.value", weight = "weight", type.trial = "fixed",
      vc.models = c("corv", "corh", "fa1", "fa2", "fa3", "fa4"),
      criteria = "AIC")
  )
  expect_error(
    met.stats <- select.met(
      data = data.wheat.preds, trial = "location", gen = "",
      resp = "predicted.value", weight = "weight", type.trial = "fixed",
      vc.models = c("corv", "corh", "fa1", "fa2", "fa3", "fa4"),
      criteria = "AIC")
  )
  expect_error(
    met.stats <- select.met(
      data = data.wheat.preds, trial = "location", gen = "gen",
      resp = "", weight = "weight", type.trial = "fixed",
      vc.models = c("corv", "corh", "fa1", "fa2", "fa3", "fa4"),
      criteria = "AIC")
  )
  expect_error(
    met.stats <- select.met(
      data = data.wheat.preds, trial = "location", gen = "gen",
      resp = "predicted.value", weight = "", type.trial = "fixed",
      vc.models = c("corv", "corh", "fa1", "fa2", "fa3", "fa4"),
      criteria = "AIC")
  )
  expect_error(
    met.stats <- select.met(
      data = data.wheat.preds, trial = "location", gen = "gen",
      resp = "predicted.value", weight = "weight", type.trial = "",
      vc.models = c("corv", "corh", "fa1", "fa2", "fa3", "fa4"),
      criteria = "AIC")
  )
  expect_error(
    met.stats <- select.met(
      data = data.wheat.preds, trial = "location", gen = "gen",
      resp = "predicted.value", weight = "weight", type.trial = "fixed",
      vc.models = "",
      criteria = "AIC")
  )
  expect_error(
    met.stats <- select.met(
      data = data.wheat.preds, trial = "location", gen = "gen",
      resp = "predicted.value", weight = "weight", type.trial = "fixed",
      vc.models = c("corv", "corh", "fa1", "fa2", "fa3", "fa4"),
      criteria = "")
  )
})
test_that("outputs on select.met", {
  met.stats <- select.met(
    data = data.wheat.preds, trial = "location", gen = "gen",
    resp = "predicted.value", weight = "weight", type.trial = "fixed",
    vc.models = c("corv", "corh", "fa1", "fa2", "fa3", "fa4"),
    criteria = "AIC")
  expect_type(
    met.stats,
    "list"
  )
  expect_equal(
    class(met.stats$warnings),
    "data.frame"
  )
  expect_equal(
    dim(met.stats$warnings),
    c(6, 2)
  )
  expect_equal(
    class(met.stats$gof.stats),
    "data.frame"
  )
  expect_equal(
    dim(met.stats$gof.stats),
    c(6, 5)
  )
  expect_equal(
    met.stats$best.name,
    "fa4"
  )
})
