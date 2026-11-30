data.wheat.preds <- ASRtriala::pheno.wheat.preds
met.model.fa4 <- fit.met(
  data = data.wheat.preds, trial = "location",
  gen = "gen", resp = "predicted.value", weight = "weight",
  type.gen = "random", type.trial = "fixed", vc.model = "fa4")
####################################
test_that("stability simple call", {
  expect_no_error(
    stability(
      data = met.model.fa4$predictions,
      trial = "location", gen = "gen", resp = "predicted.value",
      method = "static", best = "min", plot = TRUE, top = TRUE,
      bottom = TRUE, percentage = 2, controls = c("Camelot", "Freeman", "GOODSTREAK"))
    )
  expect_no_error(
    stability(
      data = met.model.fa4$predictions,
      trial = "location", gen = "gen", resp = "predicted.value",
      method = "superiority", best = "min", plot = TRUE, top = TRUE,
      bottom = TRUE, percentage = 2)
  )
  expect_no_error(
    stability(
      data = met.model.fa4$predictions,
      trial = "location", gen = "gen", resp = "predicted.value",
      method = "wricke", best = "min", plot = TRUE, top = TRUE,
      bottom = TRUE, percentage = 2)
  )
  expect_no_error(
    stability(
      data = met.model.fa4$predictions,
      trial = "location", gen = "gen", resp = "predicted.value",
      method = "rank", best = "min", plot = TRUE, top = TRUE,
      bottom = TRUE, percentage = 2)
  )
})
######################################
test_that("test traps on stability", {
  expect_error(
    stability(
      data = as.matrix(met.model.fa4$predictions),
      trial = "location", gen = "gen", resp = "predicted.value",
      method = "static", best = "min", plot = TRUE, top = TRUE,
      bottom = TRUE, percentage = 2)
    )
  expect_error(
    stability(
      data = met.model.fa4$predictions,
      trial = "", gen = "gen", resp = "predicted.value",
      method = "static", best = "min", plot = TRUE, top = TRUE,
      bottom = TRUE, percentage = 2)
    )
  expect_error(
    stability(
      data = met.model.fa4$predictions,
      trial = "location", gen = "", resp = "predicted.value",
      method = "static", best = "min", plot = TRUE, top = TRUE,
      bottom = TRUE, percentage = 2)
    )
  expect_error(
    stability(
      data = met.model.fa4$predictions,
      trial = "location", gen = "gen", resp = "",
      method = "static", best = "min", plot = TRUE, top = TRUE,
      bottom = TRUE, percentage = 2)
    )
  expect_error(
    stability(
      data = met.model.fa4$predictions,
      trial = "location", gen = "gen", resp = "predicted.value",
      method = "", best = "min", plot = TRUE, top = TRUE,
      bottom = TRUE, percentage = 2)
    )
  expect_error(
    stability(
      data = met.model.fa4$predictions,
      trial = "location", gen = "gen", resp = "predicted.value",
      method = "static", best = "", plot = TRUE, top = TRUE,
      bottom = TRUE, percentage = 2)
    )
  expect_error(
    stability(
      data = met.model.fa4$predictions,
      trial = "location", gen = "gen", resp = "predicted.value",
      method = "static", best = "min", plot = "", top = TRUE,
      bottom = TRUE, percentage = 2)
    )
  expect_error(
    stability(
      data = met.model.fa4$predictions,
      trial = "location", gen = "gen", resp = "predicted.value",
      method = "static", best = "min", plot = TRUE, top = "",
      bottom = TRUE, percentage = 2)
    )
  expect_error(
    stability(
      data = met.model.fa4$predictions,
      trial = "location", gen = "gen", resp = "predicted.value",
      method = "static", best = "min", plot = TRUE, top = TRUE,
      bottom = "", percentage = 2)
    )
  expect_error(
    stability(
      data = met.model.fa4$predictions,
      trial = "location", gen = "gen", resp = "predicted.value",
      method = "static", best = "min", plot = TRUE, top = TRUE,
      bottom = TRUE, percentage = "")
    )
})
######################################
test_that("outputs on stability", {
  expect_type(
    stability(
      data = met.model.fa4$predictions,
      trial = "location", gen = "gen", resp = "predicted.value",
      method = "static", best = "min", plot = TRUE, top = TRUE,
      bottom = TRUE, percentage = 2),
    "list"
  )
  expect_equal(
    class(stability(
      data = met.model.fa4$predictions,
      trial = "location", gen = "gen", resp = "predicted.value",
      method = "static", best = "min", plot = TRUE, top = TRUE,
      bottom = TRUE, percentage = 2)$stats),
    "data.frame"
  )
  expect_equal(
    class(stability(
      data = met.model.fa4$predictions,
      trial = "location", gen = "gen", resp = "predicted.value",
      method = "static", best = "min", plot = TRUE, top = TRUE,
      bottom = TRUE, percentage = 2)$plot$static),
    c("gg", "ggplot")
  )
})
