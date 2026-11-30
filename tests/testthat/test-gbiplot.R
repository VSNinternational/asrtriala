data.wheat.preds <- ASRtriala::pheno.wheat.preds
met.model.fa4 <- fit.met(
  data = data.wheat.preds, trial = "location",
  gen = "gen", resp = "predicted.value", weight = "weight",
  type.gen = "random", type.trial = "fixed", vc.model = "fa4")
met.model.fa4.pred.na <- met.model.fa4$predictions
met.model.fa4.pred.na[met.model.fa4.pred.na$location == "Alliance", "predicted.value"] <- 0
met.model.fa4.pred.na[met.model.fa4.pred.na$location == "Clay_Center", "predicted.value"] <- NA
met.model.fa4.pred.na1 <- met.model.fa4$predictions
met.model.fa4.pred.na1[547, "predicted.value"] <- NA
###################################
test_that("gbiplot simple call", {
  expect_no_error(
    gbiplot(
      data = met.model.fa4$predictions, pcs = c(1, 2),
      vector = "location", unit = "gen", resp = "predicted.value",
      vcov.g = met.model.fa4$vcov.g, scale = FALSE, vector.label = FALSE,
      unit.label = FALSE)
    )
  expect_no_error(
    gbiplot(
      data = met.model.fa4$predictions, pcs = c(1, 2),
      vector = "location", unit = "gen", resp = "predicted.value",
      vcov.g = met.model.fa4$vcov.g, scale = TRUE, vector.label = TRUE,
      unit.label = TRUE)
  )
})
####################################
test_that("test traps on gbiplot", {
  expect_error(
    gbiplot(
      data = met.model.fa4.pred.na, pcs = c(1, 2),
      vector = "location", unit = "gen", resp = "predicted.value",
      vcov.g = met.model.fa4$vcov.g, scale = TRUE, vector.label = TRUE,
      unit.label = TRUE, audit = TRUE, message = TRUE)
  )
  expect_error(
    gbiplot(
      data = met.model.fa4.pred.na1, pcs = c(1, 2),
      vector = "location", unit = "gen", resp = "predicted.value",
      vcov.g = met.model.fa4$vcov.g, scale = TRUE, vector.label = TRUE,
      unit.label = TRUE, message = TRUE, impute.method = NULL)
  )
  expect_error(
    gbiplot(
      data = as.matrix(met.model.fa4$predictions), pcs = c(1, 2),
      vector = "location", unit = "gen", resp = "predicted.value",
      vcov.g = met.model.fa4$vcov.g, scale = FALSE, vector.label = TRUE,
      unit.label = FALSE)
    )
  expect_error(
    gbiplot(
      data = met.model.fa4$predictions, pcs = as.factor(c(1, 2)),
      vector = "location", unit = "gen", resp = "predicted.value",
      vcov.g = met.model.fa4$vcov.g, scale = FALSE, vector.label = TRUE,
      unit.label = FALSE)
  )
  expect_message(
    gbiplot(
      data = met.model.fa4$predictions, pcs = c(1),
      vector = "location", unit = "gen", resp = "predicted.value",
      vcov.g = met.model.fa4$vcov.g, scale = FALSE, vector.label = TRUE,
      unit.label = FALSE)
  )
  expect_error(
    gbiplot(
      data = met.model.fa4$predictions, pcs = c(1, 2),
      vector = "", unit = "gen", resp = "predicted.value",
      vcov.g = met.model.fa4$vcov.g, scale = FALSE, vector.label = TRUE,
      unit.label = FALSE)
  )
  expect_error(
    gbiplot(
      data = met.model.fa4$predictions, pcs = c(1, 2),
      vector = "location", unit = "", resp = "predicted.value",
      vcov.g = met.model.fa4$vcov.g, scale = FALSE, vector.label = TRUE,
      unit.label = FALSE)
  )
  expect_error(
    gbiplot(
      data = met.model.fa4$predictions, pcs = c(1, 2),
      vector = "location", unit = "gen", resp = "",
      vcov.g = met.model.fa4$vcov.g, scale = FALSE, vector.label = TRUE,
      unit.label = FALSE)
  )
  expect_error(
    gbiplot(
      data = met.model.fa4$predictions, pcs = c(1, 2),
      vector = "location", unit = "gen", resp = "predicted.value",
      vcov.g = "", scale = FALSE, vector.label = TRUE,
      unit.label = FALSE)
  )
  expect_error(
    gbiplot(
      data = met.model.fa4$predictions, pcs = c(1, 2),
      vector = "location", unit = "gen", resp = "predicted.value",
      vcov.g = met.model.fa4$vcov.g, scale = "FALSE", vector.label = TRUE,
      unit.label = FALSE)
  )
  expect_error(
    gbiplot(
      data = met.model.fa4$predictions, pcs = c(1, 2),
      vector = "location", unit = "gen", resp = "predicted.value",
      vcov.g = met.model.fa4$vcov.g, scale = FALSE, vector.label = "TRUE",
      unit.label = FALSE)
  )
  expect_error(
    gbiplot(
      data = met.model.fa4$predictions, pcs = c(1, 2),
      vector = "location", unit = "gen", resp = "predicted.value",
      vcov.g = met.model.fa4$vcov.g, scale = FALSE, vector.label = TRUE,
      unit.label = "")
  )
  expect_error(
    gbiplot(
      data = met.model.fa4$predictions, pcs = c(1, 2),
      vector = "location", unit = "gen", resp = "predicted.value",
      vcov.g = met.model.fa4$vcov.g, scale = FALSE, vector.label = TRUE,
      groups = 1)
  )
  ## Expect error because "impute.method" is wrong.
  expect_error(
    gbiplot(
      data = met.model.fa4$predictions, pcs = c(1, 2),
      vector = "location", unit = "gen", resp = "predicted.value",
      vcov.g = met.model.fa4$vcov.g, scale = FALSE, vector.label = TRUE,
      groups = NULL, impute.method = "norm.predict", message = "")
  )
  expect_error(
    gbiplot(
      data = met.model.fa4$predictions, pcs = c(1, 2),
      vector = "location", unit = "gen", resp = "predicted.value",
      vcov.g = met.model.fa4$vcov.g, scale = FALSE, vector.label = TRUE,
      groups = NULL, impute.method = "norm.predict", message = TRUE, audit = "")
  )
  expect_error(
    gbiplot(
      data = met.model.fa4$predictions, pcs = c(1, 2),
      vector = "location", unit = "gen", resp = "predicted.value",
      vcov.g = met.model.fa4$vcov.g, scale = FALSE, vector.label = TRUE,
      groups = NULL, impute.method = "norm.predict", message = TRUE,
      audit = TRUE, unit.label = "", vector.arrow = "")
  )
})
####################################
test_that("outputs on select.met", {
  expect_type(
    gbiplot(
      data = met.model.fa4$predictions, pcs = c(1, 2),
      vector = "location", unit = "gen", resp = "predicted.value",
      vcov.g = met.model.fa4$vcov.g, scale = FALSE, vector.label = TRUE,
      unit.label = FALSE),
    "list"
  )
  expect_equal(
    class(gbiplot(
      data = met.model.fa4$predictions, pcs = c(1, 2),
      vector = "location", unit = "gen", resp = "predicted.value",
      vcov.g = met.model.fa4$vcov.g, scale = FALSE, vector.label = TRUE,
      unit.label = FALSE)$biplot),
    c("gg", "ggplot")
  )
})
