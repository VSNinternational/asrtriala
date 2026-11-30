data.wheat.preds <- ASRtriala::pheno.wheat.preds
data.wheat.preds.new <- data.wheat.preds
data.wheat.preds.new[data.wheat.preds.new$location == "Alliance", "predicted.value"] <- 0
data.wheat.preds.new[data.wheat.preds.new$location == "Clay_Center", "predicted.value"] <- NA
####################################
test_that("audit.met simple call", {
  expect_no_error(
    audit <- audit.met(data = data.wheat.preds, trial = "location",
                       gen = "gen", resp = "predicted.value")
  )
  expect_no_error(
    audit <- audit.met(data = data.wheat.preds.new, trial = "location",
                       gen = "gen", resp = "predicted.value")
  )
})
#####################################
test_that("test traps on audit.met", {
  expect_error(
    audit <- audit.met(data = as.matrix(data.wheat.preds), trial = "location",
                       gen = "gen", resp = "predicted.value")
  )
  expect_error(
    audit <- audit.met(data = data.wheat.preds, trial = "",
                       gen = "gen", resp = "predicted.value")
  )
  expect_error(
    audit <- audit.met(data = data.wheat.preds, trial = "location",
                       gen = "", resp = "predicted.value")
  )
  expect_error(
    audit <- audit.met(data = data.wheat.preds, trial = "location",
                       gen = "gen", resp = "")
  )
})
###################################
test_that("outputs on audit.met", {
  expect_type(
    audit.met(data = data.wheat.preds, trial = "location",
               gen = "gen", resp = "predicted.value"),
    "list"
  )
  expect_equal(
    class(audit.met(data = data.wheat.preds, trial = "location",
              gen = "gen", resp = "predicted.value")$gen.inc.perc),
    c("matrix","array")
  )
  expect_equal(
    dim(audit.met(data = data.wheat.preds, trial = "location",
              gen = "gen", resp = "predicted.value")$gen.inc.perc),
    c(8, 8)
  )
  expect_equal(
    class(audit.met(data = data.wheat.preds, trial = "location",
              gen = "gen", resp = "predicted.value")$gen.inc),
    c("matrix","array")
  )
  expect_equal(
    dim(audit.met(data = data.wheat.preds, trial = "location",
              gen = "gen", resp = "predicted.value")$gen.inc),
    c(8, 8)
  )
  expect_equal(
    class(audit.met(data = data.wheat.preds, trial = "location",
              gen = "gen", resp = "predicted.value")$met.stats),
    "data.frame"
  )
  expect_equal(
    dim(audit.met(data = data.wheat.preds, trial = "location",
              gen = "gen", resp = "predicted.value")$met.stats),
    c(8, 8)
  )
})
