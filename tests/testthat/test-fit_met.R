data.wheat.preds <- ASRtriala::pheno.wheat.preds
data.wheat.preds.new <- data.wheat.preds
data.wheat.preds.new <- data.wheat.preds.new[data.wheat.preds.new$location %in%
                                               c("Alliance", "Clay_Center"), ]
data.wheat.preds.new1 <- data.wheat.preds
data.wheat.preds.new1 <- data.wheat.preds.new1[data.wheat.preds.new1$location %in%
                                               c("Alliance", "Clay_Center", "Grant_D", "Lincoln", "Lincoln_IM", "McCook"), ]
data.wheat.preds.new2 <- data.wheat.preds
data.wheat.preds.new2$gen <- as.factor("gen")
data.wheat.preds.new2$location <- as.factor("trial")
################################################
test_that("fit.met simple call", {
  expect_no_error(
    fit.met(data = data.wheat.preds, trial = "location",
            gen = "gen", resp = "predicted.value", weight = NULL,
            type.gen = "random", type.trial = "fixed",
            vc.model = "diag")
    )
  expect_no_error(
    fit.met(data = data.wheat.preds, trial = "location",
            gen = "gen", resp = "predicted.value", weight = "weight",
            type.gen = "random", type.trial = "fixed",
            vc.model = "corv")
    )
  expect_no_error(
    fit.met(data = data.wheat.preds, trial = "location",
            gen = "gen", resp = "predicted.value", weight = "weight",
            type.gen = "random", type.trial = "fixed", vc.model = "corh")
    )
  expect_no_error(
    fit.met(data = data.wheat.preds, trial = "location",
            gen = "gen", resp = "predicted.value", weight = "weight",
            type.gen = "random", type.trial = "fixed", vc.model = "corgh")
    )
  expect_no_error(
    fit.met(data = data.wheat.preds, trial = "location",
            gen = "gen", resp = "predicted.value", weight = "weight",
            type.gen = "fixed", type.trial = "fixed", vc.model = "fa4")
    )
  expect_no_error(
    fit.met(data = data.wheat.preds, trial = "location",
            gen = "gen", resp = "predicted.value", weight = "weight",
            type.gen = "random", type.trial = "fixed", vc.model = "fa5")
    )
  expect_no_error(
    fit.met(data = data.wheat.preds, trial = "location",
            gen = "gen", resp = "predicted.value", weight = "weight",
            type.gen = "fixed", type.trial = "random", vc.model = "fa6")
    )
  expect_no_error(
    fit.met(data = data.wheat.preds, trial = "location",
            gen = "gen", resp = "predicted.value", weight = "weight",
            type.gen = "random", type.trial = "random", vc.model = "fa7")
    )
  expect_no_error(
    fit.met(data = data.wheat.preds, trial = "location",
            gen = "gen", resp = "predicted.value", weight = "weight",
            type.gen = "random", type.trial = "random", vc.model = "fa8")
    )
  expect_no_error(
    fit.met(data = data.wheat.preds, trial = "location",
            gen = "gen", resp = "predicted.value", weight = "weight",
            type.gen = "random", type.trial = "random", vc.model = "fa9")
    )
  expect_no_error(
    fit.met(data = data.wheat.preds, trial = "location",
            gen = "gen", resp = "predicted.value", weight = "weight",
            type.gen = "random", type.trial = "random", vc.model = "fa10")
    )
  expect_no_error(
    fit.met(data = data.wheat.preds.new, trial = "location",
            gen = "gen", resp = "predicted.value", weight = "weight",
            type.gen = "random", type.trial = "random",
            vc.model = "fa1")
    )
  expect_no_error(
    fit.met(data = data.wheat.preds.new, trial = "location",
            gen = "gen", resp = "predicted.value", weight = "weight",
            type.gen = "random", type.trial = "random",
            vc.model = "fa2")
    )
  expect_no_error(
    fit.met(data = data.wheat.preds.new1, trial = "location",
            gen = "gen", resp = "predicted.value", weight = "weight",
            type.gen = "random", type.trial = "random",
            vc.model = "fa3")
    )
})
####################################
test_that("test traps on fit.met", {
  expect_error(
    met.model.fa4 <- fit.met(data = as.matrix(data.wheat.preds), trial = "location",
                             gen = "gen", resp = "predicted.value", weight = "weight",
                             type.gen = "random", type.trial = "fixed", vc.model = "fa4")
  )
  expect_error(
    met.model.fa4 <- fit.met(data = data.wheat.preds, trial = "",
                             gen = "gen", resp = "predicted.value", weight = "weight",
                             type.gen = "random", type.trial = "fixed", vc.model = "fa4")
  )
  expect_error(
    met.model.fa4 <- fit.met(data = data.wheat.preds.new2, trial = "location",
                             gen = "gen", resp = "predicted.value", weight = "weight",
                             type.gen = "random", type.trial = "fixed", vc.model = "fa4")
  )
  expect_error(
    met.model.fa4 <- fit.met(data = data.wheat.preds, trial = "location",
                             gen = "", resp = "predicted.value", weight = "weight",
                             type.gen = "random", type.trial = "fixed", vc.model = "fa4")
  )
  expect_error(
    met.model.fa4 <- fit.met(data = data.wheat.preds.new2, trial = "location",
                             gen = "gen", resp = "predicted.value", weight = "weight",
                             type.gen = "random", type.trial = "fixed", vc.model = "fa4")
  )
  expect_error(
    met.model.fa4 <- fit.met(data = data.wheat.preds, trial = "location",
                             gen = "gen", resp = "", weight = "weight",
                             type.gen = "random", type.trial = "fixed", vc.model = "fa4")
  )
  expect_error(
    met.model.fa4 <- fit.met(data = data.wheat.preds, trial = "location",
                             gen = "gen", resp = "predicted.value", weight = "",
                             type.gen = "random", type.trial = "fixed", vc.model = "fa4")
  )
  expect_error(
    met.model.fa4 <- fit.met(data = data.wheat.preds, trial = "location",
                             gen = "gen", resp = "predicted.value", weight = "weight",
                             type.gen = "", type.trial = "fixed", vc.model = "fa4")
  )
  expect_error(
    met.model.fa4 <- fit.met(data = data.wheat.preds, trial = "location",
                             gen = "gen", resp = "predicted.value", weight = "weight",
                             type.gen = "random", type.trial = "", vc.model = "fa4")
  )
  expect_error(
    met.model.fa4 <- fit.met(data = data.wheat.preds, trial = "location",
                             gen = "gen", resp = "predicted.value", weight = "weight",
                             type.gen = "random", type.trial = "fixed", vc.model = "")
  )
})
#################################
test_that("outputs on fit.met", {
  met.model.fa4 <- fit.met(data = data.wheat.preds, trial = "location",
                           gen = "gen", resp = "predicted.value", weight = "weight",
                           type.gen = "random", type.trial = "fixed", vc.model = "fa4")
  expect_type(
    met.model.fa4,
    "list"
  )
  expect_equal(
    class(met.model.fa4$vcov.g),
    c("matrix", "array")
  )
  expect_equal(
    dim(met.model.fa4$vcov.g),
    c(8, 8)
  )
  expect_equal(
    class(met.model.fa4$corr.g),
    c("matrix", "array")
  )
  expect_equal(
    dim(met.model.fa4$corr.g),
    c(8, 8)
  )
  expect_equal(
    class(met.model.fa4$gof.stats),
    "data.frame"
  )
  expect_equal(
    dim(met.model.fa4$gof.stats),
    c(1, 4)
  )
  expect_equal(
    class(met.model.fa4$predictions),
    "data.frame"
  )
  expect_equal(
    dim(met.model.fa4$predictions),
    c(2184, 6)
  )
  expect_equal(
    class(met.model.fa4$fa.loadings),
    c("matrix", "array")
  )
  expect_equal(
    dim(met.model.fa4$fa.loadings),
    c(8, 4)
  )
})
