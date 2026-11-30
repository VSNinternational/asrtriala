st.data <- pheno.wheat[pheno.wheat$location == "Alliance", ]
st.data$cov1 <- st.data$yield * round(rnorm(length(st.data$yield), mean = 0, sd = 0.5),2)
st.data$cov2 <- st.data$yield * round(rnorm(length(st.data$yield), mean = 0, sd = 1),2)
st.data.new <- st.data
st.data.new2 <- st.data
st.data.new3 <- st.data
st.data.new$rep <- as.factor(1)
st.data.new$ibk <- as.factor(1)
st.data.new$row <- as.factor(1)
st.data.new$col <- as.factor(2)
st.data.new$check <- as.factor(3)
st.data.new2$gen <- as.factor("gen")
st.data.new3$yield <- 70
model.setup <- ASRtriala::model.setup
st.data <- st.data[order(st.data$row, st.data$col), ]
specs.single <- model.setup[model.setup$add.rep == TRUE &
                            model.setup$trend.row == "none" &
                            model.setup$trend.col == "none" &
                            model.setup$add.nugget == FALSE, ]
testthat::expect_warning(
  models.stats <- select.single(data = st.data, gen = "gen", check = "check",
                              rep = "rep", ibk = "ibk", row = "row", col = "col",
                              resp = "yield", type.gen = "random",
                              data.model = specs.single, threshold = 2, criteria = "h2.pev")
  )
#####################################
test_that("fit.single simple call", {
  expect_error(
    fit.single(
      data = st.data.new3, gen = "gen", check = NULL, resp = "yield")
  )
  expect_no_error(
    fit.single(
      data = st.data, gen = "gen", check = NULL,
      rep = "rep", ibk = "ibk", row = "row",
      col = "col", resp = "yield",
      type.gen = "random", type.rep = "fixed",
      add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
      trend.row = "none", trend.col = "none", add.nugget = FALSE,
      type.residual = "indep")
  )
  expect_no_error(
    fit.single(
      data = st.data, gen = "gen", check = "check",
      rep = "rep", ibk = "ibk", row = "row",
      col = "col", resp = "yield",
      type.gen = "fixed", type.rep = "fixed",
      add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
      trend.row = "none", trend.col = "none", add.nugget = FALSE,
      type.residual = "indep")
  )
  expect_no_error(
    fit.single(
      data = st.data, gen = "gen", check = "check",
      rep = "rep", ibk = "ibk", row = "row",
      col = "col", resp = "yield",
      type.gen = "fixed", type.rep = "random",
      add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
      trend.row = "linear", trend.col = "linear", add.nugget = FALSE,
      type.residual = "ar1.rowcol", fix.vc = TRUE)
  )
  expect_no_error(
    fit.single(
      data = st.data, gen = "gen", check = "check",
      rep = "rep", ibk = "ibk", row = "row",
      col = "col", resp = "yield",
      type.gen = "random", type.rep = "random",
      add.rep = TRUE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
      trend.row = "quadratic", trend.col = "quadratic", add.nugget = FALSE,
      type.residual = "ar1.rowcol")
  )
  expect_no_error(
    fit.single(
      data = st.data, gen = "gen", check = "check",
      rep = "rep", ibk = "ibk", row = "row",
      col = "col", cov1 = "cov1", cov2 = "cov2", resp = "yield",
      type.gen = "random", type.rep = "fixed",
      add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
      trend.row = "spline", trend.col = "spline", add.nugget = TRUE,
      type.residual = "ar1.rowcol", fix.vc = TRUE)
  )
  expect_no_error(
    fit.single(
      data = st.data, gen = "gen", resp = "yield", data.model = model.setup[1,])
  )
  expect_no_error(
    fit.single(
      data = st.data, data.model = models.stats$gof.stats[4, ],
      threshold = 3.5)
  )
})
######################################################
test_that("test traps on fit.single", {
  expect_error(
    mm1 <- fit.single(
      data = as.matrix(st.data), gen = "gen", check = "check",
      rep = NULL, ibk = "ibk", row = "row",
      col = "col", resp = "yield",
      type.gen = "random", type.rep = "fixed",
      add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
      trend.row = "none", trend.col = "none", add.nugget = FALSE,
      type.residual = "indep")
  )
  expect_error(
    mm1 <- fit.single(
      data = st.data, gen = "", check = "check",
      rep = NULL, ibk = "ibk", row = "row",
      col = "col", resp = "yield",
      type.gen = "random", type.rep = "fixed",
      add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
      trend.row = "none", trend.col = "none", add.nugget = FALSE,
      type.residual = "indep")
  )
  expect_error(
    mm1 <- fit.single(
      data = st.data.new2, gen = "gen", check = "check",
      rep = NULL, ibk = "ibk", row = "row",
      col = "col", resp = "yield",
      type.gen = "random", type.rep = "fixed",
      add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
      trend.row = "none", trend.col = "none", add.nugget = FALSE,
      type.residual = "indep")
  )
  expect_error(
    mm1 <- fit.single(
      data = st.data.new2, gen = "gen", check = NULL,
      rep = NULL, ibk = "ibk", row = "row",
      col = "col", resp = "yield",
      type.gen = "random", type.rep = "fixed",
      add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
      trend.row = "none", trend.col = "none", add.nugget = FALSE,
      type.residual = "indep")
  )
  expect_error(
    mm1 <- fit.single(
      data = st.data, gen = "gen", check = "",
      rep = NULL, ibk = "ibk", row = "row",
      col = "col", resp = "yield",
      type.gen = "random", type.rep = "fixed",
      add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
      trend.row = "none", trend.col = "none", add.nugget = FALSE,
      type.residual = "indep")
  )
  expect_error(
    mm1 <- fit.single(
      data = st.data.new, gen = "gen", check = "check",
      rep = NULL, ibk = NULL, row = NULL,
      col = NULL, resp = "yield",
      type.gen = "random", type.rep = "fixed",
      add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
      trend.row = "none", trend.col = "none", add.nugget = FALSE,
      type.residual = "indep")
  )
  expect_error(
    mm1 <- fit.single(
      data = st.data, gen = "gen", check = "check",
      rep = "", ibk = "ibk", row = "row",
      col = "col", resp = "yield",
      type.gen = "random", type.rep = "fixed",
      add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
      trend.row = "none", trend.col = "none", add.nugget = FALSE,
      type.residual = "indep")
  )
  expect_error(
    mm1 <- fit.single(
      data = st.data, gen = "gen", check = "check",
      rep = NULL, ibk = "ibk", row = "row",
      col = "col", resp = "yield",
      type.gen = "random", type.rep = "fixed",
      add.rep = TRUE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
      trend.row = "none", trend.col = "none", add.nugget = FALSE,
      type.residual = "indep")
  )
  expect_error(
    mm1 <- fit.single(
      data = st.data.new, gen = "gen", check = NULL,
      rep = "rep", ibk = NULL, row = NULL,
      col = NULL, resp = "yield",
      type.gen = "random", type.rep = "fixed",
      add.rep = TRUE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
      trend.row = "none", trend.col = "none", add.nugget = FALSE,
      type.residual = "indep")
  )
  expect_error(
    mm1 <- fit.single(
      data = st.data, gen = "gen", check = "check",
      rep = NULL, ibk = "", row = "row",
      col = "col", resp = "yield",
      type.gen = "random", type.rep = "fixed",
      add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
      trend.row = "none", trend.col = "none", add.nugget = FALSE,
      type.residual = "indep")
  )
  expect_error(
    mm1 <- fit.single(
      data = st.data, gen = "gen", check = "check",
      rep = NULL, ibk = NULL, row = "row",
      col = "col", resp = "yield",
      type.gen = "random", type.rep = "fixed",
      add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
      trend.row = "none", trend.col = "none", add.nugget = FALSE,
      type.residual = "indep")
  )
  expect_error(
    mm1 <- fit.single(
      data = st.data.new, gen = "gen", check = NULL,
      rep = NULL, ibk = "ibk", row = NULL,
      col = NULL, resp = "yield",
      type.gen = "random", type.rep = "fixed",
      add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
      trend.row = "none", trend.col = "none", add.nugget = FALSE,
      type.residual = "indep")
  )
  expect_error(
    mm1 <- fit.single(
      data = st.data, gen = "gen", check = "check",
      rep = NULL, ibk = "ibk", row = "",
      col = "col", resp = "yield",
      type.gen = "random", type.rep = "fixed",
      add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
      trend.row = "none", trend.col = "none", add.nugget = FALSE,
      type.residual = "indep")
  )
  expect_error(
    mm1 <- fit.single(
      data = st.data, gen = "gen", check = "check",
      rep = NULL, ibk = "ibk", row = NULL,
      col = "col", resp = "yield",
      type.gen = "random", type.rep = "fixed",
      add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
      trend.row = "none", trend.col = "none", add.nugget = FALSE,
      type.residual = "indep")
  )
  expect_error(
    mm1 <- fit.single(
      data = st.data.new, gen = "gen", check = NULL,
      rep = NULL, ibk = NULL, row = "row",
      col = NULL, resp = "yield",
      type.gen = "random", type.rep = "fixed",
      add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
      trend.row = "none", trend.col = "none", add.nugget = FALSE,
      type.residual = "indep")
  )
  expect_error(
    mm1 <- fit.single(
      data = st.data, gen = "gen", check = "check",
      rep = NULL, ibk = "ibk", row = "row",
      col = "", resp = "yield",
      type.gen = "random", type.rep = "fixed",
      add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
      trend.row = "none", trend.col = "none", add.nugget = FALSE,
      type.residual = "indep")
  )
  expect_error(
    mm1 <- fit.single(
      data = st.data, gen = "gen", check = "check",
      rep = NULL, ibk = "ibk", row = "row",
      col = NULL, resp = "yield",
      type.gen = "random", type.rep = "fixed",
      add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
      trend.row = "none", trend.col = "none", add.nugget = FALSE,
      type.residual = "indep")
  )
  expect_error(
    mm1 <- fit.single(
      data = st.data.new, gen = "gen", check = NULL,
      rep = NULL, ibk = NULL, row = NULL,
      col = "col", resp = "yield",
      type.gen = "random", type.rep = "fixed",
      add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
      trend.row = "none", trend.col = "none", add.nugget = FALSE,
      type.residual = "indep")
  )
  expect_error(
    mm1 <- fit.single(
      data = st.data, gen = "gen", check = "check",
      rep = NULL, ibk = "ibk", row = "row",
      col = "col", resp = "yield", cov1 = "", cov2 = "",
      type.gen = "random", type.rep = "fixed",
      add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
      trend.row = "none", trend.col = "none", add.nugget = FALSE,
      type.residual = "indep")
  )
  expect_error(
    mm1 <- fit.single(
      data = st.data, gen = "gen", check = "check",
      rep = NULL, ibk = "ibk", row = "row",
      col = "col", resp = "",
      type.gen = "random", type.rep = "fixed",
      add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
      trend.row = "none", trend.col = "none", add.nugget = FALSE,
      type.residual = "indep")
  )
  expect_error(
    mm1 <- fit.single(
      data = st.data, gen = "gen", check = "check",
      rep = NULL, ibk = "ibk", row = "row",
      col = "col", resp = NULL,
      type.gen = "random", type.rep = "fixed",
      add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
      trend.row = "none", trend.col = "none", add.nugget = FALSE,
      type.residual = "indep")
  )
  expect_error(
    mm1 <- fit.single(
      data = st.data, gen = "gen", check = "check",
      rep = NULL, ibk = "ibk", row = "row",
      col = "col", resp = "yield",
      type.gen = "", type.rep = "fixed",
      add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
      trend.row = "none", trend.col = "none", add.nugget = FALSE,
      type.residual = "indep")
  )
  expect_error(
    mm1 <- fit.single(
      data = st.data, gen = "gen", check = "check",
      rep = NULL, ibk = "ibk", row = "row",
      col = "col", resp = "yield",
      type.gen = "random", type.rep = "",
      add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
      trend.row = "none", trend.col = "none", add.nugget = FALSE,
      type.residual = "indep")
  )
  expect_error(
    mm1 <- fit.single(
      data = st.data, gen = "gen", check = "check",
      rep = NULL, ibk = "ibk", row = "row",
      col = "col", resp = "yield",
      type.gen = "random", type.rep = "fixed",
      add.rep = "", add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
      trend.row = "none", trend.col = "none", add.nugget = FALSE,
      type.residual = "indep")
  )
  expect_error(
    mm1 <- fit.single(
      data = st.data, gen = "gen", check = "check",
      rep = NULL, ibk = "ibk", row = "row",
      col = "col", resp = "yield",
      type.gen = "random", type.rep = "fixed",
      add.rep = FALSE, add.ibk = "", add.row = TRUE, add.col = TRUE,
      trend.row = "none", trend.col = "none", add.nugget = FALSE,
      type.residual = "indep")
  )
  expect_error(
    mm1 <- fit.single(
      data = st.data, gen = "gen", check = "check",
      rep = NULL, ibk = "ibk", row = "row",
      col = "col", resp = "yield",
      type.gen = "random", type.rep = "fixed",
      add.rep = FALSE, add.ibk = TRUE, add.row = "", add.col = TRUE,
      trend.row = "none", trend.col = "none", add.nugget = FALSE,
      type.residual = "indep")
  )
  expect_error(
    mm1 <- fit.single(
      data = st.data, gen = "gen", check = "check",
      rep = NULL, ibk = "ibk", row = "row",
      col = "col", resp = "yield",
      type.gen = "random", type.rep = "fixed",
      add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = "",
      trend.row = "none", trend.col = "none", add.nugget = FALSE,
      type.residual = "indep")
  )
  expect_error(
    mm1 <- fit.single(
      data = st.data, gen = "gen", check = "check",
      rep = NULL, ibk = "ibk", row = "row",
      col = "col", resp = "yield",
      type.gen = "random", type.rep = "fixed",
      add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
      trend.row = "", trend.col = "none", add.nugget = FALSE,
      type.residual = "indep")
  )
  expect_error(
    mm1 <- fit.single(
      data = st.data, gen = "gen", check = "check",
      rep = NULL, ibk = "ibk", row = "row",
      col = "col", resp = "yield",
      type.gen = "random", type.rep = "fixed",
      add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
      trend.row = "none", trend.col = "", add.nugget = FALSE,
      type.residual = "indep")
  )
  expect_error(
    mm1 <- fit.single(
      data = st.data, gen = "gen", check = "check",
      rep = NULL, ibk = "ibk", row = "row",
      col = "col", resp = "yield",
      type.gen = "random", type.rep = "fixed",
      add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
      trend.row = "none", trend.col = "none", add.nugget = "",
      type.residual = "indep")
  )
  expect_error(
    mm1 <- fit.single(
      data = st.data, gen = "gen", check = "check",
      rep = NULL, ibk = "ibk", row = "row",
      col = "col", resp = "yield",
      type.gen = "random", type.rep = "fixed",
      add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
      trend.row = "none", trend.col = "none", add.nugget = FALSE,
      type.residual = "")
  )
  expect_error(
    mm1 <- fit.single(
      data = st.data, gen = "gen", check = "check",
      rep = NULL, ibk = "ibk", row = "row",
      col = "col", resp = "yield",
      type.gen = "random", type.rep = "fixed",
      add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
      trend.row = "none", trend.col = "none", add.nugget = FALSE,
      type.residual = "indep", data.model = st.data)
  )
  expect_error(
    mm1 <- fit.single(
      data = st.data, gen = "gen", check = "check",
      rep = NULL, ibk = "ibk", row = "row",
      col = "col", resp = "yield",
      type.gen = "random", type.rep = "fixed",
      add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
      trend.row = "none", trend.col = "none", add.nugget = FALSE,
      type.residual = "indep", data.model = model.setup[1,1:8])
  )
  expect_error(
    mm1 <- fit.single(
      data = st.data, gen = "gen", check = "check",
      rep = NULL, ibk = "ibk", row = "row",
      col = "col", resp = "yield",
      type.gen = "random", type.rep = "fixed",
      add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
      trend.row = "none", trend.col = "none", add.nugget = FALSE,
      type.residual = "indep", threshold = "")
  )
})
####################################
mT1 <- fit.single(
  data = st.data, gen = "gen", check = "check",
  rep = NULL, ibk = "ibk", row = "row",
  col = "col", resp = "yield",
  type.gen = "random", type.rep = "fixed",
  add.rep = FALSE, add.ibk = TRUE, add.row = TRUE, add.col = TRUE,
  trend.row = "none", trend.col = "none", add.nugget = FALSE,
  type.residual = "indep")
test_that("outputs on fit.single", {
  expect_type(
    mT1,
    "list"
  )
  expect_equal(
    class(
      mT1$predictions),
    c("asreml.predict","data.frame")
  )
  expect_equal(
    dim(
      mT1$predictions),
    c(273, 6)
  )
  expect_equal(
    mT1$gof.stats[1,"n.vc"],
    5
  )
  expect_equal(
    class(
      mT1$gof.stats),
    "data.frame"
  )
  expect_equal(
    dim(
      mT1$gof.stats),
    c(1, 8)
  )
  expect_equal(
    class(
      mT1$aov),
    c("wald", "data.frame")
  )
  expect_equal(
    dim(
      mT1$aov),
    c(2, 4)
  )
})
