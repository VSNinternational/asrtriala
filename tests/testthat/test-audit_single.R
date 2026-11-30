st.data <- pheno.wheat[pheno.wheat$location == "Alliance", ]
st.data$cov1 <- st.data$yield * round(rnorm(length(st.data$yield), mean = 0, sd = 0.5),2)
st.data$cov2 <- st.data$yield * round(rnorm(length(st.data$yield), mean = 0, sd = 1),2)
st.data.new <- st.data
st.data.new$rep <- as.factor(1)
st.data.new$ibk <- as.factor(1)
st.data.new$row <- as.factor(1)
st.data.new$col <- as.factor(2)
#######################################
test_that("audit.single simple call", {
  expect_no_error(
    audit <- audit.single(data = st.data, gen = "gen", check = "check",
                          row = "row", col = "col", ibk = "ibk", rep = "rep",
                          resp = "yield", type.label = "none")
  )
  expect_no_error(
    audit <- audit.single(data = st.data, gen = "gen", check = "check",
                          row = "row", col = "col", ibk = "ibk", rep = "rep",
                          resp = "yield", type.label = "character")
  )
  expect_no_error(
    audit <- audit.single(data = st.data, gen = "gen", check = "check",
                          row = "row", col = "col", ibk = "ibk", rep = "rep",
                          resp = "yield", type.label = "level.number")
  )
  expect_no_error(
    audit <- audit.single(data = st.data.new, gen = "gen", cov1 = "cov1", cov2 = "cov2",
                          check = "check", row = "row", col = "col", ibk = "ibk", rep = "rep",
                          resp = "yield", message = TRUE)
  )
})
#########################################
test_that("test traps on audit.single", {
  expect_error(
    audit <- audit.single(data = as.matrix(st.data), gen = "gen", check = "check",
                          row = "row", col = "col", ibk = "ibk", rep = "rep",
                          resp = "yield", type.label = "none")
  )
  expect_error(
    audit <- audit.single(data = st.data, gen = "", check = "check",
                          row = "row", col = "col", ibk = "ibk", rep = "rep",
                          resp = "yield", type.label = "none")
  )
  expect_error(
    audit <- audit.single(data = st.data, gen = "gen", check = "",
                          row = "row", col = "col", ibk = "ibk", rep = "rep",
                          resp = "yield", type.label = "none")
  )
  expect_error(
    audit <- audit.single(data = st.data, gen = "gen", check = "check",
                          row = "", col = "col", ibk = "ibk", rep = "rep",
                          resp = "yield", type.label = "none")
  )
  expect_error(
    audit <- audit.single(data = st.data, gen = "gen", check = "check",
                          row = "row", col = "", ibk = "ibk", rep = "rep",
                          resp = "yield", type.label = "none")
  )
  expect_error(
    audit <- audit.single(data = st.data, gen = "gen", check = "check",
                          row = "row", col = "col", ibk = "", rep = "rep",
                          resp = "yield", type.label = "none")
  )
  expect_error(
    audit <- audit.single(data = st.data, gen = "gen", check = "check",
                          row = "row", col = "col", ibk = "ibk", rep = "",
                          resp = "yield", type.label = "none")
  )
  expect_error(
    audit <- audit.single(data = st.data, gen = "gen", check = "check",
                          row = "row", col = "col", ibk = "ibk", rep = "rep",
                          resp = "", type.label = "none")
  )
  expect_error(
    audit <- audit.single(data = st.data, gen = "gen", check = "check",
                          row = "row", col = "col", ibk = "ibk", rep = "rep",
                          resp = "yield", type.label = "")
  )
})
######################################
test_that("outputs on audit.single", {
  audit <- audit.single(data = st.data, gen = "gen", check = "check",
                        row = "row", col = "col", ibk = "ibk", rep = "rep",
                        resp = "yield", type.label = "none")
  expect_type(
    audit,
    "list"
  )
  expect_equal(
    class(audit$trial.stats),
    "data.frame"
  )
  expect_equal(
    dim(audit$trial.stats),
    c(1, 7)
  )
  expect_equal(
    class(audit$rep.stats),
    "data.frame"
  )
  expect_equal(
    dim(audit$rep.stats),
    c(2, 8)
  )
  expect_equal(
    class(audit$gen.stats),
    "data.frame"
  )
  expect_equal(
    dim(audit$gen.stats),
    c(273, 8)
  )
  expect_equal(
    class(audit$check.inc),
    "table"
  )
  expect_equal(
    dim(audit$check.inc),
    c(2, 2)
  )
  expect_equal(
    class(audit$gen.inc),
    "table"
  )
  expect_equal(
    dim(audit$gen.inc),
    c(273, 2)
  )
  expect_equal(
    class(audit$trial.plot),
    c("gg", "ggplot")
  )
})
