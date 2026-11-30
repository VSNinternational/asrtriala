st.data <- pheno.wheat[pheno.wheat$location == "Clay_Center", ]
st.data.na <- st.data
st.data.na[1,"col"] <- NA
st.data.na[2,"col"] <- 30
st.data.na[2,"row"] <- 30
st.data.na["check"] <- 2
st.data.na["rep"] <- as.numeric(st.data.na$rep)
st.data.na[3,"gen"] <- NA
###############################################################
test_that("filler_ call", {
  expect_no_error(
    ASRtriala:::filler_(data_ = st.data, var.complete_ = "rep")
    )
  expect_no_error(
    ASRtriala:::filler_(data_ = st.data.na, var.complete_ = "rep")
  )
  expect_error(
    ASRtriala:::filler_(data_ = st.data, var.complete_ = "ibk")
  )
})
test_that("test traps on filler_", {
  expect_error(
    ASRtriala:::filler_(data_ = as.matrix(st.data), var.complete_ = "rep")
    )
  ## Expect error because "var.complete" is wrong.
})
###############################################################
test_that("check.grid_ call", {
  expect_no_error(
    ASRtriala:::check.grid_(data_ = st.data, row_= "row", col_ = "col", message_ = TRUE)
    )
  expect_no_error(
    ASRtriala:::check.grid_(data_ = st.data.na, row_= "row", col_ = "col", message_ = TRUE)
  )
})
test_that("test traps on check.grid_", {
  expect_error(
    ASRtriala:::check.grid_(data_ = as.matrix(st.data), row_= "row", col_ = "col", message_ = TRUE)
    )
  ## Expect error because "row" is wrong.
  ## Expect error because "col" is wrong.
})
###############################################################
test_that("check.check_ call", {
  expect_no_error(
    ASRtriala:::check.check_(data_ = st.data, check_ = "check", action_ = "message")
    )
  expect_no_error(
    ASRtriala:::check.check_(data_ = st.data.na, check_ = "check", action_ = "message")
  )
})
test_that("test traps on check.check_", {
  expect_error(
    ASRtriala:::check.check_(data_ = as.matrix(st.data), check_ = "check", action_ = "message")
    )
  ## Expect error because "check" is wrong.
  ## Expect error because "action" is wrong.
})
###############################################################
test_that("by.stats_ call", {
  expect_no_error(
    ASRtriala:::by.stats_(data_ = st.data, index_ = "ibk", var_ = "yield")
    )
  expect_no_error(
    ASRtriala:::by.stats_(data_ = st.data, index_ = NULL, var_ = "yield")
  )
  expect_no_error(
    ASRtriala:::by.stats_(data_ = st.data, index_ = NULL, var_ = "")
  )
})
test_that("test traps on by.stats_", {
  expect_error(
    ASRtriala:::by.stats_(data_ = as.matrix(st.data), index_ = "ibk", var_ = "yield")
    )
  expect_error(
    ASRtriala:::by.stats_(data_ = st.data, index_ = "", var_ = "yield")
    )
  ## Expect error because "var" is wrong.
})
###############################################################
test_that("run.with.warnings_ call", {
  expect_no_error(
    ASRtriala:::run.with.warnings_("yield")
  )
})
###############################################################
test_that("clean.warnings_ call", {
  expect_no_error(
    ASRtriala:::clean.warnings_(NULL)
  )
})
