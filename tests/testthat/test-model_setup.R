test_that("model.setup simple call", {
  expect_no_error(
    model.setup <- ASRtriala::model.setup
  )
})
test_that("test traps on model.setup", {
  expect_error(
    model.setup <- ASRtriala::model_setup
  )
})
test_that("outputs on model.setup", {
  model.setup <- ASRtriala::model.setup
  expect_type(
    model.setup,
    "list"
  )
  expect_equal(
    class(model.setup),
    c("data.frame")
  )
  expect_equal(
    dim(model.setup),
    c(668, 9)
  )
})
