test_that("filter.specifications simple call", {
  expect_no_error(
    new.frame <- filter.specifications(
      ASRtriala::model.setup,
      has.rep = TRUE, has.ibk = TRUE, has.row = TRUE, has.col = TRUE)
    )
  expect_no_error(
    new.frame <- filter.specifications(
      ASRtriala::model.setup,
      has.rep = FALSE, has.ibk = TRUE, has.row = TRUE, has.col = TRUE)
  )
  expect_no_error(
    new.frame <- filter.specifications(
      ASRtriala::model.setup,
      has.rep = TRUE, has.ibk = FALSE, has.row = TRUE, has.col = TRUE)
  )
  expect_no_error(
    new.frame <- filter.specifications(
      ASRtriala::model.setup,
      has.rep = TRUE, has.ibk = TRUE, has.row = FALSE, has.col = TRUE)
  )
  expect_no_error(
    new.frame <- filter.specifications(
      ASRtriala::model.setup,
      has.rep = TRUE, has.ibk = TRUE, has.row = TRUE, has.col = FALSE)
  )
  expect_no_error(
    new.frame <- filter.specifications(
      ASRtriala::model.setup,
      has.rep = FALSE, has.ibk = FALSE, has.row = FALSE, has.col = FALSE)
  )
})
test_that("test traps on filter.specifications", {
  expect_error(
    filter.specifications(
      as.matrix(ASRtriala::model.setup),
      has.rep = FALSE, has.ibk = TRUE, has.row = TRUE, has.col = TRUE)
  )
  expect_error(
    filter.specifications(
      ASRtriala::model.setup,
      has.rep = "", has.ibk = TRUE, has.row = TRUE, has.col = TRUE)
  )
  expect_error(
    filter.specifications(
      ASRtriala::model.setup,
      has.rep = FALSE, has.ibk = "", has.row = TRUE, has.col = TRUE)
  )
  expect_error(
    filter.specifications(
      ASRtriala::model.setup,
      has.rep = FALSE, has.ibk = TRUE, has.row = "", has.col = TRUE)
  )
  expect_error(
    filter.specifications(
      ASRtriala::model.setup,
      has.rep = FALSE, has.ibk = TRUE, has.row = TRUE, has.col = "")
  )
})
test_that("outputs on fill.grid", {
  new.frame <- filter.specifications(
    ASRtriala::model.setup,
    has.rep = FALSE, has.ibk = TRUE, has.row = TRUE, has.col = TRUE)
  expect_type(
    new.frame,
    "list"
  )
  expect_equal(
    class(new.frame),
    "data.frame"
  )
  expect_equal(
    dim(new.frame),
    c(332, 9)
  )
})
