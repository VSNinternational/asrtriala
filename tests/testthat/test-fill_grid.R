st.data <- pheno.wheat[pheno.wheat$location == "Alliance",]
fill.grid(data = st.data, row = "row", col = "col", var.complete = "location")
test_that("fill.grid simple call", {
  expect_no_error(
    fill.grid(data = st.data, row = "row", col = "col", var.complete = "location")
  )
})
test_that("test traps on fill.grid", {
  expect_error(
    fill.grid(data = as.matrix(st.data), row = "row", col = "col", var.complete = "location")
  )
  expect_error(
    fill.grid(data = st.data, row = "", col = "col", var.complete = "location")
  )
  expect_error(
    fill.grid(data = st.data, row = "row", col = "", var.complete = "location")
  )
  expect_error(
    fill.grid(data = st.data, row = "row", col = "col", var.complete = "")
  )
})
test_that("outputs on fill.grid", {
  expect_type(
    fill.grid(data = st.data, row = "row", col = "col", var.complete = "location"),
    "list"
  )
  expect_equal(
    class(fill.grid(data = st.data, row = "row", col = "col", var.complete = "location")),
    "data.frame"
  )
  expect_equal(
    dim(fill.grid(data = st.data, row = "row", col = "col", var.complete = "location")),
    c(600, 8)
  )
})
