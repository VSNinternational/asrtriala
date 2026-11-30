st.data <- pheno.wheat[pheno.wheat$location == "Alliance", ]
model.setup <- ASRtriala::model.setup
specs.single <- model.setup[
  model.setup$add.rep == TRUE &
  model.setup$add.ibk == TRUE &
  model.setup$add.row == TRUE &
  model.setup$add.col == TRUE &
  model.setup$trend.row == "none" &
  model.setup$trend.col == "none" &
  model.setup$add.nugget == FALSE, ]
########################################
test_that("select.single simple call", {
  expect_warning(
    select.single(data = st.data, gen = "gen",
                  check = "check", rep = "rep", ibk = "ibk", row = "row",
                  col = "col", resp = "yield", type.gen = "random",
                  data.model = specs.single, threshold = 3.5, criteria = NULL)
  )
  expect_warning(
    select.single(data = st.data, gen = "gen",
                  check = "check", rep = "rep", ibk = "ibk", row = "row",
                  col = "col", resp = "yield", type.gen = "random",
                  data.model = specs.single, threshold = 3.5, criteria = 'Aopt')
  )
  expect_warning(
    select.single(data = st.data, gen = "gen",
                  check = "check", rep = "rep", ibk = "ibk", row = "row",
                  col = "col", resp = "yield", type.gen = "random",
                  data.model = specs.single, threshold = 3.5, criteria = 'h2.vc')
  )
})
########################################
test_that("test traps on select.single", {
  expect_error(
    select.single(data = as.matrix(st.data), gen = "gen",
                  check = "check", rep = "rep", ibk = "ibk", row = "row",
                  col = "col", resp = "yield", type.gen = "random",
                  data.model = specs.single, threshold = 3.5, criteria = NULL)
  )
  expect_error(
    select.single(data = st.data, gen = "", check = "check",
                  rep = "rep", ibk = "ibk", row = "row", col = "col",
                  resp = "yield", type.gen = "random", data.model = specs.single,
                  threshold = 3.5, criteria = NULL)
  )
  expect_error(
    select.single(data = st.data, gen = "gen", check = "",
                  rep = "rep", ibk = "ibk", row = "row", col = "col",
                  resp = "yield", type.gen = "random", data.model = specs.single,
                  threshold = 3.5, criteria = NULL)
  )
  expect_error(
    select.single(data = st.data, gen = "gen", check = "check",
                  rep = "", ibk = "ibk", row = "row", col = "col",
                  resp = "yield", type.gen = "random", data.model = specs.single,
                  threshold = 3.5, criteria = NULL)
  )
  expect_error(
    select.single(data = st.data, gen = "gen", check = "check",
                  rep = "rep", ibk = "", row = "row", col = "col",
                  resp = "yield", type.gen = "random", data.model = specs.single,
                  threshold = 3.5, criteria = NULL)
  )
  expect_error(
    select.single(data = st.data, gen = "gen", check = "check",
                  rep = "rep", ibk = "ibk", row = "", col = "col",
                  resp = "yield", type.gen = "random", data.model = specs.single,
                  threshold = 3.5, criteria = NULL)
  )
  expect_error(
    select.single(data = st.data, gen = "gen", check = "check",
                  rep = "rep", ibk = "ibk", row = "row", col = "",
                  resp = "yield", type.gen = "random", data.model = specs.single,
                  threshold = 3.5, criteria = NULL)
  )
  expect_error(
    select.single(data = st.data, gen = "gen", check = "check",
                  rep = "rep", ibk = "ibk", row = "row", col = "col",
                  resp = "", type.gen = "random", data.model = specs.single,
                  threshold = 3.5, criteria = NULL)
  )
  expect_error(
    select.single(data = st.data, gen = "gen", check = "check",
                  rep = "rep", ibk = "ibk", row = "row", col = "col",
                  resp = "yield", type.gen = "", data.model = specs.single,
                  threshold = 3.5, criteria = NULL)
  )
  expect_error(
    select.single(data = st.data, gen = "gen", check = "check",
                  rep = "rep", ibk = "ibk", row = "row", col = "col",
                  resp = "yield", type.gen = "random", data.model = "",
                  threshold = 3.5, criteria = NULL)
  )
  expect_error(
    select.single(data = st.data, gen = "gen", check = "check",
                  rep = "rep", ibk = "ibk", row = "row", col = "col",
                  resp = "yield", type.gen = "random", data.model = specs.single,
                  threshold = "", criteria = NULL)
  )
  expect_error(
    select.single(data = st.data, gen = "gen", check = "check",
                  rep = "rep", ibk = "ibk", row = "row", col = "col",
                  resp = "yield", type.gen = "random", data.model = specs.single,
                  threshold = 3.5, criteria = "")
  )
})
