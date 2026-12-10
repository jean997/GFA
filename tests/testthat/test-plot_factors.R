## Plotting functions return ggplot objects.

test_that("plot_factors returns a ggplot, or NULL for NULL input", {
  x <- default_F()
  expect_s3_class(plot_factors(x), "ggplot")
  expect_s3_class(plot_factors(x, row_names = letters[1:6], col_names = c("F1", "F2"),
                               row_order = 6:1, col_order = 2:1), "ggplot")
  expect_null(plot_factors(NULL))
})

test_that("plot_factors_bars returns a ggplot, or NULL for NULL input", {
  x <- default_F()
  expect_s3_class(plot_factors_bars(x, trait_names = letters[1:6]), "ggplot")
  expect_s3_class(plot_factors_bars(x, trait_names = letters[1:6], which_factors = 2), "ggplot")
  expect_null(plot_factors_bars(NULL))
})
