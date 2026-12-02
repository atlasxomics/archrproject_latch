# Check the default unscaled SVD path used by LSI, including sparse input.
stopifnot(packageVersion("irlba") == "2.3.5.1")
library(Matrix)
set.seed(42)
x <- matrix(rnorm(80 * 40), nrow = 80)
x[abs(x) < 1] <- 0
expected <- svd(x, nu = 0, nv = 0)$d[1:5]
for (input in list(x, as(x, "dgCMatrix"))) {
  fit <- irlba::irlba(input, nv = 5, nu = 5)
  stopifnot(all(is.finite(fit$d)),
            isTRUE(all.equal(fit$d, expected, tolerance = 1e-5)))
}
cat("irlba", as.character(packageVersion("irlba")),
    "Matrix", as.character(packageVersion("Matrix")),
    "dense and sparse default-scale SVD checks passed\n")
