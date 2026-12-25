context("Test BacktestVaR")

test_that("Kupiec and Christoffersen statistics are finite for long samples", {

  # 3450 observations with 193 hits at tau = 0.05: the likelihood under the
  # null underflows to zero while the unrestricted one does not
  iT = 3450
  vHit = numeric(iT)
  vHit[round(seq(1, iT, length.out = 193))] = 1

  vY = ifelse(vHit == 1, -3, 0)
  vVaR = rep(-2, iT)

  Backtest = BacktestVaR(vY, vVaR, alpha = 0.05, Lags = 4)

  dRate = 193 / iT
  dLRuc = -2 * ((iT - 193) * log(0.95) + 193 * log(0.05) -
                  (iT - 193) * log(1 - dRate) - 193 * log(dRate))

  expect_equal(unname(Backtest$LRuc["Test"]), dLRuc, tolerance = 1e-8)
  expect_true(is.finite(Backtest$LRcc["Test"]))
  expect_true(Backtest$LRuc["Pvalue"] > 0.05)
})
