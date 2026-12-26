# x includes an intercept. synthetic and w are in control-row order.
# Work with the estimated odds r = n1/n0. The first equation is z - (1-z)r.
# Using sums for both the Jacobian and score cross-products gives the
# covariance of the estimates directly, with no further division by n.
eb_sandwich <- function(x, z, y, delta, synthetic, w) {
  tr <- z == 1
  xc <- x[!tr, , drop = FALSE]
  n1 <- sum(tr)
  n0 <- sum(!tr)
  r <- n1 / n0
  keep <- 1 - delta
  residual <- y[!tr] - stats::weighted.mean(y[!tr], w)
  balance <- keep * z
  balance[!tr] <- delta * r - synthetic
  control <- numeric(length(z))
  control[!tr] <- keep * w * residual
  score <- cbind(z - (1 - z) * r, x * balance,
                 z * (y - mean(y[tr])), control)

  # Negative derivative of summed scores in order r, beta, mu1, mu0.
  k <- ncol(score)
  b <- 1 + seq_len(ncol(x))
  bread <- matrix(0, k, k)
  bread[1, 1] <- n0
  bread[b, 1] <- -delta * colSums(xc)
  bread[b, b] <- crossprod(xc, xc * synthetic)
  bread[k - 1, k - 1] <- n1
  bread[k, 1] <- delta * sum(residual)
  bread[k, b] <- -crossprod(xc, synthetic * residual)
  bread[k, k] <- keep * sum(w)

  att_variance(score, bread)
}

att_variance <- function(score, bread) {
  k <- ncol(score)
  contrast <- c(rep(0, k - 2), 1, -1)
  contributions <- drop(score %*% solve(t(bread), contrast))
  sum(contributions^2)
}
