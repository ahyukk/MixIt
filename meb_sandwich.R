# The columns of x include an intercept. w are MEB weights in control-row order.

eb_sandwich <- function(x, z, y, delta, w) {
  tr <- z == 1
  xc <- x[!tr, , drop = FALSE] # covs in the control group
  n1 <- sum(tr)
  n0 <- sum(!tr)
  if (length(w) != n0) stop("Supply one MEB per control.")
  r <- n1 / n0
  synthetic <- (1 - delta) * w + delta * r # un-recovered mixed weights
  residual <- y[!tr] - stats::weighted.mean(y[!tr], w) # residual = Y - \hat mu_0

  # scores for r, beta, mu1 and mu0, written separately for each group
  score <- matrix(0, nrow(x), ncol(x) + 3L)
  score[tr, ] <- cbind(1, (1 - delta) * x[tr, , drop = FALSE],
                       y[tr] - mean(y[tr]), 0)
  score[!tr, ] <- cbind(-r, -(1 - delta) * w * xc,
                        0, (1 - delta) * w * residual)

  # negative derivative of summed scores in order r, beta, mu1, mu0
  k <- ncol(score)
  b <- 1 + seq_len(ncol(x))
  bread <- matrix(0, k, k)
  bread[1, 1] <- n0
  bread[b, 1] <- -delta * colSums(xc)
  bread[b, b] <- crossprod(xc, xc * synthetic)
  bread[k - 1, k - 1] <- n1
  bread[k, 1] <- delta * sum(residual)
  bread[k, b] <- -crossprod(xc, synthetic * residual)
  bread[k, k] <- (1 - delta) * sum(w)

  att_variance(score, bread)
}

att_variance <- function(score, bread) {
  k <- ncol(score)
  contrast <- c(rep(0, k - 2), 1, -1)
  contributions <- drop(score %*% solve(t(bread), contrast))
  sum(contributions^2)
}
