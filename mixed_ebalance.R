# library(ebal)

mixed_ebalance <- function (Treatment, delta = 0, X = NULL, base.weight = NULL, norm.constant = NULL, 
                            coefs = NULL, max.iterations = 200, constraint.tolerance = 1, 
                            print.level = 0, data = NULL, ...) 
{
  
  if (!is.numeric(delta) ||
      length(delta) != 1L || !is.finite(delta) ||
      delta < 0 || delta >= 1) {
    stop("`delta` must be a single finite number in [0, 1).", call. = FALSE)
  }  
  
  if (inherits(Treatment, "formula")) {
    formula <- Treatment
    if (is.null(data)) {
      stop("'data' is required when calling ebalance() with a formula")
    }
    if (length(formula) != 3L) {
      stop("formula must be two-sided, e.g. treat ~ x1 + x2")
    }
    mf <- model.frame(formula, data = data, na.action = na.pass)
    treat <- model.response(mf)
    if (is.null(treat)) {
      stop("formula has no response (left-hand side); expected treat ~ x1 + x2 + ...")
    }
    Xmat <- model.matrix(formula, data = data)
    if ("(Intercept)" %in% colnames(Xmat)) {
      Xmat <- Xmat[, colnames(Xmat) != "(Intercept)", drop = FALSE]
    }
    Treatment <- treat
    X <- Xmat
  }
  if (is.null(X)) {
    stop("'X' is required when 'Treatment' is not a formula")
  }
  if (sum(Treatment != 1 & Treatment != 0) > 0) {
    stop("Treatment indicator ('Treatment') must be a logical variable, TRUE (1) or FALSE (0)")
  }
  if (var(Treatment) == 0) {
    stop("Treatment indicator ('Treatment') must contain both treatment and control observations")
  }
  Treatment.in <- Treatment
  Treatment <- as.numeric(Treatment)
  X <- as.matrix(X)
  if (sum(is.na(X)) > 0) {
    stop("X contains missing data")
  }
  if (sum(is.na(Treatment)) > 0) {
    stop("Treatment contains missing data")
  }
  if (length(Treatment) != nrow(X)) {
    stop("length(Treatment) != nrow(X)")
  }
  if (length(max.iterations) != 1) {
    stop("length(max.iterations) != 1")
  }
  if (length(constraint.tolerance) != 1) {
    stop("length(constraint.tolerance) != 1")
  }
  ntreated <- sum(Treatment == 1)
  ncontrols <- sum(Treatment == 0)
  if (is.null(base.weight)) {
    base.weight <- rep(1, ncontrols)
  }
  if (length(base.weight) != ncontrols) {
    stop("length(base.weight) !=  number of controls  sum(Treatment==0)")
  }
  
  # note: co.x is matrix of covarites WITH an intercept
  co.x <- X[Treatment == 0, , drop = FALSE]
  co.x <- cbind(rep(1, ncontrols), co.x)
  
  if (qr(co.x)$rank != ncol(co.x)) {
    stop("collinearity in covariate matrix for controls (remove collinear covariates)")
  }
  
  # change the optimisation constraint
  tr.total <- (1 - delta) * colSums(X[Treatment == 1, , drop = FALSE]) + delta * (ntreated / ncontrols) * colSums(X[Treatment == 0, , drop = FALSE])
  
  if (is.null(norm.constant)) {
    norm.constant <- ntreated
  }
  if (length(norm.constant) != 1) {
    stop("length(norm.constant) != 1")
  }
  tr.total <- c(norm.constant, tr.total)
  
  # default for coefs; coefs are initialised lagrange multiplier values
  # (log(n_t/n_c), 0, ..., 0)
  
  if (is.null(coefs)) {
    coefs <- c(log(tr.total[1]/sum(base.weight)), rep(0, 
                                                      (ncol(co.x) - 1)))
  }
  if (length(coefs) != ncol(co.x)) {
    stop("coefs needs to have same length as number of covariates plus one")
  }
  
  eb.out <- ebal::eb(tr.total = tr.total, co.x = co.x, coefs = coefs, 
               base.weight = base.weight, max.iterations = max.iterations, 
               constraint.tolerance = constraint.tolerance, print.level = print.level)
  if (eb.out$converged && print.level > 0) {
    cat("Converged within tolerance \n")
  }
  
  # recover the original weights from the mixed weights
  mixed_w <- (eb.out$Weights.ebal) / (1 - delta) - (delta / (1 - delta)) * (ntreated / ncontrols)
  
  
  z <- list(target.margins = tr.total, co.xdata = co.x, w = mixed_w, 
            coefs = eb.out$coefs, maxdiff = eb.out$maxdiff, norm.constant = norm.constant, 
            constraint.tolerance = constraint.tolerance, max.iterations = max.iterations, 
            base.weight = base.weight, print.level = print.level, 
            converged = eb.out$converged, Treatment = Treatment.in, 
            X = X)
  class(z) <- "ebalance"
  z
}