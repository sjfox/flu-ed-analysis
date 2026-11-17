# Fast, exact average marginal slopes / predictions for linear models.
#
# For a model that is linear in `var`, marginaleffects::avg_slopes() equals
# w' beta, where w is the mean (over the rows in a group) of the difference in
# design-matrix rows when `var` is increased by 1. Its variance is w' V w.
# This avoids the numerical Jacobian over ~1000+ coefficients that makes
# avg_slopes() very slow here. Verified against avg_slopes() in R/check-helpers.R.

design <- function(fit, newdata) {
    tt <- delete.response(terms(fit))
    mf <- model.frame(tt, newdata, xlev = fit$xlevels)
    X <- model.matrix(tt, mf, contrasts.arg = fit$contrasts)
    X[, !is.na(coef(fit)), drop = FALSE]
}

# vcov: "iid" (classical OLS, as in the Paraguay analysis) or a cluster vector
lc_vcov_fun <- function(fit, cluster = NULL) {
    keep <- !is.na(coef(fit))
    B <- vcov(fit, complete = FALSE) / sigma(fit)^2               # (X'X)^-1
    if (is.null(cluster)) {
        s2 <- sigma(fit)^2
        return(function(W) s2 * crossprod(W, B %*% W))
    }
    X <- model.matrix(fit)[, keep, drop = FALSE]
    U <- rowsum(X * residuals(fit), cluster)    # G x p cluster scores
    G <- nrow(U); N <- nrow(X); K <- ncol(X)
    adj <- G / (G - 1) * (N - 1) / (N - K)      # HC1-style small-sample adjustment
    function(W) {
        UA <- U %*% (B %*% W)
        adj * crossprod(UA)
    }
}

summ_lc <- function(est, V, labels) {
    se <- sqrt(diag(as.matrix(V)))
    tibble::tibble(term = labels, estimate = est, std.error = se,
                   statistic = est / se, p.value = 2 * pnorm(-abs(est / se)),
                   conf.low = est - 1.96 * se, conf.high = est + 1.96 * se)
}

# average slopes of `var` by group (a column name in data, or NULL for overall)
lc_slopes <- function(fit, data, var, by = NULL, cluster = NULL, reference = NULL) {
    ok <- complete.cases(data[all.vars(formula(fit))])
    data <- data[ok, ]
    if (!is.null(cluster) && length(cluster) == length(ok)) cluster <- cluster[ok]
    d1 <- data; d1[[var]] <- d1[[var]] + 1
    D <- design(fit, d1) - design(fit, data)
    g <- if (is.null(by)) rep("overall", nrow(data)) else as.character(data[[by]])
    lev <- if (is.null(by)) "overall" else {
        l <- if (is.factor(data[[by]])) levels(droplevels(data[[by]])) else sort(unique(g))
        l
    }
    W <- sapply(lev, \(l) colMeans(D[g == l, , drop = FALSE]))
    W <- matrix(W, ncol = length(lev), dimnames = list(colnames(D), lev))
    labels <- lev
    if (!is.null(reference)) {
        W <- W[, setdiff(lev, reference), drop = FALSE] - W[, reference]
        labels <- paste(setdiff(lev, reference), "-", reference)
    }
    b <- coef(fit)[!is.na(coef(fit))]
    vf <- lc_vcov_fun(fit, cluster)
    out <- summ_lc(drop(crossprod(W, b)), vf(W), labels)
    if (!is.null(by) && is.null(reference)) out[[by]] <- labels
    out
}

# average (over `avg_over` levels) predictions on a grid, exp-transformed after
# averaging the linear predictor (as avg_predictions(..., transform = exp))
lc_avg_predictions <- function(fit, grid, by, cluster = NULL) {
    X <- design(fit, grid)
    key <- interaction(grid[by], drop = TRUE, lex.order = TRUE)
    lev <- levels(key)
    W <- sapply(lev, \(l) colMeans(X[key == l, , drop = FALSE]))
    b <- coef(fit)[!is.na(coef(fit))]
    vf <- lc_vcov_fun(fit, cluster)
    est <- drop(crossprod(W, b))
    se <- sqrt(diag(as.matrix(vf(W))))
    first <- grid[match(lev, as.character(key)), by, drop = FALSE]
    tibble::as_tibble(first) |>
        dplyr::mutate(estimate = exp(est), conf.low = exp(est - 1.96 * se),
                      conf.high = exp(est + 1.96 * se))
}
