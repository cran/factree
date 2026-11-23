#' Generate Covariate-Defined Group Factor Data
#'
#' @description
#' Generates the four-group simulation design, with unequal group sizes,
#' correlated local factors, heavy-tailed or heteroscedastic errors, and
#' additional irrelevant covariates.
#' @param seed Random seed; use \code{NULL} to continue the current RNG stream.
#' @param T Number of time periods, at least two.
#' @param N Positive integer vector of four group sizes.
#' @param r0 Nonnegative number of global factors.
#' @param r Nonnegative integer vector of four local factor counts.
#' @param M Number of groups, inferred from \code{N}; must be four.
#' @param sigma Positive noise standard deviation; under heteroscedasticity,
#'   \eqn{\sigma^2} is the average variance within each group.
#' @param p Number of covariates, at least three; only the first three define groups.
#' @param mu Separation parameter for \code{type_X = "Gaussian"}.
#' @param type_F \code{"Independent"} or \code{"Correlated"}, determining the
#'   default \code{local_corr}. Both use AR(0.5) factors.
#' @param type_X \code{"Uniform"} for the manuscript design, or \code{"Gaussian"}
#'   for overlapping, group-dependent normal covariates.
#' @param type_noise \code{"Gaussian"}, \code{"t3"}, or \code{"heteroscedastic"}.
#' @param local_corr Common off-diagonal correlation of stacked local-factor
#'   innovations, in \eqn{[0,1)}. An explicit value overrides \code{type_F}.
#' @details
#' Factors follow AR(0.5) processes with normal loadings. Errors may be Gaussian,
#' standardized t3, or heteroscedastic Gaussian. The covariate design uses four
#' groups; heteroscedastic errors require even group sizes.
#' @return A list with data \code{X}, \code{Y}, group labels \code{group},
#'   factors \code{G}, \code{F}, loadings \code{Gamma}, \code{Lambda}, errors
#'   \code{E}, factor counts \code{r0}, \code{r}, and \code{noise_variance}.
#'   Local-factor columns are ordered by group. Unused loading columns are zero.
#'   \code{G0} is an alias of \code{G}.
#' @seealso \code{\link{FACT}}
#' @examples
#' dat <- gendata(seed = 12345, T = 100, N = c(100, 100, 200, 400), sigma = 2)
#' correlated <- gendata(seed = 12345, local_corr = 0.4)
#' heavy_tail <- gendata(seed = 12345, type_noise = "t3")
#' high_p <- gendata(seed = 12345, p = 100)
#' heterogeneous <- gendata(seed = 12345, type_noise = "heteroscedastic")
#' @export
#' @importFrom stats rnorm rt runif

gendata <- function(seed = 1, T = 100, N = c(100, 100, 100, 100),
                    r0 = 2, r = rep(2, length(N)), M = length(N),
                    sigma = 1, p = 10, mu = 3,
                    type_F = "Independent", type_X = "Uniform",
                    type_noise = "Gaussian",
                    local_corr = if (type_F == "Correlated") 0.4 else 0) {
    type_F <- match.arg(type_F, c("Independent", "Correlated"))
    type_X <- match.arg(type_X, c("Uniform", "Gaussian"))
    type_noise <- match.arg(type_noise, c("Gaussian", "t3", "heteroscedastic"))
    stopifnot(is.numeric(N), length(N) == 4, all(is.finite(N)),
              all(N > 0), all(N == floor(N)), length(M) == 1, M == 4,
              length(T) == 1, is.finite(T), T >= 2, T == floor(T),
              length(p) == 1, is.finite(p), p >= 3, p == floor(p),
              length(r0) == 1, is.finite(r0), r0 >= 0, r0 == floor(r0),
              is.numeric(r), length(r) == 4, all(is.finite(r)),
              all(r >= 0), all(r == floor(r)),
              length(sigma) == 1, is.finite(sigma), sigma > 0,
              length(local_corr) == 1, is.finite(local_corr),
              local_corr >= 0, local_corr < 1,
              length(mu) == 1, is.finite(mu), mu > 0)
    if (type_noise == "heteroscedastic" && any(N %% 2 != 0)) {
        stop("Heteroscedastic noise requires even group sizes.", call. = FALSE)
    }
    if (!is.null(seed)) set.seed(seed)
    n <- sum(N)
    group <- rep(seq_len(M), N)
    G <- matrix(rnorm(T * r0), T, r0)
    F <- matrix(rnorm(T * sum(r)), T, sum(r))
    if (sum(r) > 0) {
        Omega <- matrix(local_corr, sum(r), sum(r))
        diag(Omega) <- 1
        F <- F %*% chol(Omega)
    }
    for (t in 2:T) {
        G[t, ] <- 0.5 * G[t - 1, ] + G[t, ]
        F[t, ] <- 0.5 * F[t - 1, ] + F[t, ]
    }
    Gamma <- matrix(rnorm(n * r0), n, r0)
    Lambda <- matrix(rnorm(n * max(r)), n, max(r))
    signal <- G %*% t(Gamma)
    offsets <- c(0, cumsum(r))
    for (m in 1:4) {
        idx <- which(group == m)
        cols <- offsets[m] + seq_len(r[m])
        signal[, idx] <- signal[, idx, drop = FALSE] + F[, cols, drop = FALSE] %*% t(Lambda[idx, seq_len(r[m]), drop = FALSE])
    }
    if (type_X == "Uniform") {
    X <- matrix(runif(n * 10, -1, 1), n, 10)
    left <- group <= 2
    X[left, 1] <- runif(sum(left), -1, 0)
    X[!left, 1] <- runif(sum(!left), 0, 1)
    for (m in 1:4) {
        j <- if (m <= 2) 
            2
        else 3
        lower <- if (m %in% c(1, 3)) 
            -1
        else 0
        X[group == m, j] <- runif(N[m], lower, lower + 1)
    }
    } else {
        X <- matrix(rnorm(n * 10, sd = mu), n, 10)
        left <- group <= 2
        X[left, 1] <- rnorm(sum(left), -mu, 1)
        X[!left, 1] <- rnorm(sum(!left), mu, 1)
        for (m in 1:4) {
            j <- if (m <= 2) 2 else 3
            X[group == m, j] <- rnorm(N[m], if (m %in% c(1, 3)) -mu else mu, 1)
        }
    }
    noise_variance <- rep(sigma^2, n)
    if (type_noise == "t3") {
        E <- sigma * matrix(rt(T * n, df = 3), T, n)/sqrt(3)
    }
    else {
        E <- sigma * matrix(rnorm(T * n), T, n)
        if (type_noise == "heteroscedastic") {
            stopifnot(all(N%%2 == 0))
            a <- numeric(n)
            for (m in 1:4) {
                a[group == m] <- sample(rep(c(0.5, 1.5), each = N[m]/2))
            }
            E <- sweep(E, 2, sqrt(a), "*")
            noise_variance <- sigma^2 * a
        }
    }
    Y <- signal + E
    if (p > 10) {
        extra <- if (type_X == "Uniform") runif(n * (p - 10), -1, 1) else rnorm(n * (p - 10), sd = mu)
        X <- cbind(X, matrix(extra, n, p - 10))
    }
    X <- X[, seq_len(p), drop = FALSE]
    colnames(X) <- paste0("X", seq_len(p))
    for (m in 1:4) {
        if (r[m] < max(r)) Lambda[group == m, seq.int(r[m] + 1, max(r))] <- 0
    }
    list(X = X, Y = Y, group = group, G = G, F = F, Gamma = Gamma,
         Lambda = Lambda, E = E, r0 = r0, r = r, G0 = G,
         noise_variance = noise_variance)
}
