###############################################################################
## State-space model functions for paleoTS, modified to allow multiple covariates
## with a ridge-regularized Kalman filter and updated covariate-based OU fittin
###############################################################################

#### MODEL-FITTING FUNCTIONS FOR SIMPLE MODELS ####

opt.ssm.GRW <- function(y, pool = TRUE, cl = list(fnscale = -1), hess = FALSE) {
  if (pool) y <- pool.var(y, ret.paleoTS = TRUE)
  if (y$tt[1] != 0)
    stop("Initial time should be 0. Use as.paleoTS() or read.paleoTS() to correctly process ages.")
  
  # p0 = [anc, mstep, vstep]
  p0 <- c(y$mm[1], mle.GRW(y))
  if (p0[3] <= 0) p0[3] <- 1e-5
  names(p0) <- c("anc", "mstep", "vstep")
  
  if (is.null(cl$parscale)) cl$parscale <- getAllParscale(y, p0)
  
  fit <- optim(
    p0, fn = logL.ssm.GRW, method = "L-BFGS-B", control = cl,
    lower = c(NA, NA, 1e-6), hessian = hess, y = y
  )
  
  se <- if (hess) sqrt(diag(-1 * solve(fit$hessian))) else NULL
  w <- as.paleoTSfit(
    logL = fit$value, parameters = fit$par,
    modelName = "GRW", method = "SSM", K = 3,
    n = length(y$mm), se = se,
    convergence = fit$convergence,
    logLFunction = "logL.ssm.GRW"
  )
  
  w$kf <- logL.ssm.GRW(p = w$parameters, y, logL.only = FALSE)
  return(w)
}

opt.ssm.URW <- function(y, pool = TRUE, cl = list(fnscale = -1), hess = FALSE) {
  if (pool) y <- pool.var(y, ret.paleoTS = TRUE)
  if (y$tt[1] != 0)
    stop("Initial time should be 0. Use as.paleoTS() or read.paleoTS() to correctly process ages.")
  
  # p0 = [anc, vstep]
  p0 <- c(y$mm[1], mle.URW(y))
  if (p0[2] <= 0) p0[2] <- 1e-5
  names(p0) <- c("anc", "vstep")
  
  if (is.null(cl$parscale)) cl$parscale <- getAllParscale(y, p0)
  
  fit <- optim(
    p0, fn = logL.ssm.URW, method = "L-BFGS-B", control = cl,
    lower = c(NA, 1e-6), hessian = hess, y = y
  )
  
  se <- if (hess) sqrt(diag(-1 * solve(fit$hessian))) else NULL
  w <- as.paleoTSfit(
    logL = fit$value, parameters = fit$par,
    modelName = "URW", method = "SSM", K = 2,
    n = length(y$mm), se = se,
    convergence = fit$convergence,
    logLFunction = "logL.ssm.URW"
  )
  
  w$kf <- logL.ssm.URW(p = w$parameters, y, logL.only = FALSE)
  return(w)
}

opt.ssm.Stasis <- function(y, pool = TRUE, cl = list(fnscale = -1), hess = FALSE) {
  if (pool) y <- pool.var(y, ret.paleoTS = TRUE)
  if (y$tt[1] != 0)
    stop("Initial time should be 0. Use as.paleoTS() or read.paleoTS() to correctly process ages.")
  
  # p0 = [theta, omega]
  p0 <- mle.Stasis(y)
  if (p0[2] <= 0) p0[2] <- 1e-5
  names(p0) <- c("theta", "omega")
  
  if (is.null(cl$parscale)) cl$parscale <- getAllParscale(y, p0)
  
  fit <- optim(
    p0, fn = logL.ssm.Stasis, method = "L-BFGS-B", control = cl,
    lower = c(NA, 1e-6), hessian = hess, y = y
  )
  
  se <- if (hess) sqrt(diag(-1 * solve(fit$hessian))) else NULL
  w <- as.paleoTSfit(
    logL = fit$value, parameters = fit$par,
    modelName = "Stasis", method = "SSM", K = 2,
    n = length(y$mm), se = se,
    convergence = fit$convergence,
    logLFunction = "logL.ssm.Stasis"
  )
  
  w$kf <- logL.ssm.Stasis(p = w$parameters, y, logL.only = FALSE)
  return(w)
}

opt.ssm.StrictStasis <- function(y, pool = TRUE, cl = list(fnscale = -1), hess = FALSE) {
  if (pool) y <- pool.var(y, ret.paleoTS = TRUE)
  if (y$tt[1] != 0)
    stop("Initial time should be 0. Use as.paleoTS() or read.paleoTS() to correctly process ages.")
  
  # p0 = [theta]
  p0 <- mean(y$mm)
  names(p0) <- "theta"
  
  if (is.null(cl$parscale)) cl$parscale <- getAllParscale(y, p0)
  
  fit <- optim(
    p0, fn = logL.ssm.StrictStasis, method = "L-BFGS-B",
    control = cl, lower = c(NA), hessian = hess, y = y
  )
  
  se <- if (hess) sqrt(diag(-1 * solve(fit$hessian))) else NULL
  w <- as.paleoTSfit(
    logL = fit$value, parameters = fit$par,
    modelName = "StrictStasis", method = "SSM", K = 1,
    n = length(y$mm), se = se,
    convergence = fit$convergence,
    logLFunction = "logL.ssm.StrictStasis"
  )
  
  w$kf <- logL.ssm.StrictStasis(p = w$parameters, y, logL.only = FALSE)
  return(w)
}

opt.ssm.OU <- function(y, pool = TRUE, cl = list(fnscale = -1), hess = FALSE) {
  if (pool) y <- pool.var(y, ret.paleoTS = TRUE)
  if (y$tt[1] != 0)
    stop("Initial time should be 0. Use as.paleoTS() or read.paleoTS() to correctly process ages.")
  
  # p0 = [anc, vstep, theta, alpha]
  p0 <- c(y$mm[1], mle.URW(y), mean(y$mm), log(2)/(0.5*max(y$tt)))
  if (p0[2] <= 0) p0[2] <- 1e-5
  names(p0) <- c("anc", "vstep", "theta", "alpha")
  
  if (is.null(cl$parscale)) cl$parscale <- getAllParscale(y, p0)
  
  fit <- optim(
    p0, fn = logL.ssm.OU, method = "L-BFGS-B", control = cl,
    lower = c(NA, 1e-6, NA, 1e-6), hessian = hess, y = y
  )
  
  se <- if (hess) sqrt(diag(-1 * solve(fit$hessian))) else NULL
  w <- as.paleoTSfit(
    logL = fit$value, parameters = fit$par,
    modelName = "OU", method = "SSM", K = 4,
    n = length(y$mm), se = se,
    convergence = fit$convergence,
    logLFunction = "logL.ssm.OU"
  )
  
  w$kf <- logL.ssm.OU(p = w$parameters, y, logL.only = FALSE)
  return(w)
}

opt.ssm.ACDC <- function(y, pool = TRUE, cl = list(fnscale = -1), hess = FALSE) {
  if (pool) y <- pool.var(y, ret.paleoTS = TRUE)
  if (y$tt[1] != 0)
    stop("Initial time should be 0. Use as.paleoTS() or read.paleoTS() to correctly process ages.")
  
  # p0 = [anc, vstep0, r]
  p0 <- c(y$mm[1], mle.URW(y), 0)
  if (p0[2] <= 0) p0[2] <- 1e-3
  names(p0) <- c("anc", "vstep0", "r")
  
  if (is.null(cl$parscale)) cl$parscale <- getAllParscale(y, p0)
  
  fit <- optim(
    p0, fn = logL.ssm.ACDC, method = "L-BFGS-B", control = cl,
    lower = c(NA, 1e-6, NA), hessian = hess, y = y
  )
  
  se <- if (hess) sqrt(diag(-1 * solve(fit$hessian))) else NULL
  w <- as.paleoTSfit(
    logL = fit$value, parameters = fit$par,
    modelName = "ACDC", method = "SSM", K = 3,
    n = length(y$mm), se = se,
    convergence = fit$convergence,
    logLFunction = "logL.ssm.ACDC"
  )
  
  w$kf <- logL.ssm.ACDC(p = w$parameters, y, logL.only = FALSE)
  return(w)
}

##############################################################################
##           NEW & MODIFIED COVARIATE-BASED FUNCTIONS                       ##
##############################################################################

opt.ssm.covOU <- function(y, Z, pool = TRUE, cl = list(fnscale = -1), hess = FALSE) {
  # If user requests pooling of sample variances
  if (pool)  y <- pool.var(y, ret.paleoTS = TRUE)
  
  # Make sure  time starts at zero
  if (y$tt[1] != 0)
    stop("Initial time should be 0. Use as.paleoTS() or read.paleoTS() correctly.")
  
  ns <- length(y$mm)
  
  # If Z is a vector, convert to 1-col matrix
  if (is.null(dim(Z))) Z <- matrix(Z, ncol = 1)
  if (!is.matrix(Z)) stop("Z must be a matrix.")
  if (nrow(Z) != ns) stop("Number of rows in Z must match the length of y$mm.")
  
  # Mean-center each column
  Zc <- scale(Z, center = TRUE, scale = FALSE)
  cat("Note: mean-centering each column of Z to facilitate model-fitting.\n")
  
  dt_mean <- mean(diff(y$tt))
  alpha_start <- log(2)/(5 * dt_mean)
  
  # OLS regression ignoring autocorr
  wr <- stats::lm(y$mm ~ Zc)
  reg_coefs <- coef(wr)         # b0..bk
  
  vstep_init <- mle.URW(y)      # from URW approach
  if (vstep_init <= 1e-5) vstep_init <- 1e-5
  
  anc_init <- y$mm[1]
  
  # Build parameter vector: [anc, vstep, alpha, b0, b1, ...]
  p0 <- c(anc_init, log(vstep_init), log(alpha_start), reg_coefs)
  num_cov <- ncol(Zc)
  par_names <- c("anc", "log_vstep", "log_alpha", paste0("b", 0:num_cov))
  names(p0) <- par_names
  
  if (is.null(cl$parscale)) {
    ps <- rep(1, length(p0))
    names(ps) <- names(p0)
    cl$parscale <- ps
  }
  
  # No hard lower bound needed on log‐scale (all reals allowed)
  lower_b <- c(NA, NA, NA, rep(NA, length(reg_coefs)))
  
  fit <- optim(
    par     = p0,
    fn      = logL.ssm.covOU.multi,
    method  = "L-BFGS-B",
    lower   = lower_b,
    control = cl,
    hessian = hess,
    y       = y,
    Z       = Zc
  )
  
  names(fit$par) <- names(p0)
  
  se <- NULL
  
  w <- as.paleoTSfit(
    logL        = fit$value,
    parameters  = fit$par,
    modelName   = "covOU-multi",
    method      = "SSM",
    K           = length(fit$par),
    n           = length(y$mm),
    se          = se,
    convergence = fit$convergence,
    logLFunction= "logL.ssm.covOU.multi"
  )
  
  # Back-transform intercept b0 to the original covariate scale
  raw_means   <- attr(Zc, "scaled:center")
  slope_names <- paste0("b", seq_along(raw_means))
  slope_vec   <- w$parameters[slope_names]
  w$parameters["b0"] <- w$parameters["b0"] -
    sum(slope_vec * raw_means)
  
  # ——— NEW: back-transform log‐parameters to natural scale ———
  w$parameters["vstep"] <- exp(w$parameters["log_vstep"])
  w$parameters["alpha"] <- exp(w$parameters["log_alpha"])
  
  # Re-run the Kalman filter at the MLE to fill in w$kf
  # (we still have `fit$par` in scope from the optim call)
  w$kf <- logL.ssm.covOU.multi(
    p        = fit$par,
    y        = y,
    Z        = Zc,
    logL.only= FALSE
  )
  
  # now drop the log‐entries and reorder parameters
  keep <- c("anc","vstep","alpha",paste0("b",0:num_cov))
  w$parameters <- w$parameters[keep]
  # === Delta-method SEs on report scale (anc, vstep, alpha, b0_centered, b1..bk) ===
  if (hess) {
    # 3a) Numerical Hessian of logL on the optimization scale
    f_for_hess <- function(par) logL.ssm.covOU.multi(par, y = y, Z = Zc, logL.only = TRUE)
    H <- numDeriv::hessian(f_for_hess, x = fit$par)
    par_names <- names(fit$par)
    rownames(H) <- colnames(H) <- par_names
    
    # Observed information is -H (since H is d2 logL). Invert robustly.
    Vopt <- tryCatch({
      ev <- eigen(-H, symmetric = TRUE, only.values = TRUE)$values
      if (all(ev > .Machine$double.eps)) solve(-H) else qr.solve(-H, diag(ncol(H)))
    }, error = function(e) qr.solve(-H, diag(ncol(H))))
    
    # 3b) Build Jacobian from (anc, log_vstep, log_alpha, b0, b1..bK) → (anc, vstep, alpha, b0_centered, b1..bK)
    nb       <- ncol(Zc)
    b_names  <- paste0("b", 1:nb)
    onms     <- c("anc","log_vstep","log_alpha","b0", b_names)   # optimization-order names
    rn       <- c("anc","vstep","alpha","b0", b_names)           # report-order names
    
    vstep_hat <- exp(fit$par["log_vstep"])
    alpha_hat <- exp(fit$par["log_alpha"])
    Zbar      <- as.numeric(attr(Zc, "scaled:center"))
    
    J <- matrix(0, nrow = length(rn), ncol = length(onms),
                dimnames = list(rn, onms))
    J["anc","anc"] <- 1
    J["vstep","log_vstep"] <- vstep_hat
    J["alpha","log_alpha"] <- alpha_hat
    J["b0","b0"] <- 1
    for (i in seq_len(nb)) {
      bi <- b_names[i]
      J["b0", bi] <- -Zbar[i]  # recentering of intercept
      J[bi,  bi]  <- 1
    }
    
    # 3c) Transform covariance and extract SEs (clip tiny negatives)
    Vopt_sub <- Vopt[onms, onms, drop = FALSE]
    Vrep     <- J %*% Vopt_sub %*% t(J)
    se_rep   <- sqrt(pmax(diag(Vrep), 0))
    
    w$vcov <- Vrep
    w$se   <- se_rep
    names(w$se) <- rn
  }
  
  return(w)
  
}



opt.ssm.covOU_vshift <- function(y, Z, gg, pool = TRUE, cl = list(fnscale = -1), hess = FALSE) {
  # SSM with a shift in step variance among segments + multiple covariates
  if (pool) y <- pool.var(y, ret.paleoTS = TRUE)
  if (y$tt[1] != 0)
    stop("Initial time should be 0. Use as.paleoTS() or read.paleoTS() correctly.")
  
  nseg <- max(gg)
  ns <- length(y$mm)
  
  if (is.null(dim(Z))) Z <- matrix(Z, ncol = 1)
  if (!is.matrix(Z)) stop("Z must be a matrix.")
  if (nrow(Z) != ns) stop("Number of rows in Z must match y$mm.")
  
  Zc <- scale(Z, center = TRUE, scale = FALSE)
  raw_means <- as.numeric(attr(Zc, "scaled:center"))
  cat("Note: mean-centering each column of Z to facilitate model-fitting.\n")
  
  dt_mean <- mean(diff(y$tt))
  alpha_start <- log(2)/(5 * dt_mean)
  
  wr <- stats::lm(y$mm ~ Zc)
  reg_coefs <- coef(wr)
  vstep_init <- mle.URW(y)
  if (vstep_init <= 1e-5) vstep_init <- 1e-5
  
  anc_init <- y$mm[1]
  
  vs_init_vec <- rep(vstep_init, nseg)
  
  # p0 = [anc, vstep1..vstepNseg, alpha, b0..bk]
  p0 <- c(anc_init,
          rep(log(vstep_init), nseg),
          log(alpha_start),
          reg_coefs)
  num_cov <- ncol(Zc)
  names(p0) <- c("anc",
                 paste0("log_vstep", 1:nseg),
                 "log_alpha",
                 paste0("b", 0:num_cov))
  
  if (is.null(cl$parscale)) {
    ps <- rep(1, length(p0))
    names(ps) <- names(p0)
    cl$parscale <- ps
  }
  
  lower_b <- rep(NA, length(p0))
  
  fit <- optim(
    par     = p0,
    fn      = logL.ssm.covOU_vshift.multi,
    method  = "L-BFGS-B",
    lower   = lower_b,
    control = cl,
    hessian = hess,
    y       = y,
    Z       = Zc,
    gg      = gg
  )
  
  names(fit$par) <- names(p0)
  
  se <- NULL
  
  w <- as.paleoTSfit(
    logL        = fit$value,
    parameters  = fit$par,
    modelName   = "covOU_vshift-multi",
    method      = "SSM",
    K           = length(fit$par),
    n           = length(y$mm),
    se          = se,
    convergence = fit$convergence,
    logLFunction= "logL.ssm.covOU_vshift.multi"
  )
  
  w$kf <- logL.ssm.covOU_vshift.multi(p = w$parameters, y = y, Z = Zc, gg = gg, logL.only = FALSE)
  w$gg <- gg
  
  ## ——— BACK-TRANSFORM log‐parameters NOW THAT OPTIM IS FINISHED ———
  # 1) exponentiate each log_vstep_i → vstep_i
  for(i in seq_len(nseg)) {
    lognm <- paste0("log_vstep", i)
    reanm <- paste0("vstep",    i)
    w$parameters[reanm] <- exp( w$parameters[lognm] )
  }
  # 2) exponentiate log_alpha → alpha
  w$parameters["alpha"] <- exp( w$parameters["log_alpha"] )
  slope_names <- paste0("b", seq_len(num_cov))
  w$parameters["b0"] <- w$parameters["b0"] - sum(w$parameters[slope_names] * raw_means)
  
  # 3) drop the log_‐fields and reorder to: anc, vstep1…vstepN, alpha, b0…bK
  cov_names <- paste0("b", 0:num_cov)
  keep <- c("anc",
            paste0("vstep", 1:nseg),
            "alpha",
            cov_names)
  w$parameters <- w$parameters[keep]
  
  if (hess) {
    # Numerical Hessian on optimization scale
    f_for_hess <- function(par) logL.ssm.covOU_vshift.multi(
      par, y = y, Z = Zc, gg = gg, logL.only = TRUE
    )
    H <- numDeriv::hessian(f_for_hess, x = fit$par)
    par_names <- names(fit$par)
    rownames(H) <- colnames(H) <- par_names
    
    # Invert observed information
    Vopt <- tryCatch({
      ev <- eigen(-H, symmetric = TRUE, only.values = TRUE)$values
      if (all(ev > .Machine$double.eps)) solve(-H) else qr.solve(-H, diag(ncol(H)))
    }, error = function(e) qr.solve(-H, diag(ncol(H))))
    
    # Jacobian: (anc, log_vstep1..m, log_alpha, b0, b1..bk) → (anc, vstep1..m, alpha, b0_centered, b1..bk)
    b_names <- paste0("b", seq_len(num_cov))
    onms <- c("anc", paste0("log_vstep", 1:nseg), "log_alpha", "b0", b_names)
    rn   <- c("anc", paste0("vstep", 1:nseg), "alpha", "b0", b_names)
    
    vhat <- exp(fit$par[paste0("log_vstep", 1:nseg)])
    ahat <- exp(fit$par["log_alpha"])
    Zbar <- as.numeric(raw_means)
    
    J <- matrix(0, nrow = length(rn), ncol = length(onms),
                dimnames = list(rn, onms))
    J["anc", "anc"] <- 1
    for (i in seq_len(nseg)) {
      J[paste0("vstep", i), paste0("log_vstep", i)] <- vhat[i]
    }
    J["alpha", "log_alpha"] <- ahat
    J["b0", "b0"] <- 1
    for (i in seq_len(num_cov)) {
      bi <- b_names[i]
      J["b0", bi] <- -Zbar[i]  # recentering of intercept
      J[bi,  bi]  <- 1
    }
    
    Vrep <- J %*% Vopt[onms, onms, drop = FALSE] %*% t(J)
    w$vcov <- Vrep
    w$se <- sqrt(pmax(diag(Vrep), 0)); names(w$se) <- rn
  }

  if (!hess) w$se <- NULL
  
  return(w)
}

##############################################################################
## WRAPPERS for SINGLE-COVARIATE                                            ##
##############################################################################

opt.ssm.covOU.single <- function(y, z, pool = TRUE, cl = list(fnscale = -1), hess = FALSE) {
  Z <- matrix(z, ncol = 1)
  opt.ssm.covOU(y, Z, pool = pool, cl = cl, hess = hess)
}

opt.ssm.covOU_vshift.single <- function(y, z, gg, pool = TRUE, cl = list(fnscale = -1), hess = FALSE) {
  Z <- matrix(z, ncol = 1)
  opt.ssm.covOU_vshift(y, Z, gg, pool = pool, cl = cl, hess = hess)
}

##########################################
## MULTI-COV LOG-LIKELIHOOD FUNCTIONS   ##
##########################################

logL.ssm.covOU.multi <- function(p, y, Z, logL.only = TRUE) {
  anc   <- p[1]
  vs    <- exp(p[2])
  alpha <- exp(p[3])
  
  nb <- ncol(Z) + 1
  b_vec <- p[4:(3+nb)]  # intercept + slopes
  b0 <- b_vec[1]
  slopes <- b_vec[-1]
  
  n  <- length(y$mm)
  dt <- c(0, diff(y$tt))
  
  Atv    <- array(1, dim = c(1,1,n))
  Phitv  <- array(exp(-alpha * dt), dim = c(1,1,n))
  mu0    <- anc
  Sigma0 <- y$vv[1] / y$nn[1]
  Rtv    <- array(y$vv / y$nn, dim = c(1,1,n))
  Qtv    <- array((vs / (2 * alpha)) * (1 - exp(-2 * alpha * dt)), dim = c(1,1,n))
  
  linearTerm <- b0 + as.vector(Z %*% slopes)
  input <- linearTerm * (1 - exp(-alpha * dt))
  
  kf <- Kfiltertv(n, y$mm, Atv, mu0, Sigma0, Phitv,
                  Ups = 1, Gam = NULL, Qtv = Qtv, Rtv = Rtv, input = input)
  
  if (logL.only) {
    return(kf$like)
  } else {
    return(kf)
  }
}

logL.ssm.covOU_vshift.multi <- function(p, y, Z, gg, logL.only = TRUE) {
  # p = [anc, vstep1..vstepN, alpha, b0..bk]
  nseg   <- max(gg)
  anc    <- p[1]
  vsteps <- exp(p[2:(1 + nseg)])
  alpha  <- exp(p[2 + nseg])
  
  nb <- ncol(Z) + 1
  b_vec <- p[(nseg + 3):(nseg + 3 + nb - 1)]
  b0 <- b_vec[1]
  slopes <- b_vec[-1]
  
  n <- length(y$mm)
  dt <- c(0, diff(y$tt))
  
  vs_samp <- vsteps[ gg ]
  
  Atv   <- array(1, dim = c(1,1,n))
  Phitv <- array(exp(-alpha * dt), dim = c(1,1,n))
  mu0   <- anc
  Sigma0 <- y$vv[1] / y$nn[1]
  Rtv   <- array(y$vv / y$nn, dim = c(1,1,n))
  
  Qtv_vals <- (vs_samp / (2 * alpha)) * (1 - exp(-2 * alpha * dt))
  Qtv <- array(Qtv_vals, dim = c(1,1,n))
  
  linearTerm <- b0 + as.vector(Z %*% slopes)
  input <- linearTerm * (1 - exp(-alpha * dt))
  
  kf <- Kfiltertv(n, y$mm, Atv, mu0, Sigma0, Phitv,
                  Ups = 1, Gam = NULL, Qtv = Qtv, Rtv = Rtv, input = input)
  
  if (logL.only) {
    return(kf$like)
  } else {
    return(kf)
  }
}

############################################################
##   UNCHANGED LOG-LIKELIHOOD FUNCTIONS for simple models ##
############################################################

logL.ssm.URW <- function(p, y, logL.only = TRUE) {
  # p = [anc, vstep]
  anc <- p[1]
  vs <- p[2]
  n <- length(y$mm)
  dt <- c(0, diff(y$tt))
  
  Atv <- array(1, dim = c(1,1,n))
  Phitv <- array(1, dim = c(1,1,n))
  mu0 <- anc
  Sigma0 <- y$vv[1] / y$nn[1]
  Rtv <- array(y$vv / y$nn, dim = c(1,1,n))
  Qtv <- array(vs * dt, dim = c(1,1,n))
  
  kf <- Kfiltertv(
    num = n, y = y$mm, Atv = Atv, mu0 = mu0, Sigma0 = Sigma0,
    Phitv = Phitv, Ups = NULL, Gam = NULL, Qtv = Qtv, Rtv = Rtv, input = NULL
  )
  if (logL.only) return(kf$like) else return(kf)
}

logL.ssm.GRW <- function(p, y, logL.only = TRUE) {
  # p = [anc, ms, vs]
  anc <- p[1]
  ms  <- p[2]
  vs  <- p[3]
  n   <- length(y$mm)
  dt  <- c(0, diff(y$tt))
  
  Atv <- array(1, dim = c(1,1,n))
  Phitv <- array(1, dim = c(1,1,n))
  mu0 <- anc
  Sigma0 <- y$vv[1] / y$nn[1]
  Rtv <- array(y$vv / y$nn, dim = c(1,1,n))
  Qtv <- array(vs * dt, dim = c(1,1,n))
  input <- ms * dt
  
  kf <- Kfiltertv(
    num = n, y = y$mm, Atv = Atv, mu0 = mu0, Sigma0 = Sigma0,
    Phitv = Phitv, Ups = 1, Gam = NULL, Qtv = Qtv, Rtv = Rtv, input = input
  )
  if (logL.only) return(kf$like) else return(kf)
}

logL.ssm.Stasis <- function(p, y, logL.only = TRUE) {
  # p = [theta, omega]
  theta <- p[1]
  omega <- p[2]
  n <- length(y$mm)
  
  Atv <- array(1, dim = c(1,1,n))
  Phitv <- array(0, dim = c(1,1,n))
  mu0 <- y$mm[1]
  Sigma0 <- y$vv[1] / y$nn[1]
  Rtv <- array(y$vv / y$nn, dim = c(1,1,n))
  Qtv <- array(omega, dim = c(1,1,n))
  
  # input is just rep(1,n)
  input <- rep(1, n)
  
  kf <- Kfiltertv(
    num = n, y = y$mm, Atv = Atv, mu0 = mu0, Sigma0 = Sigma0,
    Phitv = Phitv, Ups = theta, Gam = NULL, Qtv = Qtv, Rtv = Rtv, input = input
  )
  if (logL.only) return(kf$like) else return(kf)
}

logL.ssm.StrictStasis <- function(p, y, logL.only = TRUE) {
  # p = [theta]
  theta <- p[1]
  n <- length(y$mm)
  
  Atv <- array(1, dim = c(1,1,n))
  Phitv <- array(0, dim = c(1,1,n))
  mu0 <- y$mm[1]
  Sigma0 <- y$vv[1] / y$nn[1]
  Rtv <- array(y$vv / y$nn, dim = c(1,1,n))
  Qtv <- array(0, dim = c(1,1,n))
  
  input <- rep(1,n)
  
  kf <- Kfiltertv(
    num = n, y = y$mm, Atv = Atv, mu0 = mu0, Sigma0 = Sigma0,
    Phitv = Phitv, Ups = theta, Gam = NULL, Qtv = Qtv, Rtv = Rtv, input = input
  )
  if (logL.only) return(kf$like) else return(kf)
}

logL.ssm.OU <- function(p, y, logL.only = TRUE) {
  # p = [anc, vstep, theta, alpha]
  anc <- p[1]
  vs  <- p[2]
  theta <- p[3]
  alpha <- p[4]
  n <- length(y$mm)
  dt <- c(0, diff(y$tt))
  
  Atv   <- array(1, dim = c(1,1,n))
  Phitv <- array(exp(-alpha * dt), dim = c(1,1,n))
  mu0   <- anc
  Sigma0 <- y$vv[1] / y$nn[1]
  Rtv   <- array(y$vv / y$nn, dim = c(1,1,n))
  
  # Q = vs/(2 alpha)*(1 - exp(-2 alpha dt))
  Qtv <- array((vs / (2*alpha)) * (1 - exp(-2*alpha*dt)), dim = c(1,1,n))
  
  # input = theta*(1 - e^{-alpha dt})
  input <- theta * (1 - exp(-alpha * dt))
  
  kf <- Kfiltertv(
    num = n, y = y$mm, Atv = Atv, mu0 = mu0, Sigma0 = Sigma0,
    Phitv = Phitv, Ups = 1, Gam = NULL, Qtv = Qtv, Rtv = Rtv, input = input
  )
  if (logL.only) return(kf$like) else return(kf)
}

logL.ssm.ACDC <- function(p, y, logL.only = TRUE) {
  # p = [anc, vstep0, r]
  anc <- p[1]
  vs  <- p[2]
  r   <- p[3]
  n   <- length(y$mm)
  dt  <- c(0, diff(y$tt))
  si  <- y$tt - y$tt[1]
  
  Atv   <- array(1, dim = c(1,1,n))
  Phitv <- array(1, dim = c(1,1,n))
  mu0   <- anc
  Sigma0<- y$vv[1]/ y$nn[1]
  Rtv   <- array(y$vv / y$nn, dim = c(1,1,n))
  
  if (abs(r) < 1e-10) {
    Qtv <- array(vs * dt, dim = c(1,1,n))
  } else {
    V <- vs * (expm1(r*si) / r)
    Qtv <- array(c(0, diff(V)), dim = c(1,1,n))
  }
  
  kf <- Kfiltertv(
    num = n, y = y$mm, Atv = Atv, mu0 = mu0, Sigma0 = Sigma0,
    Phitv = Phitv, Ups = NULL, Gam = NULL, Qtv = Qtv, Rtv = Rtv, input = NULL
  )
  if (logL.only) return(kf$like) else return(kf)
}

logL.ssm.URWshift <- function(p, y, gg, logL.only = TRUE) {
  # p = [anc, vstep1..vstepN]
  nseg <- max(gg)
  anc <- p[1]
  vsv <- p[2:(nseg+1)]
  vss <- vsv[gg]
  
  n <- length(y$mm)
  dt <- c(0, diff(y$tt))
  
  Atv   <- array(1, dim = c(1,1,n))
  Phitv <- array(1, dim = c(1,1,n))
  mu0   <- anc
  Sigma0<- y$vv[1]/ y$nn[1]
  Rtv   <- array(y$vv / y$nn, dim = c(1,1,n))
  Qtv   <- array(vss * dt, dim = c(1,1,n))
  
  kf <- Kfiltertv(
    num = n, y = y$mm, Atv = Atv, mu0 = mu0, Sigma0 = Sigma0,
    Phitv = Phitv, Ups = NULL, Gam = NULL, Qtv = Qtv, Rtv = Rtv, input = NULL
  )
  if (logL.only) return(kf$like) else return(kf)
}

#############################################################
##             SSM Residuals Check Function                ##
#############################################################

checkSSMresiduals <- function(y, w, show.plot = TRUE,
                              resid.type = c("standardized", "unstandardized"),
                              use.innov = FALSE) {
  # Determine type
  resid.type <- match.arg(resid.type)
  
  # If user wants to use the innovations
  if (use.innov && !is.null(w$kf$innov)) {
    rr <- as.vector(w$kf$innov)
  } else {
    # Otherwise, predicted xp
    pred <- w$kf$xp
    rr <- y$mm - pred[1,1,]
  }
  
  if (resid.type == "standardized")
    rr <- rr / (sqrt(w$kf$Pp[1,1,]))
  
  if (show.plot) {
    par(ask = TRUE)
    plot(rr, xlab = "Index", ylab = paste(resid.type, "residuals"), main = "SSM Residuals")
    abline(h=0, lty=3)
    stats::qqnorm(rr, main = paste("QQ Plot of", resid.type, "residuals"))
    stats::qqline(rr)
    par(ask = FALSE)
  }
  invisible(rr)
}

##############################################################################
##       NEW FUNCTION: opt.ssm.URWshift                                     ##
##############################################################################

opt.ssm.URWshift <- function(y, gg, pool = TRUE, cl = list(fnscale = -1), hess = FALSE) {
  # Fit URW model that shifts step variance among segments
  if (pool) y <- pool.var(y, ret.paleoTS = TRUE)
  if (y$tt[1] != 0)
    stop("Initial time should be 0. Use as.paleoTS() or read.paleoTS() to correctly process ages.")
  
  nseg <- max(gg)
  
  # p0 = [anc, vstep1..vstepN]
  p0 <- c(y$mm[1], rep(mle.URW(y), nseg))
  names(p0) <- c("anc", paste0("vstep", 1:nseg))
  
  if (is.null(cl$parscale)) {
    ps <- rep(1, length(p0))
    names(ps) <- names(p0)
    cl$parscale <- ps
  }
  
  fit <- optim(
    p0, fn = logL.ssm.URWshift, method = "L-BFGS-B",
    lower = c(NA, rep(1e-6, nseg)), hessian = hess,
    y = y, gg = gg, control = cl
  )
  
  se <- if (hess) sqrt(diag(-1 * solve(fit$hessian))) else NULL
  
  w <- as.paleoTSfit(
    logL = fit$value, parameters = fit$par,
    modelName = "URW-shift", method = "SSM",
    K = length(fit$par), n = length(y$mm), se = se,
    convergence = fit$convergence,
    logLFunction = "logL.ssm.URWshift"
  )
  
  w$kf <- logL.ssm.URWshift(p = w$parameters, y = y, gg = gg, logL.only = FALSE)
  return(w)
}

##############################################################################
##           Modified Kfiltertv with small ridge regularization             ##
##############################################################################

Kfiltertv <- function(num, y, Atv, mu0, Sigma0, Phitv, Ups, Gam, Qtv, Rtv, input) {
  # small ridge term to avoid non-invertible innovation covariance
  ridge <- 1e-8
  
  # If no input is provided
  if (is.null(input)) {
    Q <- as.matrix(Qtv[,,1])
    R <- as.matrix(Rtv[,,1])
    Phi <- as.matrix(Phitv[,,1])
    pdim <- nrow(Phi)
    mu0 <- matrix(mu0, nrow = pdim, ncol = 1)
    Sigma0 <- matrix(Sigma0, nrow = pdim, ncol = pdim)
    y <- as.matrix(y)
    qdim <- ncol(y)
    
    xp <- array(NA, dim = c(pdim, 1, num))
    Pp <- array(NA, dim = c(pdim, pdim, num))
    xf <- array(NA, dim = c(pdim, 1, num))
    Pf <- array(NA, dim = c(pdim, pdim, num))
    innov <- array(NA, dim = c(qdim, 1, num))
    sig <- array(NA, dim = c(qdim, qdim, num))
    
    # Initialize
    xp[,,1] <- Phi %*% mu0
    Pp[,,1] <- Phi %*% Sigma0 %*% t(Phi) + Q
    
    B <- matrix(Atv[,,1], nrow = qdim, ncol = pdim)
    sigtemp <- B %*% Pp[,,1] %*% t(B) + R
    sig_mat <- (t(sigtemp) + sigtemp)/2
    if (det(sig_mat) < 1e-8) sig_mat <- sig_mat + diag(ridge, qdim)
    sig[,,1] <- sig_mat
    siginv <- solve(sig[,,1])
    K <- Pp[,,1] %*% t(B) %*% siginv
    innov[,,1] <- y[1,] - B %*% xp[,,1]
    xf[,,1] <- xp[,,1] + K %*% innov[,,1]
    Pf[,,1] <- Pp[,,1] - K %*% B %*% Pp[,,1]
    sigmat <- matrix(sig[,,1], nrow = qdim, ncol = qdim)
    like <- log(det(sigmat)) + t(innov[,,1]) %*% siginv %*% innov[,,1]
    
    # Loop forward in time
    for (i in 2:num) {
      Q <- as.matrix(Qtv[,,i])
      R <- as.matrix(Rtv[,,i])
      Phi <- as.matrix(Phitv[,,i])
      xp[,,i] <- Phi %*% xf[,,i-1]
      Pp[,,i] <- Phi %*% Pf[,,i-1] %*% t(Phi) + Q
      
      B <- matrix(Atv[,,i], nrow = qdim, ncol = pdim)
      sigma <- B %*% Pp[,,i] %*% t(B) + R
      sig_mat <- (t(sigma) + sigma)/2
      if (det(sig_mat) < 1e-8) sig_mat <- sig_mat + diag(ridge, qdim)
      sig[,,i] <- sig_mat
      
      siginv <- solve(sig[,,i])
      K <- Pp[,,i] %*% t(B) %*% siginv
      innov[,,i] <- y[i,] - B %*% xp[,,i]
      xf[,,i] <- xp[,,i] + K %*% innov[,,i]
      Pf[,,i] <- Pp[,,i] - K %*% B %*% Pp[,,i]
      sigmat <- matrix(sig[,,i], nrow = qdim, ncol = qdim)
      like <- like + log(det(sigmat)) + t(innov[,,i]) %*% siginv %*% innov[,,i]
    }
    
    like <- -0.5 * like
    return(list(xp = xp, Pp = Pp, xf = xf, Pf = Pf,
                like = like, innov = innov, sig = sig, Kn = K))
    
  } else {
    # we do have an input
    Q <- as.matrix(Qtv[,,1])
    R <- as.matrix(Rtv[,,1])
    Phi <- as.matrix(Phitv[,,1])
    pdim <- nrow(Phi)
    mu0 <- matrix(mu0, nrow = pdim, ncol = 1)
    Sigma0 <- matrix(Sigma0, nrow = pdim, ncol = pdim)
    y <- as.matrix(y)
    qdim <- ncol(y)
    
    rdim <- ncol(as.matrix(input))
    input <- matrix(input, nrow = num, ncol = rdim)
    if (is.null(Ups)) Ups <- matrix(0, nrow = pdim, ncol = rdim)
    if (is.null(Gam)) Gam <- matrix(0, nrow = qdim, ncol = rdim)
    Ups <- as.matrix(Ups)
    Gam <- as.matrix(Gam)
    
    xp <- array(NA, dim = c(pdim, 1, num))
    Pp <- array(NA, dim = c(pdim, pdim, num))
    xf <- array(NA, dim = c(pdim, 1, num))
    Pf <- array(NA, dim = c(pdim, pdim, num))
    innov <- array(NA, dim = c(qdim, 1, num))
    sig <- array(NA, dim = c(qdim, qdim, num))
    
    xp[,,1] <- Phi %*% mu0 + Ups %*% input[1,]
    Pp[,,1] <- Phi %*% Sigma0 %*% t(Phi) + Q
    B <- matrix(Atv[,,1], nrow = qdim, ncol = pdim)
    
    sigtemp <- B %*% Pp[,,1] %*% t(B) + R
    sig_mat <- (t(sigtemp) + sigtemp)/2
    if (det(sig_mat) < 1e-8) sig_mat <- sig_mat + diag(ridge, qdim)
    sig[,,1] <- sig_mat
    siginv <- solve(sig[,,1])
    K <- Pp[,,1] %*% t(B) %*% siginv
    innov[,,1] <- y[1,] - B %*% xp[,,1] - Gam %*% input[1,]
    xf[,,1] <- xp[,,1] + K %*% innov[,,1]
    Pf[,,1] <- Pp[,,1] - K %*% B %*% Pp[,,1]
    
    sigmat <- matrix(sig[,,1], nrow = qdim, ncol = qdim)
    like <- log(det(sigmat)) + t(innov[,,1]) %*% siginv %*% innov[,,1]
    
    # Loop forward
    for (i in 2:num) {
      Q <- as.matrix(Qtv[,,i])
      R <- as.matrix(Rtv[,,i])
      Phi <- as.matrix(Phitv[,,i])
      
      xp[,,i] <- Phi %*% xf[,,i-1] + Ups %*% input[i,]
      Pp[,,i] <- Phi %*% Pf[,,i-1] %*% t(Phi) + Q
      
      B <- matrix(Atv[,,i], nrow = qdim, ncol = pdim)
      sigma <- B %*% Pp[,,i] %*% t(B) + R
      sig_mat <- (t(sigma) + sigma)/2
      if (det(sig_mat) < 1e-8) sig_mat <- sig_mat + diag(ridge, qdim)
      sig[,,i] <- sig_mat
      
      siginv <- solve(sig[,,i])
      K <- Pp[,,i] %*% t(B) %*% siginv
      innov[,,i] <- y[i,] - B %*% xp[,,i] - Gam %*% input[i,]
      xf[,,i] <- xp[,,i] + K %*% innov[,,i]
      Pf[,,i] <- Pp[,,i] - K %*% B %*% Pp[,,i]
      
      sigmat <- matrix(sig[,,i], nrow = qdim, ncol = qdim)
      like <- like + log(det(sigmat)) + t(innov[,,i]) %*% siginv %*% innov[,,i]
    }
    like <- -0.5 * like
    return(list(xp = xp, Pp = Pp, xf = xf, Pf = Pf,
                like = like, innov = innov, sig = sig, Kn = K))
  }
}

