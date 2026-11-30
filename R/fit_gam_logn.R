#' @title fit_gam_logn
#' @description Fits a GAM and a lognormal model to a time series of fluxes,
#'   and calculates the cumulative flux by each method plus the trapezoidal
#'   method. Used to derive a smooth "true" time course (e.g. from DNDC model
#'   output) against which sampling schemes can be evaluated.
#' @param df A data.frame containing the time series of flux measurements
#' @param t Name of the column in `df` giving time since the start of the
#'   time series (e.g. seconds since fertiliser application)
#' @param Fn2o Name of the column in `df` giving the flux value
#' @return A list with elements `t_mean`, `Fn2o_mean` (the time series of
#'   arithmetic means), `Fcum_trap` (cumulative flux by trapezoidal
#'   integration), `Fpred_gam`/`Fcum_gam` (GAM-predicted time series and
#'   cumulative flux), and `delta`/`k`/`alpha`/`Fpred_logn`/`Fcum_logn` (the
#'   fitted lognormal parameters, predicted time series, and cumulative flux)
#' @details Falls back to a linear model if the GAM fit fails, and to
#'   moment-matching if the lognormal `fitdist` fails.
#' @export
fit_gam_logn <- function(df, t, Fn2o) {
  df <- units::drop_units(df)
  # get arithmetic mean of flux at each time point
  Fn2o_mean <- aggregate(df[[Fn2o]], by = list(df[[t]]), FUN = mean)
  # rename agg outputs for time series of ch means
  t_mean <- Fn2o_mean[["Group.1"]]
  Fn2o_mean <- Fn2o_mean[["x"]]

  # time point to accumulate over
  t_cum <- 25 * secs_per_day

  # 1. Calculate cumulative flux by trapezoidal method
  Fcum_trap <- caTools::trapz(c(t_mean, t_cum), c(Fn2o_mean, 0))

  # 2. Calculate cumulative flux for dndc output by gam method
  x <- t_mean
  result <- try(mod.gam <- mgcv::gam(Fn2o_mean ~ s(x, bs = "cr")))
  # fitted model predictions
  adf <- data.frame(x = t_cum)
  if (inherits(result, "try-error")) { # fit gam didn't work
    # use lm instead
    mod.lm <- lm(Fn2o_mean ~ x)
    Fpred_gam <- predict(mod.lm, se = FALSE)
    Fcum_gam  <- predict(mod.lm, adf, se = FALSE)
  } else { # use fit dist parameters
    Fpred_gam <- mgcv::predict.gam(mod.gam, se = FALSE)
    Fcum_gam  <- mgcv::predict.gam(mod.gam, adf, newdata.guaranteed = TRUE, se = FALSE)
  }

  # 3. Calculate cumulative flux for dndc output by lognormal method
  result <- try(fit <- fitdistrplus::fitdist(t_mean, "lnorm", weights = as.integer(Fn2o_mean * 1e6 + 1)))
  if (inherits(result, "try-error")) { # fitdist didn't work
    # weighted log-moments fallback (t_mean, not t - t is just the column name)
    w <- Fn2o_mean + 1
    delta <- weighted.mean(log(t_mean), w)
    k     <- sqrt(sum(w * (log(t_mean) - delta)^2) / (sum(w) - 1))
  } else { # use fit dist parameters
    delta <- as.numeric(fit$estimate["meanlog"])
    k     <- as.numeric(fit$estimate["sdlog"])
  }
  Fpred_logn <- dlnorm(t_mean, delta, k)
  fit <- lm(Fn2o_mean ~ 0 + Fpred_logn)
  alpha <- as.numeric(coef(fit))
  # fitted model predictions
  Fpred_logn <- Fpred_logn * alpha
  # predicted cumulative flux
  Fcum_logn <- plnorm(t_cum, delta, k) * alpha

  return(list(
    t_mean = t_mean, Fn2o_mean = Fn2o_mean, Fcum_trap = Fcum_trap,
    Fpred_gam = Fpred_gam, Fcum_gam = Fcum_gam,
    delta = delta, k = k, alpha = alpha,
    Fpred_logn = Fpred_logn, Fcum_logn = Fcum_logn
  ))
}
