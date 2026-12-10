#' Trend of coefficient estimates with the fix interval
#'
#' Per method x coef x unit (CV fold or simulation replicate): least-squares
#' slope b of the estimate on log2(interval / ref_interval), i.e. the change in
#' beta per doubling of the fix interval. Oriented by the sign of a reference
#' value: s = b * sign(ref), so s > 0 = moving away from 0 and s < 0 = shrinking
#' toward 0. Also the relative trend r = s / mean(|beta|) over the unit's
#' intervals: change per doubling as a share of the unit's typical |beta|. r is
#' scale-free, so units that differ in level but shrink alike (an influential
#' animal) agree on r, and comparable across coefs; where beta stays one sign it is
#' ~ the slope of log|beta| (d log|beta| = d beta / |beta|), but it is continuous
#' through 0, as the denominator is an average over intervals rather than one
#' (possibly ~0) value. n_cross = units whose beta changes sign across intervals.
#' Then mean +/- SE over units, per coef and pooled over coefs (per unit: mean s
#' (r) over the unflagged coefs; then mean +/- SE over units).
#'
#' @param est          data.frame method, coef, unit, interval, beta (one row each;
#'                     non-finite betas are dropped, >= 2 intervals needed per unit)
#' @param ref          data.frame method, coef, ref (orienting value, e.g. the mean
#'                     estimate or the true beta), flag (TRUE = sign undefined:
#'                     s reported as NA and the coef left out of the pooled index)
#' @param se_fun       SE over units: jack_se() for leave-one-out folds, or the
#'                     ordinary sd / sqrt(n) for independent replicates
#' @param ref_interval interval of the origin of the log2 axis
#' @return list(unit = per-unit b, s and r, coef = per-coef summary, pooled = per method)
beta_trend <- function(est, ref, se_fun = jack_se, ref_interval = 3) {
  # closed-form least-squares slope
  ls_slope <- function(x, y) sum((x - mean(x)) * (y - mean(y))) / sum((x - mean(x))^2)
  # slopes per unit
  unit <- est %>%
    filter(is.finite(beta)) %>%
    mutate(x = log2(interval / ref_interval)) %>%
    group_by(method, coef, unit) %>%
    filter(n_distinct(x) >= 2) %>%
    summarise(b = ls_slope(x, beta),
              scale = mean(abs(beta)),                             # typical |beta| of the unit
              same_sign = n_distinct(sign(beta)) == 1,             # never crosses 0
              n_interval = n_distinct(x), .groups = "drop") %>%
    left_join(ref, by = c("method", "coef")) %>%
    mutate(s = b * sign(ref),
           r_b = b / scale,                                        # unoriented (flagged coefs)
           r = s / scale)
  # per coef: mean +/- SE over units; s not meaningful where the sign is undefined
  coef_sm <- unit %>%
    group_by(method, coef, ref, flag) %>%
    summarise(n = n(), n_cross = sum(!same_sign), b_mean = mean(b), b_se = se_fun(b),
              s_mean = mean(s), s_se = se_fun(s),
              r_b_mean = mean(r_b), r_b_se = se_fun(r_b),
              r_mean = mean(r), r_se = se_fun(r), .groups = "drop") %>%
    mutate(s_mean = ifelse(flag, NA_real_, s_mean),
           s_se   = ifelse(flag, NA_real_, s_se),
           r_mean = ifelse(flag, NA_real_, r_mean),
           r_se   = ifelse(flag, NA_real_, r_se),
           z_b = b_mean / b_se, z_s = s_mean / s_se, z_r = r_mean / r_se)
  # pooled over the unflagged coefs: per unit first, then over units
  pooled <- unit %>%
    filter(!flag) %>%
    group_by(method, unit) %>%
    summarise(s = mean(s), r = mean(r), n_coef = n(), .groups = "drop") %>%
    group_by(method) %>%
    summarise(n = n(), n_coef = max(n_coef), s_mean = mean(s), s_se = se_fun(s),
              r_mean = mean(r), r_se = se_fun(r),
              .groups = "drop") %>%
    mutate(z_s = s_mean / s_se, z_r = r_mean / r_se)
  list(unit = unit, coef = coef_sm, pooled = pooled)
}

#' Plot of beta_trend(): oriented trend s (or relative trend r) +/- 2 SE per coef
#' by method (b, or b / mean|beta| for r, for coefs with an undefined sign, hollow),
#' pooled index in its own panel
#'
#' @param coef_sm, pooled  beta_trend()$coef and $pooled (e.g. read back from csv)
#' @param method_title, coef_title  label functions of the calling script
#' @param dodge  horizontal spread of the methods
#' @param stat   "s" (change in beta per doubling) or "r" (s / mean|beta|)
#' @return ggplot
plot_beta_trend <- function(coef_sm, pooled, method_title, coef_title, dodge = 0.5,
                            stat = c("s", "r")) {
  stat <- match.arg(stat)
  if (stat == "r") {
    coef_sm <- mutate(coef_sm, s_mean = r_mean, s_se = r_se, b_mean = r_b_mean, b_se = r_b_se)
    pooled  <- mutate(pooled, s_mean = r_mean, s_se = r_se)
  }
  pp <- bind_rows(
    coef_sm %>%
      mutate(panel = "Per covariate", coef = coef_title(coef),
             value = ifelse(flag, b_mean, s_mean), se = ifelse(flag, b_se, s_se),
             stat = ifelse(flag, "b (sign undefined)", "s")),
    pooled %>%
      mutate(panel = "Pooled", coef = "Pooled", flag = FALSE,
             value = s_mean, se = s_se, stat = "s")) %>%
    mutate(method = method_title(method),
           panel = factor(panel, c("Per covariate", "Pooled")))
  y_lab <- if (stat == "s") "Change per doubling of fix interval\n(s > 0: away from 0; s < 0: toward 0)" else
    "Change per doubling / mean |beta|\n(r > 0: away from 0; r < 0: toward 0)"
  ggplot(pp, aes(coef, value, colour = method, shape = stat)) +
    geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey70") +   # no trend
    geom_pointrange(aes(ymin = value - 2 * se, ymax = value + 2 * se),
                    position = position_dodge(width = dodge), size = 0.2) +
    scale_colour_viridis_d(end = 0.9) +
    scale_shape_manual(values = c(s = 16, `b (sign undefined)` = 1),
                       breaks = c("s", "b (sign undefined)")) +
    guides(shape = if (any(coef_sm$flag)) "legend" else "none") +  # only needed with flags
    facet_grid(~ panel, scales = "free_x", space = "free_x") +
    labs(x = NULL, colour = "Method", shape = NULL, y = y_lab) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}
