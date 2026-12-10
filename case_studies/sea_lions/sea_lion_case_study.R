# prep workspace ---------------------------------------------------------- ####
source(here::here("functions/utility_functions.R"))
sourceDir("functions")
load_lib(here, dplyr, mvnfast, parallel, terra, ggplot2, viridis, RColorBrewer, tidyr)

# define case study directories
path_case_study <- "case_studies/sea_lions"
path_results <- "case_studies/sea_lions/results"
path_figures <- "case_studies/sea_lions/figures"

# Prepare data ------------------------------------------------------------ ####

# import data 
hbfull <- rast(here(path_case_study, "aleut_habitat.grd"))
tracks <- read.csv(here(path_case_study, "SSLpreddat.csv")) %>% 
  mutate(time = as.POSIXct(time)) %>% 
  vect(geom = c("x","y"), crs = crs(hbfull))

# Change the resolution and extent from m to km
crs <- gsub("units=m","units=km",crs(hbfull, T))
r <- rast(nrows = nrow(hbfull), ncols = ncol(hbfull),
          ext = as.vector(ext(hbfull))/1000,
          crs = crs) # define template raster

# standardise projections
hbfull <- project(hbfull, r)     # transform raster
tracks <- project(tracks, r) %>% # transform tracks
  as.data.frame(geom = "XY")

# drop distance to shelf due to colliniarity with distance to SSL sites
hbfull <- hbfull[[c("bathy", "slope", "d2site")]]

# fit Langevin BBIS - single fit ------------------------------------------ ####
ncores <- 10
M <- 25
dt_max <- 0.01

# quick single fit
out <- fit_langevin_bbis(tracks, hbfull, 
                         M = M,
                         dt_max = dt_max, 
                         dt_units = "hours",
                         ncores = ncores, 
                         fixed_sampling = FALSE) 

# fit Langevin BBIS - dt_max & M refits ----------------------------------- ####
# define fitting criteria
ncores <- 10
Ms <- c(25, 50, 100)
deltas <- exp(seq(log(0.01), log(25), length.out = 30))
nrefits <- 10

# number of pars 
npar <- nlyr(hbfull) + 1
# add 1 column to track dt_max
params <- matrix(NA, ncol = npar + 2, nrow = nrefits * length(deltas))


for (M in Ms){  
  for (k in 1:length(deltas)) {  
    for (i in 1:nrefits) {  
      delta_max <- deltas[k]
      
      print(sprintf("Fitting M = %s, delta_max = %.4f, refit = %s",M, delta_max, i))
      # fit
      out <- fit_langevin_bbis(tracks, hbfull, 
                               M = M,
                               dt_max = delta_max, 
                               dt_units = "hours",
                               ncores = ncores, 
                               fixed_sampling = FALSE) 
      # store outputs (par + delta_max)
      params[(k - 1L) * nrefits + i, ] <- c(out$par, delta_max, as.numeric(out$time, units = "secs"))
      
      
    }
  }
  # convert to data.frame 
  as.data.frame(params) %>% 
    # update names 
    setNames(c(paste0("beta", seq_len(npar - 1L)), "gammasq", "delta_max", "time")) %>% 
    # save
    save(file =
           sprintf("%s/sea_lion_deltamax_studyM=%s.Rda",
                   path_results, M))
}

# generate summary plots -------------------------------------------------- ####
load_lib(ggplot2, dplyr, tidyr, patchwork, scales)

# import estimates
objs <- load(here(path_results, "sea_lion_deltamax_studyM=25.Rda"))
df25 <- get(objs)

objs <- load(here(path_results, "sea_lion_deltamax_studyM=50.Rda"))
df50 <- get(objs)

objs <- load(here(path_results, "sea_lion_deltamax_studyM=100.Rda"))
df100 <- get(objs)

# combine all data
df_all <- bind_rows(
  mutate(df25, M = "M=25"),
  mutate(df50, M = "M=50"),
  mutate(df100, M = "M=100")
) %>% 
  pivot_longer(
    cols = c(beta1, beta2, beta3, gammasq),
    names_to = "par",
    values_to = "mu"
  ) %>% 
  mutate(
    par = dplyr::recode_factor(
      par,
      beta1   = '"Bathymetry"',
      beta2   = '"Slope"',
      beta3   = '"Distance to SSL sites"',
      gammasq = 'gamma^2'
    )
  )

z <- qnorm(0.95)

# summarise estimates (median, sd, & confidence intervals)
sum_all <- df_all %>%
  group_by(par, delta_max, M) %>%
  summarise(
    sd = sd(mu),
    mu = median(mu),
    .groups = "drop"
  ) %>% 
  mutate(
    lo = mu - z * sd,
    hi = mu + z * sd
  )

# Michelot 2019 estimates
michelot_par_est <- data.frame(
  par = c('"Bathymetry"', '"Slope"', '"Distance to SSL sites"', "gamma^2"),
  mu = c(1.34e-4, 0.76e-3, -2.06e-5, 12.4),
  lo = c(0.004e-4, -1.74e-3, -3.07e-5, 11.9),
  hi = c(2.72e-4, 3.25e-3, -1.05e-5, 12.8)
)


michelot_par_est <- bind_rows(
  mutate(michelot_par_est, delta_max = min(sum_all$delta_max)),
  mutate(michelot_par_est, delta_max = max(sum_all$delta_max))
)

# levels for legend
M_levels <- c("M=25", "M=50", "M=100")

# plot
p_delta <- ggplot(sum_all, aes(x = delta_max, y = mu)) +
  # Michelot 2019 estimates
  geom_ribbon(
    data = michelot_par_est,
    aes(x = delta_max, ymin = lo, ymax = hi),
    inherit.aes = FALSE,
    fill = "grey20",
    alpha = 0.1,
    show.legend = FALSE
  ) +
  geom_line(
    data = michelot_par_est,
    aes(x = delta_max, y = mu),
    inherit.aes = FALSE,
    colour = "grey20",
    linetype = "dashed",
    alpha = 0.5,
    show.legend = FALSE
  ) +
  
  # BBIS estimates
  geom_point(
    data = df_all,
    aes(color = factor(M, levels = M_levels)),
    alpha = 0.15,
    stroke = NA,
    show.legend = FALSE
  ) +
  geom_line(
    aes(
      color = factor(M, levels = M_levels),
      linetype = factor(M, levels = M_levels)
    ),
    linewidth = 0.7
  ) +
  
  facet_wrap(
    ~ par,
    scales = "free",
    labeller = label_parsed
  ) +
  
  scale_x_log10() +
  
  # blue -> red
  scale_color_manual(
    values = c(
      "M=25" = "#2C7BB6",
      "M=50" = "#7B3294",
      "M=100" = "#D7191C"
    ),
    breaks = M_levels,
    name = NULL
  ) +
  scale_linetype_manual(
    values = c(
      "M=25" = "33",
      "M=50" = "55",
      "M=100" = "solid"
    ),
    breaks = M_levels,
    name = NULL
  ) +
  
  labs(
    x = expression(Delta[max]),
    y = expression(Estimate)
  ) +
  
  theme_bw()

# save
ggsave(here(path_figures, "sea_lion_deltamax_estimates.png"),
       p_delta, width = 8, height = 6)


# Utilisation distribution maps (Figure 11) ------------------------------- ####

# filtered Steller sea lion locations (km) for the overlaid points
loc_df <- select(tracks, x, y)

# covariate stack on the km grid (bathy, slope, d2site, d2shelf), as built above
cov_stack <- crop(hbfull, buffer(ext(loc_df), lonlat = F, 0.02))

# BBIS beta estimates at Delta_max = 0.01, M = 100 (median over replicates),
# in covlist0 / cov_stack layer order
beta_bbis <- df100 %>%
  filter(delta_max == min(delta_max)) %>%
  summarise(across(c(beta1, beta2, beta3), median)) %>%
  as.numeric()

# Michelot et al. (2019) EM estimates (langevinUD fit)
beta_em <- michelot_par_est$mu[1:3]  # c(1.386441e-04, 9.205626e-02, -2.469842e-05, 3.566714e-06)
# beta_em <- c(1.386441e-04, 9.205626e-02, -2.469842e-05, 3.566714e-06)

# stationary UDs: nu(x) proportional to exp(sum_k beta_k c_k(x)), normalised to sum 1
ud_bbis  <- ud_from_beta(beta_bbis, cov_stack)
ud_em    <- ud_from_beta(beta_em,   cov_stack)
ud_ratio <- ud_bbis/ud_em 

# raster -> data frame for geom_raster
rast_to_df <- function(r) {setNames(as.data.frame(r, xy = TRUE), c("x", "y", "value"))}

ud_panel <- function(r, title, trans = "identity", limits = NULL,
                     labels = label_scientific(digits = 1), box = NULL) {
  # box: optional SpatExtent drawn as an outline (e.g. the area cropped to in another panel)
  ggplot(rast_to_df(r), aes(x, y, fill = value)) +
    geom_raster() +
    geom_point(data = loc_df, aes(x, y), inherit.aes = FALSE,
               alpha = 0.3, size = 0.1, stroke = NA, colour = "white") +
    {if (!is.null(box)) annotate("rect", xmin = xmin(box), xmax = xmax(box),
                                 ymin = ymin(box), ymax = ymax(box),
                                 fill = NA, colour = "white", linewidth = 0.2)} +
    scale_fill_viridis_c(name = title, trans = trans, limits = limits,
                         na.value = "transparent", 
                         labels   = labels) +
    coord_equal(expand = FALSE) +
    labs(x = "Easting (km)", y = "Northing (km)") +
    theme_bw()
}


# shared colour range for the two UDs
lim_ud <- c(0, max(c(values(ud_bbis), values(ud_em)), na.rm = TRUE))
# area shown in panel c), outlined in panels a) and b)
ud_ratio_crop <- crop_aspect(ud_ratio, ymin = 400)
p_bbis  <- ud_panel(ud_bbis, limits = lim_ud, title = expression(nu), box = ext(ud_ratio_crop)) + #  expression(nu[DGE]))
  labs(x = NULL, subtitle = expression("a)"~nu[DGE])) +
  theme(plot.subtitle = element_text(hjust = -0.4))
p_em    <- ud_panel(ud_em,  limits = lim_ud, title = expression(nu), box = ext(ud_ratio_crop)) + # expression(nu[EM]))
  labs(x = NULL, y = NULL, subtitle = expression("b)"~nu[EM])) +
  theme(plot.subtitle = element_text(hjust = -0.22))

p_ratio <- ggplot(rast_to_df(ud_ratio_crop), aes(x, y, fill = value)) +
  geom_raster() +
  geom_contour(aes(z = value), breaks = c(1),
               colour = "grey", linewidth = 0.3) + 
  scale_fill_ratio(range(values(ud_ratio_crop)),
                   transform = "log10",
                   name = expression(nu[DGE] / nu[EM]),
                   breaks = c(1e-10, 1e-8, 1e-6, 1e-4, 1e-2, 1),
                   labels = c(1e-10, 1e-8, 1e-6, 1e-4, 1e-2, 1)) +
  coord_equal(expand = FALSE) +
  labs(x = "Easting (km)", y = "Northing (km)",
       subtitle = expression("c)" ~ nu[DGE] / nu[EM])) +
  theme_bw() +
  theme(plot.subtitle = element_text(hjust = -0.31))

# combine
fig_ud <- (p_bbis + p_em + plot_layout(guides = "collect")) / 
  (p_ratio + patchwork::plot_spacer() + plot_layout(widths = c(1, 0.5)))

ggsave(here(path_figures, "sea_lion_UD_figure11.pdf"),
       fig_ud, width = 6, height = 4, device = cairo_pdf); browseURL(here(path_figures, "sea_lion_UD_figure11.pdf"))

# Spatial covariate maps -------------------------------------------------- ####
# the three modelled covariates on the same cropped km grid as the UD maps
# (cov_stack), with the same locations overlaid; names as in the estimate plot
cov_labs <- c(bathy  = "Bathymetry (m)",
              slope  = "Slope",
              d2site = "Distance to SSL sites (m)")

p_covs <- Map(function(cov, lab, tag) {
  ud_panel(cov_stack[[cov]], title = NULL,
           labels = label_number(big.mark = ",")) +
    labs(subtitle = sprintf("%s) %s", tag, lab)) +
    theme(plot.title.position = "plot")   # subtitle flush with the y axis label
}, names(cov_labs), cov_labs, letters[seq_along(cov_labs)])

# y axis title on the first panel only
p_covs[-1] <- lapply(p_covs[-1], function(p) p + labs(y = NULL))
fig_covs   <- wrap_plots(p_covs, nrow = 1)

ggsave(here(path_figures, "sea_lion_covariates.pdf"),
       fig_covs, width = 10, height = 2.3, device = cairo_pdf); #browseURL(here(path_figures, "sea_lion_covariates.pdf"))

# # Plots ------------------------------------------------------------------- ####
# # prep workspace
# load_lib(ggplot2, dplyr, tidyr, patchwork)
# 
# # import estimates
# load(here(path_results, "sea_lion_deltamax_studyM=25.Rda"))
# load(here(path_results, "sea_lion_deltamax_studyM=50.Rda"))
# load(here(path_results, "sea_lion_deltamax_studyM=100.Rda"))
# 
# ## Estimates vs Delta_max ####
# # combine the M = 25/50/100 runs and stack the displayed parameters:
# # bathymetry = beta1, distance to sites = beta3, slope = beta2, gamma^2 = gammasq
# # (beta4, distance to shelf, is not shown)
# params_long <- bind_rows(df25  %>% mutate(M = "M=25"),
#                          df50  %>% mutate(M = "M=50"),
#                          df100 %>% mutate(M = "M=100")) %>%
#   pivot_longer(c(beta1, beta3, beta2, gammasq),
#                names_to = "param", values_to = "value") %>%
#   mutate(param = factor(param, levels = c("beta1", "beta3", "beta2", "gammasq")),
#          M     = factor(M,     levels = c("M=25", "M=50", "M=100")))
# 
# # median estimate per delta_max for the summary lines
# params_med <- params_long %>%
#   group_by(param, M, delta_max) %>%
#   summarise(mu = median(value), .groups = "drop")
# 
# # Michelot et al. (2019), Table 1 'All individuals': estimate and 95% CI.
# # table scalings: beta1 (x1e-4), beta2 (x1e-3), beta3 (x1e-5), gamma^2 (x1)
# michelot <- data.frame(
#   param = factor(c("beta1", "beta2", "beta3", "gammasq"),
#                  levels = c("beta1", "beta3", "beta2", "gammasq")),
#   est = c(1.34e-4,  0.76e-3, -2.06e-5, 12.4),
#   lo  = c(0.004e-4, -1.74e-3, -3.07e-5, 11.9),
#   hi  = c(2.72e-4,   3.25e-3, -1.05e-5, 12.8))
# michelot <- rbind(mutate(michelot, x = 0.01),
#       mutate(michelot, x = 25))
# 
# # parsed facet-strip labels
# param_labs <- as_labeller(c(beta1   = "Bathymetry",
#                             beta3   = "Distance~to~SSL~sites",
#                             beta2   = "Slope",
#                             gammasq = "gamma^2"), label_parsed)
# 
# p_delta <- ggplot() +
#   geom_ribbon(data = michelot, aes(x, est, ymin = lo, ymax = hi),
#               fill = "grey80", alpha = 0.5) + 
#   geom_line(data = michelot, aes(x, est),
#             colour = "grey40", linetype = "dashed") + 
#   geom_point(data = params_long, aes(delta_max, value, colour = M), alpha = 0.12) +
#   geom_line(data = params_med, aes(delta_max, mu, colour = M, linetype = M)) +
#   facet_wrap(~ param, scales = "free_y", labeller = param_labs) +
#   scale_x_log10() +
#   scale_colour_manual(values = c("M=25"  = "#3B6DB5",
#                                  "M=50"  = "#7B3FA0",
#                                  "M=100" = "#D62728")) +
#   scale_linetype_manual(values = c("M=25"  = "dashed",
#                                    "M=50"  = "longdash",
#                                    "M=100" = "solid")) +
#   labs(x = expression(Delta[max]), y = "Estimate", colour = NULL, linetype = NULL) +
#   theme_bw()
# p_delta
# 
# 