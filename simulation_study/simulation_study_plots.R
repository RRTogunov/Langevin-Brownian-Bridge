# Simulation study plots
# setup workspace --------------------------------------------------------- ####
library(here)
# load custom functions
source(here("functions/utility_functions.R"))
sourceDir(here("functions"))
# Load necessary packages
load_lib(dplyr, tidyr, stringr,          # data
         mvnfast, ambient,               # simulate example track
         ggplot2, scales, patchwork)     # plots

# settings ---------------------------------------------------------------- ####
sim_result_dir <- here("simulation_study/outputs")

# custom functions
# standardise output file names: out("Tmax_estimates.png") etc.
out <- function(suffix) file.path(results_dir, paste0("sim_study_", suffix))
# format method title
method_title <- function(method) {
  case_when(method == "bbis"  ~ "DGE",
            method == "euler" ~ "EM",
            method == "ssf"   ~ "SSF")
}
# plotmath labels per parameter (parsed by label_parsed)
coef_label <- function(par) {
  case_when(par == "beta1"   ~ "beta[1]",
            par == "beta2"   ~ "beta[2]",
            par == "beta3"   ~ "beta[3]",
            par == "gammasq" ~ "gamma^2")
}

# truth per parameter (beta, speed are set by the simulation script)
speed <- 5              # speed parameter for Langevin model
beta  <- c(4, 2, -0.1)  # covariate coefficients
true_pars <- data.frame(par  = c("beta1", "beta2", "beta3", "gammasq"),
                        true = c(beta[1], beta[2], beta[3], speed))

# long format + truth + titles; one row per sim x method x factor x parameter
to_long <- function(df) {
  df %>%
    pivot_longer(c(beta1, beta2, beta3, gammasq),
                 names_to = "par", values_to = "estimate") %>%
    left_join(true_pars, by = "par") %>%
    mutate(method = method_title(method),
           par    = coef_label(par))
}

# define plot specs ------------------------------------------------------- ####
results_dir <- here("simulation_study/figures")
dodge       <- 0.4
make_path(results_dir)

# Sim 1: varying delta_t, fixed number of observations -------------------- ####
# as Tmax grows the fix spacing grows with it (same n_obs); x-axis shows both:
# Tmax in days (top line) and delta (time between observations) in hours (bottom line)
# change titles
pp_s1 <- read.csv(file.path(sim_result_dir, "varying_thin_estimates.csv")) %>%
  to_long() %>%
  mutate(x = reorder(paste0(floor(Tmax / 24), "\n", delta), Tmax))
# stacked axis title matching the stacked tick labels
s1_xlab <- expression(atop(T[max] ~ "(days)", Delta[t] ~ "(hours)"))

# generate plot
p_s1 <- ggplot(pp_s1, aes(factor(x), estimate, colour = method, fill = method)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "black") +  # zero line
  geom_boxplot(outlier.size = 0.3, alpha = 0.4,
               outlier.stroke = 0.3,
               linewidth = 0.3,
               position = position_dodge(width = 0.8)) +
  # reference line
  geom_hline(aes(yintercept = true, linetype = "True\nvalue"), colour = "#C43733") +   # truth
  scale_linetype_manual(name = NULL, values = c("True\nvalue" = "dashed")) +
  guides(colour   = guide_legend(order = 1),  # method legend above truth line
         fill     = guide_legend(order = 1),
         linetype = guide_legend(order = 2, override.aes = list(colour = "#C43733"))) +
  scale_colour_viridis_d(end = 0.45) +
  scale_fill_viridis_d(end = 0.45) +
  facet_wrap(~ par, scales = "free_y", labeller = label_parsed) +
  labs(x = s1_xlab, y = "Estimate",
       colour = "Method", fill = "Method") +
  theme_bw()
# p_s1

# save
ggsave(out("sim_vary_Tmax.png"), p_s1, width = 7, height = 4); #browseURL(out("sim_vary_Tmax.png"))

# Sim 2: varying delta_t, fixed maximum time ------------------------------ ####
# Tmax fixed, so coarser delta means fewer fixes; x-axis shows both:
# delta in hours (top line) and number of observations, Tmax / delta (bottom line)
# change titles
pp_s2 <- read.csv(file.path(sim_result_dir, "varying_thin_estimates_fixed_Tmax.csv")) %>%
  to_long() %>% 
  mutate(x = reorder(paste0(delta, "\n", label_comma()(Tmax / delta)), delta))
# stacked axis title matching the stacked tick labels
s2_xlab <- expression(atop(Delta[t] ~ "(hours)", "Number of observations"))

# generate plot
p_s2 <- ggplot(pp_s2, aes(factor(x), estimate, colour = method, fill = method)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "black") +  # zero line
  geom_boxplot(outlier.size = 0.3, alpha = 0.4,
               outlier.stroke = 0.3,
               linewidth = 0.3,
               position = position_dodge(width = 0.8)) +
  # reference line
  geom_hline(aes(yintercept = true, linetype = "True\nvalue"), colour = "#C43733") +   # truth
  scale_linetype_manual(name = NULL, values = c("True\nvalue" = "dashed")) +
  guides(colour   = guide_legend(order = 1),  # method legend above truth line
         fill     = guide_legend(order = 1),
         linetype = guide_legend(order = 2, override.aes = list(colour = "#C43733"))) +
  scale_colour_viridis_d(end = 0.45) +
  scale_fill_viridis_d(end = 0.45) +
  facet_wrap(~ par, scales = "free_y", labeller = label_parsed) +
  labs(x = s2_xlab, y = "Estimate",
       colour = "Method", fill = "Method") +
  theme_bw()
# p_s2

# save
ggsave(out("sim_vary_delta_fixedTmax.png"), p_s2, width = 7, height = 4); #browseURL(out("sim_vary_delta_fixedTmax.png"))

# Sim 3: varying number of bridges (M) ------------------------------------ ####
# more bridges = more Monte-Carlo integration samples; BBIS-only (Euler/SSF
# don't use M). x-axis is M.
# change titles
pp_s3 <- read.csv(file.path(sim_result_dir, "varying_M_estimates.csv")) %>%
  to_long() %>% 
  mutate(M = ifelse(method == "DGE", M, "NA"))
pp_s3$M <- factor(pp_s3$M, unique(pp_s3$M))
# generate plot
p_s3 <- ggplot(pp_s3, aes(factor(M), estimate, colour = method, fill = method)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "black") +   # zero line
  geom_boxplot(outlier.size = 0.3, alpha = 0.4,
               outlier.stroke = 0.3,
               linewidth = 0.3,
               # fill = viridisLite::viridis(1, end = 0.45), 
               alpha = 0.4) +
  scale_colour_viridis_d(end = 0.45) +
  scale_fill_viridis_d(end = 0.45) +
  # reference line
  geom_hline(aes(yintercept = true, linetype = "True\nvalue"), colour = "#C43733") +   # truth
  scale_linetype_manual(name = NULL, values = c("True\nvalue" = "dashed")) +
  guides(colour   = guide_legend(order = 1),  # method legend above truth line
         fill     = guide_legend(order = 1),
         linetype = guide_legend(order = 2, override.aes = list(colour = "#C43733"))) +
  facet_wrap(~ par, scales = "free_y", labeller = label_parsed) +
  labs(x = "M (number of bridges)", y = "Estimate",
       colour = "Method", fill = "Method") +
  theme_bw()
p_s3

# save
ggsave(out("sim_vary_M.png"), p_s3, width = 7, height = 4); #browseURL(out("sim_vary_M.png"))

# Sim 4: varying number of nodes per bridge (N) --------------------------- ####
# more nodes = finer discretisation of each bridge; BBIS-only. x-axis shows both:
# time between nodes in min (top line) and N, nodes per bridge (bottom line)
# change titles
pp_s4 <- read.csv(file.path(sim_result_dir, "varying_N_estimates.csv")) %>%
  to_long() %>% 
  mutate(N = reorder(ifelse(method == "DGE", 
                            paste0(delta * 60 / (N + 1), "\n", N),  # node spacing (min) & N
                            "NA"),
                     ifelse(method == "DGE", N, -Inf)))  # order: NA, then increasing N
# stacked axis title matching the stacked tick labels
s4_xlab <- expression(atop("Time between nodes (min)", "N (nodes per bridge)"))

# generate plot
p_s4 <- ggplot(pp_s4, aes(factor(N), estimate, colour = method, fill = method)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "black") +   # zero line
  geom_boxplot(outlier.size = 0.3, alpha = 0.4,
               outlier.stroke = 0.3,
               linewidth = 0.3,
               # fill = viridisLite::viridis(1, end = 0.45),
               alpha = 0.4) +
  scale_colour_viridis_d(end = 0.45) +
  scale_fill_viridis_d(end = 0.45) +
  # reference line
  geom_hline(aes(yintercept = true, linetype = "True\nvalue"), colour = "#C43733") +   # truth
  scale_linetype_manual(name = NULL, values = c("True\nvalue" = "dashed")) +
  guides(colour   = guide_legend(order = 1),  # method legend above truth line
         fill     = guide_legend(order = 1),
         linetype = guide_legend(order = 2, override.aes = list(colour = "#C43733"))) +
  facet_wrap(~ par, scales = "free_y", labeller = label_parsed) +
  # labs(x = "N (nodes per bridge)", y = "Estimate",
  labs(x = s4_xlab, y = "Estimate",
       colour = "Method", fill = "Method") +
  theme_bw()
# p_s4

# save
ggsave(out("sim_vary_N.png"), p_s4, width = 7, height = 4); #browseURL(out("sim_vary_N.png"))

# compute time plot ------------------------------------------------------- ####
# summarise compute & iteration times 
{
  pp_s1_sum <- group_by(pp_s1, Tmax) %>% 
    filter(method == "DGE") %>% 
    summarise(mean_dt = round(mean(dt.1)),
              mean_it = round(mean(iterations)),
              med_it = median(iterations))
  pp_s2_sum <- group_by(pp_s2, delta) %>% 
    filter(method == "DGE") %>% 
    summarise(mean_dt = round(mean(dt.1)),
              mean_it = round(mean(iterations)),
              med_it = median(iterations))
  pp_s3_sum <- group_by(pp_s3, M) %>% 
    filter(method == "DGE") %>% 
    summarise(mean_dt = round(mean(dt.1)),
              mean_it = round(mean(iterations)),
              med_it = median(iterations))
  pp_s4_sum <- group_by(pp_s4, N) %>% 
    filter(method == "DGE") %>% 
    summarise(mean_dt = round(mean(dt.1)),
              mean_it = round(mean(iterations)),
              med_it = median(iterations))
}

# compute time plots
{
  # "Simulation study I: Varied time span"
  pp_comp1 <- ggplot(filter(pp_s1, method == "DGE"), 
         aes(x = factor(x), y = dt.1)) + 
    geom_boxplot(outlier.size = 0.3, outlier.stroke = 0.3,
                 linewidth = 0.3, fill = "gray") + 
    # geom_text(data = pp_s1_sum,
    #           aes(y = Inf, label = sprintf("%s s", mean_dt)),
    #           vjust = 1) + 
    labs(x = s1_xlab, y = "Time (seconds)")
  # "Simulation study II: Varied time scale")
  pp_comp2 <- ggplot(filter(pp_s2, method == "DGE"), 
         aes(x = factor(x), y = dt.1)) + 
    geom_boxplot(outlier.size = 0.3, outlier.stroke = 0.3,
                 linewidth = 0.3, fill = "gray") + 
    # geom_text(data = pp_s2_sum,
    #           aes(y = Inf, label = sprintf("%s s", mean_dt)),
    #           vjust = 1) + 
    labs(x = s2_xlab, y = "Time (seconds)")
  # "Convergence analysis I: Varied number of bridges") 
  pp_comp3 <- ggplot(filter(pp_s3, method == "DGE"), 
         aes(x = factor(M), y = dt.1)) + 
    geom_boxplot(outlier.size = 0.3, outlier.stroke = 0.3,
                 linewidth = 0.3, fill = "gray") + 
    # geom_text(data = pp_s3_sum,
    #           aes(y = Inf, label = sprintf("%s s", mean_dt)),
    #           vjust = 1) + 
    labs(x = "M (number of bridges)", y = "Time (seconds)")
  # "Convergence analysis II: Varied number of nodes")
  pp_comp4 <- ggplot(filter(pp_s4, method == "DGE"), 
         aes(x = factor(N), y = dt.1)) + 
    geom_boxplot(outlier.size = 0.3, outlier.stroke = 0.3,
                 linewidth = 0.3, fill = "gray") + 
    # geom_text(data = pp_s4_sum,
    #           aes(y = Inf, label = sprintf("%s s", mean_dt)),
    #           vjust = 1) + 
    labs(x = s4_xlab, y = "Time (seconds)") 
  }

# compute iteration plots
{
  pp_itr1 <- ggplot(filter(pp_s1, method == "DGE"), 
                     aes(x = factor(x), y = iterations)) + 
    geom_boxplot(outlier.size = 0.3, outlier.stroke = 0.3,
                 linewidth = 0.3, fill = "gray") + 
    # geom_text(data = pp_s1_sum,
    #           aes(y = Inf, label = mean_it),
    #           vjust = 1) + 
    labs(x = s1_xlab, y = "Iterations") 
  pp_itr2 <- ggplot(filter(pp_s2, method == "DGE"), 
                     aes(x = factor(x), y = iterations)) + 
    geom_boxplot(outlier.size = 0.3, outlier.stroke = 0.3,
                 linewidth = 0.3, fill = "gray") + 
    # geom_text(data = pp_s2_sum,
    #           aes(y = Inf, label = mean_it),
    #           vjust = 1) + 
    labs(x = s2_xlab, y = "Iterations")
  pp_itr3 <- ggplot(filter(pp_s3, method == "DGE"), 
                     aes(x = factor(M), y = iterations)) + 
    geom_boxplot(outlier.size = 0.3, outlier.stroke = 0.3,
                 linewidth = 0.3, fill = "gray") + 
    # geom_text(data = pp_s3_sum,
    #           aes(y = Inf, label = mean_it),
    #           vjust = 1) + 
    labs(x = "M (number of bridges)", y = "Iterations")
  pp_itr4 <- ggplot(filter(pp_s4, method == "DGE"), 
                     aes(x = factor(N), y = iterations)) + 
    geom_boxplot(outlier.size = 0.3, outlier.stroke = 0.3,
                 linewidth = 0.3, fill = "gray") + 
    # geom_text(data = pp_s4_sum,
    #           aes(y = Inf, label = mean_it),
    #           vjust = 1) + 
    labs(x = s4_xlab, y = "Iterations") 
}

# # combine
# compute_plot <- (((pp_comp1 + labs(x = NULL) | pp_comp2 + labs(y = NULL, x = NULL) | pp_comp3 + labs(y = NULL, x = NULL) | pp_comp4 + labs(y = NULL, x = NULL) ) /
# (pp_itr1 | pp_itr2 + labs(y = NULL) | pp_itr3 + labs(y = NULL) | pp_itr4 + labs(y = NULL))) &
#   scale_y_log10(labels = label_number()) &
#   theme_bw())  + 
#   patchwork::plot_layout(axes = "collect") + 
# patchwork::plot_annotation(tag_levels = "a", tag_suffix = ")")
# combine
compute_plot <- (((pp_comp1 + labs(x = NULL, title = "Sim. I: Time span") |
                     pp_comp2 + labs(y = NULL, x = NULL, title = "Sim. II: Time scale") |
                     pp_comp3 + labs(y = NULL, x = NULL, title = "Conv. I: No. of bridges") |
                     pp_comp4 + labs(y = NULL, x = NULL, title = "Conv. II: No. of nodes")) /
                    (pp_itr1 | pp_itr2 + labs(y = NULL) | pp_itr3 + labs(y = NULL) | pp_itr4 + labs(y = NULL))) &
                   scale_y_log10(labels = label_number()) &
                   theme_bw() &
                   theme(plot.title = element_text(hjust = 0.5, size = 12))) +
  patchwork::plot_layout(axes = "collect") +
  patchwork::plot_annotation(tag_levels = "a", tag_suffix = ")")

# save
ggsave(out("sim_compute.png"), compute_plot, 
       width = 10, height = 5); browseURL(out("sim_compute.png"))

# example simulated track figure ------------------------------------------ ####
# simulate single track
set.seed(123)
## track pars 
speed <- 5              # speed parameter for Langevin model
dt    <- 1/60           # temporal resolution of simulated tracks (fraction of 1 hour)
beta  <- c(4, 2, -0.1)  # covariate coefficients
loc0  <- c(0, 0)        # starting location of tracks

## default estimation pars
n_sim  <- 2    # number of simulations per simulation study
ncores <- parallel::detectCores() - 2 # number of cores used in parallel computations
thin   <- 100      # thinning
N      <- 1/(dt*15) - 1 # default nodes
M      <- 100       # default number of bridges
n_obs  <- 2*365*24 / dt # #hours / dt

## covariate pars
res  <- 1  # resolution of covariates 
ncov <- 2  # number of covariates
scal = 100 #kilometers
ext  <- c(-1, 1, -1, 1)*scal  # extent of study area
perlin_f <- 0.05  # Perlin noise frequency

# simulate covariates with Perlin noise 
covlist <- list()
xgrid  <- seq(ext[1], ext[2], by = res)
ygrid  <- seq(ext[3], ext[4], by = res)
grid   <- expand.grid(x = xgrid, y = ygrid)   # cell centres, shared by all layers
# two Perlin-noise covariates
for (i in 1:ncov) {
  vals <- 3 * noise_perlin(c(length(xgrid), length(ygrid)), frequency = perlin_f)
  covlist[[i]] <- list(x = xgrid, y = ygrid, z = matrix(vals, nrow = length(xgrid)))
}
# squared distance to map centre as a third covariate
dist2 <- (grid$x^2 + grid$y^2) / 100
covlist[[3]] <- list(x = xgrid, y = ygrid,
                     z = matrix(dist2, length(xgrid), length(ygrid)))
# cov_names <- c("Covariate 1", "Covariate 2", "Squared distance to centre")
cov_names <- c("Covariates", "", "")

# simulate one high-res track + stationary UD (load if exisits) ----------- ####
example_track_path <- out("example_track.csv")
# import if exists
if (file.exists(example_track_path)) {
  X_full <- read.csv(example_track_path)
} else {  # simulate
  X_full <- data.frame()
  for (i in seq(n_sim)) {
    # high-res track (dt = 1 min); first row is loc0
    track <- simLMM(dt, speed, covlist, beta, loc0, n_obs) %>% 
      as.data.frame() %>% transmute(x = V1, y = V2, ID = i)
    X_full <- rbind(X_full, track) # combine with previous
  }
  # save
  write.csv(X_full, out("example_track.csv"), row.names = FALSE)
}

# stationary UD on the grid: pi(s) proportional to exp(sum_k beta_k cov_k(s))
ud_z  <- exp(beta[1] * covlist[[1]]$z +
               beta[2] * covlist[[2]]$z +
               beta[3] * covlist[[3]]$z)
ud_df <- data.frame(grid, ud = as.vector(log(ud_z / sum(ud_z))))

# thin the track to the experiment's resolutions 
# "1 min" (= full track) through 24 h; thinning factor is interval / dt
int_lab <- c("1 min", "30 min", "6 h", "24 h") 
int_hrs <-  c(1/60, 0.5, 6, 24)
# int_lab <- c("1 min", "30 min", "1 h", "2 h", "6 h", "12 h", "24 h")
# int_hrs <- c(dt, 0.5, 1, 2, 6, 12, 24)
tracks_full <- Map(function(h, lab) {
  xt <- thinTrack(X_full, round(h / dt))
  data.frame(x = xt[, 1], y = xt[, 2], interval = lab, ID = xt$ID)
}, int_hrs[1], int_lab[1]) %>%
  bind_rows() %>%
  mutate(interval = factor(interval, levels = int_lab))  # fine -> coarse

# extract segment of track
delay <- 5*24  # (hours)
days <- 7.1

nrow_start <- floor(days*24/dt)  # number of rows to get 7 days 
tracks_start <- Map(function(h, lab) {
  xt <- thinTrack(X_full[1:nrow_start + delay/dt,], round(h / dt))
  data.frame(x = xt[, 1], y = xt[, 2], interval = lab)
}, int_hrs, int_lab) %>%
  bind_rows() %>%
  mutate(interval = factor(interval, levels = int_lab))  # fine -> coarse

# crop to sample area
## track ext
ext_x <- round(range(tracks_start$x)) + c(-2, 2)
ext_y <- round(range(tracks_start$y)) + c(-2, 2)
## square around centre
centre <- c(mean(ext_x), mean(ext_y))
ext_rad <- round(max(diff(ext_x), diff(ext_y))/2)
ext_x <- c(centre[1] + c(-ext_rad, ext_rad))
ext_y <- c(centre[2] + c(-ext_rad, ext_rad))
## crop
ud_crop_df <- filter(ud_df, x >= ext_x[1], x <= ext_x[2], 
                     y >= ext_y[1], y <= ext_y[2])
## define inset
ext_path <- data.frame(x = ext_x[c(1,1,2,2,1)],
                       y = ext_y[c(1,2,2,1,1)])

# plot specs 
# white (full track) ramping to dark blue (coarsest thinning)
# track_cols <- colorRampPalette(c("white", "#08306B"))(length(int_lab))
# track_cols <- colorRampPalette(c("#EAEEF9", "#A2B5E4", "#466DCD", "#042197"))(length(int_lab))
# track_cols <- colorRampPalette(c("#7D6F5E", "#AB6235", "#CA5425", "#823614"))(length(int_lab))
# track_cols <- colorRampPalette(c("#A29A88", "#85934A", "#29582D", "#122703"))(length(int_lab))
# track_cols <- colorRampPalette(c("#7D6F5E", "#847EB2", "#4B4C7E", "#132A4F"))(length(int_lab))
track_cols <- colorRampPalette(c("#A29A88", "#54A790", "#427B89", "#1B3C42"))(length(int_lab))
# raster_col <- scale_fill_viridis_c(direction = -1, name = "Log UD")
# raster_col <- scale_fill_continuous(palette = "blues", name = "Log UD")
raster_col <- scale_fill_gradient(low = "#FBFBF3", high = "#B1A493",
                                  limits = c(-33, -5), name = "Log UD")

# left panel: the three covariates stacked, each on its own colour scale
cov_panel <- function(i) {
  ggplot(data.frame(grid, z = as.vector(covlist[[i]]$z))) +
    geom_raster(aes(x, y, fill = z)) +
    # scale_fill_viridis_c(name = NULL) +
    scale_fill_gradient(low = "#FBFBF3", high = "#B1A493", name = NULL) + 
    coord_equal(expand = FALSE) +
    # coord_cartesian(expand = FALSE) +
    # labs(subtitle = cov_names[i]) +
    theme_void(base_size = 8) +
    theme(plot.margin = margin(c(0,1,1,1)[i], 0,
                               c(1,1,1,0)[i], 0),
          plot.subtitle = element_text(hjust = 0.5),
          legend.position = "none")
  # legend.key.width  = unit(0.3, "lines"),
  # legend.key.height = unit(0.5, "lines"))
}

panel_border <- theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5))

# Panel 1: raw covs 
p_covs <- (cov_panel(1) / cov_panel(2) / cov_panel(3)) & panel_border


# Panel 2: UD background with the track drawn at fine resolution
p_track <- ggplot(filter(tracks_full, # %>% slice(1:1000), 
                         ID == 1), aes(x, y)) +
  geom_raster(data = ud_df, aes(x, y, fill = ud), inherit.aes = FALSE) +
  # scale_fill_viridis_c(direction = -1, name = "Log UD") +
  raster_col + 
  # path
  # geom_path(colour = "white") +
  geom_segment(aes(xend = lead(x), yend = lead(y)),
               alpha = 0.1, colour = "#54A790") +
  # inset
  geom_path(data = ext_path, colour = "black") +  # inset
  # scale_colour_manual(values = track_cols[c(1, length(int_lab))], name = expression(Delta[t])) +
  # scale_alpha_discrete(range = c(1, 0.5), name = expression(Delta[t])) +
  # scale_linewidth_discrete(range = c(0.5, 1.5), name = expression(Delta[t])) +
  coord_equal(expand = FALSE) +
  theme_void(base_size = 8) + 
  theme(plot.margin = margin(0,4,0,4),
        axis.title = element_blank(), 
        legend.position = "none")

# Panel 3: UD background with the track drawn at each resolution
p_track_seg <- ggplot(tracks_start, aes(x, y)) +
  geom_raster(data = ud_crop_df, aes(x, y, fill = ud), inherit.aes = FALSE) +
  scale_fill_gradient(low = "#FBFBF3", high = "#B1A493", name = "Log UD", 
                      guide  = "none") + 
  geom_path(aes(colour = interval, linewidth = interval,
                alpha = interval,
                group = interval)) +
  scale_colour_manual(values = track_cols, name = expression(Delta[t])) +
  scale_alpha_manual(values = c(0.7, 0.8, 0.7, 0.6), name = expression(Delta[t])) +
  scale_linewidth_discrete(range = c(0.4, 1.6), name = expression(Delta[t])) +
  # geom_point(data = tibble(x = 0, y = 0), size = 2.5) +
  coord_equal(expand = FALSE) +
  theme_void(base_size = 10) + 
  theme(plot.margin = margin(0,4,0,4),
        axis.title = element_blank(),
        panel.grid = element_blank())

# combine panels
p_example <- (wrap_elements(p_covs) | p_track | p_track_seg) +
  plot_layout(widths = c(0.76, 2, 1.96)) +
  plot_annotation(tag_levels = "a", tag_suffix = ")") &
  theme(plot.tag = element_text(size = 12),
        panel.border = element_rect(colour = "red")) &   # same tag size on wrapped a) as b), c)
  panel_border
# save
ggsave(out("example_track.png"), 
       p_example, width = 8, height = 3.25); browseURL(out("example_track.png"))
