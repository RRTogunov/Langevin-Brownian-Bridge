# reindeer data summary

# setup workspace --------------------------------------------------------- ####
library(here)
# load custom functions
source(here("functions/utility_functions.R"))
sourceDir(here("functions"))                             # thin_track(), fit_*(), checkpoints
source(here("case_studies/reindeer/R/reindeer_data.R"))  # load_reindeer_tracks()
load_lib(dplyr, terra, lubridate)

# load data --------------------------------------------------------------- ####
# raw covariates (iSSF) and the 0.5 km smoothed field (BBIS, Euler)
covs_raw    <- rast(here("case_studies/reindeer/data/reindeer_covariates.tiff"))
# tracks on the covariate grid (km), native 3 h fixes; one fold per animal-year
tracks <- load_reindeer_tracks(covs_raw) %>% 
  group_by(ID) %>% 
  mutate(year = year(time),
         month = month(time),
         dt = as.numeric(lead(time) - time))

# summarise data ---------------------------------------------------------- ####
# tracks
length(unique(tracks$ID))
track_summary <- tracks %>% 
  summarise(first_time = first(time),
            last_time = last(time),
            n_loc = n(),
            min_gap = names(table(dt))[2],
            max_gap = last(names(table(dt))),
            n_3h = sum(dt == 3, na.rm = TRUE)) %>% 
  mutate(tag_year = year(first_time),
         first_month = month(first_time),
         last_month = month(last_time),
         span = last_time - first_time)
range(track_summary$tag_year)
range(track_summary$span)
range(track_summary$n_loc)
range(track_summary$n_3h)
sum(!is.na(tracks$dt))  # number of steps 
sum(tracks$dt == 3, na.rm = T)  # number of 3h steps 
sum(tracks$dt == 3, na.rm = T)/sum(!is.na(tracks$dt)) # portion of 3h steps 


# step lengths per thinning interval (m): pooled over animal-years and clock phases,
# steps of exactly one interval only (gaps dropped), as in reindeer_fit.R
# thin tracks
intervals <- c(3, 6, 12, 24)  # fix interval (h), as in reindeer_fit.R
tracks_thinned <- bind_rows(lapply(intervals, function(i) {
  bind_rows(lapply(seq(0, i - 3, by = 3), function(a) {
    thin_track(as.data.frame(ungroup(tracks)), i, a) %>%
      filter(dt == i) %>%
      mutate(interval = i, anchor_h = a)
  }))
})) 
# summarise
step_summary <- tracks_thinned %>% 
  group_by(interval) %>%
  summarise(n_steps = n(),
            median_m = 1000 * median(step),          # grid units are km
            p90_m    = 1000 * quantile(step, 0.9),
            p_gt_1km = sum(step > 1)/n_steps,
            p_gt_0.5km = sum(step > 0.5)/n_steps,
            p_gt_1_cell_per_node = sum(step > interval*2/10)/n_steps,
            p_gt_2_cell_per_node = sum(step > interval*4/10)/n_steps,
            .groups = "drop")
step_summary

# covs
names(covs_raw)
res(covs_raw)
