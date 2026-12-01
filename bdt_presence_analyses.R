###
# compare species presence to richness
###

## loading packages
library(tidyverse)

## read mammal community data
mammal_community_df <- read_rds(
  "processed_data/mammal_community_df_2026-04-24.rds"
) %>%
  mutate(region = if_else(domain_id == "D05", "Upper Midwest", "Northeast")) %>%
  group_by(region) %>%
  mutate(max_richness = max(richness), max_mna = max(total_mna)) %>%
  ungroup()

## mammals of interest, i.e. the top 6 most common
mamms <- c("PELE", "PEMA", "BLBR", "MYGA", "TAST", "NAIN")

## nlcd classes to exclude
developed <- c("cultivatedCrops", "pastureHay")

## list out plots years and months
plots <- mammal_community_df %>%
  distinct(plot_id, nlcd_class) %>%
  arrange(nlcd_class, plot_id)

years <- mammal_community_df %>%
  distinct(year) %>%
  arrange(year)

months <- mammal_community_df %>%
  distinct(mean_month) %>%
  arrange(mean_month)

## filter mammal community data for nlcds to exclude
mamms_presence_df <- mammal_community_df %>%
  filter(!nlcd_class %in% developed) %>%
  ungroup() %>%
  ## create site id variable from plot id, and make plot id a factor
  mutate(site_id = str_sub(plot_id, 1, 4), plot_id = factor(plot_id))

## generate species pools by nlcd and site, i.e. the list of species observed at each site and nlcd class combination
site_nlcd_species_pools <- mamms_presence_df %>%
  filter(presence == 1) %>%
  distinct(site_id, nlcd_class, taxon_id) %>%
  group_by(site_id, nlcd_class) %>%
  summarize(species_pool = list(taxon_id), n_species = n(), .groups = "drop")

## create a function to randomly sample species from the pool of species
## observed at a site and land cover class combination, up to the observed richness value
sample_species <- function(plot, reps = 1000) {
  ## grab site id and nlcd class for the plot
  site <- str_sub(string = plot, start = 1, end = 4) ## first four characters of plot_id
  nlcd <- mamms_presence_df %>%
    filter(plot_id == plot) %>%
    select(nlcd_class) %>%
    distinct() %>%
    pull(nlcd_class)

  ## get the species pool for the site and nlcd class
  species_pool <- site_nlcd_species_pools %>%
    filter(site_id == site, nlcd_class == nlcd) %>%
    pull(species_pool) %>%
    unlist()

  ## get the observed richnesses for the plot's sessions
  session_richness <- mamms_presence_df %>%
    filter(plot_id == plot, richness > 0) %>%
    select(
      region,
      domain_id,
      plot_session,
      richness,
      max_richness,
      mean_yday,
      mean_month
    ) %>%
    distinct() %>%
    arrange(plot_session, richness)

  ## create a data frame of the random species samples
  sample_comms <- expand_grid(session_richness, rep = 1:reps) %>%
    mutate(
      species_sample = map(
        richness,
        ~ sample(species_pool, size = .x, replace = FALSE)
      )
    )

  ## create a data frame of the species samples with presence information
  out <- expand_grid(session_richness, taxon_id = species_pool) %>%
    uncount(weights = reps) %>%
    mutate(
      rep = rep(1:reps, times = nrow(session_richness) * length(species_pool))
    ) %>%
    arrange(rep, taxon_id) %>%
    left_join(
      sample_comms,
      by = c(
        "region",
        "domain_id",
        "rep",
        "plot_session",
        "richness",
        "max_richness",
        "mean_yday",
        "mean_month"
      )
    ) %>%
    group_by(rep, plot_session) %>%
    mutate(
      presence = as.numeric(taxon_id %in% unlist(species_sample)),
      plot_id = plot,
      nlcd = nlcd
    ) %>%
    ungroup()

  return(out)
}


## simulate 1000 communities for all plots
simulated_comms <- map(
  levels(mamms_presence_df$plot_id),
  sample_species,
  reps = 1000,
  .progress = TRUE
)

## and bind the list of data frames into one data frame
simulated_comms_df <- bind_rows(simulated_comms)
rm(simulated_comms)

## filter simulated data for mammals of interest
simulated_mamms_df <- simulated_comms_df %>%
  filter(taxon_id %in% mamms)
rm(simulated_comms_df)

## filter observed data for mammals of interest,
## and only for rows where the taxon is in the species pool for the site and nlcd class combination
mamms_presence_filtered_df <- mamms_presence_df %>%
  filter(taxon_id %in% mamms, richness > 0) %>%
  left_join(site_nlcd_species_pools, by = c("site_id", "nlcd_class")) %>%
  rowwise() %>%
  filter(taxon_id %in% unlist(species_pool)) %>%
  ungroup() %>%
  select(-species_pool, -n_species)

sim_mamms_sum <- simulated_mamms_df %>%
  summarize(
    .by = c(rep, taxon_id, region, richness, max_richness),
    sum_presence = sum(presence),
    n_comms = n()
  )

## fit logistic regression models to simulated data
## species presence as a function of species richness
logistic_sim_results <- sim_mamms_sum %>%
  group_by(region, taxon_id, rep, richness, max_richness) %>%
  nest() %>%
  mutate(
    model = map(data, ~ binom.test(.x$sum_presence, .x$n_comms)),
    type = "sim",
    est = map(model, ~ getElement(.x, "estimate")) %>% unlist()
  ) %>%
  select(-c(data, model))

mamms_presence_sum <- mamms_presence_filtered_df %>%
  summarize(
    .by = c(taxon_id, region, richness, max_richness),
    sum_presence = sum(presence),
    n_comms = n()
  )

## fit logistic regression models to observed data, only for rows where taxon is in species pool
logistic_obs_results <- mamms_presence_sum %>%
  group_by(region, taxon_id, richness, max_richness) %>%
  nest() %>%
  mutate(
    model = map(data, ~ binom.test(.x$sum_presence, .x$n_comms)),
    type = "sim",
    est = map(model, ~ getElement(.x, "estimate")) %>% unlist(),
    lwr = map(model, ~ getElement(.x, "conf.int")[1]) %>% unlist(),
    upr = map(model, ~ getElement(.x, "conf.int")[2]) %>% unlist()
  ) %>%
  select(-c(data, model)) %>%
  mutate(taxon_id = factor(taxon_id, levels = mamms))


## unnest observed predictions
# logistic_obs_preds <- logistic_obs_results %>%
#   unnest(preds) %>%
#   select(region, taxon_id, richness, max_richness, fit, type) %>%
#   mutate(taxon_id = factor(taxon_id, levels = mamms))

## create ribbon of max and min fits data for simulated predictions
logistic_sim_pred_ribbon <- logistic_sim_results %>%
  group_by(region, taxon_id, richness, max_richness) %>%
  summarize(max = max(est), min = min(est), .groups = "drop") %>%
  mutate(taxon_id = factor(taxon_id, levels = mamms))

## store nice labels for mammal species for plotting
mamm_labels <- c(
  PELE = "White-footed\nMouse",
  PEMA = "Deer Mouse",
  BLBR = "Short-tailed\nShrew",
  MYGA = "Red-backed\nVole",
  TAST = "Eastern\nChipmunk",
  NAIN = "W. Jumping\nMouse"
)


## plot predicted presence probabilities for each mammal and region
## with simulated predictions as a ribbon
presence_plot <- ggplot() +
  geom_errorbar(
    data = logistic_obs_results,
    aes(x = richness, ymin = lwr, ymax = upr, color = taxon_id),
    width = 0.2
  ) +
  geom_point(
    data = logistic_obs_results,
    aes(x = richness, y = est, color = taxon_id)
  ) +
  geom_line(
    data = logistic_obs_results,
    linewidth = 1,
    aes(x = richness, y = est, color = taxon_id, linetype = "Observed")
  ) +
  geom_ribbon(
    data = logistic_sim_pred_ribbon,
    aes(
      ymin = min,
      ymax = max,
      x = richness,
      fill = taxon_id,
      color = taxon_id,
      linetype = "Simulated"
    ),
    alpha = 0.2
  ) +
  facet_grid(
    rows = vars(region),
    cols = vars(taxon_id),
    labeller = labeller(.cols = mamm_labels)
  ) +
  labs(x = "Species Richness", y = "Average Probability of Presence") +
  scale_colour_viridis_d(guide = "none") +
  scale_fill_viridis_d(guide = "none") +
  scale_linetype_manual(
    name = "Data Type",
    values = c("solid", "dashed"),
    breaks = c("Observed", "Simulated")
  ) +
  scale_x_continuous(
    breaks = seq(1, max(logistic_obs_results$richness), by = 2),
    limits = c(1, max(logistic_obs_results$richness))
  ) +
  theme_bw() +
  theme(
    axis.title = element_text(size = 24),
    axis.text = element_text(size = 16),
    strip.text = element_text(size = 18),
    legend.title = element_text(size = 18),
    legend.text = element_text(size = 14),
    legend.position = "bottom"
  )


curr_date <- Sys.Date()
ggsave(
  presence_plot,
  filename = str_c("figures/bdt_fig1_presence_", curr_date, ".png"),
  width = 12,
  height = 6,
  units = "in",
  dpi = 300
)


presence_plot
