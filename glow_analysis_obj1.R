# Assemble data ----
# Currently using SRD for most country, plus rebuilt UKSAR and preliminary rebuilt NJH
# 20261028 ignore stops for now

obj1_bx_analysis <- isar_bx_analysis |>
  bind_rows(
    uk_bx_analysis,
    prt_bx_analysis,
    ita_bx_analysis,
    njh_bx_analysis
  ) |>
  # Relabel after binding
  sjlabelled::copy_labels(df_origin = uk_bx_analysis)

rm(list = ls()[ls() != "obj1_bx_analysis"])

# Specifications ----
library(patchwork)

# Define biologic order
bx_levels <- c(
  # "Depemokimab",
  "Tezepelumab",
  "Benralizumab",
  "Dupilumab",
  "Reslizumab",
  "Mepolizumab",
  "Omalizumab"
)

# Named colours keyed to those levels
bx_colours <- setNames(
  RColorBrewer::brewer.pal(6, "Set2"),
  bx_levels
)

ftsize = 14
ftscale = 0.8

# Patient flow ----
# Exclude for now as exclusions have not been kept - all ELIGIBLE
# bx_cln |>
#   filter_out(exclusions == "Not in biologic data") |>
#   droplevels() |>
#   distinct(patient_id, .keep_all = TRUE) |>
#   mutate(
#     exclusions_table = case_when(
#       exclusions == "Biologic name not listed" ~ "Incomplete or incorrect data",
#       exclusions ==
#         "Biologic start date not listed" ~ "Incomplete or incorrect data",
#       exclusions ==
#         "Imputed start/end MonthsDays" ~ "Incomplete or incorrect data",
#       exclusions == "Flagged errors" ~ "Incomplete or incorrect data",
#       exclusions ==
#         "Less than 3 months of follow-up" ~ "Less than 3 months of follow-up",
#       .default = exclusions
#     ) |>
#       factor(
#         levels = c(
#           "No visits recorded",
#           "Fewer than two biologics available",
#           "Biologic start date before 2016",
#           "Under-18",
#           "Incomplete or incorrect data",
#           "Less than 3 months of follow-up",
#           "Eligible"
#         )
#       )
#   ) |>
#   tabyl(exclusions_table) |>
#   adorn_totals() |>
#   adorn_pct_formatting(1) |>
#   arrange(exclusions_table != "Total")

# Number of eligible patients ----
obj1_bx_analysis |>
  distinct(patient_id) |>
  nrow()

# Number of countries ----
obj1_bx_analysis |>
  distinct(country) |>
  nrow()

# Overall followup, years ----
fup <- obj1_bx_analysis |>
  distinct(patient_id, follow_up_mos, .keep_all = T) |>
  mutate(
    follow_up = follow_up_mos / 12
  )

# Distribution of followup
c("follow_up", "follow_up_mos") |>
  map_dfr(\(x) distfunc(data = fup, var = x))

fu <- fup |>
  # filter_out(outcome == "Continue") |>
  ggplot(aes(
    x = follow_up,
  )) +
  geom_boxplot(alpha = 0.5) +
  scale_y_discrete(limits = rev) +
  # scale_fill_brewer(palette = "Set2", name = "Outcome") +
  # scale_colour_brewer(palette = "Set2", name = "Outcome") +
  labs(
    x = "Years from biologic end date (or start date for continuers) to date of last recorded visit",
    fill = NULL,
    colour = NULL
  ) +
  theme_minimal() +
  theme(
    aspect.ratio = 1,
    axis.text.y = element_blank(),
    axis.title.y = element_blank()
  )
fu
# preview_or_save(fu, "ers_fup_by_outcome", w = 18, h = 18, dpi = 300)

fup_plot <- fup |>
  ggplot(aes(
    x = follow_up,
    y = 1
  )) +
  # geom_point(
  #   # aes(
  #   #   fill = gap_date_imputed,
  #   #   colour = gap_date_imputed
  #   # ),
  #   position = position_jitterdodge(dodge.width = 0.60),
  #   alpha = 0.4,
  #   size = 3,
  #   stroke = 0,
  #   na.rm = TRUE
  # ) +
  # https://stackoverflow.com/questions/52217852/how-to-add-means-to-a-ggplot-geom-point-plot
  stat_summary(
    fun = "mean",
    geom = "point",
    col = "grey30",
    size = 3,
    shape = 24,
    fill = "darkred"
  ) +
  geom_boxplot(
    width = 0.3,
    alpha = 0.2,
    na.rm = TRUE,
    outlier.shape = NA,
    colour = "grey30"
  ) +
  geom_violin(
    width = 0.5,
    alpha = 0.2,
    na.rm = TRUE,
    colour = "grey30",
    drop = FALSE
  ) +
  scale_x_continuous(
    breaks = seq(0, 25, by = 1),
    limits = c(0, 25)
  ) +
  # scale_y_discrete(limits = rev) +
  # scale_fill_brewer(palette = "Set2", name = "Outcome") +
  # scale_colour_brewer(palette = "Set2", name = "Outcome") +
  labs(
    x = "Years from first biologic start to last visit",
    y = NULL,
    fill = NULL,
    colour = NULL
  ) +
  # theme_minimal() +
  theme(
    # aspect.ratio = 1,
    # panel.grid.major = element_blank(),
    # panel.grid.minor = element_blank(),
    legend.position = "none",
    legend.position.inside = c(0.85, 0.85),
    legend.text = element_text(size = ftsize, colour = "grey30"),
    legend.title = element_text(size = ftsize, colour = "grey30"),
    # plot.title = element_text(size = ftsize, colour = "grey30", hjust = 0.5, face = "bold"),
    axis.text.x = element_text(size = ftsize, colour = "grey30"),
    # axis.text.y = element_blank(),
    axis.title = element_text(size = ftsize, colour = "grey30")
  )
fup_plot

# First px by year ----
bx_ct_byyear <- obj1_bx_analysis |>
  mutate(index_year = year(index_date)) |>
  # Biologic initiation, ie first
  filter(bx_nbr == 1) |>
  count(index_year, bx_name_short) |>
  add_count(index_year, wt = n, name = "total") |>
  mutate(
    bx_name_short = factor(bx_name_short, levels = bx_levels)
  ) |>
  mutate(pct = number_helper(n / total * 100, digits = 1), .by = index_year)

## Frequencies ----
bx_ct_byyear |>
  slice_max(order_by = n, by = index_year)

## Figure ----
a <- bx_ct_byyear |>
  summarise(total = sum(n), .by = index_year) |>
  ggplot(aes(x = index_year, y = total)) +
  geom_bar(stat = "identity", colour = "grey30") +
  geom_text(
    aes(label = total),
    size = ftsize * ftscale / .pt,
    colour = "grey30",
    vjust = -0.5
  ) +
  scale_y_continuous(
    limits = c(0, 1500),
  ) +
  scale_x_continuous(
    breaks = seq(2016, 2026, by = 1),
    expand = c(0, 0)
  ) +
  labs(
    y = NULL,
    x = NULL,
    title = "Number of first biologic prescriptions by year"
  ) +
  theme_minimal() +
  theme(
    panel.background = element_rect(
      fill = "transparent",
      colour = NA_character_
    ), #transparent panel bg
    plot.background = element_rect(
      fill = "transparent",
      colour = NA_character_
    ), #transparent plot bg
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "right",
    legend.text = element_text(size = ftsize, colour = "grey30"),
    legend.title = element_text(size = ftsize, colour = "grey30"),
    plot.title = element_text(
      size = ftsize,
      colour = "grey30",
      hjust = 0.5,
      face = "bold"
    ),
    axis.title = element_text(size = ftsize, colour = "grey30"),
    axis.text.y = element_text(size = ftsize, colour = "grey30"),
    axis.text.x = element_blank()
  )

b <- bx_ct_byyear |>
  mutate(pct = number_helper(n / sum(n) * 100, digits = 1), .by = index_year) |>
  ggplot(aes(x = index_year, y = n, fill = bx_name_short)) +
  geom_bar(position = "fill", stat = "identity") +
  # geom_text(
  #   aes(label =  paste0(pct,"%"), y = n),
  #   size = ftsize * ftscale / .pt,
  #   colour = "grey30",
  #   stat = "identity",
  #   position = position_fill(vjust = 0.5)
  # ) +
  scale_y_continuous(
    # limits = c(0, 1),
    labels = scales::label_percent(),
    expand = expansion(mult = c(0.025, 0))
    # breaks = c(0, 0.2, 0.4, 0.6, 0.8, 1)
  ) +
  scale_x_continuous(
    breaks = seq(2016, 2026, by = 1),
    expand = c(0, 0)
  ) +
  scale_fill_manual(values = bx_colours) +
  labs(
    y = NULL,
    x = NULL,
    fill = NULL,
    title = "First biologic prescription by year"
  ) +
  theme_minimal() +
  theme(
    panel.background = element_rect(
      fill = "transparent",
      colour = NA_character_
    ), #transparent panel bg
    plot.background = element_rect(
      fill = "transparent",
      colour = NA_character_
    ), #transparent plot bg
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "right",
    legend.text = element_text(size = ftsize, colour = "grey30"),
    legend.title = element_text(size = ftsize, colour = "grey30"),
    plot.title = element_text(
      size = ftsize,
      colour = "grey30",
      hjust = 0.5,
      face = "bold"
    ),
    axis.title = element_text(size = ftsize, colour = "grey30"),
    axis.text = element_text(size = ftsize, colour = "grey30")
  )

bx_initiation <- a /
  b +
  plot_layout(heights = c(1, 3)) &
  theme(
    panel.background = element_rect(
      fill = "transparent",
      colour = NA_character_
    ), #transparent panel bg
    plot.background = element_rect(fill = "transparent", colour = NA_character_) #transparent plot bg
  )

bx_initiation
ggsave(
  here::here("figures", paste0("ats27_bx_initiation.png")),
  bx_initiation,
  width = 33,
  height = 19,
  units = "cm",
  dpi = 300
)

# Outcome ----
obj1_bx_analysis |>
  distinct(patient_id, .keep_all = T) |>
  mutate(source = if_else(str_detect(patient_id, "NJH"), "EMR", "Register")) |>
  tabyl(outcome, source) |>
  adorn_totals() |>
  adorn_percentages("col") |>
  adorn_pct_formatting(1) |>
  adorn_ns("front")

obj1_bx_analysis |>
  distinct(patient_id, .keep_all = T) |>
  tabyl(outcome) |>
  adorn_totals() |>
  adorn_pct_formatting(1)

# Switch frequency ----
# This analysis was panned as would be biased by length of follow-up per country
switch_frequency <- obj1_bx_analysis |>
  distinct(country, patient_id, outcome) |>
  count(country, outcome) |>
  complete(country, outcome, fill = list(n = 0)) |>
  add_count(country, wt = n, name = "total") |>
  mutate(
    pct = n / total * 100,
    pct_txt = number_helper(pct, digits = 1),
    .by = country
  ) |>
  filter(outcome == "Switch") |>
  mutate(country = fct_reorder(country, pct))

mean_frequency <- switch_frequency |>
  summarise(n = sum(n), N = sum(total)) |>
  mutate(pct = n / N * 100) |>
  pull(pct)

## Switch frequency plot ----
a <- switch_frequency |>
  ggplot(aes(x = country, y = total)) +
  geom_bar(stat = "identity", colour = "grey30") +
  geom_text(
    aes(label = total),
    size = ftsize * ftscale / .pt,
    colour = "grey30",
    vjust = -0.5
  ) +
  scale_y_continuous(
    limits = c(0, 2500),
  ) +
  labs(
    y = NULL,
    x = NULL,
    title = "Number of included patients by country"
  ) +
  theme_minimal() +
  theme(
    panel.background = element_rect(
      fill = "transparent",
      colour = NA_character_
    ), #transparent panel bg
    plot.background = element_rect(
      fill = "transparent",
      colour = NA_character_
    ), #transparent plot bg
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "right",
    legend.text = element_text(size = ftsize, colour = "grey30"),
    legend.title = element_text(size = ftsize, colour = "grey30"),
    plot.title = element_text(
      size = ftsize,
      colour = "grey30",
      hjust = 0.5,
      face = "bold"
    ),
    axis.title = element_text(size = ftsize, colour = "grey30"),
    axis.text.y = element_text(size = ftsize, colour = "grey30"),
    axis.text.x = element_blank()
  )

b <- switch_frequency |>
  ggplot() +
  geom_point(aes(x = country, y = pct)) +
  geom_hline(aes(yintercept = mean_frequency), colour = "red") +
  labs(
    x = NULL,
    y = "Switchers (%)",
    title = "Percentage of switchers by country"
  ) +
  theme_minimal() +
  theme(
    axis.title = element_text(size = ftsize, colour = "grey30"),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = ftsize,
      colour = "grey30"
    ),
    axis.text.y = element_text(size = ftsize, colour = "grey30"),
    plot.title = element_text(
      size = ftsize,
      colour = "grey30",
      hjust = 0.5,
      face = "bold"
    )
  )

country_switch <- a /
  b +
  plot_layout(heights = c(1, 3)) &
  theme(
    panel.background = element_rect(
      fill = "transparent",
      colour = NA_character_
    ), #transparent panel bg
    plot.background = element_rect(fill = "transparent", colour = NA_character_) #transparent plot bg
  )

country_switch
ggsave(
  here::here("figures", paste0("ats27_switch_freq_by_country.png")),
  country_switch,
  width = 33,
  height = 19,
  units = "cm",
  dpi = 300
)

switch_frequency |>
  distfunc("pct")

# Patterns ----
# Based on 20260415
# Shows switch from first biologic to second
pattern_analysis <- obj1_bx_analysis |>
  filter(!is.na(bx_nbr), bx_ct > 1) |>
  arrange(patient_id, bx_start_date) |>
  mutate(
    # index_year = min(year(bx_start_date)),
    index_bx_name = first(bx_name_short),
    index_bx_type = first(bx_type),
    .by = patient_id
  ) |>
  #   By class
  # count(index_bx_type, bx_nbr, bx_type) |>
  #   By product
  count(index_bx_name, bx_nbr, bx_name_short) |>
  filter_out(bx_nbr == 1) |>
  mutate(
    index_bx_name = factor(index_bx_name, levels = bx_levels),
    bx_name_short = factor(bx_name_short, levels = c("Depemokimab", bx_levels))
  )

# switch1 <- pattern_analysis |>
#   # First switch
#   filter(bx_nbr == 2) |>
#   add_count(index_bx_type, wt = n, name = "total") |>
#   mutate(group_label = glue::glue("{index_bx_type} N={total}")) |>
#   ggplot(aes(y = bx_type, x = n, fill = bx_type)) +
#   geom_bar(stat = "identity") +
#   scale_fill_brewer(palette = "Set2") +
#   scale_y_discrete(limits = rev) +
#   scale_x_continuous(expand = c(0,0)) +
#   labs(y = "Next biologic class", x = "Number of patients", fill = NULL) +
#   facet_wrap(vars(group_label), nrow = 5) +
#   theme_minimal() +
#   theme(
#     panel.grid.major.y = element_blank(),
#     legend.position = "none",
#     axis.text = element_text(size = 12, colour = "grey30"),
#     axis.title = element_text(size = 12, colour = "grey30"),
#     strip.text = element_text(size = 12, colour = "grey30")
#   )
# switch1

switch1_h <- pattern_analysis |>
  # First switch
  filter(bx_nbr == 2) |>
  arrange(desc(index_bx_name), desc(bx_name_short)) |>
  add_count(index_bx_name, wt = n, name = "total") |>
  mutate(
    group_label = glue::glue("{index_bx_name} N={total}"),
    group_label = factor(group_label, levels = unique(group_label)),
    prop = n / total
  )

# Tabulate numbers for abstract
switch1_h |>
  slice_max(order_by = n, by = index_bx_name) |>
  arrange(desc(total)) |>
  mutate(prop = number_helper(prop * 100, digits = 1)) |>
  adorn_totals()

switch1_plot <- switch1_h |>
  ggplot(aes(x = bx_name_short, y = prop, fill = bx_name_short)) +
  # geom_bar(aes(x = 3.5, y = total, fill = index_bx_name),
  #          stat = "identity",
  #          width = 6,
  #          alpha = 0.7) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = bx_colours) +
  # scale_fill_brewer(palette = "Set2") +
  scale_x_discrete(limits = rev) +
  # scale_y_continuous(
  #   expand = expansion(add = c(0, 50))
  # ) +
  scale_y_continuous(
    expand = expansion(add = c(0, 0)),
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.1),
    labels = scales::label_percent()
  ) +
  labs(
    x = "First biologic",
    y = "Percentage of patients",
    fill = "Next biologic",
    title = NULL
  ) +
  facet_grid(cols = vars(group_label), switch = "x") +
  guides(
    fill = guide_legend(
      ncol = 1,
      reverse = TRUE
      # override.aes = list(size = 5)
    )
  ) +
  # theme_minimal() +
  theme(
    panel.background = element_rect(
      fill = "transparent",
      colour = NA_character_
    ), #transparent panel bg
    plot.background = element_rect(
      fill = "transparent",
      colour = NA_character_
    ), #transparent plot bg
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "right",
    legend.direction = "vertical",
    legend.text = element_text(size = ftsize, colour = "grey30"),
    legend.title = element_text(size = ftsize * 1.2, colour = "grey30"),
    axis.ticks = element_blank(),
    axis.text.x = element_blank(),
    # axis.text.x = element_text(angle = 45, hjust = 1, size = ftsize, colour = "grey30"),
    axis.text.y = element_text(size = ftsize, colour = "grey30"),
    axis.title = element_text(size = ftsize, colour = "grey30"),
    strip.text = element_text(size = ftsize, colour = "grey30"),
    # legend.key.width = unit(1, "cm"),
    # legend.key.height = unit(1, "cm"),
    plot.title = element_text(
      size = ftsize,
      colour = "grey30",
      hjust = 0.5,
      face = "bold"
    ),
    panel.spacing = unit(2, "lines")
    # strip.text.y.bottom = element_text()
  )
switch1_plot

preview_and_save(
  switch1_plot,
  "ats27_bx_switch1_h",
  w = 40,
  h = 19,
  dpi = 300
)

# Shows switch from second biologic to third, among double switchers
pattern_analysis <- obj1_bx_analysis |>
  filter(!is.na(bx_nbr), bx_ct > 2) |>
  filter_out(bx_nbr == 1) |>
  mutate(
    # index_year = min(year(bx_start_date)),
    index_bx_name = first(bx_name_short),
    index_bx_type = first(bx_type),
    .by = patient_id
  ) |>
  #   By class
  # count(index_bx_type, bx_nbr, bx_type) |>
  #   By product
  count(index_bx_name, bx_nbr, bx_name_short) |>
  mutate(
    index_bx_name = factor(index_bx_name, levels = bx_levels),
    bx_name_short = factor(bx_name_short, levels = c("Depemokimab", bx_levels))
  )

switch2_h <- pattern_analysis |>
  # First switch
  filter(bx_nbr == 3) |>
  arrange(desc(index_bx_name), desc(bx_name_short)) |>
  add_count(index_bx_name, wt = n, name = "total") |>
  mutate(
    group_label = glue::glue("{index_bx_name} N={total}"),
    group_label = factor(group_label, levels = unique(group_label)),
    prop = n / total
  ) |>
  ggplot(aes(x = bx_name_short, y = prop, fill = bx_name_short)) +
  # geom_bar(aes(x = 3.5, y = total, fill = index_bx_name),
  #          stat = "identity",
  #          width = 6,
  #          alpha = 0.7) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = bx_colours) +
  # scale_fill_brewer(palette = "Set2") +
  scale_x_discrete(limits = rev) +
  # scale_y_continuous(
  #   expand = expansion(add = c(0, 50))
  # ) +
  scale_y_continuous(
    expand = expansion(add = c(0, 0)),
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.1),
    labels = scales::label_percent()
  ) +
  labs(
    x = "Second biologic",
    y = "Percentage of patients",
    fill = "Next biologic",
    title = NULL
  ) +
  facet_grid(cols = vars(group_label), switch = "x") +
  guides(
    fill = guide_legend(
      ncol = 1,
      reverse = TRUE
      # override.aes = list(size = 5)
    )
  ) +
  # theme_minimal() +
  theme(
    panel.background = element_rect(
      fill = "transparent",
      colour = NA_character_
    ), #transparent panel bg
    plot.background = element_rect(
      fill = "transparent",
      colour = NA_character_
    ), #transparent plot bg
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "right",
    legend.direction = "vertical",
    legend.text = element_text(size = ftsize, colour = "grey30"),
    legend.title = element_text(size = ftsize * 1.2, colour = "grey30"),
    axis.ticks = element_blank(),
    axis.text.x = element_blank(),
    # axis.text.x = element_text(angle = 45, hjust = 1, size = ftsize, colour = "grey30"),
    axis.text.y = element_text(size = ftsize, colour = "grey30"),
    axis.title = element_text(size = ftsize, colour = "grey30"),
    strip.text = element_text(size = ftsize, colour = "grey30"),
    # legend.key.width = unit(1.2, "cm"),
    # legend.key.height = unit(1.2, "cm"),
    plot.title = element_text(
      size = ftsize,
      colour = "grey30",
      hjust = 0.5,
      face = "bold"
    ),
    panel.spacing = unit(2, "lines")
    # strip.text.y.bottom = element_text()
  )
switch2_h

preview_and_save(
  switch2_h,
  "ers_bx_switch2_h",
  w = 40,
  h = 19,
  dpi = 300
)

# Reason for switch ----
obj1_bx_analysis |>
  filter(outcome == "Switch", bx_nbr == 1, !is.na(bx_switchreason)) |>
  mutate(
    bx_switchreason = case_when(
      str_detect(
        bx_switchreason,
        "Lack of clinical efficacy"
      ) ~ "Suboptimal clinical response",
      .default = bx_switchreason
    )
  ) |>
  tabyl(bx_switchreason) |>
  adorn_totals() |>
  adorn_pct_formatting(1)

# Time to cessation of treatment ----
# 20261028 GS - for ATS abstract, i think that if you focus on switching,
# then you can ignore the continuers vs stoppers difference.
# Ie, you are looking at time to initiating a new drug (switching),
# irrespective of how long they remained with no treatment.
# the non switchers in this case can be continuers or stoppers and we don't care about it for now
df_survival <- obj1_bx_analysis |>
  mutate(index_year = year(bx_start_date)) |>
  group_by(patient_id) |>
  # Treatment gaps
  # filter_out(any(tx_gap_row)) |>
  # Keep only first two switches for everybody, including those with multiple switches
  filter(bx_nbr <= 2) |>
  arrange(patient_id, bx_nbr) |>
  select(
    country,
    patient_id,
    last_visit_date,
    bx_start_date,
    bx_end_date,
    bx_nbr,
    bx_name_short,
    bx_type,
    outcome
  ) |>
  pivot_wider(
    id_cols = c(country, patient_id, last_visit_date, outcome),
    names_from = bx_nbr,
    values_from = -c(country, patient_id, last_visit_date, bx_nbr, outcome),
    names_vary = "slowest"
  ) |>
  mutate(
    index_year = year(bx_start_date_1),
    index_year_cat = case_when(
      index_year <= 2019 ~ "2016-2019",
      index_year <= 2021 ~ "2020-2021",
      .default = "2022-2026"
    ) |>
      factor(levels = c("2016-2019", "2020-2021", "2022-2026")),
    index_year_cat2 = case_when(
      # index_year <= 2019 ~ "2016-2019",
      index_year <= 2021 ~ "2016-2021",
      .default = "2022-2026"
    ) |>
      factor(levels = c("2016-2021", "2022-2026")),
    time_to_switch = if_else(
      outcome == "Switch",
      interval(bx_start_date_1, bx_start_date_2) / years(1),
      interval(bx_start_date_1, last_visit_date) / years(1)
    ),
    switch = outcome == "Switch"
  )

# GS - Don't show Ns at risk or events for ERS
# df_survival <- obj1_bx_analysis |>
#   mutate(index_year = year(bx_start_date)) |>
#   group_by(patient_id) |>
#   # Treatment gaps
#   # filter_out(any(tx_gap_row)) |>
#   # Keep only first two switches for everybody, including those with multiple switches
#   filter(bx_nbr <= 2) |>
#   arrange(patient_id, bx_nbr) |>
#   # censoring for switch includes stopping as well as loss to followup, censoring for stop includes switch as well as loss to follow-up
#   mutate(
#     # Flag switchers - ok to use logical with Surv()
#     switch = any(bx_nbr == 2),
#     # Assume if bx_ongoing is missing or maintain then they continue
#     stop = case_when(
#       bx_nbr == 1 & bx_ongoing == "Stop" & !switch ~ TRUE,
#       .default = FALSE
#     ),
#     switchstop = case_when(
#       switch | stop ~ TRUE,
#       .default = FALSE
#     ),
#     outcome = case_when(
#       switch ~ "Switch",
#       stop ~ "Stop",
#       .default = "Censor"
#     ) |>
#       factor(levels = c("Censor", "Switch", "Stop")),
#     index_year_cat = case_when(
#       index_year <= 2019 ~ "2016-2019",
#       index_year <= 2021 ~ "2020-2021",
#       .default = "2022-2026"
#     ) |>
#       factor(levels = c("2016-2019", "2020-2021", "2022-2026"))
#   ) |>
#   filter_out(bx_nbr == 2) |>
#   ungroup() |>
#   select(
#     country,
#     patient_id,
#     index_year,
#     index_year_cat,
#     bx_ct,
#     bx_nbr,
#     bx_switchreason,
#     bx_name_short,
#     bx_type,
#     contains("date"),
#     tx_months,
#     bx_ongoing,
#     bx_ongoing_imputed,
#     bx_ongoing_imputed_flag,
#     switch,
#     stop,
#     switchstop,
#     outcome
#   )

library(survival)
library(ggsurvfit)
library(broom)
library(kableExtra)

# Two year outcome KM ----

km_plot <- function(fit, type = "survival", bx = TRUE, max_year = 5) {
  # Pull the last observed point of each curve for label placement
  label_df <- broom::tidy(fit) |>
    # Truncate for labeling
    filter(when_all(time <= max_year, !is.na(estimate))) |>
    slice_max(time, n = 1, by = strata) |>
    mutate(
      labeltxt = str_split_i(strata, "=", 2),
      ypos = if (type == "risk") 1 - estimate else estimate
    )

  plot <- fit |>
    ggsurvfit(type) +
    add_confidence_interval() +
    add_risktable(
      risktable_stats = c(
        "n.risk",
        # "cum.censor",
        "cum.event"
      )
    ) +
    ggrepel::geom_text_repel(
      data = label_df,
      aes(x = time, y = ypos, label = labeltxt),
      # xlim = c(max(label_df$time) * 1.02, NA),  # push labels to the right of the plot
      fontface = "bold",
      colour = "grey30",
      size = ftsize / .pt,
      direction = "y",
      # xlim = c(5.5, NA),
      # hjust = 1,
      segment.size = .7,
      segment.alpha = .5,
      segment.linetype = "dotted",
      box.padding = .4,
      segment.curvature = -0.1,
      segment.ncp = 3,
      segment.angle = 20,
      max.overlaps = getOption("ggrepel.max.overlaps", default = 15),
      show.legend = F
    ) +
    theme_ggsurvfit_KMunicate() +
    # Restrict to first five years
    coord_cartesian(xlim = c(0, max_year), ylim = c(0, 1)) +
    scale_x_continuous(
      # expand = expansion(mult = c(0.02, 0)),
      limits = c(0, max_year),
      breaks = seq(0, max_year, by = 1),
      # labels = 1:5
    ) +
    scale_y_continuous(
      expand = c(0, 0),
      limits = c(0, 1),
      breaks = seq(0, 1, by = .1),
      labels = scales::label_percent()
    ) +
    theme(
      # aspect.ratio = 1,
      legend.position = "none",
      axis.text = element_text(size = ftsize, colour = "grey30"),
      axis.title = element_text(size = ftsize, colour = "grey30")
    ) +
    labs(
      x = "Years since biologic initiation",
      y = if (type == "risk") {
        "Initiated new treatment (%)"
      } else {
        "Not initiated new treatment (%)"
      }
    )

  if (bx) {
    plot <- plot +
      scale_colour_manual(values = bx_colours)

    plot
  } else {
    plot
  }
}

# Combined earlier year groups as no difference
biologic_switch <- survfit2(
  Surv(time_to_switch, switch) ~ index_year_cat2,
  data = df_survival
)
# Landmark analysis of survival probabilities at each year
summary(biologic_switch, times = c(1, 2, 3, 4, 5))
# Log rank test
survdiff(Surv(time_to_switch, switch) ~ index_year_cat2, data = df_survival)


library(here)
preview_and_save(
  km_plot(biologic_switch, type = "risk", bx = F),
  "ats27_km_yr_switch",
  h = 19,
  w = 17,
  dpi = 300
)


# One-year switch frequency by country and overall ----
# Based on switch frequency analysis above but estimate one-year survival
# probability by country to avoid follow-up bias

# Landmark analysis of cumulative probability of switching by year
# Overall
biologic_switch <- survfit2(
  Surv(time_to_switch, switch) ~ 1,
  data = df_survival
)
o <- summary(biologic_switch, times = c(1, 2, 3, 4, 5))

switch_probs_overall <- tibble(
  time = o$time,
  n_risk = o$n.risk,
  n_event = o$n.event,
  prob = 1 - o$surv,
  lower = 1 - o$upper,
  upper = 1 - o$lower
) |>
  mutate(
    time = factor(time, levels = c(1, 2, 3, 4, 5))
  )

# By country to get one year survival probability by country
biologic_switch_by_country <- survfit2(
  Surv(time_to_switch, switch) ~ country,
  data = df_survival
)
s <- summary(biologic_switch_by_country, times = c(1, 2, 3, 4, 5))

switch_probs_by_country <- tibble(
  country = str_remove(as.character(s$strata), "^.*="),
  time = s$time,
  n_risk = s$n.risk,
  n_event = s$n.event,
  prob = 1 - s$surv,
  lower = 1 - s$upper,
  upper = 1 - s$lower
) |>
  mutate(
    time = factor(time, levels = c(1, 2, 3, 4, 5))
  )

## Switch frequency plot ----

switch_prob_plot <- function(year) {
  a <- switch_probs_by_country |>
    filter(time == year) |>
    mutate(country = fct_reorder(country, prob)) |>
    ggplot(aes(x = country, y = n_risk)) +
    geom_bar(stat = "identity", colour = "grey30") +
    geom_text(
      aes(label = n_risk),
      size = ftsize * ftscale / .pt,
      colour = "grey30",
      vjust = -0.5
    ) +
    scale_y_continuous(
      limits = c(0, 2000),
    ) +
    labs(
      y = NULL,
      x = NULL,
      title = glue::glue("Number at risk, year {year}")
    ) +
    theme_minimal() +
    theme(
      panel.background = element_rect(
        fill = "transparent",
        colour = NA_character_
      ), #transparent panel bg
      plot.background = element_rect(
        fill = "transparent",
        colour = NA_character_
      ), #transparent plot bg
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      legend.position = "right",
      legend.text = element_text(size = ftsize, colour = "grey30"),
      legend.title = element_text(size = ftsize, colour = "grey30"),
      plot.title = element_text(
        size = ftsize,
        colour = "grey30",
        hjust = 0.5,
        face = "bold"
      ),
      axis.title = element_text(size = ftsize, colour = "grey30"),
      axis.text.y = element_text(size = ftsize, colour = "grey30"),
      axis.text.x = element_blank()
    )

  b <- switch_probs_by_country |>
    filter(time == year) |>
    mutate(country = fct_reorder(country, prob)) |>
    ggplot() +
    # geom_line(aes(x = country, y = prob, group = time, colour = time)) +
    geom_pointrange(
      aes(x = country, y = prob, ymin = lower, ymax = upper, colour = time)
      # colour = "steelblue"
    ) +
    geom_hline(
      data = switch_probs_overall |> filter(time == year),
      aes(yintercept = prob, colour = time),
      alpha = 0.5
    ) +
    scale_y_continuous(
      expand = c(0, 0),
      limits = c(0, 1),
      breaks = seq(0, 1, by = .1),
      labels = scales::label_percent()
    ) +
    # facet_wrap(vars(time), nrow = 5) +
    labs(
      x = NULL,
      y = "Switch probability (%)",
      colour = "Years after initiation",
      title = glue::glue(
        "Cumulative probability of switch overall and by country, year {year}"
      )
    ) +
    theme_minimal() +
    theme(
      legend.position = "none",
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      axis.title = element_text(size = ftsize, colour = "grey30"),
      axis.text.x = element_text(
        angle = 45,
        hjust = 1,
        size = ftsize,
        colour = "grey30"
      ),
      axis.text.y = element_text(size = ftsize, colour = "grey30"),
      plot.title = element_text(
        size = ftsize,
        colour = "grey30",
        hjust = 0.5,
        face = "bold"
      ),
      # strip.background = element_blank(),
      strip.text.x = element_blank()
    )

  country_switch <- a /
    b +
    plot_layout(heights = c(1, 3)) &
    theme(
      panel.background = element_rect(
        fill = "transparent",
        colour = NA_character_
      ), #transparent panel bg
      plot.background = element_rect(
        fill = "transparent",
        colour = NA_character_
      ) #transparent plot bg
    )
  country_switch

  ggsave(
    here::here(
      "figures",
      paste0("ats27_switch_freq_by_country_year", year, ".png")
    ),
    country_switch,
    width = 19,
    height = 27,
    units = "cm",
    dpi = 300
  )
}
switch_prob_plot(year = 1)
switch_prob_plot(year = 3)


plot <- biologic_switch |>
  ggsurvfit("survival") +
  # add_confidence_interval() +
  # add_risktable(
  #   risktable_stats = c(
  #     "n.risk",
  #     "cum.censor",
  #     "cum.event"
  #   )
  # ) +
  # ggrepel::geom_text_repel(
  #   data = label_df,
  #   aes(x = time, y = estimate, label = labeltxt, colour = labeltxt),
  #   # xlim = c(max(label_df$time) * 1.02, NA),  # push labels to the right of the plot
  #   fontface = "bold",
  #   size = ftsize / .pt,
  #   direction = "y",
  #   # xlim = c(5.5, NA),
  #   # hjust = 1,
  #   segment.size = .7,
  #   segment.alpha = .5,
  #   segment.linetype = "dotted",
  #   box.padding = .4,
  #   segment.curvature = -0.1,
  #   segment.ncp = 3,
  #   segment.angle = 20,
  #   max.overlaps = getOption("ggrepel.max.overlaps", default = 15),
  #   show.legend = F
  # ) +
  theme_ggsurvfit_KMunicate() +
  # Restrict to first five years
  coord_cartesian(xlim = c(0, 5), ylim = c(0, 1)) +
  scale_x_continuous(
    # expand = expansion(mult = c(0.02, 0)),
    limits = c(0, 5),
    breaks = seq(0, 5, by = 1),
    # labels = 1:5
  ) +
  scale_y_continuous(
    expand = c(0, 0),
    limits = c(0, 1),
    breaks = seq(0, 1, by = .1),
    labels = scales::label_percent()
  ) +
  theme(
    # aspect.ratio = 1,
    legend.position = "bottom",
    axis.text = element_text(size = ftsize, colour = "grey30"),
    axis.title = element_text(size = ftsize, colour = "grey30")
  ) +
  labs(
    x = "Years since biologic initiation",
    y = "Not initiated new treatment (%)"
  )
plot


#Get survival times, did not reach 50%
biologic_switch |>
  tidy() |>
  filter(estimate < 0.75) |>
  # Returns smallest time below 0.75
  slice_min(time, n = 1, with_ties = FALSE) |>
  # mutate(
  #   strata = str_split_i(strata, "=", 2),
  #   time = number_helper(time, digits = 1)
  # ) |>
  # select(strata, time) |>
  kable() |>
  kable_styling()

## Composite outcome KM ----
biologic_switchstop <- survfit2(
  Surv(tx_months, switchstop) ~ bx_name_short,
  data = df_survival
)
#Get median times
biologic_switchstop |>
  tidy() |>
  filter(estimate < 0.5) |>
  # Returns smallest time below 0.5
  slice_min(time, n = 1, with_ties = FALSE, by = strata) |>
  mutate(
    strata = str_split_i(strata, "=", 2),
    time = number_helper(time, digits = 1)
  ) |>
  select(strata, time) |>
  kable() |>
  kable_styling()

year_switchstop <- survfit2(
  Surv(tx_months, switchstop) ~ index_year_cat,
  data = df_survival
)
#Get median times
year_switchstop |>
  tidy() |>
  filter(estimate < 0.5) |>
  # Returns smallest time below 0.5
  slice_min(time, n = 1, with_ties = FALSE, by = strata) |>
  mutate(
    strata = str_split_i(strata, "=", 2),
    time = number_helper(time, digits = 1)
  ) |>
  select(strata, time) |>
  kable() |>
  kable_styling()

biologic_switchstop_19 <- survfit2(
  Surv(tx_months, switchstop) ~ bx_name_short,
  data = df_survival |> filter(index_year <= 2019)
)

biologic_switchstop_21 <- survfit2(
  Surv(tx_months, switchstop) ~ bx_name_short,
  data = df_survival |> filter(index_year > 2019 & index_year <= 2021)
)
biologic_switchstop_26 <- survfit2(
  Surv(tx_months, switchstop) ~ bx_name_short,
  data = df_survival |> filter(index_year > 2021)
)


preview_and_save(
  km_plot(biologic_switchstop),
  "ers_km_bx_switchstop_nonjh",
  h = 19,
  w = 17,
  dpi = 300
)

preview_and_save(
  km_plot(biologic_switchstop_19),
  "ers_km_bx_switchstop_nonjh_19",
  h = 19,
  w = 17,
  dpi = 300
)
preview_and_save(
  km_plot(biologic_switchstop_21),
  "ers_km_bx_switchstop_nonjh_21",
  h = 19,
  w = 17,
  dpi = 300
)
preview_and_save(
  km_plot(biologic_switchstop_26),
  "ers_km_bx_switchstop_nonjh_26",
  h = 19,
  w = 17,
  dpi = 300
)

preview_and_save(
  km_plot(year_switchstop, bx = F),
  "ers_km_yr_switchstop_nonjh",
  h = 19,
  w = 17,
  dpi = 300
)

# Country contribution
obj1_bx_analysis |>
  distinct(patient_id, setting) |>
  count(setting) |>
  arrange(desc(n)) |>
  kable() |>
  kable_styling()

# Country representation plot ----
obj1_bx_analysis |>
  distinct(patient_id, .keep_all = T) |>
  # filter(exclusions %in% c("Eligible", "Less than 12 months of follow-up")) |>
  droplevels() |>
  count(setting) |>
  adorn_totals() |>
  adorn_percentages("col") |>
  adorn_pct_formatting(1) |>
  adorn_ns("front") |>
  arrange(setting != "Total")

# Lollipop chart of eligible patient counts by country
country_counts <- bx_cln |>
  distinct(patient_id, .keep_all = T) |>
  filter(exclusions %in% c("Eligible", "Less than 12 months of follow-up")) |>
  distinct(patient_id, .keep_all = TRUE) |>
  mutate(
    country = case_when(
      country == "UK" ~ "United Kingdom",
      country == "USA" ~ "United States of America",
      country == "UAE" ~ "United Arab Emirates",
      TRUE ~ country
    )
  ) |>
  count(country) |>
  mutate(p = n / sum(n)) |>
  ggplot() +
  geom_segment(
    aes(
      y = country,
      yend = country,
      x = 0,
      xend = n
    ),
    color = "grey"
  ) +
  geom_point(
    aes(
      y = country,
      x = n
    ),
    size = 6,
    colour = "#073763"
  ) +
  scale_x_continuous(
    limits = c(0, 3000)
    # expand = c(0, 0)
  ) +
  scale_y_discrete(limits = rev) +
  # scale_colour_gradient(
  #   low = "#07376350",        # lightest shade
  #   high = "#073763"   # your chosen colour
  # ) +
  # scale_colour_viridis_d(limits = rev) +
  theme_minimal() +
  theme(
    legend.position = "none",
    panel.grid.major.y = element_blank(),
    panel.border = element_blank(),
    axis.text = element_markdown(size = 24, colour = "grey30"),
    axis.title.x = element_markdown(size = 24, colour = "grey30")
  ) +
  labs(x = "Eligible Participants", y = NULL)
country_counts

preview_and_save(country_counts, "country_counts", h = 30, w = 30, dpi = 300)
