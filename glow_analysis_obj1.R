# Objective 1 Analysis ----

# Notes ----
# 20261202 using SRD plus rebuilt UK, PRT, Italy, NJH
# 20261203 revised NJH exclusions to drop patients with missing start dates

# Specifications ----
library(tidyverse)
library(here)
library(patchwork)
library(gtsummary)
library(survival)
library(ggsurvfit)
library(broom)
library(kableExtra)
library(ggtext)
library(flextable)

# Define biologic order
bx_levels <- c(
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
all_exclusions <- bind_rows(
  uk_bx_cln_exclusions,
  ita_bx_cln_exclusions,
  prt_bx_cln_exclusions,
  njh_bx_patients,
  isar_bx_cln_exclusions |> mutate(date_of_birth = ymd(date_of_birth))
)

all_exclusions |>
  # filter(!str_detect(patient_id, "GBR|ITA|PRT|NJH")) |> # Check ISAR
  distinct(country, patient_id, exclusions_table) |>
  tabyl(exclusions_table) |> #Need to add country information for patients with no biologic information
  adorn_totals() |>
  adorn_pct_formatting(digits = 1) |>
  arrange(!exclusions_table == "Total")

# Country representation plot ----
eligible |>
  count(setting) |>
  adorn_totals() |>
  adorn_percentages("col") |>
  adorn_pct_formatting(1) |>
  adorn_ns("front") |>
  arrange(setting != "Total")

# Lollipop chart of eligible patient counts by country
country_counts <- eligible |>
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
    axis.text = ggtext::element_markdown(size = 24, colour = "grey30"),
    axis.title.x = ggtext::element_markdown(size = 24, colour = "grey30")
  ) +
  labs(x = "Eligible Participants", y = NULL)
country_counts

preview_and_save(country_counts, "country_counts", h = 30, w = 30, dpi = 300)

# Baseline table ----
# Summary table with publication layout
table_vars <- c(
  "country_short_list",
  "bx_initiation_age",
  "bx_initiation_age_cat",
  "gender",
  "bx_initiation_date.x",
  "bx_type",
  "bx_name_short",
  # "ethnicity",
  # "smoking_status",
  # "bmi",
  # "obese",
  "exac_num_cln",
  # "ltocs_yn",
  # "acq_score",
  "asthma_control",
  "fev1_GLIgl_pctpred",
  "fev1_GLIgl_pctpred_cat",
  "fev1_GLIgl_zscore",
  "fev1_GLIgl_zscore_cat",
  "fev1_fvc_ratio",
  "fev1_fvc_ratio_cat",
  "asthma_onset",
  "asthma_onset_cat",
  "asthma_duration",
  "asthma_duration_cat",
  "beos_highest",
  "beos_highest_cat",
  "feno_latest",
  "feno_latest_cat",
  "ige_latest"
  # "follow_up_mos"
  # "allergy",
  # "eosinophilic_grade",
  # "ics only_yn",
  # "icslaba_yn",
  # "lama_yn",
  # "ltra_yn",
  # "theo_yn",
  # "macrolides_yn",
  # "allergic_rhinitis",
  # "crs",
  # "crswnp",
  # "ad",
  # "osteoporosis",
  # "anxdep"
)

cont_vars <- c(
  "bx_initiation_age",
  "asthma_duration",
  "asthma_onset",
  "fev1_GLIgl_pctpred",
  "fev1_GLIgl_zscore",
  "fev1_fvc_ratio",
  "beos_highest",
  "feno_latest",
  "ige_latest",
  "follow_up_mos"
)
cat_vars <- c(
  "bx_initiation_age_cat",
  "asthma_duration_cat",
  "fev1_GLIgl_pctpred_cat",
  "fev1_GLIgl_zscore_cat",
  "fev1_fvc_ratio_cat",
  "asthma_onset_cat",
  "beos_highest_cat",
  "feno_latest_cat"
)

baseline_table <- glow_baseline |>
  tbl_summary(
    include = table_vars,
    by = NULL,
    missing = "ifany", # don't list missing data separately
    statistic = list(
      bx_initiation_date.x ~ "{median} ({min}, {max})", # date: median and range
      all_continuous() & !bx_initiation_date.x ~ "{median} ({p25}, {p75})", # default for other continuous
      all_categorical() ~ "{n} ({p}%)" # default for categorical
    ),
    label = list(
      asthma_control ~ "Uncontrolled asthma in past 12 months",
      gender ~ "Female",
      bx_initiation_date.x ~ "Initial biologic starting date",
      bx_name_short ~ "Initial biologic",
      bx_type ~ "Initial biologic class",
      country_short_list ~ "Country",
      exac_num_cln ~ "Exacerbations in past 12 months",
      fev1_GLIgl_pctpred ~ "FEV1 percent predicted in past 12 months",
      fev1_GLIgl_pctpred_cat ~ "FEV1 percent predicted <80%",
      fev1_GLIgl_zscore ~ "FEV1 Z-score in past 12 months",
      fev1_GLIgl_zscore_cat ~ "FEV1 Z-score < -1.64",
      fev1_fvc_ratio ~ "FEV1/FVC ratio in past 12 months",
      fev1_fvc_ratio_cat ~ "FEV1/FVC ratio <0.70"
      # follow_up_mos ~ "Follow-up, months"
    ),
    type = list(
      fev1_GLIgl_pctpred_cat ~ "categorical",
      fev1_GLIgl_zscore_cat ~ "categorical",
      fev1_fvc_ratio_cat ~ "categorical"
    ),
    value = list(
      gender ~ "Female",
      asthma_control ~ "Uncontrolled"
      # fev1_GLIgl_pctpred_cat ~ "<80%",
      # fev1_GLIgl_zscore_cat ~ "< -1.64",
      # fev1_fvc_ratio_cat ~ "<0.70"
    ),
    digits = list(
      bx_initiation_date.x ~ as.character, # dates: no numeric rounding
      all_continuous() & !bx_initiation_date.x ~ 1, # other continuous: 1 decimal
      all_categorical() ~ c(0, 1)
    )
  ) |>
  bold_labels() |>
  modify_table_body(
    ~ .x |>
      filter(
        !(variable %in% cat_vars & row_type == "label"), # drop categorical label
        !(variable %in% cont_vars & row_type == "missing"), # drop continuous "Unknown"
        !(variable == "fev1_GLIgl_pctpred_cat" & label == "≥80%"),
        !(variable == "fev1_GLIgl_zscore_cat" & label == "≥ -1.64"),
        !(variable == "fev1_fvc_ratio_cat" & label == "≥0.70")
      )
  ) |>
  modify_footnote_body(
    footnote = "Other: Argentina, Bulgaria, Estonia, Germany, Hungary, India, Ireland, Japan, Kuwait, Netherlands, Norway, Portugal, Singapore, South Korea, Switzerland, Taiwan, UAE/Dubai",
    columns = "label",
    rows = variable == "country_short_list" &
      label == "Other"
  )
# Get list of "Other" countries
# setdiff(glow_baseline |> distinct(country) |> pull(), glow_baseline |> distinct(country_short_list) |> pull()) |> sort()
baseline_table

baseline_table |>
  as_flex_table() |>
  flextable::save_as_docx(path = here::here("report", "table2_baseline.docx"))

# Numbers of settings and countries ----
glow_baseline |> distinct(setting) |> nrow()
glow_baseline |> distinct(country) |> nrow()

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
bx_ct_byyear <- eligible |>
  mutate(
    bx_initiation_year = year(bx_initiation_date),
  ) |>
  rename(bx_initiation_name = bx_name_short_1) |>
  count(bx_initiation_year, bx_initiation_name) |>
  add_count(bx_initiation_year, wt = n, name = "total") |>
  mutate(
    bx_initiation_name = factor(bx_initiation_name, levels = bx_levels)
  ) |>
  mutate(
    pct = number_helper(n / total * 100, digits = 1),
    .by = bx_initiation_year
  )

## Frequencies for text ----
bx_ct_byyear |>
  slice_max(order_by = n, by = bx_initiation_year) |>
  filter_out(bx_initiation_year == 2026)

bx_ct_byyear |>
  arrange(bx_initiation_name, bx_initiation_year) |>
  view()

## Figure ----
a <- bx_ct_byyear |>
  summarise(total = sum(n), .by = bx_initiation_year) |>
  ggplot(aes(x = bx_initiation_year, y = total)) +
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
a
b <- bx_ct_byyear |>
  mutate(
    pct = number_helper(n / sum(n) * 100, digits = 1),
    .by = bx_initiation_year
  ) |>
  ggplot(aes(x = bx_initiation_year, y = n, fill = bx_initiation_name)) +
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
  scale_fill_manual(values = bx_colours, limits = rev) + # rev limits to switch order of legend
  labs(
    y = NULL,
    x = NULL,
    fill = NULL,
    title = "First biologic prescription by year"
  ) +
  guides(fill = guide_legend(nrow = 1)) + # put items in single row when horizontal at bottom for report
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
    legend.position = "bottom", # put at "bottom" for report rather than "right" for slides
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
  here::here("figures", paste0("report_bx_initiation_by_year.png")),
  bx_initiation,
  width = 33,
  height = 19,
  units = "cm",
  dpi = 300
)

# First px by country ----
bx_ct_bycountry <- eligible |>
  rename(bx_initiation_name = bx_name_short_1) |>
  count(country, bx_initiation_name) |>
  add_count(country, wt = n, name = "total") |>
  mutate(
    bx_initiation_name = factor(bx_initiation_name, levels = bx_levels)
  ) |>
  mutate(
    prop = n / sum(n),
    pct = number_helper(n / total * 100, digits = 1),
    .by = country
  )

country_order <- bx_ct_bycountry |>
  select(country, bx_initiation_name, prop) |>
  pivot_wider(
    names_from = bx_initiation_name,
    values_from = prop,
    values_fill = 0
  ) |>
  arrange(
    desc(Omalizumab),
    desc(Mepolizumab),
    desc(Reslizumab),
    desc(Dupilumab),
    desc(Benralizumab),
    desc(Tezepelumab)
  ) |>
  pull(country)

## Frequencies for text ----
bx_ct_bycountry |>
  filter_out(total < 100) |>
  slice_max(order_by = n, by = country) |>
  arrange(bx_initiation_name, desc(n))

## Figure ----
a <- bx_ct_bycountry |>
  mutate(country = factor(country, levels = country_order)) |>
  summarise(total = sum(n), .by = country) |>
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
    expand = expansion(add = c(0, 300))
  ) +
  # scale_x_continuous(
  #   breaks = seq(2016, 2026, by = 1),
  #   expand = c(0, 0)
  # ) +
  labs(
    y = NULL,
    x = NULL,
    title = "Number of first biologic prescriptions by country"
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
a
b <- bx_ct_bycountry |>
  mutate(country = factor(country, levels = country_order)) |>
  # mutate(pct = number_helper(n / sum(n) * 100, digits = 1), .by = country) |>
  ggplot(aes(x = country, y = n, fill = bx_initiation_name)) +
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
  # scale_x_continuous(
  #   breaks = seq(2016, 2026, by = 1),
  #   expand = c(0, 0)
  # ) +
  scale_fill_manual(values = bx_colours, limits = rev) +
  labs(
    y = NULL,
    x = NULL,
    fill = NULL,
    title = "First biologic prescription by country"
  ) +
  guides(fill = guide_legend(nrow = 1)) + # put items in single row when horizontal at bottom for report
  theme_minimal() +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    legend.position.inside = c(0.85, 0.85),
    legend.text = element_text(size = ftsize, colour = "grey30"),
    legend.title = element_text(size = ftsize, colour = "grey30"),
    plot.title = element_text(
      size = ftsize,
      colour = "grey30",
      hjust = 0.5,
      face = "bold"
    ),
    axis.text = element_text(
      size = ftsize,
      colour = "grey30",
      angle = 45,
      vjust = 0,
      hjust = 1
    ),
    axis.title = element_text(size = ftsize, colour = "grey30")
  )
b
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
  here::here("figures", paste0("report_bx_initiation_by_country.png")),
  bx_initiation,
  width = 33,
  height = 19,
  units = "cm",
  dpi = 300
)

# First px by country and year ----
bx_ct_bycountryyear <- eligible |>
  rename(bx_initiation_name = bx_name_short_1) |>
  mutate(
    bx_initiation_year = year(bx_initiation_date),
    bx_initiation_year_cat = case_when(
      bx_initiation_year <= 2019 ~ "2016–2019",
      bx_initiation_year <= 2021 ~ "2020–2021",
      .default = "2022–2026"
    ) |>
      factor(levels = c("2016–2019", "2020–2021", "2022–2026")),
    # bx_initiation_year_cat2 = case_when(
    #   # index_year <= 2019 ~ "2016-2019",
    #   bx_initiation_year <= 2021 ~ "2016-2021",
    #   .default = "2022-2026"
    # ) |>
    #   factor(levels = c("2016-2021", "2022-2026"))
  ) |>
  count(bx_initiation_year_cat, country, bx_initiation_name) |>
  add_count(bx_initiation_year_cat, country, wt = n, name = "total") |>
  mutate(
    bx_initiation_name = factor(bx_initiation_name, levels = bx_levels)
  ) |>
  filter_out(sum(n) < 150, .by = country)

label_data <- bx_ct_bycountryyear |>
  distinct(country, bx_initiation_year_cat, total)

## Figure ----
bx_initiation <- bx_ct_bycountryyear |>
  ggplot(aes(x = bx_initiation_year_cat, y = n, fill = bx_initiation_name)) +
  geom_col(position = "fill") +
  geom_text(
    data = label_data,
    aes(x = bx_initiation_year_cat, y = 1, label = scales::comma(total)),
    size = ftsize * ftscale / .pt,
    colour = "grey30",
    vjust = -0.5,
    inherit.aes = FALSE
  ) +
  facet_wrap(~country, nrow = 4, ncol = 3) + # alphabetical
  scale_x_discrete(drop = FALSE) +
  scale_y_continuous(
    labels = scales::label_percent(),
    breaks = seq(0, 1, by = 0.25),
    expand = expansion(mult = c(0.025, 0.1)) # headroom for the labels
  ) +
  scale_fill_manual(values = bx_colours, limits = rev) +
  labs(
    x = NULL,
    y = NULL,
    fill = NULL,
    # title = "First biologic prescription by country and period"
  ) +
  guides(fill = guide_legend(nrow = 1)) +
  theme_minimal() +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    legend.text = element_text(size = ftsize, colour = "grey30"),
    strip.text = element_text(size = ftsize, colour = "grey30", face = "bold"),
    plot.title = element_text(
      size = ftsize,
      colour = "grey30",
      hjust = 0.5,
      face = "bold"
    ),
    axis.text.x = element_text(
      size = ftsize,
      colour = "grey30",
      angle = 45,
      vjust = 1,
      hjust = 1
    ),
    axis.text.y = element_text(size = ftsize, colour = "grey30"),
    panel.background = element_rect(
      fill = "transparent",
      colour = NA_character_
    ),
    plot.background = element_rect(fill = "transparent", colour = NA_character_)
  )

bx_initiation

ggsave(
  here::here("figures", paste0("report_bx_initiation_by_countryyear.png")),
  plot = bx_initiation,
  width = 257,
  height = 300,
  units = "mm",
  dpi = 300,
  bg = "transparent"
)

# Follow-up ----

table3_df <- eligible |>
  mutate(
    patients = TRUE, # helper so each block gets a "Patients, n" row
    bx_initiation_year = year(bx_initiation_date),
    bx_initiation_year_cat = case_when(
      bx_initiation_year <= 2019 ~ "2016–2019",
      bx_initiation_year <= 2021 ~ "2020–2021",
      .default = "2022–2026"
    ) |>
      factor(levels = c("2016–2019", "2020–2021", "2022–2026")),
    # follow_up_mos_cat1 = cut(
    #   follow_up_mos,
    #   breaks = c(0, 6, 12, 24, 36, 60, Inf),
    #   labels = c(
    #     "3 – 6 months",
    #     "<1 year",
    #     "1 – <2 years",
    #     "2 – <3 years",
    #     "3 – <5 years",
    #     "≥5 years"
    #   ),
    #   right = FALSE
    # ),
    follow_up_mos_cat = case_when(
      follow_up_mos < 6 ~ "3 – 6 months",
      follow_up_mos < 12 ~ "<1 year",
      follow_up_mos < 24 ~ "1 – <2 years",
      follow_up_mos < 36 ~ "2 – <3 years",
      follow_up_mos < 60 ~ "3 – <5 years",
      .default = "≥5 years"
    ) |>
      factor(
        levels = c(
          "3 – 6 months",
          "<1 year",
          "1 – <2 years",
          "2 – <3 years",
          "3 – <5 years",
          "≥5 years"
        )
      )
  )

make_table3 <- function(df) {
  df |>
    tbl_summary(
      by = outcome,
      include = c(patients, follow_up_mos, follow_up_mos_cat),
      type = list(patients ~ "dichotomous", follow_up_mos ~ "continuous2"),
      value = patients ~ TRUE,
      statistic = list(
        patients ~ "{n}",
        follow_up_mos ~ c("{median} ({p25}, {p75})", "{min}, {max}"),
        follow_up_mos_cat ~ "{n} ({p}%)"
      ),
      digits = list(follow_up_mos ~ 1, follow_up_mos_cat ~ c(0, 1)),
      label = list(
        patients ~ "Patients, n",
        follow_up_mos ~ "Follow-up, months",
        follow_up_mos_cat ~ "Follow-up category"
      ),
      missing = "no"
    ) |>
    add_overall() |>
    modify_header(all_stat_cols() ~ "**{level}**") |> # drop the N so headers don't differ by block
    modify_table_body(
      ~ .x |>
        mutate(
          label = case_when(
            variable == "follow_up_mos" &
              row_type == "level" &
              label == "Median (Q1, Q3)" ~ "Median (IQR)",
            variable == "follow_up_mos" &
              row_type == "level" &
              label == "Min, Max" ~ "Range",
            .default = label
          )
        )
    )
}

periods <- levels(factor(table2_df$bx_initiation_year_cat))

table3 <- tbl_stack(
  c(
    list(make_table3(table3_df)),
    map(periods, \(p) {
      make_table3(filter(table3_df, bx_initiation_year_cat == p))
    })
  ),
  group_header = c("Overall", paste("Period", periods))
) |>
  modify_footnote_header(
    footnote = "Follow-up is measured from biologic initiation to last contact. Patients are classified by their first treatment change. Patients, n; follow-up, median (IQR) and range; follow-up category, n (%).",
    columns = all_stat_cols()
  )
table3

table3 |>
  as_flex_table() |>
  flextable::save_as_docx(path = here::here("report", "table3_followup.docx"))

# Outcome by country ----
outcome_ct_bycountry <- eligible |>
  count(country, outcome) |>
  add_count(country, wt = n, name = "total") |>
  mutate(
    outcome = factor(
      outcome,
      levels = c(
        "Continue",
        "Stop",
        "Switch"
      )
    )
  ) |>
  mutate(
    prop = n / sum(n),
    pct = number_helper(n / total * 100, digits = 1),
    .by = country
  )

## Figure ----
a <- eligible |>
  # mutate(country = factor(country, levels = country_order)) |>
  summarise(total = round(sum(follow_up_mos) / 12, 0), .by = country) |>
  ggplot(aes(x = country, y = total)) +
  geom_bar(stat = "identity", colour = "grey30") +
  geom_text(
    aes(label = total),
    size = ftsize * ftscale / .pt,
    colour = "grey30",
    vjust = -0.5
  ) +
  scale_y_continuous(
    limits = c(0, 6500),
    expand = expansion(add = c(0, 300))
  ) +
  # scale_x_continuous(
  #   breaks = seq(2016, 2026, by = 1),
  #   expand = c(0, 0)
  # ) +
  labs(
    y = NULL,
    x = NULL,
    title = "Years of follow-up after initiation"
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
a
b <- outcome_ct_bycountry |>
  # mutate(country = factor(country, levels = country_order)) |>
  # mutate(pct = number_helper(n / sum(n) * 100, digits = 1), .by = country) |>
  ggplot(aes(x = country, y = n, fill = outcome)) +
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
  # scale_x_continuous(
  #   breaks = seq(2016, 2026, by = 1),
  #   expand = c(0, 0)
  # ) +
  # scale_fill_manual(values = bx_colours, limits = rev) +
  labs(
    y = NULL,
    x = NULL,
    fill = NULL,
    title = "Biologic use pattern by country"
  ) +
  guides(fill = guide_legend(nrow = 1)) + # put items in single row when horizontal at bottom for report
  theme_minimal() +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    legend.position.inside = c(0.85, 0.85),
    legend.text = element_text(size = ftsize, colour = "grey30"),
    legend.title = element_text(size = ftsize, colour = "grey30"),
    plot.title = element_text(
      size = ftsize,
      colour = "grey30",
      hjust = 0.5,
      face = "bold"
    ),
    axis.text = element_text(
      size = ftsize,
      colour = "grey30",
      angle = 45,
      vjust = 0,
      hjust = 1
    ),
    axis.title = element_text(size = ftsize, colour = "grey30")
  )
b
outcome_bycountry <- a /
  b +
  plot_layout(heights = c(1, 3)) &
  theme(
    panel.background = element_rect(
      fill = "transparent",
      colour = NA_character_
    ), #transparent panel bg
    plot.background = element_rect(fill = "transparent", colour = NA_character_) #transparent plot bg
  )

outcome_bycountry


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

byoutcome_table <- glow_baseline |>
  tbl_summary(
    include = table_vars,
    by = outcome,
    missing = "ifany", # don't list missing data separately
    statistic = list(
      bx_initiation_date.x ~ "{median} ({min}, {max})", # date: median and range
      all_continuous() & !bx_initiation_date.x ~ "{median} ({p25}, {p75})", # default for other continuous
      all_categorical() ~ "{n} ({p}%)" # default for categorical
    ),
    label = list(
      asthma_control ~ "Uncontrolled asthma in past 12 months",
      gender ~ "Female",
      bx_initiation_date.x ~ "Initial biologic starting date",
      bx_name_short ~ "Initial biologic",
      bx_type ~ "Initial biologic class",
      country_short_list ~ "Country",
      exac_num_cln ~ "Exacerbations in past 12 months",
      fev1_GLIgl_pctpred ~ "FEV1 percent predicted in past 12 months",
      fev1_GLIgl_pctpred_cat ~ "FEV1 percent predicted <80%",
      fev1_GLIgl_zscore ~ "FEV1 Z-score in past 12 months",
      fev1_GLIgl_zscore_cat ~ "FEV1 Z-score < -1.64",
      fev1_fvc_ratio ~ "FEV1/FVC ratio in past 12 months",
      fev1_fvc_ratio_cat ~ "FEV1/FVC ratio <0.70",
      follow_up_mos ~ "Follow-up, months"
    ),
    type = list(
      fev1_GLIgl_pctpred_cat ~ "categorical",
      fev1_GLIgl_zscore_cat ~ "categorical",
      fev1_fvc_ratio_cat ~ "categorical"
    ),
    value = list(
      gender ~ "Female",
      asthma_control ~ "Uncontrolled"
      # fev1_GLIgl_pctpred_cat ~ "<80%",
      # fev1_GLIgl_zscore_cat ~ "< -1.64",
      # fev1_fvc_ratio_cat ~ "<0.70"
    ),
    digits = list(
      bx_initiation_date.x ~ as.character, # dates: no numeric rounding
      all_continuous() & !bx_initiation_date.x ~ 1, # other continuous: 1 decimal
      all_categorical() ~ c(0, 1)
    )
  ) |>
  bold_labels() |>
  modify_table_body(
    ~ .x |>
      filter(
        !(variable %in% cat_vars & row_type == "label"), # drop categorical label
        !(variable %in% cont_vars & row_type == "missing"), # drop continuous "Unknown"
        !(variable == "fev1_GLIgl_pctpred_cat" & label == "≥80%"),
        !(variable == "fev1_GLIgl_zscore_cat" & label == "≥ -1.64"),
        !(variable == "fev1_fvc_ratio_cat" & label == "≥0.70")
      )
  ) |>
  modify_footnote_body(
    footnote = "Other: Argentina, Bulgaria, Estonia, Germany, Hungary, India, Ireland, Japan, Kuwait, Netherlands, Norway, Portugal, Singapore, South Korea, Switzerland, Taiwan, UAE/Dubai",
    columns = "label",
    rows = variable == "country_short_list" &
      label == "Other"
  )
byoutcome_table

# Switches by switch ----
# 1 > 2; 2 > 3; 3 > 4
plot_switch_grid <- function(
  transitions = list(
    "1st \u2192 2nd" = c("bx_name_short_1", "bx_name_short_2"),
    "2nd \u2192 3rd" = c("bx_name_short_2", "bx_name_short_3"),
    "3rd \u2192 4th" = c("bx_name_short_3", "bx_name_short_4")
  )
) {
  switch_df <- purrr::imap(transitions, \(cols, lab) {
    eligible |>
      filter(outcome == "Switch") |>
      rename(from = all_of(cols[1]), to = all_of(cols[2])) |>
      count(from, to) |>
      mutate(transition = lab)
  }) |>
    purrr::list_rbind() |>
    mutate(
      from = factor(from, levels = bx_levels_new),
      to = factor(to, levels = bx_levels_new),
      transition = factor(transition, levels = names(transitions))
    ) |>
    filter(!is.na(from), !is.na(to)) |>
    tidyr::complete(transition, from, to, fill = list(n = 0)) |>
    mutate(
      total = sum(n),
      prop = if_else(total > 0, n / total, 0),
      .by = c(transition, from)
    )

  # One N label per panel
  totals_df <- switch_df |>
    distinct(transition, from, total) |>
    mutate(label = paste0("N=", total))

  ggplot(switch_df, aes(x = prop, y = to, fill = to)) +
    geom_col(width = 0.85) +
    geom_text(
      data = totals_df,
      aes(x = Inf, y = Inf, label = label),
      inherit.aes = FALSE,
      hjust = 1.1,
      vjust = 1.4,
      size = ftsize / .pt,
      colour = "grey30"
    ) +
    scale_fill_manual(values = bx_colours_new, drop = FALSE) +
    scale_y_discrete(limits = rev(bx_levels_new), drop = FALSE) +
    scale_x_continuous(
      expand = expansion(add = c(0, 0.02)),
      limits = c(0, 1),
      breaks = seq(0, 1, by = 0.25),
      labels = scales::label_percent()
    ) +
    labs(x = "Percentage of patients", y = NULL, fill = "Next biologic") +
    facet_grid(
      rows = vars(from),
      cols = vars(transition),
      switch = "y",
      drop = FALSE
    ) +
    guides(fill = guide_legend(nrow = 2, reverse = TRUE)) +
    theme(
      # panel.background = element_rect(
      #   fill = "transparent",
      #   colour = NA_character_
      # ),
      # plot.background = element_rect(
      #   fill = "transparent",
      #   colour = NA_character_
      # ),
      # panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.title.position = "left",
      legend.text = element_text(size = ftsize, colour = "grey30"),
      legend.title = element_text(
        size = ftsize * 1.2,
        colour = "grey30",
        hjust = 0.5
      ),
      axis.ticks = element_blank(),
      axis.text.y = element_blank(),
      axis.text.x = element_text(size = ftsize * 0.8, colour = "grey30"),
      axis.title = element_text(size = ftsize, colour = "grey30"),
      strip.text.x = element_text(
        size = ftsize,
        colour = "grey20",
        face = "bold"
      ),
      strip.text.y.left = element_text(
        size = ftsize * 0.9,
        colour = "grey20"
        # angle = 0,
        # hjust = 1
      ),
      strip.placement = "outside",
      panel.spacing = unit(1.4, "lines")
    )
}

switch_grid <- plot_switch_grid()
switch_grid

ggsave(
  here::here("figures", paste0("report_bx_switch_grid.png")),
  plot = switch_grid,
  width = 257,
  height = 300,
  units = "mm",
  dpi = 300,
  bg = "transparent"
)
# Switches by period ----

plot_switch_period_grid <- function(
  from_col = "bx_name_short_1",
  to_col = "bx_name_short_2",
  period_col = "bx_initiation_year_cat",
  from_levels = bx_levels_new
) {
  switch_df <- eligible |>
    filter(outcome == "Switch") |>
    mutate(
      bx_initiation_year = year(bx_initiation_date),
      bx_initiation_year_cat = case_when(
        bx_initiation_year <= 2019 ~ "2016–2019",
        bx_initiation_year <= 2021 ~ "2020–2021",
        .default = "2022–2026"
      ) |>
        factor(levels = c("2016–2019", "2020–2021", "2022–2026"))
    ) |>
    rename(
      from = all_of(from_col),
      to = all_of(to_col),
      period = all_of(period_col)
    ) |>
    count(period, from, to) |>
    mutate(
      from = factor(from, levels = from_levels),
      to = factor(to, levels = bx_levels_new)
    ) |>
    filter(!is.na(from), !is.na(to), !is.na(period)) |>
    tidyr::complete(period, from, to, fill = list(n = 0)) |>
    mutate(
      total = sum(n),
      prop = if_else(total > 0, n / total, 0),
      .by = c(period, from)
    )

  # One N label per panel
  totals_df <- switch_df |>
    distinct(period, from, total) |>
    mutate(label = paste0("N=", total))

  ggplot(switch_df, aes(x = prop, y = to, fill = to)) +
    geom_col(width = 0.85) +
    geom_text(
      data = totals_df,
      aes(x = Inf, y = Inf, label = label),
      inherit.aes = FALSE,
      hjust = 1.1,
      vjust = 1.4,
      size = ftsize / .pt,
      colour = "grey30"
    ) +
    scale_fill_manual(values = bx_colours_new, drop = FALSE) +
    scale_y_discrete(limits = rev(bx_levels_new), drop = FALSE) +
    scale_x_continuous(
      expand = expansion(add = c(0, 0.02)),
      limits = c(0, 1),
      breaks = seq(0, 1, by = 0.25),
      labels = scales::label_percent()
    ) +
    labs(
      x = "Percentage of patients",
      y = NULL,
      fill = "Second biologic"
    ) +
    facet_grid(
      rows = vars(from),
      cols = vars(period),
      switch = "y",
      drop = FALSE
    ) +
    guides(fill = guide_legend(nrow = 2, reverse = TRUE)) +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.title.position = "left",
      legend.text = element_text(size = ftsize, colour = "grey30"),
      legend.title = element_text(
        size = ftsize * 1.2,
        colour = "grey30",
        hjust = 0.5
      ),
      axis.ticks = element_blank(),
      axis.text.y = element_blank(),
      axis.text.x = element_text(size = ftsize * 0.8, colour = "grey30"),
      axis.title = element_text(size = ftsize, colour = "grey30"),
      strip.text.x = element_text(
        size = ftsize,
        colour = "grey20",
        face = "bold"
      ),
      strip.text.y.left = element_text(
        size = ftsize * 0.9,
        colour = "grey20"
      ),
      strip.placement = "outside",
      panel.spacing = unit(1.4, "lines")
    )
}

switch_period_grid <- plot_switch_period_grid()
switch_period_grid

ggsave(
  here::here("figures", paste0("report_bx_switch_grid_by_period.png")),
  plot = switch_period_grid,
  width = 257,
  height = 300,
  units = "mm",
  dpi = 300,
  bg = "transparent"
)

# Number of switches ----
eligible |>
  filter(outcome == "Switch") |>
  mutate(
    bx_initiation_year = year(bx_initiation_date),
    bx_initiation_year_cat = case_when(
      bx_initiation_year <= 2019 ~ "2016–2019",
      bx_initiation_year <= 2021 ~ "2020–2021",
      .default = "2022–2026"
    ) |>
      factor(levels = c("2016–2019", "2020–2021", "2022–2026"))
  ) |>
  tabyl(bx_ct, bx_initiation_year_cat) |>
  adorn_percentages("col") |>
  adorn_pct_formatting(1)

# Reason for switch ----
eligible |>
  filter(outcome != "Continue", !is.na(bx_switchreason_1)) |>
  mutate(
    bx_switchreason = case_when(
      bx_switchreason_1 ==
        "Lack of clinical efficacy" ~ "Suboptimal clinical response",
      bx_switchreason_1 ==
        "No clinical efficacy" ~ "Suboptimal clinical response",
      bx_switchreason_1 ==
        "Restrictions on access to biological drugs" ~ "Biologic access restriction",
      bx_switchreason_1 == "Patient's choice" ~ "Patient preference",
      bx_switchreason_1 == "Side effects" |
        bx_switchreason_1 == "Adverse reaction" ~ "Side-effects",
      .default = bx_switchreason_1
    )
  ) |>
  tabyl(bx_switchreason, outcome)

table4_reasons <- eligible |>
  filter(outcome != "Continue") |>
  mutate(
    bx_switchreason = case_when(
      bx_switchreason_1 ==
        "Lack of clinical efficacy" ~ "Suboptimal clinical response",
      bx_switchreason_1 ==
        "No clinical efficacy" ~ "Suboptimal clinical response",
      bx_switchreason_1 ==
        "Restrictions on access to biological drugs" ~ "Biologic access restriction",
      bx_switchreason_1 == "Patient's choice" ~ "Patient preference",
      bx_switchreason_1 == "Side effects" |
        bx_switchreason_1 == "Adverse reaction" ~ "Side-effects",
      .default = bx_switchreason_1
    )
  ) |>
  tbl_summary(
    include = bx_switchreason,
    by = outcome,
    missing = "ifany", # don't list missing data separately
    label = bx_switchreason ~ "Reason",
    digits = all_categorical() ~ c(0, 1)
  ) |>
  modify_table_body(~ .x |> filter(row_type != "label")) |> # hides the "Reason" row
  modify_header(
    label ~ "**Reason for switch**",
    all_stat_cols() ~ "**{level}**\nn = {style_number(n, big.mark = ',')}"
  )
table4_reasons

table4_reasons |>
  as_flex_table() |>
  flextable::save_as_docx(path = here::here("report", "table4_reasons.docx"))


# Time to initation of new treatment ----
# 20261028 GS - for ATS abstract, i think that if you focus on switching,
# then you can ignore the continuers vs stoppers difference.
# Ie, you are looking at time to initiating a new drug (switching),
# irrespective of how long they remained with no treatment.
# the non switchers in this case can be continuers or stoppers and we don't care about it for now
## Survival dataset
df_survival <- eligible |>
  select(
    country,
    setting,
    site,
    patient_id,
    first_visit_date,
    last_visit_date,
    num_of_visits,
    bx_start_date_1,
    bx_end_date_1,
    bx_name_short_1,
    bx_type_1,
    bx_start_date_2,
    bx_end_date_2,
    bx_name_short_2,
    bx_type_2,
    outcome
  ) |>
  mutate(
    bx_initiation_name = structure(bx_name_short_1, label = "Initial biologic"),
    bx_initiation_year = year(bx_start_date_1),
    bx_initiation_year_cat = case_when(
      bx_initiation_year <= 2019 ~ "2016-2019",
      bx_initiation_year <= 2021 ~ "2020-2021",
      .default = "2022-2026"
    ) |>
      factor(levels = c("2016-2019", "2020-2021", "2022-2026")),
    bx_initiation_year_cat2 = structure(
      case_when(
        # index_year <= 2019 ~ "2016-2019",
        bx_initiation_year <= 2021 ~ "2016-2021",
        .default = "2022-2026"
      ) |>
        factor(levels = c("2016-2021", "2022-2026")),
      label = "Year of biologic initiation"
    ),
    time_to_switch = if_else(
      outcome == "Switch",
      interval(bx_start_date_1, bx_start_date_2) / years(1),
      interval(bx_start_date_1, last_visit_date) / years(1)
    ),
    switch = outcome == "Switch"
  )

# Should we censor stoppers at stop date? Previous assumption was that they could still have started another treatment until end of followup

# KM ----
km_plot <- function(
  fit,
  type = "survival",
  ci = TRUE,
  table = TRUE,
  bx = TRUE,
  max_year = 5,
  max_prob = 0.5,
  save = F
) {
  fit_name <- deparse(substitute(fit))

  tidy_fit <- broom::tidy(fit)

  # Label curves if stratified
  if ("strata" %in% names(tidy_fit)) {
    # Pull the last observed point of each curve for label placement
    label_df <- tidy_fit |>
      # Truncate for labeling
      filter(when_all(time <= max_year, !is.na(estimate))) |>
      slice_max(time, n = 1, by = strata) |>
      mutate(
        labeltxt = str_split_i(strata, "=", 2),
        ypos = if (type == "risk") 1 - estimate else estimate
      )
  }

  plot <- fit |>
    ggsurvfit(type)

  if (ci) {
    plot <- plot +
      add_confidence_interval()
  }
  if (table) {
    plot <- plot +
      add_risktable(
        risktable_stats = c(
          "n.risk",
          "cum.censor",
          "cum.event"
        )
      )
  }
  if ("strata" %in% names(tidy_fit)) {
    plot <- plot +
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
      )
  }
  plot <- plot +
    theme_ggsurvfit_KMunicate() +
    # Restrict to first five years
    coord_cartesian(xlim = c(0, max_year + 1e-6), ylim = c(0, max_prob)) +
    scale_x_continuous(
      # expand = expansion(mult = c(0.02, 0)),
      # limits = c(0, max_year + 1e-6),
      breaks = c(0, (1:5) + 1e-6), # Add tiny amount to breaks to print n.risk after t = 1, etc.
      labels = seq(0, max_year, by = 1) # Display t = 1, 2, etc.
      # labels = 1:5
    ) +
    scale_y_continuous(
      expand = c(0, 0),
      limits = c(0, max_prob),
      breaks = seq(0, max_prob, by = .1),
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

  if (save) {
    ggsave(
      here::here(
        "figures",
        paste0("report_", fit_name, ".png")
      ),
      plot = plot,
      width = 257,
      height = 300,
      units = "mm",
      dpi = 300,
      bg = "transparent"
    )
  }

  plot
}

## Overall ----
km_switch_overall <- survfit(
  Surv(time_to_switch, switch) ~ 1,
  data = df_survival
)
# Cumulative incidence/probability at each year,
# same estimates with correction but n.risk makes sense
summary(km_switch_overall, times = (1:5) + 1e-6) # "correct" n.risk
summary(km_switch_overall, times = (1:5))

km_switch_overall_plot <- km_plot(km_switch_overall, "risk", save = T)
km_switch_overall_plot

## Year ----
# Combined earlier year groups as no difference
km_switch_by_year <- survfit2(
  Surv(time_to_switch, switch) ~ bx_initiation_year_cat2,
  data = df_survival
)
# Cumulative incidence/probability at each year,
# same estimates with correction but n.risk makes sense
summary(km_switch_by_year, times = (1:5) + 1e-6) # "correct" n.risk
summary(km_switch_by_year, times = (1:5))

# Log rank test
survdiff(
  Surv(time_to_switch, switch) ~ bx_initiation_year_cat2,
  data = df_survival
)

km_switch_by_year_plot <- km_plot(
  km_switch_by_year,
  type = "risk",
  bx = F,
  save = T
)
km_switch_by_year_plot

## Initial biologic ----
km_switch_by_biologic <- survfit2(
  Surv(time_to_switch, switch) ~ bx_initiation_name,
  data = df_survival
)
# Cumulative incidence/probability at each year,
# same estimates with correction but n.risk makes sense
summary(km_switch_by_biologic, times = (1:5) + 1e-6) # "correct" n.risk
summary(km_switch_by_biologic, times = (1:5))

# Log rank test
survdiff(
  Surv(time_to_switch, switch) ~ bx_initiation_name,
  data = df_survival
)

km_switch_by_biologic_plot <- km_plot(
  km_switch_by_biologic,
  type = "risk",
  ci = F,
  bx = T,
  save = T
)
km_switch_by_biologic_plot

## Country ----
# Combined earlier year groups as no difference
km_switch_by_country <- survfit2(
  Surv(time_to_switch, switch) ~ country,
  data = df_survival
)

# Cumulative switch incidence ----
# Revised table function prints NE when CIs are non-estimable AND
# blanks rows where extend = F in original summary tables meant data not available
make_table5_surv <- function(df) {
  tbl <- df |>
    tbl_survfit(
      times = 1:5, # don't present n.risk for this table, so use times w/o adjustment
      type = "risk",
      estimate_fun = \(x) style_number(100 * x, digits = 1),
      label_header = "**Year {time}**",
      label = list(
        bx_initiation_name = "Initial biologic",
        bx_initiation_year_cat2 = "Year of biologic initiation"
      )
    )

  has_strata <- !is.null(df$strata)
  all_labels <- if (has_strata) {
    str_remove(names(df$strata), "^[^=]+=")
  } else {
    "Overall"
  }

  # Rows that exist with extend = FALSE = stratum/year combinations with data
  lookup <- summary(df, times = 1:5, extend = FALSE, data.frame = TRUE) |>
    mutate(
      label = if (has_strata) {
        str_remove(as.character(strata), "^[^=]+=")
      } else {
        "Overall"
      },
      stat = paste0("stat_", time),
      ne = near(surv, 0) | near(surv, 1) # risk of 0% or 100%
    ) |>
    select(label, stat, ne)

  tbl |>
    modify_table_body(\(x) {
      known <- x$label %in% all_labels
      for (j in 1:5) {
        cn <- paste0("stat_", j) #current column
        lk <- lookup[lookup$stat == cn, ] #lookup row for current column
        # modify column
        x[[cn]] <- case_when(
          known & !(x$label %in% lk$label) ~ "", # no data
          x$label %in% lk$label[lk$ne] ~ sub("\\(.*\\)", "(NE, NE)", x[[cn]]), # CI not estimable
          .default = x[[cn]]
        )
      }
      x
    })
}

table5 <- tbl_stack(
  list(
    km_switch_overall,
    km_switch_by_biologic,
    km_switch_by_year,
    km_switch_by_country
  ) |>
    map(\(fit) make_table5_surv(fit))
) |>
  modify_abbreviation("NE = non-estimable confidence interval bound.") |>
  modify_source_note(
    "Blank cells have no patients at end of specified interval."
  )
table5

table5 |>
  as_flex_table() |>
  flextable::save_as_docx(
    path = here::here("report", "table5_cumulative_incidence.docx")
  )

# Check table against summary
summary(
  km_switch_by_country,
  times = 1:5 + 1e-5,
  extend = F, # Drops timepoints with n.risk == 0
  data.frame = TRUE
) |>
  mutate(
    cum_events = cumsum(n.event),
    no_ci = cum_events == 0 | n.risk == 0, # CI not meaningful
    prob = 1 - surv,
    prob_lower = if_else(no_ci, NA_real_, 1 - upper),
    prob_upper = if_else(no_ci, NA_real_, 1 - lower),
    .by = strata
  ) |>
  mutate(
    time = factor(time, levels = c(1, 2, 3, 4, 5))
  ) |>
  # select(strata, time, surv, std.err, contains("prob"), cum_events, no_ci) |>
  filter(str_detect(strata, "Estonia"))

# Switch frequency by country ----
# By country to get one year survival probability by country
switch_probs_by_country <- summary(
  km_switch_by_country,
  times = 0:5,
  extend = T,
  data.frame = TRUE
) |>
  mutate(country = str_remove(strata, "country=")) |>
  mutate(
    cum_events = cumsum(n.event),
    no_ci = cum_events == 0 | n.risk == 0, # CI not meaningful, replace with NE
    prob = 1 - surv,
    prob_lower = if_else(no_ci, NA_real_, 1 - upper),
    prob_upper = if_else(no_ci, NA_real_, 1 - lower),
    .by = country
  ) |>
  mutate(
    time = factor(time, levels = c(0, 1, 2, 3, 4, 5))
  ) |>
  # Add adjusted risk table numbers
  left_join(
    summary(
      km_switch_by_country,
      times = (0:5) + 1e-6,
      extend = F, # Drops timepoints with n.risk == 0, ie no patients at end of interval
      data.frame = TRUE
    ) |>
      mutate(
        time = factor(floor(time), levels = c(0, 1, 2, 3, 4, 5)),
        country = str_remove(strata, "country=")
      ) |>
      select(country, time, n.risk, n.event, n.censor, surv, lower, upper) |>
      rename_with(~ paste0(., "_adj"), -c(time, country)),
    by = join_by(time, country)
  ) |>
  mutate(dropped_row = is.na(n.risk_adj)) |>
  # Add n.censored n.events AT timepoint, I think this is what dosum does
  left_join(
    summary(
      km_switch_by_country,
      times = (0:5),
      extend = T,
      dosum = F,
      data.frame = TRUE
    ) |>
      mutate(
        time = factor(floor(time), levels = c(0, 1, 2, 3, 4, 5)),
        country = str_remove(strata, "country=")
      ) |>
      select(country, time, n.event, n.censor) |>
      rename_with(~ paste0(., "_dosum"), -c(time, country)),
    by = join_by(time, country)
  ) |>
  select(country, everything(), -strata, -cumhaz, -std.chaz)

# Compare against raw data
switch_probs_by_country |>
  filter(n.risk != n.risk_adj, surv == surv_adj) |>
  view()
tidy(km_switch_by_country) |>
  filter(when_any(
    near(time, 0),
    near(time, 1),
    near(time, 2),
    near(time, 3),
    near(time, 4),
    near(time, 5)
  )) |>
  view()

# Warning about segments with missing values because of NA for CI upper and lower, points still plot
switch_probs_by_country_plot <- switch_probs_by_country |>
  filter_out(when_any(time == 0, dropped_row)) |>
  ggplot() +
  geom_pointrange(
    aes(x = time, y = prob, ymin = prob_lower, ymax = prob_upper, colour = time)
  ) +
  scale_y_continuous(
    expand = c(0, 0),
    limits = c(0, 1),
    breaks = seq(0, 1, by = .2),
    labels = scales::label_percent(),
    oob = scales::oob_keep
  ) +
  facet_wrap(
    vars(country),
    nrow = 6,
    ncol = 5
    # labeller = as_labeller(function(x) paste("Year", x))
  ) +
  labs(
    x = "Years since biologic initiation",
    y = "Initiated new treatment (%)",
    colour = NULL
    # title = glue::glue(
    #   "Cumulative probability of switch by country, year {year}"
    # )
  ) +
  # theme_minimal() +
  theme(
    legend.position = "none",
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    axis.title = element_text(size = ftsize, colour = "grey30"),
    # axis.text.x = element_text(
    #   angle = 45,
    #   hjust = 1,
    #   size = ftsize,
    #   colour = "grey30"
    # ),
    axis.text = element_text(size = ftsize, colour = "grey30"),
    plot.title = element_text(
      size = ftsize,
      colour = "grey30",
      hjust = 0.5,
      face = "bold"
    ),
    # strip.background = element_blank(),
    # strip.text.x = element_blank()
  )
switch_probs_by_country_plot
ggsave(
  here::here("figures", paste0("report_bx_switch_freq_by_country_year.png")),
  plot = switch_probs_by_country_plot,
  width = 257,
  height = 300,
  units = "mm",
  dpi = 300,
  bg = "transparent"
)

# Get country risk table ----
body <- switch_probs_by_country |>
  select(country, time, n.risk_adj, n.event_adj, n.censor_adj) |>
  pivot_longer(
    names_to = "label",
    cols = -c(country, time)
  ) |>
  mutate(
    label = case_when(
      label == "n.risk_adj" ~ "At risk",
      label == "n.censor_adj" ~ "Censored",
      label == "n.event_adj" ~ "Events"
    ) |>
      factor(levels = c("At risk", "Censored", "Events"))
  ) |>
  pivot_wider(
    id_cols = c(country, label),
    values_from = value,
    names_from = time,
    names_prefix = "Year "
  ) |>
  mutate(
    ord = as.integer(label),
    label = as.character(label),
    variable = country,
    row_type = "level"
  )

headers <- body |>
  distinct(country, variable) |>
  mutate(label = country, row_type = "label", ord = 0L)

year_cols <- names(body)[str_detect(names(body), "^Year")]
year_headers <- setNames(as.list(paste0("**", year_cols, "**")), year_cols)

## Country risk table ----
table6 <- bind_rows(headers, body) |>
  arrange(country, ord) |>
  select(variable, row_type, label, contains("Year")) |>
  as_gtsummary() |>
  modify_column_hide(columns = c(variable, row_type)) |>
  modify_header(label = "**Country**", !!!year_headers) |>
  modify_table_styling(
    columns = label,
    rows = row_type == "level",
    indent = 4L
  ) |>
  modify_table_styling(
    columns = contains("Year"),
    missing_symbol = ""
  )

table6
table6 |>
  as_flex_table() |>
  flextable::save_as_docx(
    path = here::here("report", "table6_country_risktable.docx")
  )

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

# Baseline by initiation year ----
baseline_table_by_year <- glow_baseline |>
  mutate(
    bx_initiation_year = year(bx_initiation_date.x),
    bx_initiation_year_cat = case_when(
      bx_initiation_year <= 2019 ~ "2016–2019",
      bx_initiation_year <= 2021 ~ "2020–2021",
      .default = "2022–2026"
    ) |>
      factor(levels = c("2016–2019", "2020–2021", "2022–2026"))
  ) |>
  tbl_summary(
    include = table_vars,
    by = bx_initiation_year_cat,
    missing = "ifany", # don't list missing data separately
    statistic = list(
      bx_initiation_date.x ~ "{median} ({min}, {max})", # date: median and range
      all_continuous() & !bx_initiation_date.x ~ "{median} ({p25}, {p75})", # default for other continuous
      all_categorical() ~ "{n} ({p}%)" # default for categorical
    ),
    label = list(
      asthma_control ~ "Uncontrolled asthma in past 12 months",
      gender ~ "Female",
      bx_initiation_date.x ~ "Initial biologic starting date",
      bx_name_short ~ "Initial biologic",
      bx_type ~ "Initial biologic class",
      country_short_list ~ "Country",
      exac_num_cln ~ "Exacerbations in past 12 months",
      fev1_GLIgl_pctpred ~ "FEV1 percent predicted in past 12 months",
      fev1_GLIgl_pctpred_cat ~ "FEV1 percent predicted <80%",
      fev1_GLIgl_zscore ~ "FEV1 Z-score in past 12 months",
      fev1_GLIgl_zscore_cat ~ "FEV1 Z-score < -1.64",
      fev1_fvc_ratio ~ "FEV1/FVC ratio in past 12 months",
      fev1_fvc_ratio_cat ~ "FEV1/FVC ratio <0.70"
      # follow_up_mos ~ "Follow-up, months"
    ),
    type = list(
      fev1_GLIgl_pctpred_cat ~ "categorical",
      fev1_GLIgl_zscore_cat ~ "categorical",
      fev1_fvc_ratio_cat ~ "categorical"
    ),
    value = list(
      gender ~ "Female",
      asthma_control ~ "Uncontrolled"
      # fev1_GLIgl_pctpred_cat ~ "<80%",
      # fev1_GLIgl_zscore_cat ~ "< -1.64",
      # fev1_fvc_ratio_cat ~ "<0.70"
    ),
    digits = list(
      bx_initiation_date.x ~ as.character, # dates: no numeric rounding
      all_continuous() & !bx_initiation_date.x ~ 1, # other continuous: 1 decimal
      all_categorical() ~ c(0, 1)
    )
  ) |>
  bold_labels() |>
  modify_table_body(
    ~ .x |>
      filter(
        !(variable %in% cat_vars & row_type == "label"), # drop categorical label
        !(variable %in% cont_vars & row_type == "missing"), # drop continuous "Unknown"
        !(variable == "fev1_GLIgl_pctpred_cat" & label == "≥80%"),
        !(variable == "fev1_GLIgl_zscore_cat" & label == "≥ -1.64"),
        !(variable == "fev1_fvc_ratio_cat" & label == "≥0.70")
      )
  ) |>
  modify_footnote_body(
    footnote = "Other: Argentina, Bulgaria, Estonia, Germany, Hungary, India, Ireland, Japan, Kuwait, Netherlands, Norway, Portugal, Singapore, South Korea, Switzerland, Taiwan, UAE/Dubai",
    columns = "label",
    rows = variable == "country_short_list" &
      label == "Other"
  )
# Get list of "Other" countries
# setdiff(glow_baseline |> distinct(country) |> pull(), glow_baseline |> distinct(country_short_list) |> pull()) |> sort()
baseline_table_by_year

baseline_table_by_year |>
  as_flex_table() |>
  flextable::save_as_docx(
    path = here::here("report", "baseline_table_by_year.docx")
  )

# Baseline by outcome ----
baseline_table_by_outcome <- glow_baseline |>
  tbl_summary(
    include = table_vars,
    by = outcome,
    missing = "ifany", # don't list missing data separately
    statistic = list(
      bx_initiation_date.x ~ "{median} ({min}, {max})", # date: median and range
      all_continuous() & !bx_initiation_date.x ~ "{median} ({p25}, {p75})", # default for other continuous
      all_categorical() ~ "{n} ({p}%)" # default for categorical
    ),
    label = list(
      asthma_control ~ "Uncontrolled asthma in past 12 months",
      gender ~ "Female",
      bx_initiation_date.x ~ "Initial biologic starting date",
      bx_name_short ~ "Initial biologic",
      bx_type ~ "Initial biologic class",
      country_short_list ~ "Country",
      exac_num_cln ~ "Exacerbations in past 12 months",
      fev1_GLIgl_pctpred ~ "FEV1 percent predicted in past 12 months",
      fev1_GLIgl_pctpred_cat ~ "FEV1 percent predicted <80%",
      fev1_GLIgl_zscore ~ "FEV1 Z-score in past 12 months",
      fev1_GLIgl_zscore_cat ~ "FEV1 Z-score < -1.64",
      fev1_fvc_ratio ~ "FEV1/FVC ratio in past 12 months",
      fev1_fvc_ratio_cat ~ "FEV1/FVC ratio <0.70"
      # follow_up_mos ~ "Follow-up, months"
    ),
    type = list(
      fev1_GLIgl_pctpred_cat ~ "categorical",
      fev1_GLIgl_zscore_cat ~ "categorical",
      fev1_fvc_ratio_cat ~ "categorical"
    ),
    value = list(
      gender ~ "Female",
      asthma_control ~ "Uncontrolled"
      # fev1_GLIgl_pctpred_cat ~ "<80%",
      # fev1_GLIgl_zscore_cat ~ "< -1.64",
      # fev1_fvc_ratio_cat ~ "<0.70"
    ),
    digits = list(
      bx_initiation_date.x ~ as.character, # dates: no numeric rounding
      all_continuous() & !bx_initiation_date.x ~ 1, # other continuous: 1 decimal
      all_categorical() ~ c(0, 1)
    )
  ) |>
  bold_labels() |>
  modify_table_body(
    ~ .x |>
      filter(
        !(variable %in% cat_vars & row_type == "label"), # drop categorical label
        !(variable %in% cont_vars & row_type == "missing"), # drop continuous "Unknown"
        !(variable == "fev1_GLIgl_pctpred_cat" & label == "≥80%"),
        !(variable == "fev1_GLIgl_zscore_cat" & label == "≥ -1.64"),
        !(variable == "fev1_fvc_ratio_cat" & label == "≥0.70")
      )
  ) |>
  modify_footnote_body(
    footnote = "Other: Argentina, Bulgaria, Estonia, Germany, Hungary, India, Ireland, Japan, Kuwait, Netherlands, Norway, Portugal, Singapore, South Korea, Switzerland, Taiwan, UAE/Dubai",
    columns = "label",
    rows = variable == "country_short_list" &
      label == "Other"
  )

# Get list of "Other" countries
# setdiff(glow_baseline |> distinct(country) |> pull(), glow_baseline |> distinct(country_short_list) |> pull()) |> sort()
baseline_table_by_outcome

baseline_table_by_outcome |>
  as_flex_table() |>
  flextable::save_as_docx(
    path = here::here("report", "baseline_table_by_outcome.docx")
  )
