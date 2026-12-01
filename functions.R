## Helper functions ----

# Round and format number to desired decimal places, trim leading blanks
number_helper <- function(x, digits = 2) {
  format(round(x, digits), nsmall = digits, trim = TRUE)
}

# Contingency table
n_pct <- function(data, varname, groupvar = NULL, den = TRUE) {
  #Inspired by: https://www.r-bloggers.com/2019/12/using-purrr-to-make-nice-publishable-tables/

  varname_ <- ensym(varname)

  # Always calculate Total column first
  total_col <- data %>%
    filter(!is.na(!!varname_)) %>%
    group_by(!!varname_) %>%
    summarise(n = n(), .groups = 'drop') %>%
    mutate(
      tot = sum(n),
      pct = format(
        round(n / tot * 100, digits = 1),
        nsmall = 1,
        trim = TRUE
      )
    ) %>%
    mutate(
      total = case_when(
        isTRUE(den) ~ paste0(n, " / ", tot, " (", pct, "%)"),
        TRUE ~ paste0(n, " (", pct, "%)")
      )
    ) %>%
    rename(value = varname) %>%
    mutate(
      label = attr(data[[varname]], "label") %||% varname,
      n = tot,
      varname = paste0(varname),
      value = as.character(value)
    ) %>%
    select(label, varname, n, value, total)

  # If no groupvar, return just the Total column
  if (is.null(groupvar)) {
    xtab <- total_col
  }

  if (!is.null(groupvar)) {
    groupvar_ <- ensym(groupvar)

    xtab <- data %>%
      filter(!is.na(!!varname_)) %>%
      group_by(!!groupvar_, !!varname_) %>%
      summarise(n = n(), .groups = 'drop') %>%
      ungroup() %>%
      complete(!!groupvar_, !!varname_, fill = list(n = 0)) %>%
      group_by(!!groupvar_) %>%
      mutate(
        tot = sum(n),
        pct = format(
          round(n / tot * 100, digits = 1),
          nsmall = 1,
          trim = TRUE
        )
      ) %>%
      mutate(
        txt = case_when(
          isTRUE(den) ~ paste0(n, " / ", tot, " (", pct, "%)"),
          TRUE ~ paste0(n, " (", pct, "%)")
        )
      ) %>%
      select(groupvar, varname, txt) %>%
      pivot_wider(
        values_from = txt,
        names_from = groupvar,
        id_cols = varname
      ) %>%
      rename(value = varname) %>%
      left_join(total_col, by = "value") |>
      select(label, varname, n, value, everything(), total)
  }
  return(xtab)
}

# Describe distribution
distfunc <- function(data, var, groupvar = NULL) {
  print(var)

  summarise_stats <- function(data) {
    data %>%
      summarise(
        varname = var,
        n = n(),
        mean = format(round(mean(.data[[var]], na.rm = T), 1), nsmall = 1),
        sd = format(round(sd(.data[[var]], na.rm = T), 1), nsmall = 1),
        min = format(round(min(.data[[var]], na.rm = T), 1), nsmall = 1),
        p25 = format(
          round(
            quantile(
              .data[[var]],
              c(.25),
              na.rm = T
            ),
            1
          ),
          nsmall = 1
        ),
        p50 = format(
          round(
            quantile(
              .data[[var]],
              c(.50),
              na.rm = T
            ),
            1
          ),
          nsmall = 1
        ),
        p75 = format(
          round(
            quantile(
              .data[[var]],
              c(.75),
              na.rm = T
            ),
            1
          ),
          nsmall = 1
        ),
        iqr = format(
          round(
            quantile(.data[[var]], c(.75), na.rm = T) -
              quantile(.data[[var]], c(.25), na.rm = T),
            1
          ),
          nsmall = 1
        ),
        max = format(round(max(.data[[var]], na.rm = T), 1), nsmall = 1),
        missing = sum(is.na(.data[[var]]))
      )
  }

  if (is.null(groupvar)) {
    data %>%
      summarise_stats()
  } else {
    bind_rows(
      data %>%
        group_by(!!sym(groupvar)) %>%
        summarise_stats(),
      data %>%
        summarise_stats() %>%
        mutate(!!sym(groupvar) := "All")
    )
  }
}

# https://www.data-to-viz.com/graph/lollipop.html
lollipop <- function(data, varname, groupvarname) {
  varname_ <- ensym(varname)
  groupvar_ <- ensym(groupvarname)

  data %>%
    filter(!is.na(!!varname_)) |>
    tabyl(!!varname_, !!groupvar_) %>%
    adorn_percentages("col") %>%
    pivot_longer(cols = -!!varname_) %>%
    ggplot() +
    geom_segment(
      aes(
        y = !!varname_,
        yend = !!varname_,
        x = 0,
        xend = value
      ),
      color = "grey"
    ) +
    geom_point(
      aes(
        y = !!varname_,
        x = value,
        color = name
      ),
      size = 3
    ) +
    scale_x_continuous(
      labels = scales::percent_format(),
      limits = c(0, 1),
      expand = c(0, 0.05)
    ) +
    scale_colour_viridis_d(limits = rev) +
    # theme_ipsum() +
    theme(
      legend.position = "none",
      panel.grid.major.y = element_blank(),
      panel.border = element_blank(),
      panel.spacing = unit(0.1, "lines"),
      strip.text.x = element_text(size = 12)
    ) +
    xlab("Percentage") +
    ylab("") +
    facet_wrap(~name, ncol = 1)
}

# Correlation plot - rescales percentage values from 0--100 to 0--1
cor_plot <- function(data, var1, var2, smooth = FALSE) {
  data <- data |>
    mutate("{var1}" := .data[[var1]] / 100, "{var2}" := .data[[var2]] / 100)

  # print(summary(data[,var1]))
  # print(summary(data[,var2]))

  # spearmans_rho <- cor(
  #   x = .data[[var1]],
  #   y = .data[[var2]],
  #   method = 'spearman',
  #   use = "pairwise.complete.obs"
  # )
  # plot_label <- sprintf("\"Spearman's\" ~ rho == %0.2f", spearmans_rho)
  # plot_label <- sprintf(" ~ rho == %0.2f", spearmans_rho)
  plot_label <- ""

  # Switched to specify cartesian fixed coordinates and used this for range limits
  # instead of scale_x_continuous to avoid error message when fitting smoothed line
  p <- data %>%
    ggplot() +
    geom_point(aes(x = .data[[var1]], y = .data[[var2]])) +
    geom_abline(intercept = 0, slope = 1, linetype = 2) +
    geom_vline(xintercept = 0.80, colour = "red") +
    geom_hline(yintercept = 0.80, colour = "red") +
    annotate(
      "text",
      x = 0.05,
      y = 0.95,
      label = plot_label,
      parse = TRUE,
      size = 8
    ) +
    scale_y_continuous(
      labels = scales::label_percent(),
      breaks = seq(0, 1, by = 0.1)
    ) +
    scale_x_continuous(
      labels = scales::label_percent(),
      breaks = seq(0, 1, by = 0.1)
    ) +
    theme(
      axis.line = element_line(size = 1, colour = "black", linetype = 1),
      # axis.text.x = element_text(angle=0, size=9, face=1, hjust=1, vjust=1),
      # axis.title.x = NULL,
      axis.title = element_text(size = 14),
      axis.text = element_text(size = 14),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.background = element_blank(),
      aspect.ratio = 1
    ) +
    coord_fixed(ratio = 1, xlim = c(0, 1), ylim = c(0, 1)) +
    labs(x = var1, y = var2)

  if (smooth != FALSE) {
    p +
      geom_smooth(aes(x = .data[[var1]], y = .data[[var2]]), se = FALSE)
  } else {
    p
  }
}

# factor -> labelled (keeps level order as 1..K; carries variable label if present)
fct_to_labelled <- function(x) {
  if (!is.factor(x)) {
    return(x)
  }
  haven::labelled(
    x = as.integer(x), # underlying codes 1..K
    labels = setNames(seq_along(levels(x)), levels(x)), # value labels
    label = attr(x, "label", exact = TRUE) # variable label (if any)
  )
}

# flag columns 1) numeric AND 2) unique values, excluding NAs, match 0 or 1
is_binary01 <- function(x) {
  is.numeric(x) && setequal(na.omit(unique(x)), c(0, 1))
}

# Assign function to use raw dictionary to label variable and values in SHINE df
label_df <- function(data, dictionary) {
  dict <- dictionary |>
    filter(.data$variable %in% names(data))

  purrr::reduce(
    seq_len(nrow(dict)),
    .init = data,
    .f = function(df, i) {
      var_name <- dict$variable[[i]]
      var_label <- dict$label[[i]]
      val_labels <- dict$value_labels[[i]]

      if (!var_name %in% names(df)) {
        return(df)
      }

      x <- df[[var_name]]

      # Date or no value labels: just attach variable label
      if (
        inherits(x, "Date") || is.null(val_labels) || length(val_labels) == 0
      ) {
        attr(x, "label") <- var_label
        df[[var_name]] <- x
        return(df)
      }

      # Otherwise: value labels + variable label via haven::labelled()
      df[[var_name]] <- haven::labelled(
        x,
        labels = val_labels,
        label = var_label
      )

      df
    }
  )
}

# Preview or save figures
preview_and_save <- function(plot, filename = NULL, w = 34, h = 17, dpi = 300) {
  path <- tempfile(fileext = ".png")

  if (!is.null(filename)) {
    path <- here("figures", paste0(filename, ".png"))
  }

  ggsave(path, plot = plot, width = w, height = h, units = "cm", dpi = dpi)

  browseURL(path) # opens in your default image viewer
}

# Round and format number to desired decimal places, trim leading blanks
number_helper <- function(x, digits = 2) {
  format(round(x, digits), nsmall = digits, trim = TRUE)
}

# Flag outlying values
is_outlier <- function(
  x,
  method = c("iqr", "3sd"),
  low = TRUE,
  high = TRUE
) {
  method <- match.arg(method)
  # 3sd assumes normality, is influenced by outliers, and has small sample problems
  # iqr robust to outliers and normality and works with small samples

  if (!low && !high) {
    stop("At least one of `low` or `high` must be TRUE.")
  }

  if (method == "iqr") {
    q <- quantile(x, c(0.25, 0.75), na.rm = TRUE, names = FALSE)
    spread <- 1.5 * (q[2] - q[1])
    lower <- q[1] - spread
    upper <- q[2] + spread
  } else {
    centre <- mean(x, na.rm = TRUE)
    spread <- 3 * sd(x, na.rm = TRUE)
    lower <- centre - spread
    upper <- centre + spread
  }

  is_low <- if (low) x < lower else FALSE
  is_high <- if (high) x > upper else FALSE

  is_low | is_high
}
