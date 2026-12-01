# compare_snapshots.R ----------------------------------------------------------
# July vs November snapshot of the same line list, by onset week and onset day.
#
# For each onset week/day it counts:
#   jul      : cases in the July file (reported up to the July cutoff)
#   nov_asof : cases in the November file with DT_DIGITA <= July cutoff
#   nov      : all cases in the November file
#
# and splits the change from July to November into:
#   revision = nov_asof - jul  -> same reporting period, different database
#                                 (discarded/deleted records, changed dates or UF)
#   late     = nov - nov_asof  -> cases reported after the July cutoff
#
# Outputs: PNG plots and a CSV table in `out_dir`.

suppressPackageStartupMessages({
  library(arrow)
  library(dplyr)
  library(tidyr)
  library(lubridate)
  library(ggplot2)
})

# ---- Settings ----------------------------------------------------------------
file_jul <- "dengue-sp-july.parquet"
file_nov <- "dengue-sp-nov.parquet"
uf       <- 35
years    <- 2025:2026
from     <- as.Date("2026-01-01")   # first onset date shown
cutoff   <- NULL                    # NULL = last DT_DIGITA in the July file
out_dir  <- "snapshot_comparison"

# ---- Data --------------------------------------------------------------------
read_snapshot <- function(path) {
  read_parquet(path, col_select = c("SG_UF", "DT_SIN_PRI", "DT_DIGITA")) |>
    mutate(SG_UF = as.numeric(SG_UF)) |>
    filter(SG_UF %in% uf) |>
    transmute(DT_SIN_PRI = as.Date(DT_SIN_PRI), DT_DIGITA = as.Date(DT_DIGITA)) |>
    filter(!is.na(DT_SIN_PRI), epiyear(DT_SIN_PRI) %in% years)
}

week_start  <- function(x) x - as.integer(format(x, "%w"))   # Sunday of the epiweek
epiweek_lab <- function(x) sprintf("%02d/%02d", epiweek(x), epiyear(x) %% 100)

jul <- read_snapshot(file_jul)
nov <- read_snapshot(file_nov)
if (is.null(cutoff)) cutoff <- max(jul$DT_DIGITA, na.rm = TRUE)
nov_asof <- filter(nov, !is.na(DT_DIGITA), DT_DIGITA <= cutoff)

message("July cutoff: ", format(cutoff, "%d/%m/%Y"),
        " | July records: ", nrow(jul),
        " | November records: ", nrow(nov),
        " (", nrow(nov_asof), " reported by the July cutoff)")

# ---- Counts ------------------------------------------------------------------
count_by <- function(d, scale, name) {
  d <- if (scale == "weekly") mutate(d, t = week_start(DT_SIN_PRI)) else mutate(d, t = DT_SIN_PRI)
  count(d, t, name = name)
}

make_table <- function(scale) {
  # weekly: last complete onset week before the cutoff (as in nowcaster)
  last_t <- if (scale == "weekly") week_start(cutoff + 1) - 7 else cutoff
  start  <- if (scale == "weekly") week_start(from) else from
  grid <- tibble(t = seq(start, last_t, by = if (scale == "weekly") 7 else 1))
  
  grid |>
    left_join(count_by(jul, scale, "jul"), by = "t") |>
    left_join(count_by(nov_asof, scale, "nov_asof"), by = "t") |>
    left_join(count_by(nov, scale, "nov"), by = "t") |>
    mutate(across(c(jul, nov_asof, nov), ~ coalesce(.x, 0L)),
           revision = nov_asof - jul,
           late     = nov - nov_asof,
           change   = nov - jul,
           change_pct = 100 * change / pmax(jul, 1),
           scale = scale)
}

tab <- bind_rows(make_table("weekly"), make_table("daily"))

dir.create(out_dir, showWarnings = FALSE)
write.csv(tab |> mutate(t = format(t)), file.path(out_dir, "snapshot_counts.csv"), row.names = FALSE)

# ---- Plots -------------------------------------------------------------------
x_scale <- function(scale) {
  if (scale == "weekly") {
    scale_x_date(breaks = function(l) seq(week_start(l[1]) + 7, l[2], by = "2 weeks"),
                 labels = epiweek_lab, name = "Epiweek of onset")
  } else {
    scale_x_date(date_breaks = "2 weeks", date_labels = "%d/%m", name = "Date of onset")
  }
}

theme_set(theme_bw(base_size = 12) +
            theme(legend.position = "bottom",
                  axis.text.x = element_text(angle = 90, vjust = 0.5)))

cols <- c("July file" = "grey55",
          "November file, reported by July cutoff" = "#E69F00",
          "November file, all" = "black")

for (sc in c("weekly", "daily")) {
  d <- filter(tab, scale == sc)
  unit <- if (sc == "weekly") "week" else "day"
  
  # 1. The three curves
  long <- d |>
    select(t, `July file` = jul,
           `November file, reported by July cutoff` = nov_asof,
           `November file, all` = nov) |>
    pivot_longer(-t, names_to = "snapshot", values_to = "cases") |>
    mutate(snapshot = factor(snapshot, levels = names(cols)))
  
  p1 <- ggplot(long, aes(t, cases, colour = snapshot)) +
    geom_line(linewidth = 0.7) +
    geom_point(size = if (sc == "weekly") 1.2 else 0.4) +
    geom_vline(xintercept = cutoff, linetype = "dashed", colour = "grey40") +
    scale_colour_manual(values = cols, name = NULL) +
    x_scale(sc) +
    labs(y = "Nº Cases",
         title = sprintf("Cases by onset %s: July vs November snapshot", unit),
         subtitle = sprintf("Dashed line: July cutoff (%s)", format(cutoff, "%d/%m/%Y")))
  
  # 2. Change from July to November, split into revision and late reports
  parts <- d |>
    select(t, `Late reports (after July cutoff)` = late,
           `Revision (same period, changed database)` = revision) |>
    pivot_longer(-t, names_to = "component", values_to = "cases")
  
  p2 <- ggplot(parts, aes(t, cases, fill = component)) +
    geom_col(width = if (sc == "weekly") 6 else 0.9) +
    geom_hline(yintercept = 0, colour = "grey30") +
    scale_fill_manual(values = c("Late reports (after July cutoff)" = "#0072B2",
                                 "Revision (same period, changed database)" = "#D55E00"),
                      name = NULL) +
    x_scale(sc) +
    labs(y = "November - July (cases)",
         title = sprintf("What changed per onset %s between July and November", unit),
         subtitle = "Positive: cases added. Negative revision: records removed or moved away.")
  
  # 3. Relative change
  p3 <- ggplot(d, aes(t, change_pct)) +
    geom_col(fill = "grey40", width = if (sc == "weekly") 6 else 0.9) +
    geom_hline(yintercept = 0) +
    x_scale(sc) +
    labs(y = "(November - July) / July (%)",
         title = sprintf("Relative change per onset %s", unit))
  
  w <- if (sc == "weekly") 10 else 13
  ggsave(file.path(out_dir, sprintf("%s_1_curves.png", sc)), p1, width = w, height = 5.5, dpi = 150)
  ggsave(file.path(out_dir, sprintf("%s_2_components.png", sc)), p2, width = w, height = 5.5, dpi = 150)
  ggsave(file.path(out_dir, sprintf("%s_3_relative.png", sc)), p3, width = w, height = 4.5, dpi = 150)
}

# ---- Summary -----------------------------------------------------------------
summary_tab <- tab |>
  group_by(scale) |>
  summarise(steps = n(),
            steps_with_negative_revision = sum(revision < 0),
            jul = sum(jul), nov = sum(nov),
            revision = sum(revision), late = sum(late),
            .groups = "drop")
print(summary_tab)
message("Plots and table written to ", normalizePath(out_dir))
