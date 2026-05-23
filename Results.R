rm(list = ls())

library(ggplot2)
library(tidyverse)

##DATA ----
results <- read_csv("Data/Analysis_Results_Table.csv") |>
  slice(1:22) |>
  select(1:18) |>
  mutate(
    Label = paste0(Species, "\n", Trait),
    Label = factor(Label, levels = rev(unique(Label)))
  )

results <- results |>
  mutate(
    `CI lwr unc` = pmax(`CI lwr unc`, 0),
    `CI upr unc` = pmin(`CI upr unc`, 1),
    `CI lwr cor` = pmax(`CI lwr cor`, 0),
    `CI upr cor` = pmin(`CI upr cor`, 1)
  )
str(results)

##COLOUR PALETTE ----
study_colours <- c(
  "Dixon et al., 2015"    = "#C04828",
  "Jury et al., 2019"     = "#1D6B4F",
  "Kenkel et al., 2015"   = "#3B72B5",
  "Manzello et al., 2018" = "#8B5E3C",
  "Muller et al., 2021"   = "#7B4F9E",
  "Zhang et al. 2019"     = "#B5860D"
)

##FIGURE 1: SCATTER PLOT ----
p_scatter <- ggplot(results,
                    aes(x = `H2 Uncorrected`,
                        y = `H2 Corrected`,
                        colour = Study)) +
  geom_abline(intercept = 0, slope = 1,
              linetype = "dashed", colour = "grey50", linewidth = 0.6) +
  geom_errorbar(aes(ymin = `CI lwr cor`, ymax = `CI upr cor`),
                width = 0, linewidth = 0.4, alpha = 0.5) +
  geom_point(size = 3, alpha = 0.9) +
  scale_colour_manual(values = study_colours) +
  scale_x_continuous(limits = c(0, 1.02), breaks = seq(0, 1, 0.25)) +
  scale_y_continuous(limits = c(0, 1.02), breaks = seq(0, 1, 0.25)) +
  labs(
    x = expression(paste(italic(H)^2, " uncorrected (without ", italic(V)[F], ")")),
    y = expression(paste(italic(H)^2, " corrected (with ", italic(V)[F], ")")),
    colour = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(legend.position = "right", aspect.ratio = 1)

ggsave("Plots/Figure1_Scatter.png", p_scatter,
       width = 18, height = 16, units = "cm", dpi = 300, bg = "white")

##FIGURE 2: BAR CHART ----
results_bar <- results |>
  mutate(
    Label_bar = paste0(gsub(".*\\.", "", Species), " — ", Trait),
    Label_bar = fct_reorder(Label_bar, `VF/VP_uncorrected`)
  )

p_bar <- ggplot(results_bar,
                aes(x = `VF/VP_uncorrected`, y = Label_bar, fill = Study)) +
  geom_col(width = 0.7, alpha = 0.85) +
  scale_x_continuous(limits = c(0, 0.80),
                     breaks = seq(0, 0.8, 0.2),
                     labels = scales::percent_format(accuracy = 1)) +
  scale_fill_manual(values = study_colours) +
  labs(
    x = expression(paste(italic(V)[F], " / ", italic(VP)[uncorrected])),
    y = NULL,
    fill = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(legend.position = "right",
        axis.text.y = element_text(size = 8))

ggsave("Plots/Figure2_BarChart.png", p_bar,
       width = 18, height = 20, units = "cm", dpi = 300, bg = "white")

