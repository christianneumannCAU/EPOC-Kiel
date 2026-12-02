
###############################################################################
# SUPPLEMENTARY FIGURE – Individual EEG power changes
###############################################################################

library(dplyr)
library(tidyr)
library(ggplot2)

# Prepare data
plot_data <- merged_clean %>%
  transmute(
    group = factor(
      group_Fatigue,
      levels = c(
        "clinically relevant fatigue",
        "no clinically relevant fatigue"
      ),
      labels = c("CSF", "No CSF")
    ),
    Alpha = alpha_peak_power_post - alpha_peak_power_pre,
    Theta = theta_peak_power_post - theta_peak_power_pre
  ) %>%
  pivot_longer(
    cols = c(Alpha, Theta),
    names_to = "Frequency",
    values_to = "PowerChange"
  ) %>%
  filter(!is.na(group), !is.na(PowerChange)) %>%
  mutate(
    Frequency = factor(
      Frequency,
      levels = c("Alpha", "Theta"),
      labels = c("A   Alpha", "B   Theta")
    )
  )

# Check sample sizes
plot_data %>%
  count(Frequency, group) %>%
  print()

###############################################################################
# COLORS
###############################################################################

plot_colors <- c(
  "CSF" = "#CC79A7",
  "No CSF" = "#82325E"
)

###############################################################################
# PLOT
###############################################################################

p_individual <- ggplot(
  plot_data,
  aes(x = group, y = PowerChange, fill = group)
) +
  
  # Reference line: no pre-post change
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "grey60",
    linewidth = 0.5
  ) +
  
  # Individual data points
  geom_point(
    shape = 21,
    color = "black",
    stroke = 0.15,
    size = 1.8,
    alpha = 0.5,
    position = position_jitter(
      width = 0.14,
      height = 0,
      seed = 42
    )
  ) +
  
  # Boxplots
  geom_boxplot(
    width = 0.28,
    outlier.shape = NA,
    alpha = 0.25,
    color = "black",
    linewidth = 0.6
  ) +
  
  # Separate panels
  facet_wrap(
    ~ Frequency,
    scales = "free_y",
    nrow = 1
  ) +
  
  scale_fill_manual(values = plot_colors) +
  
  labs(
    x = NULL,
    y = "Post − Pre Peak Power (µV²)"
  ) +
  
  theme_minimal(base_size = 13) +
  
  theme(
    legend.position = "none",
    strip.text = element_text(
      size = 15,
      face = "bold"
    ),
    axis.text.x = element_text(
      size = 12,
      face = "bold"
    ),
    axis.title.y = element_text(size = 13),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.spacing = grid::unit(2, "cm")
  )

p_individual

###############################################################################
# EXPORT
###############################################################################

ggsave(
  "C:/Users/chris/Desktop/EPOC/EPOC-Kiel/03_figures/06_eeg_peaks/Supplementary_EEG_Individual.pdf",
  plot = p_individual,
  width = 200,
  height = 130,
  units = "mm",
  dpi = 600
)

ggsave(
  "C:/Users/chris/Desktop/EPOC/EPOC-Kiel/03_figures/06_eeg_peaks/Supplementary_EEG_Individual.png",
  plot = p_individual,
  width = 200,
  height = 130,
  units = "mm",
  dpi = 600
)
