# Hannah Floyd
# Code Description: Here, I generate a two-panel figure,
# Plot A is the distribution of SNP-level Fst, and Plot B shows bootstrapping distribution (n=2000)
# Then I generate a table depicting SNP-level Fst and the weighted Fst estimate 

library(ggplot2)
library(patchwork)
library(xfun)
# install.packages("xfun")

setwd("/Users/hannahfloyd/R_eeb331/Fst_Analysis")

# Read in .fst file
fst <- read.table("breeder_vs_nonbreeder_fst.weir.fst", header = TRUE)
colnames(fst)[3] <- "FST"

fst <- fst[!is.na(fst$FST), ]
fst$FST[fst$FST < 0] <- 0

# Summary values to define two key FST values for plot A
observed_mean_fst <- mean(fst$FST) # avg of ALL SNP-level FST vals in dataset
observed_weighted_fst <- 0.00323 # weighted FST val output comes from vcftools 

# Makes sure that decimals are formatted with the same number of places (.5%)
mean_label <- sprintf("%.5f", observed_mean_fst)
weighted_label <- sprintf("%.5f", observed_weighted_fst)

# Bootstrapping, n=2000 times 
set.seed(123)
n_boot <- 2000

# boot_means = means of the 2000 bootstrapped FST vals
boot_means <- replicate(n_boot, {
  boot_sample <- sample(fst$FST, size = length(fst$FST), replace = TRUE)
  mean(boot_sample)
})

# Calculates specific quantifies of bootstrapping distribution; 
# 2.5th percentile = lower bound, 97.5th percentile= upper bound
# Generates 95% Confidence Interval (97.5-2.5 = 95% of values fall within this range)
boot_ci <- quantile(boot_means, probs = c(0.025, 0.975)) #ci = confidence interval
boot_df <- data.frame(boot_mean_fst = boot_means)

# Estimate of mean Fst = 0.00730
# Makes sure that decimals are formatted with same number of places again (.5%)
ci_lower <- sprintf("%.5f", boot_ci[1])
ci_upper <- sprintf("%.5f", boot_ci[2])

# General plot settings
common_theme <- theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    axis.title = element_text(face = "bold", size = 12),
    axis.text = element_text(size = 10),
    panel.grid.minor = element_blank()
  )

# Plot 1A: Distribution of SNP-Level FST Values 
 
  geom_histogram(
    bins = 50,
    fill = "#4C72B0",
    color = "black",
    linewidth = 0.2
  ) +
  geom_vline(
    xintercept = observed_mean_fst,
    color = "black",
    linewidth = 0.9
  ) +
  geom_vline(
    xintercept = observed_weighted_fst,
    color = "red",
    linetype = "dashed",
    linewidth = 0.9
  ) +
  annotate(
    "label",
    x = 0.013,
    y = 9500,
    label = paste0("Mean SNP-level FST = ", mean_label),
    hjust = 0,
    size = 4.5,
    fill = "white",
    label.size = 0.25
  ) +
  annotate(
    "label",
    x = 0.013,
    y = 8800,
    label = paste0("Weighted mean FST = ", weighted_label),
    hjust = 0,
    size = 4.5,
    color = "red",
    fill = "white",
    label.size = 0.25
  ) +
  labs(
    title = "(A) Distribution of SNP-level FST values",
    x = "SNP-level FST",
    y = "Number of SNPs"
  ) +
  coord_cartesian(xlim = c(0, 0.21)) +
  common_theme

# Plot 1B: Bootstrap Distribution
p2 <- ggplot(boot_df, aes(x = boot_mean_fst)) +
  geom_histogram(
    bins = 40,
    fill = "#55A868",
    color = "black",
    linewidth = 0.2
  ) +
  geom_vline(
    xintercept = observed_mean_fst,
    color = "black",
    linewidth = 0.9
  ) +
  geom_vline(
    xintercept = boot_ci[1],
    color = "darkgreen",
    linetype = "dashed",
    linewidth = 0.8
  ) +
  geom_vline(
    xintercept = boot_ci[2],
    color = "darkgreen",
    linetype = "dashed",
    linewidth = 0.8
  ) +
  annotate(
    "label",
    x = 0.00695,
    y = 205,
    label = paste0("95% bootstrap CI\n[", ci_lower, ", ", ci_upper, "]"),
    hjust = 0,
    vjust = 1,
    size = 4.2,
    color = "darkgreen",
    fill = "white",
    label.size = 0.25,
    lineheight = 1.1
  ) +
  annotate(
    "label",
    x = 0.00695,
    y = 178,
    label = paste0("Observed mean FST = ", mean_label),
    hjust = 0,
    vjust = 1,
    size = 4.2,
    fill = "white",
    label.size = 0.25
  ) +
  scale_y_continuous(limits = c(0, 220)) +
  labs(
    title = "(B) Bootstrap distribution of mean FST",
    x = "Bootstrapped mean FST",
    y = "Bootstrap replicates"
  ) +
  common_theme

# Combine plots using patchwork package and save

final_plot <- p1 | p2

print(final_plot)

ggsave(
  filename = "fst_two_panel_figure_polished.png",
  plot = final_plot,
  width = 11,
  height = 5.5,
  dpi = 300
)

#################

# Generate table  

library(gridExtra)
library(grid)
library(gtable)

fst_table <- data.frame( # turns fst data output into simple df
  Group = c("Breeders", "Non-breeders"),
  Breeders = c("—", "0.00323"),
  `Non-breeders` = c("0.00730", "—"),
  check.names = FALSE
)

# table_grob takes fst_table df and makes it into a graphical object (aka grob) to be saved as an image
table_grob <- tableGrob(
  fst_table,
  rows = NULL, # removes row names 
  theme = ttheme_minimal(
    colhead = list( # formats header
      fg_params = list(fontface = "bold"), # makes header row boldface type
      bg_params = list(fill = "#E6E6E6") # light grey background 
    ),
    core = list( # formats body of table below header 
      fg_params = list(cex = 1.2),
      bg_params = list(fill = "white"),
      padding = unit(c(6, 6), "mm") # adds 6 mm of space in each cell to even out table 
    )
  )
)

# Adds outer border to table 
table_grob <- gtable_add_grob(
  table_grob,
  grobs = rectGrob(
    gp = gpar(fill = NA, col = "black", lwd = 1)
  ),
  t = 1,
  b = n_rows,
  l = 1,
  r = n_cols
)

# Saves png image of table 

png("fst_table.png", width = 2000, height = 800, res = 300)
grid.draw(table_grob)
dev.off()