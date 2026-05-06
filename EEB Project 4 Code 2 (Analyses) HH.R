#Created by Hayden Hajovsky
#Updated: 4/17/26


library(dplyr)
library(ggplot2)
library(ggpubr)
setwd("/Users/hayde/OneDrive/Documents/EE") # set to your own local directory!

# constants
genome_size <- 2319465413 # in nucleotide base pairs, I cal'd this for you!

#Let's read our finished csv files
merged_roh_marm_data <- read.csv ("merged_roh_marm_data.csv")
roh_segments <- read.csv ("roh_segments.csv")
roh_summary <- read.csv ("roh_summary.csv")

#Now let's get to Plotting

#Distribution of ROH Segment Lengths

mean_val <- mean(roh_segments$length_bp, na.rm = TRUE)
median_val <- median(roh_segments$length_bp, na.rm = TRUE)

ggplot(roh_segments, aes(x = length_bp)) +
  geom_histogram(aes(y = after_stat(ifelse(count > 0, count, NA))), fill = "lightblue", color = "black") +
  geom_vline(xintercept = mean_val, color = "blue", linetype = "dashed") +
  geom_vline(xintercept = median_val, color = "red") +
  annotate("text", x = mean_val + 10000000, y = Inf, label = paste("Mean =", round(mean_val, 2)),
           vjust = 2, color = "blue") +
  annotate("text", x = median_val + 10000000, y = Inf, label = paste("Median =", round(median_val, 2)),
           vjust = 4, color = "red") +
  scale_y_log10() + 
  labs(
  x = "ROH Length (bp)",
  y = "Count (log10)",
  title = "Distribution of ROH Segment Lengths"
)

ggsave("Dist_NSEG.pdf")

# visualize the distribution of FROH

mean_val_FROH <- mean(roh_summary$FROH, na.rm = TRUE)
median_val_FROH <- median(roh_summary$FROH, na.rm = TRUE)

#This one sometimess has an error, so you may need to run it manually
ggplot(roh_summary, aes(x = FROH)) +
  geom_histogram(fill = "lightblue", color = "black") +
  geom_vline(xintercept = mean_val_FROH, color = "blue", linetype = "dashed") +
  geom_vline(xintercept = median_val_FROH, color = "red") +
  annotate("text", x = -Inf, y = Inf, label = paste("Mean =", round(mean_val_FROH, 2)),
           hjust = -0.1, vjust = 2, color = "blue") +
  annotate("text", x = -Inf, y = Inf, label = paste("Median =", round(median_val_FROH, 2)),
           hjust = -0.1, vjust = 4, color = "red") +
  labs(
    x = "FROH",
    y = "Number of Individuals",
    title = "Distribution of FROH"
  )

ggsave("Dist_FROH.pdf")


#Histogram of Mean FROH by Colony

kruskal.test(FROH ~ col_area, data = merged_roh_marm_data)

col_area_kruskal_p_value <- 0.0007872

pairwise.wilcox.test(merged_roh_marm_data$FROH,
                     merged_roh_marm_data$col_area,
                     p.adjust.method = "BH")

ggplot(merged_roh_marm_data %>% 
         filter(!is.na(col_area), !is.na(FROH)), 
       aes(x = col_area, y = FROH, fill = col_area)) +
  stat_summary(fun = mean, geom = "bar", color = "black") +
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2) +
  annotate("text",
           x = length(unique(merged_roh_marm_data$col_area)) / 2 + 0.5,
           y = max(merged_roh_marm_data$FROH, na.rm = TRUE) * 0.8,
           label = paste("Kruskal p =", col_area_kruskal_p_value),
           size = 5) + 
  labs(
    x = "Colony",
    y = "Mean FROH",
    title = "Mean FROH by Colony"
  ) + theme(axis.text.x = element_blank())

ggsave("Mean_FROH_Colony.pdf")


#Mean FROH by Sex

wilcox_sex_FROH <- wilcox.test(FROH ~ sex, data = merged_roh_marm_data)

pval_sex_FROH <- signif(wilcox_sex_FROH$p.value, 3)

mean_labels_sex <- merged_roh_marm_data %>%
  filter(!is.na(sex), !is.na(FROH)) %>%
  group_by(sex) %>%
  summarise(mean_FROH = mean(FROH)) %>%
  mutate(y_pos = max(merged_roh_marm_data$FROH, na.rm = TRUE) * 1.05) 

ggplot(merged_roh_marm_data %>% 
         filter(!is.na(sex), !is.na(FROH)), 
       aes(x = sex, y = FROH, fill = sex)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(aes(color = sex), width = 0.2, alpha = 0.5) +
  
  # Mean labels (clean + controlled)
  geom_text(data = mean_labels_sex,
            aes(x = sex, y = y_pos,
                label = paste0("Mean = ", round(mean_FROH, 4))),
            inherit.aes = FALSE,
            size = 5) +
  
  # Wilcoxon p-value (visible again)
  annotate("text",
           x = 1.5,
           y = max(merged_roh_marm_data$FROH, na.rm = TRUE) * 1.12,
           label = paste("Wilcoxon p =", pval_sex_FROH),
           size = 5) +
  
  labs(
    x = "Sex",
    y = "FROH",
    title = "FROH by Sex"
  ) +
  theme_minimal() +
  scale_x_discrete(na.translate = FALSE) +
  expand_limits(y = max(mean_labels_sex$y_pos) * 1.1)

ggsave("Mean_FROH_Sex.pdf")


#Plot NSEG vs. ROH with best fit line

ggplot(merged_roh_marm_data, aes(x = NSEG, y = FROH)) + 
  geom_point() + 
  stat_smooth(method = lm) + 
  stat_regline_equation(
    label.x.npc = "left",
    label.y.npc = c(0.95)
  ) +
  stat_cor(method = "pearson",
           label.x.npc = "left",
           label.y.npc = 0.8) +
  labs(title = "Number of ROH Segments vs. FROH",
       x = "Number of ROH Segments",
       y = "FROH") + 
  theme_minimal()

ggsave("NSEG_v_ROH.pdf")

#Mean Length of Segment vs. FROH

ggplot(merged_roh_marm_data, aes(x = mean_length, y = FROH)) + 
  geom_point() + 
  stat_smooth(method = lm) + 
  stat_regline_equation(
    label.x.npc = "left",
    label.y.npc = c(0.95)
  ) +
  stat_cor(method = "pearson",
           label.x.npc = "left",
           label.y.npc = 0.8) +
  labs(title = "Mean Length of ROH Segments vs. FROH",
       x = "Mean Length of ROH Segments",
       y = "FROH") + 
  theme_minimal()

ggsave("Mean_ROH_Length_v_FROH.pdf")


ggplot(merged_roh_marm_data %>% 
         filter(!is.na(sex), !is.na(FROH)),
       aes(x = NSEG, y = FROH, color = sex)) + 
  geom_point() + 
  stat_smooth(method = lm) + 
  stat_regline_equation(
    label.x.npc = "left",
    label.y.npc = c(0.95, 0.9)
  ) +
  labs(title = "Number of ROH Segments vs. FROH (By Sex)",
       x = "Number of ROH Segments",
       y = "FROH",
       color = "Sex") +
  theme_minimal()

ggsave("NSEG_v_FROH_Sex.pdf")




ggplot(merged_roh_marm_data %>% 
         filter(!is.na(col_area), !is.na(FROH)),
       aes(x = NSEG, y = FROH, color = col_area)) + 
  geom_point() +
  labs(title = "Number of ROH Segments vs. FROH (By Colony)",
       x = "Number of ROH Segments",
       y = "FROH",
       color = "Colony") +
  theme_minimal()


ggsave("NSEG_v_ROH_Colony.pdf")






