# Permutation + plot script from Julia Felice

setwd("/Users/juliafelice/Desktop/EEB_331")

# load data
ped <- read.csv("marmot_Parentage_Informed_Pedigree.csv", stringsAsFactors = FALSE)
meta <- read.csv("RADseq_marmot_metadata.csv", stringsAsFactors = FALSE)

# Assign breeding status
dams <- ped$dam
sires <- ped$sire

parent_ids <- c(dams, sires)
parent_ids <- parent_ids[!is.na(parent_ids)]
parent_ids <- parent_ids[parent_ids != ""]
parent_ids <- parent_ids[parent_ids != "0"]
parent_ids <- parent_ids[parent_ids != "Unknown"]

breeder_ids <- unique(parent_ids)

breeding_df <- data.frame(id = ped$id, stringsAsFactors = FALSE)
breeding_df$breeding_status <- ifelse(
  breeding_df$id %in% breeder_ids,
  "breeder",
  "nonbreeder"
)

breeding_df <- breeding_df[!duplicated(breeding_df$id), ]

#match IDs and location
meta$id <- paste0("UID_", meta$uid)

location_df <- meta[, c("id", "col_area")]
location_df <- location_df[!is.na(location_df$col_area), ]
location_df <- location_df[location_df$col_area != "", ]
location_df <- location_df[!duplicated(location_df$id), ]

#merge
final_df <- merge(breeding_df, location_df, by = "id")

# Assugn up and down valley
library(dplyr)

final_df <- final_df %>%
  mutate(col_class = case_when(
    grepl("river", col_area) ~ "down",
    grepl("mm", col_area) ~ "up",
    grepl("picnic", col_area) ~ "up",
    grepl("cliff", col_area) ~ "up",
    col_area %in% c("bench", "horsemound", "rvannex", "gothictown", "avalanche") ~ "down",
    col_area %in% c("boulder", "northpk") ~ "up"
  ))

# Check
table(final_df$breeding_status, final_df$col_class)
head(final_df)

#Save file
write.csv(final_df, "final_marmot_table.csv", row.names = FALSE)
f

#### recalculated FST in adroit and permutation test

### Calculate P value up valley
#load results in R
perm <- read.table("perm_results_up.txt", header = TRUE)
perm <- perm[!is.na(perm$mean_fst), ]
#check
head(perm)

# remove NA just in case
perm <- perm[!is.na(perm$mean_fst), ]

obs <- 0.0059448  # your P value
obs_up <- 0.0059448

# p value
p_value <- mean(abs(perm$mean_fst) >= abs(obs))

p_value

### Calculate P value down valley 
# load data into R
up <- read.table("perm_results_up.txt", header = TRUE) # again just in case
down <- read.table("perm_results_down.txt", header = TRUE)

# optional check
head(up)
head(down)

summary(up$mean_fst)
summary(down$mean_fst)

#compute p values
obs_up    <-  0.0059448
obs_down  <- -0.0077003
obs_delta <-  obs_up - obs_down

up   <- read.table("perm_results_up.txt",   header = TRUE)
down <- read.table("perm_results_down.txt", header = TRUE)
up   <- up[!is.na(up$mean_fst), ]
down <- down[!is.na(down$mean_fst), ]

p_up    <- mean(abs(up$mean_fst)   >= abs(obs_up))
p_down  <- mean(abs(down$mean_fst) >= abs(obs_down))

## delta calculation
delta_perm <- up$mean_fst - down$mean_fst
p_delta    <- mean(abs(delta_perm) >= abs(obs_delta))

cat("p up:", p_up, "| p down:", p_down, "| p delta:", p_delta, "\n")

# Make plot
hist(delta_perm,
     breaks = 30,
     main = "Permutation Distribution of ΔFST",
     xlab = "Up Valley FST − Down Valley FST",
     col = "#CDB4DB",
     border = "black")  # THIS fixes the issue
abline(v = obs_delta, col = "black", lwd = 3, lty = 2)
legend("topleft", legend = "Observed delta FST",
       col = "black", lwd = 3, lty = 2, bty = "n",
       inset = c(0.02, 0.02))
