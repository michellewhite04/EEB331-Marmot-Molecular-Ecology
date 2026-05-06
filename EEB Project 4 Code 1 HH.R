# Created by Michelle White on March 1, 2026 
# Edited by Hayden Hajovsky on Apr 17, 2026
# I took the first part of the script we made in precept and I changed it to output 3 new csv files that will help us down the line
# This way, we can have those files in our directory, and not have to keep remaking them whenever we boot up R studio again!

library(dplyr)
library(ggplot2)
setwd("/Users/hayde/OneDrive/Documents/EE") # set to your own local directory!

# constants
genome_size <- 2319465413 # in nucleotide base pairs, I cal'd this for you!

# read in the ROH output from bcftools that we did in precept
lines <- readLines("Marmots_maf3_geno90_mind20_ROH.txt")
lines <- lines[!grepl("^#", lines)]
rg_lines <- lines[grepl("^RG", lines)]

# extract ROH segments based on file structure
roh_segments <- read.table(
  text = rg_lines,
  header = FALSE,
  stringsAsFactors = FALSE
)

# add back in column names based on read group (RG) headers
colnames(roh_segments) <- c(
  "type",
  "sample",
  "chr",
  "start",
  "end",
  "length_bp",
  "n_markers",
  "quality"
)

# calculate some basic metrics

roh_summary <- roh_segments %>%
  mutate(length_bp = as.numeric(end) - as.numeric(start)) %>%
  group_by(sample) %>%
  summarise(
    NSEG = n(),
    total_bp = sum(length_bp),
    mean_bp = mean(length_bp),
    mean_length = total_bp / NSEG
  )

# calculate FROH per individual
# FROH = the fraction of an individual's genome that is identical
# by descent (IBD)
roh_summary <- roh_summary %>%
  mutate(FROH = total_bp / genome_size)
head(roh_summary$FROH)

#get metadata for individual marmots
marm_metadata <- read.csv ("radseq_pedigree_metadata_full.csv")


#We need to combine the info we now have about our Marmots' FROH with the other data (like sex) to run our analyses
#We somehow need to combine their data, using the UID? 
#Let's clean up the extra characters and repeats and see if we can then auto merge them
#Change roh_summary to clean up unnecessary formatting and to combine it later with marm_metadata

roh_summary$sample_clean <- sub(".*?(\\d+_\\d+).*", "\\1", roh_summary$sample)


#Merge the two datasets so that (most) of the ROH segments now have the metadata for their marmot
merged_roh_marm_data <- merge(roh_summary, marm_metadata,
                              by.x = "sample_clean",
                              by.y = "uid",
                              all.x = TRUE)
#HALLELUJAH

#Write csv files for easy access later
write.csv(merged_roh_marm_data, "merged_roh_marm_data.csv", row.names = FALSE)
write.csv(roh_segments, "roh_segments.csv", row.names = FALSE)
write.csv(roh_summary, "roh_summary.csv", row.names = FALSE)


#NOW we can do our analyses
