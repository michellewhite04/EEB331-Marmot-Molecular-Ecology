# Hannah Floyd
# Code Description: Fst permutation test for breeders vs. nonbreeders 

# Note that this script was run on Adroit because it requires VCFtools.

# Files needed
vcf_file <- "Marmots_maf3_geno90_mind20_neutral_unlinked.vcf"
breeder_file <- "breeders_vcf.txt"
nonbreeder_file <- "nonbreeders_vcf.txt"
observed_fst_file <- "breeder_vs_nonbreeder_fst.weir.fst"

# Personal path used on vcf tools
vcftools_path <- "/home/hf4454/.conda/envs/eeb331_bioinformatics/bin/vcftools"

set.seed(123)
n_perm <- 200

# Read in breeder vs non-breeder IDs 
breeders <- read.table(breeder_file, stringsAsFactors = FALSE)[, 1]
nonbreeders <- read.table(nonbreeder_file, stringsAsFactors = FALSE)[, 1]

all_ids <- c(breeders, nonbreeders)
n_breeders <- length(breeders)
n_nonbreeders <- length(nonbreeders)

cat("Number of breeders:", n_breeders, "\n")
cat("Number of nonbreeders:", n_nonbreeders, "\n")
cat("Total individuals:", length(all_ids), "\n")

# Run permutation test 
perm_mean_fst <- rep(NA_real_, n_perm)

for (i in 1:n_perm) {
  cat("Running permutation", i, "of", n_perm, "\n")

  shuffled_ids <- sample(all_ids)

  perm_breeders <- shuffled_ids[1:n_breeders]
  perm_nonbreeders <- shuffled_ids[(n_breeders + 1):(n_breeders + n_nonbreeders)]

  write.table(
    perm_breeders,
    file = "perm_breeders.txt",
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )

  write.table(
    perm_nonbreeders,
    file = "perm_nonbreeders.txt",
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )

  out_prefix <- paste0("perm_", i)

  args <- c(
    "--vcf", vcf_file,
    "--weir-fst-pop", "perm_breeders.txt",
    "--weir-fst-pop", "perm_nonbreeders.txt",
    "--out", out_prefix
  )

  status <- system2(vcftools_path, args = args)

  fst_file <- paste0(out_prefix, ".weir.fst")

  if (file.exists(fst_file)) {
    fst_data <- try(read.table(fst_file, header = TRUE), silent = TRUE)

    if (!inherits(fst_data, "try-error") && nrow(fst_data) > 0) {
      colnames(fst_data)[3] <- "FST"
      fst_data <- fst_data[!is.na(fst_data$FST), ]
      fst_data$FST[fst_data$FST < 0] <- 0

      if (nrow(fst_data) > 0) {
        perm_mean_fst[i] <- mean(fst_data$FST)
      }
    }
  } else {
    cat("No .weir.fst file created for permutation", i, "\n")
  }
}

perm_mean_fst <- perm_mean_fst[!is.na(perm_mean_fst)]

cat("Successful permutations:", length(perm_mean_fst), "\n")

if (length(perm_mean_fst) > 0) {
  observed_data <- read.table("breeder_vs_nonbreeder_fst.weir.fst", header = TRUE)
  colnames(observed_data)[3] <- "FST"
  observed_data <- observed_data[!is.na(observed_data$FST), ]
  observed_data$FST[observed_data$FST < 0] <- 0
  observed_mean_fst <- mean(observed_data$FST)

  p_value <- mean(perm_mean_fst >= observed_mean_fst)

  cat("Observed mean FST:", observed_mean_fst, "\n")
  cat("Permutation p-value:", p_value, "\n")

  write.csv(
    data.frame(perm_mean_fst = perm_mean_fst),
    "fst_permutation_values.csv",
    row.names = FALSE
  )
} else {
  cat("No valid permutation FST values were recovered.\n")

}