#!/usr/bin/env Rscript
library(tidyverse)
library(gridExtra)
library(pracma)
source("../bin/gtn_sim_ploidy_baf_functions.r")
source("../bin/vcf_readr.R")
Sys.setenv("VROOM_CONNECTION_SIZE" = 231072)

args <- commandArgs(trailingOnly = TRUE)

# Load input data
sampleid <- args[1]
vcf_file <- args[2]
output_dir <- args[3]
vcf_data <- vcf_makeVafInput(vcf_file)

# Function to run ABC
run_abc <- function(vcf_df,
                    nsim = 10000,
                    loci = nrow(vcf_df),
                    threshold = 0.1,
                    sd = 0.02) {
    # Create empty data frame to load results into (accepted parameter sets)
    accepted_params <- data.frame(
        ploidy = numeric(0),
        purity = numeric(0),
        peaks = character(0),
        dist_sum = numeric(0)
    )

    #########################
    ######## Run ABC ########
    #########################
    # Define priors
    purities <- seq(0.1, 0.95, 0.01)
    ploidies <- seq(from = 2,
                  to = 6,
                  by = 1)
    # Loop through simulations
    for (i in 1:nsim) {
        # Sample parameters from the prior distributions
        ploidy <- sample(ploidies, 1)
        purity <- sample(purities, 1) 
        # Simulate germline allele frequencies with sampled parameters
        sim <- simulate_polyploid_BAF_normdip(
            ploidy = ploidy,
            purity = purity,
            loci = loci,
            sd = sd
        )
        ########################
        #### Rejection Step ####
        ########################
        # Decide if simulation should be accepted or rejected (two-step process of rejection)
        #### peak detection ####
        # Use findpeaks to identify peaks in the density of the observed BAF and simulated BAF
        real_density <- density(vcf_df$alt_af, bw = "SJ")
        real_peaks <- findpeaks(real_density$y, threshold = 0.05)
        real_peaks_x <- sort(real_density$x[real_peaks[,2]])
        sim_density <- density(sim$observed_BAF, bw = "SJ")
        sim_peaks <- findpeaks(sim_density$y, threshold = 0.05)
        sim_peaks_x <- sort(sim_density$x[sim_peaks[,2]])
        #### 1st rejection step: n_peaks equal? ####
        # Reject if Number of peaks between simulated data and real data is not equal
        if (length(real_peaks_x) != length(sim_peaks_x)) {
            next  # Skip to the next iteration if the number of peaks does not match
        } else {
        #### 2nd rejection step: distance between peaks less than threshold? ####
        # Calculate euclidean distance between the simulated and observed BAF peaks (euclidean distance)
            dist_mat <- tibble(
                        peak_n = seq_len(length(real_peaks_x)),
                        real_peak_x = real_peaks_x, 
                        sim_peak_x = sim_peaks_x
                        ) |> 
                        rowwise() |> 
                        mutate(dist = sqrt(sum((real_peak_x - sim_peak_x) ^ 2)))
            dist <- dist_mat |>
                        pull(dist)
            accept <- TRUE
            for (distance in dist) {
                if (distance > threshold) {
                    accept <- FALSE
                    break  # Exit the loop if any distance exceeds the threshold
                } else {
                    next  # Continue checking the next distance
                }
            }
            # If accepted, add parameters to the accepted_params data frame
            if (accept) {
                accepted_params <- rbind(accepted_params, data.frame(
                    ploidy = ploidy,
                    purity = purity,
                    peaks = str_c(sim_peaks_x, collapse = ":"),
                    dist_sum = sum(dist)
                ))
            }
        }
    }
    return(accepted_params)
}

# Run ABC rejection on sample
abc_results <- run_abc(vcf_df = vcf_data, 
                       nsim = 10000, 
                       loci = nrow(vcf_data), 
                       threshold = 0.1, 
                       sd = 0.02)

# Write all accepted parameters to file
dirname <- paste0(output_dir, "/", sampleid, "/")
if (!dir.exists(dirname)) {
    dir.create(dirname, recursive = TRUE)
}
write_csv(abc_results, 
          file = paste0(dirname, sampleid, "_gtn_abc_results.csv"))

# Identify most likely parameter set (lowest distance) and write to file
best_ploidy = names(sort(table(abc_results$ploidy), decreasing = TRUE))[1]
best_fit = abc_results |>
                filter(ploidy == best_ploidy) |>
                arrange(dist_sum) |>
                slice(1)
best_purity = best_fit$purity
best_fit <- best_fit |>
            mutate(sampleid = sampleid)

write_csv(best_fit, file = paste0(dirname, sampleid, "_gtn_best_parameters.csv"))

# Plot the Best fit next to the real data to compare
best_sim <- simulate_polyploid_BAF_normdip(ploidy = best_fit$ploidy, 
                                           purity = best_fit$purity, 
                                           loci = nrow(vcf_data), 
                                           sd = 0.02)
best_sim_plot <- plot_polyploid_BAF_title_fp_th(best_sim, peaks = as.numeric(unlist(str_split(best_fit$peaks, ":")))) + 
                 ggtitle(paste0(sampleid, " - Simulated BAF with best fit parameters"), 
                         subtitle = paste0("Ploidy: ", best_fit$ploidy, " Purity: ", round(best_fit$purity, 2)))
real_plot <- plot_vaf(vcf_data, plot_peaks = TRUE) + 
             ggtitle(paste0(sampleid, " - Real BAF"), 
             subtitle = paste0("Ploidy: Unknown", " Purity: Unknown"))
combined_plot <- grid.arrange(real_plot, best_sim_plot, nrow = 1)
ggsave(paste0(dirname, 
              sampleid, 
              "_gtn_abc_best_fit_comparison.png"), 
       combined_plot, 
       width = 12, 
       height = 6)