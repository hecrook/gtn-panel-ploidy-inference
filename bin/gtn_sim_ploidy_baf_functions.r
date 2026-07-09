# Functions for Simulating the allele frequency of germline variants in gestational tumours.

simulate_polyploid_BAF_normdip <- function(ploidy = 2, purity = 0.5, loci = 1000, sd = 0.01) {
  purity <- as.numeric(purity)
  ploidy <- as.numeric(ploidy)
  if (length(purity) != 1 || is.na(purity)) {
    stop("purity must be a single numeric value")
  }
  if (length(ploidy) != 1 || is.na(ploidy)) {
    stop("ploidy must be a single numeric value")
  }
  # Create populations table
  populations <- list(
    list(N = ploidy, X = purity), # tumour pop
    list(N = 2, X = 1 - purity) # normal pop
  )
  # Validate population proportions sum to 1
  proportions <- vapply(populations, function(p) {
    x <- p$X
    if (!is.numeric(x) || length(x) != 1 || is.na(x)) {
      stop("Population proportion X must be a single numeric value")
    }
    x
  }, numeric(1))
  if (abs(sum(proportions) - 1) > 1e-6) {
    stop("Population proportions must sum to 1")
  }

  results <- data.frame(
    true_BAF = numeric(loci), 
    observed_BAF = numeric(loci),
    ploidy = ploidy,
    purity = purity
  )
  
  for (i in 1:loci) {
    repeat {
      # Calculate true BAF considering random allele distribution in each population
      total_n <- 0
      total_N <- 0

      # Calculate the VAF of variants both shared and not shared in child
      for (pop in populations) {
        possible_n <- 0:pop$N
        # Calculating the probability of getting each CN at each locus given the ploidy choices. 
        weights <- dbinom(possible_n, pop$N, 0.5) # Assuming equal probability
        # Now sample a CN for this locus given the probabilities 
        n <- sample(possible_n, 1, prob = weights)

        # multiply the copy number by the population proportion (for each subpopulation) and add together
        total_n <- total_n + n * pop$X
        total_N <- total_N + pop$N * pop$X
      }
      
      true_baf <- total_n / total_N
      
      # Only proceed if true_baf is non-zero
      if (true_baf != 0) {
        observed_baf <- rnorm(1, mean = true_baf, sd = sd)
        observed_baf <- pmax(0, pmin(1, observed_baf))
        results[i,] <- c(true_baf, observed_baf, ploidy, purity)
        break  # Exit the repeat loop and move to next i
      }
      # If true_baf == 0, the repeat loop continues and resamples
    }
  }
  
  return(results)
}

plot_polyploid_BAF_title_fp_th <- function(results, peaks = NULL) {
  ## Calculate expected peaks using density plot
  # Get them density values and whack em in a tibble for plotting purposes
#   obs_baf_den <- density(results$observed_BAF, bw = "SJ")
#   obs_baf_den_tbl <- tibble(x = obs_baf_den$x,
#                             y = obs_baf_den$y)
  # Find dem peaks (w min distance and height - no overiftting here, no sir)
  # peaks_dens <- findpeaks(obs_baf_den$y, minpeakheight = 0.05, minpeakdistance = 1)
#   peaks_dens <- findpeaks(obs_baf_den$y, threshold = 0.05)
#   peaks_dens_x <- obs_baf_den$x[peaks_dens[,2]]
  
  plot <- ggplot() +
    geom_histogram(data = results, 
                   aes(x = observed_BAF),
                   binwidth = 0.02, 
                   fill = "#851F4F",
                   alpha = 0.7) +
    # geom_vline(xintercept = peaks_dens_x, color = "#383838", linetype = "dashed") +
    labs(
      title = paste0("Allele frequency of germline mutations"),
      subtitle = paste0("Tumour ploidy = ", 
                        results$ploidy[1], 
                        "\n", 
                        "Tumour purity = ",
                        results$purity[1]),
      x = "B Allele Frequency (BAF)",
      y = "Count") +
    coord_cartesian(xlim = c(0, 1)) +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5))
  
  ################# LABEL PEAKS #######################
  if (is.null(peaks)) {
    obs_baf_den <- density(results$observed_BAF, bw = "SJ")
    obs_baf_den_tbl <- tibble(x = obs_baf_den$x,
                             y = obs_baf_den$y)
    peaks_dens <- findpeaks(obs_baf_den$y, threshold = 0.05)
    peaks_dens_x <- obs_baf_den$x[peaks_dens[,2]]
  } else {
    peaks_dens_x <- peaks
  }
    # Create a data frame for labeling
  peak_labels <- data.frame(
    peak_n = 1:length(peaks_dens_x),
    label = as.character(round(peaks_dens_x, 3)),
    y = ggplot_build(plot)$data[[1]]$y |> max()
  )
  
  plot +
        geom_vline(xintercept = peaks_dens_x, color = "#383838", linetype = "dashed") +
        geom_text(data = peak_labels, aes(x = as.numeric(label), 
                                          y = y, 
                                          label = round(as.numeric(label), 3)), 
              inherit.aes = FALSE, color = "#383838", size = 3, vjust = -0.8, hjust = 1.2)
}