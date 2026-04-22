library(tidyverse)
library(ggplot2)

# ## Helper functions
# These are two functions to help you load the data into the right format and then plot the VAF of all of them. 

# Need chrom, ref, alt, AD
vcf_makeVafInput <- function(files){
  df <- read_delim(files, 
                   delim = "\t", 
                   comment = "##", 
                   col_names = TRUE,
                   show_col_types = FALSE, 
                   )
  colnames(df) <- gsub("#", "", colnames(df))
  tumourID <- gsub("##tumor_sample=", "",grep("##tumor_sample=", read_lines(files), value = TRUE))
  # df <- df |> 
  #   dplyr::select(CHROM, POS, REF, ALT, !!sym(tumourID))
  df <- df |> 
    mutate(sampleid = tumourID) |> 
    rename(tumour_sample = !!sym(tumourID)) |> 
    mutate(allele_depths = str_split_i(tumour_sample, ":", 2)) |> 
    separate(allele_depths, into = c("ref_ad", "alt_ad"), sep = ",") |> 
    mutate(depth = as.double(ref_ad) + as.double(alt_ad)) |> 
    mutate(alt_af = as.double(alt_ad) / as.double(depth))
}

plot_vaf <- function(input, plot_peaks = FALSE){
  ######################
  ### Main histogram ###
  ######################
  plot <- ggplot(input,
                 aes(x = alt_af)) +
    geom_histogram(binwidth = 0.02, fill = "#49759C", alpha = 0.7) +
    xlab("Germline Variant AF") +
    ylab("Count") +
    # theme(axis.title.x = element_text(size = 15), axis.title.y = element_text(size = 15)) +
    # theme(axis.text.x = element_text(size = 14), axis.text.y = element_text(size = 14)) +
    theme_minimal() +
    ggtitle(paste0(input$sampleid)) +
    coord_cartesian(xlim = c(0.0, 1.0))
  
  ##################
  ### plot peaks ###
  ##################
  if (plot_peaks) {
    # find peaks first
    real_density <- density(input$alt_af, bw = "SJ")
    real_peaks <- findpeaks(real_density$y, threshold = 0.05)
    real_peaks_x <- sort(real_density$x[real_peaks[,2]])
    
    # create data frame for peak labels
    peak_labels <- data.frame(
      peak_n = 1:length(real_peaks_x),
      label = as.character(round(real_peaks_x, 3)),
      y = ggplot_build(plot)$data[[1]]$y |> max()
    )
    
    # add peaks to plot
    plot <-  plot + 
      geom_vline(xintercept = real_peaks_x, color = "#383838", linetype = "dashed") +
      geom_text(data = peak_labels, aes(x = as.numeric(label), 
                                        y = y, 
                                        label = round(as.numeric(label), 3)), 
                inherit.aes = FALSE, color = "#383838", size = 3, vjust = -0.8, hjust = 1.2)
    
  }
  return(plot)
}

# # Load the data
# # Load all the file paths into a single list
# vaf_input_files <- Sys.glob("/pathn/to/vcf/files/with/glob/to/pull/all")
# # Load in the data frames form the file paths. lapply is a function that allows you to apply a function (here vcf_makeVafInput) over a list (here vaf_input_files - your list of file paths to your VCFs)
# vaf_input <- lapply(vaf_input_files, vcf_makeVafInput)
# # Plot VAFs from the loaded data frames. Again here using the plot_vaf helper function from above and applying this over my list of dataframes I made from the loaded VCF file.
# lapply(vaf_input, plot_vaf)

