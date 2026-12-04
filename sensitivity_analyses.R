####
# This script looks at symptom co-occurrence in long COVID.
# Here we perform the sensitivity analyses.
# First the common symptom set sensitivity analysis.
# Then the observed vs expected responses sensitivity analysis.
# Finally, the first response sensitivity analysis.
####

# ---- Setting up ----

## Set seed
set.seed(123)

## Check files.
list.files(path = getwd())

## Load packages.
library(readr) # Read CSV files
library(purrr) # Data manipulation
library(dplyr) # Data manipulation
library(tidyr) # Data manipulation
library(reshape2) # melt()
library(stringr) # String manipulation
library(ggplot2) # Plotting
library(ggrepel) # Plotting
library(ggpubr) # Publication plot helper
library(ggdendro) # Dendrogram plotting
library(patchwork) # Combining plots
library(vegan) # Non-metric MDS via metaMDS

# ---- Set plotting themes for each plot type ----

font_base = 8 # Axis text, legend text, symptom labels
font_title = 9 # Legend titles and subtitles
font_tag = 10  # Panel labels 
font_repel = 2.8 # geom_text_repel()
font_dend  = 2.8 # geom_text()

## Heatmap theme.
heatmap_theme = theme_minimal(base_size = font_base) +
  theme(
    plot.subtitle = element_text(size = font_title),
    axis.text.y = element_blank(),
    axis.title.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.title.x = element_text(size = font_base),
    axis.text.x = element_text(
      angle = 90,
      hjust = 1,
      vjust = 0.5,
      size = font_base
    ),
    legend.title = element_text(size = font_title),
    legend.text = element_text(size = font_base)
  )

## NMDS plot theme.
nmds_theme = theme_bw(base_size = font_base) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.subtitle = element_text(size = font_title),
    axis.title = element_text(size = font_base),
    axis.text = element_text(size = font_base),
    legend.title = element_text(size = font_title),
    legend.text = element_text(size = font_base),
    legend.position = "right"
  )

## Dendrogram theme.
dend_theme = theme(
  text = element_text(size = font_base),
  plot.subtitle = element_text(
    size = font_title,
    margin = margin(b = 2)
  ),
  legend.title = element_text(size = font_title),
  legend.text = element_text(size = font_base)
)

# ---- Load the distance matricies and individual symptom counts data ----
## Load the long COVID data files and write the different data pieces to objects.

## Load the all responses data file.
data = read_csv("LC_dists.csv")

## Write the included survey symptoms to an object.
symptoms = data[1:23, 1] %>%
  rename(symptom = ...1) %>% 
  mutate(symptom = sub("^[^_]+_[^_]+_", "", symptom))

## Write the jaccard distance matrix of all responses to an object.
dists_all = data[1:23, 2:24]

## Load the stratified responses data file.
data = read_csv("LC_dists_mth.csv")

## Write the jaccard distance matrix of each stratified set of responses to
## objects.
dists_mth0 = data[1:23, 2:24]
dists_mth3 = data[1:23, 25:47]
dists_mth6 = data[1:23, 48:70]
dists_mth12 = data[1:23, 71:93]
dists_mth18 = data[1:23, 94:116]
dists_mth24 = data[1:23, 117:139]

## Write the symptom counts at each time to objects.
counts_all = data[1:23, 140]
counts_mth0 = data[1:23, 141]
counts_mth3 = data[1:23, 142]
counts_mth6 = data[1:23, 143]
counts_mth12 = data[1:23, 144]
counts_mth18 = data[1:23, 145]
counts_mth24 = data[1:23, 146]

## Write the number of responses at each time to objects.
n_all = data[[4]][28]
n0 = data[[4]][29]
n3 = data[[4]][30]
n6 = data[[4]][31]
n12 = data[[4]][32]
n18 = data[[4]][33]
n24 = data[[4]][34]

## Convert each distance matrix from a list to a numeric dataframe and rename
## the columns using the symptom names.
## Also write them to the global environment to be able to be used.
list2env(mget(ls(pattern = "^dists", envir = .GlobalEnv), envir = .GlobalEnv) %>%
           map(~ .x %>%
                 rename_with(~ symptoms[[1]]) %>%
                 mutate(across(everything(), as.numeric))
           ), 
         envir = .GlobalEnv
)

## Write categories and labels for the raw symptoms.
symptoms = symptoms %>% 
  mutate(Category = case_when(
    symptom %in% c("cough", "shortness_of_breath", "noisy_breathing", "sore_throat", "runny_nose_sneezing") ~ "Respiratory",
    symptom %in% c("fever", "weakness_tiredness", "muscle_ache", "palpitations", "chest_pain") ~ "Systemic",
    symptom %in% c("diarrhoea", "nausea_vomiting", "loss_of_appetite", "abdominal_pain") ~ "Gastrointestinal",
    symptom %in% c("worry_anxiety", "memory_loss_confusion", "low_mood_not_enjoying", "difficult_concentrate", "loss_of_smell", "loss_of_taste", "vertigo_dizziness", "trouble_sleeping", "headache") ~ "Neurological"
  )) %>% 
  mutate(label = c("Fever", 
                   "Weakness/tiredness", 
                   "Diarrhoea", 
                   "Loss of smell",
                   "Shortness of breath",
                   "Vertigo/dizziness",
                   "Trouble sleeping",
                   "Headache",                  
                   "Nausea/vomiting",
                   "Loss of appetite",
                   "Sore throat",
                   "Chest pain",
                   "Worry/anxiety",
                   "Memory loss/confusion",
                   "Muscle ache",
                   "Abdominal pain",
                   "Loss of taste",
                   "Cough",
                   "Palpitations",
                   "Low mood/loss of interest",
                   "Difficulty concentrating",
                   "Runny nose/sneezing",
                   "Noisy breathing"
                   )
         )

# ---- Common symptom set sensitivity analysis ----

## Identify common symptom set from 24 mths
comm_symp = !is.na(counts_mth24[[1]])
symptoms15 = symptoms[comm_symp, ]

## Write functions

## Function to plot month-specific heatmaps.
make_heatmap_comm = function(month) {
  
  ## Load relevant distance matrix.
  df = get(paste0("dists_mth", month, "_15"))
  
  ## Melt data and sort labels.
  df$X = symptoms15[[1]]
  df_long = melt(df)
  
  df_long$X = factor(
    df_long$X,
    levels = symptoms15[[1]]
  )
  
  df_long$variable = factor(
    df_long$variable,
    levels = rev(symptoms15[[1]])
  )
  
  ## Plot.
  ggplot(data = df_long, aes(x = variable, y = X)) +
    geom_tile(aes(fill = value)) +
    heatmap_theme +
    scale_fill_viridis_c(
      option = "magma",
      limits = c(0, 1),
      na.value = "grey"
    ) +
    scale_x_discrete(labels = rev(symptoms15[[3]])) +
    labs(
      fill = "Jaccard distance",
      x = "Symptom",
      subtitle = paste("Month", month)
    )
}

## Function to plot month-specific NMDS plot.
make_nmds_comm = function(month) {
  
  ## Load relevant objects.
  df = get(paste0("dists_mth", month, "_15"))
  counts = get(paste0("counts_mth", month, "_15"))
  n = get(paste0("n", month))
  
  ## Calculate symptom proportions, retaining symptom names.
  proportions = symptoms15 %>%
    mutate(
      proportion = round(counts[[1]] * 100 / n, 0)
    ) %>%
    select(symptom, proportion)
  
  ## Convert to distance object.
  df = as.dist(df)
  
  ## Run NMDS.
  nmds = metaMDS(
    comm = df,
    k = 2,                 ## reduces to 2-dimensions
    trymax = 100,          ## tries maximum 100 random starts
    autotransform = FALSE, ## turns off data transformations
    wascores = FALSE,      ## turns off species scores calculation for ecological data
    trace = TRUE           ## will print the start number as it runs
  )
  
  ## Put the resulting NMDS co-ordinates into the correct format and sort labels.
  nmds_coords = as.data.frame(scores(nmds, display = "sites"))
  nmds_coords$symptom = rownames(nmds_coords)
  nmds_coords = nmds_coords %>%
    left_join(symptoms15, by = "symptom") %>%
    left_join(proportions, by = "symptom") %>% 
    mutate(
      label = case_when(
        label == "Weakness/tiredness" ~ "Weakness/\ntiredness",
        label == "Vertigo/dizziness" ~ "Vertigo/\ndizziness",
        label == "Memory loss/confusion" ~ "Memory loss/\nconfusion",
        label == "Low mood/loss of interest" ~ "Low mood/\nloss of interest",
        label == "Difficulty concentrating" ~ "Difficulty\n concentrating",
        TRUE ~ label
      )
    )
  
  # Plot
  ggplot(nmds_coords, aes(x = NMDS1, y = NMDS2)) +
    #Reference lines
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey80") +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey80") +
    # Points
    geom_point(aes(colour = Category, size = proportion), alpha = 1) +
    scale_color_viridis_d(end = 0.85) +
    # Expand axes slightly to create more space for labels
    scale_y_continuous(
      expand = expansion(mult = c(0.15, 0.20))
    ) +
    # Add theme
    nmds_theme +
    # Sort out label placement, size, etc
    geom_text_repel(
      aes(label = label),
      colour = "black",
      size = font_repel,
      segment.color = "red",       
      segment.size = 0.4,
      min.segment.length = 0, 
      max.overlaps = Inf,
      box.padding = 0.5,
      point.padding = 0.3,
      force = 4,
      force_pull = 0.2,
      max.time = 10
    ) +
    # Specify point sizes
    scale_size_continuous(
      name = "Proportion %",
      limits = c(0, 80),
      breaks = c(20, 40, 60, 80),
      range = c(2, 4)
    ) +
    # Sort legend
    guides(
      colour = guide_legend(order = 1, override.aes = list(size = 2.5, alpha = 1)),
      size = guide_legend(order = 2)
    ) +
    # Sort title
    labs(
      subtitle = paste("Month", month,"      /     Stress:", round(nmds$stress, 3)),
      colour = "Symptom category",
      size = "Proportion %",
      x = "MDS 1",
      y = "MDS 2"
    )
}

## Function to plot month-specific dendrograms.
make_dendrogram_comm = function(month) {
  
  ## Load relevant objects.
  df = get(paste0("dists_mth", month, "_15"))
  counts = get(paste0("counts_mth", month, "_15"))
  n = get(paste0("n", month))
  
  ## Load the symptom counts and calculate proportions.
  proportions = symptoms15 %>%
    mutate(
      proportion = round(counts[[1]] * 100 / n, 0)
    ) %>%
    select(symptom, proportion)
  
  ## Run the hierarchical clustering algorithm
  hc = dendro_data(hclust(as.dist(df), method = "complete"))
  
  ## Sort labels
  labels = label(hc) %>% 
    rename(symptom = label) %>% 
    left_join(symptoms15, by = "symptom") %>% 
    left_join(proportions, by = "symptom")
  
  ## Plot
  ggplot() +
    # Dendrogram
    geom_segment(data = segment(hc), 
                 aes(x = x, y = y, xend = xend, yend = yend)) +
    # Points
    geom_point(data = labels, 
               aes(x = x, y = -0.03, colour = Category, size = proportion)) +
    # Colour theme
    scale_color_viridis_d(
      end = 0.85,
      name = "Symptom category"
    ) +
    # Point sizes based on symptom proportion
    scale_size_continuous(
      name = "Proportion %",
      limits = c(0, 80),
      breaks = c(20, 40, 60, 80),
      range = c(2, 4)
    ) +
    # Sort out the labels
    geom_text(
      data = labels, 
      aes(x = x, y = -0.06, label = label), 
      hjust = 1,
      size = font_dend
    ) +
    scale_y_continuous(
      limits = c(-0.4, NA)
    ) +
    # Legend
    guides(
      colour = guide_legend(
        order = 1,
        override.aes = list(size = 2.5, alpha = 1)
      ),
      size = guide_legend(
        order = 2
      )
    ) +
    # Title
    labs(
      subtitle = paste("Month", month)
    ) +
    # Turn dendrogram on its side
    coord_flip() +
    # Theme from the ggdendro package
    theme_dendro() +
    # Plot theme
    dend_theme
}

## Filter Jaccard matrices
dists_mth0_15 = dists_mth0[comm_symp, comm_symp]
dists_mth3_15 = dists_mth3[comm_symp, comm_symp]
dists_mth6_15 = dists_mth6[comm_symp, comm_symp]
dists_mth12_15 = dists_mth12[comm_symp, comm_symp]
dists_mth18_15 = dists_mth18[comm_symp, comm_symp]
dists_mth24_15 = dists_mth24[comm_symp, comm_symp]

## Filter counts
counts_mth0_15 = counts_mth0[comm_symp, , drop = FALSE]
counts_mth3_15 = counts_mth3[comm_symp, , drop = FALSE]
counts_mth6_15 = counts_mth6[comm_symp, , drop = FALSE]
counts_mth12_15 = counts_mth12[comm_symp, , drop = FALSE]
counts_mth18_15 = counts_mth18[comm_symp, , drop = FALSE]
counts_mth24_15 = counts_mth24[comm_symp, , drop = FALSE]

## Use respective function to create heatmaps for each month.
hm0_15 = make_heatmap_comm(0)
hm3_15 = make_heatmap_comm(3)
hm6_15 = make_heatmap_comm(6)
hm12_15 = make_heatmap_comm(12)
hm18_15 = make_heatmap_comm(18)
hm24_15 = make_heatmap_comm(24)

## Combine plots in order of month-since-onset
hm_mth_15 = (hm0_15 + hm3_15) / (hm6_15 + hm12_15) / (hm18_15 + hm24_15) +
  plot_layout(guides = "collect") &
  theme(
    legend.direction = "vertical"
  ) &
  ## from ggpubr to merge labels so they do not appear on every plot.
  clean_theme()

## Clean up the combined plots so that labels only show on the bottom plots.
hm_mth_15[[3]][[1]] = hm_mth_15[[3]][[1]] + 
  theme(
    axis.text.x = element_text(
      size = font_base,
      angle = 90,
      vjust = 0.5,
      hjust = 1
    )
  )

hm_mth_15[[3]][[2]] = hm_mth_15[[3]][[2]] + 
  theme(
    axis.text.x = element_text(
      size = font_base,
      angle = 90,
      vjust = 0.5,
      hjust = 1
    )
  )

## Use respective function to create NMDS plots for each month.
m0_15 = make_nmds_comm(0)
m3_15 = make_nmds_comm(3)
m6_15 = make_nmds_comm(6)
m12_15 = make_nmds_comm(12)
m18_15 = make_nmds_comm(18)
m24_15 = make_nmds_comm(24)

## Create function for combining NMDS plots.
nmds_combine = function(p1, p2) {
  (p1 + p2) +
    plot_layout(
      ncol = 1,
      guides = "collect"
    )
}

## Create combined plots.
m_mth0_3_15 = nmds_combine(m0_15, m3_15)
m_mth6_12_15 = nmds_combine(m6_15, m12_15)
m_mth18_24_15 = nmds_combine(m18_15, m24_15)

## Use function to create plots for each month.
d0_15 = make_dendrogram_comm(0)
d3_15 = make_dendrogram_comm(3)
d6_15 = make_dendrogram_comm(6)
d12_15 = make_dendrogram_comm(12)
d18_15 = make_dendrogram_comm(18)
d24_15 = make_dendrogram_comm(24)

## Create function to combine dendrograms.
dend_combine = function(p1, p2) {
  (p1 + p2) +
    plot_layout(
      ncol = 1,
      guides = "collect"
    ) &
    theme(
      legend.position = "right"
    )
}

## Create combined plots.
d_mth0_3_15 = dend_combine(d0_15, d3_15)
d_mth6_12_15 = dend_combine(d6_15, d12_15)
d_mth18_24_15 = dend_combine(d18_15, d24_15)

###### Save the plots ######

## Function to save plots.
save_plot = function(filename, plot, width = 170, height = 225){
  ggsave(
    filename = filename,
    plot = plot,
    width = width,
    height = height,
    units = "mm",
    dpi = 300,
    device = cairo_pdf
  )
}

## Save
save_plot("Images/hm_mth_15.pdf", hm_mth_15)
save_plot("Images/mds_mth0_3_15.pdf", m_mth0_3_15)
save_plot("Images/mds_mth6_12_15.pdf", m_mth6_12_15)
save_plot("Images/mds_mth18_24_15.pdf", m_mth18_24_15)
save_plot("Images/dend_mth0_3_15.pdf", d_mth0_3_15)
save_plot("Images/dend_mth6_12_15.pdf", d_mth6_12_15)
save_plot("Images/dend_mth18_24_15.pdf", d_mth18_24_15)

# ---- Observed/expected sensitivity analysis ----

## Load the pairwise symptom counts data
pairwise_counts = read_csv("pairwise_counts.csv") %>% 
  select(!...1) %>% 
  mutate(
    symp1 = sub("^long_covid_", "", symp1),
    symp2 = sub("^long_covid_", "", symp2)
    )

## Attach symptom label to individual symptom counts
counts_all = counts_all %>% 
  mutate(symptom = symptoms$symptom)

## Set symptom labels for the later plot
symptom_labels = setNames(symptoms[[3]], symptoms[[1]])

## Do OE analysis
OE = pairwise_counts %>% 
  # Join counts for the first symptom 
  left_join(
    counts_all %>% rename(counts1 = count_all),
    by = c("symp1" = "symptom")
  ) %>% 
  # Join counts for the second symptom 
  left_join(
    counts_all %>% rename(counts2 = count_all),
    by = c("symp2" = "symptom")
  ) %>% 
  # Calculate the expected frequencies and the O/E ratio
  mutate(
    E = (counts1*counts2)/n_all,
    OE_ratio = nij/E
  ) %>%
  # Make cases where symp1 == symp2 NA
  mutate(
    OE_ratio = ifelse(symp1 == symp2, NA, OE_ratio)
  ) %>% 
  # Turn labels into factors for plotting
  mutate(
    symp1 = factor(symp1, levels = rev(symptoms[[1]])),
    symp2 = factor(symp2, levels = symptoms[[1]])
  )

## Plot O/E ratios as a heatmap
OE_plot = ggplot(data = OE, aes(x = symp1, y = symp2)) +
  geom_tile(aes(fill = OE_ratio)) +
  heatmap_theme +
  scale_fill_gradient2(
    low = "#0072B2",
    mid = "#F2F2F2",
    high = "#D55E00",
    midpoint = 1,
    limits = c(0.7, 5.2),
    breaks = c(1,2,3,4,5),
    na.value = "grey"
  ) +
  scale_x_discrete(labels = symptom_labels) +
  labs(
    fill = "Observed/\nexpected",
    x = "Symptom"
  )

## Find the number of O/E ratios >1, ==1, and <1
OE %>%
  summarise(
    below_1 = sum(OE_ratio < 1, na.rm = TRUE),
    equal_1 = sum(OE_ratio == 1, na.rm = TRUE),
    above_1 = sum(OE_ratio > 1, na.rm = TRUE),
    percent_above_1 = mean(OE_ratio > 1, na.rm = TRUE) * 100
    )
summary(OE$OE_ratio, na.rm = TRUE)

## Save plot
save_plot("Images/OE_plot.pdf", OE_plot, 120, 105)

# ---- First response sensitivity analysis ----

## Load the Jaccard distance matrix of first responses
first_resp = read_csv("first_sensitivity.csv")

## Save the data into dataframes and vectors
dists_first = first_resp[1:23,1:24] %>% 
  rename(X = ...1) %>% 
  rename_with(~sub("^long_covid_", "", .x), starts_with("long_covid")) %>% 
  mutate(X = sub("^long_covid_", "", X))
counts_first = first_resp[1:23,25]
n_first = first_resp[[26,3]]

## Create heatmap

# Melt the data into the correct format and sort out the labels.
dists_first_long = melt(dists_first, id.vars = "X")
dists_first_long$value = as.numeric(dists_first_long$value)
dists_first_long$X = factor(dists_first_long$X, levels = symptoms[[1]])
dists_first_long$variable = factor(dists_first_long$variable, levels = rev(symptoms[[1]]))

# Plot
hm_first = ggplot(data = dists_first_long, (aes(x = variable, y = X))) +
  # Heatmap cells
  geom_tile(aes(fill = value)) +
  # Add theme
  heatmap_theme +
  # Sort out the labels
  scale_x_discrete(labels = rev(symptoms[[3]])) +
  xlab("Symptom") +
  labs(fill = "Jaccard distance") + 
  # Colour scale
  scale_fill_viridis_c(option = "magma", limits = c(0, 1)) +
  # Sort legend
  theme(
    legend.direction = "vertical", 
    legend.position = "right"
  )

## Create NMDS plot

# Calculate symptom proportions, retaining symptom names.
proportions = symptoms %>%
  mutate(
    proportion = round(counts_first[[1]]*100/n_first, 0)
    ) %>%
  select(symptom, proportion)

# Run NMDS
nmds = metaMDS(
  comm = as.dist(dists_first[,2:24]),
  k = 2,                 ## reduces to 2-dimensions
  trymax = 100,          ## tries maximum 100 random starts
  autotransform = FALSE, ## turns off data transformations
  wascores = FALSE,      ## turns off species scores calculation for ecological data
  trace = TRUE           ## will print the start number as it runs
)

## Put the resulting NMDS co-ordinates into the correct format and sort out the labels.
nmds_coords = as.data.frame(scores(nmds, display = "sites"))
nmds_coords$symptom = rownames(nmds_coords)
nmds_coords = nmds_coords %>%
  left_join(symptoms, by = "symptom") %>%
  left_join(proportions, by = "symptom")

# Plot
m_first = ggplot(nmds_coords, aes(x = NMDS1, y = NMDS2)) +
  #Reference lines
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey80") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey80") +
  # Points
  geom_point(aes(colour = Category, size = proportion), alpha = 1) +
  scale_color_viridis_d(end = 0.85) +
  # Add theme
  nmds_theme +
  # Sort out label placement, size, etc
  geom_text_repel(
    aes(label = label),
    colour = "black",
    size = font_repel,
    segment.color = "red",       
    segment.size = 0.4,
    min.segment.length = 0, 
    max.overlaps = Inf,
    box.padding = 0.5,
    point.padding = 0.3,
    force = 4,
    force_pull = 0.2,
    max.time = 10
  ) +
  # Specify point sizes
  scale_size_continuous(
    name = "Proportion %",
    limits = c(0, 80),                
    breaks = c(20, 40, 60, 80),   
    range = c(2, 4)
  ) +
  # Sort legend
  guides(
    colour = guide_legend(order = 1, override.aes = list(size = 2.5, alpha = 1)),
    size = guide_legend(order = 2)
  ) +
  # Sort title
  labs(
    subtitle = paste("Stress:", round(nmds$stress, 3)),
    colour = "Symptom category",
    size = "Proportion %",
    x = "MDS 1",
    y = "MDS 2"
  )

## Hierarchical clustering dendrogram

# Run the hierarchical clustering algorithm.
hc = dendro_data(hclust(as.dist(dists_first[,2:24]), method = "complete"))

## Sort labels
labels = label(hc) %>% 
  rename(symptom = label) %>% 
  left_join(symptoms, by = "symptom") %>% 
  # Proportions as above
  left_join(proportions, by = "symptom")

## Plot
d_first = ggplot() +
  # Dendrogram
  geom_segment(data = segment(hc), 
               aes(x = x, y = y, xend = xend, yend = yend)) +
  # Points
  geom_point(data = labels, 
             aes(x = x, y = -0.03, colour = Category, size = proportion)) +
  # Colour scheme
  scale_color_viridis_d(end = 0.85) +
  # Sort out the labels
  geom_text(
    data = labels, 
    aes(x = x, y = -0.06, label = label), 
    hjust = 1, 
    size = font_dend
  ) +
  scale_y_continuous(
    limits = c(-0.4, NA)
  ) +
  # Legend
  scale_size_continuous(
    name = "Proportion %",
    limits = c(0, 80),                
    breaks = c(20, 40, 60, 80),   
    range = c(2, 4)
  ) +
  # Sort legend
  guides(
    colour = guide_legend(order = 1, override.aes = list(size = 2.5, alpha = 1)),
    size = guide_legend(order = 2)
  ) +
  theme(
    legend.position = "none" ## Turn off legend for combining plots later
  ) +
  # Turn dendrogram on its side
  coord_flip() +
  # Theme from the ggdendro package
  theme_dendro() +
  # Plot theme
  dend_theme

## Combine the NMDS plot and dendrogram
plots_first = m_first / d_first +
  plot_layout(
    heights = c(1, 1.2)
  ) +
  plot_annotation(tag_levels = 'a') & 
  theme(
    plot.tag = element_text(
      size = font_tag, 
      face = "bold"))

## Save plots
save_plot("Images/hm_first.pdf", hm_first, 120, 105)
save_plot("Images/plots_first.pdf", plots_first)

