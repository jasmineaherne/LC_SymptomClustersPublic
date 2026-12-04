####
# This script looks at symptom co-occurrence in long COVID.
# First the Jaccard distance matrices are loaded.
# Then we plot heatmaps to visualise these matrices.
# Then NMDS and hierarchical clustering using complete linkage are respectively
# performed and plotted.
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

# ---- Load data ----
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

# ---- Plot heatmaps ----

###### All ######

## Load the all responses jaccard distance matrix.
df = dists_all

## Melt the data into the correct format and sort out the labels.
df$X = symptoms[[1]]
df_long = melt(df)
df_long$X = factor(df_long$X, levels = symptoms[[1]])
df_long$variable = factor(df_long$variable, levels = rev(symptoms[[1]]))

## Plot
hm_all = ggplot(data = df_long, (aes(x = variable, y = X))) +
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

###### By month ######

## Function to plot month-specific heatmaps.
make_heatmap = function(month) {
  
  ## Load relevant distance matrix.
  df = get(paste0("dists_mth", month))
  
  ## Melt data and sort labels.
  df$X = symptoms[[1]]
  df_long = melt(df)
  
  df_long$X = factor(
    df_long$X,
    levels = symptoms[[1]]
  )
  
  df_long$variable = factor(
    df_long$variable,
    levels = rev(symptoms[[1]])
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
    scale_x_discrete(labels = rev(symptoms[[3]])) +
    labs(
      fill = "Jaccard distance",
      x = "Symptom",
      subtitle = paste("Month", month)
    )
}

## Use function to create plots for each month.
hm0 = make_heatmap(0)
hm3 = make_heatmap(3)
hm6 = make_heatmap(6)
hm12 = make_heatmap(12)
hm18 = make_heatmap(18)
hm24 = make_heatmap(24)

## Combine plots in order of month-since-onset
hm_mth = (hm0 + hm3) / (hm6 + hm12) / (hm18 + hm24) +
  plot_layout(guides = "collect") &
  theme(
    legend.direction = "vertical"
    ) &
  ## from ggpubr to merge labels so they do not appear on every plot.
  clean_theme()

## Clean up the combined plots so that labels only show on the bottom plots.
hm_mth[[3]][[1]] = hm_mth[[3]][[1]] + 
  theme(
    axis.text.x = element_text(
      size = font_base,
      angle = 90,
      vjust = 0.5,
      hjust = 1
    )
  )

hm_mth[[3]][[2]] = hm_mth[[3]][[2]] + 
  theme(
    axis.text.x = element_text(
      size = font_base,
      angle = 90,
      vjust = 0.5,
      hjust = 1
    )
  )

# ---- NMDS ----

## NMDS is used to represent the pairwise Jaccard distances in two dimensions, 
## allowing symptoms with similar response patterns to appear closer together.

###### All ######

## Load the all responses jaccard distance matrix.
df = dists_all

## Calculate symptom proportions, retaining symptom names.
proportions = symptoms %>%
  mutate(
    proportion = round(counts_all[[1]]*100/n_all, 0)
  ) %>%
  select(symptom, proportion)

## Change the data into distance object as required by the function we will use.
df = as.dist(df)

## Run NMDS
nmds = metaMDS(
  comm = df,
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
m_all = ggplot(nmds_coords, aes(x = NMDS1, y = NMDS2)) +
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
    segment.size = 0.5,
    min.segment.length = 0, 
    max.overlaps = Inf,
    box.padding = 0.5,
    point.padding = 0.3,
    force = 4,
    force_pull = 0.2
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

###### By month ######

## Function to plot month-specific NMDS plot.
make_nmds = function(month) {
  
  ## Load relevant objects.
  df = get(paste0("dists_mth", month))
  counts = get(paste0("counts_mth", month))
  n = get(paste0("n", month))
  
  ## Identify symptoms available at this month.
  keep = !is.na(counts[[1]])
  
  ## Keep the same symptoms in rows and columns of distance matrix.
  df = df[keep, keep]
  
  ## Calculate symptom proportions, retaining symptom names.
  proportions = symptoms[keep,] %>%
    mutate(
      proportion = round(counts[[1]][keep] * 100 / n, 0)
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
    left_join(symptoms, by = "symptom") %>%
    left_join(proportions, by = "symptom")

  # Plot
  ggplot(nmds_coords, aes(x = NMDS1, y = NMDS2)) +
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
      subtitle = paste("Month", month,"      /     Stress:", round(nmds$stress, 3)),
      colour = "Symptom category",
      size = "Proportion %",
      x = "MDS 1",
      y = "MDS 2"
      )
}

## Use function to create plots for each month.
m0 = make_nmds(0)
m3 = make_nmds(3)
m6 = make_nmds(6)
m12 = make_nmds(12)
m18 = make_nmds(18)
m24 = make_nmds(24)

## Create function for combining NMDS plots.
nmds_combine = function(p1, p2) {
  (p1 + p2) +
    plot_layout(
      ncol = 1,
      guides = "collect"
    )
}

## Create combined plots.
m_mth0_3 = nmds_combine(m0, m3)
m_mth6_12 = nmds_combine(m6, m12)
m_mth18_24 = nmds_combine(m18, m24)

# ---- Hierarchical clustering ----

## Complete-linkage hierarchical clustering is used to group symptoms based on 
## their Jaccard distances.

###### All ######

## Load the all responses Jaccard distance matrix.
df = dists_all

## Run the hierarchical clustering algorithm.
hc = dendro_data(hclust(as.dist(df), method = "complete"))

## Load the symptom counts and calculate proportions.
proportions = symptoms %>%
  mutate(
    proportion = round(counts_all[[1]]*100/n_all, 0)
  ) %>%
  select(symptom, proportion)

## Sort labels
labels = label(hc) %>% 
  rename(symptom = label) %>% 
  left_join(symptoms, by = "symptom") %>% 
  left_join(proportions, by = "symptom")

## Plot
d_all = ggplot() +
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
  guides(
    colour = guide_legend(
      override.aes = list(size = 2.5, alpha = 1))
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

###### By month ######

## Function to plot month-specific dendrograms.
make_dendrogram = function(month) {
  
  ## Load relevant objects.
  df = get(paste0("dists_mth", month))
  counts = get(paste0("counts_mth", month))
  n = get(paste0("n", month))

  ## Identify symptoms available at this month.
  keep = !is.na(counts[[1]])
  
  ## Keep the same symptoms in rows and columns of distance matrix.
  df = df[keep, keep]
  
  ## Load the symptom counts and calculate proportions.
  proportions = symptoms[keep,] %>%
    mutate(
      proportion = round(counts[[1]][keep] * 100 / n, 0)
    ) %>%
    select(symptom, proportion)

  ## Run the hierarchical clustering algorithm
  hc = dendro_data(hclust(as.dist(df), method = "complete"))
  
  ## Sort labels
  labels = label(hc) %>% 
    rename(symptom = label) %>% 
    left_join(symptoms, by = "symptom") %>% 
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

## Use function to create plots for each month.
d0 = make_dendrogram(0)
d3 = make_dendrogram(3)
d6 = make_dendrogram(6)
d12 = make_dendrogram(12)
d18 = make_dendrogram(18)
d24 = make_dendrogram(24)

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
d_mth0_3 = dend_combine(d0, d3)
d_mth6_12 = dend_combine(d6, d12)
d_mth18_24 = dend_combine(d18, d24)

#---- Sort and save the plots ----

###### Combine the all responses plots #######
plots_all = m_all / d_all +
  plot_layout(
    heights = c(1, 1.2)
    ) +
  plot_annotation(tag_levels = 'a') & 
  theme(
    plot.tag = element_text(
      size = font_tag, 
      face = "bold"))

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
save_plot("Images/hm_all.pdf", hm_all, 120, 105)
save_plot("Images/plots_all.pdf", plots_all)
save_plot("Images/hm_mth.pdf", hm_mth)
save_plot("Images/mds_mth0_3.pdf", m_mth0_3)
save_plot("Images/mds_mth6_12.pdf", m_mth6_12)
save_plot("Images/mds_mth18_24.pdf", m_mth18_24)
save_plot("Images/dend_mth0_3.pdf", d_mth0_3)
save_plot("Images/dend_mth6_12.pdf", d_mth6_12)
save_plot("Images/dend_mth18_24.pdf", d_mth18_24)