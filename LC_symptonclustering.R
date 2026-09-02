####
# This script looks at symptom clustering in long COVID.
# First the Jaccard distance matrices are loaded.
# Then we plot heatmaps to visualise these matrices.
# Then NMDS and hierarchical clustering using complete linkage are respectively
# performed and plotted.
####

# ---- Setting up ----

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

## Heatmap theme.
heatmap_theme =   theme_minimal() +
  theme(
    plot.subtitle = element_text(size = 10),
    axis.text.y = element_blank(),
    axis.title.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.x = element_text(
      angle = 90,
      hjust = 1,
      vjust = 0.5,
      size = 8)
    )

## NMDS plot theme.
nmds_theme = theme_bw() +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 10),
    legend.position = "right"
    )

## Dendrogram theme.
dend_theme = theme(
  plot.subtitle = element_text(size = 10, margin = margin(b = 2)),
  legend.title = element_text(size = 10),
  legend.text = element_text(size = 10)
  )
  
# ---- Write functions ----

## Function to save plots.
save_plot = function(filename, plot){
  ggsave(
    filename = filename,
    plot = plot,
    width = 170,
    height = 225,
    units = "mm",
    dpi = 300,
    device = cairo_pdf
  )
}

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
    legend.position = "right",
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 10),
    axis.text.x = element_text(size = 8)
    )

###### By month ######

## Code does not change for each stratified month so we can reuse the code block
## and just change the month-since-onset number in the relevant places.
## Label them m0, m3, m6, m12, m18, m24 for each respective month-since-onset.

## Load the relevant month-since-onset distance matrix.
df = dists_mth0

## Melt the data into the correct format and sort out the labels.
df$X = symptoms[[1]]
df_long = melt(df)
df_long$X = factor(df_long$X, levels = symptoms[[1]])
df_long$variable = factor(df_long$variable, levels = rev(symptoms[[1]]))

## Plot
d0 = ggplot(data = df_long, (aes(x = variable, y = X))) +
  # Heatmap cells
  geom_tile(aes(fill = value)) +
  # Add theme
  heatmap_theme +
  # Colour scheme
  scale_fill_viridis_c(option = "magma", limits = c(0, 1), na.value = "grey") +
  # Sort out the labels
  scale_x_discrete(labels = rev(symptoms[[3]])) +
  labs(
    fill = "Jaccard distance",
    x = "Symptom",
    subtitle = "Month 0"
  )

## Combine plots in order of month-since-onset
hm_mth = (d0 + d3) / (d6 + d12) / (d18 + d24) +
  plot_layout(guides = "collect") &
  theme(
    legend.direction = "vertical",
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 10)
    ) &
  ## from ggpubr to merge labels so they do not appear on every plot.
  clean_theme()

## Clean up the combined plots so that labels only show on the bottom plots.
hm_mth[[3]][[1]] = hm_mths[[3]][[1]] + 
  theme(axis.text.x = element_text(size = 8, angle = 90, vjust = 0.5, hjust = 1))
hm_mth[[3]][[2]] = hm_mths[[3]][[2]] + 
  theme(axis.text.x = element_text(size = 8, angle = 90, vjust = 0.5, hjust = 1))

# ---- NMDS ----

## NMDS is used to represent the pairwise Jaccard distances in two dimensions, 
## allowing symptoms with similar response patterns to appear closer together.

###### All ######

## Load the all responses jaccard distance matrix.
df = dists_all

## Load the symptom counts and calculate proportions.
proportions = round(counts_all[[1]]*100/n_all, 0)

## Change the data into distance object as required by the function we will use.
df = as.dist(df)

## Run NMDS
nmds = metaMDS(
  comm = df,
  k = 2,                 ## reduces to 2-dimensions
  trymax = 100,          ## tries maximum 100 iterations
  autotransform = FALSE, ## turns off data transformations
  wascores = FALSE,      ## turns off species scores calculation for ecological data
  trace = TRUE           ## will print the iteration number as it runs
  )

## Put the resulting NMDS co-ordinates into the correct format and sort out the labels.
nmds_coords = as.data.frame(scores(nmds, display = "sites"))
nmds_coords$symptom = rownames(nmds_coords)
nmds_coords$proportion = proportions
nmds_coords = nmds_coords %>% 
  left_join(symptoms, by = "symptom")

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
    size = 2,
    segment.color = "red",       
    segment.size = 0.5,
    min.segment.length = 0, 
    max.overlaps = Inf,
    box.padding = 0.5,           
    point.padding = 0.3          
  ) +
  # Specify point sizes
  scale_size_continuous(
    name = "Proportion %",
    limits = c(0, 80),                
    breaks = c(20, 40, 60, 80),   
    range = c(1, 2.5)
  ) +
  # Sort legend
  guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
  labs(
    subtitle = paste("Stress:", round(nmds$stress, 3)),
    colour = "Symptom type",
    size = "Proportion %",
    x = "MDS 1",
    y = "MDS 2"
  )

###### By month ######

## Code does not change for each stratified month so we can reuse the code block
## and just change the month-since-onset number in the relevant places.
## Label them m0, m3, m6, m12, m18, m24 for each respective month-since-onset.

## Load the relevant month-since-onset distance matrix. 
## Filter for missing data as 24 months matrix does not include all of the symptoms.
df = dists_mth0 %>% 
  filter(if_any(everything(),~ !is.na(.))) %>% 
  select(where(~ !all(is.na(.))))

## Load the symptom counts and calculate proportions.
proportions = round(counts_mth0[[1]][!is.na(counts_mth0[[1]])]*100/n0, 0)

## Change data into distance object as required by the function we will use.
df = as.dist(df)

## Run NMDS.
nmds = metaMDS(
  comm = df,
  k = 2,                 ## reduces to 2-dimensions
  trymax = 100,          ## tries maximum 100 iterations
  autotransform = FALSE, ## turns off data transformations
  wascores = FALSE,      ## turns off species scores calculation for ecological data
  trace = TRUE           ## will print the iteration number as it runs
  )

## Put the resulting NMDS co-ordinates into the correct format and sort labels.
nmds_coords = as.data.frame(scores(nmds, display = "sites"))
nmds_coords$symptom = rownames(nmds_coords)
nmds_coords$proportion = proportions
nmds_coords = nmds_coords %>% 
  left_join(symptoms, by = "symptom")

# Plot
m0 = ggplot(nmds_coords, aes(x = NMDS1, y = NMDS2)) +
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
    size = 2,
    segment.color = "red",       
    segment.size = 0.5,
    min.segment.length = 0, 
    max.overlaps = Inf,
    box.padding = 0.5,           
    point.padding = 0.3          
    ) +
  # Sort legend
  guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
  labs(
    subtitle = paste("Month 0      /     Stress:", round(nmds$stress, 3)),
    colour = "Symptom type",
    size = "Proportion %",
    x = "MDS 1",
    y = "MDS 2"
    )

## Specify layout of combined plot.
design = "
AB
CL
"

## Combine plots for mths 0 to 6 in order of month-since-onset.
m_mth0_6 = (m0 +  m3 + m6 + guide_area()) +
  plot_layout(
    design = design,
    guides = "collect"
    ) &
  theme(
    axis.text.x = element_text(size = 8),
    axis.text.y = element_text(size = 8, margin = margin(r = 4)),
  ) &
  scale_size_continuous(
    name = "Proportion %",
    limits = c(0, 80),                
    breaks = c(20, 40, 60, 80),   
    range = c(1, 2.5)
    )

## Combine plots for mths 12 to 24 in order of month-since-onset.
m_mth12_24 = (m12 +  m18 + m24 + guide_area()) +
  plot_layout(
    design = design,
    guides = "collect"
  ) &
  theme(
    axis.text.x = element_text(size = 8),
    axis.text.y = element_text(size = 8, margin = margin(r = 4)),
  ) &
  scale_size_continuous(
    name = "Proportion %",
    limits = c(0, 80),                
    breaks = c(20, 40, 60, 80),   
    range = c(1, 2.5)
  )

# ---- Hierarchical clustering ----

## Complete-linkage hierarchical clustering is used to group symptoms based on 
## their Jaccard distances.

###### All ######

## Load the all responses jaccard distance matrix.
df = dists_all

## Load the symptom counts and calculate proportions.
proportions = as.numeric(unlist(round(counts_all[[1]]*100/n_all, 0)))

## Run the hierarchical clustering algorithm and sort out the labels.
## Add the proportions to this dataframe too.
hc = dendro_data(hclust(as.dist(df)), method = "complete")
labels = label(hc) %>% 
  rename(symptom = label) %>% 
  left_join(mutate(symptoms, proportion = proportions), by = "symptom")

## Plot
d_all = ggplot() +
  # Dendrogram
  geom_segment(data = segment(hc), 
               aes(x = x, y = y, xend = xend, yend = yend)) +
  # Points
  geom_point(data = labels, 
             aes(x = x, y = -0.5, colour = Category, size = proportions)) +
  # Plot theme
  dend_theme +
  # Colour scheme
  scale_color_viridis_d(end = 0.85) +
  # Sort out the labels
  geom_text(data = labels, 
            aes(x = x, y = -0.045, label = label), 
            hjust = 1, size = 2.5) +
  # Legend
  scale_size_continuous(
    name = "Proportion %",
    limits = c(0, 80),                
    breaks = c(20, 40, 60, 80),   
    range = c(1, 2.5)
  ) +
  guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
  theme(
    legend.position = "none" ## Turn off legend for combining plots later
  ) +
  # Turn dendrogram on its side
  coord_flip() +
  # Theme from the ggdendro package
  theme_dendro()

###### By month ######

## Code does not change for each stratified month so we can reuse the code block
## and just change the month-since-onset number in the relevant places.
## Label them m0, m3, m6, m12, m18, m24 for each respective month-since-onset.

## Load the relevant month-since-onset distance matrix. 
## Filter for missing data as 24 months matrix does not include all of the symptoms.
df = dists_mth0 %>% 
  filter(if_any(everything(),~ !is.na(.))) %>% 
  select(where(~ !all(is.na(.))))

## Load the symptom counts and calculate proportions.
proportions = as.numeric(unlist(round(counts_mth0[[1]][!is.na(counts_mth0[[1]])]*100/n0, 0)))

## Run the hierarchical clustering algorithm and sort labels
hc = dendro_data(hclust(as.dist(df)), method = "complete")
labels = label(hc) %>% 
  rename(symptom = label) %>% 
  left_join(symptoms, by = "symptom") %>% 
  arrange(factor(symptom, levels = unique(symptoms$symptom)))

## Add the proportions to this dataframe.
labels$proportion = proportions

## Plot
d0 = ggplot() +
  # Dendrogram
  geom_segment(data = segment(hc), 
               aes(x = x, y = y, xend = xend, yend = yend)) +
  # Points
  geom_point(data = labels, 
             aes(x = x, y = -0.5, colour = Category, size = proportion)) +
  # Plot theme
  dend_theme +
  # Colour theme
  scale_color_viridis_d(end = 0.85) +
  # Sort out the labels
  geom_text(data = labels, 
            aes(x = x, y = -0.04, label = label), 
            hjust = 1, size = 2.6) +
  # Legend
  guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
  labs(
    subtitle = paste("Month 0")
  ) +
  # Turn dendrogram on its side
  coord_flip() +
  # Theme from the ggdendro package
  theme_dendro()

## Combine plots for mths 0 to 6 in order of month-since-onset.
d_mth0_6 = d0 / d3 / d6 +
  plot_layout(guides = "collect") &
  scale_size_continuous(
    name = "Proportion %",
    limits = c(0, 80),                
    breaks = c(20, 40, 60, 80),   
    range = c(1, 2.5)
  )

## Combine plots for mths 12 to 24 in order of month-since-onset.
d_mth12_24 = d12 / d18 / d24 +
  plot_layout(guides = "collect") &
  scale_size_continuous(
    name = "Proportion %",
    limits = c(0, 80),                
    breaks = c(20, 40, 60, 80),   
    range = c(1, 2.5)
  )

#---- Sort and save the plots ----

###### Combine the all responses plots #######
plots_all = hm_all / m_all / d_all +
  plot_layout(
    heights = c(1, 1, 1.2)
    ) +
  plot_annotation(tag_levels = 'a') & 
  theme(plot.tag = element_text(size = 10, face = "bold"))

###### Save the plots ######
save_plot("Images/plots_all.pdf", plots_all)
save_plot("Images/hm_mth.pdf", hm_mth)
save_plot("Images/mds_mth0_6.pdf", m_mth0_6)
save_plot("Images/mds_mth12_24.pdf", m_mth12_24)
save_plot("Images/dend_mth0_6.pdf", d_mth0_6)
save_plot("Images/dend_mth12_24.pdf", d_mth12_24)