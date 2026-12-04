# LC_SymptomClusters
[![DOI](https://zenodo.org/badge/1354579884.svg)](https://doi.org/10.5281/zenodo.22251745)
## Overview
Data that received SRS output clearance and custom code written to support the paper "Symptom clusters in Long COVID in the UK:
prospective community-based cohort study using unsupervised machine learning" by Aherne et al. The paper examines symptom 
co-occurence in long COVID using the Office for National Statistics UK COVID-19 Infection survey. It first examines all responses
indicating a long COVID experience and then looks at responses stratified by time-since-onset of long COVID.

## Project layout
LC_symptomclustering.R contains the code for the analysis.

LC_dists.csv and LC_dists_mth.csv contains the Jaccard distance matrices for the analysis looking at all responses and then the 
analysis looking at the stratified responses respectively. LC_dists_mth.csv also contains the counts of responses in the first 
analysis and at each time point, it also contains the symptom counts underlying each distance matrix.

The file Images contains all of the resulting plots.

## Requirements
The file LC_symptomclustering.R contains the custom code for this work. It is written using R. R version 4.3.0 or higher
is required for the function metaMDS in the package vegan.
