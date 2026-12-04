# LC_SymptomClusters
[![DOI](https://zenodo.org/badge/1354579884.svg)](https://doi.org/10.5281/zenodo.22251744)

## Overview
Data that received SRS output clearance and custom code written to support the paper "Symptom clusters in Long COVID in the UK: prospective community-based cohort study using unsupervised machine learning" by Aherne et al. The paper examines symptom 
co-occurence in long COVID using the Office for National Statistics UK COVID-19 Infection survey. It first examines all responses indicating a long COVID experience and then looks at responses stratified by time-since-onset of long COVID.

## Project layout
LC_symptomclustering.R contains the code for the analysis. sensitivity_analyses.R contains the code for the sensitivity analyses.

LC_dists.csv and LC_dists_mth.csv contains the Jaccard distance matrices for the analysis looking at all responses and then the analysis looking at the stratified responses respectively. LC_dists_mth.csv also contains the counts of responses in the first 
analysis and at each time point, it also contains the symptom counts underlying each distance matrix. first_sensitivity.csv contains the Jaccard distance matrix for the first response sensitivity analyses. pairwise_counts.csv contains the symptom pairwise counts from responses in the analysis looking at all responses and is used in the observed vs expected symptom co-occurrence sensitivity analysis.

The file Images contains all of the resulting plots.

## Requirements
sessionInfo.txt contains the sessionInfo() output in R and contains the package requirements and R version used.
