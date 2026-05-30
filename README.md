# Spatial Point Process Analysis of Supernova Remnant Candidates
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.20457936.svg)](https://doi.org/10.5281/zenodo.20457936)

This repository contains R code for analysing supernova remnant (SNR) candidates using spatial point process methods in `spatstat`.

The current implementation fits an inhomogeneous Geyer saturation point process model to confirmed SNR locations and evaluates the fitted conditional intensity at unconfirmed candidate locations.

## Overview

The workflow includes:

1. Loading SNR candidate data from `SNRs_data.xlsx`.
2. Creating diagnostic labels based on `[S II]/Hα`, `[O I]`, and velocity information.
3. Transforming sky coordinates into projected spatial coordinates.
4. Constructing spatial point pattern objects using `spatstat`.
5. Separating confirmed and unconfirmed SNR candidates.
6. Fitting an inhomogeneous Geyer saturation point process model to the confirmed SNRs.
7. Predicting the conditional intensity at unconfirmed candidate locations.

## Model

The fitted model is an inhomogeneous Geyer saturation Gibbs point process model of the form

```r
ppm(data_confirm ~ 1 + dist_field_im, interaction = Geyer(r = 0.2, sat = 5))
