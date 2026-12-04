#
Post-release movement patterns in translocated Griffon Vultures
- 
Reproducible code for the study "Development of Post-Release Movement Patterns Varies in Translocated Griffon Vultures (Gyps fulvus) Under Different Social Conditions".

Author: Camilla Brunet
#
Overview
- 
The code tests whether the development of movement and feeding behaviour after release differs among translocated vultures released under different social conditions, and whether weather affects it. For each individual and day, four behavioural metrics are derived from 10-minute GPS data and analysed with Bayesian mixed-effects models.

Metric	Variable	Description
Directionality index	dir_index	Daily mean of the straightness (straight-line distance / path length) of flight bouts, between 0 and 1
Sum of daily distances	sumdist	Total distance travelled in a day
Maximum daily distance	max_distance	Maximum distance between any two fixes of the day
Feeding activity	feeding	Whether at least one feeding event occurred in the day (yes/no)

Each metric is modelled as a function of group × days since release, plus daily weather covariates (wind speed, precipitation, temperature, boundary layer height), with a random intercept for individual. Groups are compared with estimated marginal means and slope comparisons (emmeans, emtrends).
#
Code
-
Run the scripts in the following order.

1. data_preparation_movement_indices_feeding.R: from the annotated GPS data and the feeding events, calculates the four metrics per individual and day, the daily environmental means, and the days since release. It writes the dataset used by the models.
2. Script_Models_GVulture_BehavioralMetrics.R: fits one model per behavioural metric, checks the models (posterior predictive checks, LOO), produces the figures, and compares the groups.


[![DOI](https://zenodo.org/badge/github/1462722209.svg)](https://doi.org/10.5281/zenodo.24746516)
