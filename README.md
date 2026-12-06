This repository contains the data and scripts necessary to reproduce all analyses and figures for:

Schakowski, A., Deffner, D., Kortet, R., Niemelä, P.T., Kavelaars, M.M., Pykälä, M., & Kurvers, R.H.J.M (preprint) Social foragers rely more on dynamic cues than prior beliefs in unpredictable natural environments.

Paper here: https://doi.org/10.64898/2026.10.30.763071

To reproduce analyses, an additional folder "data" has to be downloaded from ZENODO (DOI: 10.5281/zenodo.24898810), and it has to be placed into the same working directory as the remaining folders.

"wrapper_script_ecological_knowledge.r" sources all helper scripts and runs analyses. 

# Codebook

The folder "data" contains the primary data necessary to reproduce all results and analyses reported in the manuscript. In particular, the folder contains the files "spot_selection_data.csv" and "patch_leaving_data.csv" which contain the data used to fit the spot-selection and spot-leaving models, "catch_data.csv" containin general trip-level information, and "ecological_knowledge_polygons.rds" containing the digitized spatial beliefs.

## catch_data.csv contains general trip information for each foraging trip.

camera_id: id of the camera assigned to person on this foraging trip

sex: self-disclosed sex (either male "m" or female "f")

catch: overall catch result in g

year_of_birth: birthyear of this particular person

day: day of the competition (1-5)

year: year of the competition (always 2023)

participant_id: ID of unique participant


## spot_selection_data.csv contains data on the foraging locations used to fit the spot selection model.

step: distance walked after leaving the current spot

angle: turning angle between current and next foraging spot

total_catch: number of fish caught at current spot

x/y: x and y coordinates of this spot

time_start: time when individual starts angling at this location (in seconds since competition start + 15 minutes transition time in the beginning)

time_end: time when individual stops angling at current spot

Return: either 0/1 depending on whether person did not or did catch at least 1 fish at current location.

camera_id, year, day correspond to unique foraging trip identifiers in the catch_data.csv


## patch_leaving_data.csv contains time-series data for each angling spot used to fit the spot-leaving model.

camera_id, day, year, participant_id correspond to the unique trip identifiers in catch_data.csv

sequence: angling sequence of this particular individual for this particular foraging trip (note, sequence does not always start at 1 and might have gaps, this is due to the way the sequence id was computed but does not mean that angling sequences are missing in between.)

bin: time bin of this particular angling event. Bins were computed by aggregating events in 10s time bins. bin = x therefore corresponds to the time interval (x-1)10 seconds to x10 seconds since starting at this spot.

state: either 0 (not leave), or 1 (individual leaves spot)

reward: either 0 (no fish caught in time bin), or 1 (fish caught in time bin)

## ecological_knowledge_polygons.rds is an R object containing data on prior beliefs marked
by each individual prior to their foraging trips.

camera_id, day correspond to the unique trip identifiers in catch_data.csv

nomination_id: number of areas marked by this individual on this particular foraging trip

color: color of the marked area (either green, red, or yellow)

confidence: associated confidence level (1-3)

x: spatial polygon object representing the marked area.

# Software requirements

The analysis code was written in R (v4.0.3.) Statistical models are fit using the Stan MCMC engine (v2.32.6) and cmdstanr (v0.8.1) packages, which require a C++ compiler. Installation instructions are available at https://github.com/stan-dev/rstan/wiki/RStan-Getting-Started and https://mc-stan.org/cmdstanr/articles/cmdstanr.html. See also the Stan user guide at https://mc-stan.org/users/documentation. All other required R packages can be found in "functions/library.R"

Detailed session information can be found in "session_info.rds"
