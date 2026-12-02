###############################################################################
#  Daily movement indices and feeding events: data preparation
#  Author: Camilla Brunet
#
#  This script builds the dataset used in the statistical models, which are
#  run in a separate script (analysis_movement_directionality_feeding.R); the
#  CSV written at the end of this script is the input of that script. Starting from
#  10-minute GPS fixes annotated with environmental variables, it computes, for
#  each individual and each day:
#    1. Directionality index (dir_index) - mean straightness (straight-line distance /
#                                path length) of the flight bouts
#    2. Sum of daily distances   (sumdist)
#    3. Maximum daily distance   (max_distance)
#    4. Number of feeding events (Nfeed) and its daily group mean (meanFeeding)
#  plus the daily mean of the environmental variables (temperature, wind speed,
#  boundary layer height, precipitation) and the days since release (day_count).
#  For dir_index, sumdist and max_distance a 5-day moving mean is also calculated.
#
#  Script structure:
#    0. Setup
#    1. Load GPS data and compute daily environmental means
#    2. Directionality index
#       2.1 Classify fixes as flying / not flying
#       2.2 Daily directionality index
#       2.3 Assign groups
#       2.4 Moving mean and plots
#    3. Sum of daily distances
#    4. Maximum daily distance
#    5. Feeding events
#    6. Merge all indices and save the dataset
###############################################################################


# ============================================================================
# 0. SETUP
# ============================================================================

library(geosphere)    # geodesic distances (distm)
library(tidyverse)    # dplyr, tidyr, ggplot2
library(data.table)   # fast run-length calculations
library(zoo)          # moving mean (rollapply)

# Print numbers in full instead of exponential notation
options(scipen = 999)

# Paths: edit these to match your folder structure
data_dir <- "data/"

gps_file     <- file.path(data_dir, "environmental_data",
                          "Annotated_GPS10min_100days_20250521.csv")   # annotated GPS data
feeding_file <- file.path(data_dir, "Nfeedings_20250514.csv")          # feeding events per day
output_file  <- file.path(data_dir, "GPS_indexEnvFeed_100days_10min_20250521.csv")


# ============================================================================
# 1. LOAD GPS DATA AND COMPUTE DAILY ENVIRONMENTAL MEANS
# ============================================================================

df.day <- read.csv(gps_file)

# Number of individuals in each group
df.day %>%
  distinct(group, individual) %>%
  count(group)

df.day$timestamp <- as.POSIXct(df.day$timestamp, format = "%Y-%m-%d %H:%M:%S", tz = "UTC")
df.day$date      <- as.Date(df.day$date)

# Remove duplicated fixes and replace the environmental variables with their
# daily mean for each individual (temperature is still in Kelvin here)
df.day <- df.day %>%
  rename(Lat = location_lat, Long = location_long) %>%
  distinct(individual, timestamp, .keep_all = TRUE) %>%
  group_by(individual, date) %>%
  mutate(temperature    = mean(temperatura,    na.rm = TRUE),
         wind_speed     = mean(wind_speed,     na.rm = TRUE),
         boundary_layer = mean(boundary_layer, na.rm = TRUE),
         precipitation  = mean(precipitation,  na.rm = TRUE)) %>%
  ungroup()

str(df.day)


# ============================================================================
# 2. DIRECTIONALITY INDEX (dir_index)
# ============================================================================

# ---- 2.1 Classify fixes as flying / not flying -------------------------------
# A fix is "flying" when the speed is above 2 m/s. The histogram shows a clear
# shift in behaviour around this value.

rowdat <- df.day
rowdat$speed_m_s <- rowdat$speed_km_h / 3.6

hist(rowdat$speed_m_s, 100)

rowdat <- rowdat %>%
  mutate(flying = ifelse(speed_m_s > 2, 1, 0),
         date   = as.Date(date))

rowdat <- rowdat %>% arrange(individual, timestamp)
rowdat$row_id <- 1:nrow(rowdat)

# Convert to data.table (faster)
dt <- as.data.table(rowdat)

# Identify runs of consecutive identical values of "flying" for each individual
dt[, flying_run := rleid(flying), by = individual]

# Start and end row of each run with flying == 1
runs_1 <- dt[flying == 1, .(
  start = min(row_id),
  end   = max(row_id)
), by = .(individual, flying_run)]

# Extend each flying run by one fix before and one fix after, so that the
# first and last fix of the movement are included in the bout
rows_to_include <- unique(c(runs_1$start - 1, runs_1$end + 1))
rows_to_include <- rows_to_include[rows_to_include >= 1 & rows_to_include <= nrow(dt)]

dt[row_id %in% rows_to_include, flying := 1]

# Back to a data.frame, dropping the temporary columns
rowdat_mod <- as.data.frame(dt[, !c("flying_run", "row_id")])

str(rowdat_mod)


# ---- 2.2 Daily directionality index -------------------------------------------
# For each flight bout (consecutive fixes with flying == 1, more than 3 fixes):
#   bout directionality = D / L
#   D = straight-line distance between the first and last fix of the bout
#   L = total length of the path (sum of the steps between consecutive fixes)
# The daily dir_index is the mean of the D / L values of all the bouts of that day.

daily_dir_list <- list()

# Split the dataset by individual
individuals_list <- split(rowdat_mod, rowdat_mod$individual)

for (ind_name in names(individuals_list)) {
  df_ind <- individuals_list[[ind_name]]
  
  # Split by day
  days_list <- split(df_ind, df_ind$date)
  
  for (day in names(days_list)) {
    df_day <- days_list[[day]]
    
    # Identify runs of consecutive identical values of "flying"
    df_day <- df_day %>%
      mutate(flying_run = with(rle(flying), rep(seq_along(lengths), lengths)))
    
    # Keep the flying runs, one data frame per bout
    flying_series <- df_day %>%
      filter(flying == 1) %>%
      group_by(flying_run) %>%
      group_split()
    
    # Directionality of each bout
    dir_vec <- c()
    for (serie in flying_series) {
      if (nrow(serie) > 3) {
        D <- sqrt((serie$Long[1] - serie$Long[nrow(serie)])^2 +
                    (serie$Lat[1] - serie$Lat[nrow(serie)])^2)
        L <- sum(sqrt(diff(serie$Long)^2 + diff(serie$Lat)^2))
        dir_bout <- D / L
        dir_vec <- c(dir_vec, dir_bout)
      }
    }
    
    # Daily mean of the bout values
    if (length(dir_vec) > 0) {
      daily_dir <- mean(dir_vec, na.rm = TRUE)
      daily_dir_list[[paste(ind_name, day, sep = "_")]] <- daily_dir
    }
  }
}

# Convert the list to a data frame (names are "individual_date")
dir_df <- data.frame(
  individual_day = names(daily_dir_list),
  dir_index = unlist(daily_dir_list),
  stringsAsFactors = FALSE
)

hist(dir_df$dir_index, 50)

dir_df <- dir_df %>%
  separate(individual_day, into = c("individual", "date"), sep = "_")

head(dir_df)

# Remove leading/trailing spaces (including non-breaking spaces) from individual names
dir_df$individual <- gsub("^[ \u00A0]+|[ \u00A0]+$", "", dir_df$individual)
unique(dir_df$individual)


# ---- 2.3 Assign groups -------------------------------------------------------
# Groups are assigned from the individual names (group 1, group 3, all the
# others in group 2). Group 1 individuals recorded after 2024-10-08 are
# assigned to group 4.
# Release dates: group 1 on 2024-04-09; groups 2, 3 and 4 on 2024-10-09.

dir_df <- dir_df %>%
  mutate(group = case_when(
    individual %in% c("Armungia", "Arriceli", "Ballao", "Burcei", "Cearomana", "Gerrei", "Muravera",
                      "Quirra", "Sanandrea", "Sannicolo", "Sarrabus", "Silius", "Sinnai",
                      "Villasalto", "Villasimius") ~ 1,
    individual %in% c("Brecca", "Castiadas", "Cordiolu", "Enzo", "Ghirrau", "Gregorio",
                      "Grupa", "Liuru", "Maracalagonis", "Marzana", "Meriagus",
                      "Pedrarba", "Perdas", "Senni", "Troccia") ~ 3,
    TRUE ~ 2
  )) %>%
  mutate(group = ifelse(group == "1" & date > "2024-10-08", "4", group))

table(dir_df$individual, dir_df$group)


# ---- 2.4 Moving mean and plots -----------------------------------------------
# 5-day moving mean of dir_index (right-aligned: current day and the previous four)

dir_df <- dir_df %>%
  arrange(individual, date) %>%
  group_by(individual) %>%
  mutate(m_meanDir = rollapply(dir_index, width = 5, FUN = mean, fill = NA, align = "right")) %>%
  ungroup()

head(dir_df$m_meanDir)

dir_df$date <- as.Date(dir_df$date)

# Daily dir_index by group
ggplot(dir_df, aes(x = date, y = dir_index, color = factor(group), fill = factor(group))) +
  geom_point() +
  geom_smooth() +
  facet_grid(group ~ .) +
  labs(x = "Date", y = "Directionality index", color = "Group", fill = "Group") +
  theme_bw()

# Moving mean of dir_index by group
ggplot(dir_df, aes(x = date, y = m_meanDir, color = factor(group), fill = factor(group))) +
  geom_smooth() +
  facet_grid(group ~ .) +
  labs(x = "Date", y = "Moving mean directionality index", color = "Group", fill = "Group") +
  theme_bw()


# ============================================================================
# 3. SUM OF DAILY DISTANCES
# ============================================================================

# Sum of the step lengths (dist) of each individual on each day. The daily
# values of the environmental variables are kept for the models.
sumDist <- df.day %>%
  group_by(individual, date) %>%
  summarize(
    sumdist        = sum(dist, na.rm = TRUE),
    group          = first(group),
    release        = first(release),
    precipitation  = first(precipitation),
    temperature    = first(temperature),
    wind_speed     = first(wind_speed),
    boundary_layer = first(boundary_layer)) %>%
  ungroup()

head(sumDist)
str(sumDist)

# 5-day moving mean
sumDist <- sumDist %>%
  arrange(individual, date) %>%
  group_by(individual) %>%
  mutate(m_meanSum = rollapply(sumdist, width = 5, FUN = mean, fill = NA, align = "right")) %>%
  ungroup()

sumDist$date <- as.Date(sumDist$date)

# Daily sum of distances by group
ggplot(sumDist, aes(x = date, y = sumdist, color = factor(group), fill = factor(group))) +
  geom_point() +
  geom_smooth() +
  facet_grid(group ~ .) +
  labs(x = "Date", y = "Sum of daily distances", color = "Group", fill = "Group") +
  theme_bw()

# Moving mean of the sum of distances by group
ggplot(sumDist, aes(x = date, y = m_meanSum, color = factor(group), fill = factor(group))) +
  geom_smooth() +
  facet_grid(group ~ .) +
  labs(x = "Date", y = "Moving mean sum of daily distances", color = "Group", fill = "Group") +
  theme_bw()


# ============================================================================
# 4. MAXIMUM DAILY DISTANCE
# ============================================================================

# For each individual and day: maximum geodesic distance (in metres) between
# any two fixes of that day (days with a single fix are skipped).

individuals_list <- split(df.day, df.day$individual)

results_list <- list()

for (ind_name in names(individuals_list)) {
  df_ind <- individuals_list[[ind_name]]
  
  daily_results <- list()
  
  for (day in unique(df_ind$date)) {
    df_day <- df_ind[df_ind$date == day, ]
    
    if (nrow(df_day) > 1) {
      coords <- cbind(df_day$Long, df_day$Lat)
      dist_matrix <- distm(coords)          # matrix of pairwise geodesic distances
      
      max_distance <- max(dist_matrix)
      
      daily_results[[as.character(day)]] <- data.frame(
        individual   = ind_name,
        date         = day,
        group        = unique(df_day$group),
        max_distance = max_distance
      )
    }
  }
  
  if (length(daily_results) > 0) {
    results_list[[ind_name]] <- bind_rows(daily_results)
  }
}

dist.day <- bind_rows(results_list)

head(dist.day)

# 5-day moving mean
dist.day <- dist.day %>%
  arrange(individual, date) %>%
  group_by(individual) %>%
  mutate(m_meanDist = rollapply(max_distance, width = 5, FUN = mean, fill = NA, align = "right")) %>%
  ungroup()

dist.day$date <- as.Date(dist.day$date)

# Daily maximum distance by group
ggplot(dist.day, aes(x = date, y = max_distance, color = factor(group), fill = factor(group))) +
  geom_point() +
  geom_smooth() +
  facet_grid(group ~ .) +
  labs(x = "Date", y = "Maximum daily distance", color = "Group", fill = "Group") +
  theme_bw()

# Moving mean of the maximum distance by group
ggplot(dist.day, aes(x = date, y = m_meanDist, color = factor(group), fill = factor(group))) +
  geom_smooth() +
  facet_grid(group ~ .) +
  labs(x = "Date", y = "Moving mean maximum daily distance", color = "Group", fill = "Group") +
  theme_bw()


# ============================================================================
# 5. FEEDING EVENTS
# ============================================================================

# Number of feeding events (Nfeed) of each individual on each day.
# Group 1 individuals recorded after 2024-10-08 are assigned to group 4
# (same rule as in section 2.3).

Nfeeding <- read.csv(feeding_file)
head(Nfeeding)

Nfeeding$date <- as.Date(Nfeeding$date, format = "%Y-%m-%d")

Nfeeding <- Nfeeding %>%
  select(individual, date, Nfeed, group) %>%
  mutate(group = ifelse(group == "1" & date > "2024-10-08", "4", group))

str(Nfeeding)

Nfeeding <- Nfeeding %>%
  mutate(Nfeed = as.numeric(as.character(Nfeed)))

# Daily feeding events by group
ggplot(Nfeeding, aes(x = date, y = Nfeed, color = group, fill = group)) +
  geom_smooth(method = "loess") +
  geom_point() +
  facet_grid(group ~ .) +
  labs(x = "Date", y = "Number of feeding events", color = "Group", fill = "Group") +
  theme_bw()

# Mean number of feeding events of each group on each day
meanFeeding <- Nfeeding %>%
  group_by(date, group) %>%
  mutate(meanFeeding = mean(Nfeed, na.rm = TRUE))


# ============================================================================
# 6. MERGE ALL INDICES AND SAVE THE DATASET
# ============================================================================

# One row per individual and day, with all indices
m_index <- merge(dir_df, sumDist, by = c("group", "individual", "date"))
head(m_index)

m_index <- merge(m_index, dist.day, by = c("group", "individual", "date"))
head(m_index)

m_index <- merge(m_index, meanFeeding, by = c("group", "individual", "date"))
head(m_index)

# Days since release (release day = day 1):
# group 1 released on 2024-04-09, all the other groups on 2024-10-09
m_index <- m_index %>%
  group_by(group) %>%
  mutate(
    day_count = as.numeric(
      date - case_when(
        group == 1 ~ as.Date("2024-04-09"),
        TRUE       ~ as.Date("2024-10-09")
      )
    ) + 1
  ) %>%
  ungroup()

write.csv(m_index, output_file)