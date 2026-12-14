PROJECT_ROOT <- getwd()

INPUT_DIR <- file.path(PROJECT_ROOT, "input")
OUTPUT_DIR <- file.path(PROJECT_ROOT, "output")

library(dplyr)
library(tidyr)
library(ggplot2)
library(sf)
library(tigris)
library(viridis)
library(scales)
library(readr)
library(patchwork)

################################################################################
# Part 1: Vaccination Rates Map
################################################################################

mmr_data <- read.csv(file.path(INPUT_DIR, "mmr_data_us_counties_v2.csv"), stringsAsFactors = FALSE)

county_clean <- mmr_data %>% # Conversion of years into numeric values (AI-assisted)
  mutate(
    across(
      starts_with("SY"),
      ~ readr::parse_number(
        na_if(trimws(as.character(.x)), "*")
      )
    )
  )

us_states <- tigris::states(cb = TRUE, year = 2024) %>% # AI-assistance with 
  # filtering states and excluding territories
  dplyr::select(State = STUSPS, geometry) %>%
  dplyr::filter(!State %in% c("PR", "VI", "GU", "MP", "AS"))

state_rates_all <- county_clean %>% # Groups into vaccination rate by school year
  # at the state level
  pivot_longer(
    cols = starts_with("SY"),
    names_to = "School_Year",
    values_to = "Vaccination_Rate"
  ) %>%
  filter(!is.na(Vaccination_Rate)) %>%
  group_by(State, School_Year) %>%
  summarise(
    Vaccination_Rate = mean(Vaccination_Rate),
    .groups = "drop"
  )

create_mmr_map <- function(year) { 
  map_data <- us_states %>% 
    left_join(filter(state_rates_all, School_Year == year), by = "State")
  ggplot(map_data) + 
    geom_sf(
      aes(fill = Vaccination_Rate),
      color = "white",
      linewidth = 0.4) +
    scale_fill_viridis_c( # Start of AI assistance
      option = "magma",
      direction = -1,
      limits = c(0.75, 1),
      breaks = seq(0.75, 1, by = 0.05),
      labels = scales::label_percent(),
      oob = scales::squish,
      na.value = "grey85",
      name = "MMR Vaccination Rate") +
    coord_sf(crs = 5070, datum = NA, expand = TRUE) + 
    labs(
      subtitle = gsub("SY", "", year),
      caption = "Grey = unavailable data."
    ) +
    theme_void() +
    theme(
      plot.subtitle = element_text(size = 12, face = "bold"),
      plot.caption = element_text(size = 8),
      legend.position = "bottom",
      plot.margin = ggplot2::margin(10, 10, 10, 10)
    ) # End of AI assistance
}

school_years <- paste0("SY", c("2019_20", "2020_21", "2021_22", "2022_23", "2023_24", "2024_25"))
mmr_maps <- lapply(school_years, create_mmr_map)
names(mmr_maps) <- school_years

mmr_combined <- wrap_plots(
  mmr_maps,
  ncol = 3
) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title = "MMR Vaccination Rates Across the United States",
    subtitle = "State-level averages by school year"
  ) &
  theme(
    legend.position = "bottom",
    legend.key.width = unit(3, "cm")
  )

print(mmr_combined)

ggsave(file.path(OUTPUT_DIR, "MMR_All_School_Years.png"), plot = mmr_combined, width = 16, height = 12,
  dpi = 300) # AI-assisted saving function for ideal export

################################################################################
# Part 2: Sequence Collection Map
################################################################################

sequence_data <- read.csv(file.path(INPUT_DIR, "sequences.csv"), stringsAsFactors = FALSE)

sequence_clean <- sequence_data %>%  # AI-assisted
  mutate(
    State_Name = trimws(sub("^USA:\\s*", "", Geo_Location)),
    State = state.abb[match(State_Name, state.name)],
    State = ifelse(State_Name == "District of Columbia", "DC", State), 
    Year = as.integer(
      regmatches(
        Collection_Date,
        regexpr("[0-9]{4}", Collection_Date) 
      )
    )
  ) %>%
  filter(!is.na(State), !is.na(Year))

state_sequences_year <- sequence_clean %>%
  group_by(State, Year) %>%
  summarise(
    Sequence_Count = n_distinct(Accession),
    .groups = "drop"
  )

years <- sort(unique(state_sequences_year$Year))

state_map_year <- expand_grid(
  State = us_states$State,
  Year = years
) %>%
  left_join(state_sequences_year, by = c("State", "Year")) %>%
  left_join(us_states, by = "State") %>%
  st_as_sf() # AI-assisted

max_count <- max(state_sequences_year$Sequence_Count, na.rm = TRUE)

sequence_year_map <- ggplot(state_map_year) +
  geom_sf(
    aes(fill = Sequence_Count),
    color = "white",
    linewidth = 0.25
  ) +
  scale_fill_viridis_c( # Based off the vaccine color scheme for consistency
    option = "magma",
    direction = -1, # Reversed direction for less plot confusion
    trans = "sqrt", # AI-assisted start
    limits = c(0, max_count),
    breaks = scales::breaks_pretty(n = 5),
    labels = scales::label_comma(),
    na.value = "grey85",
    name = "Sequence Count" # AI-assisted end
  ) +
  facet_wrap(~Year, ncol = 3) +
  coord_sf(crs = 5070, datum = NA, expand = TRUE) +
  labs(
    title = "Measles Virus Sequences Across the United States",
    caption = "Source: NCBI."
  ) + 
  theme_void() +
  theme( # AI-assisted
    plot.title = element_text(size = 18, face = "bold"),
    plot.subtitle = element_text(size = 11),
    plot.caption = element_text(size = 9),
    strip.text = element_text(size = 11, face = "bold"),
    legend.position = "bottom",
    legend.key.width = grid::unit(2.5, "cm"),
    plot.margin = ggplot2::margin(15, 20, 15, 20) # End of assistance
  ) 

print(sequence_year_map)

ggsave(file.path(OUTPUT_DIR, "Measles_Sequences_By_Year.png"), plot = sequence_year_map, width = 14,
  height = 10, dpi = 300)

################################################################################
# Part 3: Package Information
################################################################################

packageVersion("dplyr")
packageVersion("tidyr")
packageVersion("ggplot2")
packageVersion("sf")
packageVersion("tigris")
packageVersion("viridis")
packageVersion("scales")
packageVersion("readr")
packageVersion("patchwork")

