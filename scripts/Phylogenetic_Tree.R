PROJECT_ROOT <- getwd()

INPUT_DIR <- file.path(PROJECT_ROOT, "input")
OUTPUT_DIR <- file.path(PROJECT_ROOT, "output")

library(Biostrings)
library(dplyr)
library(ape)
library(phangorn)
library(phytools)

################################################################################
# Part 1: Loading and Cleaning Sequence + Metadata
################################################################################

dna <- readDNAStringSet(filepath = file.path(INPUT_DIR, "sequences.fasta"),
  format = "fasta")

meta <- read.csv(file.path(INPUT_DIR, "sequences.csv"), stringsAsFactors = FALSE)

meta$Accession <- trimws(meta$Accession)

qc <- data.frame(Accession = sub(" .*", "", names(dna)), # QC (Start of AI-Assistance)
  Length = width(dna), N_Percent = 100 * letterFrequency(dna, "N")[, 1] / width(dna))
keep <- qc$Length >= 14000 & qc$N_Percent <= 5

dna_clean <- dna[keep]
qc <- qc[keep, ]

if (anyDuplicated(meta$Accession)) {
  stop("Duplicate metadata accessions.")
}

idx <- match(qc$Accession, meta$Accession)

if (anyNA(idx)) {
  warning(sum(is.na(idx)), "sequences lack metadata.")
}

combined <- bind_cols(qc, meta[idx, setdiff(names(meta), "Accession"), drop = FALSE])
dates <- as.character(combined$Collection_Date)

combined$Year <- ifelse(grepl("^(19|20)[0-9]{2}", dates), substr(dates, 1, 4), NA)
combined$Month <- ifelse(
  !is.na(dates) & grepl("^(19|20)[0-9]{2}-(0[1-9]|1[0-2])", dates),
  substr(dates, 6, 7), NA
)

combined$YearMonth <- ifelse(!is.na(combined$Month),
  paste(combined$Year, combined$Month, sep = "-"), NA)

us <- !is.na(combined$Country) &
  grepl("^(USA|United States)$", combined$Country,
        ignore.case = TRUE)

us_data <- combined[us, ]
dna_us <- dna_clean[us]

us_unique <- !duplicated(as.character(dna_us))

us_unique_data <- us_data[us_unique, ]
dna_us_unique <- dna_us[us_unique]

state <- sub("^USA\\s*:\\s*", "", us_data$Geo_Location,
             ignore.case = TRUE)

abbr <- toupper(state) %in% state.abb
state[abbr] <- state.name[match(toupper(state[abbr]), state.abb)]
state[toupper(state) == "DC"] <- "District of Columbia"
state[toupper(state) %in% c("USA", "UNITED STATES")] <- NA
state[is.na(us_data$Geo_Location) | state == ""] <- NA

us_data$State_Clean <- state

complete <- !is.na(us_data$Nuc_Completeness) &
  tolower(us_data$Nuc_Completeness) == "complete"  # (End AI Assistance)

dna_complete <- dna_us[complete]
complete_data <- us_data[complete, ]

unique_complete <- !duplicated(as.character(dna_complete))
dna_us_complete_unique <- dna_complete[unique_complete]
complete_unique_data <- complete_data[unique_complete, ]

writeXStringSet(dna_us_complete_unique,
  filepath = file.path(OUTPUT_DIR, "measles_US_complete_unique.fasta"),
  format = "fasta")

################################################################################
# Part 2: Tree Construction (No AI Assistance)
################################################################################


system2("mafft", args = c(
    "--auto",
    "--thread", "4",
    file.path(OUTPUT_DIR, "measles_US_complete_unique.fasta")),
  stdout = file.path(OUTPUT_DIR, "measles_aligned.fasta"))

aligned <- readDNAStringSet(
  filepath = file.path(OUTPUT_DIR, "measles_aligned.fasta"),
  format = "fasta")

aln <- phyDat(as.matrix(aligned), type = "DNA")

mt <- modelTest(aln) # model selection
mt[which.min(mt$BIC), c("Model", "BIC")] # best-fit model by BIC

fit <- pml_bb(mt) # ML tree + ultrafast bootstrap
fit
tree <- fit$tree # Unrooted tree 
tree_rooted <- midpoint.root(fit$tree) # Midpoint rooted tree

accessions <- trimws(sub("[ _]*\\|.*$", "", tree_rooted$tip.label)) # AI-assisted (this line only)

tree_rooted$tip.label <- accessions
write.tree(tree_rooted, file = file.path(OUTPUT_DIR, "measles_midpoint_rooted_accessions.tre")) # Labels cleaned

################################################################################
# Part 3: Annotation Data (AI-Assisted)
################################################################################

# Load simplified tree and metadata
tree <- read.tree(file.path(OUTPUT_DIR, "measles_midpoint_rooted_accessions.tre"))

meta <- complete_unique_data

meta$Accession <- trimws(meta$Accession)

# Match metadata to tree
idx <- match(tree$tip.label, meta$Accession)

if (anyNA(idx)) {
  stop("Tree and metadata accessions do not match.")
}

meta <- meta[idx, ]

stopifnot(
  identical(tree$tip.label, meta$Accession)
)


# COLLECTION YEAR
meta$Year <- suppressWarnings(
  as.integer(substr(meta$Collection_Date, 1, 4))
)

valid_year <- !is.na(meta$Year)

year_levels <- sort(unique(meta$Year[valid_year]))

year_colors <- setNames(
  grDevices::hcl.colors(
    length(year_levels),
    palette = "Dark 3"
  ),
  year_levels
)

year_entries <- paste(
  tree$tip.label[valid_year],
  unname(year_colors[as.character(meta$Year[valid_year])]),
  meta$Year[valid_year],
  sep = "\t"
)

year_file <- c(
  "DATASET_COLORSTRIP",
  "SEPARATOR TAB",
  "DATASET_LABEL\tCollection Year",
  "COLOR\t#000000",
  "STRIP_WIDTH\t20",
  "MARGIN\t3",
  "BORDER_WIDTH\t0",
  "SHOW_INTERNAL\t0",
  "LEGEND_TITLE\tCollection Year",
  paste(
    "LEGEND_SHAPES",
    paste(rep(1, length(year_levels)), collapse = "\t"),
    sep = "\t"
  ),
  paste(
    "LEGEND_COLORS",
    paste(unname(year_colors), collapse = "\t"),
    sep = "\t"
  ),
  paste(
    "LEGEND_LABELS",
    paste(year_levels, collapse = "\t"),
    sep = "\t"
  ),
  "DATA",
  year_entries
)

writeLines(
  year_file,
  file.path(OUTPUT_DIR, "measles_collection_year.txt")
)


# COLLECTION STATE ANNOTATION
states <- trimws(as.character(meta$State_Clean))
states[is.na(states) | states == ""] <- "Unknown"

state_levels <- sort(unique(states))

state_colors <- setNames(
  grDevices::hcl.colors(
    length(state_levels),
    palette = "Dynamic"
  ),
  state_levels
)

state_entries <- paste(
  tree$tip.label,
  unname(state_colors[states]),
  states,
  sep = "\t"
)

# Build legend fields
legend_shapes <- paste(
  "LEGEND_SHAPES",
  paste(rep(1, length(state_levels)), collapse = "\t"),
  sep = "\t"
)

legend_colors <- paste(
  "LEGEND_COLORS",
  paste(unname(state_colors), collapse = "\t"),
  sep = "\t"
)

legend_labels <- paste(
  "LEGEND_LABELS",
  paste(state_levels, collapse = "\t"),
  sep = "\t"
)

state_file <- c(
  "DATASET_COLORSTRIP",
  "SEPARATOR TAB",
  "DATASET_LABEL\tCollection State",
  "COLOR\t#000000",
  "STRIP_WIDTH\t20",
  "MARGIN\t3",
  "BORDER_WIDTH\t0",
  "SHOW_INTERNAL\t0",
  "LEGEND_TITLE\tCollection State",
  legend_shapes,
  legend_colors,
  legend_labels,
  "DATA",
  state_entries
)

writeLines(
  state_file,
  file.path(OUTPUT_DIR, "measles_collection_state.txt")
)

################################################################################
# Part 4: Package Information
################################################################################

# Package information
packageVersion("ape")
packageVersion("dplyr")
packageVersion("phangorn")
packageVersion("msa")
packageVersion("Biostrings")
packageVersion("phytools")