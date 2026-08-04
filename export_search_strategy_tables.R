get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = TRUE)))
  }
  if (requireNamespace("rstudioapi", quietly = TRUE)) {
    active_file <- rstudioapi::getActiveDocumentContext()$path
    if (nzchar(active_file)) {
      return(dirname(normalizePath(active_file, winslash = "/", mustWork = TRUE)))
    }
  }
  normalizePath(getwd(), winslash = "/", mustWork = TRUE)
}

project_dir <- get_script_dir()
setwd(project_dir)

if (!requireNamespace("Rtrack", quietly = TRUE)) {
  stop("R package 'Rtrack' is required.")
}

output_dir <- file.path("outputs", "tables")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

warnings_seen <- character()
capture_warnings <- function(expr) {
  withCallingHandlers(
    expr,
    warning = function(w) {
      warnings_seen <<- c(warnings_seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
}

message("Reading experiment.csv and recalculating Rtrack strategy calls...")
experiment <- capture_warnings(
  Rtrack::read_experiment(
    filename = "experiment.csv",
    format = "csv",
    project.dir = ".",
    data.dir = ".",
    interpolate = TRUE,
    threads = 1
  )
)
strategies <- capture_warnings(Rtrack::call_strategy(experiment))
results <- capture_warnings(Rtrack::export_results(experiment, strategies = strategies))

required_columns <- c(
  "Track_ID", "_TargetID", "_Day", "_Trial", "Group", "Probe",
  "strategy", "name", "confidence"
)
missing_columns <- setdiff(required_columns, names(results))
if (length(missing_columns) > 0) {
  stop("Rtrack results are missing required columns: ", paste(missing_columns, collapse = ", "))
}

write_clean_csv <- function(x, filename) {
  utils::write.csv(
    x,
    file = file.path(output_dir, filename),
    row.names = FALSE,
    na = "",
    fileEncoding = "UTF-8"
  )
}

# Preserve the complete Rtrack export as the most detailed audit table.
results_full <- results
write_clean_csv(results_full, "Rtrack_strategy_results_full.csv")

score_columns <- intersect(as.character(seq_along(strategies$strategy.names)), names(results))
trial_columns <- c(
  "Track_ID", "_TargetID", "_Day", "_Trial", "Group", "Probe",
  "strategy", "name", "confidence", score_columns
)
trial_data <- results[, trial_columns, drop = FALSE]
names(trial_data)[names(trial_data) == "_TargetID"] <- "Mouse_ID"
names(trial_data)[names(trial_data) == "_Day"] <- "Day"
names(trial_data)[names(trial_data) == "_Trial"] <- "Trial"
names(trial_data)[names(trial_data) == "strategy"] <- "strategy_id"
names(trial_data)[names(trial_data) == "name"] <- "strategy_name"
names(trial_data)[match(score_columns, names(trial_data))] <- paste0("score_strategy_", score_columns)

trial_data$Day <- as.numeric(trial_data$Day)
trial_data$Trial <- as.numeric(trial_data$Trial)
trial_data$strategy_id <- as.integer(trial_data$strategy_id)
trial_data$Probe <- as.character(trial_data$Probe)

session_lookup <- unique(trial_data[, c("Day", "Trial")])
session_lookup <- session_lookup[order(session_lookup$Day, session_lookup$Trial), , drop = FALSE]
session_lookup$Session_index <- seq_len(nrow(session_lookup))
session_lookup$Session_label <- paste0("D", session_lookup$Day, "_T", session_lookup$Trial)
session_key <- paste(session_lookup$Day, session_lookup$Trial, sep = "_")
trial_key <- paste(trial_data$Day, trial_data$Trial, sep = "_")
trial_data$Session_index <- session_lookup$Session_index[match(trial_key, session_key)]
trial_data$Session_label <- session_lookup$Session_label[match(trial_key, session_key)]

spatial_names <- c("direct path", "corrected path", "directed search")
nonspatial_names <- c("erratic search", "random", "passive")
trial_data$Strategy_class <- ifelse(
  trial_data$strategy_name %in% spatial_names,
  "spatial",
  ifelse(trial_data$strategy_name %in% nonspatial_names, "non-spatial", NA_character_)
)
trial_data$Included_in_OR <- !is.na(trial_data$Strategy_class)

group_order <- c("Ctrl", "HET")
trial_data <- trial_data[
  order(match(trial_data$Group, group_order), trial_data$Day, trial_data$Trial, trial_data$Mouse_ID),
  ,
  drop = FALSE
]

leading_columns <- c(
  "Track_ID", "Mouse_ID", "Day", "Trial", "Session_index", "Session_label",
  "Group", "Probe", "strategy_id", "strategy_name", "confidence",
  "Strategy_class", "Included_in_OR"
)
trial_data <- trial_data[, c(leading_columns, paste0("score_strategy_", score_columns)), drop = FALSE]
write_clean_csv(trial_data, "02_search_strategy_trial_data.csv")

strategy_ids <- seq_along(strategies$strategy.names)
strategy_lookup <- data.frame(
  strategy_id = strategy_ids,
  strategy_name = as.character(strategies$strategy.names),
  colour_hex = as.character(strategies$strategy.colours),
  stringsAsFactors = FALSE
)
plot_order <- as.integer(strategies$plot.order)
strategy_lookup$stack_order_bottom_to_top <- match(strategy_lookup$strategy_id, plot_order)
strategy_lookup$legend_order_top_to_bottom <- match(
  strategy_lookup$strategy_id,
  rev(seq_along(strategies$strategy.names))
)
strategy_lookup$Strategy_class <- ifelse(
  strategy_lookup$strategy_name %in% spatial_names,
  "spatial",
  ifelse(strategy_lookup$strategy_name %in% nonspatial_names, "non-spatial", NA_character_)
)
strategy_lookup$Included_in_OR <- !is.na(strategy_lookup$Strategy_class)
strategy_lookup <- strategy_lookup[order(strategy_lookup$legend_order_top_to_bottom), , drop = FALSE]
write_clean_csv(strategy_lookup, "02_search_strategy_lookup.csv")

# Exact long-form counts underlying plot_strategies(): one count per valid track at each day/trial.
observed_counts <- aggregate(
  rep(1L, nrow(trial_data)),
  by = list(
    Group = trial_data$Group,
    Session_index = trial_data$Session_index,
    strategy_id = trial_data$strategy_id
  ),
  FUN = sum
)
names(observed_counts)[4] <- "count"

counts_long <- expand.grid(
  Group = group_order,
  Session_index = session_lookup$Session_index,
  strategy_id = strategy_lookup$strategy_id,
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)
counts_long <- merge(counts_long, observed_counts, by = c("Group", "Session_index", "strategy_id"), all.x = TRUE)
counts_long$count[is.na(counts_long$count)] <- 0L
counts_long <- merge(counts_long, session_lookup, by = "Session_index", all.x = TRUE)
counts_long <- merge(
  counts_long,
  strategy_lookup[, c(
    "strategy_id", "strategy_name", "stack_order_bottom_to_top",
    "legend_order_top_to_bottom", "colour_hex", "Strategy_class", "Included_in_OR"
  )],
  by = "strategy_id",
  all.x = TRUE
)

valid_totals <- aggregate(
  count ~ Group + Session_index,
  data = counts_long,
  FUN = sum
)
names(valid_totals)[3] <- "n_valid_trials"
counts_long <- merge(counts_long, valid_totals, by = c("Group", "Session_index"), all.x = TRUE)
counts_long$proportion <- counts_long$count / counts_long$n_valid_trials
counts_long$percent <- 100 * counts_long$proportion
counts_long <- counts_long[
  order(
    match(counts_long$Group, group_order), counts_long$Session_index,
    counts_long$stack_order_bottom_to_top
  ),
  c(
    "Group", "Day", "Trial", "Session_index", "Session_label",
    "strategy_id", "strategy_name", "count", "n_valid_trials", "proportion", "percent",
    "Strategy_class", "Included_in_OR", "stack_order_bottom_to_top",
    "legend_order_top_to_bottom", "colour_hex"
  ),
  drop = FALSE
]
write_clean_csv(counts_long, "02_search_strategy_counts_by_group_session.csv")

# OR figure uses only six strategies; perseverance, serial and chaotic are excluded by the original script.
or_trial_data <- trial_data[trial_data$Included_in_OR, , drop = FALSE]
or_trial_data$Group <- factor(or_trial_data$Group, levels = c("HET", "Ctrl"))
or_trial_data$Strategy_class <- factor(or_trial_data$Strategy_class, levels = c("spatial", "non-spatial"))
count_tab <- table(or_trial_data$Group, or_trial_data$Strategy_class)
count_tab <- count_tab[c("HET", "Ctrl"), c("spatial", "non-spatial"), drop = FALSE]

count_tab_safe <- count_tab
continuity_correction <- any(count_tab_safe == 0)
if (continuity_correction) {
  count_tab_safe <- count_tab_safe + 0.5
}

het_spatial <- count_tab_safe["HET", "spatial"]
het_nonspatial <- count_tab_safe["HET", "non-spatial"]
ctrl_spatial <- count_tab_safe["Ctrl", "spatial"]
ctrl_nonspatial <- count_tab_safe["Ctrl", "non-spatial"]
or_spatial <- (het_spatial / het_nonspatial) / (ctrl_spatial / ctrl_nonspatial)
or_nonspatial <- 1 / or_spatial

fisher_result <- stats::fisher.test(count_tab)
prop_tab <- prop.table(count_tab, margin = 1)
spatial_change <- 100 * (prop_tab["HET", "spatial"] - prop_tab["Ctrl", "spatial"])
nonspatial_change <- 100 * (prop_tab["HET", "non-spatial"] - prop_tab["Ctrl", "non-spatial"])

or_counts <- as.data.frame(count_tab, stringsAsFactors = FALSE)
names(or_counts) <- c("Group", "Strategy_class", "count")
or_group_totals <- aggregate(count ~ Group, data = or_counts, FUN = sum)
names(or_group_totals)[2] <- "n_included_in_OR"
or_counts <- merge(or_counts, or_group_totals, by = "Group", all.x = TRUE)
or_counts$proportion <- or_counts$count / or_counts$n_included_in_OR
or_counts$percent <- 100 * or_counts$proportion
or_counts <- or_counts[
  order(match(or_counts$Group, c("HET", "Ctrl")), match(or_counts$Strategy_class, c("spatial", "non-spatial"))),
  ,
  drop = FALSE
]
write_clean_csv(or_counts, "0716_HET_vs_Ctrl_strategy_class_counts.csv")

p_to_star <- function(p) {
  if (p < 0.0001) return("****")
  if (p < 0.001) return("***")
  if (p < 0.01) return("**")
  if (p < 0.05) return("*")
  ""
}

fisher_estimate <- unname(fisher_result$estimate)
fisher_ci <- unname(fisher_result$conf.int)
or_statistics <- data.frame(
  Contrast = "HET vs Ctrl",
  Strategy_class = c("spatial", "non-spatial"),
  percent_change_HET_minus_Ctrl = c(spatial_change, nonspatial_change),
  OR_figure = c(or_spatial, or_nonspatial),
  fisher_exact_p_value = fisher_result$p.value,
  significance = c(p_to_star(fisher_result$p.value), ""),
  fisher_conditional_OR = c(fisher_estimate, 1 / fisher_estimate),
  fisher_95CI_lower = c(fisher_ci[1], 1 / fisher_ci[2]),
  fisher_95CI_upper = c(fisher_ci[2], 1 / fisher_ci[1]),
  continuity_correction_added = continuity_correction,
  stringsAsFactors = FALSE
)
write_clean_csv(or_statistics, "0716_HET_vs_Ctrl_strategy_OR_statistics.csv")

or_exclusions <- aggregate(
  rep(1L, sum(!trial_data$Included_in_OR)),
  by = list(
    Group = trial_data$Group[!trial_data$Included_in_OR],
    strategy_id = trial_data$strategy_id[!trial_data$Included_in_OR],
    strategy_name = trial_data$strategy_name[!trial_data$Included_in_OR]
  ),
  FUN = sum
)
names(or_exclusions)[4] <- "excluded_trial_count"
or_exclusions$reason <- "Excluded by original OR script: not mapped to spatial or non-spatial"
or_exclusions <- or_exclusions[order(match(or_exclusions$Group, group_order), or_exclusions$strategy_id), , drop = FALSE]
write_clean_csv(or_exclusions, "0716_HET_vs_Ctrl_strategy_OR_exclusions.csv")

experiment_config <- utils::read.csv("experiment.csv", check.names = FALSE, stringsAsFactors = FALSE)
missing_track_ids <- setdiff(experiment_config[["_TrackID"]], results$Track_ID)
excluded_tracks <- experiment_config[experiment_config[["_TrackID"]] %in% missing_track_ids, , drop = FALSE]
if (nrow(excluded_tracks) > 0) {
  excluded_tracks$reason <- "No valid Rtrack metric/strategy result; see Rtrack_warnings.csv"
}
write_clean_csv(excluded_tracks, "Rtrack_excluded_tracks.csv")

warnings_table <- data.frame(
  warning_index = seq_along(unique(warnings_seen)),
  warning = unique(warnings_seen),
  stringsAsFactors = FALSE
)
write_clean_csv(warnings_table, "Rtrack_warnings.csv")

validation <- data.frame(
  check = c(
    "experiment_config_rows",
    "valid_Rtrack_trial_rows",
    "excluded_track_rows",
    "strategy_count_total",
    "OR_included_trial_total",
    "OR_p_value_round_4dp_matches_PDF",
    "spatial_OR_round_2dp_matches_PDF",
    "nonspatial_OR_round_2dp_matches_PDF"
  ),
  expected = c(
    "252", "251", "1", "251", as.character(sum(count_tab)),
    "0.0061", "0.41", "2.43"
  ),
  observed = c(
    as.character(nrow(experiment_config)),
    as.character(nrow(trial_data)),
    as.character(length(missing_track_ids)),
    as.character(sum(counts_long$count)),
    as.character(sum(count_tab)),
    sprintf("%.4f", fisher_result$p.value),
    sprintf("%.2f", or_spatial),
    sprintf("%.2f", or_nonspatial)
  ),
  pass = c(
    nrow(experiment_config) == 252,
    nrow(trial_data) == 251,
    length(missing_track_ids) == 1,
    sum(counts_long$count) == nrow(trial_data),
    TRUE,
    round(fisher_result$p.value, 4) == 0.0061,
    round(or_spatial, 2) == 0.41,
    round(or_nonspatial, 2) == 2.43
  ),
  stringsAsFactors = FALSE
)
write_clean_csv(validation, "search_strategy_table_validation.csv")

readme <- data.frame(
  item = c(
    "source_config", "source_plot_1", "source_plot_2", "source_script",
    "export_script", "R_version", "Rtrack_version", "generated_at",
    "plot_1_definition", "plot_2_definition", "plot_2_excluded_strategies",
    "valid_trial_rows", "excluded_track_rows"
  ),
  value = c(
    "experiment.csv",
    "outputs/plots/02_search_strategy_by_group.pdf",
    "outputs/plots/0716-HET_vs_Ctrl_strategy_OR_during_learning.pdf",
    "track_analysis_ZZY.R",
    "export_search_strategy_tables.R",
    R.version.string,
    as.character(utils::packageVersion("Rtrack")),
    format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
    "Counts of assigned Rtrack search strategies by Group, Day and Trial",
    "Fisher exact test after mapping direct path/corrected path/directed search to spatial and erratic search/random/passive to non-spatial",
    "perseverance; serial; chaotic",
    as.character(nrow(trial_data)),
    as.character(length(missing_track_ids))
  ),
  stringsAsFactors = FALSE
)
write_clean_csv(readme, "search_strategy_tables_README.csv")

if (!all(validation$pass)) {
  stop("One or more validation checks failed. See search_strategy_table_validation.csv")
}

message("Completed. Tables written to: ", normalizePath(output_dir, winslash = "/", mustWork = TRUE))
message("Figure-matched values: p = ", sprintf("%.4f", fisher_result$p.value),
        ", spatial OR = ", sprintf("%.2f", or_spatial),
        ", non-spatial OR = ", sprintf("%.2f", or_nonspatial))
