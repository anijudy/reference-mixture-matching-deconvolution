library(data.table)
library(stringr)
library(dplyr)

log_dir <- "logs"

# Define the method names you care about
methods_of_interest <- c(
  "CSx",
  "MuSiC2",
  "BLADE",
  "InstaPrism",
  "DISSECT",
  "Scaden"
)

# List scheduler outputs. Method names are decoded below so that this works
# with both the original and reorganized launcher names.
files <- list.files(log_dir, pattern = "\\.out$", full.names = TRUE)

# Function to extract runtime + job info
extract_info <- function(file) {

  lines <- readLines(file, warn = FALSE)

  # Look for ANY runtime line containing "Runtime" and "seconds"
  runtime_lines <- lines[grepl("Runtime.*seconds", lines)]

  if (length(runtime_lines) == 0) return(NULL)

  # Take the LAST occurrence (safer if printed multiple times)
  runtime_line <- tail(runtime_lines, 1)

  # Extract the number before "seconds"
  runtime_sec <- as.numeric(
    sub(".*?([0-9]+)\\s*seconds.*", "\\1", runtime_line)
  )

  if (is.na(runtime_sec)) return(NULL)

  fname <- basename(file)
  method <- case_when(
    str_detect(fname, regex("csx|cibersortx", ignore_case = TRUE)) ~ "CSx",
    str_detect(fname, regex("music2", ignore_case = TRUE)) ~ "MuSiC2",
    str_detect(fname, regex("blade", ignore_case = TRUE)) ~ "BLADE",
    str_detect(fname, regex("instaprism", ignore_case = TRUE)) ~ "InstaPrism",
    str_detect(fname, regex("dissect", ignore_case = TRUE)) ~ "DISSECT",
    str_detect(fname, regex("scaden", ignore_case = TRUE)) ~ "Scaden",
    TRUE ~ NA_character_
  )
  if (is.na(method)) return(NULL)

  job_info <- str_match(fname, "_([0-9]+)_([0-9]+)\\.out$")
  if (is.na(job_info[1, 1])) return(NULL)
  job_id <- job_info[1, 2]
  array_id <- as.integer(job_info[1, 3])

  data.table(
    method = method,
    job_id = job_id,
    array_id = array_id,
    runtime_sec = runtime_sec
  )
}

runtime_table <- rbindlist(lapply(files, extract_info), fill = TRUE)

runtime_table[, method := factor(method, levels = methods_of_interest)]

runtime_table <- runtime_table %>% arrange(method, array_id)

fwrite(runtime_table, "runtime_filtered_raw.csv")

# Note: I found the following jobs for CSx failed.
# All of them are CSx Combined40 S mode jobs.
# Thus, I re-submitted them.
# sbatch --array=6,14,22,30,54,62,70,78 --mem=512G 01_run_cibersortx.sh

# I also moved the failed logs to another folder.
# mkdir -p failed
# mv 01_run_cibersortx_758269_{6,14,22,30,54,62,70,78}.out failed/

# Parse job IDs ----------
dt <- copy(runtime_table)

# Define condition labels
conds <- c("Managed", "Normal", "Combined20", "Combined40")

## Decode each method separately --------
dt[, `:=`(
  split_index = NA_integer_,
  cond = NA_character_
)]

### CSx ----------
dt[method == "CSx", `:=`(
  split_index = array_id %/% 8,
  inner_id = array_id %% 8
)]

dt[method == "CSx", `:=`(
  ref_index = inner_id %/% 2,
  mode_index = inner_id %% 2
)]

dt[method == "CSx", `:=`(
  cond = conds[ref_index + 1]
)]

# Decode CSx mode
dt[method == "CSx",
   method := ifelse(mode_index == 0, "CSx_S", "CSx_NS")]

### MuSiC2, BLADE, InstaPrism, DISSECT, Scaden ----------
other_methods <- c("MuSiC2", "BLADE", "InstaPrism", "DISSECT", "Scaden")

dt[method %in% other_methods, `:=`(
  split_index = array_id %/% 4,
  cond = conds[(array_id %% 4) + 1]
)]

# Clean up temporary columns
dt[, c("inner_id", "mode_index", "ref_index") := NULL]

dt <- dt %>%
  mutate(method = factor(method, levels = c("CSx_NS", "CSx_S",
                                            methods_of_interest[2:6])),
         cond = factor(cond, levels = conds)) %>%
  arrange(method, split_index, cond)

summary_dt <- dt[, .(
  median_runtime = median(runtime_sec)
), by = .(method, cond)]

summary_iqr <- dt[, .(
  median_runtime = median(runtime_sec),
  q1 = quantile(runtime_sec, 0.25),
  q3 = quantile(runtime_sec, 0.75)
), by = .(method, cond)]

final_table <- dcast(
  summary_dt,
  method ~ cond,
  value.var = "median_runtime"
)

final_table

final_minutes <- copy(final_table)

final_minutes[, 2:5 := lapply(.SD, function(x) round(x / 60, 1)),
              .SDcols = 2:5]

final_minutes
fwrite(final_minutes, "final_minutes_median.csv")

summary_iqr[, `:=`(
  median_runtime = median_runtime / 60,
  q1 = q1 / 60,
  q3 = q3 / 60
)]

summary_iqr[, formatted :=
              sprintf("%.1f (%.1f–%.1f)",
                      median_runtime, q1, q3)
]

final_iqr_table <- dcast(
  summary_iqr,
  method ~ cond,
  value.var = "formatted"
)

final_iqr_table
fwrite(final_iqr_table, "final_minutes_IQR.csv")
