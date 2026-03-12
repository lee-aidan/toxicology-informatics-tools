##
## Name: parse_coroner_results.R
##
## Purpose: Extract metadata and analyte results from semi-structured toxicology PDFs using embedded text
##
## Author: Aidan Lee
## Date Created: 2025-06-10
## Last Modified: 2025-07-07
## Contact: aidanlee@berkeley.edu

# ------------------- Load and Install Required Packages -------------------

required_packages <- c("pdftools", "furrr", "stringr", "dplyr", "tibble", "lubridate", "purrr")

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
  library(pkg, character.only = TRUE)
}

# ------------------- Setup Parallel Backend -------------------

plan(multisession)

# ------------------- Define Core Extraction Functions -------------------

extract_text_sources <- function(path) {
  tryCatch({
    # Reports are standardized; page 1 contains metadata and positive findings
    embedded <- pdftools::pdf_text(path)[1]
    list(embedded = embedded)
  }, error = function(e) {
    message("Text extraction failed on ", basename(path), ": ", e$message)
    list(embedded = "")
  })
}

extract_report_issue_date <- function(text) {
  match <- str_match(text, "Report Issued\\s+(\\d{2}/\\d{2}/\\d{4}\\s+\\d{2}:\\d{2})")
  if (!is.na(match[2])) {
    tryCatch(as.POSIXct(match[2], format = "%m/%d/%Y %H:%M"), error = function(e) NA)
  } else {
    NA
  }
}

get_field <- function(text, label) {
  match <- str_match(text, paste0("(?i)", label, "\\s*\\n*(.*)"))
  if (!is.na(match[2])) str_trim(match[2]) else NA
}

extract_metadata <- function(text) {
  # Extract DOB and Report Date
  dob_str <- get_field(text, "DOB")
  dob <- suppressWarnings(mdy(dob_str))
  report_date <- extract_report_issue_date(text)
  
  # Try to extract explicit Age first (e.g. "Age 29 Y")
  
  age_match <- str_match(text, "(?i)Age[:\\s]*([0-9]{1,3})\\s*[Yy]")
  if (!is.na(age_match[2])) {
    age <- as.integer(age_match[2])
  } else if (!is.na(dob) && !is.na(report_date)) {
    age <- as.integer(interval(dob, report_date) / years(1))
  } else {
    age <- NA
  }
  
  # Extract Sex (fall back from "Gender" if needed)
  sex <- get_field(text, "Sex")
  if (is.na(sex)) sex <- get_field(text, "Gender")
  
  list(
    Name = get_field(text, "Patient Name"),
    `Patient ID` = get_field(text, "Patient ID"),
    DOB = dob,
    Age = age,
    Sex = sex,
    `Report Issue Date` = report_date
  )
}


extract_analytes <- function(text) {
  section <- str_match(
    text,
    "(?is)Positive Findings:\\s*(.*?)(See Detailed Findings|Testing Requested:|Specimens Received:|\\Z)"
  )
  
  if (is.na(section[2])) {
    cat("No 'Positive Findings' section found.\n")
    return(tibble())
  }
  
  lines <- str_split(section[2], "\\n")[[1]] %>%
    str_trim() %>%
    discard(~ .x == "")
  
  header_keywords <- c("compound", "analyte", "result", "units", "matrix", "source")
  lines <- discard(lines, function(line) {
    sum(str_detect(tolower(line), header_keywords)) >= 3
  })
  
  results <- list()
  
  for (line in lines) {
    # keep valid characters in Analyte (including dashes, parens)
    # and only allow < or > to appear at the start of the Result
    m <- str_match(
      line,
      "^(.+?)\\s+([<>]?[\\d\\.]+|Presump Pos|Positive|Negative)\\s+([a-zA-Z0-9/ %μµ]+)\\s+(\\d{3} - .+)$"
    )
    
    if (!is.na(m[1])) {
      results[[length(results) + 1]] <- tibble(
        Analyte = str_trim(m[2]),              
        Result = str_trim(m[3]),
        Units = str_trim(m[4]),
        `Matrix/Source` = str_trim(m[5])
      )
    } else {
      results[[length(results) + 1]] <- tibble(
        Analyte = line,
        Result = "ParseError",
        Units = "",
        `Matrix/Source` = ""
      )
    }
  }
  
  bind_rows(results)
}


compile_case <- function(meta, analyte_df) {
  meta_df <- as_tibble(meta)[rep(1, nrow(analyte_df)), ]
  bind_cols(meta_df, analyte_df)
}

process_pdf <- function(pdf_path) {
  cat("Processing:", basename(pdf_path), "\n")
  texts <- extract_text_sources(pdf_path)
  if (str_trim(texts$embedded) == "") return(NULL)
  
  meta <- extract_metadata(texts$embedded)
  analytes <- extract_analytes(texts$embedded)
  # analytes <- analytes %>% filter(Result != "ParseError")
  
  if (nrow(analytes) > 0) {
    compile_case(meta, analytes) %>% mutate(source_file = pdf_path)
  } else {
    message("Skipped (no valid analytes): ", basename(pdf_path))
    return(NULL)
  }
}

# ------------------- Run Batch Extraction -------------------

root_folder <- "PATH TO CORONER DATA FOLDER"
all_pdfs <- list.files(root_folder, pattern = "\\.pdf$", recursive = TRUE, full.names = TRUE)
all_pdfs <- all_pdfs[!grepl("Presumptive|Image", all_pdfs, ignore.case = TRUE)]

cat("Found", length(all_pdfs), "PDF files to process (excluding presumptive/image files).\n")
results <- future_map(all_pdfs, process_pdf, .progress = TRUE, .options = furrr_options(seed = TRUE))
combined_df <- bind_rows(compact(results))


# ------------------- Add Manually Cleaned Overrides -------------------
# NOTE: In production, this section replaces a small number of automatically parsed
# cases with manually reviewed corrections for edge-case reports.
# The examples below are synthetic / de-identified and included only to demonstrate
# the expected structure (no PHI).

manual_case <- function(name, id, dob, age, sex, issue_dt, analytes, source_file) {
  rows <- lapply(analytes, function(a) {
    tibble(
      Name = name,
      `Patient ID` = id,
      DOB = as.Date(dob),
      Age = age,
      Sex = sex,
      `Report Issue Date` = issue_dt,
      Analyte = a$Analyte,
      Result = a$Result,
      Units = a$Units,
      `Matrix/Source` = a$Matrix,
      source_file = source_file
    )
  })
  bind_rows(rows)
}

manual_overrides <- bind_rows(
  manual_case(
    name = "REDACTED",
    id = "CASE-10001",
    dob = "1978-09-22",
    age = 46,
    sex = "Female",
    issue_dt = as.POSIXct("2024-08-14 10:35"),
    analytes = list(
      list(
        Analyte = "Methamphetamine",
        Result = "1.2",
        Units = "mg/L",
        Matrix = "Blood"
      ),
      list(
        Analyte = "Amphetamine",
        Result = "0.6",
        Units = "mg/L",
        Matrix = "Blood"
      )
    ),
    source_file = "manual_override_case_1.pdf"
  ),
  
  manual_case(
    name = "REDACTED",
    id = "CASE-10002",
    dob = "1991-02-05",
    age = 33,
    sex = "Male",
    issue_dt = as.POSIXct("2024-10-02 16:18"),
    analytes = list(
      list(
        Analyte = "Ethanol",
        Result = "0.18",
        Units = "g/dL",
        Matrix = "Blood"
      ),
      list(
        Analyte = "Diazepam",
        Result = "0.09",
        Units = "mg/L",
        Matrix = "Blood"
      ),
      list(
        Analyte = "Nordiazepam",
        Result = "0.04",
        Units = "mg/L",
        Matrix = "Blood"
      )
    ),
    source_file = "manual_override_case_2.pdf"
  )
)


# Replace automated results with manual overrides when provided
if (nrow(manual_overrides) > 0 && "Patient ID" %in% names(combined_df)) {
  override_ids <- unique(manual_overrides$`Patient ID`)
  combined_df <- combined_df %>% filter(!`Patient ID` %in% override_ids)
  combined_df <- bind_rows(combined_df, manual_overrides)
}

# ------------------- Export Final Data -------------------

if (nrow(combined_df) > 0) {
  output_path <- file.path(root_folder, "coroner_results.csv")
  write.csv(combined_df, output_path, row.names = FALSE)
  cat("All cases processed successfully.\nResults saved to:", output_path, "\n")
} else {
  cat("No valid cases extracted. Please check input PDFs.\n")
}

# ------------------- Schedule via Windows Task Scheduler (bat file method) -------------------

# Only run this block once to generate the .bat file
# Set the full path to your Rscript and your .R script

rscript_path <- file.path(R.home("bin"), "Rscript.exe")
script_path <- normalizePath("PATH TO CORONER PARSING SCRIPT")
bat_output_path <- "PATH TO CORONER BATCH FILE"

bat_lines <- c(
  "@echo off",
  "REM Auto-generated batch file to run parse_coroner_results.R",
  sprintf('"%s" "%s"', rscript_path, script_path)
)

writeLines(bat_lines, bat_output_path)

cat("Batch script written to:\n", bat_output_path, "\n")
cat("To schedule this script:\n",
    "1. Open Windows Task Scheduler.\n",
    "2. Create a new task.\n",
    "3. Trigger: Monthly on 1st at 8:00 AM\n",
    "4. Action: Run the following batch file:\n   ", bat_output_path, "\n")

# ------------------- Optional: Remove Scheduled Task -------------------

remove_task <- FALSE  # <-- Change to TRUE if you want to remove the scheduled task

if (remove_task) {
  task_name <- "Monthly Coroner Parse"
  cmd <- sprintf('schtasks /Delete /TN "%s" /F', task_name)
  status <- system(cmd, intern = TRUE)
  cat("Scheduled task removal status:\n", status, "\n")
}
