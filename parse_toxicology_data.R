##
## Name: parse_toxicology_data.R
##
## Purpose: Extract structured toxicology case data from a semi-structured PDF report using regex
##
## Author: Aidan Lee
## Date Created: 2025-06-10
## Last Modified: 2025-06-16
## Contact: aidanlee@berkeley.edu
##

# ------------------- Load Required Packages -------------------

# Load libraries for PDF reading, string processing, data wrangling, and tabular structure
required_packages <- c("pdftools", "stringr", "dplyr", "tibble")

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
  library(pkg, character.only = TRUE)
}

# ------------------- Define Functions -------------------

# Function to extract all pages from a PDF file and combine into a single text string
extract_text <- function(path) {
  pdf_text_content <- pdf_text(path)
  return(paste(pdf_text_content, collapse = "\n"))  # Collapse pages with newlines between
}

# Function to clean the outcome field:
# - Remove line breaks
# - Remove all-caps 2–3 letter prefixes (e.g., "ED ", "RX ")
clean_outcome <- function(outcome) {
  outcome <- str_replace_all(outcome, "\n", " ")       # Flatten line breaks
  outcome <- str_trim(outcome)                         # Trim leading/trailing whitespace
  outcome <- str_replace(outcome, "^[A-Z]{2,3}\\s+", "")  # Remove all-caps prefixes
  return(outcome)
}

# Function to parse all individual exposure cases from flat text and return as a tidy dataframe
parse_cases <- function(flat_text, source_path) {
  
  # Step 1: Split the report into sections by exposure type (Unintentional, Intentional, Other)
  exposure_blocks <- str_split(
    flat_text, 
    "(?=(Unintentional|Intentional|Other)\\s+\\d+\\.0%\\s+\\d+)", 
    simplify = FALSE
  )[[1]]
  
  result_list <- list()  # Initialize empty list to collect parsed rows
  
  # Step 2: Define regex pattern to extract a single case block with detailed field matching
  case_pattern <- paste0(
    "(?s)",  # Enable dot to match newline characters
    # Outcome (explicit match list avoids greedy behavior)
    "(Unable to follow - potentially toxic exposure|Judged as nontoxic - expect no effect|Minimal clinical effects possible|Minor effect|Moderate effect|Major effect|No effect|Unrelated - probably not responsible|N/A)\\s+",
    # Age (numeric or 'Unknown Adult')
    "((\\d{1,2})\\s+(Year|Years|Month|Months)|Unknown(?:\\s+Adult)?)\\s+",
    # Sex (Male/Female)
    "(Male|Female)\\s+",
    # Case number
    "Case-(\\d{7}-\\d+)\\s+",
    # Date
    "(\\d{1,2}/\\d{1,2}/\\d{4})\\s+",
    # Time
    "(\\d{1,2}:\\d{2}:\\d{2}(?:AM|PM))\\s+",
    # ZIP code and city (format: 94900** - CITY NAME)
    "\\d{5}\\*{0,2}\\s*-\\s*",
    "([A-Z\\s]+)\\s*",
    # Substance section: one or more 'Substance:' entries following a numeric prefix
    "((?:\\d+\\.\\d+\\s+Substance:\\s*[^\\n]+\\s*)*)"
  )
  
  # Step 3: Iterate through each exposure section block
  for (block in exposure_blocks) {
    # Determine exposure type from section header
    type_match <- str_match(block, "^(Unintentional|Intentional|Other)")
    if (is.na(type_match[1])) next
    exposure_type <- type_match[1]
    
    # Extract all matches for individual cases in the block
    matches <- str_match_all(block, case_pattern)[[1]]
    
    # Step 4: Loop through each matched case
    if (nrow(matches) > 0) {
      for (j in 1:nrow(matches)) {
        row <- matches[j, ]
        
        # Clean and extract individual fields
        outcome_raw <- row[2]
        outcome <- clean_outcome(outcome_raw)
      
        age_expr <- row[3]
        age_val <- row[4]
        age_unit_val <- row[5]
        
        # Handle 'Unknown' cases and ensure Age is character type (not numeric)
        if (!is.na(age_expr) && str_detect(age_expr, "^Unknown")) {
          age <- "Unknown"
          age_unit <- "Unknown"
        } else {
          age <- as.character(age_val)
          age_unit <- age_unit_val
        }
        
        sex <- row[6]
        case_num <- row[7]
        date <- row[8]
        time <- row[9]
        city <- str_to_title(str_trim(row[10]))  # Format to proper case (e.g., "Novato")
        
        # Step 5: Extract all substances, allowing digits (e.g., "SYNTHROID 88MCG")
        substances_raw <- row[11]
        substances <- str_extract_all(substances_raw, "Substance:\\s*([^\\n]+)")[[1]]
        substances <- str_trim(str_replace_all(substances, "Substance:\\s*", ""))
        if (length(substances) == 0) substances <- ""
        
        # Step 6: For each substance found, create a new row in the result
        for (sub in substances) {
          result_list[[length(result_list) + 1]] <- tibble(
            source_file = source_path,
            `Case Number` = case_num,
            `Exposure Type` = exposure_type,
            Outcome = outcome,
            Age = age,
            `Age Unit` = age_unit,
            Sex = sex,
            Date = date,
            Time = time,
            City = city,
            `Substance Found` = sub
          )
        }
      }
    }
  }
  
  # Combine all case rows into one tidy data frame
  return(bind_rows(result_list))
}

# ------------------- Batch Process All PDFs -------------------

# Define the root folder that contains all PDF case reports
base_dir <- "PATH TO TOXICOLOGY DATA FOLDER"

# Find all PDF files under this directory
pdf_files <- list.files(base_dir, pattern = "\\.pdf$", recursive = TRUE, full.names = TRUE)

# Filter to include only PDFs within directories named like "2018 Data", "2023 Data", etc.
valid_pdf_files <- Filter(function(path) {
  parent_dir <- basename(dirname(path))
  grepl("^[0-9]{4} Data$", parent_dir)
}, pdf_files)

# Initialize list to store results from each PDF file
all_dfs <- list()

# Step through each file and attempt parsing
for (pdf_path in valid_pdf_files) {
  cat("Processing:", pdf_path, "\n")
  tryCatch({
    text <- extract_text(pdf_path)            # Step 1: Load raw text from PDF
    df <- parse_cases(text, pdf_path)         # Step 2: Parse that text into structured rows
    all_dfs[[length(all_dfs) + 1]] <- df      # Step 3: Append result to list
  }, error = function(e) {
    message(sprintf("  Failed to process %s: %s", pdf_path, e$message))
  })
}

# ------------------- Export Final Data -------------------

# Only export if at least one file was successfully parsed
if (length(all_dfs) > 0) {
  final_df <- bind_rows(all_dfs)
  
# ------------------- Clean Age column -------------------
  
  final_df <- final_df %>%
    mutate(
      Age = case_when(
        Age == "Unknown" ~ "Unknown",
        TRUE ~ suppressWarnings(as.character(as.integer(Age)))
      )
    ) %>%
    
    # Remove bad case...case with no data
    #To check for "bad cases" check_substance <-final_df %>% filter(`Substance Found` == "")
    filter(`Case Number` != "2025028-2750270")

  # Preview the top rows in the console
  print(head(final_df))
  
} else {
  # Inform the user if no files were successfully processed
  message("No valid toxicology PDFs found in expected 'YYYY Data' folders.")
}

# Save final result as a CSV
write.csv(final_df, "PATH TO TOXICOLOGY OUTPUT CSV", row.names = FALSE)


# ------------------- Schedule via Windows Task Scheduler (bat file method) -------------------

# Only run this block once to generate the .bat file
# Set the full path to your Rscript and your .R script

rscript_path <- file.path(R.home("bin"), "Rscript.exe")  # Auto-detects your R installation
script_path <- normalizePath("PATH TO TOXICOLOGY PARSING SCRIPT")
bat_output_path <- "PATH TO TOXICOLOGY BATCH FILE"

bat_lines <- c(
  "@echo off",
  "REM Auto-generated batch file to run parse_toxicology_data.R",
  sprintf('"%s" "%s"', rscript_path, script_path)
)

# Write the .bat file
writeLines(bat_lines, bat_output_path)

cat("Batch script written to:\n", bat_output_path, "\n")
cat("To schedule this script:\n",
    "1. Open Windows Task Scheduler.\n",
    "2. Create a new task.\n",
    "3. Trigger: Monthly on 1st at 8:00 AM\n",
    "4. Action: Run the following batch file:\n   ", bat_output_path, "\n")

# ------------------- OPTIONAL: Cancel Scheduled Task -------------------
# Run this part manually ONLY if you want to remove the scheduled task

remove_task <- FALSE  # <-- Change to TRUE to activate removal

if (remove_task) {
  task_name <- "Monthly Toxicology Parse"
  cmd <- sprintf('schtasks /Delete /TN "%s" /F', task_name)
  status <- system(cmd, intern = TRUE)
  cat("Scheduled task removal status:\n", status, "\n")
}
