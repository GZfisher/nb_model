# Load necessary libraries
library(tidyverse)
library(lubridate)
library(MASS)            # for negative binomial regression
library(broom)           # for tidy regression output

set.seed(42)             # for reproducibility

# Parameters
n_subjects <- 400        # number of subjects
prob_ICE <- 0.2          # probability a subject experiences ICE
prob_event <- 0.6        # probability of having an exacerbation

# Treatment group assignment
ICE_dates <- as_date("2023-01-01") + sample(120:180, n_subjects, replace = TRUE)

subjects <- tibble(
  subject_id = 1:n_subjects,
  treatment = sample(c("BDA MDI", "AS MDI"), n_subjects, replace = TRUE),
  randomization_date = as_date("2023-01-01") + sample(0:30, n_subjects, TRUE),
  ICE_flag = runif(n_subjects) < prob_ICE,
  ICE_date = ICE_dates
)
subjects[!subjects$ICE_flag, "ICE_date"] = NA

lambda_BDA <- 1.0   # 年化加重率低
lambda_AS  <- 1.5   # 年化加重率高

# Function to generate exacerbation events for a subject
generate_exac_events <- function(subject_row) {
  lambda <- if(subject_row$treatment == "BDA MDI") lambda_BDA else lambda_AS
  exac_count <- rpois(1, lambda)
  if(runif(1) > prob_event) exac_count <- 0
  
  if(exac_count == 0) return(NULL)
  
  # Event starts and ends within follow-up
  start_dates <- sort(subject_row$randomization_date + sample(10:110, exac_count, replace = FALSE))
  durations <- sample(2:14, exac_count, replace = TRUE)
  end_dates <- start_dates + durations - 1
  
  tibble(
    subject_id = subject_row$subject_id,
    event_num = 1:exac_count,
    start_date = start_dates,
    end_date = end_dates
  )
}

# Generate events for each subject
event_list <- subjects %>% 
  rowwise() %>% 
  do(events = generate_exac_events(.)) %>% 
  unnest(events)

# Merge with subject data
event_data <- left_join(event_list, subjects, by = "subject_id")

# Example dummy dataset
event_data %>% head(6)