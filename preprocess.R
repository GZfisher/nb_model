source("dummy.R")

# Set study end as "2023-07-01"
study_end <- as_date("2023-07-01")

# Calculate follow-up per subject
subjects <- subjects %>%
  mutate(
    end_of_period = coalesce(ICE_date, study_end),
    followup_days = as.integer(end_of_period - randomization_date + 1)
  )

# Time "not at risk" for each event
event_data <- event_data %>%
  mutate(
    event_window_end = pmin(end_date + 7, coalesce(ICE_date, study_end), na.rm = TRUE),
    not_at_risk_days = as.integer(event_window_end - start_date + 1)
  )

# Aggregate subject-level event counts and time not at risk
subject_events <- event_data %>%
  arrange(subject_id, start_date) %>%
  group_by(subject_id) %>%
  # 用自定义方式分组
  do({
    df <- .
    # 初始化结果
    merged_events <- list()
    if(nrow(df) == 0) return(tibble(n_events = 0, total_not_at_risk_days = 0))
    
    # 第一个事件一定被计数
    group_start <- df$start_date[1]
    group_end   <- df$end_date[1]
    group_not_risk <- df$not_at_risk_days[1]
    
    n_events <- 1
    total_not_at_risk_days <- group_not_risk
    
    if (nrow(df) >= 2) {
      for(i in 2:nrow(df)){
        # 计算本事件与上一个事件group的间隔
        gap <- as.numeric(df$start_date[i] - group_end)
        if(gap > 7){
          # 新事件
          n_events <- n_events + 1
          total_not_at_risk_days <- total_not_at_risk_days + df$not_at_risk_days[i]
          group_start <- df$start_date[i]
          group_end   <- df$end_date[i]
          group_not_risk <- df$not_at_risk_days[i]
        }else{
          # 属于同一组事件、合并not at risk时间和结束日期
          group_end <- max(group_end, df$end_date[i])
          total_not_at_risk_days <- total_not_at_risk_days + df$not_at_risk_days[i]
        }
      }
    }
    tibble(n_events = n_events, total_not_at_risk_days = total_not_at_risk_days)
  }) %>%
  ungroup()

# Merge back with subjects
aaer <- subjects %>%
  left_join(subject_events, by = "subject_id") %>%
  mutate(
    n_events = replace_na(n_events, 0),
    total_not_at_risk_days = replace_na(total_not_at_risk_days, 0),
    time_at_risk = followup_days - total_not_at_risk_days
  )

# Final tabulation
aaer %>% dplyr::select(subject_id, treatment, n_events, followup_days, time_at_risk) %>% head()

set.seed(42)
# Simulate stratification factor (not present in dummy, so we'll fake it)
aaer$strata <- sample(c("1", ">1"), n_subjects, TRUE)
aaer$treatment <- relevel(as.factor(aaer$treatment), ref = "AS MDI")

# Summarize for AAER calculation
summary_aaer <- aaer %>%
  group_by(treatment) %>%
  summarise(
    total_events = sum(n_events),
    total_time_at_risk = sum(time_at_risk) / 365.25,   # convert days to years
    aaer = total_events / sum(time_at_risk) * 365.25,
    n_subjects = n()
  )

summary_aaer
