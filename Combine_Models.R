################################################################################
# Combine_Models.R  (change A2 — see docs/Changes_vs_thesis.docx)
#
# Run AFTER Catboost_Model_I.R has been run twice:
#   FEATURE_SET = "full"   -> imputes Q8A in waves where it was asked (DK/NA,
#                             discouraged firms)
#   FEATURE_SET = "common" -> imputes Q8A in the waves after it was discontinued
#
# This script
#   1) merges the two imputed datasets into one final dataset, with
#      q8a_source = "observed" | "imputed_full" | "imputed_common"
#   2) builds the cross-model comparison on the holdout waves (seam check):
#      observed bracket shares vs expected shares of each model, TVD, top-bracket
#      share ratio and AUC, overall / by wave / by country. If the common model
#      is close to the full model and to the truth, the two-model dataset has no
#      artificial break at the seam; otherwise use the common model everywhere
#      for the time series.
################################################################################

library(tidyverse)
library(haven)

# ==============================================================================
# Paths: the files written by the two runs (Block 0 adds _full / _common)
# ==============================================================================
path_data_full     <- ""   # path_out_data          of the "full" run
path_data_common   <- ""   # path_out_data          of the "common" run
path_holdout_full  <- ""   # path_out_holdout_probs of the "full" run
path_holdout_common <- ""  # path_out_holdout_probs of the "common" run

path_out_combined  <- ""   # final merged dataset (.dta)
path_out_seam_csv  <- ""   # cross-model comparison table (.csv)

BIN_LEVELS <- c("1", "2", "5", "6", "4")   # same order as in Catboost_Model_I.R

# ==============================================================================
# Helpers
# ==============================================================================
auc_binary <- function(score, is_pos) {
  ok <- is.finite(score) & !is.na(is_pos)
  score <- score[ok]; is_pos <- is_pos[ok]
  n1 <- sum(is_pos); n0 <- sum(!is_pos)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  rk <- rank(score)
  (sum(rk[is_pos]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# One row per group: observed shares, expected shares of both models, distances
seam_stats <- function(d, K) {
  pf <- as.matrix(d[, paste0("pf_", 1:K)])
  pc <- as.matrix(d[, paste0("pc_", 1:K)])
  s_true <- tabulate(d$q8a_true_int, K) / nrow(d)
  s_full <- colMeans(pf)
  s_comm <- colMeans(pc)
  top    <- d$q8a_true_int == K
  tibble(
    n                     = nrow(d),
    tvd_full_vs_true      = 0.5 * sum(abs(s_full - s_true)),
    tvd_common_vs_true    = 0.5 * sum(abs(s_comm - s_true)),
    tvd_common_vs_full    = 0.5 * sum(abs(s_comm - s_full)),
    mean_bin_true         = sum((1:K) * s_true),
    mean_bin_full         = sum((1:K) * s_full),
    mean_bin_common       = sum((1:K) * s_comm),
    top_share_true        = s_true[K],
    top_ratio_full        = s_full[K] / s_true[K],
    top_ratio_common      = s_comm[K] / s_true[K],
    auc_top_full          = auc_binary(pf[, K], top),
    auc_top_common        = auc_binary(pc[, K], top),
    !!!setNames(as.list(s_true), paste0("share_true_", 1:K)),
    !!!setNames(as.list(s_full), paste0("share_full_", 1:K)),
    !!!setNames(as.list(s_comm), paste0("share_common_", 1:K))
  )
}

# ==============================================================================
# 1) Merge the two imputed datasets
# ==============================================================================
imp_cols <- c("q8a_bin", "q8a_midpoints", "q8a_imp_flag", "q8a_source")

# Stata stores missing strings as "": convert back to NA
read_imp <- function(path) {
  read_dta(path) %>%
    mutate(permid = as.character(permid),
           across(any_of(c("q8a_bin", "q8a_source")), ~ na_if(as.character(.x), "")))
}
full   <- read_imp(path_data_full)
common <- read_imp(path_data_common)

stopifnot(nrow(full) == nrow(common),
          !anyDuplicated(full[, c("permid", "wave_agg")]))

merged <- full %>%
  left_join(common %>% select(permid, wave_agg, all_of(imp_cols)) %>%
              rename_with(~ paste0(.x, "_c"), all_of(imp_cols)),
            by = c("permid", "wave_agg"))

# Observed Q8A must be identical in the two runs
obs_both <- merged$q8a_source %in% "observed" & merged$q8a_source_c %in% "observed"
stopifnot(all(merged$q8a_bin[obs_both] == merged$q8a_bin_c[obs_both]))

# A row must never be imputed by both models
both_imp <- merged$q8a_source %in% "imputed_full" & merged$q8a_source_c %in% "imputed_common"
stopifnot(!any(both_imp))

combined <- merged %>%
  mutate(
    use_common    = is.na(q8a_source) & !is.na(q8a_source_c),
    q8a_bin       = ifelse(use_common, q8a_bin_c,       q8a_bin),
    q8a_midpoints = ifelse(use_common, q8a_midpoints_c, q8a_midpoints),
    q8a_imp_flag  = ifelse(use_common, q8a_imp_flag_c,  q8a_imp_flag),
    q8a_source    = ifelse(use_common, q8a_source_c,    q8a_source)
  ) %>%
  select(-ends_with("_c"), -use_common)

cat("\n--- Final dataset: rows by Q8A source ---\n")
print(count(combined, q8a_source))
cat("\n--- Q8A source by wave ---\n")
print(combined %>% filter(!is.na(q8a_source)) %>% count(wave_agg, q8a_source) %>%
        pivot_wider(names_from = q8a_source, values_from = n, values_fill = 0), n = Inf)

if (nzchar(path_out_combined)) {
  write_dta(combined, path_out_combined)
  cat("\nSaved combined dataset:", path_out_combined, "\n")
}

# ==============================================================================
# 2) Seam check on the holdout waves (same rows, both models)
# ==============================================================================
K <- length(BIN_LEVELS)
hf <- read_dta(path_holdout_full)   %>% mutate(permid = as.character(permid))
hc <- read_dta(path_holdout_common) %>% mutate(permid = as.character(permid))
stopifnot(nrow(hf) == nrow(hc))

h <- hf %>%
  select(permid, wave_agg, d0, q8a_true_int, all_of(paste0("p_", 1:K))) %>%
  rename_with(~ sub("^p_", "pf_", .x), starts_with("p_")) %>%
  inner_join(hc %>% select(permid, wave_agg, q8a_true_c = q8a_true_int,
                           all_of(paste0("p_", 1:K))) %>%
               rename_with(~ sub("^p_", "pc_", .x), starts_with("p_")),
             by = c("permid", "wave_agg"))
stopifnot(nrow(h) == nrow(hf), all(h$q8a_true_int == h$q8a_true_c))
h <- h %>% mutate(d0 = as.character(haven::as_factor(d0)))

seam <- bind_rows(
  seam_stats(h, K) %>% mutate(scope = "overall", group = "ALL"),
  h %>% group_by(group = as.character(wave_agg)) %>%
    group_modify(~ seam_stats(.x, K)) %>% ungroup() %>% mutate(scope = "wave"),
  h %>% group_by(group = d0) %>%
    group_modify(~ seam_stats(.x, K)) %>% ungroup() %>% mutate(scope = "country")
) %>% relocate(scope, group)

cat("\n--- Seam check: holdout waves, full vs common model ---\n")
print(seam %>% filter(scope != "country") %>%
        select(scope, group, n, tvd_full_vs_true, tvd_common_vs_true, tvd_common_vs_full,
               mean_bin_true, mean_bin_full, mean_bin_common,
               top_ratio_full, top_ratio_common, auc_top_full, auc_top_common),
      width = Inf)
cat("\nBy country (averages):\n")
print(seam %>% filter(scope == "country") %>%
        summarise(across(c(tvd_full_vs_true, tvd_common_vs_true, tvd_common_vs_full), mean)))

if (nzchar(path_out_seam_csv)) {
  readr::write_csv(seam, path_out_seam_csv)
  cat("\nSaved seam check:", path_out_seam_csv, "\n")
}
