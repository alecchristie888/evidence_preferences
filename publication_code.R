## PACKAGES --------------------------------------------------------------

library(dplyr)
library(tidyr)
library(stringr)
library(readxl)
library(survival)
library(emmeans)
library(ggplot2)
library(broom)
library(readr)
library(gtsummary)

## READ DCE DESIGN AND RESPONSES -----------------------------------------

design_raw  <- read_excel("blocknewupdates1.xlsx")
responses <- read.csv("dce_clean_real_wide_no_nas.csv")

# Rename design columns to meaningful names
design <- design_raw %>%
  rename(
    card    = card,
    BLOCK   = BLOCK,
    alt     = alt,
    Source   = X1,
    Type     = X2,
    Timespan = X3,
    Habitat  = X4,
    Taxon    = X5,
    Recency  = X6
  )

## WIDE -> LONG: TWO ALTERNATIVES PER CHOICE SET ---------------------

dflong <- responses %>%
  pivot_longer(cols = paste0("q", 1:12),
               names_to = "qs",
               values_to = "choice")

dflong <- dflong %>%
  mutate(`1` = case_when(choice == 1 ~ 1),
         `2` = case_when(choice == 2 ~ 1)) %>%
  replace(is.na(.), 0)

dflong2 <- dflong %>%
  pivot_longer(cols = c("1", "2"),
               names_to = "res")

colnames(dflong2) <- c("ID", "BLOCK", "card", "chosen_alt", "alt", "chosen")

dflong2$alt  <- as.numeric(dflong2$alt)
dflong2$card <- str_replace(dflong2$card, "q", "")
dflong2$card <- as.numeric(dflong2$card)

## MERGE WITH DESIGN --------------------------------------------------
long_data <- dflong2 %>%
  left_join(design, by = c("BLOCK", "card", "alt"))

long_data$stratum <- interaction(long_data$ID, long_data$card)

## BASIC CHECKS -------------------------------------------------------

# Respondents, choice sets, alternatives
n_resp <- length(unique(long_data$ID))
length(unique(long_data$card))   # should be 12
length(unique(long_data$alt))    # should be 2

# Expected vs actual rows: 2 alts × 12 sets × n_resp
n_rows_expected <- n_resp * 12 * 2
cat("Expected rows:", n_rows_expected, "\n")
cat("Actual rows:  ", nrow(long_data), "\n")

# Exactly two alts per respondent × card
long_data %>%
  count(ID, card) %>%
  filter(n != 2)                  # should be empty

# Exactly one chosen alternative per set
long_data %>%
  group_by(ID, card) %>%
  summarise(n_chosen = sum(chosen), .groups = "drop") %>%
  filter(n_chosen != 1)           # should be empty

# No duplicate rows
long_data %>%
  count(ID, BLOCK, card, alt) %>%
  filter(n > 1)                   # should be empty

# Binary chosen variable
table(long_data$chosen)

## FACTOR CODING AND STRATUM -----------------------------------------

long_data <- long_data %>%
  mutate(
    chosen   = as.numeric(chosen),
    Source   = factor(Source,
                      levels = c("Academic Research Institute",
                                 "Government Organisation",
                                 "International NGO",
                                 "Ecological Consultancy",
                                 "Local/National NGO")),
    Type     = factor(Type,
                      levels = c("Published Evidence Review",
                                 "Published Scientific Study",
                                 "Unpublished Report",
                                 "Expert Opinion")),
    Timespan = factor(Timespan,
                      levels = c("Multiple years",
                                 "Months-Year",
                                 "Days-Weeks")),
    Habitat  = factor(Habitat,
                      levels = c("Same habitat",
                                 "Similar habitat",
                                 "Dissimilar habitat")),
    Taxon    = factor(Taxon,
                      levels = c("An eagle/raptor species",
                                 "A species of gull",
                                 "A species of bat")),
    Recency  = factor(Recency,
                      levels = c("<3 years ago",
                                 "3-10 years ago",
                                 ">10 years ago")),
    stratum  = interaction(ID, card, drop = TRUE)  # respondent × choice set
  )

## CONDITIONAL LOGIT MODEL -------------------------------------------

clogout1 <- clogit(
  chosen ~ Source + Type + Timespan + Habitat + Taxon + Recency +
    strata(stratum),
  data = long_data
)

summary(clogout1)

# log-likelihood of the null (equal-choice) model
# For each stratum, if there are k alternatives and exactly 1 chosen,
# the null model probability is 1/k, so log L_null = sum(-log(k_s))
tab_k <- table(long_data$stratum)           # number of rows per stratum
# keep only strata that actually contribute (at least one chosen == 1)
use_strata <- names(tab_k)[tab_k > 0]
k_vec <- as.numeric(tab_k[use_strata])
ll_null <- -sum(log(k_vec))
ll_full <- as.numeric(logLik(clogout1))
R2_mcfadden <- 1 - (ll_full / ll_null)
R2_mcfadden


## PAIRWISE COMPARISONS -----------------------------------

attr_cols <- c("Source", "Type", "Timespan",
               "Habitat", "Taxon", "Recency")

emm_pairwise <- function(var, nuisance_vars) {
  em <- emmeans(clogout1, reformulate(var), nuisance = nuisance_vars)
  pairs(em)
}

pairs_source  <- emm_pairwise("Source",
                              c("Type","Timespan","Habitat","Taxon","Recency"))
pairs_type    <- emm_pairwise("Type",
                              c("Source","Timespan","Habitat","Taxon","Recency"))
pairs_time    <- emm_pairwise("Timespan",
                              c("Source","Type","Habitat","Taxon","Recency"))
pairs_hab     <- emm_pairwise("Habitat",
                              c("Source","Type","Timespan","Taxon","Recency"))
pairs_taxon   <- emm_pairwise("Taxon",
                              c("Source","Type","Timespan","Habitat","Recency"))
pairs_recency <- emm_pairwise("Recency",
                              c("Source","Type","Timespan","Habitat","Taxon"))

pairs_source
pairs_type
pairs_time
pairs_hab
pairs_taxon
pairs_recency


## MAIN MODEL SUMMARY TABLE ------------------------------------------

# Tidy coefficients on OR scale
model_tidy_or <- tidy(clogout1, exponentiate = TRUE, conf.int = TRUE) %>%
  mutate(
    term_clean = case_when(
      term == "SourceGovernment Organisation"   ~ "Source: Government organisation",
      term == "SourceInternational NGO"         ~ "Source: International NGO",
      term == "SourceEcological Consultancy"    ~ "Source: Ecological consultancy",
      term == "SourceLocal/National NGO"        ~ "Source: Local/national NGO",
      term == "TypePublished Scientific Study"  ~ "Type: Published scientific study",
      term == "TypeUnpublished Report"          ~ "Type: Unpublished report",
      term == "TypeExpert Opinion"              ~ "Type: Expert opinion",
      term == "TimespanMonths-Year"             ~ "Timespan: Months–year",
      term == "TimespanDays-Weeks"             ~ "Timespan: Days–weeks",
      term == "HabitatSimilar habitat"          ~ "Habitat: Similar habitat",
      term == "HabitatDissimilar habitat"       ~ "Habitat: Dissimilar habitat",
      term == "TaxonA species of gull"          ~ "Species: Gull",
      term == "TaxonA species of bat"           ~ "Species: Bat",
      term == "Recency3-10 years ago"           ~ "Recency: 3–10 years ago",
      term == "Recency>10 years ago"           ~ "Recency: >10 years ago",
      TRUE                                      ~ term
    ),
    attribute = case_when(
      grepl("^Source", term)   ~ "Evidence source",
      grepl("^Type", term)     ~ "Evidence type",
      grepl("^Timespan", term) ~ "Timespan",
      grepl("^Habitat", term)  ~ "Habitat similarity",
      grepl("^Taxon", term)    ~ "Species relatedness",
      grepl("^Recency", term)  ~ "Recency",
      TRUE                     ~ "Other"
    )
  ) %>%
  select(
    term,
    attribute,
    level = term_clean,
    OR = estimate,
    SE_OR = std.error,       # SE on log scale
    CI_lower = conf.low,
    CI_upper = conf.high,
    p_value = p.value
  )

# Get log-odds separately (no exponentiation)
model_tidy_log <- tidy(clogout1, exponentiate = FALSE, conf.int = FALSE) %>%
  select(term, log_odds = estimate)

# Join log-odds into the OR table
model_tidy <- model_tidy_or %>%
  left_join(model_tidy_log, by = "term") %>%
  select(
    attribute,
    level,
    log_odds,
    OR,
    CI_lower,
    CI_upper,
    p_value
  )

# Model-level fit table
model_overall <- tibble(
  logLik        = as.numeric(logLik(clogout1)),
  df            = attr(logLik(clogout1), "df"),
  LR_chisq      = 511.1,
  LR_df         = 15,
  LR_p          = "<0.001",
  concordance   = 0.858,
  concordance_se = 0.018
)


model_tidy <- model_tidy %>%
  mutate(
    level = dplyr::recode(level,
                          "Source1"    = "Government organisation",
                          "Source2"    = "International NGO",
                          "Source3"    = "Ecological consultancy",
                          "Source4"    = "Local/national NGO",
                          "Type1"      = "Published scientific study",
                          "Type2"      = "Unpublished report",
                          "Type3"      = "Expert opinion",
                          "Timespan1"  = "Months–year",
                          "Timespan2"  = "Days–weeks",
                          "Habitat1"   = "Similar habitat",
                          "Habitat2"   = "Dissimilar habitat",
                          "Taxon1"     = "Gull",
                          "Taxon2"     = "Bat",
                          "Recency1"   = "3–10 years ago",
                          "Recency2"   = ">10 years ago"
    )
  )
#write_csv(model_tidy,   "SI_table_main_model_coefficients.csv")
#write_csv(model_overall,"SI_table_main_model_fit.csv")

## EMMs AND PAIRWISE CONTRASTS ---------------------------------------

# Convert each pairs object to a data frame with an attribute label
# Helper that returns a data frame with CIs
pairs_with_ci <- function(pairs_obj, attribute_label) {
  summary(pairs_obj, infer = c(TRUE, TRUE)) %>%   # CIs + tests
    as.data.frame() %>%
    mutate(attribute = attribute_label)
}

pairs_source_df  <- pairs_with_ci(pairs_source,  "Evidence source")
pairs_type_df    <- pairs_with_ci(pairs_type,    "Evidence type")
pairs_time_df    <- pairs_with_ci(pairs_time,    "Timespan")
pairs_hab_df     <- pairs_with_ci(pairs_hab,     "Habitat similarity")
pairs_taxon_df   <- pairs_with_ci(pairs_taxon,   "Species relatedness")
pairs_recency_df <- pairs_with_ci(pairs_recency, "Recency")


# Bind all contrasts into one table
pairs_all <- bind_rows(
  pairs_source_df,
  pairs_type_df,
  pairs_time_df,
  pairs_hab_df,
  pairs_taxon_df,
  pairs_recency_df
) %>%
  select(
    attribute,
    contrast,       # e.g. "Government Organisation - Academic Research Institute"
    estimate,       # difference on log-odds scale
    SE,
    df,
    z_ratio = z.ratio,
    p_value = p.value,
    lower_CI = asymp.LCL,
    upper_CI = asymp.UCL
  )

# relabel levels inside contrast strings for nicer output
pairs_all <- pairs_all %>%
  mutate(
    contrast = contrast %>%
      gsub("Academic Research Institute", "Academic research institute", .) %>%
      gsub("Government Organisation", "Government organisation", .) %>%
      gsub("International NGO", "International NGO", .) %>%
      gsub("Ecological Consultancy", "Ecological consultancy", .) %>%
      gsub("Local/National NGO", "Local/national NGO", .) %>%
      gsub("Published Evidence Review", "Published evidence review", .) %>%
      gsub("Published Scientific Study", "Published scientific study", .) %>%
      gsub("Unpublished Report", "Unpublished report", .) %>%
      gsub("Expert Opinion", "Expert opinion", .) %>%
      gsub("Multiple years", "Multiple years", .) %>%
      gsub("Months-Year", "Months–year", .) %>%
      gsub("Days-Weeks", "Days–weeks", .) %>%
      gsub("Same habitat", "Same habitat", .) %>%
      gsub("Similar habitat", "Similar habitat", .) %>%
      gsub("Dissimilar habitat", "Dissimilar habitat", .) %>%
      gsub("An eagle/raptor species", "Eagle/raptor", .) %>%
      gsub("A species of gull", "Gull", .) %>%
      gsub("A species of bat", "Bat", .) %>%
      gsub("<3 years ago", "<3 years ago", .) %>%
      gsub("3-10 years ago", "3–10 years ago", .) %>%
      gsub(">10 years ago", ">10 years ago", .)
  )

#write_csv(pairs_all, "SI_table_emmeans_pairwise_contrasts.csv")

## COEFFICIENTS AND RELATIVE IMPORTANCE ------------------------------

coefs <- coef(clogout1)
se    <- summary(clogout1)$coefficients[, "se(coef)"]

coef_df <- data.frame(
  term = names(coefs),
  coef = as.numeric(coefs),
  se   = as.numeric(se)
) %>%
  mutate(
    lower = coef - 1.96 * se,
    upper = coef + 1.96 * se,
    variable = stringr::str_extract(term, "^[A-Z][a-z]+"),
    category = stringr::str_remove(term, "^[A-Z][a-z]+")
  )

# Plotting order
ref_levels <- data.frame(
  variable = c("Source","Type","Timespan","Habitat","Taxon","Recency"),
  ref_label = c(
    "Ref: Academic Research Institute",
    "Ref: Published Evidence Review",
    "Ref: Multiple years",
    "Ref: Same habitat",
    "Ref: Eagle/raptor species",
    "Ref: <3 years ago"
  )
)

#Plot in order of relative importance (see below)
desired_order <- c("Taxon", "Type", "Habitat",
                   "Timespan", "Recency", "Source")

coef_df$variable <- factor(coef_df$variable, levels = desired_order)
ref_levels$variable <- factor(ref_levels$variable, levels = desired_order)

coef_df_ordered <- coef_df %>%
  group_by(variable) %>%
  mutate(category = reorder(category, -coef)) %>%
  ungroup()

ggplot(coef_df_ordered, aes(x = category, y = coef)) +
  geom_col(fill = "steelblue") +
  geom_errorbar(aes(ymin = lower, ymax = upper),
                width = 0.2, colour = "black") +
  facet_wrap(~ variable, scales = "free_x", ncol = 3) +
  geom_text(data = ref_levels,
            aes(x = -Inf, y = max(coef_df$upper) + 0.2,
                label = ref_label),
            hjust = -0.05, vjust = 0, size = 3.2,
            inherit.aes = FALSE) +
  xlab("Attribute level") +
  ylab("Log-odds coefficient") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.title = element_text(size=13),
    strip.text = element_text(size=13),
    plot.title  = element_text(hjust = 0.5)
  )

#ggsave("Figure 3.png",  height=9, width=10, dpi=600)

# Relative importance, derived from model
coef_importance <- coef_df %>%
  mutate(
    attribute = dplyr::recode(variable,
                              Source   = "Evidence Source",
                              Type     = "Evidence Type",
                              Timespan = "Timespan",
                              Habitat  = "Habitat Similarity",
                              Taxon    = "Species Relatedness",
                              Recency  = "Recency")
  ) %>%
  select(attribute, category, estimate = coef)

ref_levels <- data.frame(
  attribute = c("Evidence Source","Evidence Type","Timespan",
                "Habitat Similarity","Species Relatedness","Recency"),
  category  = c("Academic Research Institute",
                "Published Evidence Review",
                "Multiple years",
                "Same habitat",
                "An eagle/raptor species",
                "<3 years ago"),
  estimate  = 0
)

coefs_full <- bind_rows(coef_importance, ref_levels)

attr_ranges <- coefs_full %>%
  group_by(attribute) %>%
  summarise(
    min_coef = min(estimate),
    max_coef = max(estimate),
    range    = max_coef - min_coef,
    .groups  = "drop"
  ) %>%
  mutate(
    importance = 100 * range / sum(range)
  )

# ggplot(attr_ranges,
#        aes(x = reorder(attribute, -importance), y = importance)) +
#   geom_col(fill = "skyblue") +
#   labs(y = "Relative importance (%)", x = "Attribute") +
#   theme_minimal()

########### DEMOGRAPHICS

# Demographic table (gtsummary)
# Read Sheet 2 for categorical join & merge on ID
cat_data <- read_excel("demographicreal1.xlsx", sheet = 2)
data1 <- read_excel("demographicreal1.xlsx", sheet = 1)
# Merge the two based on a common column (e.g., "ID")
data_merged <- left_join(data1, cat_data, by = "ID")

# Factor labels
data_new <- data_merged %>%
  mutate(
    Age = factor(Age, levels = c(1, 2, 3, 4,5, 6),
                 labels = c("18–25", "26–34", "35–44", "45-54", "55-64", "65 or over")),
    Organisation = factor(Organisation, levels = c(1, 2, 3,4,5,6,7,8),
                          labels = c("Local or National NGO", "Local or National Government Organisation", "International Governmental Organisation (IGO)", "International Non-Governmental Organisation", "Academia", "Consultancy", "Business (other than consultancy)", "Other (e.g Retired, Academia and Consultancy, Interorganisational Collaboration)")),
    Years = factor(Years, levels = c(1, 2, 3, 4, 5),
                   labels = c("Less than 1 year", "1–3 years", "4–6 years","7–10 years", "More than 10 years")),
    Frequency = factor(Frequency, levels = c(1, 2, 3, 4, 5),
                       labels = c("Never","Rarely", "Sometimes", "Often", "Always")))


# Residence cleaning
data_clean <- data_new %>%
  mutate(
    Residence = as.character(Residence),
    Residence_raw = str_to_lower(str_trim(Residence)),
    
    Residence_clean = case_when(
      # United Kingdom — check this first to catch combinations like "england, united kingdom"
      str_detect(Residence_raw, regex("^(england|scotland|wales|northern ireland|uk|united kingdom|united kingdon)(,\\s*(england|scotland|wales|northern ireland|uk|united kingdom|united kingdon))*$", ignore_case = TRUE)) ~ "United Kingdom",
      
      # Multiple regions; (keep my ranges)
      str_count(Residence_raw, ",") >= 1 ~ "Multiple Regions (range: Spain, Poland, Philippines, Kenya, Indonesia)",
      str_detect(Residence_raw, " and |/|philippines.*kenya|kenya.*philippines") ~ "Multiple Regions (range: Spain, Poland, Philippines, Kenya, Indonesia)",
      str_detect(Residence_raw, "indonesia.*uk|uk.*indonesia") ~ "Multiple Regions (range: Spain, Poland, Philippines, Kenya, Indonesia)",
      str_detect(Residence_raw, "poland.*uk|uk.*poland") ~ "Multiple Regions (range: Spain, Poland, Philippines, Kenya, Indonesia)",
      str_detect(Residence_raw, "spain.*uk|uk.*spain") ~ "Multiple Regions (range: Spain, Poland, Philippines, Kenya, Indonesia)",
      
      # United States
      str_detect(Residence_raw, "united states|\\bus\\b|\\busa\\b|chicago|dallas") ~ "United States",
      
      # Other countries
      str_detect(Residence_raw, "canada") ~ "Canada",
      str_detect(Residence_raw, "poland") ~ "Poland",
      str_detect(Residence_raw, "indonesia") ~ "Indonesia",
      str_detect(Residence_raw, "united arab emirates|uae") ~ "United Arab Emirates",
      str_detect(Residence_raw, "uganda") ~ "Uganda",
      str_detect(Residence_raw, "australia") ~ "Australia",
      
      TRUE ~ "Other / Unclear"
    )
  )

# Summary table (gtsummary)
summary_table <- data_clean %>%
  select(Age, Organisation, Years, Frequency, Residence_clean) %>%
  rename(Residence = Residence_clean) %>%
  tbl_summary(
    label = list(
      Years ~ "Years of Professional Conservation Experience", 
      Frequency ~ "Frequency of Evidence Use") 
  )%>%
  bold_labels() %>%
  italicize_levels()

# # Print and save the summary table
summary_table
tbl <- summary_table %>% as_gt()
#tbl |> gtsave("tab_1.docx")

