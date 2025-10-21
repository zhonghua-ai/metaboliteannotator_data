library(ellmer)
source('MetaboliteAnnotator/R/00_app_function.R')
case1_pos <- readRDS('MTBLS11733/Pos/Need_AI-assisted_data.rds')
case1_neg <- readRDS('MTBLS11733/Neg/Need_AI-assisted_data.rds')

case2_pos <- readRDS('MTBLS12636/Pos/Need_AI-assisted_data.rds')
case2_neg <- readRDS('MTBLS12636/Neg/Need_AI-assisted_data.rds')

case3_pos <- readRDS('MTBLS12764/Pos/Need_AI-assisted_data.rds')
case3_neg <- readRDS('MTBLS12764/Neg/Need_AI-assisted_data.rds')

case4_pos <- readRDS('MTBLS12997/Pos/Need_AI-assisted_data.rds')
case4_neg <- readRDS('MTBLS12997/Neg/Need_AI-assisted_data.rds')

case5_pos <- readRDS('MTBLS13039/Pos/Need_AI-assisted_data.rds')
case5_neg <- readRDS('MTBLS13039/Neg/Need_AI-assisted_data.rds')

case6_pos <- readRDS('MTBLS13105/Pos/Need_AI-assisted_data.rds')
case6_neg <- readRDS('MTBLS13105/Neg/Need_AI-assisted_data.rds')

case_all <- c(case1_pos, case1_neg,
                  case2_pos, case2_neg,
                  case3_pos, case3_neg,
                  case4_pos, case4_neg,
                  case5_pos, case5_neg,
                  case6_pos, case6_neg)

prompt_self <- "You are an expert in “compound name matching/deduplication.” Given a target compound X and a candidate set Group A (separated by ||), determine whether X represents the same compound as any item in Group A. If there is a match, output only the exact original name from Group A (just 1 item); if there is no match, output FALSE. No explanations, punctuation, quotation marks, or code blocks are allowed.

        1. Input specifications and preprocessing (for comparison only; the output must preserve the original candidate)
        
        Splitting & cleaning: Split Group A by || → trim leading/trailing whitespace → remove zero-width characters (ZWSP/ZWNBSP/ZWJ/ZWNJ/BOM) → discard empty entries.
        
        Unicode normalization: Convert the versions of X and each candidate used for comparison to NFC; normalize all types of dashes/minus signs (–—− etc.) to -; convert full-width to half-width characters.
        
        Character equivalence table: Greek letters and their spelled-out equivalents are interchangeable (α/alpha, β/beta, …); cis/trans ↔ Z/E standardized by meaning; R/S, D/L/DL standardized.
        
        Ambiguous “D” handling:
        
        Treat as deuterium isotope only when explicit patterns appear: [dX], -dX, ^2H, U-^2H;
        D-/L- in names like D-glucose, L-lactate are treated as chiral descriptors.
        
        Acid/salt/ionization/hydrate: Normalize descriptions (retain stoichiometry); metal complexation or coordination that changes the backbone/oxidation state is considered nonequivalent.
        
        2. Category determination (PG takes precedence over lipids)
        
        Match the following patterns in order (first hit defines the category; do not downgrade afterward):
        
        Prostaglandin PG class: ^(PG[DEFI]*|TX[A-B]*|prostacyclin|thromboxane) or common variants (e.g., TXA2/TXB2, PGI2 = prostacyclin).
        
        Lipids: Headgroup/abbreviation whitelist (FA/PC/PE/PI/PS/LPC/SM/TAG/DG/Cer/HexCer/GM…) or syntax like Headgroup(carbon_count:double_bonds).
        
        Other (non-lipid).
        
        3. Equivalence rules and priority
           A. Non-lipids (relatively lenient)
        
        A1 Acid/conjugate base equivalence: -ic acid ↔ -ate.
        
        A2 Naming variants ignored: E/trans, allo/alpha, etc., but must not alter substitution position/oxidation state.
        
        A3 Chirality: When strict_chirality = FALSE, D/L/DL are equivalent; when TRUE, they must match.
        
        A4–A7: Tautomerism, solvation/hydration, ionization state, and salt forms are equivalent when strict_salt_equivalence = TRUE.
        
        A8 Isotopes: Equivalent by default; if either side has explicit isotope labeling ([dX], ^13C, U-^15N, …), they must match exactly.
        
        A10 Oxidation state/substitution position: Both must match strictly; differences render nonequivalence. Phosphate/phosphoric acid are handled under A1/A10 only if the backbone and substitution positions are unchanged.
        
        B. Lipids (strict, hierarchical)
        
        Definition of matching granularity:
        
        B0 Species-resolved: chains/positions/double-bond sites and Z/E, sn positions/linkage types (O-/P-), oxidation/hydroxyl/epoxy positions all specified.
        
        B1 Molecular-species: chain composition given but no sn; double-bond positions unknown.
        
        B2 Sum-composition: only total carbon count and unsaturation.
        
        Matching principles: Allow downgrading from finer to coarser granularity only if allow_lipid_downgrade = TRUE; otherwise only same-level matches. Any of the following differences makes them nonequivalent: headgroup type, number of chains, per-chain carbon count/unsaturation, double-bond positions/EZ, sn/linkage type (including Lyso, O-/P-), oxidation/hydroxyl/epoxy positions, and stereochemistry where required.
        
        Example: PC 34:1 ≡ PC 16:0_18:1 (B2 ↔ B1, requires allow_lipid_downgrade = TRUE); not equivalent to PE 34:1 or PC O-34:1.
        
        C. Prostaglandins (most strict)
        
        Subclass (PGE/PGD/PGF/PGI/TX) must match; α/β suffix strictly distinguished; backbone functional-group pattern must match; all oxidation/reduction/dehydroxy positions must match. Example: TXB2 ≠ TXA2; 11-dehydro-TXB2 is equivalent only to the identically named form.
        
        4. Isotopes and salt forms (unified ruling)
        
        isotope_must_match = CONDITIONAL: if explicit labeling is present, match exactly; otherwise ignore.
        
        strict_salt_equivalence = TRUE: different counterions (HCl, TFA, Na, K, Ca, NH4, …) and stoichiometries (mono-/di-sodium, etc.) are considered equivalent, provided the backbone/oxidation state/substitution positions are unchanged.
        
        5. Concurrent hits and tie-breaking
        
        If multiple candidates are equivalent:
        
        Finer granularity takes precedence (B0 > B1 > B2; PG and non-PG are not interchangeable);
        
        If granularity is the same, return the earliest item appearing in Group A.
        
        6. Output requirements (mandatory)
        
        Only two possibilities: on match → return that candidate’s original string (single line, original case/characters); on no match → FALSE.
        
        Output assertions: All must be satisfied, otherwise output FALSE:
        
        Single line, no leading/trailing whitespace, no zero-width characters, NFC;
        
        If not FALSE, its value must exactly equal one of the trimmed members from Group A;
        
        FALSE must be five ASCII uppercase letters."

api_config_openai <- list(
                    base_url = 'https://api.xxxx',
                    model = 'gpt-4o-mini',
                    api_key = 'sk-xxxx',
                    prompt = prompt_self
                )

compound_names <- names(case_all)
log_file <- "AI_identify_compound_name_%s_log.txt"
# cpd_nm <- compound_names[1]
# result <- identify_compound(cpd_nm, api_config, case1_pos, log_file)
# row_d <- c(cpd_nm,unlist(result))

# rows <- lapply(compound_names, function(cpd_nm) {
#   res <- identify_compound(cpd_nm, api_config_openai, case_all, log_file)
#   c(cpd_nm = cpd_nm, unlist(res))
# })

# result_openai <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
# names(result_openai) <- c('compound_name','Result1_openai','Result2_openai','Result3_openai')
# write.csv(result_openai,'result_openai.csv')
result_openai <- read.csv('result_openai.csv')

ai_result <- cbind(result_openai,result_gemini[,c('Result1_gemini','Result2_gemini','Result3_gemini')],result_deepseek[,c('Result1_deepseek','Result2_deepseek','Result3_deepseek')])

library(dplyr)
library(tidyr)
library(stringr)

df <- ai_result

res_cols <- grep("^Result\\d+_", names(df), value = TRUE)

df_clean <- df %>%
  mutate(
    across(
      all_of(res_cols),
      ~ {
        x <- gsub("\\n", "", .x)          
        x <- trimws(x)                   
        x <- gsub("\\s+", " ", x)        
        x <- ifelse(x == "FALSE" | x == "", NA, x)  
        x
      }
    )
  )

long <- df_clean %>%
  pivot_longer(
    cols = all_of(res_cols),
    names_to = c("run", "model"),
    names_pattern = "Result(\\d+)_(.+)",
    values_to = "prediction"
  ) %>%
  mutate(run = as.integer(run))

per_model <- long %>%
  group_by(compound_name, model) %>%
  summarise(
    n_runs      = sum(!is.na(prediction)),
    unique_preds= n_distinct(prediction, na.rm = TRUE),
    modal_pred  = if (all(is.na(prediction))) NA_character_
    else names(sort(table(prediction), decreasing = TRUE))[1],
    modal_frac  = if (n_runs == 0) NA_real_
    else max(prop.table(table(prediction))),
    .groups = "drop"
  )

per_model_modal <- long |> 
  group_by(compound_name, model) |> 
  summarise(
    modal_pred = if (all(is.na(prediction))) NA_character_
    else names(sort(table(prediction), decreasing = TRUE))[1],
    .groups = "drop"
  )

non_false_by_model <- per_model_modal %>%
  group_by(model) %>%
  summarise(
    total_compounds = n(),
    non_false_n     = sum(!is.na(modal_pred)),
    non_false_rate  = non_false_n / total_compounds
  ) %>%
  arrange(desc(non_false_n))

non_false_by_model

model_stability <- per_model %>%
  group_by(model) %>%
  summarise(
    mean_modal_frac = mean(modal_frac, na.rm = TRUE),
    median_modal_frac = median(modal_frac, na.rm = TRUE),
    complete_agree_rate = mean(modal_frac == 1, na.rm = TRUE),  
    any_hit_rate = mean(n_runs > 0, na.rm = TRUE),              
    .groups = "drop"
  )

model_stability

overall <- long %>%
  group_by(compound_name) %>%
  summarise(
    n_non_na = sum(!is.na(prediction)),
    global_mode = if (all(is.na(prediction))) NA_character_
    else names(sort(table(prediction), decreasing = TRUE))[1],
    global_mode_frac = if (n_non_na == 0) NA_real_
    else max(prop.table(table(prediction))),
    .groups = "drop"
  )

cross_model <- per_model %>%
  select(compound_name, model, modal_pred) %>%
  filter(!is.na(modal_pred)) %>%
  group_by(compound_name) %>%
  summarise(
    n_models_reporting = n(),
    # 三个模型的众数是否完全一致
    all_models_agree = (n_distinct(modal_pred) == 1),
    .groups = "drop"
  )

# 汇总指标
cross_summary <- cross_model %>%
  summarise(
    all_models_agree_rate = mean(all_models_agree),
    avg_models_reporting  = mean(n_models_reporting)
  )

cross_summary


library(dplyr)
library(tidyr)
library(ggplot2)

# 假设已有 per_model: compound_name, model, modal_pred
wide <- per_model %>%
  select(compound_name, model, modal_pred) %>%
  pivot_wider(names_from = model, values_from = modal_pred)

buckets <- wide %>%
  mutate(
    tri_agree = !is.na(openai) & openai == gemini & gemini == deepseek,
    pair_agree = !tri_agree & (
      (!is.na(openai) & !is.na(gemini)   & openai == gemini) |
        (!is.na(openai) & !is.na(deepseek) & openai == deepseek) |
        (!is.na(gemini) & !is.na(deepseek) & gemini == deepseek)
    ),
    bucket = case_when(
      tri_agree  ~ "All three agree",
      pair_agree ~ "Two agree (one disagrees)",
      TRUE       ~ "No consensus / missing"
    )
  ) %>%
  count(bucket, name = "n") %>%
  mutate(
    prop = n / sum(n),
    # fix legend order: All three -> Two agree -> No consensus
    bucket = factor(bucket, levels = c("All three agree",
                                       "Two agree (one disagrees)",
                                       "No consensus / missing")),
    label = percent(prop, accuracy = 0.1)
  )

buckets
# 画饼图（或堆叠条形图）
ggplot(buckets, aes(x = "", y = prop, fill = bucket)) +
  geom_col(width = 1) +
  coord_polar(theta = "y") +
  labs(x = NULL, y = NULL, fill = NULL, title = "Model Consensus Distribution布") +
  theme(axis.text = element_blank(),
        axis.ticks = element_blank(),
        panel.grid = element_blank())
p_pie <- ggplot(buckets, aes(x = "", y = prop, fill = bucket)) +
  geom_col(width = 1) +
  coord_polar(theta = "y") +
  geom_text(aes(label = label),
            position = position_stack(vjust = 0.5), size = 4) +
  labs(
    title = "Model Consensus Distribution",
    x = NULL, y = NULL, fill = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    plot.title = element_text(face = "bold")
  )
p_pie

library(dplyr)
library(ggplot2)

# 计算每模型完全一致率和 Wilson CI
wilson_ci <- function(p, n, z = 1.96) {
  denom  <- 1 + z^2/n
  center <- (p + z^2/(2*n)) / denom
  half   <- (z * sqrt(p*(1-p)/n + z^2/(4*n^2))) / denom
  c(lower = center - half, upper = center + half)
}

agree_df <- per_model %>%
  group_by(model) %>%
  summarise(
    n = n(),
    p = mean(modal_frac == 1, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  rowwise() %>%
  mutate(ci = list(wilson_ci(p, n))) %>%
  tidyr::unnest_wider(ci) %>%
  mutate(
    lower_err = p - lower,
    upper_err = upper - p
  )

p_agree <- ggplot(agree_df, aes(x = model, y = p)) +
  geom_col(width = 0.6) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.15) +
  geom_text(aes(label = sprintf("%.1f%%", 100*p)), vjust = -0.6, size = 3.5) +
  labs(title = "Complete agreement rate (3/3 identical) with 95% CI",
       x = "Model", y = "Rate") +
  ggthemes::theme_base(base_size = 12) +
  coord_cartesian(ylim = c(0, 1.05))
p_agree



