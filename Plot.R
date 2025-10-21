library(tidyverse)
library(scales)

df <- tribble(
  ~MTBLS_ID, ~Metaboanalyst_Positive_Mode, ~MetaboliteAnnotator_Positive_Mode, ~Total_Positive_Mode,
  ~Metaboanalyst_Negative_Mode, ~MetaboliteAnnotator_Negative_Mode, ~Total_Negative_Mode, ~metaboliteIDmapping_Positive_Mode, ~metaboliteIDmapping_Negative_Mode,
  12764, 446,  777,  870, 341, 488, 582,221,143,
  13105, 913,  977,  988, 640, 691, 694,351,212,
  13039, 368,  366,  373, 206, 208, 208,147,122,
  11733, 203,  335,  414, 115, 186, 233,108,44,
  12636, 157,  222,  223, 280, 382, 384,7,14,
  12997, 860, 1344, 1446, 240, 389, 409,394,90
)

tool_palette <- c(
  "MetaboAnalyst" = "#eb7369",
  "MetaboliteIDmapping" = "#9db7a5",
  "MetaboliteAnnotator" = "#1cb4b8"
)

long_counts <- df %>%
  transmute(
    MTBLS_ID = factor(MTBLS_ID),
    Positive_MetaboAnalyst  = Metaboanalyst_Positive_Mode,
    Positive_MetaboliteAnnotator= MetaboliteAnnotator_Positive_Mode,
    Positive_MetaboliteIDmapping = metaboliteIDmapping_Positive_Mode,
    Negative_MetaboAnalyst  = Metaboanalyst_Negative_Mode,
    Negative_MetaboliteAnnotator= MetaboliteAnnotator_Negative_Mode,
    Negative_MetaboliteIDmapping = metaboliteIDmapping_Negative_Mode
  ) %>%
  pivot_longer(
    -MTBLS_ID,
    names_to = c("Mode","Tool"),
    names_sep = "_",
    values_to = "Count"
  ) %>%
  mutate(
    Mode = factor(Mode, levels = c("Positive","Negative")),
    Tool = factor(Tool, levels = c("MetaboAnalyst","MetaboliteIDmapping","MetaboliteAnnotator"))
  )

totals <- df %>%
  transmute(
    MTBLS_ID = factor(MTBLS_ID),
    Positive = Total_Positive_Mode,
    Negative = Total_Negative_Mode
  ) %>%
  pivot_longer(
    -MTBLS_ID,
    names_to = "Mode",
    values_to = "Total"
  ) %>%
  mutate(Mode = factor(Mode, levels = c("Positive","Negative")))

cover <- long_counts %>%
  left_join(totals, by = c("MTBLS_ID","Mode")) %>%
  mutate(Coverage = Count / pmax(Total, 1)) %>%
  rowwise() %>%
  mutate(
    conf = list(if (Total > 0) prop.test(Count, Total, correct = FALSE)$conf.int else c(NA_real_, NA_real_)),
    Coverage_low = conf[[1]],
    Coverage_high = conf[[2]]
  ) %>%
  ungroup() %>%
  mutate(
    Coverage_low = pmax(Coverage_low, 0),
    Coverage_high = pmin(Coverage_high, 1)
  ) %>%
  select(-conf)

p_cover <- ggplot(cover, aes(x = reorder(MTBLS_ID, -Total), y = Coverage, fill = Tool)) +
  geom_col(position = position_dodge(width = 0.9), width = 0.65) +
  geom_errorbar(aes(ymin = Coverage_low, ymax = Coverage_high),
                position = position_dodge(width = 0.9), width = 0.25, linewidth = 0.4) +
  geom_text(aes(label = percent(Coverage, accuracy = 0.1)),
            position = position_dodge(width = 0.9), vjust = -0.25, size = 3) +
  facet_wrap(~ Mode, ncol = 1) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1.05)) +
  scale_fill_manual(values = tool_palette) +
  labs(
    title = "MetaboAnalyst vs MetaboliteIDmapping vs MetaboliteAnnotator",
    x = "MTBLS Dataset",
    y = "Cover Rate(%)",
    fill = "Tool"
  ) +
  ggthemes::theme_clean() +
  theme(
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold"),
    legend.position = 'top'
  )

print(p_cover)

coverage_summary <- cover %>%
  mutate(
    Coverage_pct = percent(Coverage, accuracy = 0.1),
    CI_low_pct = percent(Coverage_low, accuracy = 0.1),
    CI_high_pct = percent(Coverage_high, accuracy = 0.1)
  ) %>%
  select(MTBLS_ID, Mode, Tool, Coverage_pct, CI_low_pct, CI_high_pct) %>%
  arrange(MTBLS_ID, Mode, Tool)

print(coverage_summary)

pairwise_tests <- cover %>%
  select(MTBLS_ID, Mode, Tool, Count, Total) %>%
  group_by(MTBLS_ID, Mode) %>%
  group_modify(~{
    rows <- .x
    if (nrow(rows) < 2) {
      return(tibble())
    }
    combos <- combn(nrow(rows), 2)
    map_dfr(seq_len(ncol(combos)), function(i) {
      idx <- combos[, i]
      tool_pair <- rows[idx, ]
      test <- prop.test(x = tool_pair$Count, n = tool_pair$Total, correct = FALSE)
      tibble(
        Tool_A = tool_pair$Tool[1],
        Tool_B = tool_pair$Tool[2],
        Proportion_A = tool_pair$Count[1] / tool_pair$Total[1],
        Proportion_B = tool_pair$Count[2] / tool_pair$Total[2],
        Difference = Proportion_A - Proportion_B,
        Difference_CI_low = test$conf.int[1],
        Difference_CI_high = test$conf.int[2],
        p_value = test$p.value
      )
    }) %>%
      mutate(p_value_adj = p.adjust(p_value, method = "BH"))
  }) %>%
  ungroup()

pairwise_tests_summary <- pairwise_tests %>%
  mutate(
    Proportion_A_pct = percent(Proportion_A, accuracy = 0.1),
    Proportion_B_pct = percent(Proportion_B, accuracy = 0.1),
    Difference_pct = percent(Difference, accuracy = 0.1),
    Difference_CI_low_pct = percent(Difference_CI_low, accuracy = 0.1),
    Difference_CI_high_pct = percent(Difference_CI_high, accuracy = 0.1),
    p_value = signif(p_value, 3),
    p_value_adj = signif(p_value_adj, 3)
  ) %>%
  select(
    MTBLS_ID, Mode, Tool_A, Tool_B,
    Proportion_A_pct, Proportion_B_pct,
    Difference_pct, Difference_CI_low_pct, Difference_CI_high_pct,
    p_value, p_value_adj
  ) %>%
  arrange(MTBLS_ID, Mode, Tool_A, Tool_B)

print(pairwise_tests_summary)

# 5) 配对非参数检验（按离子模式分开） -----------------------------------------
positive_long <- cover %>%
  filter(Mode == "Positive") %>%
  arrange(MTBLS_ID, Tool)

friedman_positive <- with(
  positive_long,
  friedman.test(Coverage, Tool, MTBLS_ID)
)

positive_wide <- positive_long %>%
  select(MTBLS_ID, Tool, Coverage) %>%
  pivot_wider(names_from = Tool, values_from = Coverage) %>%
  arrange(MTBLS_ID)

positive_pairs <- combn(setdiff(names(positive_wide), "MTBLS_ID"), 2, simplify = FALSE) %>%
  map_dfr(function(pair) {
    x <- positive_wide[[pair[1]]]
    y <- positive_wide[[pair[2]]]
    test <- wilcox.test(x, y, paired = TRUE, exact = FALSE)
    tibble(
      Mode = "Positive",
      Tool_A = pair[1],
      Tool_B = pair[2],
      Median_Diff = median(x - y),
      p_value = test$p.value
    )
  }) %>%
  mutate(p_value_adj = p.adjust(p_value, method = "BH"))

negative_long <- cover %>%
  filter(Mode == "Negative") %>%
  arrange(MTBLS_ID, Tool)

friedman_negative <- with(
  negative_long,
  friedman.test(Coverage, Tool, MTBLS_ID)
)

negative_wide <- negative_long %>%
  select(MTBLS_ID, Tool, Coverage) %>%
  pivot_wider(names_from = Tool, values_from = Coverage) %>%
  arrange(MTBLS_ID)

negative_pairs <- combn(setdiff(names(negative_wide), "MTBLS_ID"), 2, simplify = FALSE) %>%
  map_dfr(function(pair) {
    x <- negative_wide[[pair[1]]]
    y <- negative_wide[[pair[2]]]
    test <- wilcox.test(x, y, paired = TRUE, exact = FALSE)
    tibble(
      Mode = "Negative",
      Tool_A = pair[1],
      Tool_B = pair[2],
      Median_Diff = median(x - y),
      p_value = test$p.value
    )
  }) %>%
  mutate(p_value_adj = p.adjust(p_value, method = "BH"))

print(friedman_positive)
print(friedman_negative)

pairwise_pairs <- bind_rows(positive_pairs, negative_pairs)

pairwise_pairs_summary <- pairwise_pairs %>%
  mutate(
    Median_Diff_pct = percent(Median_Diff, accuracy = 0.1),
    p_value = signif(p_value, 3),
    p_value_adj = signif(p_value_adj, 3)
  ) %>%
  select(Mode, Tool_A, Tool_B, Median_Diff_pct, p_value, p_value_adj)

print(pairwise_pairs_summary)

tool_positions <- tibble(
  Tool = levels(cover$Tool),
  x = seq_along(levels(cover$Tool))
)

mode_max <- cover %>%
  group_by(Mode) %>%
  summarise(y_base = max(Coverage, na.rm = TRUE) + 0.03, .groups = "drop")

signif_df <- pairwise_pairs %>%
  left_join(tool_positions, by = c("Tool_A" = "Tool")) %>%
  rename(x_start = x) %>%
  left_join(tool_positions, by = c("Tool_B" = "Tool")) %>%
  rename(x_end = x) %>%
  left_join(mode_max, by = "Mode") %>%
  group_by(Mode) %>%
  arrange(x_start, x_end, .by_group = TRUE) %>%
  mutate(
    label = case_when(
      p_value_adj < 0.001 ~ "***",
      p_value_adj < 0.01 ~ "**",
      p_value_adj < 0.05 ~ "*",
      p_value_adj < 0.1 ~ ".",
      TRUE ~ paste0("p=", signif(p_value_adj, 2))
    ),
    y = y_base + 0.05 * (row_number() - 1),
    y_text = y + 0.02
  ) %>%
  ungroup() %>%
  mutate(
    y = pmin(y, 1.1),
    y_text = pmin(y_text, 1.15)
  )

p_friedman <- ggplot(cover, aes(x = Tool, y = Coverage, color = Tool)) +
  geom_line(aes(group = MTBLS_ID), color = "gray80", linewidth = 0.4) +
  geom_point(size = 3) +
  facet_wrap(~ Mode) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1.15)) +
  scale_color_manual(values = tool_palette) +
  labs(
    # title = "Paired Nonparametric Coverage Comparison",
    # subtitle = "Points: coverage by MTBLS dataset; black brackets: BH-adjusted significance",
    x = "Tool",
    y = "Cover Rate(%)",
    color = "Tool"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold"),
    legend.position = "top"
  ) +
  geom_segment(
    data = signif_df,
    aes(x = x_start, xend = x_end, y = y, yend = y),
    inherit.aes = FALSE,
    color = "black",
    linewidth = 0.4
  ) +
  geom_segment(
    data = signif_df,
    aes(x = x_start, xend = x_start, y = y, yend = y - 0.02),
    inherit.aes = FALSE,
    color = "black",
    linewidth = 0.4
  ) +
  geom_segment(
    data = signif_df,
    aes(x = x_end, xend = x_end, y = y, yend = y - 0.02),
    inherit.aes = FALSE,
    color = "black",
    linewidth = 0.4
  ) +
  geom_text(
    data = signif_df,
    aes(x = (x_start + x_end) / 2, y = y_text, label = label),
    inherit.aes = FALSE,
    vjust = 0,
    size = 3
  )+ggthemes::theme_base()

print(p_friedman)


