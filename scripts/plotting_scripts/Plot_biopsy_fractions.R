## Plot biopsy fractions per disease stage

# Load libraries
library(tidyverse)  
library(readr)
library(ggpubr)
library(cowplot)

# Read CSV
df <- read.csv("data/final/biopsies/biopsy_fractions.csv", row.names = 1)

## Make long
df_long <- df %>%
  rownames_to_column(var = "sample_id") %>%  # move row names back to a column
  pivot_longer(
    cols = -c(sample_id, disease_stage),   # all cell type columns
    names_to = "cell_type",
    values_to = "fraction"
  ) %>%
  mutate(cell_type = str_replace(cell_type, "_fraction$", ""))  # remove "_fraction"


## Plot fractions
df_long$disease_stage <- factor(
  df_long$disease_stage,
  levels = c("Unresectable", "Resectable", 'Metastatic')
)

pdf('plots/final/biopsies/disease_stage_vs_fractions.pdf', width = 9)
ggplot(df_long, aes(x = cell_type, y = fraction, fill = disease_stage)) +
  geom_boxplot() +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(
    x = "Cell Type",
    y = "Fraction of Cells",
    fill = "Disease Stage",
    title = "Cell Type Fractions Across Disease Stages"
  ) +
  stat_compare_means(label = "p.signif")
dev.off()



## Check Basal cells
comparisons <- list(
  c("Unresectable", "Resectable"),
  c("Unresectable", "Metastatic"),
  c("Resectable", "Metastatic")
)

df_long_Basal = df_long %>% filter(cell_type == 'Basal')

pdf('plots/final/biopsies/Basal_fraction_vs_disease_stage.pdf')
ggplot(df_long_Basal, aes(x = disease_stage, y = fraction, fill = disease_stage)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.2, size = 1.5, alpha = 0.8) +  # jitter points
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(
    x = "Basal",
    y = "Fraction of Cells",
    fill = "Disease Stage",
    title = "Cell Type Fractions Across Disease Stages"
  ) +
  stat_compare_means(     # compare within each cell_type
    method = "wilcox.test",           # Mann-Whitney / Wilcoxon
    comparisons = comparisons,        # list of pairs
    label = "p",               # display significance stars
    hide.ns = FALSE                    # hide non-significant comparisons
  )
dev.off()

## Check Tuft cells
df_long_Tuft = df_long %>% filter(cell_type == 'Tuft.cells')

pdf('plots/final/biopsies/Tuft_fraction_vs_disease_stage.pdf')
ggplot(df_long_Tuft, aes(x = disease_stage, y = fraction, fill = disease_stage)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.2, size = 1.5, alpha = 0.8) +  # jitter points
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(
    x = "Tuft",
    y = "Fraction of Cells",
    fill = "Disease Stage",
    title = "Cell Type Fractions Across Disease Stages"
  ) +
  stat_compare_means(     # compare within each cell_type
    method = "wilcox.test",           # Mann-Whitney / Wilcoxon
    comparisons = comparisons,        # list of pairs
    label = "p",               # display significance stars
    hide.ns = FALSE                    # hide non-significant comparisons
  )
dev.off()


## Add relative tumor fractions
df['relative_Classical'] = df['Classical'] / (df['Classical'] + df['Intermediate'] + df['Basal'])
df['relative_Intermediate'] = df['Intermediate'] / (df['Classical'] + df['Intermediate'] + df['Basal'])
df['relative_Basal'] = df['Basal'] / (df['Classical'] + df['Intermediate'] + df['Basal'])

## Make long again
df_long_rel <- df %>%
  rownames_to_column(var = "sample_id") %>%  # move row names back to a column
  pivot_longer(
    cols = -c(sample_id, disease_stage),   # all cell type columns
    names_to = "cell_type",
    values_to = "fraction"
  ) %>%
  mutate(cell_type = str_replace(cell_type, "_fraction$", ""))  # remove "_fraction"

df_long_rel$disease_stage <- factor(
  df_long_rel$disease_stage,
  levels = c("Unresectable", "Resectable", 'Metastatic')
)

## Plot relative fractions
df_long_rel_Classical = df_long_rel %>% filter(cell_type == 'relative_Classical')

rel_classical = ggplot(df_long_rel_Classical, aes(x = disease_stage, y = fraction, fill = disease_stage)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.2, size = 1.5, alpha = 0.8) +  # jitter points
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position="none") +
  labs(
    x = "Classical",
    y = "Relative fraction of Cells",
    fill = "Disease Stage",
    title = "Cell Type Fractions Across Disease Stages"
  ) +
  stat_compare_means(     # compare within each cell_type
    method = "wilcox.test",           # Mann-Whitney / Wilcoxon
    comparisons = comparisons,        # list of pairs
    label = "p",               # display significance stars
    hide.ns = FALSE                    # hide non-significant comparisons
  )

## Plot relative fractions
df_long_rel_Intermediate = df_long_rel %>% filter(cell_type == 'relative_Intermediate')

rel_Intermediate = ggplot(df_long_rel_Intermediate, aes(x = disease_stage, y = fraction, fill = disease_stage)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.2, size = 1.5, alpha = 0.8) +  # jitter points
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position="none") +
  labs(
    x = "Intermediate",
    y = "Relative fraction of Cells",
    fill = "Disease Stage",
    title = "Cell Type Fractions Across Disease Stages"
  ) +
  stat_compare_means(     # compare within each cell_type
    method = "wilcox.test",           # Mann-Whitney / Wilcoxon
    comparisons = comparisons,        # list of pairs
    label = "p",               # display significance stars
    hide.ns = FALSE                    # hide non-significant comparisons
  )

df_long_rel_Basal = df_long_rel %>% filter(cell_type == 'relative_Basal')

rel_Basal = ggplot(df_long_rel_Basal, aes(x = disease_stage, y = fraction, fill = disease_stage)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.2, size = 1.5, alpha = 0.8) +  # jitter points
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(
    x = "Basal",
    y = "Relative fraction of Cells",
    fill = "Disease Stage",
    title = "Cell Type Fractions Across Disease Stages"
  ) +
  stat_compare_means(     # compare within each cell_type
    method = "wilcox.test",           # Mann-Whitney / Wilcoxon
    comparisons = comparisons,        # list of pairs
    label = "p",               # display significance stars
    hide.ns = FALSE                    # hide non-significant comparisons
  )

pdf('plots/final/biopsies/relative_malignant_fractions_vs_disease_stage.pdf', width = 9, height =5)
plot_grid(rel_classical, rel_Intermediate, rel_Basal, ncol =3, nrow=1, rel_widths = c(1,1,1.5))
dev.off()

