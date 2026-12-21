options(repos = c(CRAN = "https://cloud.r-project.org"))

if (!requireNamespace("ARTool", quietly = TRUE)) install.packages("ARTool", dependencies = TRUE)

library(ARTool)
library(emmeans)

csv_dir <- "./"

# =========
# Load data
# =========
df <- read.csv(paste0(csv_dir, "df_plot_nanSbjRmv_decode_HRF_feature.csv"), stringsAsFactors = FALSE)

df$Subject <- factor(df$Subject)
df$LatencyGroup <- factor(
  df$LatencyGroup,
  levels = c("0", "1", "2", "3")
)
df$Type <- factor(df$Type, levels = c("decode", "HRF"))

# =========
# Helper function
# =========
save_art_results <- function(model, prefix) {
  sink(paste0(prefix, "_nanSbjRmv_summary.txt"))
  cat("===== SUMMARY =====\n")
  print(summary(model))
  cat("\n===== ANOVA =====\n")
  print(anova(model))
  sink()
}

# =========
# Onset
# =========
m_onset <- art(Onset ~ LatencyGroup * Type + (1 | Subject), data = df)
save_art_results(m_onset, "onset")

# =========
# Peak
# =========
m_peak <- art(PeakTimesMean ~ LatencyGroup * Type + (1 | Subject), data = df)
save_art_results(m_peak, "peak")

print(aggregate(PeakTimesMean ~ Type, data = df, FUN = mean))

m_type <- artlm(m_peak, "Type")
emm_type <- emmeans(m_type, ~ Type)
print(emm_type)

# =========
# Peak - Onset
# =========
m_diff <- art(PeakOnsetDiff ~ LatencyGroup * Type + (1 | Subject), data = df)
save_art_results(m_diff, "peak_onset_diff")
