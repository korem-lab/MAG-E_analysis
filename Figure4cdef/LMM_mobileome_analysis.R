# Load packages
library(lme4)
library(tidyverse)
library(lmerTest)
library(emmeans)
library(dplyr)



analyze_data = function(df, is_binner=TRUE, mout) {
  df_run = df[df$metric == 'cov_rc',]
  if (is_binner){
    m <- lmer(value ~ grp * binner + (1|sample) + (1|genome), data=df)
    emm <- emmeans(m, ~ binner * grp)
  }
  else {
    m <- lmer(value ~ grp * binning_mode + (1|sample) + (1|genome), data=df)
    emm <- emmeans(m, ~ binning_mode * grp)
  }

  emm_df <- as.data.frame(emm)
  print(pairs(emm))
  write.csv(emm_df, paste0('./Figure4cdef/mobileome_recall_', mout, '.csv'))
  pairs_df = as.data.frame(pairs(emm))
  write.csv(pairs_df, paste0('./Figure4cdef/mobileome_recall_pairs_', mout, '.csv'))
}

df <- read.csv('./Figure4cdef/mobileome_metrics_binner.csv')
# prep data
df <- mutate(df,
             value = as.numeric(value),
             binner = factor(binner),
             sample = factor(sample),
             genome = factor(genome),
             grp = factor(grp)
)
analyze_data(df, TRUE, 'by_binner')

df <- read.csv('./Figure4cdef/mobileome_metrics_COMEBin_binning_mode.csv')
# prep data
df <- mutate(df,
             value = as.numeric(value),
             sample = factor(sample),
             binning_mode = factor(binning_mode),
             genome = factor(genome),
             grp = factor(grp)
)
analyze_data(df, FALSE, 'COMEBin')

df <- read.csv('./Figure4cdef/mobileome_metrics_METABAT2_binning_mode.csv')
# prep data
df <- mutate(df,
             value = as.numeric(value),
             binner = factor(binner),
             sample = factor(sample),
             assembler = factor(assembler),
             genome = factor(genome),
             binning_mode = factor(binning_mode),
             grp = factor(grp)
)
analyze_data(df, FALSE, 'METABAT2')

df <- read.csv('./Figure4cdef/mobileome_metrics_SemiBin2_binning_mode.csv')
# prep data
df <- mutate(df,
             value = as.numeric(value),
             binner = factor(binner),
             sample = factor(sample),
             assembler = factor(assembler),
             genome = factor(genome),
             binning_mode = factor(binning_mode),
             grp = factor(grp)
)
analyze_data(df, FALSE, 'SemiBin2')