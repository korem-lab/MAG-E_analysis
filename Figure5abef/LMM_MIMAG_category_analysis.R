# Load packages
library(lme4)
library(tidyverse)
library(lmerTest)
library(emmeans)
library(dplyr)

df <- read.csv('./Figure5abef/MIMAG_metrics.csv')
# prep data
df <- mutate(df,
             value = as.numeric(value),
             binner = factor(binner),
             sample = factor(sample),
             assembler = factor(assembler),
             genome = factor(genome),
             GUNC_isPass = factor(GUNC_isPass),
             binning_mode = factor(binning_mode),
             checkM2_MIMAG = factor(checkM2_MIMAG)
)

# drop the nonMAG category
df = df[df$checkM2_MIMAG != "nonMAG",]
#drop maxbin2
df = df[df$binner != 'MaxBin2',]

# GUNC vs noGUNC comparisons
df$grp <- 'All'
df_gunc_pass = df[df$GUNC_isPass == 'True',]
df_gunc_pass$grp <- 'GUNC'
df_combo <- rbind(df,df_gunc_pass)
df_combo <- mutate(df_combo,grp = as.factor(grp))
df_combo_pr = df_combo[df_combo$metric == 'cov_pr',]
df_combo_pr$value = 1-df_combo_pr$value
m <- lmer(value ~ grp * checkM2_MIMAG * binner * assembler * binning_mode + (1|sample) + (1|genome), data=df_combo_pr)
emm <- emmeans(m, ~ grp * checkM2_MIMAG)
print(emm)
print(pairs(emm))
emm_df = as.data.frame(emmeans(m, ~ grp * checkM2_MIMAG * binner * assembler * binning_mode))
write.csv(emm_df, './Figure5abef/MIMAG_precision_all_emmeans.csv', quote=FALSE)


# GUNC vs noGUNC comparisons
df_combo_rc = df_combo[df_combo$metric == 'cov_rc',]
m <- lmer(value ~ grp * checkM2_MIMAG * binner * assembler * binning_mode + (1|sample) + (1|genome), data=df_combo_rc)
emm <- emmeans(m, ~ grp * checkM2_MIMAG)
emm
pairs(emm)
emm_df = as.data.frame(emmeans(m, ~ grp * checkM2_MIMAG * binner * assembler * binning_mode))
write.csv(emm_df, './Figure5abef/MIMAG_recall_all_emmeans.csv', quote=FALSE)
