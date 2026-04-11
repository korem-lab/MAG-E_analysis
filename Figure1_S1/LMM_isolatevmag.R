# Load packages
library(lme4)
library(tidyverse)
library(lmerTest)
library(emmeans)
library(dplyr)

df <- read.csv('/Users/izaak/Dropbox/Documents/Projects/ComBinE/ComBinE/MANUSCRIPT_MATERIAL/data/IsolatevMAG_metrics.csv')
df
# prep data
df <- mutate(df,
             value = as.numeric(value),
             binner = factor(binner),
             sample = factor(sample),
             assembler = factor(assembler),
             genome = factor(genome),
             is_isolate = factor(is_isolate),
             binning_mode = factor(binning_mode)
)

m <- lmer(value ~ is_isolate +  (1|assembler) + (1|binning_mode) + (1|binner) + (1|sample) + (1|genome), data=df)

summary(m)
emm_options(pval.digits=6)
emm <- emmeans(m, ~ is_isolate)
pairs(emm)