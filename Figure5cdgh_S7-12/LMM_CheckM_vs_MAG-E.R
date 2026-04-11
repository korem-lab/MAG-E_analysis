# Load packages
library(lme4)
library(tidyverse)
library(lmerTest)
library(performance)

df <- read.csv('./Figure5cdgh_S7-12/all_genome_metrics.csv')
df=df[!is.na(df$checkM2_completeness),]
# prep data
df <- mutate(df,
  value = as.numeric(value),
  checkM2_completeness = as.numeric(checkM2_completeness),
  checkM2_contamination = as.numeric(checkM2_contamination),
  GUNC_isPass = factor(GUNC_isPass),
  binner = factor(binner),
  sample = factor(sample),
  genome = factor(genome),
  assembler = factor(assembler),
  binning_mode = factor(binning_mode)
)

# set to 0-1 scale
df$checkM2_completeness <- df$checkM2_completeness/100
df$checkM2_contamination <- df$checkM2_contamination/100

# filter for combos and construct models

binners = levels(df$binner)
assembler = levels(df$assembler)
bm = levels(df$binning_mode)
metric = c('cov_rc', 'cov_pr')
gunc=c('True','False')
grid = expand.grid(binner = binners, asm = assembler, bm = bm, metric = metric, gunc=gunc)
N_TESTS=dim(grid)[1]
print(N_TESTS)
records <- vector("list", N_TESTS)
for (i in 1:nrow(grid)) {
  row <- grid[i,]
  print(row)
  df_sub = df[(df$metric == row$metric) & (df$binner == row$binner) & (df$assembler == row$asm) & (df$binning_mode == row$bm),]
  
  # filter for GUNC if True
  if (row$gunc == 'True') {
    df_sub = df_sub[df_sub$GUNC_isPass == 'True',]
  }
  if (row$metric == 'cov_rc') {
    m_sub <- lmer(value ~ checkM2_completeness + (1|sample) + (1|genome) , data=df_sub)
    ci <- confint(m_sub, param="checkM2_completeness", method="Wald",level=1-0.05/N_TESTS)
  }
  else{
    df_sub$value = 1-df_sub$value
    m_sub <- lmer(value ~ checkM2_contamination + (1|sample) + (1|genome), data=df_sub)
    ci <- confint(m_sub, param="checkM2_contamination", method="Wald",level=1-0.05/N_TESTS)
  }
  exp_v <- r2(m_sub)
  print(exp_v)
  smry <- summary(m_sub)
  
  records[[i]] <- list(
    ci_perc_l = colnames(ci)[1],
    ci_perc_u = colnames(ci)[2],
    ci_intercept_l = ci["(Intercept)",1],
    ci_intercept_u = ci["(Intercept)",2],
    ci_fixed = rownames(ci)[4],
    ci_fixed_l = ci[rownames(ci)[4],1],
    ci_fixed_u = ci[rownames(ci)[4],2],
    assembler = row$asm,
    binner= row$binner,
    bmode=row$bm,
    metric=row$metric,
    explained_var = exp_v[2],
    fixed_estimate = smry$coefficients[2,1],
    fixed_stderr = smry$coefficients[2,2],
    fixed_df = smry$coefficients[2,3],
    fixed_t = smry$coefficients[2,4],
    fixed_pval = smry$coefficients[2,5],
    intercept_estimate = smry$coefficients[1,1],
    intercept_stderr = smry$coefficients[1,2],
    intercept_df = smry$coefficients[1,3],
    intercept_t = smry$coefficients[1,4],
    intercept_pval = smry$coefficients[1,5],
    GUNC_applied = row$gunc,
    n_genomes = dim(df_sub)[1],
    n_samples = n_distinct(df_sub$sample),
    singular_model = isSingular(m_sub)
  )
}

results_df <- do.call(rbind, lapply(records, as.data.frame))
write_csv(results_df, 'Figure5cdgh_S7-12/r2_model_results.csv')