# Objective 1: exploratory molecular surveillance and Bayesian proof of concept
# Prepared 25 November 2026. Run on the ORIGINAL uploaded workbook.
# This script does NOT fit an evolutionary SDE, estimate clinical resistance,
# infer annual trends from publication dates, or pool non-independent mutation rows.
# Packages: install.packages(c('readxl','dplyr','ggplot2','readr','tibble'))
getwd()
setwd("C:/Users/DELL/Desktop/R/Proposal Practice")

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(ggplot2)
  library(readr)
  library(tibble)
})

# Set this to the exact local Windows path, or choose the file interactively.
# input_path <- 'Kenya_Pfk13_Surveillance_Master.xlsx'
# if (!file.exists(input_path)) input_path <- file.choose()
# out_dir <- file.path(dirname(normalizePath(input_path)), 'PfK13_Objective1_Outputs')
#dir.create(out_dir, showWarnings=FALSE, recursive=TRUE)


input_path <- file.path(getwd(), 'Kenya_Pfk13_Surveillance_Master.xlsx')
stopifnot(file.exists(input_path))
out_dir <- file.path(dirname(normalizePath(input_path)), 'PfK13_Objective1_Outputs')
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

raw <- read_excel(input_path, sheet=1, col_types='guess')
str(raw)


base <- raw %>%
  mutate(source_excel_row = row_number() + 1L,
         Study_ID = trimws(as.character(Study_ID)),
         Authors = trimws(as.character(Authors)),
         County = trimws(as.character(County)),
         Mutation_Type = trimws(as.character(Mutation_Type)),
         WHO_Status = trimws(as.character(WHO_Status)),
         Sample_Size_Sequenced = as.numeric(Sample_Size_Sequenced),
         Mutant_Count = as.numeric(Mutant_Count),
         Prevalence_Pct = as.numeric(Prevalence_Pct)) %>%
  filter(!is.na(Study_ID) & Study_ID!='') %>%
  mutate(calc_prevalence_prop = if_else(Sample_Size_Sequenced > 0,
                                      Mutant_Count / Sample_Size_Sequenced, NA_real_),
         calc_prevalence_pct = 100 * calc_prevalence_prop,
         prevalence_abs_error_pp = abs(100*Prevalence_Pct - calc_prevalence_pct),
         aggregate_row = is.na(Mutation_Type) | Mutation_Type=='' | Mutation_Type=='None',
         synonymous_mutation = grepl('^([A-Z])[0-9]+\\1$', Mutation_Type),
         ambiguous_mutation = grepl('/', Mutation_Type, fixed=TRUE),
         count_mismatch = prevalence_abs_error_pp > 0.5,
         classification_review = (WHO_Status=='Validated' & synonymous_mutation) |
                                  ambiguous_mutation,
         review_flag = aggregate_row | count_mismatch | classification_review |
                       is.na(County) | County=='')

cat('Source rows:', nrow(base), '\n')
cat('Study IDs:', n_distinct(base$Study_ID), '\n')
cat('Rows with arithmetic discrepancies >0.5 percentage points:', sum(base$count_mismatch,na.rm=TRUE), '\n')
cat('Aggregate/unspecified mutation rows:', sum(base$aggregate_row,na.rm=TRUE), '\n')
print(base %>% filter(count_mismatch) %>%
        select(source_excel_row, County, Mutation_Type, Sample_Size_Sequenced,
               Mutant_Count, Prevalence_Pct, calc_prevalence_pct))
write_csv(base, file.path(out_dir, '01_Source_row_QC_audit.csv'))

# Select seven site-specific A675V records. These were chosen as EXAMPLES,
# not because they are a representative or longitudinal dataset.
# Original Excel row numbers refer to the uploaded, unmodified worksheet.
site_rows <- c(113L,39L,105L,112L,9L,28L,5L)
site <- base %>% filter(source_excel_row %in% site_rows & Mutation_Type == 'A675V')
if (nrow(site) != length(site_rows)) stop('Pilot rows not found. Check source workbook row numbers.')

site <- site %>%
  mutate(
    source_n = Sample_Size_Sequenced,
    # NOTE: published Akala 2026 result is 12/71, master Excel row 39 is 12/72.
    n = if_else(source_excel_row==39L,71,Sample_Size_Sequenced),
    k = Mutant_Count,
    observed_pct = 100*k/n,
    ci_low_pct = 100*if_else(k==0,0,qbeta(0.025,k,n-k+1)),
    ci_high_pct = 100*if_else(k==n,1,qbeta(0.975,k+1,n-k)),
    # Basic independent Beta-Binomial demonstration (not a temporal model):
    posterior_alpha = 1+k,
    posterior_beta = 1+n-k,
    posterior_prob_gt5 = 100*(1-pbeta(0.05,posterior_alpha,posterior_beta)),
    study_short = case_when(grepl('Bungei',Authors)~'Bungei',
                            grepl('Akala',Authors)~'Akala',
                            grepl('Jeang',Authors)~'Jeang',
                            grepl('Cole',Authors)~'Cole',TRUE~Authors),
    site_label = paste0(County,' - ',study_short),
    important_note = case_when(source_excel_row==39L~'Source corrected n: 71, not 72',
                               source_excel_row==112L~'Mixed A675V genotype',
                               TRUE~'Study-specific observational record')
  ) %>% arrange(observed_pct)

write_csv(site %>% select(source_excel_row, Authors, County, Site_Name, k,n,source_n,
                          observed_pct,ci_low_pct,ci_high_pct,posterior_prob_gt5,
                          important_note), file.path(out_dir,'02_A675V_source_specific_pilot.csv'))

p1 <- ggplot(site,aes(x=observed_pct,y=reorder(site_label,observed_pct))) +
  geom_errorbar(aes(xmin=ci_low_pct,xmax=ci_high_pct),height=.17,linewidth=.9,color='#1A8077') +
  geom_point(size=3,color='#1B5C9C') +
  geom_vline(xintercept=5,linetype='dashed',color='#B06D42') +
  geom_text(aes(x=61,label=sprintf('%d/%d (%.1f%%)',k,n,observed_pct)),hjust=0,size=3.8) +
  coord_cartesian(xlim=c(0,81),clip='off') +
  labs(title='Site-specific A675V prevalence in selected Kenyan studies',
       subtitle='Exact binomial 95% confidence intervals; different sampling periods and populations',
       x='Observed A675V prevalence (%)',y=NULL,
       caption='Not a country-wide pooled estimate or a trend. Baringo denominator verified against Akala 2026.') +
  theme_minimal(base_size=13) +
  theme(plot.title=element_text(face='bold'),panel.grid.major.y=element_blank())
ggsave(file.path(out_dir,'Figure1_A675V_sites.png'),p1,width=12,height=7,dpi=600)

p2 <- ggplot(site,aes(x=posterior_prob_gt5,y=reorder(site_label,posterior_prob_gt5))) +
  geom_col(fill='#247F77',width=.7) +
  geom_text(aes(label=sprintf('%.1f%%',posterior_prob_gt5)),hjust=-.12,size=3.7) +
  coord_cartesian(xlim=c(0,111),clip='off') +
  labs(title='Illustrative Beta(1,1)-Binomial result',
       subtitle='Posterior probability of A675V prevalence exceeding 5%',
       x='Pr(p > 0.05 | observed k/n) (%)',y=NULL,
       caption='NOT the probability of clinical artemisinin partial resistance; not an evolutionary forecast.') +
  theme_minimal(base_size=13) +
  theme(plot.title=element_text(face='bold'),panel.grid.major.y=element_blank())
ggsave(file.path(out_dir,'Figure2_Bayesian_pilot.png'),p2,width=11.5,height=7,dpi=600)

# Stage 2 REQUIREMENTS BEFORE A SPATIOTEMPORAL MODEL:
# A VERIFIED dataset with one independent site × collection year × marker row;
# validated status and mixed genotypes defined consistently; no aggregate+subgroup duplicates;
# study-specific ascertainment, source metadata, and enough repeated site-years.
# Example model formula (do NOT fit with the present compiled workbook):
#  Y[site, year, marker] ~ Binomial(n[site, year, marker], p[site, year, marker])
#  logit(p) = marker intercept + marker-specific f(year)
#             + site random effect + study random effect + covariate effects.
# NEXT: posterior predictive checks, hold-out years/sites, compare simple vs complex
# models, then only if identifiable add selection and importation terms.
cat('\nCompleted. Outputs written to:', out_dir, '\n')
