Luo_2026_hepatitisBVaccine <- function() {
  description <- "Linear mixed-effects model of the decline in log10 serum anti-HBs (antibody to hepatitis B surface antigen) concentration after a single 60 ug recombinant hepatitis B vaccine (Saccharomyces cerevisiae) booster in Chinese university students negative for all five HBV serological markers (Luo 2026). log10(anti-HBs) falls linearly with months since vaccination, with a random intercept and a random slope per subject and a constant additive residual on the log10 scale. The model was fitted to months 1-5; its typical line crosses the 10 mIU/mL seroprotection threshold at 32.8 months."
  reference <- paste(
    "Luo X, Zhou W, Zhou S, Song F, Geng S, Xu H, Cheng Y, Ren M, Dong Y, Lin L, Mao L, Wang B, Chai Y, Miao P, Ma S, Tang J.",
    "Immune Response and Modeled Duration of Protection Following a Single 60 ug Hepatitis B Vaccine Booster",
    "in Susceptible Chinese University Students.",
    "Vaccines (Basel). 2026;14(4):345. doi:10.3390/vaccines14040345.",
    sep = " "
  )
  vignette <- "Luo_2026_hepatitisBVaccine"
  # The model is a regression on time since vaccination: there is no dosing
  # compartment and no state. The output is the base-10 logarithm of the serum
  # anti-HBs concentration in mIU/mL, the scale Luo 2026 fitted.
  units <- list(time = "month", dosing = "none", concentration = "log10(mIU/mL)")

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Tested as a fixed effect in the linear mixed-effects model and not retained (Luo 2026 Section 3.5: 'only time (Month) has a significant impact and all other variables had no significant impact'). No coefficient is reported. Cohort age 18.98 +/- 0.83 years (Table 2).",
      source_name = "age"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      notes = "Tested as a fixed effect ('gender') and not retained (Luo 2026 Section 3.5). No coefficient is reported. 99 of 160 participants were female (Table 2).",
      source_name = "gender"
    ),
    SITEN = list(
      description = "Enrolling university (A, B or C)",
      units = "(count)",
      type = "categorical",
      notes = "University was tested as a categorical fixed effect and not retained (Luo 2026 Section 3.5); it was not used as a nesting level. No coefficient is reported. The three universities also differ in the final visit month (A month 3, B month 4, C month 5; Table 3 footnote).",
      source_name = "university"
    )
  )

  # The output is the paper's fitted scale, log10 anti-HBs; it is not a
  # compartment and has no registered canonical.
  paper_specific_compartments <- c("log10_antihbs")

  population <- list(
    species = "human",
    n_subjects = 160L,
    n_studies = 1L,
    age_range = "Mean 18.98 +/- 0.83 years (university students aged >= 16 years)",
    sex_female_pct = 61.9,
    race_ethnicity = "Chinese",
    disease_state = "Healthy university students vaccinated against hepatitis B in infancy and negative for all five HBV serological markers (HBsAg, anti-HBs, anti-HBc, HBeAg, anti-HBe; anti-HBs < 10 mIU/mL) at screening",
    dose_range = "Single 60 ug intramuscular dose of recombinant hepatitis B vaccine (Saccharomyces cerevisiae; Shenzhen Kangtai Biological Products)",
    regions = "Anhui Province, China (three universities)",
    n_observations = 480L,
    notes = "Second stage of a two-stage study: 2988 students were screened, 1883 were negative for all five markers, 54 were randomly sampled at each of three universities and 160 were analysed (Figure 1). Anti-HBs was measured by chemiluminescence immunoassay (MS-I2280) at months 1 and 2 and at a final visit at month 3 (University A, n = 52), month 4 (University B, n = 54) or month 5 (University C, n = 54) (Table 3). Every SPR denominator in Table 3 equals the university's full cohort at every visit, so n_observations = 3 x 160."
  )

  ini({
    # Luo 2026 Table 4 (lme4 fit of log10(anti-HBs) ~ Month + (1 + Month | id),
    # Section 3.5). Time is in months since vaccination; the intercept is the
    # extrapolated value at month 0 (the first sample was at month 1).
    rbase <- 2.64
    label("Typical log10 anti-HBs concentration in mIU/mL at month 0 (unitless)") # Table 4 'Intercept' 2.64 (SE 0.07)
    slope_time <- -0.05
    label("Typical change in log10 anti-HBs concentration per month (1/month)") # Table 4 'Time (Month)' -0.05 (SE 0.01)

    # Random-effect variances on the log10 scale (Table 4 footnote: 'delta1^2
    # represents the random intercept, delta2^2 represents the random slope').
    # Table 4 does not report the intercept-slope correlation that lme4
    # estimates for (1 + Month | id); it is encoded as zero (see the vignette).
    etarbase ~ 0.82 # Table 4 'delta1^2' 0.82
    etaslope_time ~ 0.02 # Table 4 'delta2^2' 0.02

    addSd <- 0.244949
    label("Additive residual SD of log10 anti-HBs (unitless)") # Table 4 'delta^2' (residual variance) 0.06; SD = sqrt(0.06)
  })
  model({
    rbase_i <- rbase + etarbase
    slope_i <- slope_time + etaslope_time

    # Section 3.5: log10(GMC) ~ time(Month) + (1 + time(Month) | id)
    log10_antihbs <- rbase_i + slope_i * t

    log10_antihbs ~ add(addSd)
  })
}
