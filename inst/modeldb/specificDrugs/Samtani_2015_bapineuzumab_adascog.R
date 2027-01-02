Samtani_2015_bapineuzumab_adascog <- function() {
  description <- "Disease-progression model of the ADAS-cog/11 score (0-70) in mild-to-moderate Alzheimer's disease, fit to pooled placebo and bapineuzumab arms of two phase-3 trials (studies 301 and 302; 2451 patients, 78 weeks). The mean normalised score is a Richards function (logistic growth with shape parameter and upper asymptote 70) plus an exponential placebo course whose amplitude depends on baseline MMSE; the residual distribution on the ADAS-cog/70 scale is a beta distribution with precision tau. Covariates: years since AD onset, sex, APOE-epsilon4 genotype and number of AD concomitant medications on baseline; years since onset, age, sex, APOE-epsilon4 genotype and AD concomitant medications on progression rate. Bapineuzumab treatment and exposure had no significant effect, so the final model has no drug input. The dropout (missing-data) model of the same paper is modellib('Samtani_2015_bapineuzumab_dropout')."
  reference <- paste(
    "Samtani MN, Xu SX, Russu A, Adedokun OJ, Lu M, Ito K, Corrigan B, Raje S,",
    "Brashear HR, Styren S, Hu C. (2015).",
    "Alzheimer's disease assessment scale-cognitive 11-item progression model in",
    "mild-to-moderate Alzheimer's disease trials of bapineuzumab.",
    "Alzheimers Dement (N Y) 1(3):157-169.",
    "doi:10.1016/j.trci.2015.09.001. PMID: 29854935. PMCID: PMC5975060.",
    sep = " "
  )
  vignette <- "Samtani_2015_bapineuzumab"
  units <- list(
    time = "year",
    dosing = "n/a (disease-progression model; bapineuzumab had no significant effect and is not an input)",
    concentration = "ADAS_NORM = ADAS-cog/11 score / 70 (unitless, 0-1); ADAS_cog = ADAS-cog/11 score (points, 0-70)"
  )

  covariateData <- list(
    T_DIAG_AD = list(
      description = "Years since Alzheimer's disease onset at study entry (AD duration)",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed baseline value. Enters as exp(0.017 * T_DIAG_AD) on the baseline score and exp(-0.0506 * T_DIAG_AD) on the progression rate (no centring; the reference patient is YSO = 0, i.e. recently diagnosed, which is the typical patient the paper quotes as progressing 5 points per year). Median in the analysis population 2.8 years (Figure 3 legend). The paper calls the covariate 'years since AD onset (YSO)' and uses 'AD duration' and 'recently diagnosed' interchangeably for it.",
      source_name = "YSO"
    ),
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed baseline value. Power effect (AGE / 74)^-1.08 on the progression rate; 74 years is the population median (Figure 3 legend).",
      source_name = "AGE"
    ),
    SEXF = list(
      description = "Sex indicator, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female) -- the paper's covariate factors are 1 for women and theta for men",
      notes = "Male factor 0.938 on baseline and 1.05 on progression rate, applied as theta^(1 - SEXF).",
      source_name = "SEX"
    ),
    APOE4_HET = list(
      description = "APOE-epsilon4 heterozygote indicator (exactly one epsilon4 allele)",
      units = "(binary)",
      type = "binary",
      reference_category = "0; the paper's reference genotype (factor 1 on both parameters) is the heterozygote",
      notes = "Used with APOE4_HOM to form the non-carrier indicator (1 - APOE4_HET - APOE4_HOM). Baseline: non-carriers x 0.952, heterozygotes and homozygotes x 1. Progression rate: non-carriers x 0.96, heterozygotes x 1, homozygotes x 1.00 (estimated). 34% heterozygous in the pooled population (Discussion).",
      source_name = "APOE4 (number of epsilon4 alleles: 0 / 1 / 2)"
    ),
    APOE4_HOM = list(
      description = "APOE-epsilon4 homozygote indicator (two epsilon4 alleles)",
      units = "(binary)",
      type = "binary",
      reference_category = "0",
      notes = "Homozygote factor on progression rate theta_alpha_ApoE4_2 = 1.00 (estimated, Table 3). 11% homozygous in the pooled population (Discussion).",
      source_name = "APOE4 (number of epsilon4 alleles: 0 / 1 / 2)"
    ),
    CONMED_AD = list(
      description = "Taking at least one AD concomitant medication (acetylcholinesterase inhibitor and/or memantine) at baseline",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (on at least one AD concomitant medication) -- the paper's progression-rate factor is 1 for one AD concomitant medication and 0 for none",
      notes = "Time-fixed. On the progression rate the typical value is multiplied by CONMED_AD, so a patient taking no AD concomitant medication has a typical progression rate of 0 (individual rate = eta only); the paper reports that this group (10% of the population, n = 232) had a progression rate not significantly different from 0. No effect on baseline beyond the CONMED_AD_GE2 tier.",
      source_name = "Comed (0 / 1 / 2 AD concomitant medications)"
    ),
    CONMED_AD_GE2 = list(
      description = "Taking both an acetylcholinesterase inhibitor and memantine (two AD concomitant medications) at baseline",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (zero or one AD concomitant medication)",
      notes = "Time-fixed. Sibling of CONMED_AD encoding the paper's three-level comedication covariate: none (CONMED_AD = 0, CONMED_AD_GE2 = 0), one (1, 0), both (1, 1). Factor 1.19 on baseline and 1.11 on progression rate. 53% of the pooled population took both (Discussion).",
      source_name = "Comed (0 / 1 / 2 AD concomitant medications)"
    ),
    SCORE_MMSE = list(
      description = "Baseline Mini Mental State Examination score (0-30)",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed baseline value. Linear effect on the amplitude of the placebo course, centred at 21 (the mild / moderate AD cut-off): amplitude = 0.696 + 0.582 * (SCORE_MMSE - 21) ADAS-cog points of improvement.",
      source_name = "Baseline MMSE"
    )
  )

  paper_specific_parameters <- c("lshape_richards", "lprecision_beta")

  population <- list(
    species = "human",
    n_subjects = 2451L,
    n_studies = 2L,
    age_range = "not reported in this paper (median 74 years; baseline characteristics in Salloway 2014 NEJM)",
    age_median = "74 years",
    sex_female_pct = NA_real_,
    disease_state = "Mild-to-moderate Alzheimer's disease (baseline MMSE >= 21 mild, < 21 moderate); study 301 APOE-epsilon4 non-carriers, study 302 APOE-epsilon4 carriers",
    dose_range = "Bapineuzumab 0.5 or 1.0 mg/kg IV over 1 h every 13 weeks for six infusions (n = 1480), or placebo (n = 971); 78 weeks",
    regions = "not reported in this paper",
    apoe4 = "34% heterozygous, 11% homozygous epsilon4 carriers (pooled)",
    co_medication = "53% acetylcholinesterase inhibitor plus memantine; 10% (n = 232) no AD concomitant medication",
    notes = "Pooled studies 301 (NCT00575055) and 302 (NCT00574132). ADAS-cog/11 visits at weeks 0, 13, 26, 39, 52, 65 and 78 (2451 to 1808 observations per visit; 74% completed). Median years since AD onset 2.8. Detailed baseline characteristics are in the primary trial publication (Salloway 2014, N Engl J Med 370:322-333), not in this paper."
  )

  ini({
    # Table 3 'Final ADAS-cog/11 model parameter estimates' and the
    # equations in its footnote. Time is in years: theta_kplb = 3.59 gives
    # the stated 10-week placebo half-life (log(2)/3.59 * 52.18 = 10.1 weeks)
    # and theta_alpha = 0.219 gives the stated 5 points/year for the typical
    # patient at a baseline score of 23.

    # Baseline score R0 (ADAS-cog points, 0-70)
    lrbase <- log(19.2); label("Typical baseline ADAS-cog/11 score at YSO = 0, female, APOE-epsilon4 carrier, 0 or 1 AD comedication; ADAS-cog points (unitless)") # Table 3 theta_Ro = 19.2
    cov_t_diag_ad_rbase <- 0.017; label("Exponential effect of years since AD onset on baseline score, exp(e * T_DIAG_AD) (1/year)") # Table 3 theta_Ro_YSO = 0.017
    cov_male_rbase <- 0.938; label("Multiplicative factor on baseline score for men (unitless)") # Table 3 theta_Ro_SEX = 0.938
    cov_apoe4_non_rbase <- 0.952; label("Multiplicative factor on baseline score for APOE-epsilon4 non-carriers (unitless)") # Table 3 theta_Ro_ApoE4_0 = 0.952
    cov_conmed_ad_ge2_rbase <- 1.19; label("Multiplicative factor on baseline score for patients taking both an AChE inhibitor and memantine (unitless)") # Table 3 theta_Ro_Comed = 1.190

    # Progression rate alpha of the Richards function
    kprog <- 0.219; label("Typical progression rate alpha at YSO = 0, age 74, female, APOE-epsilon4 heterozygote, one AD comedication (1/year)") # Table 3 theta_alpha = 0.219
    cov_t_diag_ad_kprog <- 0.0506; label("Exponential effect of years since AD onset on progression rate, exp(-e * T_DIAG_AD) (1/year)") # Table 3 theta_alpha_YSO = 0.0506
    cov_age_kprog <- 1.08; label("Power exponent of age on progression rate, (AGE/74)^(-e) (unitless)") # Table 3 theta_alpha_AGE = 1.08
    cov_male_kprog <- 1.05; label("Multiplicative factor on progression rate for men (unitless)") # Table 3 theta_alpha_SEX = 1.05
    cov_apoe4_non_kprog <- 0.96; label("Multiplicative factor on progression rate for APOE-epsilon4 non-carriers (unitless)") # Table 3 theta_alpha_ApoE4_0 = 0.96
    cov_apoe4_hom_kprog <- 1.00; label("Multiplicative factor on progression rate for APOE-epsilon4 homozygotes (unitless)") # Table 3 theta_alpha_ApoE4_2 = 1.00
    cov_conmed_ad_ge2_kprog <- 1.11; label("Multiplicative factor on progression rate for patients taking both an AChE inhibitor and memantine (unitless)") # Table 3 theta_alpha_Comed = 1.11

    # Richards shape parameter
    lshape_richards <- log(6.03); label("Richards function shape parameter beta (unitless)") # Table 3 beta = 6.03 (inflection point 51, footnote)

    # Placebo course
    emax_placebo <- 0.696; label("Maximum placebo improvement in ADAS-cog/11 at baseline MMSE 21; ADAS-cog points (unitless)") # Table 3 theta_plbmax = 0.696
    cov_mmse_emax_placebo <- 0.582; label("Increase in placebo improvement per MMSE point above 21; ADAS-cog points per MMSE point (unitless)") # Table 3 theta_MMSE = 0.582
    lkplacebo <- log(3.59); label("First-order rate constant of placebo-course onset (1/year)") # Table 3 theta_kplb = 3.59

    # Between-patient variability: eta1 exponential on R0, eta2 additive on alpha.
    # Table 3: SD eta1 = 0.377 (var 0.142129), SD eta2 = 0.171 (var 0.029241);
    # footnote: covariance eta1,eta2 = 0.00988.
    etalrbase + etakprog ~ c(0.142129, 0.00988, 0.029241)

    # Beta-distribution precision of the residual error on the ADAS-cog/70 scale
    lprecision_beta <- log(76.0); label("Beta-distribution precision parameter tau (unitless)") # Table 3 'Residual error parameter tau' = 76.0
  })

  model({
    # Non-carrier indicator from the genotype pair (heterozygote = reference)
    apoe4_non <- 1 - APOE4_HET - APOE4_HOM

    # Individual baseline score (points); exponential IIV
    rbase <- exp(lrbase + etalrbase) * exp(cov_t_diag_ad_rbase * T_DIAG_AD) *
      cov_male_rbase^(1 - SEXF) * cov_apoe4_non_rbase^apoe4_non *
      cov_conmed_ad_ge2_rbase^CONMED_AD_GE2

    # Individual progression rate (1/year); additive IIV. CONMED_AD = 0 sets
    # the typical rate to 0 (Table 3 footnote: Comed factor 0 for patients
    # taking no AD concomitant medication).
    sl_i <- kprog * exp(-cov_t_diag_ad_kprog * T_DIAG_AD) * (AGE / 74)^(-cov_age_kprog) *
      cov_male_kprog^(1 - SEXF) * cov_apoe4_non_kprog^apoe4_non *
      cov_apoe4_hom_kprog^APOE4_HOM * CONMED_AD *
      cov_conmed_ad_ge2_kprog^CONMED_AD_GE2 + etakprog

    # Richards function (Table 1): explicit solution of
    # dR/dt = alpha * R * (1 - (R/70)^beta), R(0) = R0
    shape_richards <- exp(lshape_richards)
    rich <- 70 * rbase / ((70^shape_richards - rbase^shape_richards) * exp(-sl_i * shape_richards * t) + rbase^shape_richards)^(1 / shape_richards)

    # Placebo course on the ADAS-cog/70 scale (Table 3 footnote)
    kplacebo <- exp(lkplacebo)
    placebo <- (-emax_placebo - cov_mmse_emax_placebo * (SCORE_MMSE - 21)) / 70 * (1 - exp(-kplacebo * t))

    # Mean on the 0-1 scale and beta residual distribution
    mu <- rich / 70 + placebo
    precision_beta <- exp(lprecision_beta)
    ashape <- mu * precision_beta
    bshape <- (1 - mu) * precision_beta

    ADAS_cog <- 70 * mu
    ADAS_NORM <- mu
    ADAS_NORM ~ dbeta(ashape, bshape)
  })
}
