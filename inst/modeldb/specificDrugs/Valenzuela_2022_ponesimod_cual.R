Valenzuela_2022_ponesimod_cual <- function() {
  description <- paste(
    "Negative-binomial count model of the cumulative number of combined",
    "unique active MRI lesions (CUAL: new T1 gadolinium-enhancing plus new or",
    "enlarging T2 lesions) from baseline to the last scan in adults with",
    "relapsing multiple sclerosis randomized to ponesimod 20 mg or",
    "teriflunomide 14 mg once daily (phase III OPTIMUM, Valenzuela 2022 final",
    "exposure-CUAL model). The mean count is the annualized CUAL rate times",
    "years to the last MRI; the rate is an arm-specific mean scaled by",
    "multiplicative linear effects of age and baseline Gd+ T1 lesion count",
    "(both arms) and of male sex (teriflunomide arm), and in the ponesimod",
    "arm by a log-linear effect of the steady-state ponesimod AUC,",
    "1 + slope * log(AUCss / 3687). No random effects."
  )
  reference <- paste(
    "Valenzuela B, Olsson Gisleskog P, Poggesi I, Sidorenko T, Burcklen M,",
    "Kracker H, Perez-Ruixo JJ. An exposure-response analysis of ponesimod",
    "clinical efficacy in a randomized phase III study in patients with",
    "relapsing multiple sclerosis. CPT Pharmacometrics Syst Pharmacol.",
    "2022;11(10):1294-1304. doi:10.1002/psp4.12778"
  )
  vignette <- "Valenzuela_2022_ponesimod"
  units <- list(
    time = "year (time to the last MRI; the observation time is the follow-up t)",
    dosing = "n/a (no dosing records; exposure enters as the AUC_PONESIMOD covariate)",
    concentration = "n/a",
    cual_count = "count of combined unique active lesions",
    cual_rate = "lesions/year"
  )

  covariateData <- list(
    TRT_PONESIMOD = list(
      description = "Randomized treatment arm: 1 = ponesimod 20 mg once daily, 0 = teriflunomide 14 mg once daily",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "NONMEM FL1 = 1 when TRTN = 1 (ponesimod), else 0 (supplementary CUAL control stream).",
      source_name = "TRTN (FL1)"
    ),
    AUC_PONESIMOD = list(
      description = "Ponesimod steady-state AUC over the 24 h dosing interval at the 20 mg maintenance dose",
      units = "ng*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Individual dose / CL, with CL the maximum a posteriori estimate from",
        "the previously developed ponesimod population PK model (Methods).",
        "Centred on 3687 ng*h/mL, the median; the paper reports a mean of",
        "3749 ng*h/mL (CV 22.9%). Set to 0 in the teriflunomide arm, where",
        "the exposure effect is zero (control stream IF (AUCSS.GT.0))."
      ),
      source_name = "AUCSS"
    ),
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Centred on 37 years, the median (Table 1; control stream AGE - 37).",
      source_name = "AGE"
    ),
    GADOLINIUM_T1_LESIONS_BL = list(
      description = "Number of gadolinium-enhancing T1 lesions on the baseline brain MRI",
      units = "lesions",
      type = "count",
      reference_category = NULL,
      notes = paste(
        "Uncentred (reference 0 lesions, the median). A missing value",
        "(T1B = -99) set the factor to 1 in the control stream, which is the",
        "same as supplying 0."
      ),
      source_name = "T1B"
    ),
    SEXF = list(
      description = "Sex (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = 1,
      notes = paste(
        "Control stream SEX = 1 is commented 'Most common' (65% of patients",
        "were female, Table 1) and the effect THETA(7) applies when SEX = 0,",
        "matching the Results statement that men in the teriflunomide arm",
        "had the largest mean CUAL. So SEX = SEXF and the effect is on",
        "1 - SEXF."
      ),
      source_name = "SEX"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight at baseline",
      units = "kg",
      type = "continuous",
      notes = "Screened in the CUAL covariate search but not retained (Discussion)."
    ),
    SCORE_EDSS = list(
      description = "Expanded Disability Status Scale score at baseline",
      units = "(score)",
      type = "continuous",
      notes = "Screened in the CUAL covariate search but not retained (Discussion)."
    ),
    PRIOR_DISEASE_MODIFYING_THERAPY = list(
      description = "Previous use of a disease-modifying MS therapy",
      units = "(binary)",
      type = "binary",
      notes = "Screened in the CUAL covariate search but not retained (Discussion)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1075L,
    n_studies = 1L,
    age_range = "18-55 years (median 37)",
    weight_range = "38.4-146 kg (median 69)",
    sex_female_pct = 65.0,
    race_ethnicity = "92.4% White not Hispanic or Latino, 3.9% White Hispanic or Latino, 0.4% Black, 3.2% other (treated population, Table 1)",
    disease_state = "Relapsing multiple sclerosis (relapsing-remitting, or secondary progressive with superimposed relapses), EDSS 0-5.5",
    dose_range = paste(
      "Ponesimod 20 mg orally once daily after a 14-day up-titration from 2 mg,",
      "or teriflunomide 14 mg orally once daily, for 108 weeks"
    ),
    regions = "multinational, multicentre (OPTIMUM, NCT02425644)",
    notes = paste(
      "1075 patients with a baseline and at least one post-baseline MRI",
      "(539 ponesimod, 536 teriflunomide); 5385 lesions (1671 ponesimod,",
      "3714 teriflunomide). MRI at baseline, week 60 and week 108.",
      "Observed mean annualized CUAL 1.80 (ponesimod) and 4.00",
      "(teriflunomide) lesions/year (Figure 3). Demographics in Table 1 are",
      "for the 1131 treated patients."
    )
  )

  paper_specific_parameters <- c(
    "lrbase_ponesimod",
    "lrbase_teriflunomide",
    "cov_male_rbase_teriflunomide"
  )
  paper_specific_compartments <- c("cual_count")

  ini({
    # Final estimates: Valenzuela 2022 Table 3; the supplementary CUAL
    # control stream $THETA carries the same values. The Results text values
    # 1.70, 3.89, 2.78 and -0.958 are the reference (pre-covariate) model.
    lrbase_ponesimod <- log(0.874)
    label("Mean annualized CUAL in the ponesimod arm at the reference covariates and AUCss 3687 ng*h/mL (lesions/year)") # Table 3 'Mean (lambda CUAL) ponesimod CUAL' = 0.874 (RSE 9.40%); THETA(1)
    lrbase_teriflunomide <- log(1.56)
    label("Mean annualized CUAL in the teriflunomide arm at the reference covariates (lesions/year)") # Table 3 'Mean (lambda CUAL) teriflunomide CUAL' = 1.56 (RSE 12.4%); THETA(2)
    lovdp <- log(1.98)
    label("Negative-binomial overdispersion; variance = mean + ovdp * mean^2 (unitless)") # Table 3 'Overdispersion' = 1.98 (RSE 5.91%); THETA(3)
    cov_auc_rbase <- -0.700
    label("Slope of the ponesimod mean CUAL on log(AUCss / 3687) (unitless)") # Table 3 'Log AUCSS slope' = -0.700 (RSE 38.6%); THETA(4)
    cov_age_rbase <- -0.0422
    label("Fractional change in both arms' mean CUAL per year of age above 37 (1/year)") # Table 3 'Age effect on mean, %/year' = -4.22 (RSE 10.1%); THETA(5)
    cov_t1gd_rbase <- 0.552
    label("Fractional change in both arms' mean CUAL per baseline Gd+ T1 lesion (1/lesion)") # Table 3 'T1B effect on mean, %/lesion' = 55.2 (RSE 20.3%); THETA(6)
    cov_male_rbase_teriflunomide <- 0.612
    label("Fractional change in the teriflunomide mean CUAL in men (unitless)") # Table 3 'Sex effect on mean, teriflunomide arm only' = 0.612 (RSE 44.8%); THETA(7)
  })

  model({
    rbase_ponesimod <- exp(lrbase_ponesimod)
    rbase_teriflunomide <- exp(lrbase_teriflunomide)
    ovdp <- exp(lovdp)

    # Supplementary CUAL control stream $PRED: LPCOV = LAGE * LT1B and
    # LTCOV = LAGE * LT1B * LTSEX.
    cov_both <- (1 + cov_age_rbase * (AGE - 37)) * (1 + cov_t1gd_rbase * GADOLINIUM_T1_LESIONS_BL)
    cov_teriflunomide <- cov_both * (1 + cov_male_rbase_teriflunomide * (1 - SEXF))

    # CUAL = ponesimod mean * [1 + slope * log(AUCss / 3687)] (Results Equation);
    # natural log, zero effect when AUCss is not positive (control stream EFF).
    eff_auc <- 0
    if (AUC_PONESIMOD > 0) {
      eff_auc <- cov_auc_rbase * log(AUC_PONESIMOD / 3687)
    }
    cual_rate <- (rbase_ponesimod * cov_both * TRT_PONESIMOD +
      rbase_teriflunomide * cov_teriflunomide * (1 - TRT_PONESIMOD)) * (1 + eff_auc)

    # Expected lesions up to the last MRI (control stream LAMB, with
    # CUALD / 365.25 as the observation time t). Place the observation
    # record at the time of the patient's last MRI in years.
    lambda <- cual_rate * t
    size <- 1 / ovdp
    cual_count ~ dnbinomMu(size, lambda)
  })
}
