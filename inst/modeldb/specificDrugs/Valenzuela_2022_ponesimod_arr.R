Valenzuela_2022_ponesimod_arr <- function() {
  description <- paste(
    "Negative-binomial count model of the number of confirmed multiple",
    "sclerosis relapses over each patient's time on study in adults with",
    "relapsing MS randomized to ponesimod 20 mg or teriflunomide 14 mg once",
    "daily (phase III OPTIMUM, Valenzuela 2022 final exposure-ARR model).",
    "The mean count is ARR * t, where t is years on study and the annualized",
    "relapse rate ARR is an arm-specific mean scaled by multiplicative linear",
    "covariate effects (baseline EDSS in each arm, previous disease-modifying",
    "therapy in both arms, body weight in the teriflunomide arm) and by a",
    "linear effect of the patient's annualized count of combined unique",
    "active MRI lesions (CUAL) centred on 0.86 lesions/year. Ponesimod",
    "exposure did not enter the ARR model; it acts on ARR only through CUAL",
    "(companion model Valenzuela_2022_ponesimod_cual). No random effects."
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
    time = "year (time on study; the observation time is the follow-up t)",
    dosing = "n/a (no dosing records; the treatment arm is the TRT_PONESIMOD covariate)",
    concentration = "n/a",
    relapse_count = "count of confirmed relapses",
    arr = "relapses/year"
  )

  covariateData <- list(
    TRT_PONESIMOD = list(
      description = "Randomized treatment arm: 1 = ponesimod 20 mg once daily, 0 = teriflunomide 14 mg once daily",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "NONMEM FL1 = 1 when TRTN = 1 (ponesimod), else 0 (supplementary",
        "ARR control stream). Selects the arm-specific mean ARR and the",
        "arm-specific covariate effects."
      ),
      source_name = "TRTN (FL1)"
    ),
    COMBINED_UNIQUE_ACTIVE_LESIONS_RATE = list(
      description = "Patient's annualized cumulative count of combined unique active MRI lesions (CUAL) from baseline to the last scan",
      units = "lesions/year",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Control stream CUAL = CUALN * 365.25 / CUALD: the cumulative CUAL",
        "count (new T1 Gd+ plus new or enlarging T2 lesions) divided by years",
        "to the last MRI. Centred on 0.86, the median across both arms.",
        "When the count was missing (CUALN = -1) the control stream set the",
        "CUAL effect to zero; supply 0.86 to reproduce that. For prediction",
        "the paper supplies the expected CUAL from",
        "Valenzuela_2022_ponesimod_cual (Discussion, Figure 2b)."
      ),
      source_name = "CUAL (CUALN, CUALD)"
    ),
    SCORE_EDSS = list(
      description = "Expanded Disability Status Scale score at baseline",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline (time-fixed). Centred on 2.5, the median (Table 1; control stream EDSSB - 2.5).",
      source_name = "EDSSB"
    ),
    PRIOR_DISEASE_MODIFYING_THERAPY = list(
      description = "Previous use of a disease-modifying MS therapy: 1 = yes, 0 = no",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Control stream STRAFA2 (a randomization stratification factor);",
        "STRAFA2 = 0 is commented 'Most common', matching the 57% of",
        "patients without previous DMT in Table 1, and Table 2 names the",
        "effect 'Previous DMT on treatment means'."
      ),
      source_name = "STRAFA2"
    ),
    WT = list(
      description = "Body weight at baseline",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Centred on 69 kg, the median (Table 1). Acts on the teriflunomide mean only.",
      source_name = "WT"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      notes = "Screened in the ARR covariate search but not retained (Results, 'Annualized relapse rate'); acts on ARR indirectly through CUAL."
    ),
    SEXF = list(
      description = "Sex (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Screened in the ARR covariate search but not retained."
    ),
    AUC_PONESIMOD = list(
      description = "Ponesimod steady-state AUC",
      units = "ng*h/mL",
      type = "continuous",
      notes = "No significant direct association with ARR (Results); acts through CUAL in Valenzuela_2022_ponesimod_cual."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1131L,
    n_studies = 1L,
    age_range = "18-55 years (median 37)",
    weight_range = "38.4-146 kg (median 69)",
    sex_female_pct = 65.0,
    race_ethnicity = "92.4% White not Hispanic or Latino, 3.9% White Hispanic or Latino, 0.4% Black, 3.2% other",
    disease_state = "Relapsing multiple sclerosis (relapsing-remitting, or secondary progressive with superimposed relapses), EDSS 0-5.5",
    dose_range = paste(
      "Ponesimod 20 mg orally once daily after a 14-day up-titration from 2 mg",
      "(565 patients), or teriflunomide 14 mg orally once daily (566 patients),",
      "for 108 weeks"
    ),
    regions = "multinational, multicentre (OPTIMUM, NCT02425644)",
    notes = paste(
      "Baseline characteristics from Table 1. Median baseline EDSS 2.5,",
      "43.0% with previous DMT, median baseline Gd+ T1 lesion count 0",
      "(mean 1.97). Observed mean ARR 0.24 (ponesimod) and 0.35",
      "(teriflunomide) relapses/year (Figure 1)."
    )
  )

  paper_specific_parameters <- c(
    "lrbase_ponesimod",
    "lrbase_teriflunomide",
    "cov_edss_rbase_ponesimod",
    "cov_edss_rbase_teriflunomide",
    "cov_wt_rbase_teriflunomide"
  )

  ini({
    # Final estimates: Valenzuela 2022 Table 2. The supplementary ARR control
    # stream carries different $THETA values (0.155, 0.228, 0.627, 0.0841,
    # 0.316, 0.19, 0.481, -0.00925), which are its initial estimates.
    lrbase_ponesimod <- log(0.174)
    label("Mean ARR in the ponesimod arm at the reference covariates (events/year)") # Table 2 'Mean (lambda ARR) ponesimod ARR' = 0.174 (RSE 9.5%); THETA(1)
    lrbase_teriflunomide <- log(0.226)
    label("Mean ARR in the teriflunomide arm at the reference covariates (events/year)") # Table 2 'Mean (lambda ARR) teriflunomide ARR' = 0.226 (RSE 8.9%); THETA(2)
    lovdp <- log(0.639)
    label("Negative-binomial overdispersion; variance = mean + ovdp * mean^2 (unitless)") # Table 2 'Overdispersion' = 0.639 (RSE 20.8%); THETA(3) OVDP
    cov_cual_rbase <- 0.0801
    label("Fractional change in ARR per lesion/year of annualized CUAL above 0.86 (year/lesions)") # Table 2 'CUAL slope' = 0.0801 (RSE 22.3%); THETA(4)
    cov_edss_rbase_ponesimod <- 0.311
    label("Fractional change in the ponesimod mean ARR per baseline EDSS point above 2.5 (unitless)") # Table 2 'EDSSB on ponesimod mean, %/point' = 31.1 (RSE 11.0%); THETA(5)
    cov_edss_rbase_teriflunomide <- 0.147
    label("Fractional change in the teriflunomide mean ARR per baseline EDSS point above 2.5 (unitless)") # Table 2 'EDSSB on teriflunomide mean, %/point' = 14.7 (RSE 31.8%); THETA(6)
    cov_prior_dmt_rbase <- 0.360
    label("Fractional change in both arms' mean ARR with previous disease-modifying therapy (unitless)") # Table 2 'Previous DMT on treatment means, %' = 36.0 (RSE 37.5%); THETA(7)
    cov_wt_rbase_teriflunomide <- -0.00895
    label("Fractional change in the teriflunomide mean ARR per kg of body weight above 69 kg (1/kg)") # Table 2 'Weight on teriflunomide mean, %/kg' = -0.895 (RSE 36.2%); THETA(8)
  })

  model({
    rbase_ponesimod <- exp(lrbase_ponesimod)
    rbase_teriflunomide <- exp(lrbase_teriflunomide)
    ovdp <- exp(lovdp)

    # Supplementary ARR control stream $PRED: multiplicative linear covariate
    # factors, each centred on the cohort median.
    cov_dmt <- 1 + cov_prior_dmt_rbase * PRIOR_DISEASE_MODIFYING_THERAPY
    cov_ponesimod <- (1 + cov_edss_rbase_ponesimod * (SCORE_EDSS - 2.5)) * cov_dmt
    cov_teriflunomide <- (1 + cov_edss_rbase_teriflunomide * (SCORE_EDSS - 2.5)) *
      cov_dmt * (1 + cov_wt_rbase_teriflunomide * (WT - 69))

    # ARR = mean * (1 + (CUAL - 0.86) * slope) (Results Equation; control stream EFF)
    eff_cual <- cov_cual_rbase * (COMBINED_UNIQUE_ACTIVE_LESIONS_RATE - 0.86)
    arr <- (rbase_ponesimod * cov_ponesimod * TRT_PONESIMOD +
      rbase_teriflunomide * cov_teriflunomide * (1 - TRT_PONESIMOD)) * (1 + eff_cual)

    # Expected relapses over t years on study (control stream LAMB, with
    # INSTUDY1 / 365.25 as the observation time t). Place the observation
    # record at the patient's time on study in years.
    lambda <- arr * t
    size <- 1 / ovdp
    relapse_count ~ dnbinomMu(size, lambda)
  })
}
