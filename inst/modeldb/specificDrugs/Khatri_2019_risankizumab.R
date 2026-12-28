Khatri_2019_risankizumab <- function() {
  description <- "Two-compartment population PK model of risankizumab (anti-IL-23 p19 mAb) with first-order SC absorption, refit to pooled global and Japanese phase 1-3 data in healthy subjects and patients with plaque, generalized pustular, or erythrodermic psoriasis (Khatri 2019)"
  reference <- paste(
    "Khatri A, Eckert D, Oberoi R, Suleiman A, Pang Y, Cheng L, Othman AA.",
    "Pharmacokinetics of Risankizumab in Asian Healthy Subjects and Patients",
    "With Moderate to Severe Plaque Psoriasis, Generalized Pustular Psoriasis,",
    "and Erythrodermic Psoriasis. J Clin Pharmacol. 2019;59(12):1656-1668.",
    "doi:10.1002/jcph.1473.",
    sep = " "
  )
  vignette <- "Khatri_2019_risankizumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
  dosing <- c("depot", "central")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL, Vc, and Vp, normalized as WT/70. Khatri 2019 reports the typical values 'for a typical 70-kg patient' (Results, Population Pharmacokinetics); the 70 kg reference is inherited from the Suleiman 2019 model (Sect. 2.3: 'median was used except for bodyweight where 70 kg was used as a reference').",
      source_name = "WT"
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL, normalized as ALB/44. Reference value inherited from the Suleiman 2019 model (all-subject median, Suleiman 2019 Table 2); also the all-subject median of the Khatri 2019 pooled data set (Table 1).",
      source_name = "ALB"
    ),
    CREAT = list(
      description = "Baseline serum creatinine",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL, normalized as CREAT/76. Reference value inherited from the Suleiman 2019 model (all-subject median, Suleiman 2019 Table 2). The Khatri 2019 pooled data set has an all-subject median of 75 umol/L (Table 1); Khatri 2019 does not restate the normalizer, so the upstream value is kept (the difference changes typical CL by 0.3%).",
      source_name = "CREAT"
    ),
    CRP = list(
      description = "Baseline high-sensitivity C-reactive protein (hs-CRP assay; baseline, time-fixed per subject)",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL, normalized as CRP/2.8. Reference value inherited from the Suleiman 2019 model (all-subject median, Suleiman 2019 Table 2); also the all-subject median in Khatri 2019 Table 1. Source column 'hs-CRP' maps to the canonical CRP covariate.",
      source_name = "hs-CRP"
    ),
    ADA_TITER = list(
      description = "Antidrug-antibody reciprocal-dilution titer at the matched PK sample time. Linear-titer convention: 0 = ADA negative.",
      units = "(reciprocal dilution)",
      type = "continuous",
      negative_value = 0,
      notes = paste(
        "Threshold effect on CL: CL increases by 43.1% once ADA_TITER >= 128 (Khatri 2019 Table 5 and Results; threshold form from Suleiman 2019 Eq. 8). Titers below 128, including 0 / negative, are the reference.",
        "Reference as the source reports it: 0 (ADA negative)."
      ),
      source_name = "ADA titer"
    )
  )

  covariatesDataExcluded <- list(
    RACE_ASIAN = list(
      description = "Asian race indicator (Japanese / Chinese ethnicity)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (white and others)",
      notes = "Screened but not retained: in the population PK analyses body weight, but not race, correlated with risankizumab clearance (Khatri 2019 Discussion); the 20-30% higher exposures in Asian subjects are attributed to their lower body weight."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "risankizumab", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "risankizumab", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "risankizumab", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 2095L,
    n_studies = 9L,
    n_healthy = 67L,
    n_psoriasis = 2028L,
    age_range = "18-85 years",
    age_median = "48 years",
    weight_range = "38.5-193 kg",
    weight_median = "85.5 kg",
    sex_female_pct = 28,
    race_ethnicity = c(White_and_other = 75, Asian = 25),
    disease_state = "Moderate-to-severe plaque psoriasis (n = 2011), generalized pustular psoriasis (n = 8), erythrodermic psoriasis (n = 9), and healthy volunteers (n = 67).",
    dose_range = "Single 18, 90, 300 mg SC and 200, 600, 1200 mg IV (2-h infusion) in healthy subjects; 75 or 150 mg SC at weeks 0 and 4 then every 12 weeks in Japanese patients; plus the global phase 1-3 dose range (0.01-5 mg/kg IV, 0.25-1 mg/kg SC, 18-300 mg SC; 150 mg SC weeks 0, 4, q12w in phase 3).",
    regions = "Global (North America, Europe, East Asia); 236 Japanese patients from Japanese and global phase 2/3 studies.",
    notes = "Demographics from Khatri 2019 Table 1 ('All Subjects in Phase 1 to 3 Studies Included in the Data Set'). Pooled data: study 1 (phase 1 in healthy white, Japanese and Chinese subjects), Japan study 2 (phase 2/3 plaque psoriasis, n = 167), Japan study 3 (phase 3 GPP n = 8 / EP n = 9), and the global phase 1, phase 2 and four phase 3 trials (UltIMMa-1, UltIMMa-2, IMMvent, IMMhance). Median baseline albumin 44 g/L, creatinine 75 umol/L, hs-CRP 2.8 mg/L; 33 subjects had an ADA titer >= 128."
  )

  ini({
    # Structural parameters, Khatri 2019 Table 5 (updated model fit to global +
    # Japan data). Typical values are for the reference subject: 70 kg, ALB 44 g/L,
    # CREAT 76 umol/L, CRP 2.8 mg/L, ADA titer < 128, phase 3 drug supply.
    lcl <- log(0.244); label("Clearance (L/day)") # Khatri 2019 Table 5: CL 0.244 L/d
    lvc <- log(4.87); label("Central volume of distribution (L)") # Khatri 2019 Table 5: Vc 4.87 L
    lka <- log(0.230); label("First-order SC absorption rate constant (1/day)") # Khatri 2019 Table 5: Ka 0.230 1/d
    lq <- log(0.648); label("Intercompartmental clearance (L/day)") # Khatri 2019 Table 5: Q 0.648 L/d
    lvp <- log(4.25); label("Peripheral volume of distribution (L)") # Khatri 2019 Table 5: Vp 4.25 L

    # Absolute SC bioavailability, logit scale (Table 5 footnote d: logit 2.09 ->
    # F = 0.89), for the SC formulation of the global phase 3 and Japan phase 2/3
    # studies (footnote c).
    logitfdepot <- 2.09; label("Logit of absolute SC bioavailability, phase 3 drug supply (unitless)") # Khatri 2019 Table 5 footnote d

    # Power covariate exponents (Khatri 2019 Table 5).
    cov_wt_cl <- 0.935; label("Power exponent of body weight on CL (unitless)") # Khatri 2019 Table 5
    cov_wt_vc <- 1.18; label("Power exponent of body weight on Vc (unitless)") # Khatri 2019 Table 5
    cov_wt_vp <- 0.360; label("Power exponent of body weight on Vp (unitless)") # Khatri 2019 Table 5
    cov_alb_cl <- -0.717; label("Power exponent of serum albumin on CL (unitless)") # Khatri 2019 Table 5
    cov_creat_cl <- -0.242; label("Power exponent of serum creatinine on CL (unitless)") # Khatri 2019 Table 5
    cov_crp_cl <- 0.044; label("Power exponent of hs-CRP on CL (unitless)") # Khatri 2019 Table 5

    # ADA titer threshold effect on CL (threshold 128).
    cov_ada_cl <- 0.431; label("Proportional increase in CL for ADA titer >= 128 (fraction)") # Khatri 2019 Table 5

    # IIV variances (exponential error model) from Khatri 2019 Table 5. The
    # CL-Vc row is labelled '% correlation' but its value (0.031, bootstrap CI
    # -0.0004 to 0.051) is a covariance: 0.031 / sqrt(0.055 * 0.111) = 0.40,
    # matching the 39% correlation of the Suleiman 2019 model.
    etalcl + etalvc ~ c(0.055, 0.031, 0.111) # Khatri 2019 Table 5: IIV CL 0.055, cov 0.031, IIV Vc 0.111
    etalka ~ 0.336 # Khatri 2019 Table 5: IIV Ka 0.336
    etalogitfdepot ~ 0.489 # Khatri 2019 Table 5: IIV F 0.489, additive in logit domain

    # Proportional residual error: variance 0.036 -> SD sqrt(0.036) = 0.190.
    propSd <- 0.190; label("Proportional residual error (fraction)") # Khatri 2019 Table 5: variance 0.036
  })
  model({
    # ADA threshold effect (Suleiman 2019 Eq. 8, Titer_threshold = 128).
    ada_eff <- 1 + cov_ada_cl * (ADA_TITER >= 128)

    cl <- exp(lcl + etalcl) *
      (WT / 70)^cov_wt_cl *
      (ALB / 44)^cov_alb_cl *
      (CREAT / 76)^cov_creat_cl *
      (CRP / 2.8)^cov_crp_cl *
      ada_eff
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    vp <- exp(lvp) * (WT / 70)^cov_wt_vp
    q <- exp(lq)
    ka <- exp(lka + etalka)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Absolute SC bioavailability on the logit scale with additive IIV.
    fdepot <- expit(logitfdepot + etalogitfdepot)
    f(depot) <- fdepot

    # mg / L = ug/mL
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
