Yuan_2026_amivantamab <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous amivantamab (EGFR-MET",
    "bispecific antibody) with parallel linear and Michaelis-Menten elimination,",
    "fitted to pooled CHRYSALIS and PAPILLON data (N = 639 patients with",
    "EGFR-mutated non-small cell lung cancer, 16,321 serum concentrations) and",
    "externally validated in MARIPOSA-2 (N = 123; 1,106 observations).",
    "Includes power covariate effects of baseline body weight on CL, Vc, and Vp",
    "(referenced to 60 kg), baseline age (ref 63 years) and serum albumin (ref",
    "40 g/L) on CL, and male sex multiplicative shifts on CL (+23.6%) and Vc",
    "(+15.0%) relative to the female reference. Supports weight-tiered IV Q2W",
    "(monotherapy) and Q3W (in combination with carboplatin-pemetrexed) dosing",
    "with an 80 kg weight cutoff (Yuan 2026).",
    sep = " "
  )
  reference <- paste(
    "Yuan D, Bishop CJ, Mehta J, Zhou W, Zhang L, Zhou J, Venkatasubramanian R,",
    "Yu A, Agrawal T, Shah S, Baig M, Bauml JM, Kambuj P, Ojeda LC, Clemens PL,",
    "Haddish-Berhane N, Su Y, Samtani M. Development of the Weight-Tiered Q3W",
    "Regimen of Amivantamab in Combination With Carboplatin-Pemetrexed in",
    "EGFR-Mutated Non-Small Cell Lung Cancer. CPT Pharmacometrics Syst",
    "Pharmacol. 2026;15(6):e70263. doi:10.1002/psp4.70263. PMID: 42166539.",
    "PMCID: PMC13239558.",
    sep = " "
  )
  vignette <- "Yuan_2026_amivantamab"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central     = list(analyte = "amivantamab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "amivantamab", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description        = "Baseline body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Baseline body weight. Power scaling (WT / 60)^0.531 on linear CL and shared exponent (WT / 60)^0.468 on Vc and Vp (Yuan 2026 Table S3 and Supplement NONMEM control stream). Pooled CHRYSALIS + PAPILLON range 35.4-140 kg (CHRYSALIS median 60.2 kg; PAPILLON median 64.0 kg).",
      source_name        = "WT"
    ),
    SEXF = list(
      description        = "Biological sex indicator (1 = female, 0 = male)",
      units              = "(binary)",
      type               = "binary",
      reference_category = "1 (female; 60.6% of pooled CHRYSALIS + PAPILLON estimation dataset)",
      notes              = "Source NONMEM column SEX is coded 0 = male, 1 = female (identical orientation to canonical SEXF; confirmed in Supplement NONMEM $PK and R code comments). Female (SEXF = 1) is the reference category; male (SEXF = 0) applies multiplicative shifts (1 + e_sexf_cl * (1 - SEXF)) on CL (+23.6%) and (1 + e_sexf_vc * (1 - SEXF)) on Vc (+15.0%), matching NONMEM IF (SEX.EQ.0) SEXCL = 1 + THETA(9) and IF (SEX.EQ.0) SEXV1 = 1 + THETA(11).",
      source_name        = "SEX"
    ),
    AGE = list(
      description        = "Baseline age",
      units              = "years",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Baseline age. Power scaling (AGE / 63)^(-0.241) on linear CL (Yuan 2026 Table S3 and Supplement NONMEM control stream). Pooled CHRYSALIS + PAPILLON range 27.0-87.0 years (CHRYSALIS median 63.0 years; PAPILLON median 62.0 years).",
      source_name        = "AGE"
    ),
    ALB = list(
      description        = "Baseline serum albumin",
      units              = "g/L",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Baseline serum albumin. Power scaling (ALB / 40)^(-0.489) on linear CL (Yuan 2026 Table S3 and Supplement NONMEM control stream). Pooled CHRYSALIS + PAPILLON range 23.0-52.8 g/L (median 40.0 g/L in both CHRYSALIS and PAPILLON).",
      source_name        = "ALB"
    )
  )

  covariatesDataExcluded <- list(
    RACE = list(
      description        = "Race category",
      units              = "(categorical)",
      type               = "categorical",
      reference_category = NULL,
      notes              = "Explored in covariate analysis (Yuan 2026 Methods and Results) and excluded during backward elimination (p > 0.001); no clinically meaningful impact on amivantamab exposure (Figure 2).",
      source_name        = "RACE"
    ),
    CONMED_CHEMO = list(
      description        = "Concomitant carboplatin-pemetrexed chemotherapy indicator",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (amivantamab monotherapy)",
      notes              = "Explored in covariate analysis (combination with chemotherapy yes/no; Yuan 2026 Methods and Results) and excluded during backward elimination (p > 0.001); AUC3weeks,ss GMR = 1.01 (90% CI 0.94-1.09) in Figure 2.",
      source_name        = "REGM"
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 639L,
    n_studies      = 2L,
    n_observations = 16321L,
    age_range      = "27.0-87.0 years",
    age_median     = "63.0 years (CHRYSALIS); 62.0 years (PAPILLON); 62.0 years (MARIPOSA-2)",
    weight_range   = "35.4-140 kg",
    weight_median  = "60.2 kg (CHRYSALIS); 64.0 kg (PAPILLON); 62.3 kg (MARIPOSA-2)",
    sex_female_pct = 60.6,
    race_ethnicity = c(
      Asian = 60.6,
      White = 32.1,
      Black_AfricanAmerican = 2.5,
      AmericanIndian_AlaskanNative = 0.2,
      Other_Missing = 4.7
    ),
    albumin_range  = "23.0-52.8 g/L (median 40.0 g/L)",
    disease_state  = "Locally advanced or metastatic EGFR-mutated non-small cell lung cancer (NSCLC): Exon 20 insertion mutations (CHRYSALIS, PAPILLON) and Exon 19 deletion or Exon 21 L858R substitution mutations after osimertinib failure (MARIPOSA-2).",
    dose_range     = "CHRYSALIS monotherapy: 140-1750 mg IV QW (Cycle 1) then Q2W (approved Q2W: 1050 mg for WT < 80 kg, 1400 mg for WT >= 80 kg). ACP Q3W regimen (CHRYSALIS, PAPILLON, MARIPOSA-2): 1400 mg (< 80 kg) or 1750 mg (>= 80 kg) IV QW for first 4 weeks (first dose split 350 mg C1D1 + remainder C1D2), then 1750 mg (< 80 kg) or 2100 mg (>= 80 kg) IV Q3W starting at Week 7 (Cycle 3 Day 1), infused over 2 h.",
    regions        = "Multinational (CHRYSALIS NCT02609776, PAPILLON NCT04538664, MARIPOSA-2 NCT04988295)",
    notes          = "Demographics from Yuan 2026 Supplement Table S2. Estimation dataset pooled CHRYSALIS (N = 433: 413 monotherapy + 20 ACP) and PAPILLON (N = 206: 151 ACP + 55 crossover monotherapy) totaling N = 639 patients and 16,321 measurable serum concentrations (0.8% post-treatment BLQ omitted via M1). External validation used MARIPOSA-2 ACP (N = 123; 1,106 observations). Reference patient: female, 60 kg, 63 years, baseline albumin 40 g/L."
  )

  ini({
    # Structural PK parameters at the reference patient (female, WT = 60 kg,
    # AGE = 63 years, ALB = 40 g/L). Final estimates from Yuan 2026 Table S3.
    lcl   <- log(0.00956); label("Linear clearance for reference patient (L/h)")                    # Table S3: CL = 0.00956 L/h (SE 0.000246, RSE 2.58%)
    lvc   <- log(2.51);    label("Central volume of distribution for reference patient (L)")        # Table S3: V1 = 2.51 L (SE 0.0361, RSE 1.44%)
    lvp   <- log(2.25);    label("Peripheral volume of distribution for 60 kg reference (L)")       # Table S3: V2 = 2.25 L (SE 0.0752, RSE 3.34%)
    lq    <- log(0.125);   label("Intercompartmental clearance (L/h)")                              # Table S3: Q = 0.125 L/h (SE 0.0147, RSE 11.7%)
    lvmax <- log(0.596);   label("Maximum velocity of nonlinear Michaelis-Menten clearance (mg/h)") # Table S3: Vmax = 0.596 mg/h (SE 0.0635, RSE 10.7%)
    lkm   <- log(3.71);    label("Michaelis-Menten constant (ug/mL)")                               # Table S3: Km = 3.71 ug/mL (SE 1.61, RSE 43.3%)

    # Covariate effects. Final estimates from Yuan 2026 Table S3 and Supplement NONMEM $PK.
    e_wt_cl    <- 0.531;   label("Power exponent of baseline body weight on CL (unitless)")         # Table S3: Weight on CL = 0.531 (SE 0.0577, RSE 10.9%)
    e_wt_vc_vp <- 0.468;   label("Shared power exponent of baseline body weight on Vc and Vp (unitless)") # Table S3: Weight on V1 and V2 = 0.468 (SE 0.0467, RSE 9.98%)
    e_sexf_cl  <- 0.236;   label("Fractional change in CL for male vs female reference (fraction)") # Table S3: Sex Male on CL = 0.236 (SE 0.0328, RSE 13.9%); applied to (1 - SEXF)
    e_sexf_vc  <- 0.150;   label("Fractional change in Vc for male vs female reference (fraction)") # Table S3: Sex Male on V1 = 0.150 (SE 0.0261, RSE 17.4%); applied to (1 - SEXF)
    e_age_cl   <- -0.241;  label("Power exponent of baseline age on CL (unitless)")                 # Table S3: Age on CL = -0.241 (SE 0.0555, RSE 23.0%)
    e_alb_cl   <- -0.489;  label("Power exponent of baseline serum albumin on CL (unitless)")       # Table S3: Albumin on CL = -0.489 (SE 0.115, RSE 23.5%)

    # Inter-individual variability (diagonal OMEGA on CL, V1, V2; Vmax ETA fixed to 0 in NONMEM $OMEGA).
    # Table S3 reports log-normal variances and CV% = 100 * sqrt(exp(var) - 1).
    etalcl ~ 0.0718   # Table S3 'IIV CL' variance = 0.0718 (SE 0.0073, RSE 10.2%, CV 27.3%, shrinkage 7.4%)
    etalvc ~ 0.0463   # Table S3 'IIV V1' variance = 0.0463 (SE 0.00772, RSE 16.7%, CV 21.8%, shrinkage 11.4%)
    etalvp ~ 0.258    # Table S3 'IIV V2' variance = 0.258 (SE 0.0477, RSE 18.5%, CV 54.3%, shrinkage 20.8%)

    # Residual unexplained variability: additive on natural-log concentration scale
    # (Supplement NONMEM $ERROR: IPRED = LOG(F); Y = IPRED + EPS(1)), equivalent to lnorm(expSd).
    # Table S3 reports variance = 0.0542 (SE 0.00235, RSE 4.33%, CV 23.6%, shrinkage 4.5%); SD = sqrt(0.0542) = 0.2328.
    expSd <- sqrt(0.0542); label("Log-scale residual error SD (unitless)")                          # Table S3: Residual (additive on log scale) variance = 0.0542 (SD = 0.2328, CV 23.6%)
  })

  model({
    # 1. Derived covariate terms (Supplement NONMEM $PK and Table S3 footnotes)
    wt_cl    <- (WT / 60)^e_wt_cl
    wt_vc_vp <- (WT / 60)^e_wt_vc_vp
    age_cl   <- (AGE / 63)^e_age_cl
    alb_cl   <- (ALB / 40)^e_alb_cl
    sex_cl   <- 1 + e_sexf_cl * (1 - SEXF)
    sex_vc   <- 1 + e_sexf_vc * (1 - SEXF)

    # 2. Individual PK parameters
    cl   <- exp(lcl + etalcl) * wt_cl * sex_cl * age_cl * alb_cl
    vc   <- exp(lvc + etalvc) * wt_vc_vp * sex_vc
    vp   <- exp(lvp + etalvp) * wt_vc_vp
    q    <- exp(lq)
    vmax <- exp(lvmax)
    km   <- exp(lkm)

    # 3. Micro-constants and concentration
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    Cc  <- central / vc

    # 4. ODE system (Supplement NONMEM $DES; 1 mg / 1 L = 1 mg/L = 1 ug/mL)
    d/dt(central)     <- -kel * central - vmax * Cc / (km + Cc) - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-                                          k12 * central - k21 * peripheral1

    # 5. Residual error (log-transform-both-sides: log(Y) = log(Cc) + eps, eps ~ N(0, expSd^2))
    Cc ~ lnorm(expSd)
  })
}
