Xu_2009_golimumab <- function() {
  description <- "One-compartment population PK model with first-order subcutaneous absorption and elimination for golimumab in adults with active psoriatic arthritis (GO-REVEAL phase 3 study; Xu 2009). Apparent clearance (CL/F) scales with body weight (reference 70 kg), baseline C-reactive protein (reference 0.6 mg/dL), anti-golimumab antibody status, and smoking status; apparent volume of distribution (V/F) scales with body weight (reference 70 kg). Correlated log-normal IIV on CL/F and V/F; proportional residual error with log-normal between-subject variability."
  reference <- "Xu Z, Vu T, Lee H, Hu C, Ling J, Yan H, Baker D, Beutler A, Pendley C, Wagner C, Davis HM, Zhou H. Population Pharmacokinetics of Golimumab, an Anti-Tumor Necrosis Factor-alpha Human Monoclonal Antibody, in Patients With Psoriatic Arthritis. J Clin Pharmacol. 2009;49(9):1056-1070. doi:10.1177/0091270009339192"
  vignette <- "Xu_2009_golimumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    depot = list(
      analyte = "golimumab",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "golimumab",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline body weight (source column WGT). Power scaling (WT / 70)^0.778 on CL/F and (WT / 70)^0.805 on V/F (Xu 2009 Table II footnotes d and e). Cohort mean +/- SD 85.4 +/- 19.8 kg, range 43.0-191.0 kg (Table I), IQR 70-97 kg (Results p. 1062).",
      source_name = "WGT"
    ),
    CRP = list(
      description = "Baseline C-reactive protein (standard assay)",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline (time-fixed) standard-assay serum C-reactive protein in mg/dL (source column CRP). Power scaling (CRP / 0.6)^0.0575 on CL/F where 0.6 mg/dL is the cohort median (Xu 2009 Table II footnote d and Results p. 1063). Cohort mean +/- SD 1.3 +/- 1.6 mg/dL, range 0.3-12.1 mg/dL (Table I), IQR 0.4-2.5 mg/dL (Results p. 1063). Must be strictly positive (> 0).",
      source_name = "CRP"
    ),
    ADA_POS = list(
      description = "Anti-golimumab antibody status indicator (1 = positive at any visit through week 24, 0 = negative)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (antibody-to-golimumab negative)",
      notes = "Subject-level binary indicator (source column IRP): 1 if antibodies to golimumab were detected by bridging enzyme immunoassay at any visit through week 24, 0 otherwise (Methods p. 1058). Multiplicative factor 1.10^ADA_POS on CL/F (Table II footnote d). Cohort prevalence 10/337 (3.0%, Table I).",
      source_name = "IRP"
    ),
    SMOKE = list(
      description = "Current smoking status indicator at baseline (1 = current smoker, 0 = nonsmoker)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (nonsmoker)",
      notes = "Baseline binary smoking status indicator (source column SMOK): 1 = current smoker, 0 = nonsmoker. Multiplicative factor 1.13^SMOKE on CL/F (Xu 2009 Table II footnote d and Results p. 1064). Cohort prevalence 61/337 (18.1%, Table I).",
      source_name = "SMOK"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 337L,
    n_observations = 2029L,
    n_studies = 1L,
    age_range = "20.0-78.0 years",
    age_mean = "46.8 +/- 10.6 years",
    weight_range = "43.0-191.0 kg",
    weight_mean = "85.4 +/- 19.8 kg (IQR 70-97 kg)",
    sex_female_pct = 40.1,
    race_ethnicity = c(Caucasian = 96.7, Black = 0.6, Asian = 2.1, Other = 0.6),
    disease_state = "Active psoriatic arthritis (PsA) for at least 6 months despite DMARD or NSAID therapy, with rheumatoid factor-negative arthritis (>=3 swollen and >=3 tender joints) and active plaque psoriasis (>=2 cm lesion)",
    dose_range = "50 mg or 100 mg SC every 4 weeks (weeks 0, 4, 8, 12, 16, and 20) in the 24-week placebo-controlled period of GO-REVEAL, with blinded early escape at week 16 (placebo to 50 mg; 50 mg to 100 mg)",
    regions = "Multicenter (58 sites; GO-REVEAL phase 3 study)",
    co_medication = "Concomitant NSAIDs 74.5% (n = 251), methotrexate 49.0% (n = 165), oral corticosteroids <=10 mg/day prednisone-equivalent 15.7% (n = 53)",
    notes = "Baseline demographics from Xu 2009 Table I (n = 337 patients receiving >=1 golimumab dose with >=1 measurable serum concentration out of 405 enrolled; 2029 serum samples, mean 6.0 +/- 2.5 samples/patient, electrochemiluminescence immunoassay LLOQ 0.2 ug/mL). Baseline CRP mean 1.3 +/- 1.6 mg/dL (median 0.6, IQR 0.4-2.5, range 0.3-12.1 mg/dL); ADA-positive 3.0% (n = 10); current smokers 18.1% (n = 61). Additional covariates screened but not retained in the final model: BSA, age, sex, race, PsA duration, PASI, DAS28, swollen and tender joint counts, ALT, AST, albumin, creatinine clearance, WBC, concomitant NSAIDs/MTX/corticosteroids, diabetes mellitus, hypertension, hyperlipidemia, alcohol use, and early escape status."
  )

  ini({
    # Structural PK parameters -- Xu 2009 Table II (p. 1062) and Results (p. 1062)
    # Reference subject: WT = 70 kg, CRP = 0.6 mg/dL, ADA_POS = 0, SMOKE = 0
    lka <- log(0.908); label("First-order subcutaneous absorption rate constant Ka (1/day)") # Table II, row 'Ka, day^-1' = 0.908 (SE 0.121, Results p. 1062; bootstrap 95% CI 0.701-1.170)
    lcl <- log(1.38);  label("Apparent clearance CL/F at 70 kg, CRP 0.6 mg/dL, ADA-negative, nonsmoker (L/day)") # Table II, row 'CL/F, L/d' = 1.38 (SE 0.04, Results p. 1062; bootstrap 95% CI 1.30-1.47)
    lvc <- log(24.9);  label("Apparent volume of distribution V/F at 70 kg (L)") # Table II, row 'V/F, L' = 24.9 (SE 1.04, Results p. 1062; bootstrap 95% CI 22.7-26.9)

    # Covariate effects -- Xu 2009 Table II and footnotes d and e (p. 1062)
    cov_wt_cl      <- 0.778;  label("Power exponent of body weight (WT/70) on CL/F (unitless)") # Table II, row 'WGT on CL/F' = 0.778 (bootstrap 95% CI 0.538-1.030)
    cov_crp_cl     <- 0.0575; label("Power exponent of baseline CRP (CRP/0.6) on CL/F (unitless)") # Table II, row 'CRP on CL/F' = 0.0575 (bootstrap 95% CI 0.0300-0.0859)
    cov_ada_pos_cl <- 1.10;   label("Multiplicative factor on CL/F for anti-golimumab antibody-positive patients (unitless)") # Table II, row 'IRP on CL/F' = 1.10 (bootstrap 95% CI 0.91-1.37)
    cov_smoke_cl   <- 1.13;   label("Multiplicative factor on CL/F for current smokers (unitless)") # Table II, row 'SMOK on CL/F' = 1.13 (bootstrap 95% CI 1.06-1.20)
    cov_wt_vc      <- 0.805;  label("Power exponent of body weight (WT/70) on V/F (unitless)") # Table II, row 'WGT on V/F' = 0.805 (bootstrap 95% CI 0.451-1.160)

    # Inter-individual variability -- Xu 2009 Table II and footnote c (p. 1062)
    # Footnote c defines BSV CV% = sqrt(variance) * 100%, so omega^2 = (CV%/100)^2:
    #   CL/F BSV = 37.6% -> omega^2 = 0.376^2 = 0.141376
    #   V/F  BSV = 37.9% -> omega^2 = 0.379^2 = 0.143641
    #   Correlation(CL/F, V/F) = 0.877 -> cov = 0.877 * 0.376 * 0.379 = 0.124976
    #   BSV on proportional residual error = 13.3% -> omega^2 = 0.133^2 = 0.017689
    #   BSV on Ka was not estimated (NE) due to sparse absorption-phase sampling.
    etalcl + etalvc ~ c(0.141376, 0.124976, 0.143641) # Table II: CL/F BSV 37.6% CV, V/F BSV 37.9% CV, correlation 0.877 (footnote c: CV% = sqrt(variance)*100%)
    etapropSd       ~ 0.017689                        # Table II: BSV on proportional residual variability 13.3% CV (0.133^2 = 0.017689; bootstrap 95% CI 5.4-21.4%)

    # Residual error -- Xu 2009 Table II (p. 1062) and Methods Variability Model (p. 1058)
    propSd <- 0.292; label("Proportional residual error SD before per-patient modifier (fraction)") # Table II, row 'Proportional residual variability, CV%' = 29.2% (bootstrap 95% CI 27.7-30.6%)
  })

  model({
    # 1. Covariate effects (Xu 2009 Table II footnotes d and e, p. 1062)
    wt_cl    <- (WT / 70)^cov_wt_cl
    crp_cl   <- (CRP / 0.6)^cov_crp_cl
    ada_cl   <- cov_ada_pos_cl^ADA_POS
    smoke_cl <- cov_smoke_cl^SMOKE
    wt_vc    <- (WT / 70)^cov_wt_vc

    # 2. Individual PK parameters
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * wt_cl * crp_cl * ada_cl * smoke_cl
    vc <- exp(lvc + etalvc) * wt_vc

    # 3. Micro-constant
    kel <- cl / vc

    # 4. One-compartment ODE system with first-order SC absorption
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # 5. Serum concentration (mg / L = ug/mL) and proportional residual error with BSV
    # Methods Variability Model (p. 1058) and Results (p. 1061): Y_ij = C_ij + C_ij * eps_ij * exp(eta_j)
    Cc <- central / vc
    propSd_i <- propSd * exp(etapropSd)
    Cc ~ prop(propSd_i)
  })
}
