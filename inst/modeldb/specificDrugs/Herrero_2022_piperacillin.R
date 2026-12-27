Herrero_2022_piperacillin <- function() {
  description <- paste(
    "Three-compartment intravenous population PK model for unbound piperacillin",
    "in serum (central) and subcutaneous tissue interstitial fluid (isf) plus a",
    "peripheral distribution compartment (peripheral1) in 20 septic critically ill",
    "adults without renal impairment (Herrero 2022). Fitted nonparametrically in",
    "Pmetrics to paired unbound serum (ultrafiltration) and subcutaneous",
    "microdialysis data from Udy et al. (2015); total piperacillin was omitted and",
    "tazobactam was not measured. No covariates were included. Intercompartmental",
    "exchange is parameterised directly by first-order rate constants (central <->",
    "isf: Kisf/Kub mapped to k_central_isf/k_isf_central; central <-> peripheral1:",
    "KCP/KPC mapped to k12/k21). Each parameter carries independent log-normal IIV",
    "derived from the Pmetrics nonparametric support-point Mean and CV% in",
    "Supplementary Table S2; residual unexplained variability was not reported and",
    "is carried as fixed(0) on both Cc and Cisf. The paper's in silico closed-loop",
    "PID controller and artificial +/-20% sinusoidal intra-day renal-clearance",
    "perturbation (Supplement S4) are simulation-layer additions, not part of the",
    "fitted PK model.",
    sep = " "
  )
  reference <- paste(
    "Herrero P, Wilson RC, Armiger R, Roberts JA, Holmes A, Georgiou P,",
    "Rawson TM. Closed-loop control of continuous piperacillin delivery: An in",
    "silico study. Front Bioeng Biotechnol. 2022;10:1015389.",
    "doi:10.3389/fbioe.2022.1015389. PMID: 36338121. PMCID: PMC9631830.",
    "PK structure: Figure 2 and Supplementary Material Section 3 Equations",
    "(S9)-(S11). Parameter distributions: Supplementary Material Table S2.",
    "Clinical dataset origin: Udy AA et al. (2015) Crit Care 19:28",
    "(doi:10.1186/s13054-015-0750-y).",
    sep = " "
  )
  vignette <- "Herrero_2022_piperacillin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Issue #482: biological matrix per ODE state.
  # central holds unbound piperacillin amount (mg) in serum; central / vc is the
  # unbound serum concentration Cc (mg/L).
  # isf holds piperacillin amount (mg) in subcutaneous tissue interstitial fluid
  # sampled by CMA 60 microdialysis; isf / visf is Cisf (mg/L). Specimen 'tissue'
  # is the library vocabulary entry for non-brain interstitial fluid (following
  # Mag_2026_ciprofloxacin_isf_dog.R and Krippendorff_2012_zalutumumab_cyno.R).
  # peripheral1 is the unsampled peripheral distribution compartment.
  compartmentData <- list(
    central = list(
      analyte = "piperacillin",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    isf = list(
      analyte = "piperacillin",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "piperacillin",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  # Section 2.1: "Given that only a small number of patients were included in
  # this analysis, co-variate modelling was not performed."
  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 20L,
    n_studies = 1L,
    age_range = "Not reported in Herrero 2022 (adult ICU patients from Udy 2015)",
    weight_range = "Not reported in Herrero 2022",
    sex_female_pct = NA_real_,
    race_ethnicity = "Not reported",
    disease_state = paste(
      "Septic critically ill patients receiving piperacillin-tazobactam.",
      "Patients were excluded if they had renal impairment (plasma creatinine",
      "> 171 umol/L) or required renal replacement therapy (Section 2.1).",
      sep = " "
    ),
    renal_function = paste(
      "Mean creatinine clearance 98.4 mL/min (SD 50.2 mL/min); plasma",
      "creatinine <= 171 umol/L and no renal replacement therapy (Section 2.1).",
      sep = " "
    ),
    dose_range = paste(
      "Source clinical study: 4.5 g IV piperacillin-tazobactam (4,000 mg",
      "piperacillin + 500 mg tazobactam) over 20 min every 6 h (Section 2.1).",
      "In silico controller evaluation: 4,000 mg piperacillin loading or",
      "intermittent 30-min infusions q6h, 4,000 mg/6 h (666.7 mg/h) continuous",
      "infusion, or PID-modulated continuous infusion over 30 h (Section 2.4).",
      sep = " "
    ),
    notes = paste(
      "Paired unbound serum (1 min pre-dose and 20, 40, 60, 210, 360 min",
      "post-dose) and subcutaneous tissue microdialysis (CMA 60, 20 kDa;",
      "1 min pre-dose and 20, 40, 60, 90, 120, 150, 180, 210, 240, 270, 300,",
      "330, 360 min) samples from a single 6-h dosing interval in 20 patients",
      "from Udy et al. (2015) Crit Care 19:28 (Section 2.1; the Data",
      "Availability Statement also references Roberts et al. 2016). Unbound",
      "piperacillin isolated via ultrafiltration (Centrifree 30,000 NMWL) and",
      "assayed by HPLC-MS/MS (LLOQ 1 mg/L); total piperacillin omitted and",
      "tazobactam not measured. Nonparametric population PK fit in Pmetrics",
      "(Neely et al. 2012); full support-point joint density is not published.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # STRUCTURAL PARAMETERS -- Supplementary Material Table S2, 'Mean'
    # column (also summarised rounded in Section 3 Results).
    #
    # Pmetrics nonparametric estimation returns a discrete joint
    # distribution across support points; Table S2 reports only marginal
    # Mean, SD and CV% (no medians or parameter correlations). Following
    # the library's Pmetrics convention (Sime_2019_tazobactam,
    # Setiawan_2023_sulbactam, Hughes_2024_vancomycin_nonparametric), each
    # tabulated mean is encoded as the median of a log-normal marginal
    # (log(mean)). A stochastic cohort therefore has log-normal mean
    # mean * sqrt(1 + CV^2) > mean; see vignette Assumptions and deviations.
    # =====================================================================
    lcl <- log(14.0289)
    label("Clearance of unbound piperacillin from central compartment (L/h)") # Supplement Table S2, row 'Cl': Mean = 14.0289 L/h (SD 8.404177, CV 59.90617%); Section 3: 14.0 (8.4, 59.9%) L/h

    lvc <- log(16.99523)
    label("Apparent central (unbound serum) volume of distribution (L)") # Supplement Table S2, row 'V': Mean = 16.99523 L (SD 7.989557, CV 47.01059%); Section 3: 17.0 (8.0, 47%) L

    lvisf <- log(12.41851)
    label("Apparent subcutaneous interstitial fluid volume of distribution (L)") # Supplement Table S2, row 'Visf': Mean = 12.41851 L (SD 12.75296, CV 102.6932%); Section 3: 12.4 (12.8, 102.7%) L

    lk_central_isf <- log(0.575631)
    label("First-order transfer rate constant from central to ISF, Kisf (1/h)") # Supplement Table S2, row 'kisf': Mean = 0.575631 1/h (SD 0.685547, CV 119.095%); Fig. 2 & Eq. (S9)-(S10)

    lk_isf_central <- log(1.154436)
    label("First-order transfer rate constant from ISF to central, Kub (1/h)") # Supplement Table S2, row 'kub': Mean = 1.154436 1/h (SD 0.561056, CV 48.60004%); Fig. 2 & Eq. (S9)-(S10)

    lk12 <- log(4.439132)
    label("First-order transfer rate constant from central to peripheral1, KCP (1/h)") # Supplement Table S2, row 'KCP': Mean = 4.439132 1/h (SD 6.461858, CV 145.5658%); Fig. 2 & Eq. (S9),(S11)

    lk21 <- log(13.18056)
    label("First-order transfer rate constant from peripheral1 to central, KPC (1/h)") # Supplement Table S2, row 'KPC': Mean = 13.18056 1/h (SD 7.614225, CV 57.76861%); Fig. 2 & Eq. (S9),(S11)

    # =====================================================================
    # INTER-INDIVIDUAL VARIABILITY -- Supplementary Material Table S2,
    # 'CV%' column (= SD / Mean * 100 to 6 significant figures for every
    # row). Converted to log-normal variance via omega^2 = log(1 + CV^2).
    # Support-point correlations are not published, so marginals are
    # encoded as independent.
    # =====================================================================
    etalcl ~ log(1 + 0.5990617^2) # Supplement Table S2 'Cl' CV = 59.90617% (omega^2 = 0.306657)
    etalvc ~ log(1 + 0.4701059^2) # Supplement Table S2 'V' CV = 47.01059% (omega^2 = 0.199669)
    etalvisf ~ log(1 + 1.026932^2) # Supplement Table S2 'Visf' CV = 102.6932% (omega^2 = 0.720077)
    etalk_central_isf ~ log(1 + 1.19095^2) # Supplement Table S2 'kisf' CV = 119.095% (omega^2 = 0.883090)
    etalk_isf_central ~ log(1 + 0.4860004^2) # Supplement Table S2 'kub' CV = 48.60004% (omega^2 = 0.212038)
    etalk12 ~ log(1 + 1.455658^2) # Supplement Table S2 'KCP' CV = 145.5658% (omega^2 = 1.137492)
    etalk21 ~ log(1 + 0.5776861^2) # Supplement Table S2 'KPC' CV = 57.76861% (omega^2 = 0.287972)

    # =====================================================================
    # RESIDUAL UNEXPLAINED VARIABILITY -- Not reported anywhere in Herrero
    # 2022 or Supplementary Material S1-S4 (Pmetrics assay-error polynomial
    # and gamma/lambda not published; the 5% serum error in Section 2.3 is
    # a closed-loop calibration-assay assumption, not a PK fit estimate).
    # Carried as fixed(0) rather than invented (following
    # Sime_2019_tazobactam.R and Janson_2020_cmsulfamidase_rat.R).
    # =====================================================================
    propSd <- fixed(0)
    label("Proportional residual error on unbound serum piperacillin; not reported in source (fraction)") # Not reported in Herrero 2022 or Supplement
    propSd_Cisf <- fixed(0)
    label("Proportional residual error on subcutaneous ISF piperacillin; not reported in source (fraction)") # Not reported in Herrero 2022 or Supplement
  })

  model({
    # 1. Individual PK parameters (Supplementary Table S2)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    visf <- exp(lvisf + etalvisf)
    k_central_isf <- exp(lk_central_isf + etalk_central_isf)
    k_isf_central <- exp(lk_isf_central + etalk_isf_central)
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)

    # 2. Secondary elimination rate constant (Supplement S3: Ke = Cl / V)
    kel <- cl / vc

    # 3. Three-compartment ODE system (Supplement S3 Equations S9-S11; Fig. 2)
    # central = x1 (unbound central amount, mg; IV infusion R(t) via events)
    # isf     = x2 (subcutaneous interstitial fluid amount, mg)
    # peripheral1 = x3 (peripheral compartment amount, mg)
    d/dt(central) <- -(kel + k_central_isf + k12) * central +
      k_isf_central * isf + k21 * peripheral1
    d/dt(isf) <- k_central_isf * central - k_isf_central * isf
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 4. Observations (Figure 2: X(1)/V and X(2)/Visf; mg/L)
    Cc <- central / vc
    Cisf <- isf / visf

    Cc ~ prop(propSd)
    Cisf ~ prop(propSd_Cisf)
  })
}
