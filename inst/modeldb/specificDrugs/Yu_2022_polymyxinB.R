Yu_2022_polymyxinB <- function() {
  description <- paste(
    "Two-compartment intravenous population PK model for polymyxin B in pooled",
    "Chinese patients with carbapenem-resistant Klebsiella pneumoniae bloodstream",
    "infection (BSI) and healthy Chinese subjects (Yu 2022). Disease state enters",
    "central volume V1 via 38.6 * 0.371^(1 + DIS_HEALTHY) (giving 14.32 L in BSI",
    "patients and 5.31 L in healthy subjects) and age enters peripheral volume V2",
    "as a power function centered at 33 years with exponent 1.67. Exponential",
    "inter-individual variability on CL, V1, and V2 (BSV on Q fixed to 0);",
    "proportional residual error.",
    sep = " "
  )
  reference <- paste(
    "Yu Z, Liu X, Du X, Chen H, Zhao F, Zhou Z, Wang Y, Zheng Y, Bergen PJ,",
    "Li X, Sun R, Fang L, Li W, Fan Y, Wu H, Guo B, Li J, Yu Y, Zhang J.",
    "Pharmacokinetics/pharmacodynamics of polymyxin B in patients with",
    "bloodstream infection caused by carbapenem-resistant Klebsiella pneumoniae.",
    "Front Pharmacol. 2022;13:975066.",
    "doi:10.3389/fphar.2022.975066. PMID 36588676. PMCID PMC9800617.",
    "Supplement DataSheet1.PDF doi:10.3389/fphar.2022.975066.s001.",
    "Pooled healthy-subject PK data from Liu et al. (2021) J Infect 82:207-215,",
    "doi:10.1016/j.jinf.2021.01.006 (PMID 33453286).",
    sep = " "
  )
  vignette <- "Yu_2022_polymyxinB"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # What each ODE state holds, in what amount units, in what biological matrix.
  # Verified against Yu 2022: Methods ('Determination of polymyxin B
  # concentrations in blood samples') collects EDTA-K2 plasma and measures
  # total polymyxin B as the molar sum of polymyxin B1 (including B1-Ile) and
  # polymyxin B2 by LC-MS/MS in mg/L; Results ('Population PK and PK/PD
  # analysis') and Figure 2A specify a two-compartment IV disposition model.
  compartmentData <- list(
    central     = list(analyte = "polymyxinB", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "polymyxinB", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    DIS_HEALTHY = list(
      description        = "Healthy-participant indicator (1 = healthy Chinese subject from Liu et al. 2021, 0 = Chinese patient with CRKP bloodstream infection from Yu et al. 2022).",
      units              = "(binary)",
      type               = "categorical",
      reference_category = "0 (CRKP bloodstream infection patient)",
      notes              = "Yu 2022 Methods ('PK analyses and population pharmacokinetic modeling') and Figure 2 caption define source covariate DIS = 1 for BSI patients and DIS = 2 for healthy subjects, entering central volume as V1,ind = 38.6 * 0.371^DIS (Figure 2A, Table 5). Mapped without direction inversion via DIS_HEALTHY = DIS - 1 (0 = BSI patient, 1 = healthy subject); model() reconstructs dis_code <- 1 + DIS_HEALTHY so Table 5 values V1 = 38.6 L and theta_DIS = 0.371 apply verbatim (giving typical V1 = 14.32 L for BSI patients and 5.31 L for healthy subjects).",
      source_name        = "DIS"
    ),
    AGE = list(
      description        = "Subject age",
      units              = "years",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Applied as a power covariate on peripheral volume V2 centered at 33 years: V2,ind = 7.13 * (AGE / 33)^1.67 (Figure 2A and Table 5). BSI patient cohort median 68 (IQR 63-73) years (Table 2); pooled reference 33 years reflects inclusion of younger healthy adults from Liu et al. (2021).",
      source_name        = "AGE"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units       = "(binary)",
      type        = "categorical",
      notes       = "Yu 2022 Methods: sex screened during stepwise covariate modeling (forward p < 0.05, backward p < 0.001) and not retained. BSI cohort (Table 2): 2 female (22%), 7 male (78%)."
    ),
    WT = list(
      description = "Total body weight",
      units       = "kg",
      type        = "continuous",
      notes       = "Yu 2022 Methods and Discussion: body weight screened during stepwise covariate modeling and not retained (narrow BSI weight range, Table 2 median 60 kg, IQR 55-65 kg)."
    ),
    HT = list(
      description = "Height",
      units       = "cm",
      type        = "continuous",
      notes       = "Yu 2022 Methods: height screened during stepwise covariate modeling and not retained."
    ),
    BMI = list(
      description = "Body mass index",
      units       = "kg/m^2",
      type        = "continuous",
      notes       = "Yu 2022 Methods: BMI screened during stepwise covariate modeling and not retained. BSI cohort (Table 2): median 22.2 (IQR 17.6-24.4) kg/m^2."
    ),
    CRCL = list(
      description = "Creatinine clearance",
      units       = "mL/min",
      type        = "continuous",
      notes       = "Yu 2022 Methods and Discussion: CLcr screened during stepwise covariate modeling and not retained (polymyxin B is predominantly non-renally cleared). BSI cohort (Table 2): median 89 (IQR 68-106) mL/min; inclusion criterion eGFR 60-120 mL/min."
    ),
    ALB = list(
      description = "Serum albumin concentration",
      units       = "g/L",
      type        = "continuous",
      notes       = "Yu 2022 Methods: albumin screened during stepwise covariate modeling and not retained. BSI cohort (Table 2): median 28.8 (IQR 26.9-30.3) g/L."
    ),
    HGB = list(
      description = "Hemoglobin concentration",
      units       = "g/L",
      type        = "continuous",
      notes       = "Yu 2022 Methods: hemoglobin screened during stepwise covariate modeling and not retained."
    ),
    TPRO = list(
      description = "Serum total protein concentration",
      units       = "g/L",
      type        = "continuous",
      notes       = "Yu 2022 Methods: total protein screened during stepwise covariate modeling and not retained."
    ),
    TBILI = list(
      description = "Total bilirubin concentration",
      units       = "umol/L",
      type        = "continuous",
      notes       = "Yu 2022 Methods: total bilirubin screened during stepwise covariate modeling and not retained."
    ),
    ALT = list(
      description = "Serum alanine aminotransferase",
      units       = "U/L",
      type        = "continuous",
      notes       = "Yu 2022 Methods: ALT screened during stepwise covariate modeling and not retained."
    ),
    AST = list(
      description = "Serum aspartate aminotransferase",
      units       = "U/L",
      type        = "continuous",
      notes       = "Yu 2022 Methods: AST screened during stepwise covariate modeling and not retained."
    ),
    CREAT = list(
      description = "Serum creatinine concentration",
      units       = "umol/L",
      type        = "continuous",
      notes       = "Yu 2022 Methods: serum creatinine screened during stepwise covariate modeling and not retained. BSI cohort (Table 2): median 61 (IQR 52-73) umol/L."
    ),
    SOFA = list(
      description = "Sequential Organ Failure Assessment score",
      units       = "(score)",
      type        = "continuous",
      notes       = "Yu 2022 Methods: SOFA score screened during stepwise covariate modeling and not retained. BSI cohort (Table 2, Discussion): median 4 (IQR 2-5, range 1-10)."
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 28L,
    n_studies      = 2L,
    age_median     = "68 years (IQR 63-73 years) in BSI patients (Table 2); pooled model age reference 33 years (Figure 2A)",
    weight_median  = "60 kg (IQR 55-65 kg) in BSI patients (Table 2)",
    sex_female_pct = 22.2,
    race_ethnicity = "Chinese (100%)",
    disease_state  = "Pooled cohort of Chinese patients with carbapenem-resistant Klebsiella pneumoniae (CRKP) bloodstream infection (n = 9 enrolled, n = 8 with steady-state PK) and healthy Chinese subjects from Liu et al. (2021) (n = 20 enrolled, n = 19 PK-evaluable after 1 discontinuation during infusion).",
    dose_range     = "BSI patients: 2.5 mg/kg IV loading dose (3-h infusion) followed by 1.25 mg/kg q12h maintenance (2-h infusion) for 7-14 days (Polymyxin B Sulphate for Injection, Lot A-1411137, containing 72.0% polymyxin B1/B1-Ile and 12.1% polymyxin B2). Healthy subjects (Liu et al. 2021): single IV dose of 0.75 mg/kg (1-h infusion, n = 10) or 1.5 mg/kg (1.5-h infusion, n = 10 enrolled, 9 completed).",
    regions        = "China (prospective multi-center clinical trial led by Sir Run Run Shaw Hospital, Zhejiang University, Hangzhou, ChiCTR1900021137; pooled with Liu et al. 2021 healthy-subject trial).",
    renal_function = "BSI patients enrolled with eGFR 60-120 mL/min; baseline serum creatinine median 61 (IQR 52-73) umol/L, CrCL median 89 (IQR 68-106) mL/min (Table 2).",
    notes          = "BSI demographics from Table 2 (n = 9: 7 male, 2 female; 6 intra-abdominal, 1 testicular, 1 urinary tract, 1 catheter-related original infection site; 1 patient withdrew after the loading dose). Yu 2022 does not tabulate the exact pooled N or healthy-subject demographics; Liu et al. (2021) PMID 33453286 reports 20 enrolled healthy Chinese subjects (5M/5F per dose group, 1 female discontinued during 1.5 mg/kg infusion), giving 28 PK-evaluable (29 enrolled) subjects in the pooled dataset. NONMEM 7.4 (FOCEI); validated by 1,000 bootstrap runs (Table 5), GOF (Figure 2, Figures S2-S3), and VPC (Figure 3). No errata or corrigenda identified on PubMed or CrossRef as of 2026-12-28."
  )

  ini({
    # Structural PK parameters -- Yu 2022 Table 5 (final PPK model) and Figure 2A.
    # Figure 2A prints CL_ind = 1.6 (L/kg), which is a unit typo for L/h; Table 5
    # gives CL (L/h) = 1.60 (consistent with Table 4 NCA CL = 0.028 L/kg/h at
    # median weight 60 kg -> 1.68 L/h).
    lcl <- log(1.60) ; label("Clearance CL (L/h)") # Table 5, row 'CL (L/h)' = 1.60 (bootstrap median 1.60, 95% CI 1.5-1.7); Fig 2A
    lvc <- log(38.6) ; label("Central volume V1 intercept at DIS = 0 (L)") # Table 5, row 'V1 (L)' = 38.6 (bootstrap median 38.6, 95% CI 27.7-54.4); Fig 2A 'V1,ind = 38.6 * 0.371^DIS'
    lvp <- log(7.13) ; label("Peripheral volume V2 at AGE = 33 years (L)") # Table 5, row 'V2 (L)' = 7.13 (bootstrap median 7.04, 95% CI 5.93-7.98); Fig 2A 'V2,ind = 7.13 * (AGE/33)^1.67'
    lq  <- log(3.45) ; label("Intercompartmental clearance Q (L/h)") # Table 5, row 'Q (L/h)' = 3.45 (bootstrap median 3.39, 95% CI 2.31-4.48); Fig 2A

    # Covariate effects -- Yu 2022 Table 5 and Figure 2A.
    cov_dis_healthy_vc <- 0.371 ; label("Disease-state factor per unit DIS (1 = BSI patient, 2 = healthy) on V1 (unitless)") # Table 5, row 'theta_DIS on V1' = 0.371 (bootstrap median 0.372, 95% CI 0.31-0.45); Fig 2A
    cov_age_vp         <- 1.67  ; label("Power exponent on (AGE / 33 years) for V2 (unitless)") # Table 5, row 'theta_AGE on V2' = 1.67 (bootstrap median 1.68, 95% CI 1.34-1.95); Fig 2A

    # Inter-individual variability -- Yu 2022 Results ('An exponential model ...
    # was used to describe the interindividual variability') and Table 5.
    # Converted from %CV to log-normal variance via omega^2 = log(CV^2 + 1).
    # Table 5 fixes BSV on Q to 0 (FIX), so Q carries no random effect.
    etalcl ~ 0.03258742 # Table 5, row 'CL (L/h)' BSV = 18.2% (bootstrap 17.7%); omega^2 = log(0.182^2 + 1)
    etalvc ~ 0.03922071 # Table 5, row 'V1 (L)' BSV = 20.0% (bootstrap 18.7%); omega^2 = log(0.200^2 + 1)
    etalvp ~ 0.07137602 # Table 5, row 'V2 (L)' BSV = 27.2% (bootstrap 25.6%); omega^2 = log(0.272^2 + 1)

    # Residual variability -- Yu 2022 Results ('a proportional model') and Table 5.
    propSd <- 0.118 ; label("Proportional residual error (fraction)") # Table 5, row 'Proportional error (%)' = 11.8 (bootstrap median 11.6, 95% CI 10.4-12.9)
  })

  model({
    # 1. Reconstruct source DIS code (1 = BSI patient, 2 = healthy subject) from
    # canonical DIS_HEALTHY (0 = BSI patient, 1 = healthy subject).
    dis_code <- 1 + DIS_HEALTHY

    # 2. Individual PK parameters -- Yu 2022 Figure 2A and Table 5.
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc) * (cov_dis_healthy_vc^dis_code)
    vp <- exp(lvp + etalvp) * ((AGE / 33)^cov_age_vp)
    q  <- exp(lq)

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. Two-compartment IV disposition ODEs -- Yu 2022 Figure 2A.
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 5. Plasma concentration and proportional residual error.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
