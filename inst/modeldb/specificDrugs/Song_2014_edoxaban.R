Song_2014_edoxaban <- function() {
  description <- paste(
    "Population PK/PD model for oral edoxaban plasma concentration and",
    "intrinsic factor X activity (iFXa) in adults (Song 2014; 18 phase 1",
    "and phase 2 studies for PK, phase 2 NVAF trial PRT018 for PD).",
    "PK is a two-compartment model with first-order absorption and an",
    "absorption lag time, with Cockcroft-Gault creatinine clearance scaling",
    "apparent clearance (power function of CLcr/100), shared allometric",
    "body-weight scaling on central and peripheral volumes (power function",
    "of WT/80), diagonal log-normal IIV on all six structural PK parameters,",
    "and study-stratified exponential residual error across healthy-volunteer,",
    "PRT018, and other phase 2 patient studies. PD is a two-state dynamic",
    "reversible binding model for free active intrinsic FXa (target,",
    "baseline 100% of normal human plasma) and edoxaban-bound inactive FXa*",
    "(complex, baseline 0%) driven by individual predicted plasma edoxaban",
    "concentration, parameterized by KD (with log-normal IIV) and Koff",
    "(Kon = Koff / KD), with exponential residual error on iFXa.",
    "Companion landmark bleeding-risk logistic regression model is packaged",
    "as Song_2014_edoxaban_bleeding.",
    sep = " "
  )
  reference <- paste(
    "Song S, Kang D, Halim AB, Miller R.",
    "Population pharmacokinetic-pharmacodynamic modeling analysis of",
    "intrinsic FXa and bleeding from edoxaban treatment.",
    "J Clin Pharmacol. 2014;54(8):910-916.",
    "doi:10.1002/jcph.306.",
    sep = " "
  )
  vignette <- "Song_2014_edoxaban"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(
      analyte = "edoxaban",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "edoxaban",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "edoxaban",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    target = list(
      analyte = "free unbound intrinsic factor X activity (active FXa)",
      units = "%",
      specimen = "plasma",
      verified = TRUE
    ),
    complex = list(
      analyte = "edoxaban-bound intrinsic factor Xa (inactive FXa*)",
      units = "%",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    CRCL = list(
      description = "Creatinine clearance computed by the Cockcroft-Gault equation",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters apparent clearance as a power function (CRCL / 100)^cov_crcl_cl (Song 2014 p. 911 and Table 2). PK dataset mean 91.5 +/- 33.3 mL/min; PD dataset (PRT018) mean 88.4 +/- 29.9 mL/min (Table 1).",
      source_name = "CLcr"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters both central and peripheral volumes of distribution with a shared allometric scaling exponent (WT / 80)^cov_wt_vc_vp (Song 2014 p. 911 and Table 2). PK dataset mean 77.6 +/- 17.1 kg; PD dataset (PRT018) mean 88.3 +/- 18.2 kg (Table 1).",
      source_name = "WT"
    ),
    DIS_HEALTHY = list(
      description = "Healthy-participant cohort indicator (1 = phase 1 healthy-volunteer study, 0 = phase 2 patient study)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (phase 2 patient studies)",
      notes = "Maps directly to indicator variable I1 in Song 2014 p. 911-912 and Table 2 footnote. Selects the healthy-volunteer plasma edoxaban exponential residual SD (sigma1, 20.6% CV).",
      source_name = "I1"
    ),
    STUDY_PRT018 = list(
      description = "Phase 2 nonvalvular atrial fibrillation study PRT018 indicator (1 = PRT018 patient study, 0 = other study)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-PRT018 studies)",
      notes = "Maps directly to indicator variable I2 in Song 2014 p. 911-912 and Table 2 footnote. When DIS_HEALTHY = 0 and STUDY_PRT018 = 1, selects the PRT018 plasma edoxaban exponential residual SD (sigma2, 37.3% CV); when both DIS_HEALTHY = 0 and STUDY_PRT018 = 0, selects the other phase 2 patient studies J03, J05, C-J225, and C-J226 (I3, sigma3, 33.9% CV).",
      source_name = "I2"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1624L,
    n_studies = 18L,
    n_observations = "11,444 plasma edoxaban concentrations (PK dataset, 18 studies: 13 phase 1 + 5 phase 2) and 1,185 intrinsic FXa activity samples from 585 edoxaban-treated NVAF patients in PRT018 (PD dataset)",
    age_range = "PK: 18-88 years (mean 56.2, SD 18.4); PD (PRT018): 41-85 years (mean 65.2, SD 8.5)",
    weight_range = "PK: 40.0-165.3 kg (mean 77.6, SD 17.1; printed without decimal points as [400, 1653] in Table 1); PD (PRT018): 42.0-165.3 kg (mean 88.3, SD 18.2; printed as [420, 1653])",
    sex_female_pct = 23.7,
    race_ethnicity = c(White = 57.9, Asian = 35.0, Black = 6.0, Native = 0.1, Other = 1.0),
    disease_state = "Phase 1 healthy adults (13 studies) and phase 2 patients (5 studies), including nonvalvular atrial fibrillation patients in PRT018 (Weitz et al. 2010) and studies J03, J05, C-J225, and C-J226",
    dose_range = "PRT018: 30 mg QD, 60 mg QD, 30 mg BID, and 60 mg BID orally for 3 months; pooled PK spans 18 phase 1 and phase 2 studies",
    notes = "Demographics from Song 2014 Table 1 (p. 913). PK dataset (N = 1624): 76.3% male, 23.7% female; CLcr 91.5 +/- 33.3 mL/min (range 14.1-246.8, printed [141, 2468]); height 169.6 +/- 10.0 cm; BMI 26.9 +/- 5.0 kg/m^2. PD dataset (PRT018, N = 585): 63.1% male, 36.9% female; White 97.6%, Black 0.2%, Other 2.2%; CLcr 88.4 +/- 29.9 mL/min (range 32.1-246.8, printed [321, 2468]); height 170.6 +/- 9.6 cm; BMI 30.3 +/- 5.4 kg/m^2."
  )

  ini({
    # Structural PK parameters (Song 2014 Table 2, p. 913; SAEM estimation)
    lcl        <- log(32.1);  label("Apparent clearance CL/F at CLcr = 100 mL/min (L/h)")                             # Table 2: CL = 32.1 L/h (RSE 1.06%)
    cov_crcl_cl  <- 0.604;      label("Power exponent of (CLcr/100) on apparent clearance (unitless)")                  # Table 2: Exponent for (CLCR/100) = 0.604 (RSE 3.69%)
    lvc        <- log(214);   label("Apparent central volume V2/F at WT = 80 kg (L)")                                 # Table 2: V2 = 214 L (RSE 1.87%)
    lvp        <- log(134);   label("Apparent peripheral volume V3/F at WT = 80 kg (L)")                              # Table 2: V3 = 134 L (RSE 4.53%)
    cov_wt_vc_vp <- 0.918;      label("Shared allometric exponent of (WT/80) on central and peripheral volumes (unitless)") # Table 2: Exponent for (WT/80) = 0.918 (RSE 7.25%), shared by V2 and V3
    lq         <- log(8.85);  label("Apparent intercompartmental clearance Q/F (L/h)")                                # Table 2: Q = 8.85 L/h (RSE 5.29%)
    lka        <- log(3.54);  label("First-order oral absorption rate constant Ka (1/h)")                             # Table 2: Ka = 3.54 /h (RSE 5.96%)
    ltlag      <- log(0.391); label("Absorption lag time TLAG1 (h)")                                                  # Table 2: TLAG1 = 0.391 h (RSE 0.108%)

    # Structural PD parameters -- dynamic binding model (Song 2014 p. 912-913, Table 2; SAEM estimation)
    lkd        <- log(9.04);  label("Equilibrium dissociation constant KD for edoxaban binding to intrinsic FXa (ng/mL)") # Table 2: KD = 9.04 ng/mL (RSE 4.55%)
    lkoff        <- log(0.220); label("Dissociation rate constant Koff for edoxaban-FXa complex (1/h)")                 # Table 2: Koff = 0.220 /h (RSE 8.55%)

    # Inter-individual variability -- diagonal omega matrix (Song 2014 p. 912 and Table 2).
    # Table 2 reports % CV for log-normal parameters; omega^2 = log(1 + CV^2).
    etalcl   ~ log(1 + 0.291^2) # Table 2: CL IIV = 29.1% CV (RSE 3.68%); omega^2 = 0.08128
    etalvc   ~ log(1 + 0.361^2) # Table 2: V2 IIV = 36.1% CV (RSE 4.97%); omega^2 = 0.12250
    etalq    ~ log(1 + 0.732^2) # Table 2: Q IIV = 73.2% CV (RSE 9.29%); omega^2 = 0.42906
    etalvp   ~ log(1 + 0.525^2) # Table 2: V3 IIV = 52.5% CV (RSE 12.5%); omega^2 = 0.24344
    etalka   ~ log(1 + 1.02^2)  # Table 2: Ka IIV = 102% CV (RSE 11.3%); omega^2 = 0.71315
    etaltlag ~ log(1 + 0.567^2) # Table 2: TLAG1 IIV = 56.7% CV (RSE 7.23%); omega^2 = 0.27876
    etalkd   ~ log(1 + 0.739^2) # Table 2: KD IIV = 73.9% CV (RSE 7.67%); omega^2 = 0.43575

    # Residual unexplained variability -- exponential error Y = F * exp(eps) (Song 2014 p. 911 and Table 2).
    # Table 2 reports % CV; log-scale SD = sqrt(log(1 + CV^2)).
    expSd_Cc_hv      <- sqrt(log(1 + 0.206^2)); label("Log-scale residual SD on plasma edoxaban in healthy-volunteer studies (unitless)")                 # Table 2: sigma1, prop = 20.6% CV (RSE 0.563%)
    expSd_Cc_prt018  <- sqrt(log(1 + 0.373^2)); label("Log-scale residual SD on plasma edoxaban in phase 2 NVAF study PRT018 (unitless)")                 # Table 2: sigma2, prop = 37.3% CV (RSE 7.99%)
    expSd_Cc_patient <- sqrt(log(1 + 0.339^2)); label("Log-scale residual SD on plasma edoxaban in other patient studies J03, J05, C-J225, C-J226 (unitless)") # Table 2: sigma3, prop = 33.9% CV (RSE 5.17%)
    expSd_iFXa       <- sqrt(log(1 + 0.538^2)); label("Log-scale residual SD on intrinsic FXa activity (unitless)")                                       # Table 2: PD sigma_prop = 53.8% CV (RSE 6.89%)
  })

  model({
    # 1. Individual PK parameters (Song 2014 p. 911)
    cl   <- exp(lcl + etalcl) * (CRCL / 100)^cov_crcl_cl
    vc   <- exp(lvc + etalvc) * (WT / 80)^cov_wt_vc_vp
    vp   <- exp(lvp + etalvp) * (WT / 80)^cov_wt_vc_vp
    q    <- exp(lq + etalq)
    ka   <- exp(lka + etalka)
    tlag <- exp(ltlag + etaltlag)

    # 2. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 3. Individual PD binding parameters (Song 2014 p. 912-913: Kon = Koff / KD)
    kd <- exp(lkd + etalkd)
    koff <- exp(lkoff)
    k1 <- koff / kd

    # 4. Two-compartment oral PK ODE system with absorption lag
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    alag(depot) <- tlag

    # Plasma edoxaban concentration: dose in mg, vc in L -> mg/L * 1000 = ng/mL
    Cc <- (central / vc) * 1000

    # 5. Dynamic binding PD ODE system (Song 2014 p. 912)
    # target  = free unbound active intrinsic FXa (% of normal human plasma)
    # complex = bound inactive FXa* (% of normal human plasma)
    d/dt(target)  <- -k1 * target * Cc + koff * complex
    d/dt(complex) <-  k1 * target * Cc - koff * complex
    target(0)  <- 100
    complex(0) <- 0

    # 6. Observations and study-stratified exponential residual error
    iFXa <- target

    is_prt018        <- (1 - DIS_HEALTHY) * STUDY_PRT018
    is_other_patient <- (1 - DIS_HEALTHY) * (1 - STUDY_PRT018)
    expSd <- DIS_HEALTHY * expSd_Cc_hv +
      is_prt018 * expSd_Cc_prt018 +
      is_other_patient * expSd_Cc_patient

    Cc   ~ lnorm(expSd)
    iFXa ~ lnorm(expSd_iFXa)
  })
}
