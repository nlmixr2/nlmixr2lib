Hossain_2025_sxl6_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). Two-compartment intact-protein mass spectrometry",
    "PK/PD (iPK/PD) model for covalent target engagement (%TE, percent",
    "cross-linked SOD1G93A dimer) of S-XL6 (1,2-dithiane-1-oxide) in whole",
    "blood and brain of hemizygous transgenic B6SJL-Tg(SOD1*G93A)1Gur/J",
    "familial ALS mice after a single 10 mg/kg intravenous bolus dose",
    "(Hossain 2025). The model applies linear two-compartment disposition",
    "directly to whole-blood target engagement (fast and slow SOD1G93A",
    "protein-turnover pools, half-lives 11.1 h and 86.7 h; 60% and 40%",
    "of initial engagement) and projects brain target engagement via the",
    "1-h brain-to-blood partition coefficient Kp(TE) = 1.01. Parameterised",
    "on the macro-constant (alpha, beta, k21, Vc) scale anchored to the",
    "10 mg/kg IV reference dose; fitted deterministically to n = 2 replicate",
    "time courses with no IIV or residual-error variance reported, so both",
    "residual SDs are fixed at zero."
  )
  reference <- paste(
    "Hossain MA, Brahme RR, Miller BC, Amin J, de Barros M, Schneider JL,",
    "Auclair JR, Mattos C, Wang Q, Agar NYR, Greenblatt DJ, Manetsch R,",
    "Agar JN. Mass spectrometry methods and mathematical PK/PD model for",
    "decision tree-guided covalent drug development.",
    "Nat Commun. 2025;16:1777. doi:10.1038/s41467-025-56985-6"
  )
  vignette <- "Hossain_2025_sxl6_mouse"
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "%"
  )
  dosing <- c("central")

  covariateData <- list()

  compartmentData <- list(
    central = list(
      analyte = "S-XL6-SOD1G93A covalent dimer",
      units = "mg/kg",
      specimen = "whole blood",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "S-XL6-SOD1G93A covalent dimer",
      units = "mg/kg",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (B6SJL-Tg(SOD1*G93A)1Gur/J transgenic fALS)",
    n_subjects = 2L,
    n_studies = 1L,
    age_range = "15-30 weeks",
    disease_state = "Familial amyotrophic lateral sclerosis (hemizygous B6SJL transgenic mice expressing human SOD1G93A)",
    dose_range = paste(
      "10 mg/kg single IV bolus for whole-blood time course (1-168 h, n = 2)",
      "and 1-h brain snapshot; paper also evaluated 150 mg/kg PO (1-72 h,",
      "n = 2, NCA only) and 12.5-30 mg/kg SC (1-h snapshot)"
    ),
    regions = "USA (Northeastern University, Boston)",
    notes = paste(
      "Hossain 2025 Methods ('In vivo dosing and tissue sample preparation",
      "for mass spectrometry analysis') and Fig. 4: hemizygous",
      "B6SJL-Tg(SOD1*G93A)1Gur/J mice (Jackson Laboratory stock 002726),",
      "15-30 weeks old, sex not considered. S-XL6 (1,2-dithiane-1-oxide)",
      "formulated in 1x PBS or water (<2% DMSO). Whole blood sampled at",
      "1, 2, 4, 8, 12, 24, 48, 72, and 168 h post-IV dose (n = 2; Source",
      "Data supplement4.xlsx, Sheet 'Figure_4C'); brain collected at 1 h",
      "post-IV dose for Kp(TE) determination. Target engagement (%TE =",
      "% Dimer) quantified by chloroform-ethanol extraction and intact-protein",
      "LC-QToF-MS."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Two-compartment iPK/PD macro-constant disposition parameters --
    # Hossain 2025 Source Data (supplement4.xlsx, Sheet 'Figure_4C',
    # 'Two compartment' column S, cells S2:S7; R^2 = 0.9846) and Fig. 4c.
    #
    # The fitted biexponential in Figure_4C expresses fraction SOD1G93A
    # dimer as C(t) = A * exp(-alpha * t) + B * exp(-beta * t) after a
    # 10 mg/kg IV bolus of S-XL6:
    #   A     = 0.378  (37.8% TE; 59.6% of initial TE, fast pool)
    #   B     = 0.256  (25.6% TE; 40.4% of initial TE, slow pool)
    #   alpha = 0.06248 /h  (t1/2,alpha = ln(2)/alpha = 11.09 h -> '11 h')
    #   beta  = 0.007997 /h (t1/2,beta  = ln(2)/beta  = 86.68 h -> '87 h')
    #
    # Mapped to the canonical two-compartment mammillary ODE system on
    # percent target engagement (%TE = 100 * C(t)) anchored to the
    # reference IV dose Dref = 10 mg/kg:
    #   C0  = 100 * (A + B) = 63.4%
    #   vc  = Dref / C0 = 10 / 63.4 = 0.15772871 (mg/kg)/%
    #   k21 = (A * beta + B * alpha) / (A + B) = 0.029996404 /h
    #   kel = alpha * beta / k21 = 0.016657022 /h
    #   k12 = alpha + beta - k21 - kel = 0.023823574 /h
    #
    # Note: Supplementary Fig. 2 contains a typographical error in the
    # printed second-compartment ODE (dTE2/dt = k12[TE]*TE1 - k[TE]*TE1
    # instead of k12[TE]*TE1 - k21[TE]*TE2); the authors' Source Data
    # spreadsheet implements the exact biexponential closed form above,
    # which corresponds to the standard mammillary two-compartment ODE.
    # ------------------------------------------------------------------
    lalpha <- log(0.06248); label("Fast-compartment hybrid disposition rate constant alpha (1/h)") # Source Data supplement4.xlsx Sheet 'Figure_4C' cell S4: alpha = 0.06248 1/h (t1/2 = 11.09 h, Fig. 4 '11 hours')
    lbeta <- log(0.007997); label("Slow-compartment hybrid disposition rate constant beta (1/h)") # Source Data supplement4.xlsx Sheet 'Figure_4C' cell S5: beta = 0.007997 1/h (t1/2 = 86.68 h, Fig. 4 '87 hours')
    lvc <- log(0.15772871); label("Apparent central scaling volume Vc at 10 mg/kg IV (mg/kg/%)") # Derived from Source Data supplement4.xlsx Sheet 'Figure_4C' cells S2-S3: Dref / (100 * (A + B)) = 10 / 63.4 = 0.15772871
    lk21 <- log(0.029996404); label("Slow-to-fast compartment transfer rate constant k21 (1/h)") # Derived from Source Data supplement4.xlsx Sheet 'Figure_4C' cells S2-S5: (A * beta + B * alpha) / (A + B) = 0.029996404 1/h

    # Brain-to-blood target engagement partition coefficient from 1-h
    # post-IV snapshot: %TE_brain = %TE_blood * Kp(TE).
    lkp_brain <- fixed(log(1.01)); label("Brain-to-blood target engagement partition coefficient Kp(TE) (unitless)") # Fig. 4 IV summary box: Kp (Brain) = 1.01 (Results D6 text: Kp[TE]@1hour = 1.0)

    # No between-subject variability (n = 2 deterministic curve fit) and
    # no residual-error model reported; residual SDs are fixed at zero.
    addSd <- fixed(0); label("Additive residual SD on whole-blood target engagement; not reported in source (%)") # Hossain 2025 reports no residual-error model (deterministic biexponential fit, R^2 = 0.9846)
    addSd_Cbrain <- fixed(0); label("Additive residual SD on brain target engagement; not reported in source (%)") # Hossain 2025 reports no residual-error model (1-h snapshot Kp extrapolation)
  })

  model({
    # 1. Structural parameters (deterministic; no IIV reported)
    alpha <- exp(lalpha)
    beta <- exp(lbeta)
    vc <- exp(lvc)
    k21 <- exp(lk21)
    kp_brain <- exp(lkp_brain)

    # 2. Micro-constants from alpha * beta = kel * k21 and
    #    alpha + beta = kel + k12 + k21
    kel <- alpha * beta / k21
    k12 <- alpha + beta - k21 - kel

    # Clearance-parameterisation equivalents (derived outputs)
    cl <- kel * vc
    q <- k12 * vc
    vp <- q / k21

    # 3. Two-compartment iPK/PD ODE system (Supplementary Fig. 2 & Fig. 4c).
    #    Dose central in mg/kg (calibrated at 10 mg/kg IV bolus).
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 4. Observations: whole-blood %TE (Cc, %) and extrapolated brain %TE
    #    (Cbrain, %; Methods: %TE_target_tissue = %TE_blood * Kp(TE)).
    Cc <- central / vc
    Cbrain <- Cc * kp_brain

    Cc ~ add(addSd)
    Cbrain ~ add(addSd_Cbrain)
  })
}
