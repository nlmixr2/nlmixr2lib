Chalmers_2022_brensocatib <- function() {
  description <- "Two-compartment population PK model for oral brensocatib (DPP1 inhibitor) at steady state in healthy Japanese and White adults and adults with non-cystic fibrosis bronchiectasis (Chalmers 2022; phase 1 bridging study and phase 2 WILLOW). Absorption runs from a depot through a chain of six transit compartments into central, every transfer sharing one rate constant that is estimated separately for fasted and fed dosing. Body weight enters all clearances and volumes by fixed allometry; BSA-normalised Cockcroft-Gault creatinine clearance is a power covariate on CL/F and age a power covariate on Vc/F."
  reference <- "Chalmers JD, Usansky H, Rubino CM, Teper A, Fernandez C, Zou J, Mange KC. Pharmacokinetic/Pharmacodynamic Evaluation of the Dipeptidyl Peptidase 1 Inhibitor Brensocatib for Non-cystic Fibrosis Bronchiectasis. Clin Pharmacokinet. 2022;61(10):1457-1469. doi:10.1007/s40262-022-01147-w"
  vignette <- "Chalmers_2022_brensocatib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling to 70 kg on all clearances and volumes (Chalmers 2022 Results: 'all parameters were dependent on body weight using allometric principles'; Table 2 units 'L/h/70 kg' and 'L/70 kg'). The exponents are not printed; 0.75 on CL/F is confirmed by the paper's simulation equation CL/F = 6.23 x (WTKG/70)^0.75 x (CLcr/75.2)^theta, and the standard 0.75 on CLd/F and 1 on Vc/F and Vp/F are assumed.",
      source_name = "WTKG"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on Vc/F centred at 60 years, Vc/F x (age/60)^0.396 (Chalmers 2022 Results and Table 2 'Vc/F: age, power').",
      source_name = "AGE"
    ),
    CRCL = list(
      description = "Creatinine clearance normalised to body surface area",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Cockcroft-Gault creatinine clearance from baseline serum creatinine, age and weight, normalised to BSA (Chalmers 2022 Methods). Power effect on CL/F centred at 75.2 mL/min/1.73 m^2, CL/F x (CLcr/75.2)^0.276 (Results and Table 2 'CL/F: CLcr, power').",
      source_name = "CLcr"
    ),
    FED = list(
      description = "Fed state at dosing",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fasted)",
      notes = "Selects between the separately estimated fasted and fed transit rate constants (Chalmers 2022 Table 2 'ktr,fasted' and 'ktr,fed'). The only fed doses in the analysis were the high-fat, high-calorie breakfast arm of phase 1 Part B; the paper does not state the prandial coding of the phase 2 doses.",
      source_name = "FED"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "brensocatib", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "brensocatib", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "brensocatib", units = "mg", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "brensocatib", units = "mg", specimen = "administration site", verified = TRUE),
    transit4 = list(analyte = "brensocatib", units = "mg", specimen = "administration site", verified = TRUE),
    transit5 = list(analyte = "brensocatib", units = "mg", specimen = "administration site", verified = TRUE),
    transit6 = list(analyte = "brensocatib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "brensocatib", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "brensocatib", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 225,
    n_studies = 2,
    n_observations = 1284,
    age_mean = "55.7 years (CV 30.9%); phase 1 36.2 years, phase 2 64.1 years",
    age_range = "20-83 years",
    weight_mean = "70.2 kg (CV 22.1%)",
    weight_range = "40.4-155 kg",
    sex_female_pct = 63.1,
    race_ethnicity = c(
      White = 78.2,
      Asian = 19.6,
      Black = 0.889,
      NativeHawaiianPacificIslander = 0.889,
      Other = 0.444
    ),
    renal_function = "CLcr (Cockcroft-Gault, BSA-normalised) mean 76.9 mL/min/1.73 m^2 (CV 30.2%), range 26.7-149; phase 1 mean 98.3, phase 2 mean 67.6",
    disease_state = "Healthy Japanese and White adults (phase 1, n = 68) and adults with CT-confirmed non-cystic fibrosis bronchiectasis and two or more exacerbations in the previous 12 months (phase 2 WILLOW, n = 157)",
    dose_range = "Phase 1: 10, 25 or 40 mg once daily on days 4-30 after a single dose on day 1 (Part A, fasted), or 40 mg single doses fasted and fed (Part B); phase 2: 10 or 25 mg once daily for 24 weeks",
    regions = "Phase 1 in healthy Japanese and White adults; phase 2 WILLOW (NCT03218917; EudraCT 2017-002533-32) sites not listed in the paper",
    notes = "First-dose PK data were excluded; the model was fit to 1284 steady-state concentrations (68 intensively sampled phase 1 participants; 20 intensive and 137 sparse phase 2 patients). Baseline demographics in Chalmers 2022 Table 1. Assay range 0.25-150 ng/mL; BLQ samples set to missing. NONMEM 7.4.3, FOCE with interaction."
  )

  ini({
    # ---- Disposition, typical values for a 70 kg, 60-year-old reference with CLcr 75.2 ----
    lcl <- log(6.23)
    label("Apparent clearance CL/F for 70 kg at CLcr 75.2 mL/min/1.73 m^2 (L/h)") # Table 2 'CL/F, L/h/70 kg' 6.23
    lvc <- log(196)
    label("Apparent central volume Vc/F for 70 kg at age 60 years (L)") # Table 2 'Vc/F, L/70 kg' 196
    lq <- log(6.26)
    label("Apparent distributional clearance CLd/F (L/h)") # Table 2 'CLd/F, L/h' 6.26
    lvp <- log(80.6)
    label("Apparent peripheral volume Vp/F for 70 kg (L)") # Table 2 'Vp/F, L/70 kg' 80.6

    # ---- Absorption: depot -> 6 transits -> central, one shared rate constant ----
    lktr_fasted <- log(11.7)
    label("Transit and absorption rate constant, fasted dosing (1/h)") # Table 2 'ktr,fasted, 1/h' 11.7
    lktr_fed <- log(9.96)
    label("Transit and absorption rate constant, fed dosing (1/h)") # Table 2 'ktr,fed, 1/h' 9.96

    # ---- Allometric exponents (not printed; see covariateData$WT notes) ----
    cov_wt_cl_q <- fixed(0.75)
    label("Allometric exponent on WT/70 for CL/F and CLd/F (unitless)") # Simulation equation (WTKG/70)^0.75 on CL/F; standard value assumed for CLd/F
    cov_wt_vc_vp <- fixed(1)
    label("Allometric exponent on WT/70 for Vc/F and Vp/F (unitless)") # Standard allometric value assumed; Table 2 units 'L/70 kg'

    # ---- Covariate effects ----
    cov_crcl_cl <- 0.276
    label("Power exponent on CRCL/75.2 for CL/F (unitless)") # Table 2 'CL/F: CLcr, power' 0.276
    cov_age_vc <- 0.396
    label("Power exponent on AGE/60 for Vc/F (unitless)") # Table 2 'Vc/F: age, power' 0.396

    # ---- Between-subject variability (variances of log-normal etas) ----
    etalcl + etalvc ~ c(0.139, 0.0464, 0.193) # Table 2 'IIV_CL/F' 0.139, 'IIV_CL/F, IIV_VC/F' covariance 0.0464, 'IIV_Vc/F' 0.193
    etalktr ~ 0.0921 # Table 2 'IIV_ktr' 0.0921, one eta on both the fasted and fed ktr

    # ---- Residual error: proportional (Table 2 footnote names 'proportional RV')
    # but its estimate is not printed anywhere in the paper or supplement. ----
    propSd <- fixed(0)
    label("Proportional residual SD; estimate not reported in the source (fraction)")
  })

  model({
    # 1. Covariate factors
    cov_cl <- (WT / 70)^cov_wt_cl_q * (CRCL / 75.2)^cov_crcl_cl
    cov_vc <- (WT / 70)^cov_wt_vc_vp * (AGE / 60)^cov_age_vc
    cov_q <- (WT / 70)^cov_wt_cl_q
    cov_vp <- (WT / 70)^cov_wt_vc_vp

    # 2. Individual parameters
    cl <- exp(lcl + etalcl) * cov_cl
    vc <- exp(lvc + etalvc) * cov_vc
    q <- exp(lq) * cov_q
    vp <- exp(lvp) * cov_vp
    ktr <- (exp(lktr_fasted) * (1 - FED) + exp(lktr_fed) * FED) * exp(etalktr)

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. ODEs: depot and the six transits all empty at ktr (Supplementary Fig. 1)
    d / dt(depot) <- -ktr * depot
    d / dt(transit1) <- ktr * depot - ktr * transit1
    d / dt(transit2) <- ktr * transit1 - ktr * transit2
    d / dt(transit3) <- ktr * transit2 - ktr * transit3
    d / dt(transit4) <- ktr * transit3 - ktr * transit4
    d / dt(transit5) <- ktr * transit4 - ktr * transit5
    d / dt(transit6) <- ktr * transit5 - ktr * transit6
    d / dt(central) <- ktr * transit6 - kel * central - k12 * central + k21 * peripheral1
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 5. Observation: mg / L x 1000 = ng/mL
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
