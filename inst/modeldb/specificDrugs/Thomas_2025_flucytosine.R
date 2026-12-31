Thomas_2025_flucytosine <- function() {
  description <- paste(
    "Three-compartment (oral depot, plasma central, and cerebrospinal fluid)",
    "population PK model for oral flucytosine (5-FC) in HIV-positive adults",
    "with cryptococcal meningitis from five African countries in the Phase 3",
    "AMBITION-CM trial (Thomas 2025, PAGE 33 Abstr 11700). First-order",
    "absorption feeds a central plasma compartment with linear elimination and",
    "symmetric inter-compartmental clearance exchanging with a CSF compartment.",
    "Allometric body-weight scaling (reference 70 kg, unstated in source) is",
    "fixed at exponents 0.75 on CL/F and 1.00 on V/F; no other covariates were",
    "retained.",
    sep = " "
  )
  reference <- paste(
    "Thomas CM, Harrison T, Jarvis JN, Stott KE, Lawrence DS, Mosepele M,",
    "Meinjes G, Ndhlovu CE, Mwandumba HC, Kanyama C, Meya DB, Muzoora CK,",
    "Doyle R, Standing JF, Lonsdale DO, Wake R.",
    "Pharmacokinetics of Flucytosine in HIV-positive adults with cryptococcal",
    "meningitis adults in Africa.",
    "PAGE 33 (2025) Abstr 11700 [www.page-meeting.org/?abstract=11700].",
    sep = " "
  )
  vignette <- "Thomas_2025_flucytosine"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric prior on CL/F (exponent 0.750) and central volume V/F",
        "(exponent 1.00). The abstract and poster do not state the reference",
        "weight; 70 kg is used as the standard adult allometric reference",
        "(cohort median 53 kg, range 34-119 kg). Poster Table 1 lists weight",
        "exponents only on CL and V, not on Q/F or V2.",
        sep = " "
      ),
      source_name = "weight"
    )
  )

  # Abstract and poster Methods/Results: creatinine, creatinine clearance, and
  # neutrophil count were tested as model covariates and none were retained in
  # the final model.
  covariatesDataExcluded <- list(
    CREAT = list(
      description = "Serum creatinine",
      units = "not stated",
      type = "continuous",
      notes = paste(
        "Screened as a candidate covariate (Methods); not retained in the",
        "final model. Baseline summary statistics and units are not reported",
        "in the abstract or poster.",
        sep = " "
      ),
      source_name = "creatinine"
    ),
    CRCL = list(
      description = "Creatinine clearance",
      units = "not stated",
      type = "continuous",
      notes = paste(
        "Screened as a candidate covariate (Methods); not retained in the",
        "final model. Estimating equation, units, and baseline summary",
        "statistics are not reported in the abstract or poster.",
        sep = " "
      ),
      source_name = "creatinine clearance"
    ),
    NEUT = list(
      description = "Neutrophil count",
      units = "not stated",
      type = "continuous",
      notes = paste(
        "Screened as a candidate covariate (Methods); not retained in the",
        "final model. Units and baseline summary statistics are not reported",
        "in the abstract or poster.",
        sep = " "
      ),
      source_name = "neutrophil count"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "flucytosine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "flucytosine", units = "mg", specimen = "plasma", verified = TRUE),
    csf = list(analyte = "flucytosine", units = "mg", specimen = "CSF", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 383L,
    n_studies = 1L,
    age_range = "18-71 years",
    age_median = "37 years",
    weight_range = "34-119 kg",
    weight_median = "53 kg",
    sex_female_pct = 42.6,
    disease_state = "HIV-positive adults with cryptococcal meningitis receiving combination antifungal treatment",
    dose_range = "Oral flucytosine for up to 7 days (exact regimen not restated in abstract/poster; AMBITION-CM trial protocol used 100 mg/kg/day as 25 mg/kg q6h, adjusted for renal function)",
    regions = "Botswana, Malawi, South Africa, Uganda, Zimbabwe",
    notes = paste(
      "Phase 3 AMBITION-CM trial (Jarvis et al., N Engl J Med 2022;386:1109-1120).",
      "383 HIV-positive adults: males n = 220 (57%; females n = 163, 42.6%),",
      "median weight 53 kg (range 34-119 kg), median age 37 years (range 18-71 years)",
      "(poster Results). Fitted in nlmixr2 v2.1.1.9 (R v4.3.1) to plasma and CSF",
      "flucytosine concentrations across up to 7 days, with serum BLQ samples",
      "handled via the M3 method.",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters -- Thomas 2025 poster Table 1 (and abstract Results).
    # Dosing is oral, so clearance, central volume, inter-compartmental clearance,
    # and CSF volume are apparent parameters (poster labels CL/F and Q/F explicitly
    # with '/F' and V and V2 without '/F'; all are apparent given oral dosing).
    lka    <- log(0.727); label("First-order oral absorption rate constant Ka (1/h)")        # Poster Table 1: Ka 0.727 h^-1 (95% CI 0.555, 0.952; %RSE 43.2)
    lcl    <- log(7.9);   label("Apparent plasma clearance CL/F at 70 kg (L/h)")             # Poster Table 1: CL/F 7.9 L/h (95% CI 7.78, 8.02; %RSE 0.383)
    lvc    <- log(133);   label("Apparent central plasma volume V/F at 70 kg (L)")           # Poster Table 1: V 133 L (95% CI 126, 140; %RSE 0.559)
    lq_csf <- log(0.344); label("Apparent central-CSF inter-compartmental clearance Q/F (L/h)") # Poster Table 1: Q/F 0.344 L/h (95% CI 0.283, 0.419; %RSE 9.37)
    lv_csf <- log(5.13);  label("Apparent CSF volume of distribution V2/F (L)")              # Poster Table 1: V2 5.13 L (95% CI 4.17, 6.13; %RSE 6.46)

    # Allometric weight scaling exponents -- Poster Table 1 ('coeff_weight on CL'
    # and 'coeff_weight on V', both marked '(fix)'). Reference weight is not stated
    # in the abstract or poster; 70 kg is used in model(). No weight scaling is
    # tabulated for Q/F or V2.
    cov_wt_cl <- fixed(0.750); label("Allometric body-weight exponent on CL/F (unitless)")     # Poster Table 1: coeff weight on CL 0.750 (fix)
    cov_wt_vc <- fixed(1.00);  label("Allometric body-weight exponent on V/F (unitless)")      # Poster Table 1: coeff weight on V 1.00 (fix)

    # Inter-individual variability -- Poster Table 1 BSV(CV%) column converted via
    # omega^2 = log(CV^2 + 1). Note that Ka, V, and Q/F all report an identical
    # 80.5% CV (matching sqrt(exp(0.5) - 1) = 80.54%, a common nlmixr2 initial
    # omega^2 of 0.5, or a shared/copied estimate; flagged in vignette Errata).
    # V2 has no BSV entry in Table 1 despite prose stating IIV on all parameters;
    # encoded as fixed(0) rather than inventing a placeholder.
    etalka    ~ 0.499578  # Poster Table 1: Ka BSV(CV%) 80.5 -> log(0.805^2 + 1)
    etalcl    ~ 0.174767  # Poster Table 1: CL/F BSV(CV%) 43.7 -> log(0.437^2 + 1)
    etalvc    ~ 0.499578  # Poster Table 1: V BSV(CV%) 80.5 -> log(0.805^2 + 1)
    etalq_csf ~ 0.499578  # Poster Table 1: Q/F BSV(CV%) 80.5 -> log(0.805^2 + 1)
    etalv_csf ~ fixed(0)  # Poster Table 1: BSV(CV%) blank for V2; prose states IIV on all parameters; not reported

    # Residual error -- Poster Table 1. Concentration units are not printed on the
    # poster table or VPC y-axis; mg/L is inferred from oral dosing in mg and
    # volumes in L (consistent with AMBITION-CM flucytosine concentrations).
    propSd      <- 0.607; label("Proportional residual SD on plasma flucytosine Cc (fraction)")            # Poster Table 1: prop.err_plasma 0.607
    propSd_Ccsf <- 0.458; label("Proportional residual SD on CSF flucytosine Ccsf (fraction)")             # Poster Table 1: prop.err_CSF 0.458
    addSd_Ccsf  <- 0.956; label("Additive residual SD on CSF flucytosine Ccsf; unit unstated in source (mg/L)") # Poster Table 1: add.err_CSF 0.956
  })

  model({
    # Individual parameters. Weight scaling uses reference 70 kg (unstated in source)
    # on CL/F and V/F per Poster Table 1; Q/F and V2/F are unscaled per Table 1.
    ka    <- exp(lka    + etalka)
    cl    <- exp(lcl    + etalcl) * (WT / 70)^cov_wt_cl
    vc    <- exp(lvc    + etalvc) * (WT / 70)^cov_wt_vc
    q_csf <- exp(lq_csf + etalq_csf)
    v_csf <- exp(lv_csf + etalv_csf)

    # Concentrations (mg/L = mg / L)
    Cc   <- central / vc
    Ccsf <- csf / v_csf

    # ODE system -- Poster 'Differential equations' block, correcting the obvious
    # typesetting error where the poster prints '(Q/V * CSF)' instead of
    # '(Q/V * plasma)' in both the plasma and CSF equations (literal '(Q/V * CSF)'
    # would leave CSF identically zero for all time).
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - cl * Cc + q_csf * Ccsf - q_csf * Cc
    d/dt(csf)     <-  q_csf * Cc - q_csf * Ccsf

    # Observation error models -- Poster Results and Table 1
    Cc   ~ prop(propSd)
    Ccsf ~ add(addSd_Ccsf) + prop(propSd_Ccsf)
  })
}
