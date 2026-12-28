Balevic_2022b_hydroxychloroquine <- function() {
  description <- paste(
    "Joint parent-metabolite population PK model for plasma hydroxychloroquine",
    "(HCQ) and desethylhydroxychloroquine (DHCQ) in children and adolescents",
    "with paediatric systemic lupus erythematosus (pSLE; Balevic 2022; n = 25",
    "subjects, 88 paired plasma samples from a direct-to-family clinical trial,",
    "NCT04358302). One-compartment oral absorption model with fixed first-order",
    "Ka and lag time (Tlag) for HCQ linked via a fixed 0.18 formation fraction",
    "of HCQ CL/F to a one-compartment DHCQ model on a 1:1 molar basis.",
    "Estimated allometric weight scaling (WT/70) on HCQ CL/F and DHCQ CL/F;",
    "exponential BSV on HCQ CL/F, HCQ V/F, and DHCQ CL/F; proportional residual",
    "error for each analyte.",
    sep = " "
  )
  reference <- paste(
    "Balevic SJ, Randell R, Weiner D, Beard C, Schanberg LE, Hornik CP,",
    "Cohen-Wolkowiez M, Gonzalez D, with the CARRA Registry investigators.",
    "Pharmacokinetics of hydroxychloroquine in paediatric lupus: data from a",
    "novel, direct-to-family clinical trial. Lupus Sci Med. 2022;9(1):e000811.",
    "doi:10.1136/lupus-2022-000811",
    sep = " "
  )
  vignette <- "Balevic_2022b_hydroxychloroquine"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL"
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Normalized to 70 kg adult reference weight in power functions on",
        "HCQ CL/F and DHCQ CL/F with estimated exponents (Methods; Results,",
        "Covariate model development; Table 2; Eqs. 12-13). Retained based on",
        "prior literature and improved AIC (-5.1) / -2LL (-9.1) despite not",
        "reaching p < 0.05 in forward inclusion. Table 1 median 66 kg (range",
        "39-118 kg).",
        sep = " "
      ),
      source_name = "WT"
    )
  )

  covariatesDataExcluded <- list(
    CRCL = list(
      description = "Estimated creatinine clearance (modified Schwartz formula: 0.413 * height / serum creatinine)",
      units = "mL/min/1.73m^2",
      type = "continuous",
      notes = "Evaluated on HCQ CL/F during forward inclusion (p < 0.05); not retained (Methods; Results, Covariate model development)."
    ),
    CONMED_BELIMUMAB = list(
      description = "Concomitant belimumab indicator",
      units = "(binary)",
      type = "binary",
      notes = "Evaluated on HCQ CL/F during forward inclusion; not retained (Results, Covariate model development)."
    ),
    CONMED_MTX = list(
      description = "Concomitant methotrexate indicator",
      units = "(binary)",
      type = "binary",
      notes = "Evaluated on HCQ CL/F during forward inclusion; not retained (Results, Covariate model development)."
    ),
    CONMED_AZA = list(
      description = "Concomitant azathioprine indicator",
      units = "(binary)",
      type = "binary",
      notes = "Evaluated on HCQ CL/F during forward inclusion; not retained (Results, Covariate model development)."
    ),
    CONMED_MMF = list(
      description = "Concomitant mycophenolate mofetil indicator",
      units = "(binary)",
      type = "binary",
      notes = "Evaluated on HCQ CL/F during forward inclusion; not retained (Results, Covariate model development)."
    ),
    CYP2D6_PM = list(
      description = "CYP2D6 poor metaboliser phenotype (*4/*5)",
      units = "(binary)",
      type = "binary",
      notes = "Visual relationship noted with ETA CL/F for HCQ and DHCQ (highest HCQ:DHCQ molar ratio, Supplemental Figure 3), but not formally evaluated for model inclusion because only 1 subject (4%) was a poor metaboliser (Table 1; Results, Covariate model development)."
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "hydroxychloroquine",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "hydroxychloroquine",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    central_dhcq = list(
      analyte = "desethylhydroxychloroquine",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 25L,
    n_studies = 1L,
    n_observations = "88 plasma HCQ and 88 plasma DHCQ concentrations (0 BQL) from 25 analysed subjects (26 recruited, 1 dropped out prior to sampling); up to 4 visits over 6 months (baseline, day 14, day 30, day 180)",
    age_range = "9-17 years",
    age_median = "15 years",
    weight_range = "39-118 kg",
    weight_median = "66 kg",
    bmi_pct_95th = "median 91% (range 9-184%) of CDC 95th percentile",
    sex_female_pct = 84,
    race_ethnicity = c(White = 24, Black = 8, Asian = 8, Other = 56, Unknown = 4),
    ethnicity = c(Hispanic = 36, Not_Hispanic = 52, Unknown = 12),
    cyp2d6_phenotype = c(Normal = 52, Intermediate = 36, Poor = 4, Missing = 8),
    disease_state = "Paediatric systemic lupus erythematosus (pSLE) enrolled in the CARRA Registry and maintained on standard-of-care oral HCQ sulfate for >=3 months",
    dose_range = "87.5-400 mg/day oral HCQ sulfate (median 300 mg/day), electronically monitored via pill-bottle cap",
    regions = "USA (11 states, direct-to-family remote study, NCT04358302)",
    assay = "K2 EDTA plasma LC-MS/MS (Q2 Solutions), calibration range 1-500 ng/mL (LLOQ 1 ng/mL) for both HCQ and DHCQ",
    notes = paste(
      "Demographics from Table 1. Median sampling time 18.5 h (IQR 8.31-22.6 h)",
      "after dose. Observed median (range) plasma concentrations: HCQ 130 ng/mL",
      "(1.74-771 ng/mL), DHCQ 52.25 ng/mL (1.76-342 ng/mL); median (range)",
      "HCQ:DHCQ molar ratio 1.99 (0.79-5.0). Fitted in Phoenix NLME 8.4",
      "(FOCE-ELS / QRPEM) in molar units (MW HCQ 335.872 g/mol, DHCQ 307.82 g/mol).",
      sep = " "
    )
  )

  ini({
    # Absorption parameters fixed from prior literature (Methods, ref 22 / Balevic 2019; Table 2)
    lka <- fixed(log(1.15)); label("First-order absorption rate constant (1/h)") # Table 2 'Ka (1/hour)' = 1.15 (fixed)
    ltlag <- fixed(log(0.39)); label("Absorption lag time (h)") # Table 2 'Tlag (hour)' = 0.39 (fixed)

    # Structural PK parameters for HCQ and DHCQ (Table 2; Supplemental Figure 1)
    lcl <- log(60.6); label("Apparent oral clearance of hydroxychloroquine for a 70 kg patient (L/h)") # Table 2 'CL/F (L/hour/70 kg)' = 60.6 (RSE 20.7%)
    lvc <- log(73540); label("Apparent volume of distribution of hydroxychloroquine (L)") # Table 2 'V/F (L)' = 73540 (RSE 31.1%)
    lvc_dhcq <- log(6788); label("Apparent volume of distribution of desethylhydroxychloroquine (L)") # Table 2 'V/FDHCQ (L)' = 6788 (RSE 72.9%)
    lcl_dhcq <- log(22.2); label("Apparent clearance of desethylhydroxychloroquine for a 70 kg patient (L/h)") # Table 2 'CL/FDHCQ (L/hour/70 kg)' = 22.2 (RSE 19.5%)

    # Fixed formation fraction from HCQ to DHCQ (Methods, ref 23 / Karunajeewa 2010; Supplemental Figure 1)
    fm <- fixed(0.18); label("Fraction of hydroxychloroquine clearance forming desethylhydroxychloroquine (fraction)") # Methods; Supplemental Figure 1 'Fixed Formation CL (HCQ CL/F * 0.18)'

    # Estimated allometric body-weight exponents (Table 2; Eqs. 12-13)
    cov_wt_cl <- 0.59; label("Allometric exponent of weight/70 on hydroxychloroquine CL/F (unitless)") # Table 2 'Exponential scaling of weight/70 on HCQ CL/F' = 0.59 (RSE 85.5%)
    cov_wt_cl_dhcq <- 1.20; label("Allometric exponent of weight/70 on desethylhydroxychloroquine CL/F (unitless)") # Table 2 'Exponential scaling of weight/70 on DHCQ CL/F' = 1.20 (RSE 45.4%)

    # Between-subject variability (Table 2; Methods defines %CV = 100*sqrt(omega^2),
    # confirmed by Supplement p. 10 exact %CV = 100*sqrt(exp(omega^2) - 1):
    # 35.9% for CL/F, 97.1% for V/F, 50.7% for CL/FDHCQ).
    etalcl ~ 0.121104 # Table 2 BSV 'CL/F' = 34.8% CV (RSE 5.8%); omega^2 = 0.348^2 = 0.121104
    etalvc ~ 0.664225 # Table 2 BSV 'V/F' = 81.5% CV (RSE 32.4%); omega^2 = 0.815^2 = 0.664225
    etalcl_dhcq ~ 0.229441 # Table 2 BSV 'CL/FDHCQ' = 47.9% CV (RSE 9.6%); omega^2 = 0.479^2 = 0.229441

    # Residual error (Table 2, proportional SD expressed as fraction; bootstrap 0.3-0.5 and 0.4-0.5)
    propSd <- 0.393; label("Proportional residual error SD for hydroxychloroquine (fraction)") # Table 2 'Proportional error, HCQ (%)' = 39.3% (RSE 22.2%)
    propSd_dhcq <- 0.457; label("Proportional residual error SD for desethylhydroxychloroquine (fraction)") # Table 2 'Proportional error, DHCQ (%)' = 45.7% (RSE 20.1%)
  })

  model({
    # Molecular weights of HCQ and DHCQ free bases (Methods, Population PK analysis):
    # simultaneous fitting used molar concentrations, so 1 mol HCQ forms 1 mol DHCQ.
    mw_hcq <- 335.872
    mw_dhcq <- 307.82

    # Individual PK parameters (Eqs. 8-13)
    ka <- exp(lka)
    tlag <- exp(ltlag)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc)
    cl_dhcq <- exp(lcl_dhcq + etalcl_dhcq) * (WT / 70)^cov_wt_cl_dhcq
    vc_dhcq <- exp(lvc_dhcq)

    # Elimination rate constants (Supplemental Figure 1)
    kel <- cl / vc
    kel_dhcq <- cl_dhcq / vc_dhcq

    # ODE system (Supplemental Figure 1):
    # Total HCQ elimination = (1 - fm)*kel + fm*kel = kel;
    # Formation flux into DHCQ carries molar mass ratio mw_dhcq / mw_hcq so
    # central_dhcq holds mg of DHCQ.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    d/dt(central_dhcq) <- (mw_dhcq / mw_hcq) * fm * kel * central - kel_dhcq * central_dhcq

    alag(depot) <- tlag

    # Plasma concentrations: mg / L * 1000 = ng/mL
    Cc <- 1000 * central / vc
    Cc_dhcq <- 1000 * central_dhcq / vc_dhcq

    Cc ~ prop(propSd)
    Cc_dhcq ~ prop(propSd_dhcq)
  })
}
