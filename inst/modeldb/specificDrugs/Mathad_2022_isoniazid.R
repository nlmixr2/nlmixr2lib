Mathad_2022_isoniazid <- function() {
  description <- paste(
    "One-compartment population PK model for oral isoniazid in pregnant",
    "and postpartum women living with and without HIV on once-weekly 3HP",
    "tuberculosis preventive therapy (IMPAACT 2001; Mathad 2022).",
    "Absorption is modeled with two transit compartments and shared",
    "transit/absorption rate ktr = 3 / MTT. A two-class NONMEM mixture",
    "model on apparent clearance separates slow acetylators (11.7 L/h,",
    "estimated population proportion 0.706) and fast acetylators (40.8",
    "L/h, proportion 0.294), supplied here via the MIX_FAST_ELIM class",
    "indicator. Neither pregnancy nor HIV status significantly affected",
    "isoniazid pharmacokinetics. Inter-individual variability is on MTT",
    "only (51.7% CV); residual error is proportional (37.6% CV).",
    "Companion rifapentine/desacetyl rifapentine model:",
    "modellib('Mathad_2022_rifapentine').",
    sep = " "
  )
  reference <- paste(
    "Mathad JS, Savic R, Britto P, Jayachandran P, Wiesner L,",
    "Montepiedra G, Norman J, Zhang N, Townley E, Chakhtoura N,",
    "Bradford S, Patil S, Popson S, Chipato T, et al. Pharmacokinetics",
    "and Safety of 3 Months of Weekly Rifapentine and Isoniazid for",
    "Tuberculosis Prevention in Pregnant Women.",
    "Clin Infect Dis. 2022;74(9):1604-1613. doi:10.1093/cid/ciab665.",
    sep = " "
  )
  vignette <- "Mathad_2022_rifapentine_isoniazid"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(
      analyte = "isoniazid",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "isoniazid",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit2 = list(
      analyte = "isoniazid",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "isoniazid",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    MIX_FAST_ELIM = list(
      description = paste(
        "Latent mixture-model class indicator for isoniazid acetylator",
        "phenotype: 1 = fast acetylator (typical CL/F = 40.8 L/h),",
        "0 = slow acetylator (typical CL/F = 11.7 L/h).",
        sep = " "
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (slow acetylator; majority class, estimated proportion 0.706)",
      notes = paste(
        "Not a measured clinical or pharmacogenetic covariate: NAT2",
        "genotyping was not performed in IMPAACT 2001 (Mathad 2022",
        "Discussion). A NONMEM mixture model estimated the slow-acetylator",
        "proportion Pslow_acetylator = 0.706 (RSE 10%; Supplemental",
        "Table 2), so the fast-acetylator proportion is 1 - 0.706 = 0.294.",
        "Data supported two subpopulations (slow and fast) rather than",
        "three (slow, intermediate, fast; Supplemental Materials p. 2).",
        "For population simulation, draw MIX_FAST_ELIM ~ Bernoulli(0.294)",
        "per subject; for typical-value simulation, evaluate",
        "MIX_FAST_ELIM = 0 (slow) and MIX_FAST_ELIM = 1 (fast) separately.",
        sep = " "
      ),
      source_name = "MIXTURE subpopulation (1 = fast acetylator, 0 = slow acetylator)"
    )
  )

  covariatesDataExcluded <- list(
    PREG = list(
      description = "Pregnancy status indicator (1 = antepartum, 0 = postpartum)",
      units = "(binary)",
      type = "binary",
      notes = "Evaluated in IMPAACT 2001; pregnancy and trimester had no significant impact on isoniazid PK (Mathad 2022 Results and Figure 3) and were not retained in the final model."
    ),
    HIV_POS = list(
      description = "HIV infection status indicator (1 = HIV-positive on efavirenz-based ART, 0 = HIV-negative)",
      units = "(binary)",
      type = "binary",
      notes = "Evaluated in IMPAACT 2001; HIV status had no significant impact on isoniazid PK (Mathad 2022 Results and Figure 3) and was not retained in the final model."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 50L,
    n_studies = 1L,
    age_range = "adults >= 18 years; median 27 years (IQR 20-32)",
    age_median = "27 years",
    weight_range = "median 61 kg (IQR 56-67)",
    weight_median = "61 kg",
    sex_female_pct = 100,
    race_ethnicity = c(
      BlackAfricanNonHispanic = 62,
      BlackCaribbeanNonHispanic = 32,
      AsianPacificIslander = 6
    ),
    ga_range = "14-34 weeks at entry; median 26 weeks (IQR 20-30)",
    hiv_positive_pct = 40,
    disease_state = paste(
      "Pregnant women (singleton pregnancy, 14-34 weeks gestation) with",
      "indications for latent tuberculosis preventive therapy (household",
      "contact with pulmonary TB or living with HIV with latent TB); 20",
      "of 50 (40%) living with HIV on efavirenz-based ART (median CD4",
      "510 cells/mm^3, IQR 390-877).",
      sep = " "
    ),
    dose_range = paste(
      "Isoniazid 900 mg once weekly for 12 directly observed doses",
      "co-administered with rifapentine 900 mg once weekly and pyridoxine",
      "(3HP regimen).",
      sep = " "
    ),
    regions = "Haiti, Kenya, Malawi, Thailand, and Zimbabwe (IMPAACT 2001; NCT02651259)",
    sampling_design = paste(
      "Cohort 1 (n = 25, second trimester at entry) and Cohort 2 (n = 25,",
      "third trimester at entry): intensive PK at dose 1 and sparse PK at",
      "dose 12 (isoniazid profiles plotted at 1, 2, and 4 h post-dose in",
      "Figure 3 and Supplemental Figure 2). Concentrations below LLOQ",
      "(0.105 mg/L) were excluded from modeling.",
      sep = " "
    ),
    notes = paste(
      "Baseline demographics from Mathad 2022 Table 1. Model structure",
      "and parameter estimates from Supplemental Materials (pp. 2-3) and",
      "Supplemental Table 2; estimated slow-acetylator proportion",
      "Pslow_acetylator = 0.706 (RSE 10%).",
      sep = " "
    )
  )

  ini({
    # Isoniazid structural PK parameters; Supplemental Table 2.
    # Slow-acetylator clearance is the reference (MIX_FAST_ELIM = 0);
    # fast-acetylator clearance is encoded via the log ratio
    # cov_mix_fast_elim_cl = log(40.8 / 11.7). The estimated slow-acetylator
    # population proportion Pslow_acetylator = 0.706 (RSE 10%) is applied
    # externally when sampling MIX_FAST_ELIM ~ Bernoulli(1 - 0.706).
    lcl <- log(11.7)
    label("Isoniazid apparent clearance CL/F; slow acetylators (L/h)") # Supplemental Table 2 'CL/F [slow-acetylators]' = 11.7 L/hr (RSE 12%)
    cov_mix_fast_elim_cl <- log(40.8 / 11.7)
    label("Log ratio of fast- to slow-acetylator isoniazid CL/F (unitless)") # Supplemental Table 2 'CL/F [fast-acetylators]' = 40.8 L/hr (RSE 6%) vs slow 11.7 L/hr

    lvc <- log(85.6)
    label("Isoniazid apparent central volume V/F (L)") # Supplemental Table 2 'V/F' = 85.6 L (RSE 6%)
    lmtt <- log(1.16)
    label("Isoniazid absorption mean transit time MTT (h)") # Supplemental Table 2 'MTT' = 1.16 hr (RSE 11%)

    # Inter-individual variability; Supplemental Table 2 reports IIV on MTT
    # only (51.7% CV, converted via omega^2 = log(1 + CV^2)). No IIV was
    # estimated on CL/F or V/F.
    etalmtt ~ log(1 + 0.517^2) # Supplemental Table 2 'MTT' IIV = 51.7% CV (RSE 14%)

    # Proportional residual error; Supplemental Table 2.
    propSd <- 0.376
    label("Isoniazid proportional residual error (fraction)") # Supplemental Table 2 'Proportional error' = 37.6% CV (RSE 7%)
  })

  model({
    # 1. Individual PK parameters.
    # MIX_FAST_ELIM = 0 -> CL/F = 11.7 L/h (slow acetylators)
    # MIX_FAST_ELIM = 1 -> CL/F = 40.8 L/h (fast acetylators)
    cl <- exp(lcl + cov_mix_fast_elim_cl * MIX_FAST_ELIM)
    vc <- exp(lvc)
    mtt <- exp(lmtt + etalmtt)

    # 2. Micro-constants.
    # Two transit compartments between depot and central (3 first-order
    # transfers, shared rate constant ktr = (2 + 1) / MTT = 3 / MTT).
    ktr <- 3 / mtt
    ka <- ktr
    kel <- cl / vc

    # 3. ODE system.
    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ka * transit2
    d/dt(central) <- ka * transit2 - kel * central

    # 4. Observation and proportional residual error.
    # Dose in mg and volume in L yield concentration in mg/L (= ug/mL).
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
