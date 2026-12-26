Ronaghinia_2021_tylosin_mink <- function() {
  description <- paste(
    "Preclinical (mink, Neovison vison). Two-compartment population PK model for",
    "tylosin in healthy farmed mink, fitted in Phoenix NLME 8.3 (Laplacian engine)",
    "simultaneously to serum concentrations after a single 10 mg/kg intravenous",
    "dose (6 mink) and a single 10 mg/kg oral dose mixed into feed (6 mink).",
    "First-order absorption from a gut depot with bioavailability F, elimination",
    "clearance CL from the central compartment (V1) and distribution clearance Q",
    "to one peripheral compartment (V2). All volumes and clearances are per",
    "kilogram of body weight, so doses are given in mg/kg and concentrations come",
    "out in mg/L (ug/mL). Between-animal variability is exponential on V1 and CL",
    "only. The residual error is combined proportional (multiplicative CV 15%)",
    "plus additive, with a separate additive SD for the intravenous and the oral",
    "experiment, selected by ROUTE_IV. Sibling models from the same paper:",
    "Ronaghinia_2021_tylosin_Sdelphini_timekill (in vitro time-kill model),",
    "Ronaghinia_2021_tylosin_mink_pkpd (this PK driving that time-kill model),",
    "Ronaghinia_2021_tylosin_faucmic and Ronaghinia_2021_tylosin_ftmic (the",
    "sigmoid Imax PK/PD-index fits)."
  )
  reference <- paste(
    "Ronaghinia AA, Birch JM, Frandsen HL, Toutain PL, Damborg P, Struve T. (2021).",
    "Evaluating a tylosin dosage regimen for treatment of Staphylococcus delphini",
    "infection in mink (Neovison vison): a pharmacokinetic-pharmacodynamic approach.",
    "Veterinary Research 52:34. doi:10.1186/s13567-021-00906-0. PMCID: PMC7913401.",
    "PK parameters: Table 2. Structural model: 'PK modeling of in vivo",
    "concentration-time data' and Results.",
    sep = " "
  )
  vignette <- "Ronaghinia_2021_tylosin"

  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "mg/L (ug/mL)"
  )
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(analyte = "tylosin", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tylosin", units = "mg/kg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "tylosin", units = "mg/kg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    ROUTE_IV = list(
      description = "Indicator for intravenous administration of tylosin",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (oral tylosin phosphate mixed into feed)",
      notes = paste(
        "Per-animal route indicator (1 = single 10 mg/kg cephalic intravenous injection, first",
        "experiment; 0 = single 10 mg/kg oral dose in feed, second experiment). Each mink received",
        "one route only. Ronaghinia 2021 Table 2 estimates a separate additive residual SD for each",
        "experiment ('SD IV' = 0.020 ug/mL, 'SD Oral' = 0.006 ug/mL) with one shared multiplicative",
        "term; model() selects the additive SD with ROUTE_IV. Where the dose enters is set by the",
        "event-table cmt (central for IV, depot for oral), not by this column.",
        sep = " "
      ),
      source_name = "IV / oral experiment (Ronaghinia 2021 Table 2 rows 'SD IV' and 'SD Oral')"
    )
  )

  covariatesDataExcluded <- list(
    SAMPLE_SITE = list(
      description = "Blood sampling site (cephalic vein vs nail clipping)",
      units = "(categorical)",
      type = "categorical",
      notes = "Tested as a covariate on CL in the intravenous experiment, where paired vein and nail samples were taken; it did not lower the BIC and was not retained (Results, 'The PK parameters and disposition of TYL in mink'). No effect size is reported."
    )
  )

  population <- list(
    species = "mink (Neovison vison)",
    n_subjects = 12L,
    n_studies = 2L,
    age_range = "not reported (adult farmed mink)",
    weight_range = "not reported; doses and parameters are per kg body weight",
    sex_female_pct = 0,
    disease_state = "healthy",
    dose_range = "single 10 mg/kg intravenous injection (tylosin 20%, 6 mink) or single 10 mg/kg oral dose of tylosin phosphate mixed into 135-150 g feed after an 18 h fast (6 mink)",
    regions = "Denmark",
    notes = paste(
      "Healthy brown male mink from a commercial farm, acclimatised 7-10 days. IV experiment: paired",
      "cephalic-vein and nail samples at 0.25, 0.5, 1, 2, 6, 10, 15 and 24 h under sevoflurane",
      "anaesthesia; oral experiment: nail samples at 0.5, 1, 2, 6, 10, 15, 24 and 48 h in awake",
      "mink. All animals received 0.2 mg/kg meloxicam subcutaneously. Serum tylosin by LC-QTOF-MS,",
      "LLOQ 30 ng/mL; BQL data handled with the M3 method. Mean free fraction in mink serum 69%",
      "(in vitro ultrafiltration).",
      sep = " "
    )
  )

  ini({
    lka <- log(0.23)
    label("Absorption rate constant ka (1/h)") # Table 2: Ka = 0.23 1/h (SE 0.023)
    lvc <- log(2.24)
    label("Central volume of distribution V1 (L/kg)") # Table 2: V1 = 2.24 L/kg (SE 1.076)
    lvp <- log(1.33)
    label("Peripheral volume of distribution V2 (L/kg)") # Table 2: V2 = 1.33 L/kg (SE 0.523)
    lcl <- log(3.41)
    label("Clearance CL (L/h/kg)") # Table 2: CL = 3.41 L/h/kg (SE 0.756)
    lq <- log(1.97)
    label("Intercompartmental clearance Q (L/h/kg)") # Table 2: Q = 1.97 L/h/kg (SE 1.453)
    lfdepot <- log(0.41)
    label("Oral bioavailability F (fraction)") # Table 2: F = 0.41 (SE 0.150)

    # Table 2 BSV as CV%; Eq. 7 CV = 100*sqrt(exp(omega^2) - 1), so
    # omega^2 = log(1 + CV^2).
    etalvc ~ 0.04400 # Table 2: BSV V1 = 21.21 CV%; log(1 + 0.2121^2) = 0.04400
    etalcl ~ 0.009950 # Table 2: BSV CL = 10.00 CV%; log(1 + 0.10^2) = 0.009950

    propSd <- 0.15
    label("Proportional (multiplicative) residual SD (fraction)") # Table 2: MultiSD = 0.15 (SE 0.114), read as a CV of 15%
    addSd_Cc_iv <- 0.020
    label("Additive residual SD, intravenous experiment (mg/L)") # Table 2: SD IV = 0.020 ug/mL (SE 0.007)
    addSd_Cc_oral <- 0.006
    label("Additive residual SD, oral experiment (mg/L)") # Table 2: SD Oral = 0.006 ug/mL (SE 0.006)
  })

  model({
    ka <- exp(lka)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp)
    cl <- exp(lcl + etalcl)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    f(depot) <- exp(lfdepot)

    Cc <- central / vc

    addSd <- addSd_Cc_oral + (addSd_Cc_iv - addSd_Cc_oral) * ROUTE_IV
    Cc ~ prop(propSd) + add(addSd)
  })
}
