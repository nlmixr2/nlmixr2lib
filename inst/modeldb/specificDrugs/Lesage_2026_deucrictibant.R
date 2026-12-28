Lesage_2026_deucrictibant <- function() {
  description <- paste(
    "Two-compartment oral population PK model for deucrictibant (PHA-022121),",
    "an oral bradykinin B2 receptor antagonist, coupled to simple-Emax PK/PD",
    "models for the percent inhibition of bradykinin-induced diastolic blood",
    "pressure, cardiac output, and heart rate changes in a human bradykinin-",
    "challenge study (healthy adults)."
  )
  reference <- paste(
    "Lesage A, et al. (2026) The bradykinin-challenge model successfully predicts",
    "the efficacious dose range of deucrictibant in bradykinin-mediated angioedema.",
    "Front Immunol 17:1960471. doi:10.3389/fimmu.2026.1960471.",
    "PK parameters from Supplementary Table 6; PK/PD Emax parameters from",
    "Supplementary Table 5 and Table 1."
  )
  vignette <- "Lesage_2026_deucrictibant"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(
      analyte = "deucrictibant",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "deucrictibant",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "deucrictibant",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 16,
    n_studies = 1,
    age_range = "22-54 years",
    weight_range = "58-98 kg",
    sex_female_pct = 6.25,
    race_ethnicity = c(White = 93.75, Asian = 6.25),
    disease_state = "healthy participants (bradykinin-challenge proof-of-mechanism)",
    dose_range = "12 mg or 22 mg single oral dose (immediate-release)",
    notes = paste(
      "Phase 1 study PHA022121-C001 Part 2 (EudraCT 2018-004468-72);",
      "20 participants enrolled (19 men, 1 woman), 16 received active",
      "deucrictibant (8 at 12 mg, 8 at 22 mg) and contributed to the PK/PD",
      "models; 4 received placebo. Demographics from Supplementary Table 1.",
      "The population PK model (Supplementary Table 6) was developed in",
      "parallel from the 12 mg and 22 mg Phase 1 data."
    )
  )

  ini({
    # --- Structural PK (2-compartment, first-order oral absorption) ---
    # Apparent (/F) parameters: only oral data were available, so F is not
    # separately identifiable and is effectively 1. Supplementary Table 6.
    lka <- log(3.69) # Supp. Table 6 Ka = 3.69 1/h
    label("Absorption rate constant (1/h)")
    lcl <- log(33.8) # Supp. Table 6 CL/F = 33.8 L/h
    label("Apparent clearance CL/F (L/h)")
    lvc <- log(115) # Supp. Table 6 V2/F = 115 L
    label("Apparent central volume V2/F (L)")
    lq <- log(3.71) # Supp. Table 6 Q/F = 3.71 L/h
    label("Apparent inter-compartmental clearance Q/F (L/h)")
    lvp <- log(22.1) # Supp. Table 6 V3/F = 22.1 L
    label("Apparent peripheral volume V3/F (L)")

    # --- PK/PD simple-Emax structural parameters, one pair per endpoint ---
    # Pinh = Emax * Cp / (Cp + EC50); simple Emax (Hill n = 1) selected for
    # all endpoints. Supplementary Table 5 (point estimates) / Table 1.
    lemax_dbp <- log(66.8) # Supp. Table 5 DBP Emax = 66.8%
    label("Maximum inhibition of BK-induced change in DBP, Emax (%)")
    lec50_dbp <- log(2.34) # Supp. Table 5 DBP EC50 = 2.34 ng/mL
    label("Deucrictibant concentration at half-maximal DBP effect, EC50 (ng/mL)")
    lemax_co <- log(78.3) # Supp. Table 5 CO Emax = 78.3%
    label("Maximum inhibition of BK-induced change in CO, Emax (%)")
    lec50_co <- log(1.68) # Supp. Table 5 CO EC50 = 1.68 ng/mL
    label("Deucrictibant concentration at half-maximal CO effect, EC50 (ng/mL)")
    lemax_hr <- log(76.1) # Supp. Table 5 HR Emax = 76.1%
    label("Maximum inhibition of BK-induced change in HR, Emax (%)")
    lec50_hr <- log(3.3) # Supp. Table 5 HR EC50 = 3.3 ng/mL
    label("Deucrictibant concentration at half-maximal HR effect, EC50 (ng/mL)")

    # --- Inter-individual variability ---
    # Reported as 'omega X = NN%'; interpreted as approximate lognormal CV% and
    # converted to the log-scale variance via omega^2 = log(1 + CV^2).
    etalcl ~ 0.13491 # Supp. Table 6 'omega CL' 38% -> log(1 + 0.38^2)
    etalvc ~ 0.08075 # Supp. Table 6 'omega V2' 29% -> log(1 + 0.29^2)
    etalka ~ 0.42715 # Supp. Table 6 'omega Ka' 73% -> log(1 + 0.73^2)
    etalemax_dbp ~ 0.02849 # Supp. Table 5 'omega Emax' DBP 17% -> log(1 + 0.17^2)
    etalec50_dbp ~ 0.56369 # Supp. Table 5 'omega EC50' DBP 87% -> log(1 + 0.87^2)
    etalemax_co ~ 0.12833 # Supp. Table 5 'omega Emax' CO 37% -> log(1 + 0.37^2)
    etalec50_co ~ 1.96717 # Supp. Table 5 'omega EC50' CO 248% -> log(1 + 2.48^2)

    # --- Residual error ---
    propSd <- 0.33 # Supp. Table 6 'sigma proportional' 33%
    label("Proportional residual error on deucrictibant concentration (fraction)")
    # The PD additive residuals are carried on the Pinh (percent-inhibition)
    # output scale. Supplementary Table 5 labels their units as mmHg / (L/min) /
    # bpm, which are inconsistent with the dimensionless Pinh modelled by Eq. S.2;
    # the reported magnitudes are kept and the unit inconsistency is noted in the
    # vignette Errata.
    addSd_pinh_dbp <- 14 # Supp. Table 5 DBP 'sigma additive' = 14
    label("Additive residual SD on DBP percent inhibition (%)")
    addSd_pinh_co <- 1.1 # Supp. Table 5 CO 'sigma additive' = 1.1
    label("Additive residual SD on CO percent inhibition (%)")
    addSd_pinh_hr <- 4.6 # Supp. Table 5 HR 'sigma additive' = 4.6
    label("Additive residual SD on HR percent inhibition (%)")
  })

  model({
    # Individual PK parameters
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)

    # Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Disposition (2-compartment, first-order oral absorption)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Plasma concentration: central (mg) / vc (L) = mg/L; * 1000 -> ng/mL
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)

    # Individual PK/PD parameters
    emax_dbp <- exp(lemax_dbp + etalemax_dbp)
    ec50_dbp <- exp(lec50_dbp + etalec50_dbp)
    emax_co <- exp(lemax_co + etalemax_co)
    ec50_co <- exp(lec50_co + etalec50_co)
    emax_hr <- exp(lemax_hr)
    ec50_hr <- exp(lec50_hr)

    # Simple-Emax inhibition of each BK-induced hemodynamic change (percent)
    pinh_dbp <- emax_dbp * Cc / (Cc + ec50_dbp)
    pinh_co <- emax_co * Cc / (Cc + ec50_co)
    pinh_hr <- emax_hr * Cc / (Cc + ec50_hr)

    pinh_dbp ~ add(addSd_pinh_dbp)
    pinh_co ~ add(addSd_pinh_co)
    pinh_hr ~ add(addSd_pinh_hr)
  })
}
