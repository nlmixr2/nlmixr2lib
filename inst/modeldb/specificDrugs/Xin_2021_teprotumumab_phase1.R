Xin_2021_teprotumumab_phase1 <- function() {
  description <- "Two-compartment population PK model with parallel linear and Michaelis-Menten elimination for teprotumumab (anti-IGF-1R IgG1, SP2/0-derived material) in adults with advanced solid tumours or lymphoma; the initial dose-selection model of Xin 2021"
  reference <- paste(
    "Xin Y, Xu F, Gao Y, Bhatt N, Chamberlain J, Sile S, Hammel S, Holt RJ,",
    "Ramanathan S. Pharmacokinetics and Exposure-Response Relationship of",
    "Teprotumumab, an Insulin-Like Growth Factor-1 Receptor-Blocking",
    "Antibody, in Thyroid Eye Disease. Clin Pharmacokinet.",
    "2021;60(8):1029-1040. doi:10.1007/s40262-021-01003-3",
    sep = " "
  )
  vignette <- "Xin_2021_teprotumumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(analyte = "teprotumumab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "teprotumumab", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 60L,
    n_studies = 1L,
    n_observations = 816L,
    age_range = "18-81 years",
    weight_range = "48.5-126.1 kg",
    sex_female_pct = 35,
    disease_state = "Advanced solid tumours, non-Hodgkin lymphoma or Hodgkin lymphoma (phase I dose escalation, NCT00400361)",
    dose_range = "1, 3, 9 and 16 mg/kg IV every 3 weeks; 1, 3 and 9 mg/kg IV every week (SP2/0-derived material)",
    regions = "Not reported",
    notes = "Results, 'Dose Selection for Thyroid Eye Disease' of Xin 2021: 60 oncology patients aged 18-81 years, 21 women, weight 48.5-126.1 kg; 816 concentrations from SP2/0-derived teprotumumab. Covariate effects were not evaluated; fitted with NONMEM 6. This model selected the 20 ug/mL target trough (more than 90% saturation of the Michaelis-Menten pathway) behind the 10 then 20 mg/kg every-3-weeks thyroid eye disease regimen; the registration model for CHO-derived material is Xin_2021_teprotumumab."
  )

  ini({
    # Results, 'Dose Selection for Thyroid Eye Disease' paragraph.
    lcl <- log(0.34); label("Linear (nonspecific) clearance CL (L/day)") # Results: 'linear (or nonspecific) CL (estimated to be 0.34 L/day)'
    lvc <- log(3.3); label("Central volume of distribution Vc (L)") # Results: '3.3 L for the volume of central compartment (Vc)'
    lq <- log(0.70); label("Intercompartmental clearance Q (L/day)") # Results: '0.70 L/h for the intercompartment CL (Q)', read as L/day (printed unit is a misprint, see vignette)
    lvp <- log(3.5); label("Peripheral volume of distribution Vp (L)") # Results: '3.5 L for the volume of peripheral compartment (Vp)'
    lvmax <- log(3.02); label("Maximum Michaelis-Menten elimination rate Vmax (mg/day)") # Results: 'maximum metabolic rate (Vmax) of 3.02 mg/day'
    lkm <- log(1.5); label("Michaelis-Menten constant Km (ug/mL)") # Results: 'Michaelis-Menten constant of 1.5 ug/mL'

    # Between-subject variability printed as percentages without a definition;
    # converted with the log-normal omega^2 = log(1 + CV^2). No covariances
    # are reported.
    etalcl ~ log(1 + 0.38^2) # Results: 'between-subject variability was estimated as 38% on CL'
    etalvc ~ log(1 + 0.20^2) # Results: '20% on Vc'
    etalvp ~ log(1 + 0.59^2) # Results: '59% on Vp'

    expSd <- 0.17; label("Residual error on log concentration, log-scale SD (unitless)") # Results: 'The residual (unexplained) variability was 17%'
  })

  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp + etalvp)
    vmax <- exp(lvmax)
    km <- exp(lkm)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Central amount in mg and volume in L, so Cc is in mg/L = ug/mL, the
    # unit of Km; the Michaelis-Menten flux is in mg/day.
    Cc <- central / vc

    d / dt(central) <- -kel * central - vmax * Cc / (km + Cc) - k12 * central + k21 * peripheral1
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc ~ lnorm(expSd)
  })
}
