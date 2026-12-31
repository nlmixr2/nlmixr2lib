Jansen_2026_rimteravimab <- function() {
  description <- paste(
    "Two-compartment population PK model with linear elimination for",
    "rimteravimab (XVR011), a bivalent anti-SARS-CoV-2 spike receptor-binding-",
    "domain VHH-Fc construct with an effector-silenced human IgG1 Fc, after a",
    "single intravenous infusion of 250, 500 or 1000 mg in healthy adults",
    "(phase 1a EXEVIR0102) and adults hospitalised for mild-to-moderate",
    "COVID-19 (phase 1b EXEVIR0101). No covariate effects on the structural",
    "parameters; exponential inter-individual variability on CL, Vc, Vp and",
    "Q; proportional residual error estimated separately for the two",
    "studies (higher in the hospitalised patients)."
  )
  reference <- paste(
    "Jansen E, Bockstal V, Herschke F, Olsson Gisleskog P, Rinaldi M,",
    "Boerboom A, Hadi S, Gaibu N, Moutschen M, Tersago D.",
    "Characterization of the VHH-Fc construct rimteravimab in healthy adults",
    "and patients hospitalized for mild-to-moderate COVID-19: Two Phase 1",
    "randomized clinical trials. PLoS Med. 2026;23(5):e1004609.",
    "doi:10.1371/journal.pmed.1004609.",
    "Final parameter estimates are Table 4; model-building steps are Table E",
    "of S1 Appendix.",
    sep = " "
  )
  vignette <- "Jansen_2026_rimteravimab"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")
  dosing <- "central"

  covariateData <- list(
    DIS_COVID19 = list(
      description = "Disease-state indicator; 1 = adult hospitalised for mild-to-moderate COVID-19 (phase 1b EXEVIR0101), 0 = healthy adult volunteer (phase 1a EXEVIR0102).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (healthy volunteer)",
      notes = paste(
        "Selects the study-specific proportional residual SD only:",
        "13.7% in EXEVIR0101 (COVID-19 patients) versus 9.77% in EXEVIR0102",
        "(healthy volunteers) (Jansen 2026 Table 4 and Results text 'higher",
        "residual error in Phase 1b study (13.7%) compared with Phase 1a",
        "study (9.8%)'). Study and patient status map one-to-one in this",
        "analysis, so the indicator is equally the study indicator. Separate",
        "CL, Vc and Vp for patients versus healthy volunteers were each",
        "tested and not retained (S1 Appendix Table E: dObjF -0.85, -0.34 and",
        "-3.69, p = 0.36, 0.56 and 0.055). The complement group is the",
        "healthy volunteers only."
      ),
      source_name = "study (EXEVIR0101 vs EXEVIR0102)"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "rimteravimab",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "rimteravimab",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 51L,
    n_studies = 2L,
    age_range = "20-73 years (healthy volunteers 21-63; patients 26-73)",
    sex_female_pct = 54.9,
    race_ethnicity = c(White = 96.1, Asian = 2.0, Multiple = 2.0),
    disease_state = paste(
      "24 XVR011-treated healthy adults (phase 1a EXEVIR0102, the Netherlands)",
      "and 27 adults hospitalised for mild-to-moderate COVID-19 not requiring",
      "mechanical ventilation or ICU care (phase 1b EXEVIR0101, Belgium and",
      "Moldova; Delta, Omicron BA.1 and recombinant variants)."
    ),
    dose_range = paste(
      "Single IV infusion of 250, 500 or 1000 mg. Phase 1a: 90-minute",
      "infusion at every dose (S1 Protocol). Phase 1b: 10 mg/min, i.e. 25,",
      "50 and 100 minutes for 250, 500 and 1000 mg (S2 Protocol Table 6-2)."
    ),
    regions = "Netherlands (phase 1a); Belgium and Republic of Moldova (phase 1b)",
    notes = paste(
      "Demographics from Jansen 2026 Table 1. The PK-evaluable population is",
      "the 24 active-treated healthy volunteers (8 per dose) plus the 27",
      "patients (8, 10 and 9 by dose actually received; one patient assigned",
      "250 mg received 500 mg). Sex and race percentages are computed over",
      "these 51 subjects from the per-cohort Table 1 counts (placebo",
      "recipients excluded): 12/24 healthy volunteers and 16/27 patients",
      "female (28/51); 22/24 healthy volunteers and 27/27 patients White.",
      "Mean age 35.8 years in active-treated healthy volunteers and 57.3",
      "years in patients. Body weight was not reported and was not tested",
      "as a covariate. Healthy volunteers were sampled to day 85, patients",
      "to day 29."
    )
  )

  ini({
    # Jansen 2026 Table 4 (final population PK model). The paper reports
    # parameters in mL; they are converted to L here so that a dose in mg
    # gives a concentration in mg/L = ug/mL.
    lcl <- log(16.4 / 1000); label("Clearance (L/h)")                                 # Table 4: CL = 16.4 mL/h (SE 3.1%)
    lvc <- log(3620 / 1000); label("Central volume of distribution (L)")              # Table 4: Vc = 3,620 mL (SE 3.2%)
    lvp <- log(4730 / 1000); label("Peripheral volume of distribution (L)")           # Table 4: Vp = 4,730 mL (SE 4.1%)
    lq <- log(70.0 / 1000); label("Intercompartmental clearance (L/h)")              # Table 4: Q = 70.0 mL/h (SE 6.4%)

    # Table 4 'IIV (%)' column, exponential IIV; read as a CV and converted
    # with omega^2 = log(1 + CV^2).
    etalcl ~ log(1 + 0.219^2)                                                         # Table 4: IIV CL = 21.9%
    etalvc ~ log(1 + 0.204^2)                                                         # Table 4: IIV Vc = 20.4%
    etalvp ~ log(1 + 0.242^2)                                                         # Table 4: IIV Vp = 24.2%
    etalq ~ log(1 + 0.311^2)                                                          # Table 4: IIV Q = 31.1%

    propSd_Cc_patient <- 0.137; label("Proportional residual SD, COVID-19 patients, EXEVIR0101 (fraction)") # Table 4: residual error EXEVIR0101 = 13.7% (SE 14%)
    propSd_Cc_hv <- 0.0977; label("Proportional residual SD, healthy volunteers, EXEVIR0102 (fraction)")   # Table 4: residual error EXEVIR0102 = 9.77% (SE 9.2%)
  })

  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + etalvp)
    q <- exp(lq + etalq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc

    propSd <- propSd_Cc_patient * DIS_COVID19 + propSd_Cc_hv * (1 - DIS_COVID19)
    Cc ~ prop(propSd)
  })
}
