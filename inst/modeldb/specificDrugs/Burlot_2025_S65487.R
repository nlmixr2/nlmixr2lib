Burlot_2025_S65487 <- function() {
  description <- "Three-compartment population PK model for intravenous S65487 (Bcl2 inhibitor) with parallel linear and Michaelis-Menten elimination and saturable Michaelis-Menten distribution into the second peripheral compartment, fitted jointly to a 0.1 mg microdose in healthy volunteers and 25-1200 mg therapeutic doses in patients with hematological malignancies (PAGE 2025 abstract 11358 and poster; Burlot 2025)"
  reference <- "Burlot C, Riglet F, Schmitt A, Fouliard S. Assessment of S65487 PK differences from therapeutic doses to microdose: exploring linear and nonlinear processes. PAGE 33 (2025) Abstr 11358 [www.page-meeting.org/?abstract=11358]."
  vignette <- "Burlot_2025_S65487"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    STUDY_S65487_EXT001 = list(
      description = "Indicator for the S65487 phase 0 microdose study (0.1 mg single IV dose in healthy volunteers); 0 = therapeutic-dose Phase I and Phase I/II trials",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (therapeutic-dose Phase I / Phase I/II trials)",
      notes = "Selects the residual-error model only: Burlot 2025 fitted separate combined error models to the microdose and therapeutic-dose data. No covariate acts on a structural PK parameter.",
      source_name = "Microdose vs Therapeutic doses"
    )
  )

  compartmentData <- list(
    central = list(analyte = "S65487", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "S65487", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "S65487", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_observations = 1822L,
    n_studies = 3L,
    age_range = "not reported in abstract or poster",
    weight_range = "not reported in abstract or poster",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in abstract or poster",
    disease_state = "Phase 0 microdose study: healthy volunteers (0.1 mg single IV dose). Phase I and Phase I/II trials: cancer patients with hematological malignancies.",
    dose_range = "0.1 mg single IV microdose; 25-1200 mg IV in Phase I (25-1200 mg weekly; 200-1000 mg intensified) and Phase I/II (50-100 mg weekly; 133, 267 and 533 mg; 153 and 300 mg) trials",
    regions = "not reported in abstract or poster",
    notes = "PAGE 33 (2025) Abstr 11358 and accompanying poster (Figure 1, Figure 3F). 1822 S65487 PK samples total (84 from healthy volunteers in the microdose study, 1738 from cancer patients in Phase I/II trials). Total subject count and baseline demographics are not reported in the abstract or poster. Earlier interim fit preceding Burlot 2026 (modellib('Burlot_2026_S65487_microdose_pk'), 2031 samples)."
  )

  ini({
    # Poster Figure 3F (Final popPK model, Monolix SAEM, BIC = 24430.74)
    lcl <- log(10.41)
    label("Linear clearance CL (L/h)") # Poster Figure 3F 'Cl (L/h)' 10.41 (RSE 6.59%)
    lvc <- log(8.41)
    label("Central volume V1 (L)") # Poster Figure 3F 'V1 (L)' 8.41 (RSE 11.1%)
    lvmax <- log(727.72)
    label("Maximum Michaelis-Menten elimination rate Vme (ug/h)") # Poster Figure 3F 'Vme' 727.72 (RSE 21.5%); printed as ng/mL.h on poster, verified as amount rate ug/h against Figure 3E/3G/2B
    lkm <- log(17.74)
    label("Concentration at half-maximal elimination Kme (ng/mL)") # Poster Figure 3F 'Kme (ng/mL)' 17.74 (RSE 26.3%)
    lq <- log(12.69)
    label("Intercompartmental clearance to the 1st peripheral compartment Q2 (L/h)") # Poster Figure 3F 'Q2 (L/h)' 12.69 (RSE 13.2%)
    lvp <- log(15.25)
    label("Volume of the 1st peripheral compartment V2 (L)") # Poster Figure 3F 'V2 (L)' 15.25 (RSE 8.17%)
    lk31 <- log(0.21)
    label("Transfer rate from the 2nd peripheral compartment to central k31 (1/h)") # Poster Figure 3F 'k13 (h-1)' 0.21 (RSE 4.42%); return arrow labeled k31 in Figure 3J
    lvmax_peripheral2 <- log(4912.38)
    label("Maximum Michaelis-Menten distribution rate into the 2nd peripheral compartment Vmd (ug/h)") # Poster Figure 3F 'Vmd' 4912.38 (RSE 12.1%); printed as ng/mL.h on poster, verified as amount rate ug/h against Figure 3E/3G/2B
    lkm_peripheral2 <- log(131.08)
    label("Concentration at half-maximal distribution Kmd (ng/mL)") # Poster Figure 3F 'Kmd (ng/mL)' 131.08 (RSE 14.4%)

    # IIV -- Poster Figure 3F 'Random effects (R.S.E.%)' reports Monolix log-scale
    # standard deviations omega (unitless); variances below are omega^2.
    # No IIV correlation is reported in the poster (diagonal omega matrix).
    # Vme, Kme, k31, Vmd, and Kmd have no IIV ('-' in Figure 3F).
    etalcl ~ 0.3969 # Poster Figure 3F 'Cl' random effect omega 0.63 (RSE 9.62%), variance 0.63^2 = 0.3969 (69.8% CV)
    etalvc ~ 1 # Poster Figure 3F 'V1' random effect omega 1 (RSE 8.05%), variance 1^2 = 1 (131.1% CV)
    etalq ~ 1.1881 # Poster Figure 3F 'Q2' random effect omega 1.09 (RSE 9.12%), variance 1.09^2 = 1.1881 (151.0% CV)
    etalvp ~ 0.4225 # Poster Figure 3F 'V2' random effect omega 0.65 (RSE 6.89%), variance 0.65^2 = 0.4225 (72.5% CV)

    # Residual error: one combined error model per dose group (Monolix default combined1)
    addSd <- 6.51
    label("Additive residual error, therapeutic doses (ng/mL)") # Poster Figure 3F 'Error model (sigma) Therapeutic doses Additive' 6.51 (RSE 20.1%)
    propSd <- 0.39
    label("Proportional residual error, therapeutic doses (fraction)") # Poster Figure 3F 'Error model (sigma) Therapeutic doses Proportional' 0.39 (RSE 2.5%)
    addSd_microdose <- fixed(0.001)
    label("Additive residual error, microdose (ng/mL)") # Poster Figure 3F 'Error model (sigma) Microdose Additive' 0.001 (-)
    propSd_microdose <- 0.1
    label("Proportional residual error, microdose (fraction)") # Poster Figure 3F 'Error model (sigma) Microdose Proportional' 0.1 (RSE 11.6%)
  })

  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)
    k31 <- exp(lk31)
    vmax <- exp(lvmax)
    km <- exp(lkm)
    vmax_peripheral2 <- exp(lvmax_peripheral2)
    km_peripheral2 <- exp(lkm_peripheral2)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Dose in mg and volumes in L give mg/L; x 1000 gives ng/mL (= ug/L, Km units)
    Cc <- central / vc * 1000

    # Vmax values are in ug/h; / 1000 converts the fluxes to mg/h
    elim_mm <- vmax / 1000 * Cc / (km + Cc)
    dist_mm <- vmax_peripheral2 / 1000 * Cc / (km_peripheral2 + Cc)

    # Poster Figure 3J: linear + Michaelis-Menten elimination and saturable
    # distribution into peripheral2 with first-order return k31
    d/dt(central) <- -kel * central - elim_mm - k12 * central + k21 * peripheral1 - dist_mm + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- dist_mm - k31 * peripheral2

    addSd_eff <- addSd * (1 - STUDY_S65487_EXT001) + addSd_microdose * STUDY_S65487_EXT001
    propSd_eff <- propSd * (1 - STUDY_S65487_EXT001) + propSd_microdose * STUDY_S65487_EXT001
    Cc ~ add(addSd_eff) + prop(propSd_eff) + combined1()
  })
}
