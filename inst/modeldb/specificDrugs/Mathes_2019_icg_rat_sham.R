Mathes_2019_icg_rat_sham <- function() {
  description <- "Preclinical (rat). Two-compartment IV population PK model for indocyanine green (ICG) in anesthetized Sprague-Dawley rats, sham-operated controls (Mathes 2019, NONMEM). Reproduces the measured plasma disappearance rate (PDR ICG approximately 15 percent/min)."
  reference <- "Mathes A, Plata C, Rensing H, Kreuer S, Fink T, Raddatz A. Plasma Disappearance Rate of Indocyanine Green for Determination of Liver Function in Three Different Models of Shock. Diagnostics (Basel). 2019 Aug 31;9(3):108. doi:10.3390/diagnostics9030108. PMID 31480421."
  vignette <- "Mathes_2019_icg"
  units <- list(time = "min", dosing = "mg", concentration = "mg/mL")

  compartmentData <- list(
    central = list(analyte = "indocyanine green", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "indocyanine green", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "rat (Sprague-Dawley)",
    n_subjects = 6L,
    n_studies = 1L,
    weight_range = "200-250 g",
    sex_female_pct = 0,
    disease_state = "sham-operated control (anesthetized, laparotomy without hemorrhage or endotoxemia)",
    dose_range = "ICG 2.5 mg/h continuous IV infusion for 60 min to steady state, then infusion stopped",
    notes = paste(
      "Male Sprague-Dawley rats, 200-250 g, sodium pentobarbital anesthesia. Sham animals received",
      "Ringer's solution 10 mL/kg/h without hemorrhage or endotoxemia (Mathes 2019, Section 2.3).",
      "PDR ICG measured after a 60-min continuous ICG infusion (2.5 mg/h) to steady state; plasma",
      "sampled at 0, 2, 4, 6, 8, 10, 15, 20 min after stopping the infusion (Section 2.4)."
    )
  )

  ini({
    # Parameterized from Table 2 (2-compartment model, Sham column). The clearances in Table 2
    # are tabulated as 'mL/min/m2' and are on a scale that does not reconcile with k10*V1 (about
    # 100x), whereas the micro-rate constants reproduce the measured PDR ICG (k10 = 0.15/min <->
    # PDR approx 15 percent/min, Figure 2) and the reported volume ratio (V2/V1 = 17.9 = k12/k21).
    # CL and Q are therefore derived from the reliable {V1, V2, k10, k12}: cl = k10*V1, q = k12*V1.
    lvc <- fixed(log(16.2)); label("Central volume V1 (mL)")  # Mathes 2019 Table 2, 2-cmt 'ICG Distribution Volume 1 (mL)' = 16.2 (sham)
    lvp <- fixed(log(289.9)); label("Peripheral volume V2 (mL)")  # Mathes 2019 Table 2, 2-cmt 'ICG Distribution Volume 2 (mL)' = 289.9 (sham)
    lcl <- fixed(log(0.15 * 16.2)); label("Clearance CL = k10*V1 (mL/min)")  # Mathes 2019 Table 2, k10 = 0.15/min, V1 = 16.2 mL (sham)
    lq <- fixed(log(0.13 * 16.2)); label("Intercompartmental clearance Q = k12*V1 (mL/min)")  # Mathes 2019 Table 2, k12 = 0.13/min, V1 = 16.2 mL (sham)

    propSd <- fixed(0); label("Proportional residual error (fraction)")  # not reported; NONMEM population fit implies a residual model but the paper tabulates no estimate (see vignette Errata)
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    k10 <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -(k10 + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
