Mathes_2019_icg_rat_hemorrhage <- function() {
  description <- "Preclinical (rat). Two-compartment IV population PK model for indocyanine green (ICG) in anesthetized Sprague-Dawley rats after hemorrhagic shock and resuscitation (Mathes 2019, NONMEM). The paper reports a 1-compartment model is statistically sufficient for this group; the 2-compartment parameters are reproduced here for consistency with the other shock conditions."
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
    disease_state = "hemorrhagic shock (MAP 35 +/- 5 mmHg for 90 min) with resuscitation and 2 h reperfusion",
    dose_range = "ICG 2.5 mg/h continuous IV infusion for 60 min to steady state, then infusion stopped",
    notes = paste(
      "Male Sprague-Dawley rats, 200-250 g. Hemorrhage by arterial blood withdrawal to MAP 35 +/- 5 mmHg",
      "for 90 min, resuscitated with 60% of shed blood then 2 h reperfusion (Mathes 2019, Section 2.3).",
      "PDR ICG measured after a 60-min continuous ICG infusion (2.5 mg/h) to steady state (Section 2.4)."
    )
  )

  ini({
    # Parameterized from Table 2 (2-compartment model, Hemorrhage column). CL and Q are derived from
    # the reliable {V1, V2, k10, k12} because Table 2's 'mL/min/m2' clearances do not reconcile with
    # k10*V1 (see sham file). For hemorrhage the paper states a 1-compartment model is sufficient, so
    # the 2-compartment distribution parameters are weakly identified (k21 from q/vp = 0.019/min vs
    # tabulated 0.01/min); PDR ICG (k10 = 0.04/min) is the identifiable quantity.
    lvc <- fixed(log(20.2)); label("Central volume V1 (mL)")  # Mathes 2019 Table 2, 2-cmt 'ICG Distribution Volume 1 (mL)' = 20.2 (hemorrhage)
    lvp <- fixed(log(85.6)); label("Peripheral volume V2 (mL)")  # Mathes 2019 Table 2, 2-cmt 'ICG Distribution Volume 2 (mL)' = 85.6 (hemorrhage)
    lcl <- fixed(log(0.04 * 20.2)); label("Clearance CL = k10*V1 (mL/min)")  # Mathes 2019 Table 2, k10 = 0.04/min, V1 = 20.2 mL (hemorrhage)
    lq <- fixed(log(0.08 * 20.2)); label("Intercompartmental clearance Q = k12*V1 (mL/min)")  # Mathes 2019 Table 2, k12 = 0.08/min, V1 = 20.2 mL (hemorrhage)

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
