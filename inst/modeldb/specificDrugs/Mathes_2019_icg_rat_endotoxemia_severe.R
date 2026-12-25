Mathes_2019_icg_rat_endotoxemia_severe <- function() {
  description <- "Preclinical (rat). Two-compartment IV population PK model for indocyanine green (ICG) in anesthetized Sprague-Dawley rats with severe endotoxemia (LPS 10 mg/kg; Mathes 2019, NONMEM)."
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
    disease_state = "severe endotoxemia (lipopolysaccharide E. coli O26:B6, 10 mg/kg intraperitoneally, 6 h)",
    dose_range = "ICG 2.5 mg/h continuous IV infusion for 60 min to steady state, then infusion stopped",
    notes = paste(
      "Male Sprague-Dawley rats, 200-250 g. Endotoxemia induced by LPS 10 mg/kg intraperitoneally;",
      "PDR ICG measured 6 h after induction (Mathes 2019, Section 2.3-2.4). Severe endotoxemia",
      "significantly reduced PDR ICG versus sham (Figure 2). The peripheral volume V2 is markedly",
      "attenuated (to <10% of sham)."
    )
  )

  ini({
    # Parameterized from Table 2 (2-compartment model, Severe Endotoxemia column). CL and Q are
    # derived from the reliable {V1, V2, k10, k12} because Table 2's 'mL/min/m2' clearances do not
    # reconcile with k10*V1 (see sham file). k10 = 0.12/min corresponds to PDR ICG ~12 percent/min.
    lvc <- fixed(log(14.1)); label("Central volume V1 (mL)")  # Mathes 2019 Table 2, 2-cmt 'ICG Distribution Volume 1 (mL)' = 14.1 (severe endotoxemia)
    lvp <- fixed(log(25.5)); label("Peripheral volume V2 (mL)")  # Mathes 2019 Table 2, 2-cmt 'ICG Distribution Volume 2 (mL)' = 25.5 (severe endotoxemia)
    lcl <- fixed(log(0.12 * 14.1)); label("Clearance CL = k10*V1 (mL/min)")  # Mathes 2019 Table 2, k10 = 0.12/min, V1 = 14.1 mL (severe endotoxemia)
    lq <- fixed(log(0.33 * 14.1)); label("Intercompartmental clearance Q = k12*V1 (mL/min)")  # Mathes 2019 Table 2, k12 = 0.33/min, V1 = 14.1 mL (severe endotoxemia)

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
