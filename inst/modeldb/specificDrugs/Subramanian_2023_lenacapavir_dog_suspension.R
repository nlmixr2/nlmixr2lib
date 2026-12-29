Subramanian_2023_lenacapavir_dog_suspension <- function() {
  description <- paste(
    "Preclinical (beagle dog). Two-compartment PK model of lenacapavir (LEN) after",
    "IV infusion and a single subcutaneous (SC) injection of the 100 mg/mL",
    "aqueous suspension in male beagle dogs, with body-weight-normalised",
    "parameters (dose in mg/kg, clearances in L/h/kg, volumes in L/kg). The",
    "bioavailable SC dose is split between two parallel first-order release",
    "processes: a minor direct (fast) release of the soluble fraction from",
    "depot and a major indirect (slow) release of the settled suspension from",
    "depot2 after a lag time. Typical-value model fitted by naive pooling to",
    "mean data (3 dogs per group); no IIV is reported and the proportional",
    "residual error magnitude is not reported."
  )
  reference <- paste(
    "Subramanian R, Tang J, Zheng J, Lu B, Wang K, Yant SR, Stepan GJ,",
    "Mulato A, Yu H, Schroeder S, Shaik N, Singh R, Wolckenhauer S, Chester A,",
    "Tse WC, Chiu A, Rhee M, Cihlar T, Rowe W, Smith BJ.",
    "Lenacapavir: A Novel, Potent, and Selective First-in-Class Inhibitor of",
    "HIV-1 Capsid Function Exhibits Optimal Pharmacokinetic Properties for a",
    "Long-Acting Injectable Antiretroviral Agent.",
    "Mol Pharm. 2023;20(12):6213-6225. doi:10.1021/acs.molpharmaceut.3c00626"
  )
  vignette <- "Subramanian_2023_lenacapavir"
  # Dose amounts are per kg of body weight; central / vc is mg/L, converted to
  # nM with the LEN molecular weight of 968 g/mol (Figure 7 caption:
  # 1 nM = 0.968 ng/mL).
  units <- list(time = "h", dosing = "mg/kg", concentration = "nM")

  # One SC injection is entered as two dose records of the full amount at the
  # same time, one into depot (direct release) and one into depot2 (indirect
  # release); f() splits them. IV infusions dose central.
  dosing <- c("depot", "depot2", "central")

  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "lenacapavir",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    depot2 = list(
      analyte = "lenacapavir",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "lenacapavir",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "lenacapavir",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "beagle dog",
    n_subjects = 6L,
    n_studies = 2L,
    sex_female_pct = 0,
    disease_state = "healthy",
    dose_range = paste(
      "1 mg/kg IV over 30 min (Table 1) and 6 mg/kg SC aqueous suspension",
      "at 100 mg/mL, 0.06 mL/kg (Table 3 group 12)"
    ),
    notes = paste(
      "Male beagle dogs, 3 per group (Methods 'Nonclinical",
      "Pharmacokinetic (PK) Studies'; Table 1 and Table 3 footnote a). The",
      "SC compartmental analysis used the 6 mg/kg group, the human body",
      "surface area equivalent dose (Methods 'PK Modeling of SC Absorption",
      "Kinetics'); IV and SC data were fitted simultaneously."
    )
  )

  ini({
    # Systemic disposition (Supporting Information Table S1, dog column)
    lcl <- log(0.053); label("Clearance per kg body weight (L/h/kg)") # Table S1 'CL' dog = 0.053 L/h/kg
    lvc <- log(0.286); label("Central volume per kg body weight (L/kg)") # Table S1 'Vc' dog = 0.286 L/kg
    lq <- log(0.359); label("Intercompartmental clearance per kg body weight (L/h/kg)") # Table S1 'Q' dog = 0.359 L/h/kg
    lvp <- log(0.90); label("Peripheral volume per kg body weight (L/kg)") # Table S1 'Vp' dog = 0.90 L/kg

    # SC depot release (Table 6, aqueous suspension, dog 6 mg/kg row)
    lka <- log(0.0065); label("Direct (fast) release rate constant kdirect (1/h)") # Table 6 kdirect = 0.0065 1/h
    lka_depot2 <- log(0.00326); label("Indirect (slow) release rate constant kindirect (1/h)") # Table 6 kindirect = 0.00326 1/h
    ltlag2 <- log(14.4); label("Lag time of the indirect release process Tlag (h)") # Table 6 Tlag = 0.6 days (footnote d) = 14.4 h
    logitfrel <- log(0.13 / (1 - 0.13)); label("Fraction of the released dose via the direct process Fracdirect (fraction)") # Table 6 Fracdirect = 0.13 (Fracindirect = 0.87)
    lfdepot <- log(0.92); label("Total fraction of the SC dose released FSC (fraction)") # Table 6 F% = 92 (model-estimated total fraction release, footnote c)

    # Residual error: Methods state a proportional model; its magnitude is not reported
    propSd <- fixed(0); label("Proportional residual error; magnitude not reported (fraction)") # Methods 'PK Modeling of SC Absorption Kinetics': proportional error model, value not reported
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    ka <- exp(lka)
    ka_depot2 <- exp(lka_depot2)
    tlag2 <- exp(ltlag2)
    frel <- expit(logitfrel)
    fdepot <- exp(lfdepot)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d / dt(depot) <- -ka * depot
    d / dt(depot2) <- -ka_depot2 * depot2
    d / dt(central) <- ka * depot + ka_depot2 * depot2 - kel * central - k12 * central + k21 * peripheral1
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- fdepot * frel
    f(depot2) <- fdepot * (1 - frel)
    alag(depot2) <- tlag2

    # central / vc is mg/L; 1 mg/L = 1e6 / 968 nM (MW 968 g/mol)
    Cc <- central / vc * 1e6 / 968
    Cc ~ prop(propSd)
  })
}
