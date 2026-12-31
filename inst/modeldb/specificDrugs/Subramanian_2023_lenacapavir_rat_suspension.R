Subramanian_2023_lenacapavir_rat_suspension <- function() {
  description <- paste(
    "Preclinical (rat). Two-compartment PK model of lenacapavir (LEN) after",
    "IV infusion and a single subcutaneous (SC) injection of the 100 mg/mL",
    "aqueous suspension in male Wistar Han rats, with body-weight-normalised",
    "parameters (dose in mg/kg, clearances in L/h/kg, volumes in L/kg). The",
    "bioavailable SC dose is split between two parallel first-order release",
    "processes: a minor direct (fast) release of the soluble fraction from",
    "depot and a major indirect (slow) release of the settled suspension from",
    "depot2 after a lag time. Typical-value model fitted by naive pooling to",
    "mean data (3 rats per group); no IIV is reported and the proportional",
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
    species = "rat (Wistar Han)",
    n_subjects = 6L,
    n_studies = 2L,
    sex_female_pct = 0,
    disease_state = "healthy",
    dose_range = paste(
      "3 mg/kg IV over 30 min (Table 1) and 10 mg/kg SC aqueous suspension",
      "at 100 mg/mL, 0.10 mL/kg (Table 2 group 1)"
    ),
    notes = paste(
      "Male Wistar Han rats, 3 per group (Methods 'Nonclinical",
      "Pharmacokinetic (PK) Studies'; Table 1 and Table 2 footnote a). The",
      "SC compartmental analysis used the 10 mg/kg group, the human body",
      "surface area equivalent dose (Methods 'PK Modeling of SC Absorption",
      "Kinetics'); IV and SC data were fitted simultaneously."
    )
  )

  ini({
    # Systemic disposition (Supporting Information Table S1, rat column)
    lcl <- log(0.052); label("Clearance per kg body weight (L/h/kg)") # Table S1 'CL' rat = 0.052 L/h/kg
    lvc <- log(0.111); label("Central volume per kg body weight (L/kg)") # Table S1 'Vc' rat = 0.111 L/kg
    lq <- log(2.53); label("Intercompartmental clearance per kg body weight (L/h/kg)") # Table S1 'Q' rat = 2.53 L/h/kg
    lvp <- log(2.17); label("Peripheral volume per kg body weight (L/kg)") # Table S1 'Vp' rat = 2.17 L/kg

    # SC depot release (Table 6, aqueous suspension, rat 10 mg/kg row)
    lka <- log(0.018); label("Direct (fast) release rate constant kdirect (1/h)") # Table 6 kdirect = 0.018 1/h
    lka_depot2 <- log(0.00309); label("Indirect (slow) release rate constant kindirect (1/h)") # Table 6 kindirect = 0.00309 1/h
    ltlag2 <- log(156); label("Lag time of the indirect release process Tlag (h)") # Table 6 Tlag = 6.5 days (footnote d) = 156 h
    logitfrel <- log(0.09 / (1 - 0.09)); label("Fraction of the released dose via the direct process Fracdirect (fraction)") # Table 6 Fracdirect = 0.09 (Fracindirect = 0.91)
    lfdepot <- log(1.36); label("Total fraction of the SC dose released FSC (fraction)") # Table 6 F% = 136 (model-estimated total fraction release, footnote c)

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
