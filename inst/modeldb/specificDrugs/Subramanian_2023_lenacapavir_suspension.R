Subramanian_2023_lenacapavir_suspension <- function() {
  description <- paste(
    "Two-compartment PK model of lenacapavir (LEN) in healthy adults after",
    "a single subcutaneous (SC) injection of the 100 mg/mL aqueous suspension",
    "(30-450 mg), with systemic parameters from a 10 mg IV infusion, all",
    "reported normalised to body weight (dose in mg/kg, clearances in",
    "L/h/kg, volumes in L/kg); the source does not state the body weight",
    "used for the normalisation. The",
    "bioavailable SC dose is split between two parallel first-order release",
    "processes: a minor direct (fast) release of the soluble fraction from",
    "depot and a major indirect (slow) release of the settled suspension from",
    "depot2 after a lag time. Typical-value model: the source estimated",
    "between-subject variability (exponential) and a proportional residual",
    "error but reports neither magnitude."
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
  # Dose amounts are per kg of body weight (a flat mg dose divided by body
  # weight); central / vc is mg/L, converted to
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
    species = "human",
    n_subjects = 32L,
    n_studies = 2L,
    disease_state = "healthy volunteers",
    dose_range = paste(
      "Single SC doses of 30, 100, 300 and 450 mg of the 100 mg/mL aqueous",
      "suspension (study GS-US-200-4070); single 10 mg IV infusion",
      "(ADME study GS-US-200-4329; Supporting Information Figure S1C)"
    ),
    notes = paste(
      "Healthy volunteers, 8 per SC dose cohort (Figure 7 caption; 4",
      "cohorts = 32 SC subjects). The number of IV ADME participants is",
      "not reported in this paper. All four SC dose cohorts were modelled",
      "(Methods 'PK Modeling of SC Absorption Kinetics'); IV and SC data",
      "were fitted simultaneously with FOCE-ELS in Phoenix. Demographics",
      "are not reported in this paper."
    )
  )

  ini({
    # Systemic disposition (Supporting Information Table S1, human column)
    lcl <- log(0.057); label("Clearance per kg body weight (L/h/kg)") # Table S1 'CL' human = 0.057 L/h/kg
    lvc <- log(0.664); label("Central volume per kg body weight (L/kg)") # Table S1 'Vc' human = 0.664 L/kg
    lq <- log(0.506); label("Intercompartmental clearance per kg body weight (L/h/kg)") # Table S1 'Q' human = 0.506 L/h/kg
    lvp <- log(22.3); label("Peripheral volume per kg body weight (L/kg)") # Table S1 'Vp' human = 22.3 L/kg

    # SC depot release (Table 6, aqueous suspension, human 30-450 mg row)
    lka <- log(0.007); label("Direct (fast) release rate constant kdirect (1/h)") # Table 6 kdirect = 0.007 1/h
    lka_depot2 <- log(0.000623); label("Indirect (slow) release rate constant kindirect (1/h)") # Table 6 kindirect = 0.000623 1/h
    ltlag2 <- log(7.2); label("Lag time of the indirect release process Tlag (h)") # Table 6 Tlag = 0.3 days (footnote d) = 7.2 h
    logitfrel <- log(0.14 / (1 - 0.14)); label("Fraction of the released dose via the direct process Fracdirect (fraction)") # Table 6 Fracdirect = 0.14 (Fracindirect = 0.86)
    lfdepot <- log(1.12); label("Total fraction of the SC dose released FSC (fraction)") # Table 6 F% = 112 (model-estimated total fraction release, footnote c)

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
