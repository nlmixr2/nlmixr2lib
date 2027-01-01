Goyal_2020_bnab <- function() {
  description <- paste(
    "QSP. Broadly neutralizing antibody (bNAb) PK/PD coupled to the",
    "within-host SARS-CoV-2 viral dynamics model of Goyal, Cardozo-Ojeda &",
    "Schiffer (2020). A single IV bNAb infusion is described by a biphasic",
    "exponential plasma profile CB(t) = Y1*exp(-k1*t) + Y2*exp(-k2*t)",
    "encoded as two first-order decay compartments 'ab1' and 'ab2'",
    "(CB = ab1 + ab2). An Emax antiviral efficacy eff = CB/(CB + EC50)",
    "lowers viral infectivity (beta), since bNAbs block infection of new",
    "cells rather than viral production, in the eight-state viral-dynamics",
    "system (target, infected, virus, precursor1, precursor2, effector).",
    "PK coefficients are fixed to the VRC01 estimates used by the authors",
    "(Y1 = 2200, Y2 = 150 microgram/mL; k1 = 1.1/day; k2 = 0.69/180 /day,",
    "a long terminal half-life). EC50 is a HYPOTHETICAL in vivo potency",
    "with no measured value (the authors vary it); the paper labels its",
    "range in micromolar while CB is in microgram/mL, so EC50 is encoded",
    "here in microgram/mL and defaults to 150 (see vignette Errata). Dose",
    "the single bNAb infusion as two simultaneous IV boluses: amt = 2200",
    "into 'ab1' and amt = 150 into 'ab2' at the treatment time. With no",
    "dose the system reduces to the untreated natural history",
    "(Goyal_2020_sarscov2). Deterministic typical-value model: no IIV or",
    "residual error.",
    sep = " "
  )

  reference <- paste(
    "Goyal A, Cardozo-Ojeda EF, Schiffer JT. (2020).",
    "Potency and timing of antiviral therapy as determinants of duration",
    "of SARS-CoV-2 shedding and intensity of inflammatory response.",
    "Sci Adv 6(47):eabc7112. doi:10.1126/sciadv.abc7112.",
    "bNAb PK coefficients follow VRC01 estimates (reference 43 of Goyal",
    "2020).",
    sep = " "
  )
  vignette <- "Goyal_2020_sarscov2_antiviral_therapy"

  # 'ab1'/'ab2' = biexponential bNAb PK phases (paper-specific); 'effector'
  # = cytolytic effector cells (paper-specific). 'target'/'infected'/'virus'
  # canonical; precursor1/2 blessed chain prefixes.
  paper_specific_compartments <- c("ab1", "ab2", "effector")

  dosing <- c("ab1", "ab2")

  paper_specific_parameters <- c("lpow_infected", "lprodv", "lmkill", "lrcoef", "lcells_susceptible0")

  units <- list(
    time = "day",
    dosing = "single bNAb IV infusion as two simultaneous boluses: 2200 into 'ab1', 150 into 'ab2' (microgram/mL coefficients)",
    concentration = "bNAb CB = ab1 + ab2 in microgram/mL; virus in copies per swab; cells as counts"
  )

  compartmentData <- list(
    ab1 = list(
      analyte = "bNAb plasma concentration, distribution phase (Y1 term)",
      units = "microgram/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    ab2 = list(
      analyte = "bNAb plasma concentration, terminal phase (Y2 term)",
      units = "microgram/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    target = list(
      analyte = "susceptible (uninfected) target cells S",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    infected = list(
      analyte = "SARS-CoV-2-infected cells I",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    virus = list(
      analyte = "free SARS-CoV-2 virions V",
      units = "copies per swab",
      specimen = "not applicable",
      verified = TRUE
    ),
    precursor1 = list(
      analyte = "effector-cell precursor stage 1 (M1)",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    precursor2 = list(
      analyte = "effector-cell precursor stage 2 (M2)",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    effector = list(
      analyte = "SARS-CoV-2-specific cytolytic effector cells E",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human (viral dynamics); bNAb PK from VRC01 estimates",
    n_subjects = 25L,
    n_studies = 4L,
    age_range = "Adults with COVID-19 (viral-load cohort).",
    weight_range = "Not reported.",
    sex_female_pct = NA_real_,
    race_ethnicity = "Not reported.",
    disease_state = paste(
      "Untreated COVID-19 viral-load cohort supplies the viral-dynamics",
      "layer; the bNAb is a hypothetical long-half-life neutralizing",
      "antibody with VRC01-like PK."
    ),
    dose_range = "Single IV bNAb infusion (coefficients Y1 = 2200, Y2 = 150 microgram/mL).",
    regions = "Singapore, Germany, South Korea, France.",
    notes = paste(
      "The bNAb and its in vivo EC50 are hypothetical; the paper varies",
      "EC50 to illustrate the potency / timing dependence of outcomes",
      "(fig. S5)."
    )
  )

  ini({
    # =======================================================================
    # bNAb PK: biphasic exponential CB(t) = Y1*exp(-k1 t) + Y2*exp(-k2 t)
    # (Methods 'PK modeling of bNAbs'; VRC01 estimates, reference 43). The
    # two phase coefficients Y1 = 2200 and Y2 = 150 microgram/mL are the
    # dosing amounts (delivered as the initial amounts of ab1 and ab2 at the
    # treatment time), not fitted parameters, so they live in the dosing
    # event, not ini() (see units$dosing and the description).
    # =======================================================================
    lkdecay_bnab_distribution <- fixed(log(1.1))
    label("bNAb distribution rate k1 (1/day)") # Methods: k1 = 1.1 1/day (fixed)
    lkdecay_bnab_terminal <- fixed(log(0.69 / 180))
    label("bNAb terminal elimination rate k2 (1/day)") # Methods: k2 = 0.69/180 1/day (fixed; long half-life)

    lec50 <- fixed(log(150))
    label("Hypothetical in vivo bNAb EC50; varied by the user (ug/mL)") # Methods/fig S5: EC50 varied (paper labels in micromolar; see Errata)

    # =======================================================================
    # Viral-dynamics typical values (supplement Table S2; Methods fixed
    # constants). Identical to Goyal_2020_sarscov2.
    # =======================================================================
    lkinfect <- fixed(log(10^(-7.23)))
    label("Infection (infectivity) rate beta (1/virion/day)") # Table S2: log10 beta = -7.23
    lkdeath_infected <- fixed(log(3.13))
    label("Innate density-dependent infected-cell death coefficient delta (1/day)") # Table S2: delta = 3.13
    lpow_infected <- fixed(log(0.08))
    label("Density-dependence exponent k (unitless)") # Table S2: k = 0.08
    lprodv <- fixed(log(10^(2.59)))
    label("Viral production rate prodv (virions/cell/day)") # Table S2: log10 pi = 2.59
    lkel_virus <- fixed(log(15))
    label("Viral clearance rate gamma (1/day)") # Methods: gamma = 15 1/day (fixed)
    lmkill <- fixed(log(3.39))
    label("Maximum acquired (effector) per-cell killing rate mkill (1/day)") # Table S2: m, median of clearers = 3.39
    lkgrow_precursor <- fixed(log(10^(-4.55)))
    label("Precursor proliferation rate omega (1/day/cell)") # Table S2: log10 omega = -4.55
    lq <- fixed(log(2.4e-5))
    label("Precursor-to-effector differentiation rate q (1/day)") # Table S2: q = 2.4e-5
    lec50_kill_effector <- fixed(log(100))
    label("Effector level for half-maximal killing phi (cells)") # Methods: phi = 100 cells (fixed)
    lkdeath_effector <- fixed(log(1))
    label("Effector-cell death rate deltaE (1/day)") # Methods: deltaE = 1 1/day (fixed)
    lrcoef <- fixed(log(10))
    label("Hill coefficient r of the acquired killing term (unitless)") # Table S1/Methods: r = 10 (best model)

    lcells_susceptible0 <- fixed(log(1e7))
    label("Initial susceptible target cells S(tinit) (cells)") # Methods: S(tinit) = 1e7 cells
    lrbase_infected <- fixed(log(1))
    label("Initial infected cells I(tinit) (cells)") # Methods: I(tinit) = 1 cell
    lrbase_precursor1 <- fixed(log(1))
    label("Initial precursor-1 cells M1(tinit) (cells)") # Methods: M1(tinit) = 1 cell
  })

  model({
    kdecay_bnab_distribution <- exp(lkdecay_bnab_distribution)
    kdecay_bnab_terminal <- exp(lkdecay_bnab_terminal)
    EC50 <- exp(lec50)
    kinfect <- exp(lkinfect)
    kdeath_infected <- exp(lkdeath_infected)
    pow_infected <- exp(lpow_infected)
    prodv <- exp(lprodv)
    kel_virus <- exp(lkel_virus)
    mkill <- exp(lmkill)
    kgrow_precursor <- exp(lkgrow_precursor)
    q <- exp(lq)
    ec50_kill_effector <- exp(lec50_kill_effector)
    kdeath_effector <- exp(lkdeath_effector)
    rcoef <- exp(lrcoef)
    S0 <- exp(lcells_susceptible0)
    rbase_infected <- exp(lrbase_infected)
    rbase_precursor1 <- exp(lrbase_precursor1)

    # =======================================================================
    # bNAb PK as two first-order decay phases; CB = ab1 + ab2 (Methods).
    # The single infusion is dosed as amt = Y1 into ab1 and amt = Y2 into
    # ab2 at the treatment time.
    # =======================================================================
    d/dt(ab1) <- -kdecay_bnab_distribution * ab1
    d/dt(ab2) <- -kdecay_bnab_terminal * ab2
    CB <- ab1 + ab2

    # Emax antiviral efficacy on infectivity (Methods 'PD modeling': bNAbs
    # inhibit beta by a factor 1 - eff).
    eff <- CB / (CB + EC50)

    innate_percell <- kdeath_infected * infected^pow_infected
    acquired_percell <- mkill * effector^rcoef / (effector^rcoef + ec50_kill_effector^rcoef)

    # =======================================================================
    # Viral dynamics with drug-inhibited infectivity (Goyal 2020 fig. S1 /
    # Fig. 9: beta scaled by (1 - eff)).
    # =======================================================================
    d/dt(target) <- -(1 - eff) * kinfect * virus * target
    d/dt(infected) <- (1 - eff) * kinfect * virus * target -
      innate_percell * infected - acquired_percell * infected
    d/dt(virus) <- prodv * infected - kel_virus * virus
    d/dt(precursor1) <- kgrow_precursor * infected * precursor1 - q * precursor1
    d/dt(precursor2) <- q * (precursor1 - precursor2)
    d/dt(effector) <- q * precursor2 - kdeath_effector * effector

    target(0) <- S0
    infected(0) <- rbase_infected
    virus(0) <- prodv * rbase_infected / kel_virus
    precursor1(0) <- rbase_precursor1
    precursor2(0) <- 0
    effector(0) <- 0

    log10_viral_load <- log10(virus + 1e-12)
    bnab_conc <- CB
    antiviral_efficacy <- eff
  })
}
