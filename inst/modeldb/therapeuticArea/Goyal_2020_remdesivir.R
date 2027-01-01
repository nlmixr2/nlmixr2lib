Goyal_2020_remdesivir <- function() {
  description <- paste(
    "QSP. Remdesivir PK/PD coupled to the within-host SARS-CoV-2 viral",
    "dynamics model of Goyal, Cardozo-Ojeda & Schiffer (2020). A",
    "two-compartment remdesivir PK model (plasma parent drug 'central'",
    "and intracellular active nucleoside-triphosphate in PBMCs 'ntp')",
    "drives an Emax antiviral efficacy eff = Cntp/(Cntp + EC50) that",
    "inhibits viral production (prodv) in the eight-state viral-dynamics",
    "system (target, infected, virus, precursor1, precursor2, effector).",
    "Plasma remdesivir is metabolized to NTP at rate kpa and cleared at",
    "kc; NTP is cleared slowly at ka, giving the sustained intracellular",
    "exposure the authors emphasize. Concentrations are amounts divided by",
    "the combined volume/molar-mass factors V1 (plasma) and V2 (NTP):",
    "Cplasma = central/V1, Cntp = ntp/V2 (both in micromolar). PK",
    "parameters are fixed to supplement Table S3 (fit to nonhuman-primate",
    "10 mg/kg IV data); the viral-dynamics parameters are the Table S2",
    "typical values. EC50 is an ASSUMED in vivo potency (the paper has no",
    "measured in vivo EC50): it defaults to the high-potency case",
    "EC50 = 0.8 micromolar and is overridden to 8 or 80 for the medium /",
    "low potency scenarios (Fig. 4). Dose remdesivir as an IV bolus into",
    "'central' in mg (e.g. 200 mg loading then 100 mg daily, Fig. 3C).",
    "With no dose the system reduces to the untreated natural history",
    "(Goyal_2020_sarscov2). Deterministic typical-value model: no IIV or",
    "residual error (the SAEM random-effect SDs were not tabulated).",
    sep = " "
  )

  reference <- paste(
    "Goyal A, Cardozo-Ojeda EF, Schiffer JT. (2020).",
    "Potency and timing of antiviral therapy as determinants of duration",
    "of SARS-CoV-2 shedding and intensity of inflammatory response.",
    "Sci Adv 6(47):eabc7112. doi:10.1126/sciadv.abc7112.",
    "Remdesivir PK fit to nonhuman-primate data from Williamson et al.",
    "(2020), Nature 585:273-276 (reference 32 of Goyal 2020).",
    sep = " "
  )
  vignette <- "Goyal_2020_sarscov2_antiviral_therapy"

  # 'ntp' = intracellular active nucleoside-triphosphate (paper-specific);
  # 'effector' = SARS-CoV-2-specific cytolytic effector cells (paper-specific).
  # 'central'/'target'/'infected'/'virus' are canonical; precursor1/2 blessed.
  paper_specific_compartments <- c("ntp", "effector")

  dosing <- c("central")

  paper_specific_parameters <- c("lpow_infected", "lprodv", "lmkill", "lrcoef", "lcells_susceptible0")

  units <- list(
    time = "day",
    dosing = "remdesivir IV bolus into 'central', amount in mg",
    concentration = paste(
      "plasma remdesivir central/V1 and intracellular NTP ntp/V2 in",
      "micromolar; virus in copies per swab; cells as counts"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "plasma remdesivir (parent drug)",
      units = "mg (amount; concentration = central/V1 in micromolar)",
      specimen = "plasma",
      verified = TRUE
    ),
    ntp = list(
      analyte = "intracellular active remdesivir nucleoside triphosphate",
      units = "mg-equivalent (amount; concentration = ntp/V2 in micromolar)",
      specimen = "blood cell",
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
    species = "human (viral dynamics); nonhuman primate (remdesivir PK)",
    n_subjects = 25L,
    n_studies = 4L,
    age_range = "Adults with COVID-19 (viral-load cohort).",
    weight_range = "Human doses adapted assuming 70 kg (Methods).",
    sex_female_pct = NA_real_,
    race_ethnicity = "Not reported.",
    disease_state = paste(
      "Untreated COVID-19 viral-load cohort (Singapore, Germany, South",
      "Korea, France) supplies the viral-dynamics layer; the remdesivir PK",
      "layer is fit to nonhuman-primate 10 mg/kg IV data (NTP measured in",
      "PBMCs over 24 h)."
    ),
    dose_range = "Illustrative human regimen 200 mg IV load then 100 mg IV daily.",
    regions = "Singapore, Germany, South Korea, France.",
    notes = paste(
      "The in vivo intracellular EC50 of remdesivir against SARS-CoV-2 is",
      "unknown; the paper simulates high / medium / low potency",
      "(EC50 = 0.8 / 8 / 80 micromolar). The in vitro EC50 was 0.77",
      "micromolar (Methods)."
    )
  )

  ini({
    # =======================================================================
    # Remdesivir PK (supplement Table S3; fit to NHP 10 mg/kg IV data).
    # central and ntp are amounts; concentrations are central/V1 and ntp/V2
    # (micromolar) where V1, V2 combine the distribution volume and molar
    # mass (Methods: V1 = VP*MP/1e3, V2 = Va*Ma/1e3). All rates in 1/day.
    # =======================================================================
    lk_central_ntp <- fixed(log(21))
    label("Plasma-to-NTP metabolic conversion rate kpa (1/day)") # Table S3: kpa = 21 1/day
    lkel <- fixed(log(29))
    label("Plasma remdesivir elimination rate kc (1/day)") # Table S3: kc = 29 1/day
    lkel_ntp <- fixed(log(1.2))
    label("Intracellular NTP elimination rate ka (1/day)") # Table S3: ka = 1.2 1/day
    lv_plasma_molar <- fixed(log(2.84))
    label("Plasma volume/molar-mass factor V1 (L)") # Table S3: V1 = 2.84 L
    lv_ntp_molar <- fixed(log(0.12))
    label("NTP volume/molar-mass factor V2 (L)") # Table S3: V2 = 0.12 L

    # Assumed in vivo potency (varied by the user; default = high potency).
    lec50 <- fixed(log(0.8))
    label("Assumed in vivo intracellular EC50; override to 8 or 80 for medium or low potency (uM)") # Methods/Fig 4: EC50 = 0.8, 8, 80 uM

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
    k_central_ntp <- exp(lk_central_ntp)
    kel <- exp(lkel)
    kel_ntp <- exp(lkel_ntp)
    V1 <- exp(lv_plasma_molar)
    V2 <- exp(lv_ntp_molar)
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
    # Remdesivir PK (Goyal 2020 Methods 'PK modeling of remdesivir').
    #   dCP/dt = -kpa*CP - kc*CP     (plasma: metabolized + cleared)
    #   dCa/dt =  kpa*CP - ka*Ca     (intracellular NTP: formed, slowly cleared)
    # =======================================================================
    d/dt(central) <- -k_central_ntp * central - kel * central
    d/dt(ntp) <- k_central_ntp * central - kel_ntp * ntp

    Cplasma <- central / V1
    Cntp <- ntp / V2

    # Emax antiviral efficacy driven by intracellular NTP concentration
    # (Methods 'PD modeling': eff = Cntp/(Cntp + EC50)); inhibits production.
    eff <- Cntp / (Cntp + EC50)

    innate_percell <- kdeath_infected * infected^pow_infected
    acquired_percell <- mkill * effector^rcoef / (effector^rcoef + ec50_kill_effector^rcoef)

    # =======================================================================
    # Viral dynamics with drug-inhibited production (Goyal 2020 Eq. 1 with
    # prodv scaled by (1 - eff)).
    # =======================================================================
    d/dt(target) <- -kinfect * virus * target
    d/dt(infected) <- kinfect * virus * target - innate_percell * infected -
      acquired_percell * infected
    d/dt(virus) <- prodv * (1 - eff) * infected - kel_virus * virus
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
    antiviral_efficacy <- eff
  })
}
