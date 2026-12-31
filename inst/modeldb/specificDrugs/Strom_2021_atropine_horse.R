Strom_2021_atropine_horse <- function() {
  description <- paste(
    "Preclinical (horse). Two-compartment population pharmacokinetic model of",
    "intravenous and topical ophthalmic atropine (eye drops and 24-h",
    "subpalpebral lavage constant-rate infusion) in Standardbred horses",
    "(Strom 2021). Fitted simultaneously across three crossover modalities",
    "(n = 6 horses) in Phoenix WinNonlin 8.0 NLME using Laplacian estimation",
    "with censored BQL handling (LLOQ = 0.05 ug/L). Doses and parameters are",
    "expressed per kg body weight as atropine base (1 mg atropine sulfate =",
    "0.835 mg atropine): IV bolus doses enter central, topical eye drops enter",
    "depot, and 24-h SPL infusions enter depot2, with a shared first-order",
    "ocular absorption rate constant (ka) and route-specific bioavailabilities",
    "parameterized via inverse-logit with multiplicative exponential IIV.",
    "Combined additive plus proportional residual error; no covariates were",
    "included and IOV on CL (10.32%) was omitted from the final model.",
    sep = " "
  )
  reference <- paste(
    "Strom L, Dalin F, Domberg M, Stenlund C, Bondesson U, Hedeland M,",
    "Toutain P-L, Ekstrand C. Topical ophthalmic atropine in horses,",
    "pharmacokinetics and effect on intestinal motility.",
    "BMC Vet Res. 2021;17:149. doi:10.1186/s12917-021-02847-4",
    sep = " "
  )
  vignette <- "Strom_2021_atropine_horse"

  # central: IV bolus; depot: topical ophthalmic eye drops (bolus);
  # depot2: topical ophthalmic subpalpebral lavage (SPL) zero-order infusion.
  dosing <- c("central", "depot", "depot2")

  paper_specific_parameters <- c(
    "logitfdepot2"
  )

  units <- list(time = "h", dosing = "ug/kg", concentration = "ug/L")

  compartmentData <- list(
    depot = list(
      analyte = "atropine",
      units = "ug/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    depot2 = list(
      analyte = "atropine",
      units = "ug/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "atropine",
      units = "ug/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "atropine",
      units = "ug/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "horse (Standardbred)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "7-16 years",
    weight_range = "502-642 kg",
    sex_female_pct = 66.7,
    sex_notes = "4 mares and 2 geldings (Part I PK cohort; Methods - Horses)",
    disease_state = "healthy adult horses without remarks on ophthalmic examination",
    dose_range = paste(
      "Single IV bolus 1 mg atropine sulfate (0.835 mg atropine, ~1.3-1.7 ug/kg);",
      "single eye drop 0.1 mL of 1% atropine sulfate (0.835 mg atropine);",
      "24-h SPL topical infusion 0.14 mg/h atropine sulfate (0.12 mg/h atropine, ~5-5.5 ug/kg/24 h)",
      sep = " "
    ),
    regions = "Sweden (SLU / SVA Uppsala)",
    notes = paste(
      "Three-treatment crossover PK study with 3-week washout (Part I, n = 6).",
      "Plasma atropine assayed by UHPLC-MS/MS (LLOQ 0.05 ug/L, range 0.05-500 ug/L).",
      "Initial 0.5-h SPL infusion samples were discarded due to a spurious pump-activation bolus.",
      "Part II evaluated borborygmi frequency and fecal output in 4 Standardbred horses",
      "(5-13 years, 514-653 kg, 2 mares, 2 geldings) using non-parametric statistics only",
      "(no PK/PD model was fitted). Demographics reported in Methods - Horses and Experimental design.",
      sep = " "
    )
  )

  ini({
    # Primary structural parameters (Strom 2021 Table 1 bootstrap medians)
    lvc <- log(0.646)
    label("Central volume of distribution Vc (L/kg)")  # Table 1: tvVc = 0.646 L/kg (CV 28.03%, 95% CI 0.314-0.803)
    lvp <- log(1.148)
    label("Peripheral volume of distribution Vt (L/kg)")  # Table 1: tvVt = 1.148 L/kg (CV 16.39%, 95% CI 0.740-1.277)
    lcl <- log(1.905)
    label("Total plasma clearance Cl (L/kg/h)")  # Table 1: tvCl = 1.905 L/kg/h (CV 6.63%, 95% CI 1.771-2.148)
    lq <- log(2.477)
    label("Intercompartmental distribution clearance Cld (L/kg/h)")  # Table 1: tvCld = 2.477 L/kg/h (CV 23.87%, 95% CI 1.689-3.652)
    lka <- log(5.948)
    label("First-order ocular absorption rate constant ka (1/h)")  # Table 1: tvKa = 5.948 1/h (CV 198.88%, 95% CI 3.238-122.226)

    # Bioavailability parameters on the ilogit scale (Table 1 and Eq. 5).
    # Back-transformed typical values: expit(0.781) = 0.686 (Table 1 secondary
    # parameter 0.685) and expit(0.738) = 0.677 (Table 1 secondary 0.676).
    logitfdepot <- 0.781
    label("Logit-scale systemic bioavailability parameter after eye drops, tvfdrop (unitless)")  # Table 1: tvfdrop (ilogit, eye drop) = 0.781 (CV 172.66%, 95% CI 0.196-324.616)
    logitfdepot2 <- 0.738
    label("Logit-scale systemic bioavailability parameter after 24-h SPL infusion, tvfINF (unitless)")  # Table 1: tvfINF (ilogit, infusion) = 0.738 (CV 199.51%, 95% CI 0.157-12.979)

    # Inter-animal variability (diagonal OMEGA variances, Table 2).
    # Applied exponentially per Eq. 1 (including multiplicatively on the
    # positive ilogit parameters tvfdrop and tvfINF, verified against Table 2
    # shrinkage and Figure 8 90% prediction interval). No IIV on ka.
    etalvc ~ 0.633  # Table 2: Vc ETA variance = 0.633 (IIV 93.95%, shrinkage 0.025)
    etalcl ~ 0.013  # Table 2: Cl ETA variance = 0.013 (IIV 11.23%, shrinkage 0.253)
    etalvp ~ 0.213  # Table 2: Vt ETA variance = 0.213 (IIV 48.70%, shrinkage 0.184)
    etalq ~ 0.261  # Table 2: Cld ETA variance = 0.261 (IIV 54.60%, shrinkage 0.415)
    etalogitfdepot ~ 7.606  # Table 2: F Drop (ilogit) ETA variance = 7.606 (IIV 4483.43%, shrinkage 0.364)
    etalogitfdepot2 ~ 1.123  # Table 2: F INF (ilogit) ETA variance = 1.123 (IIV 143.98%, shrinkage 0.199)

    # Residual error (combined additive + proportional, Eq. 4 and Table 1)
    propSd <- 0.243
    label("Proportional residual error SD, tvCMultStdev (fraction)")  # Table 1: tvCMultStdev = 0.243 (CV 43.96%, 95% CI 0.037-0.370)
    addSd <- 0.019
    label("Additive residual error SD, stdev0 (ug/L)")  # Table 1: stdev0 = 0.019 ug/L (CV 42.28%, 95% CI 0.004-0.029)
  })

  model({
    # 1. Individual structural parameters (Eq. 1)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + etalvp)
    cl <- exp(lcl + etalcl)
    q <- exp(lq + etalq)
    ka <- exp(lka)

    # Bioavailability via ilogit transformation (Eq. 5) with exponential IIV
    # on the positive ilogit parameter (Eq. 1)
    fdepot <- expit(logitfdepot * exp(etalogitfdepot))
    fdepot2 <- expit(logitfdepot2 * exp(etalogitfdepot2))

    # 2. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 3. ODE system (Figure 10)
    # depot: topical eye drop (bolus); depot2: 24-h SPL infusion (zero-order)
    d/dt(depot) <- -ka * depot
    d/dt(depot2) <- -ka * depot2
    d/dt(central) <- ka * depot + ka * depot2 - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 4. Route-specific bioavailability
    f(depot) <- fdepot
    f(depot2) <- fdepot2

    # 5. Plasma concentration (ug/L) and combined residual error (Eq. 4)
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
