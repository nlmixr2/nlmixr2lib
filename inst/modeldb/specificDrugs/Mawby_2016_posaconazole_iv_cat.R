Mawby_2016_posaconazole_iv_cat <- function() {
  description <- paste(
    "Preclinical (cat).",
    "Two-compartment intravenous pharmacokinetic model for posaconazole in",
    "healthy adult research cats given a single 3 mg/kg dose of the IV",
    "solution infused over 5 min (Mawby 2016). The authors fitted each of",
    "the four cats separately in Phoenix WinNonlin (biexponential model,",
    "weights 1/Yhat^2) and published only the mean and SD of the individual",
    "estimates (Table 2). The packaged typical values are the Table 2 means",
    "of clearance and steady-state volume, with the central volume taken",
    "from the mean back-extrapolated intercepts (Dose / (A + B)) and the",
    "intercompartmental clearance as mean k12 x central volume. Volumes and",
    "clearances are per kg body weight, so the dose is given in mg/kg and",
    "central/vc is mg/L (ug/mL). No between-animal variability or",
    "residual-error magnitude was estimated by the two-stage analysis, so",
    "none is carried and the proportional residual SD is fixed at zero. The",
    "oral-suspension arm of the same study is packaged separately as",
    "Mawby_2016_posaconazole_oral_cat.",
    sep = " "
  )
  reference <- paste(
    "Mawby DI, Whittemore JC, Fowler LE, Papich MG.",
    "Posaconazole pharmacokinetics in healthy cats after oral and",
    "intravenous administration.",
    "J Vet Intern Med. 2016;30(5):1703-1707.",
    "doi:10.1111/jvim.14523.",
    sep = " "
  )
  vignette <- "Mawby_2016_posaconazole_cat"

  # Table 2 reports volumes in mL/kg and clearance in mL/h/kg. They are
  # converted to L/kg and L/h/kg so that a dose in mg/kg gives central/vc in
  # mg/L, numerically the ug/mL of the HPLC assay and of Figure 1.
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(
      analyte = "posaconazole",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "posaconazole",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "cat (healthy adult research cats; Felis catus)",
    n_subjects = 4L,
    n_studies = 1L,
    age_range = "7-10 years (all six cats of the study; mean 8.6 years)",
    weight_range = "3.3-6.5 kg (all six cats of the study; mean 4.7 kg)",
    sex_female_pct = 33.3,
    disease_state = "Healthy (physical examination, CBC and serum biochemistry before the study)",
    dose_range = paste(
      "Posaconazole IV solution (18 mg/mL diluted 1:9 in 0.9% NaCl)",
      "3 mg/kg, single 5-min infusion through a cephalic catheter",
      sep = " "
    ),
    regions = "USA (University of Tennessee)",
    notes = paste(
      "Six cats (4 castrated males, 2 spayed females) were enrolled; only",
      "four received the IV dose (one removed its catheter and one was",
      "withdrawn with a PCV of 24% after the oral phase), so the IV",
      "parameters in Table 2 are means of four individual fits. Sex split",
      "and demographics are reported only for the six-cat cohort; the female",
      "percentage is 2/6. The IV dose followed the oral phase after a 7-day",
      "washout. Plasma was sampled at 0, 0.5, 1, 2, 4, 6, 10, 12, 16, 24, 48",
      "and 56 h with times staggered between cats; posaconazole was assayed",
      "by HPLC (LOQ 0.05 ug/mL).",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Disposition. Table 2, 'Pharmacokinetic values for posaconazole in cats
    # (n = 4) after an IV dose of 3 mg/kg'. Each row is the arithmetic mean of
    # four individual Phoenix biexponential fits (Methods 'Pharmacokinetic
    # Analysis'), not a population estimate. Means of individual estimates
    # are not mutually consistent (mean CL x mean AUC = 3775 ug/kg, not the
    # 3000 ug/kg dose; mean Vss / mean CL = 66.1 h against a mean MRT of
    # 82.97 h), so not every row can be reproduced. Table 2 prints no central
    # volume and no intercompartmental clearance. The packaged set is:
    #   CL and Vss: the Table 2 means.
    #   V1 = Dose / (mean A + mean B) = 3 / (0.67 + 1.64) = 1.2987 L/kg, the
    #   back-extrapolated concentration of the biexponential equation in
    #   Methods. Check: mean CL / V1 = 0.0216 1/h against the printed mean
    #   k10 of 0.02 1/h.
    #   Vp = Vss - V1 = 0.5571 L/kg.
    #   Q = mean k12 x V1 = 0.68 x 1.2987 = 0.8831 L/h/kg. Check: Q / Vp =
    #   1.585 1/h against the printed mean k21 of 1.49 1/h.
    # Among the candidate sets compared in the vignette this is the one that
    # reproduces the Figure 1 mean IV profile (median difference -3%). Sets
    # built to hit the printed half-lives (alpha 0.61 h, beta 57.74 h) sit
    # about 17% below the Figure 1 means, because those half-lives are means
    # of individual half-lives and cannot coexist with mean CL and mean Vss.
    # ------------------------------------------------------------------------
    lcl <- log(28.08 / 1000)
    label("Systemic clearance CL (L/h/kg)")
    # Table 2, row 'CL' = 28.08 mL/h/kg (SD 17.29, CV 61.58%); / 1000 mL/L

    lvc <- log(3 / (0.67 + 1.64))
    label("Central volume of distribution V1 (L/kg)")
    # Derived: 3 mg/kg dose / (Table 2 'A' 0.67 + 'B' 1.64 ug/mL) = 1.2987 L/kg

    lvp <- log(1855.83 / 1000 - 3 / (0.67 + 1.64))
    label("Peripheral volume of distribution V2 (L/kg)")
    # Derived: Table 2 'V SS' 1855.83 mL/kg (SD 298.55) / 1000 - V1 = 0.5571 L/kg

    lq <- log(0.68 * 3 / (0.67 + 1.64))
    label("Intercompartmental clearance Q (L/h/kg)")
    # Derived: Table 2 'k 12' 0.68 1/h (SD 0.73) x V1 1.2987 L/kg = 0.8831 L/h/kg

    # ------------------------------------------------------------------------
    # Residual error. Methods 'Pharmacokinetic Analysis': values were weighted
    # by 1/y^2 with y the predicted concentration, i.e. a proportional error
    # structure for each individual least-squares fit. No residual variance
    # was reported, so the proportional SD is fixed at 0.
    # ------------------------------------------------------------------------
    propSd <- fixed(0)
    label("Proportional residual SD; not reported (fraction)")
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment model with input into central (Methods: C = A*exp(-alpha
    # t) + B*exp(-beta t)). The 5-min infusion is given as a dose record with
    # a duration in the event table.
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg/kg over L/kg gives mg/L == ug/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
