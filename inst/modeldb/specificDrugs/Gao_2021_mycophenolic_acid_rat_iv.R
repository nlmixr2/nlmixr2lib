Gao_2021_mycophenolic_acid_rat_iv <- function() {
  description <- paste(
    "Preclinical (rat, male Sprague-Dawley). Individual (naive-pooled)",
    "enterohepatic-recirculation (EHR) PK model for mycophenolic acid",
    "(MPA) after a single 0.5 mg/kg intravenous bolus (Gao 2021). A",
    "four-compartment EHR structure: a two-compartment MPA disposition",
    "(central + peripheral1, apparent CL/F and Vc/F, intercompartmental",
    "CL2/F and Vp/F) plus a gallbladder (bile) and a gut (intestinal",
    "lumen) compartment that carry the enterohepatic loop. MPA is",
    "secreted from central into the gallbladder at first-order rate",
    "kbile (paper Kcb), the gallbladder empties into the gut, and the",
    "gut returns MPA to central at first-order rate kreab (paper Kgc).",
    "With the fitted IV parameters the plasma profile declines from the",
    "bolus peak with a slow enterohepatic tail and does not resolve a",
    "distinct secondary maximum (the paper's observed IV mean shows a",
    "small extra peak near 3 h, Figure 2a). The paper describes",
    "the bile-to-gut step as zero-order with GBr = 1/Tau (Eq. 1); it is",
    "encoded here as a first-order gallbladder-emptying rate krel = 1/Tau,",
    "the only dose-scaling-consistent reading of GBr = 1/Tau for a",
    "per-kg model (see vignette Assumptions and deviations). The dose is",
    "an IV bolus into central. Parameters are naive-pooled point",
    "estimates (Phoenix NLME); the paper used a proportional residual",
    "error model whose SD was not tabulated, so the packaged model is a",
    "deterministic typical-value structure (no IIV, no residual error).",
    "Companion route-specific models from the same paper:",
    "Gao_2021_mycophenolic_acid_rat_oral and",
    "Gao_2021_mycophenolic_acid_rat_supralingual."
  )
  reference <- paste(
    "Gao X, Wang Z, Kolli S, Deng R, Liu Z, Wu J, Liu Z, Tiwari AK,",
    "Chen H. Pharmacokinetic Model Analysis of Supralingual, Oral and",
    "Intravenous Deliveries of Mycophenolic Acid. Pharmaceutics.",
    "2021;13(4):574. doi:10.3390/pharmaceutics13040574. PMCID PMC8072905.",
    "Structural models from Figure 1a; parameter values from Table 1",
    "(IV column).",
    sep = " "
  )
  vignette <- "Gao_2021_mycophenolic_acid_supralingual"
  units <- list(time = "h", dosing = "mg/kg", concentration = "ng/mL")
  dosing <- "central"

  # Issue #482: molecule / amount-unit / matrix per ODE state. Amounts are
  # in mg/kg (the dose is 0.5 mg/kg and clearances / volumes in Table 1 are
  # per-kg), so concentrations are central / vc in mg/mL, scaled by 1e6 to
  # the ng/mL reported by the paper.
  compartmentData <- list(
    central = list(
      analyte = "mycophenolic acid (MPA)",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "mycophenolic acid (MPA)",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    gallbladder = list(
      analyte = "mycophenolic acid (MPA) / its glucuronide (MPAG), lumped",
      units = "mg/kg",
      specimen = "bile",
      verified = TRUE,
      notes = paste(
        "Biliary store of the enterohepatic loop (paper Abile). The paper",
        "attributes recycling to the MPAG metabolite deconjugated back to",
        "MPA in the gut; the model tracks a single MPA-equivalent mass",
        "through the loop."
      )
    ),
    gut_lumen = list(
      analyte = "mycophenolic acid (MPA)",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE,
      notes = "Intestinal-lumen compartment (paper Agut); returns MPA to central via kreab."
    )
  )

  covariateData <- list()

  population <- list(
    species = "rat (male Sprague-Dawley)",
    n_subjects = 5L,
    n_studies = 1L,
    age_range = "adult",
    weight_range = "cohort mean 379.8 +/- 44.3 g across the three PK groups (Gao 2021 Section 2.2)",
    sex_female_pct = 0.0,
    disease_state = "Healthy rats (PK characterisation study).",
    dose_range = "0.5 mg/kg MPA single intravenous bolus via the jugular vein (sodium MPA dissolved in normal saline).",
    sampling_window = "Pre-dose, 2, 5, 15, 30 min, 1, 2, 3, 4, 6, 8, 10, 24, 28, 32, 48 h post-dose.",
    regions = "USA (Texas Southern University).",
    notes = paste(
      "Naive-pooled individual analysis in Phoenix WinNonlin / NLME 8.2.",
      "IACUC TSU protocol #9080. Dose administered as mycophenolate sodium",
      "(the salt), expressed as MPA mass."
    )
  )

  ini({
    # Naive-pooled point estimates from Gao 2021 Table 1 (IV column, n = 5).
    # Apparent disposition parameters (CL/F, Vc/F, CL2/F, Vp/F); for IV
    # F = 1 so these are the true values. All log-transformed for
    # positivity. No IIV and no residual error were tabulated (see the
    # file description and the vignette Assumptions and deviations).
    lcl <- log(117)
    label("Apparent clearance CL/Fabs (mL/(kg*h))") # Table 1 CL/Fabs = 117 mL/(kg*h)
    lvc <- log(110)
    label("Apparent central volume Vc/Fabs (mL/kg)") # Table 1 V/Fabs = 110 mL/kg
    lq <- log(224)
    label("Apparent intercompartmental clearance CL2/Fabs (mL/(kg*h))") # Table 1 CL2/Fabs = 224 mL/(kg*h)
    lvp <- log(1740)
    label("Apparent peripheral volume Vp/Fabs (mL/kg)") # Table 1 V2/Fabs = 1740 mL/kg
    lkbile <- log(1.37)
    label("Biliary secretion rate constant, central to gallbladder, Kcb (1/h)") # Table 1 Kcb = 1.37 1/h
    lkreab <- log(1.97)
    label("Enterohepatic reabsorption rate constant, gut to central, Kgc (1/h)") # Table 1 Kgc = 1.97 1/h
    lkrel <- log(1 / 1.46)
    label("Gallbladder-to-gut emptying rate constant, GBr = 1/Tau (1/h)") # Table 1 Tau = 1.46 h; GBr = 1/Tau (Eq. 1) = 0.685 1/h
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    kbile <- exp(lkbile)
    kreab <- exp(lkreab)
    krel <- exp(lkrel)

    # Micro-constants. CL/V and CL2/V give the elimination and
    # distribution rate constants; the paper's EHR% = Kcb / (Kcb + CL/V +
    # CL2/V2) reproduces Table 1 (IV 54.1%) from these.
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Four-compartment EHR system (Figure 1a). The gut returns all of its
    # content to central (no faecal-loss branch), so the only elimination
    # route is central kel; this makes AUC(0,inf) = Dose / (CL/F) exactly,
    # independent of the recycling parameters.
    d/dt(central) <-
      -kel * central - kbile * central - k12 * central +
      k21 * peripheral1 + kreab * gut_lumen
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(gallbladder) <- kbile * central - krel * gallbladder
    d/dt(gut_lumen) <- krel * gallbladder - kreab * gut_lumen

    # mg/kg per mL/kg = mg/mL; x 1e6 = ng/mL (the paper's reporting unit).
    Cc <- central / vc * 1e6
  })
}
