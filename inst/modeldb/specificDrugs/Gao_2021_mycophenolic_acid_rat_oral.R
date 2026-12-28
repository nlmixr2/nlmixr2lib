Gao_2021_mycophenolic_acid_rat_oral <- function() {
  description <- paste(
    "Preclinical (rat, male Sprague-Dawley). Individual (naive-pooled)",
    "enterohepatic-recirculation (EHR) PK model for mycophenolic acid",
    "(MPA) after a single 0.5 mg/kg oral gavage dose (Gao 2021). A",
    "four-compartment EHR disposition (central + peripheral1 + gallbladder",
    "+ gut, as in the IV model) fed by a combined parallel first-order",
    "and transit-chain absorption. The oral dose enters a depot that",
    "empties by two simultaneous first-order routes: a fast route",
    "straight to central (ka_fast, paper Ka1) and a slow route into a",
    "chain of five transit compartments (ka_slow, paper Ka2) that",
    "delivers to central at transit rate ktr (paper Ktr); no lag time.",
    "MPA is secreted from central into the gallbladder (kbile, paper",
    "Kcb), the gallbladder empties to the gut (krel = 1/Tau), and the",
    "gut returns MPA to central (kreab, paper Kgc), producing a fast first",
    "plasma peak within minutes and a secondary enterohepatic peak a few",
    "hours post-dose (~4 h). Disposition parameters are apparent",
    "(CL/F, Vc/F, CL2/F, Vp/F) with the oral bioavailability Fabs = 72.4%",
    "already embedded, so the depot receives the full dose (f = 1). The",
    "bile-to-gut step, described in the paper as zero-order with",
    "GBr = 1/Tau (Eq. 1), is encoded as the first-order emptying rate",
    "krel = 1/Tau (see vignette Assumptions and deviations). Parameters",
    "are naive-pooled point estimates (Phoenix NLME); the proportional",
    "residual error SD was not tabulated, so the packaged model is a",
    "deterministic typical-value structure (no IIV, no residual error).",
    "Companion route-specific models: Gao_2021_mycophenolic_acid_rat_iv",
    "and Gao_2021_mycophenolic_acid_rat_supralingual."
  )
  reference <- paste(
    "Gao X, Wang Z, Kolli S, Deng R, Liu Z, Wu J, Liu Z, Tiwari AK,",
    "Chen H. Pharmacokinetic Model Analysis of Supralingual, Oral and",
    "Intravenous Deliveries of Mycophenolic Acid. Pharmaceutics.",
    "2021;13(4):574. doi:10.3390/pharmaceutics13040574. PMCID PMC8072905.",
    "Structural model from Figure 1b; parameter values from Table 1",
    "(Oral column).",
    sep = " "
  )
  vignette <- "Gao_2021_mycophenolic_acid_supralingual"
  units <- list(time = "h", dosing = "mg/kg", concentration = "ng/mL")
  dosing <- "depot"

  compartmentData <- list(
    depot = list(
      analyte = "mycophenolic acid (MPA)",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE,
      notes = "Oral-gavage depot (paper Aa); empties by ka_fast to central and ka_slow to the transit chain."
    ),
    transit1 = list(
      analyte = "mycophenolic acid (MPA)",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit2 = list(
      analyte = "mycophenolic acid (MPA)",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit3 = list(
      analyte = "mycophenolic acid (MPA)",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit4 = list(
      analyte = "mycophenolic acid (MPA)",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit5 = list(
      analyte = "mycophenolic acid (MPA)",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(analyte = "mycophenolic acid (MPA)", units = "mg/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "mycophenolic acid (MPA)", units = "mg/kg", specimen = "plasma", verified = TRUE),
    gallbladder = list(
      analyte = "mycophenolic acid (MPA) / its glucuronide (MPAG), lumped",
      units = "mg/kg",
      specimen = "bile",
      verified = TRUE,
      notes = "Biliary store of the enterohepatic loop (paper Abile)."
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
    n_subjects = 3L,
    n_studies = 1L,
    age_range = "adult",
    weight_range = "cohort mean 379.8 +/- 44.3 g across the three PK groups (Gao 2021 Section 2.2)",
    sex_female_pct = 0.0,
    disease_state = "Healthy rats (PK characterisation study).",
    dose_range = "0.5 mg/kg MPA single oral gavage (sodium MPA in normal saline, 16-gauge feeding needle).",
    sampling_window = "Pre-dose, 5, 10, 15, 30 min, 1, 2, 3, 4, 6, 8, 10, 12, 24, 28, 32, 48 h post-dose.",
    regions = "USA (Texas Southern University).",
    notes = paste(
      "Naive-pooled individual analysis in Phoenix WinNonlin / NLME 8.2.",
      "Mean absolute oral bioavailability 72.4% vs IV (embedded in the",
      "apparent CL/F and V/F). Dose administered as mycophenolate sodium,",
      "expressed as MPA mass."
    )
  )

  ini({
    # Naive-pooled point estimates from Gao 2021 Table 1 (Oral column,
    # n = 3). Disposition parameters are apparent (CL/F etc.) with
    # Fabs = 72.4% embedded, so the depot takes the full dose. No IIV and
    # no residual error were tabulated.
    lcl <- log(132)
    label("Apparent clearance CL/Fabs (mL/(kg*h))") # Table 1 CL/Fabs = 132 mL/(kg*h)
    lvc <- log(29.3)
    label("Apparent central volume Vc/Fabs (mL/kg)") # Table 1 V/Fabs = 29.3 mL/kg
    lq <- log(274)
    label("Apparent intercompartmental clearance CL2/Fabs (mL/(kg*h))") # Table 1 CL2/Fabs = 274 mL/(kg*h)
    lvp <- log(3000)
    label("Apparent peripheral volume Vp/Fabs (mL/kg)") # Table 1 V2/Fabs = 3000 mL/kg
    lka_fast <- log(0.997)
    label("Fast depot-to-central first-order absorption rate constant Ka1 (1/h)") # Table 1 Ka1 = 0.997 1/h
    lka_slow <- log(1.53)
    label("Slow depot-to-transit first-order absorption rate constant Ka2 (1/h)") # Table 1 Ka2 = 1.53 1/h
    lktr <- log(1.25)
    label("Transit-compartment transfer rate constant Ktr (1/h)") # Table 1 Ktr = 1.25 1/h
    lkbile <- log(10.3)
    label("Biliary secretion rate constant, central to gallbladder, Kcb (1/h)") # Table 1 Kcb = 10.3 1/h
    lkreab <- log(7.78)
    label("Enterohepatic reabsorption rate constant, gut to central, Kgc (1/h)") # Table 1 Kgc = 7.78 1/h
    lkrel <- log(1 / 4.54)
    label("Gallbladder-to-gut emptying rate constant, GBr = 1/Tau (1/h)") # Table 1 Tau = 4.54 h; GBr = 1/Tau (Eq. 1) = 0.220 1/h
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    ka_fast <- exp(lka_fast)
    ka_slow <- exp(lka_slow)
    ktr <- exp(lktr)
    kbile <- exp(lkbile)
    kreab <- exp(lkreab)
    krel <- exp(lkrel)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Combined parallel first-order + transit absorption (Figure 1b). The
    # single depot empties simultaneously via the fast route (ka_fast,
    # straight to central) and the slow route (ka_slow, into the five-
    # compartment transit chain); the fraction through each route is set by
    # ka_fast / (ka_fast + ka_slow), so no separate release-fraction
    # parameter is needed. Five transit compartments per Table 1 / Figure 1b.
    d/dt(depot) <- -(ka_fast + ka_slow) * depot
    d/dt(transit1) <- ka_slow * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(transit4) <- ktr * transit3 - ktr * transit4
    d/dt(transit5) <- ktr * transit4 - ktr * transit5

    # Four-compartment EHR disposition. Gut returns all content to central,
    # so AUC(0,inf) = F*Dose / CL exactly (F embedded in the apparent CL).
    d/dt(central) <-
      ka_fast * depot + ktr * transit5 -
      kel * central - kbile * central - k12 * central +
      k21 * peripheral1 + kreab * gut_lumen
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(gallbladder) <- kbile * central - krel * gallbladder
    d/dt(gut_lumen) <- krel * gallbladder - kreab * gut_lumen

    Cc <- central / vc * 1e6
  })
}
