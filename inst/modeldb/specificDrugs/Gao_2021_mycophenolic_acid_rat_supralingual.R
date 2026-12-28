Gao_2021_mycophenolic_acid_rat_supralingual <- function() {
  description <- paste(
    "Preclinical (rat, male Sprague-Dawley). Individual (naive-pooled)",
    "enterohepatic-recirculation (EHR) PK model for mycophenolic acid",
    "(MPA) after a single 0.5 mg/kg dose delivered by a mucoadhesive",
    "patch applied to the dorsal tongue surface (supralingual route) for",
    "4 h (Gao 2021). A three-compartment EHR structure: a one-compartment",
    "MPA disposition (central only; adding a peripheral compartment did",
    "not improve the fit) plus a gallbladder (bile) and a gut compartment",
    "carrying the enterohepatic loop. The dose is administered as a 4 h",
    "zero-order input into the depot (the patch-application duration) with",
    "a 0.5 h absorption lag, so a simulation doses the depot with dur = 4",
    "(see the vignette); this reproduces the observed first plasma peak at",
    "~4.5 h (0.5 h after patch removal) and the broad enterohepatic second",
    "peak at 24-32 h. Absorption then combines parallel",
    "first-order and transit-chain input: the depot",
    "empties by a fast route to central (ka_fast, paper Ka1) and a slow",
    "route into five transit compartments (ka_slow, paper Ka2) delivering",
    "to central at ktr (paper Ktr). The very slow transit (Ktr = 0.193",
    "1/h) reflects the tongue acting as a sustained-release reservoir.",
    "MPA is secreted from central to the gallbladder (kbile, paper Kcb),",
    "the gallbladder empties to the gut (krel = 1/Tau, with the longest",
    "Tau of the three routes), and the gut returns MPA to central (kreab,",
    "paper Kgc). Disposition parameters are apparent (CL/F, Vc/F) with",
    "the dose-adjusted supralingual bioavailability Fabs = 7.6% embedded,",
    "so the depot receives the full dose (f = 1). The bile-to-gut step,",
    "described in the paper as zero-order with GBr = 1/Tau (Eq. 1), is",
    "encoded as the first-order emptying rate krel = 1/Tau (see vignette",
    "Assumptions and deviations). Parameters are naive-pooled point",
    "estimates (Phoenix NLME); the proportional residual error SD was not",
    "tabulated, so the packaged model is a deterministic typical-value",
    "structure (no IIV, no residual error). Companion route-specific",
    "models: Gao_2021_mycophenolic_acid_rat_iv and",
    "Gao_2021_mycophenolic_acid_rat_oral."
  )
  reference <- paste(
    "Gao X, Wang Z, Kolli S, Deng R, Liu Z, Wu J, Liu Z, Tiwari AK,",
    "Chen H. Pharmacokinetic Model Analysis of Supralingual, Oral and",
    "Intravenous Deliveries of Mycophenolic Acid. Pharmaceutics.",
    "2021;13(4):574. doi:10.3390/pharmaceutics13040574. PMCID PMC8072905.",
    "Structural model from Figure 1c; parameter values from Table 1",
    "(Supralingual column).",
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
      notes = "Supralingual (dorsal-tongue patch) depot (paper Aa); receives the dose as a 4 h zero-order input (dur = 4) after a 0.5 h lag, then empties by ka_fast to central and ka_slow to the transit chain."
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
    dose_range = "0.5 mg/kg MPA single mucoadhesive patch (3.6 ug/mm2, ~50 mm2) on the dorsal tongue for 4 h, then removed. ~20.6% of the MPA remained in the patch; the dose-adjusted bioavailability (7.6%) uses the released amount.",
    sampling_window = "Pre-dose, 1, 2, 3, 4 h (patch removed at 4 h), 4.5, 5, 6, 7, 8, 9, 10, 24, 28, 32, 48 h after patch application.",
    regions = "USA (Texas Southern University).",
    notes = paste(
      "Naive-pooled individual analysis in Phoenix WinNonlin / NLME 8.2.",
      "0.5 h absorption lag (plasma undetectable until 0.5 h; peak 0.5 h",
      "after patch removal). Dose-adjusted absolute bioavailability 7.6%",
      "(embedded in the apparent CL/F and V/F). The flip-flop / sustained",
      "release makes AUC(0,48 h) far below AUC(0,inf). Dose administered",
      "as mycophenolate sodium, expressed as MPA mass."
    )
  )

  ini({
    # Naive-pooled point estimates from Gao 2021 Table 1 (Supralingual
    # column, n = 3). One-compartment disposition (no peripheral). CL/F and
    # Vc/F are apparent with the dose-adjusted Fabs = 7.6% embedded. No IIV
    # and no residual error were tabulated.
    lcl <- log(250)
    label("Apparent clearance CL/Fabs (mL/(kg*h))") # Table 1 CL/Fabs = 250 mL/(kg*h)
    lvc <- log(3090)
    label("Apparent central volume Vc/Fabs (mL/kg)") # Table 1 V/Fabs = 3090 mL/kg
    lka_fast <- log(21.6)
    label("Fast depot-to-central first-order absorption rate constant Ka1 (1/h)") # Table 1 Ka1 = 21.6 1/h
    lka_slow <- log(37.3)
    label("Slow depot-to-transit first-order absorption rate constant Ka2 (1/h)") # Table 1 Ka2 = 37.3 1/h
    lktr <- log(0.193)
    label("Transit-compartment transfer rate constant Ktr (1/h)") # Table 1 Ktr = 0.193 1/h
    lkbile <- log(2.28)
    label("Biliary secretion rate constant, central to gallbladder, Kcb (1/h)") # Table 1 Kcb = 2.28 1/h
    lkreab <- log(32.4)
    label("Enterohepatic reabsorption rate constant, gut to central, Kgc (1/h)") # Table 1 Kgc = 32.4 1/h
    lkrel <- log(1 / 31.5)
    label("Gallbladder-to-gut emptying rate constant, GBr = 1/Tau (1/h)") # Table 1 Tau = 31.5 h; GBr = 1/Tau (Eq. 1) = 0.0317 1/h
    ltlag <- log(0.5)
    label("Supralingual absorption lag time (h)") # Table 1 / Results: 0.5 h lag
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    ka_fast <- exp(lka_fast)
    ka_slow <- exp(lka_slow)
    ktr <- exp(lktr)
    kbile <- exp(lkbile)
    kreab <- exp(lkreab)
    krel <- exp(lkrel)
    tlag <- exp(ltlag)

    kel <- cl / vc

    # Combined parallel first-order + transit absorption with a 0.5 h lag
    # (Figure 1c). As in the oral model the single depot empties
    # simultaneously via ka_fast (to central) and ka_slow (into the
    # five-compartment transit chain).
    d/dt(depot) <- -(ka_fast + ka_slow) * depot
    d/dt(transit1) <- ka_slow * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(transit4) <- ktr * transit3 - ktr * transit4
    d/dt(transit5) <- ktr * transit4 - ktr * transit5
    alag(depot) <- tlag

    # Three-compartment EHR disposition (no peripheral). Gut returns all
    # content to central, so AUC(0,inf) = F*Dose / CL exactly.
    d/dt(central) <-
      ka_fast * depot + ktr * transit5 -
      kel * central - kbile * central + kreab * gut_lumen
    d/dt(gallbladder) <- kbile * central - krel * gallbladder
    d/dt(gut_lumen) <- krel * gallbladder - kreab * gut_lumen

    Cc <- central / vc * 1e6
  })
}
