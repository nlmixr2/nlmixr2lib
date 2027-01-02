Jacobsson_2022_lefamulin_whoX_qsp <- function() {
  description <- paste(
    "QSP (in vitro hollow fiber infection model, HFIM; Neisseria gonorrhoeae",
    "reference strain WHO X, extensively drug-resistant). Population PK/PD",
    "growth-and-kill model of lefamulin against N. gonorrhoeae, fitted with the",
    "non-parametric adaptive grid (NPAG) program to three simultaneously-modeled",
    "HFIM outputs: lefamulin concentration, total gonococcal burden, and the",
    "lefamulin-resistant subpopulation (a C395T / A132V ribosomal-protein-L3",
    "mutant, MIC 2 mg/L, selected during failing treatments). A one-compartment",
    "disposition model (Vc, CL) reproduces the free (12% protein-unbound)",
    "lefamulin plasma concentration-time profile simulated in the HFIM after an",
    "oral dose; a susceptible and a resistant bacterial subpopulation each grow",
    "logistically toward a shared carrying capacity POPMAX and are killed by",
    "subpopulation-specific sigmoidal (Hill) concentration effects. The model",
    "equations are not printed in the paper: they follow the standard",
    "Drusano/Brown NPAG growth-kill structure the authors cite (Brown 2015),",
    "with the parameter glossary of Table 2. The sibling model",
    "Jacobsson_2022_lefamulin_whoF_qsp is the single-population fit for the",
    "susceptible strain WHO F."
  )
  reference <- paste(
    "Jacobsson S, Golparian D, Oxelbark J, Wicha WW, da Costa RMA, Franceschi F,",
    "Brown D, Louie A, Gelone SP, Drusano G, Unemo M. Pharmacodynamic evaluation",
    "of lefamulin in the treatment of gonorrhea using a hollow fiber infection",
    "model simulating Neisseria gonorrhoeae infections. Front Pharmacol.",
    "2022;13:1035841. doi:10.3389/fphar.2022.1035841. PMID 36452226.",
    "PMCID PMC9702083.",
    "Parameter estimates: Table 2 (WHO X column, in parenthesis), means of the",
    "NPAG Bayesian posterior. Model structure: 'Population",
    "pharmacokinetic/pharmacodynamic mathematical modeling' (three",
    "simultaneously-modeled outputs; NPAG of Leary 2001 / Neely 2012; modeling",
    "choices as in Brown 2015). Simulated PK: Methods 'Hollow fiber infection",
    "model' (600 mg oral dose, 12% free fraction, 9 h t1/2, 2 h infusion,",
    "linearly scaled for other doses)."
  )
  vignette <- "Jacobsson_2022_lefamulin_gonorrhea"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L (free lefamulin, Cc); log10 CFU/mL (log_cfu, log_cfu_r)"
  )

  # bact_susceptible and bact_resistant hold the lefamulin-susceptible and the
  # C395T/A132V lefamulin-resistant gonococcal subpopulations (CFU/mL); they
  # compete for one shared carrying capacity POPMAX. The reported total burden
  # is bact_susceptible + bact_resistant.
  paper_specific_compartments <- c("bact_susceptible", "bact_resistant")

  compartmentData <- list(
    central = list(
      analyte = "lefamulin",
      units = "mg",
      specimen = "culture medium",
      verified = TRUE
    ),
    bact_susceptible = list(
      analyte = "Neisseria gonorrhoeae WHO X, lefamulin-susceptible subpopulation",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    bact_resistant = list(
      analyte = "Neisseria gonorrhoeae WHO X, lefamulin-resistant subpopulation (C395T rplC / A132V L3, MIC 2 mg/L)",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (hollow fiber infection model; Neisseria gonorrhoeae reference strain WHO X)",
    n_subjects = 1L,
    n_studies = 1L,
    organism = paste(
      "Neisseria gonorrhoeae reference strain WHO X (extensively drug-resistant,",
      "including resistance to all extended-spectrum cephalosporins and",
      "fluoroquinolones; lefamulin agar-dilution MIC 0.5 mg/L, microbroth MIC",
      "0.5 mg/L); Unemo 2016."
    ),
    disease_state = "in vitro model of Neisseria gonorrhoeae infection (gonorrhea)",
    model_system = paste(
      "Dynamic hollow fiber infection model (FiberCell cellulosic cartridges) in",
      "modified Fastidious Broth at 36 degrees C, 5% CO2. Lefamulin delivered by",
      "syringe pumps with isovolumetric peristaltic dilution to reproduce the",
      "free (12% protein-unbound) human plasma concentration-time profile of a",
      "single oral lefamulin dose (9 h t1/2, 2 h infusion); total and",
      "lefamulin-resistant burden sampled as log10 CFU/mL over 7 days.",
      "Lefamulin-resistant colonies were enumerated on 3x MIC lefamulin plates."
    ),
    dose_range = paste(
      "Dose-range experiments simulated single oral lefamulin doses of 0.4-3.6 g",
      "for WHO X; a single dose of >=2.8 g eradicated WHO X. Dose-fractionation",
      "simulated 2.4-4.0 g daily given q12h and 2.4-3.6 g daily given q8h for 7",
      "days; lefamulin-resistant subpopulations amplified in several failing",
      "arms (especially 2.4-3.2 g q8h)."
    ),
    regions = "Sweden / United States",
    notes = paste(
      "n_subjects counts the single modeled strain (WHO X); dose-range and",
      "dose-fractionation experiments were each run in duplicate (n = 2).",
      "The ini() defaults are the NPAG posterior means (Table 2, WHO X column",
      "in parenthesis); posterior medians are in the trailing comments.",
      "IC2 is the total burden and IC3 the resistant burden at therapy",
      "initiation, so bact_susceptible(0) = IC2 - IC3 and bact_resistant(0) =",
      "IC3. The simulated 'dose' is the oral lefamulin dose in mg entered into",
      "the central compartment as a 2 h infusion; the apparent Vc (fitted to the",
      "free plasma concentrations) converts it to the free concentration Cc, so",
      "Vc already incorporates the 12% free-fraction and bioavailability",
      "scaling. No residual-error magnitude was tabulated (NPAG weighting as in",
      "Brown 2015), so addSd is fixed at 0. The error model is placed on the",
      "total burden (log_cfu); the resistant burden (log_cfu_r) is returned as a",
      "derived output."
    )
  )

  ini({
    # --- One-compartment disposition of free lefamulin (HFIM PK) ---
    lvc <- log(4597); label("Apparent volume of the central compartment (L)") # Table 2, WHO X, row 'Vc (L)' mean = 4597 (median 4604)
    lcl <- log(289.1); label("Apparent clearance (L/h)") # Table 2, WHO X, row 'CL (L/h)' mean = 289.1 (median 279.8)

    # --- Susceptible subpopulation ---
    lkgrow_s <- log(2.335); label("Growth rate constant of the susceptible population, Kg-s (1/h)") # Table 2, WHO X, row 'Kg-s' mean = 2.335 (median 2.511)
    lkkill_s <- log(2.450); label("Maximal kill rate constant of the susceptible population, Kk-s (1/h)") # Table 2, WHO X, row 'Kk-s' mean = 2.450 (median 2.466)
    lkc50_s <- log(0.261); label("Lefamulin concentration for half-maximal kill of the susceptible population, C50k-s (mg/L)") # Table 2, WHO X, row 'C50k-s' mean = 0.261 (median 0.276)
    hill_s <- 8.871; label("Hill coefficient for kill of the susceptible population, Hk-s (unitless)") # Table 2, WHO X, row 'Hk-s' mean = 8.871 (median 3.466; SD 7.344, highly skewed)

    # --- Resistant subpopulation (C395T rplC / A132V L3, MIC 2 mg/L) ---
    lkgrow_r <- log(0.492); label("Growth rate constant of the resistant population, Kg-r (1/h)") # Table 2, WHO X, row 'Kg-r' mean = 0.492 (median 0.402)
    lkkill_r <- log(1.260); label("Maximal kill rate constant of the resistant population, Kk-r (1/h)") # Table 2, WHO X, row 'Kk-r' mean = 1.260 (median 1.438)
    lkc50_r <- log(1.210); label("Lefamulin concentration for half-maximal kill of the resistant population, C50k-r (mg/L)") # Table 2, WHO X, row 'C50k-r' mean = 1.210 (median 0.965)
    hill_r <- 10.95; label("Hill coefficient for kill of the resistant population, Hk-r (unitless)") # Table 2, WHO X, row 'Hk-r' mean = 10.95 (median 12.35; SD 7.049)

    # --- Shared capacity and inoculum ---
    lpopmax <- log(5.149e10); label("Maximal (carrying-capacity) population size, POPMAX (CFU/mL)") # Table 2, WHO X, row 'POPMAX' mean = 5.149e10 (median 5.049e10)
    log10_cfu0 <- 5.5104; label("Total bacterial burden at therapy initiation, IC2 (log10 CFU/mL)") # Table 2, WHO X, row 'IC2' mean = 3.239e5 CFU/mL (log10 = 5.510; median 3.738e5)
    log10_cfu0_r <- 0.4425; label("Resistant bacterial burden at therapy initiation, IC3 (log10 CFU/mL)") # Table 2, WHO X, row 'IC3' mean = 2.770 CFU/mL (log10 = 0.442; median 3.049)

    # --- Residual error (not tabulated) ---
    addSd <- fixed(0); label("Additive residual error on total log10 CFU/mL; not reported (log10 CFU/mL)") # not reported in the source (NPAG weighting as in Brown 2015)
  })

  model({
    vc <- exp(lvc)
    cl <- exp(lcl)
    kgrow_s <- exp(lkgrow_s)
    kkill_s <- exp(lkkill_s)
    kc50_s <- exp(lkc50_s)
    kgrow_r <- exp(lkgrow_r)
    kkill_r <- exp(lkkill_r)
    kc50_r <- exp(lkc50_r)
    popmax <- exp(lpopmax)

    kel <- cl / vc

    # Free lefamulin concentration driving the kill (mg/L)
    Cc <- central / vc

    # Standard Drusano/Brown NPAG growth-kill structure (equations not printed
    # in the paper; parameter glossary Table 2): each subpopulation grows
    # logistically toward the shared POPMAX (competing for one capacity) minus a
    # subpopulation-specific sigmoidal (Hill) concentration-dependent kill.
    kill_s <- kkill_s * Cc^hill_s / (kc50_s^hill_s + Cc^hill_s)
    kill_r <- kkill_r * Cc^hill_r / (kc50_r^hill_r + Cc^hill_r)

    d/dt(central) <- -kel * central

    # IC2 is the total burden, IC3 the resistant burden at therapy initiation.
    bact_susceptible(0) <- 10^log10_cfu0 - 10^log10_cfu0_r
    bact_resistant(0) <- 10^log10_cfu0_r

    cfu_total <- bact_susceptible + bact_resistant
    d/dt(bact_susceptible) <-
      kgrow_s * (1 - cfu_total / popmax) * bact_susceptible -
      kill_s * bact_susceptible
    d/dt(bact_resistant) <-
      kgrow_r * (1 - cfu_total / popmax) * bact_resistant -
      kill_r * bact_resistant

    log_cfu <- log10(cfu_total)
    log_cfu_r <- log10(bact_resistant)
    log_cfu ~ add(addSd)
  })
}
