Jacobsson_2022_lefamulin_whoF_qsp <- function() {
  description <- paste(
    "QSP (in vitro hollow fiber infection model, HFIM; Neisseria gonorrhoeae",
    "reference strain WHO F, lefamulin-susceptible). Population PK/PD",
    "growth-and-kill model of lefamulin against N. gonorrhoeae, fitted with the",
    "non-parametric adaptive grid (NPAG) program to three simultaneously-modeled",
    "HFIM outputs (lefamulin concentration and total gonococcal burden; no",
    "lefamulin-resistant subpopulation emerged for WHO F). A one-compartment",
    "disposition model (Vc, CL) reproduces the free (12% protein-unbound)",
    "lefamulin plasma concentration-time profile simulated in the HFIM after an",
    "oral dose (t1/2 = CL/Vc = 9 h, matching the human single-oral-dose free",
    "plasma half-life); the bacterial population grows logistically toward the",
    "carrying capacity POPMAX and is killed by a sigmoidal (Hill) concentration",
    "effect. The model equations are not printed in the paper: they follow the",
    "standard Drusano/Brown NPAG growth-kill structure the authors cite (Brown",
    "2015), with the parameter glossary of Table 2. The sibling model",
    "Jacobsson_2022_lefamulin_whoX_qsp adds a lefamulin-resistant subpopulation",
    "for the extensively drug-resistant strain WHO X."
  )
  reference <- paste(
    "Jacobsson S, Golparian D, Oxelbark J, Wicha WW, da Costa RMA, Franceschi F,",
    "Brown D, Louie A, Gelone SP, Drusano G, Unemo M. Pharmacodynamic evaluation",
    "of lefamulin in the treatment of gonorrhea using a hollow fiber infection",
    "model simulating Neisseria gonorrhoeae infections. Front Pharmacol.",
    "2022;13:1035841. doi:10.3389/fphar.2022.1035841. PMID 36452226.",
    "PMCID PMC9702083.",
    "Parameter estimates: Table 2 (WHO F column), means of the NPAG Bayesian",
    "posterior. Model structure: 'Population pharmacokinetic/pharmacodynamic",
    "mathematical modeling' (three simultaneously-modeled outputs; NPAG of Leary",
    "2001 / Neely 2012; modeling choices as in Brown 2015). Simulated PK: Methods",
    "'Hollow fiber infection model' (600 mg oral dose, 12% free fraction, 9 h",
    "t1/2, 2 h infusion, linearly scaled for other doses)."
  )
  vignette <- "Jacobsson_2022_lefamulin_gonorrhea"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L (free lefamulin, Cc); log10 CFU/mL (log_cfu)"
  )

  # bact_susceptible holds the total (susceptible) gonococcal burden in CFU/mL;
  # no resistant subpopulation emerged for WHO F, so the model is a single
  # bacterial population driven by the one-compartment lefamulin PK.
  paper_specific_compartments <- c("bact_susceptible")

  compartmentData <- list(
    central = list(
      analyte = "lefamulin",
      units = "mg",
      specimen = "culture medium",
      verified = TRUE
    ),
    bact_susceptible = list(
      analyte = "Neisseria gonorrhoeae WHO F, total (lefamulin-susceptible) burden",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (hollow fiber infection model; Neisseria gonorrhoeae reference strain WHO F)",
    n_subjects = 1L,
    n_studies = 1L,
    organism = paste(
      "Neisseria gonorrhoeae reference strain WHO F (susceptible to all relevant",
      "antimicrobials; lefamulin agar-dilution MIC 0.125 mg/L, microbroth MIC",
      "0.125 mg/L); Unemo 2016."
    ),
    disease_state = "in vitro model of Neisseria gonorrhoeae infection (gonorrhea)",
    model_system = paste(
      "Dynamic hollow fiber infection model (FiberCell cellulosic cartridges) in",
      "modified Fastidious Broth at 36 degrees C, 5% CO2. Lefamulin delivered by",
      "syringe pumps with isovolumetric peristaltic dilution to reproduce the",
      "free (12% protein-unbound) human plasma concentration-time profile of a",
      "single oral lefamulin dose (9 h t1/2, 2 h infusion); bacterial burden",
      "sampled as log10 CFU/mL over 7 days."
    ),
    dose_range = paste(
      "Dose-range experiments simulated single oral lefamulin doses of 0.4-1.6 g",
      "for WHO F; a single dose of >=1.2 g eradicated WHO F. Dose-fractionation",
      "simulated 1.2 and 1.5 g daily given q12h for 7 days."
    ),
    regions = "Sweden / United States",
    notes = paste(
      "n_subjects counts the single modeled strain (WHO F); dose-range and",
      "dose-fractionation experiments were each run in duplicate (n = 2).",
      "The ini() defaults are the NPAG posterior means (Table 2, WHO F column);",
      "the posterior medians are in the trailing comments. The three-output NPAG",
      "model simultaneously fit lefamulin concentration and total gonococcal",
      "burden; no lefamulin-resistant subpopulation grew for WHO F, so IC3 / the",
      "resistant-population parameters (Kg-r, Kk-r, C50k-r, Hk-r, IC3) are",
      "absent for this strain and the model carries a single bacterial state.",
      "The simulated 'dose' is the oral lefamulin dose in mg entered into the",
      "central compartment as a 2 h infusion; the apparent Vc (fitted to the",
      "free plasma concentrations) converts it to the free concentration Cc, so",
      "Vc already incorporates the 12% free-fraction and bioavailability",
      "scaling. No residual-error magnitude was tabulated (NPAG weighting as in",
      "Brown 2015), so addSd is fixed at 0."
    )
  )

  ini({
    # --- One-compartment disposition of free lefamulin (HFIM PK) ---
    lvc <- log(4764); label("Apparent volume of the central compartment (L)") # Table 2, WHO F, row 'Vc (L)' mean = 4764 (median 4832)
    lcl <- log(366.9); label("Apparent clearance (L/h)") # Table 2, WHO F, row 'CL (L/h)' mean = 366.9 (median 377.1); CL/Vc = 0.077/h gives t1/2 = 9 h

    # --- Bacterial growth and kill (lefamulin-susceptible population) ---
    lkgrow_s <- log(1.307); label("Growth rate constant of the susceptible population, Kg-s (1/h)") # Table 2, WHO F, row 'Kg-s' mean = 1.307 (median 1.366)
    lkkill_s <- log(2.273); label("Maximal kill rate constant of the susceptible population, Kk-s (1/h)") # Table 2, WHO F, row 'Kk-s' mean = 2.273 (median 2.081)
    lkc50_s <- log(0.066); label("Lefamulin concentration for half-maximal kill of the susceptible population, C50k-s (mg/L)") # Table 2, WHO F, row 'C50k-s' mean = 0.066 (median 0.066)
    hill_s <- 4.481; label("Hill coefficient for kill of the susceptible population, Hk-s (unitless)") # Table 2, WHO F, row 'Hk-s' mean = 4.481 (median 2.383; SD 5.595, highly skewed)

    # --- Capacity and inoculum ---
    lpopmax <- log(3.204e9); label("Maximal (carrying-capacity) population size, POPMAX (CFU/mL)") # Table 2, WHO F, row 'POPMAX' mean = 3.204e9 (median 7.985e9)
    log10_cfu0 <- 6.2833; label("Total bacterial burden at therapy initiation, IC2 (log10 CFU/mL)") # Table 2, WHO F, row 'IC2' mean = 1.920e6 CFU/mL (log10 = 6.283; median 1.847e6)

    # --- Residual error (not tabulated) ---
    addSd <- fixed(0); label("Additive residual error on log10 CFU/mL; not reported (log10 CFU/mL)") # not reported in the source (NPAG weighting as in Brown 2015)
  })

  model({
    vc <- exp(lvc)
    cl <- exp(lcl)
    kgrow_s <- exp(lkgrow_s)
    kkill_s <- exp(lkkill_s)
    kc50_s <- exp(lkc50_s)
    popmax <- exp(lpopmax)

    kel <- cl / vc

    # Free lefamulin concentration driving the kill (mg/L)
    Cc <- central / vc

    # Standard Drusano/Brown NPAG growth-kill structure (equations not printed
    # in the paper; parameter glossary Table 2): logistic growth toward POPMAX
    # minus a sigmoidal (Hill) concentration-dependent kill.
    kill_s <- kkill_s * Cc^hill_s / (kc50_s^hill_s + Cc^hill_s)

    d/dt(central) <- -kel * central
    bact_susceptible(0) <- 10^log10_cfu0
    d/dt(bact_susceptible) <-
      kgrow_s * (1 - bact_susceptible / popmax) * bact_susceptible -
      kill_s * bact_susceptible

    log_cfu <- log10(bact_susceptible)
    log_cfu ~ add(addSd)
  })
}
