Ibarra_2021_enterogastric_drugB <- function() {
  description <- paste(
    "Methodology reference. Semi-mechanistic enterogastric reabsorption (EGR)",
    "PK model for a HYPOTHETICAL drug of type B (hepatic metabolism as the primary elimination route with intermediate/high hepatic extraction; renal and intestinal elimination secondary), from Ibarra 2021.",
    "Five compartments: central, hepatocytes (liver), gastric parietal cells",
    "(int_stomach), stomach lumen (stomach) and gut (lumen plus gut wall lumped).",
    "Drug in the parietal cells is secreted into the stomach lumen (ks), returns to",
    "central (ksc) or reaches the hepatocytes via the gastric vein (ksh); the",
    "stomach lumen empties into the gut in discrete windows after each meal",
    "(0.2 h at 50 1/h, every 8.2 h). There is no hepatobiliary secretion.",
    "There is no real molecule and no real subject: every value is an author-chosen",
    "constant (Supplementary Table Ib), so all typical values are fixed().",
    "IIV is the log-normal variability the authors used for their N = 1000 sensitivity",
    "simulations; there is no residual error because the paper simulates deterministic",
    "and variability-only profiles. Dose an IV bolus into central or an oral dose into",
    "gut_lumen; Cc is the central concentration (mg/L). The release gate is a function",
    "of time since time zero, so every simulation needs a zero-amount dose record at",
    "each window edge (8, 8.2, 16.2, 16.4, ... h) to restart the ODE solver there;",
    "without them LSODA can step over a 0.2 h window.",
    sep = " "
  )
  reference <- paste(
    "Ibarra M, Troconiz IF, Fagiolino P. Enteric reabsorption processes and their",
    "impact on drug pharmacokinetics. Sci Rep. 2021;11:5794.",
    "doi:10.1038/s41598-021-85174-w. PMCID PMC7952424.",
    "Structure from the main-text equations 5-9 and the authors' Mlxtran code in the",
    "Supplementary Information (Supp_EGCmodel_IV.txt / Supp_EGCmodel_PO.txt);",
    "rate constants and their variability from Supplementary Table Ib.",
    sep = " "
  )
  vignette <- "Ibarra_2021_enteric_reabsorption"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("central", "gut_lumen")

  paper_specific_parameters <- c(
    "lk_int_stomach_liver",
    "lk_gut_lumen_liver",
    "ltmeal",
    "ldurrel",
    "lk_int_stomach_stomach"
  )

  compartmentData <- list(
    central = list(
      analyte = "hypothetical drug",
      units = "mg",
      specimen = "plasma",
      verified = TRUE,
      notes = "Drug in the central compartment (A_C); Cc = central / vc."
    ),
    liver = list(
      analyte = "hypothetical drug",
      units = "mg",
      specimen = "tissue",
      verified = TRUE,
      notes = "Intracellular hepatocyte drug (A_H)."
    ),
    int_stomach = list(
      analyte = "hypothetical drug",
      units = "mg",
      specimen = "tissue",
      verified = TRUE,
      notes = "Drug in the gastric parietal cells (A_S)."
    ),
    stomach = list(
      analyte = "hypothetical drug",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE,
      notes = "Drug secreted into the stomach lumen (A_SL), held until gastric emptying; gastric luminal content is not in the specimen vocabulary."
    ),
    gut_lumen = list(
      analyte = "hypothetical drug",
      units = "mg",
      specimen = "administration site",
      verified = TRUE,
      notes = "Drug in the lumped gut lumen and gut wall (A_G); receives the oral dose."
    )
  )

  population <- list(
    species = "None (methodology paper; hypothetical drug types with human-like rate constants, no subjects were studied).",
    n_subjects = 0L,
    n_studies = 0L,
    disease_state = "N/A (deterministic and Monte Carlo simulation study).",
    dose_range = "100 mg IV bolus into central or oral bolus into the gut compartment (Figures 3, 4 and 7; Supplementary R scripts).",
    regions = "N/A",
    scope_note = paste(
      "Filed under inst/modeldb/pharmacokinetics/ because there is no drug.",
      "The file stem carries the reabsorption mechanism and the authors' drug-type label",
      "(A, B or C) in the slot where a drug name would normally go. Example drugs the",
      "paper assigns to this type are listed in the vignette; the parameters are not fitted",
      "to any of them.",
      sep = " "
    ),
    notes = paste(
      "The authors simulated N = 1000 virtual subjects per scenario with log-normal",
      "variability on every rate constant (Methods, Simulations assessing the impact of",
      "drug reabsorption; Supplementary Table Ib).",
      sep = " "
    )
  )

  ini({
    # All typical values are author-chosen constants for a hypothetical drug, so they are fixed().
    lvc <- fixed(log(10)); label("Central volume of distribution Vc (L)") # Supplementary Table Ib caption: central volume set to 10 L; R script V1 <- 10
    lkel_liver <- fixed(log(5)); label("Hepatic elimination (metabolism) rate constant from the hepatocyte, kh (1/h)") # Supplementary Table Ib drug B kh = 5 1/h
    lkel_gut_lumen <- fixed(log(0.5)); label("Intestinal elimination (gut-wall metabolism plus faecal excretion) rate constant, kg (1/h)") # Supplementary Table Ib drug B kg = 0.5 1/h
    lkel_renal <- fixed(log(0.15)); label("Renal elimination rate constant from central, kr (1/h)") # Supplementary Table Ib drug B kr = 0.15 1/h
    lka <- fixed(log(1.5)); label("Absorption (and reabsorption) rate constant, gut to central, ka (1/h)") # Supplementary Table Ib drug B ka = 1.5 1/h
    lk_central_liver <- fixed(log(1)); label("Central to hepatocyte transfer rate constant, kch (1/h)") # Supplementary Table Ib drug B kch = 1 1/h
    lk_liver_central <- fixed(log(1.5)); label("Hepatocyte to central transfer rate constant, khc (1/h)") # Supplementary Table Ib drug B khc = 1.5 1/h
    lk_central_gut_lumen <- fixed(log(0.2)); label("Central to gut (basolateral enterocyte uptake) transfer rate constant, kcg (1/h)") # Supplementary Table Ib drug B kcg = 0.2 1/h
    lk_gut_lumen_liver <- fixed(log(1)); label("Gut to hepatocyte transfer via portal venous blood, kgh (1/h)") # Supplementary Table Ib drug B kgh = 1 1/h
    lk_int_stomach_stomach <- fixed(log(0.5)); label("Gastric secretion rate constant, parietal cells to stomach lumen, ks (1/h)") # Supplementary Table Ib drug B ks = 0.5 1/h
    lk_int_stomach_central <- fixed(log(0.5)); label("Parietal cell to central transfer rate constant, ksc (1/h)") # Supplementary Table Ib drug B ksc = 0.5 1/h
    lk_central_int_stomach <- fixed(log(1.5)); label("Central to parietal cell transfer rate constant, kcs (1/h)") # Supplementary Table Ib drug B kcs = 1.5 1/h; printed value kept, but main-text Table 3 (CLh 8.6, CLg 0.43, Vss 14.3) is reproduced only with 0.15, as for drugs A and C -- see vignette
    lk_int_stomach_liver <- fixed(log(0.1)); label("Parietal cell to hepatocyte transfer via the gastric vein, ksh (1/h)") # Supplementary Table Ib drug B ksh = 0.1 1/h
    lkrel <- fixed(log(50)); label("Stomach emptying rate constant during a release window (1/h)") # Supplementary R script Bb <- 50 (parameter B); Mlxtran Relgb*B*Agb
    ltmeal <- fixed(log(8)); label("Interval from the end of one release window to the start of the next (h)") # Supplementary R script d1 <- 8; Methods Assumptions: meal intakes every 8 h
    ldurrel <- fixed(log(0.2)); label("Duration of each stomach release window (h)") # Supplementary R script d2 <- 0.2

    # IIV: log-normal; Supplementary Table Ib lists the standard deviation of each log-normal rate constant, entered as variance = SD^2.
    etalkel_liver ~ 0.04 # Supplementary Table Ib drug B kh SD 0.2
    etalkel_gut_lumen ~ 0.04 # Supplementary Table Ib drug B kg SD 0.2
    etalkel_renal ~ 0.04 # Supplementary Table Ib drug B kr SD 0.2
    etalka ~ 0.09 # Supplementary Table Ib drug B ka SD 0.3
    etalk_central_liver ~ 0.01 # Supplementary Table Ib drug B kch SD 0.1
    etalk_liver_central ~ 0.01 # Supplementary Table Ib drug B khc SD 0.1
    etalk_central_gut_lumen ~ 0.01 # Supplementary Table Ib drug B kcg SD 0.1
    etalk_gut_lumen_liver ~ 0.01 # Supplementary Table Ib drug B kgh SD 0.1
    etalk_int_stomach_stomach ~ 1 # Supplementary Table Ib drug B ks SD 1
    etalk_int_stomach_central ~ 0.01 # Supplementary Table Ib drug B ksc SD 0.1
    etalk_central_int_stomach ~ 0.01 # Supplementary Table Ib drug B kcs SD 0.1
    etalk_int_stomach_liver ~ 0.01 # Supplementary Table Ib drug B ksh SD 0.1
  })
  model({
    vc <- exp(lvc)
    kel_liver <- exp(lkel_liver + etalkel_liver)
    kel_gut_lumen <- exp(lkel_gut_lumen + etalkel_gut_lumen)
    kel_renal <- exp(lkel_renal + etalkel_renal)
    ka <- exp(lka + etalka)
    k_central_liver <- exp(lk_central_liver + etalk_central_liver)
    k_liver_central <- exp(lk_liver_central + etalk_liver_central)
    k_central_gut_lumen <- exp(lk_central_gut_lumen + etalk_central_gut_lumen)
    k_gut_lumen_liver <- exp(lk_gut_lumen_liver + etalk_gut_lumen_liver)
    k_int_stomach_stomach <- exp(lk_int_stomach_stomach + etalk_int_stomach_stomach)
    k_int_stomach_central <- exp(lk_int_stomach_central + etalk_int_stomach_central)
    k_central_int_stomach <- exp(lk_central_int_stomach + etalk_central_int_stomach)
    k_int_stomach_liver <- exp(lk_int_stomach_liver + etalk_int_stomach_liver)
    krel <- exp(lkrel)
    tmeal <- exp(ltmeal)
    durrel <- exp(ldurrel)

    # Release windows (b(t) / s(t) of equations 3-4 and 8-9): the authors'
    # R script switches the release on at d1 + k * (d1 + d2) and off at
    # (k + 1) * (d1 + d2), k = 0, 1, ..., i.e. a 0.2 h window that opens 8 h
    # after the previous one closed (8-8.2 h, 16.2-16.4 h, 24.4-24.6 h, ...).
    # The gate is a discontinuity in time, which LSODA can step across: put a
    # zero-amount dose record at every window edge (see the vignette) so the
    # solver restarts there, as the authors' +1 / -1 switch doses did.
    relper <- tmeal + durrel
    tcycle <- t - relper * floor(t / relper)
    relopen <- 0
    if (tcycle >= tmeal) relopen <- 1

    # Equations 5-9 of Ibarra 2021 with s(t) = relopen * krel * stomach
    # (Supplementary Mlxtran: Relst * B * Ajg).
    d/dt(central) <- ka * gut_lumen + k_liver_central * liver + k_int_stomach_central * int_stomach - (k_central_liver + k_central_gut_lumen + k_central_int_stomach + kel_renal) * central
    d/dt(liver) <- k_central_liver * central + k_gut_lumen_liver * gut_lumen + k_int_stomach_liver * int_stomach - (k_liver_central + kel_liver) * liver
    d/dt(int_stomach) <- k_central_int_stomach * central - (k_int_stomach_central + k_int_stomach_liver + k_int_stomach_stomach) * int_stomach
    d/dt(stomach) <- k_int_stomach_stomach * int_stomach - relopen * krel * stomach
    d/dt(gut_lumen) <- k_central_gut_lumen * central + relopen * krel * stomach - (ka + k_gut_lumen_liver + kel_gut_lumen) * gut_lumen

    Cc <- central / vc
  })
}
