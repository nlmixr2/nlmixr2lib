Ibarra_2021_enterohepatic_drugB <- function() {
  description <- paste(
    "Methodology reference. Semi-mechanistic enterohepatic reabsorption (EHR)",
    "PK model for a HYPOTHETICAL drug of type B (hepatic metabolism as the primary elimination route with intermediate/high hepatic extraction; renal and intestinal elimination secondary), from Ibarra 2021.",
    "Four compartments: central (all tissues and fluids except the GI tract,",
    "gallbladder and liver), hepatocytes (liver), gallbladder and gut (lumen plus gut wall lumped).",
    "The hepatocyte is a separate peripheral compartment so that hepatobiliary",
    "secretion competes with hepatic metabolism and with return to the blood;",
    "drug reaches it from central (kch) and from the gut via portal blood (kgh).",
    "Hepatobiliary secretion fills the gallbladder, which empties into the gut",
    "in discrete windows after each meal (0.2 h at 50 1/h, every 8.2 h).",
    "There is no real molecule and no real subject: every value is an author-chosen",
    "constant (Supplementary Table Ia), so all typical values are fixed().",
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
    "Structure from the main-text equations 1-4 and the authors' Mlxtran code in the",
    "Supplementary Information (Supp_EHCmodel_IV.txt / Supp_EHCmodel_PO.txt);",
    "rate constants and their variability from Supplementary Table Ia.",
    sep = " "
  )
  vignette <- "Ibarra_2021_enteric_reabsorption"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("central", "gut_lumen")

  paper_specific_parameters <- c("lk_gut_lumen_liver", "ltmeal", "ldurrel")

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
    gallbladder = list(
      analyte = "hypothetical drug",
      units = "mg",
      specimen = "bile",
      verified = TRUE,
      notes = "Hepatobiliary-secreted drug stored in the gallbladder (A_B)."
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
      "drug reabsorption; Supplementary Table Ia).",
      sep = " "
    )
  )

  ini({
    # All typical values are author-chosen constants for a hypothetical drug, so they are fixed().
    lvc <- fixed(log(10)); label("Central volume of distribution Vc (L)") # Supplementary Table Ia caption: central volume set to 10 L; R script V1 <- 10
    lkel_liver <- fixed(log(7)); label("Hepatic elimination (metabolism) rate constant from the hepatocyte, kh (1/h)") # Supplementary Table Ia drug B kh = 7 1/h
    lkel_gut_lumen <- fixed(log(0.2)); label("Intestinal elimination (gut-wall metabolism plus faecal excretion) rate constant, kg (1/h)") # Supplementary Table Ia drug B kg = 0.2 1/h; printed value kept, but main-text Table 3 CLg = 0.91 L/h and F = 0.58 imply about 0.55 -- see vignette
    lkel_renal <- fixed(log(0.07)); label("Renal elimination rate constant from central, kr (1/h)") # Supplementary Table Ia drug B kr = 0.07 1/h; printed value kept, but main-text Table 3 CLr = 0.90 L/h implies 0.09 -- see vignette
    lka <- fixed(log(1.5)); label("Absorption (and reabsorption) rate constant, gut to central, ka (1/h)") # Supplementary Table Ia drug B ka = 1.5 1/h
    lk_central_liver <- fixed(log(1)); label("Central to hepatocyte transfer rate constant, kch (1/h)") # Supplementary Table Ia drug B kch = 1 1/h
    lk_liver_central <- fixed(log(1.5)); label("Hepatocyte to central transfer rate constant, khc (1/h)") # Supplementary Table Ia drug B khc = 1.5 1/h
    lk_central_gut_lumen <- fixed(log(0.2)); label("Central to gut (basolateral enterocyte uptake) transfer rate constant, kcg (1/h)") # Supplementary Table Ia drug B kcg = 0.2 1/h
    lk_gut_lumen_liver <- fixed(log(1)); label("Gut to hepatocyte transfer via portal venous blood, kgh (1/h)") # Supplementary Table Ia drug B kgh = 1 1/h
    lkbile <- fixed(log(3)); label("Hepatobiliary secretion rate constant, hepatocyte to gallbladder, khb (1/h)") # Supplementary Table Ia drug B khb = 3 1/h
    lkrel <- fixed(log(50)); label("Gallbladder emptying rate constant during a release window (1/h)") # Supplementary R script Bb <- 50 (parameter B); Mlxtran Relgb*B*Agb
    ltmeal <- fixed(log(8)); label("Interval from the end of one release window to the start of the next (h)") # Supplementary R script d1 <- 8; Methods Assumptions: meal intakes every 8 h
    ldurrel <- fixed(log(0.2)); label("Duration of each gallbladder release window (h)") # Supplementary R script d2 <- 0.2

    # IIV: log-normal; Supplementary Table Ia lists the standard deviation of each log-normal rate constant, entered as variance = SD^2.
    etalkel_liver ~ 0.04 # Supplementary Table Ia drug B kh SD 0.2
    etalkel_gut_lumen ~ 0.04 # Supplementary Table Ia drug B kg SD 0.2
    etalkel_renal ~ 0.04 # Supplementary Table Ia drug B kr SD 0.2
    etalka ~ 0.09 # Supplementary Table Ia drug B ka SD 0.3
    etalk_central_liver ~ 0.01 # Supplementary Table Ia drug B kch SD 0.1
    etalk_liver_central ~ 0.01 # Supplementary Table Ia drug B khc SD 0.1
    etalk_central_gut_lumen ~ 0.01 # Supplementary Table Ia drug B kcg SD 0.1
    etalk_gut_lumen_liver ~ 0.01 # Supplementary Table Ia drug B kgh SD 0.1
    etalkbile ~ 1 # Supplementary Table Ia drug B khb SD 1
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
    kbile <- exp(lkbile + etalkbile)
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

    # Equations 1-4 of Ibarra 2021 with b(t) = relopen * krel * gallbladder
    # (Supplementary Mlxtran: Relgb * B * Agb).
    d/dt(central) <- ka * gut_lumen + k_liver_central * liver - (k_central_liver + k_central_gut_lumen + kel_renal) * central
    d/dt(liver) <- k_central_liver * central + k_gut_lumen_liver * gut_lumen - (k_liver_central + kbile + kel_liver) * liver
    d/dt(gallbladder) <- kbile * liver - relopen * krel * gallbladder
    d/dt(gut_lumen) <- k_central_gut_lumen * central + relopen * krel * gallbladder - (ka + k_gut_lumen_liver + kel_gut_lumen) * gut_lumen

    Cc <- central / vc
  })
}
