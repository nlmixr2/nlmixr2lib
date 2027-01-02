Burgert_2020_artefenomel_falciparum_exponential <- function() {
  description <- paste(
    "Preclinical (humanised SCID mouse). QSP (within-host antimalarial ",
    "action). artefenomel (OZ439) PK coupled to the empirical exponential-growth model i of ",
    "Burgert 2020 for Plasmodium falciparum in humanised NOD-scid-IL2Rg ",
    "mice. Parasitaemia grows exponentially from a baseline P0 at treatment ",
    "start (72 h post-infection); the drug acts through a turnover / indirect-response variable (Table S7 'Turnover'), whose effect adds a first-order drug-kill rate to every infected stage. Observed parasitaemia is the ",
    "viable (and, for the clearance model, drug-damaged) parasite percentage. ",
    "No IIV was estimated (per-experiment pooled fits). Errata: pgr and P0 ",
    "use the Fig 2c medians (Table S8 prints pgr 10x too high), and a 20 g ",
    "mouse converts mg/kg doses to ng amounts."
  )
  reference <- paste(
    "Burgert L, Rottmann M, Wittlin S, Gobeau N, Krause A, Dingemanse J,",
    "Moehrle JJ, Penny MA (2020). Ensemble modeling highlights importance of",
    "understanding parasite-host behavior in preclinical antimalarial drug",
    "development. Sci Rep 10:4410. doi:10.1038/s41598-020-61304-8.",
    "Growth: Supplementary Table S3 (model i) and Table S8; PK: Table S9",
    "(SCID); drug action: Tables S7 and S10 (model i)."
  )
  vignette <- "Burgert_2020_antimalarial_ensemble"

  # artefenomel (OZ439) dosed into the depot; mg/kg doses converted to ng (20 g mouse).
  dosing <- c("depot")

  paper_specific_compartments <- c(
    "parasite_alive",
    "drug_turnover"
  )

  paper_specific_parameters <- c(
    "lpgr",
    "parasitemia0",
    "lkturnover"
  )

  units <- list(
    time = "h",
    dosing = "ng",
    concentration = "ng/mL for artefenomel (OZ439) (Cc); percent infected RBCs for parasitaemia"
  )

  compartmentData <- list(
    depot = list(analyte = "artefenomel (OZ439)", units = "ng", specimen = "administration site", verified = TRUE),
    central = list(analyte = "artefenomel (OZ439)", units = "ng", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "artefenomel (OZ439)", units = "ng", specimen = "plasma", verified = TRUE),
    drug_turnover = list(
      analyte = "drug-effect turnover variable",
      units = "1/h",
      specimen = "not applicable",
      verified = TRUE
    ),
    parasite_alive = list(
      analyte = "viable Plasmodium falciparum parasitaemia",
      units = "percent",
      specimen = "blood cell",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "mouse (humanised NOD-scid-IL2Rg, engrafted with human RBCs)",
    disease_state = paste(
      "Humanised SCID mice engrafted with human RBCs and infected with",
      "Plasmodium falciparum Pf3D70087/N9; treatment from 72 h post-infection.",
      "Exponential growth parameters pooled across 32 SCID experiments."
    ),
    dose_range = "artefenomel 0.5-100 mg/kg orally, single or double daily doses (Table S2)",
    notes = "Data pooled per experiment; no individual estimation, so no IIV."
  )

  ini({
    # -- Drug PK (Table S9, SCID); amounts in ng, Cc = central/vc in ng/mL --
    lka <- log(2.84)
    label("Absorption rate constant (1/h)") # Table S9 OZ439/SCID ka = 2.84 (RSE 19%)
    lcl <- log(1.7)
    label("Clearance (mL/h)") # Table S9 OZ439/SCID CL = 1.7 (RSE not reported)
    lvc <- log(686)
    label("Central volume (mL)") # Table S9 OZ439/SCID Vc = 686 (RSE 9%)
    lq <- log(63)
    label("Intercompartmental clearance (mL/h)") # Table S9 OZ439/SCID Q1 = 63 (RSE 5%); unit [1/h] is a typo for mL/h
    lvp <- log(171000)
    label("Peripheral volume (mL)") # Table S9 OZ439/SCID Vp1 = 171000 (RSE 34%)

    # -- P. falciparum exponential growth model i (Table S8; starts at 72 h treatment) --
    lpgr <- log(0.025)
    label("Exponential parasite growth rate pgr (1/h)") # Fig 2c median; main-text range 0.016-0.035; Table S8 prints 0.16-0.30 (10x typo)
    parasitemia0 <- fixed(0.053)
    label("Parasitaemia at treatment start P0 (%)") # Fig 2c / Table S8 median; log10(P0) range -1.03 to -1.52

    # -- Drug action (Tables S7, S10; model i) --
    lec50 <- log(213)
    label("Concentration for half-maximal kill EC50 (ng/mL)") # Table S10 EC50 = 213
    lemax <- log(0.67)
    label("Maximal drug-kill rate Emax (1/h)") # Table S10 Emax = 0.67
    hill <- fixed(2)
    label("Hill coefficient gamma (unitless)") # Table S10 gamma = 2 (Methods: Hill fixed 1-7)
    lkturnover <- log(0.02)
    label("Turnover rate constant kR of the drug-effect variable (1/h)") # Table S10 kR = 0.02

    # -- Residual error: not reported for model i (Table S8); held at fixed(0) --
    addSd <- fixed(0)
    label("Additive residual SD; percent parasitaemia (%)") # Table S8 model i: no residual reported
  })

  model({
    # PK parameters
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    # Drug-action parameters
    ec50 <- exp(lec50)
    emax <- exp(lemax)
    kturnover <- exp(lkturnover)
    pgr <- exp(lpgr)

    # Drug PK
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (cl / vc) * central -
      (q / vc) * central + (q / vp) * peripheral1
    d/dt(peripheral1) <- (q / vc) * central - (q / vp) * peripheral1
    Cc <- central / vc

    # Drug-action driver
    stimulus <- emax * Cc^hill / (ec50^hill + Cc^hill)
    d/dt(drug_turnover) <- kturnover * (stimulus - drug_turnover)
    drugkill <- drug_turnover

    # Exponential parasite growth with drug effect subtracted from pgr
    d/dt(parasite_alive) <- (pgr - drugkill) * parasite_alive
    parasite_alive(0) <- parasitemia0

    parasites <- parasite_alive
    parasites ~ add(addSd)
  })
}
