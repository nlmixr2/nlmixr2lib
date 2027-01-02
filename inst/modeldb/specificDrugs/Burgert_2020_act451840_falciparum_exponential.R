Burgert_2020_act451840_falciparum_exponential <- function() {
  description <- paste(
    "Preclinical (humanised SCID mouse). QSP (within-host antimalarial ",
    "action). ACT-451840 PK coupled to the empirical exponential-growth model i of ",
    "Burgert 2020 for Plasmodium falciparum in humanised NOD-scid-IL2Rg ",
    "mice. Parasitaemia grows exponentially from a baseline P0 at treatment ",
    "start (72 h post-infection); the drug acts by damaging infected RBCs (Table S7 'Clearance'); damaged parasites accumulate in a separate pool cleared at rate ClY and stay counted in parasitaemia until cleared. Observed parasitaemia is the ",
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

  # ACT-451840 dosed into the depot; mg/kg doses converted to ng (20 g mouse).
  dosing <- c("depot")

  paper_specific_compartments <- c(
    "parasite_alive",
    "parasite_damaged"
  )

  paper_specific_parameters <- c(
    "lpgr",
    "parasitemia0",
    "lcly"
  )

  units <- list(
    time = "h",
    dosing = "ng",
    concentration = "ng/mL for ACT-451840 (Cc); percent infected RBCs for parasitaemia"
  )

  compartmentData <- list(
    depot = list(analyte = "ACT-451840", units = "ng", specimen = "administration site", verified = TRUE),
    central = list(analyte = "ACT-451840", units = "ng", specimen = "plasma", verified = TRUE),
    parasite_damaged = list(
      analyte = "drug-damaged infected RBCs awaiting clearance",
      units = "cells/mL",
      specimen = "blood cell",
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
    dose_range = "ACT-451840 3-100 mg/kg orally, quadruple daily doses (Table S2)",
    notes = "Data pooled per experiment; no individual estimation, so no IIV."
  )

  ini({
    # -- Drug PK (Table S9, SCID); amounts in ng, Cc = central/vc in ng/mL --
    lka <- log(0.047)
    label("Absorption rate constant (1/h)") # Table S9 ACT-451840/SCID ka = 0.047 (RSE 14%)
    lcl <- log(210)
    label("Clearance (mL/h)") # Table S9 ACT-451840/SCID CL = 210 (RSE 11%)
    lvc <- log(109)
    label("Central volume (mL)") # Table S9 ACT-451840/SCID Vc = 109 (RSE 47%)

    # -- P. falciparum exponential growth model i (Table S8; starts at 72 h treatment) --
    lpgr <- log(0.025)
    label("Exponential parasite growth rate pgr (1/h)") # Fig 2c median; main-text range 0.016-0.035; Table S8 prints 0.16-0.30 (10x typo)
    parasitemia0 <- fixed(0.053)
    label("Parasitaemia at treatment start P0 (%)") # Fig 2c / Table S8 median; log10(P0) range -1.03 to -1.52

    # -- Drug action (Tables S7, S10; model i) --
    lec50 <- log(16)
    label("Concentration for half-maximal kill EC50 (ng/mL)") # Table S10 EC50 = 16
    lemax <- log(0.065)
    label("Maximal drug-kill rate Emax (1/h)") # Table S10 Emax = 0.065
    hill <- fixed(5)
    label("Hill coefficient gamma (unitless)") # Table S10 gamma = 5 (Methods: Hill fixed 1-7)
    lcly <- log(0.17)
    label("Clearance rate of damaged parasites ClY (1/h)") # Table S10 ClY = 0.17

    # -- Residual error: not reported for model i (Table S8); held at fixed(0) --
    addSd <- fixed(0)
    label("Additive residual SD; percent parasitaemia (%)") # Table S8 model i: no residual reported
  })

  model({
    # PK parameters
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    # Drug-action parameters
    ec50 <- exp(lec50)
    emax <- exp(lemax)
    cly <- exp(lcly)
    pgr <- exp(lpgr)

    # Drug PK
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (cl / vc) * central
    Cc <- central / vc

    # Drug-action driver
    drugkill <- emax * Cc^hill / (ec50^hill + Cc^hill)

    # Exponential parasite growth with drug effect subtracted from pgr
    d/dt(parasite_alive) <- pgr * parasite_alive - drugkill * parasite_alive
    d/dt(parasite_damaged) <- drugkill * parasite_alive - cly * parasite_damaged
    parasite_alive(0) <- parasitemia0

    parasites <- parasite_alive + parasite_damaged
    parasites ~ add(addSd)
  })
}
