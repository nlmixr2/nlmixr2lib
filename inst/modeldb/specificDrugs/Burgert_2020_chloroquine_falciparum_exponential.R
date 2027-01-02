Burgert_2020_chloroquine_falciparum_exponential <- function() {
  description <- paste(
    "Preclinical (humanised SCID mouse). QSP (within-host antimalarial ",
    "action). chloroquine PK coupled to the empirical exponential-growth model i of ",
    "Burgert 2020 for Plasmodium falciparum in humanised NOD-scid-IL2Rg ",
    "mice. Parasitaemia grows exponentially from a baseline P0 at treatment ",
    "start (72 h post-infection); the drug acts through a hypothetical effect compartment (Table S7 'Effect'), adding a first-order drug-kill rate to every infected stage. Observed parasitaemia is the ",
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

  # chloroquine dosed into the depot; mg/kg doses converted to ng (20 g mouse).
  dosing <- c("depot")

  paper_specific_compartments <- c(
    "parasite_alive"
  )

  paper_specific_parameters <- c(
    "lpgr",
    "parasitemia0"
  )

  units <- list(
    time = "h",
    dosing = "ng",
    concentration = "ng/mL for chloroquine (Cc); percent infected RBCs for parasitaemia"
  )

  compartmentData <- list(
    depot = list(analyte = "chloroquine", units = "ng", specimen = "administration site", verified = TRUE),
    central = list(analyte = "chloroquine", units = "ng", specimen = "plasma", verified = TRUE),
    effect = list(
      analyte = "chloroquine (effect-compartment surrogate)",
      units = "ng/mL",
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
    dose_range = "chloroquine 2-50 mg/kg orally, single or quadruple daily doses (Table S2)",
    notes = "Data pooled per experiment; no individual estimation, so no IIV."
  )

  ini({
    # -- Drug PK (Table S9, SCID); amounts in ng, Cc = central/vc in ng/mL --
    lka <- log(26)
    label("Absorption rate constant (1/h)") # Table S9 CQ/SCID ka = 26 (RSE 7480%)
    lcl <- log(68)
    label("Clearance (mL/h)") # Table S9 CQ/SCID CL = 68 (RSE 32%)
    lvc <- log(630)
    label("Central volume (mL)") # Table S9 CQ/SCID Vc = 630 (RSE 30%)

    # -- P. falciparum exponential growth model i (Table S8; starts at 72 h treatment) --
    lpgr <- log(0.025)
    label("Exponential parasite growth rate pgr (1/h)") # Fig 2c median; main-text range 0.016-0.035; Table S8 prints 0.16-0.30 (10x typo)
    parasitemia0 <- fixed(0.053)
    label("Parasitaemia at treatment start P0 (%)") # Fig 2c / Table S8 median; log10(P0) range -1.03 to -1.52

    # -- Drug action (Tables S7, S10; model i) --
    lec50 <- log(70)
    label("Concentration for half-maximal kill EC50 (ng/mL)") # Table S10 EC50 = 70
    lemax <- log(0.099)
    label("Maximal drug-kill rate Emax (1/h)") # Table S10 Emax = 0.099
    hill <- fixed(7)
    label("Hill coefficient gamma (unitless)") # Table S10 gamma = 7 (Methods: Hill fixed 1-7)
    lke0 <- log(0.05)
    label("Effect-compartment equilibration rate ke (1/h)") # Table S10 ke = 0.05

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
    ke0 <- exp(lke0)
    pgr <- exp(lpgr)

    # Drug PK
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (cl / vc) * central
    Cc <- central / vc

    # Drug-action driver
    d/dt(effect) <- ke0 * (Cc - effect)
    drugkill <- emax * effect^hill / (ec50^hill + effect^hill)

    # Exponential parasite growth with drug effect subtracted from pgr
    d/dt(parasite_alive) <- (pgr - drugkill) * parasite_alive
    parasite_alive(0) <- parasitemia0

    parasites <- parasite_alive
    parasites ~ add(addSd)
  })
}
