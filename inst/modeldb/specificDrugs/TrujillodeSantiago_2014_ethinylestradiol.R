TrujillodeSantiago_2014_ethinylestradiol <- function() {
  description <- paste(
    "One-compartment deterministic PK model for ethinylestradiol (EE) released",
    "from the Ortho Evra transdermal contraceptive patch (20 cm^2; 0.6 mg EE)",
    "in healthy adult women (Trujillo-de Santiago 2014). Features an",
    "exponentially decaying patch release rate that resets upon weekly patch",
    "replacement and first-order systemic elimination; no between-subject",
    "variability or residual error."
  )
  reference <- paste(
    "Trujillo-de Santiago G, Patricio Saenz-Collins C, Garcia-Arellano L,",
    "Moises Alvarez M. Mathematical Modeling of the Release of Active",
    "Ingredients from a Contraceptive Patch: Ortho Evra as a Case Study.",
    "Iran J Pharm Res. 2014;13(1):39-48. PMID:24734055; PMCID:PMC3985262."
  )
  vignette <- "TrujillodeSantiago_2014_norelgestromin_ethinylestradiol"
  units <- list(time = "h", dosing = "ug", concentration = "pg/mL")

  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "ethinylestradiol",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "ethinylestradiol",
      units = "ug",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 2L,
    sex_female_pct = 100,
    disease_state = "Healthy adult women volunteers using the Ortho Evra transdermal contraceptive patch",
    dose_range = paste(
      "One Ortho Evra transdermal patch (20 cm^2, containing 6000 ug [6 mg]",
      "NGMN and 600 ug [0.6 mg] EE) applied once weekly (every 168 h) for",
      "3 consecutive weeks (504 h), followed by a 1-week patch-free interval"
    ),
    notes = paste(
      "Deterministic model calibrated against published mean serum",
      "concentration-time curves and pharmacokinetic parameters of healthy",
      "women volunteers reported by Abrams et al. (Contraception 2001;64:287-294",
      "and Fertil Steril 2002;77:S1-S12); sample size and baseline demographics",
      "were not tabulated in Trujillo-de Santiago et al. (2014)."
    )
  )

  ini({
    lr_central <- fixed(log(35 / 24)); label("Initial transdermal patch release rate into systemic circulation; Health Canada / Janssen-Ortho updated rate (ug/h)") # Results and Discussion p. 43: 35 ug every 24 h (Table 1 lists older 20.5 ug/day literature average)
    lkdecay    <- log(0.0034);         label("Exponential decay rate constant of patch release rate (1/h)") # Table 1, beta = 0.0034 /h (fitted to Abrams et al. 2001)
    lcl        <- fixed(log(18.3));    label("Systemic clearance, from Abrams et al. 2001 (L/h)") # Table 1, Cl = 18.3 L/h
    lvc        <- fixed(log(401.385)); label("Central volume of distribution, from Abrams et al. 2001 (L)") # Table 1, Vd = 401,385 mL = 401.385 L (Cl / (ln(2) / 15.2 h))
  })

  model({
    r_central <- exp(lr_central)
    kdecay    <- exp(lkdecay)
    cl        <- exp(lcl)
    vc        <- exp(lvc)
    kel       <- cl / vc

    # Each Ortho Evra patch contains 600 ug (0.6 mg) EE (Introduction, p. 39).
    # Setting f(depot) = r_central / (kdecay * 600) loads r_central / kdecay ug
    # of releasable drug per 600-ug patch so that the absorption flux into
    # central is kdecay * depot(t) = r_central * exp(-kdecay * t_patch),
    # reproducing Equations (4b) and (6b) identically.
    # For multi-week wear, replace the patch via evid = 5, amt = 600 into depot;
    # remove the patch via evid = 5, amt = 0; simulate partial detachment (e.g. 50%)
    # via evid = 6, amt = 0.5 into depot.
    d/dt(depot)   <- -kdecay * depot
    d/dt(central) <-  kdecay * depot - kel * central
    f(depot)      <-  r_central / (kdecay * 600)

    # central is in ug and vc is in L (ug/L = ng/mL); multiply by 1000 for pg/mL
    Cc <- central / vc * 1000
  })
}
