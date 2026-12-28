TrujillodeSantiago_2014_norelgestromin <- function() {
  description <- "One-compartment deterministic model of norelgestromin (NGMN) serum concentration released from the Ortho Evra transdermal contraceptive patch (Trujillo-de Santiago 2014). A weekly patch application loads a reservoir (depot) from which the active ingredient enters plasma at a zero-order rate that starts at the labelled daily release rate and attenuates exponentially with time since the patch was applied (lumping patch depletion, stratum-corneum saturation and permeability changes); plasma concentration is eliminated first-order. The release clock resets at every patch replacement. Structural constants are taken from Abrams et al. as tabulated by the authors (Table 1); the single release-decay constant was the authors' only adjustable parameter. No between-subject variability or residual error was reported (the model is fitted to mean literature profiles)."
  reference <- paste(
    "Trujillo-de Santiago G, Saenz-Collins CP, Garcia-Arellano L,",
    "Alvarez MM. Mathematical modeling of the release of active ingredients",
    "from a contraceptive patch: Ortho Evra as a case study.",
    "Iran J Pharm Res. 2014;13(1):39-48. PMID:24734055; PMCID:PMC3985262."
  )
  vignette <- "TrujillodeSantiago_2014_contraceptive_patch"
  units <- list(
    time = "h",
    dosing = "ug (patch content loaded into depot at each application)",
    concentration = "ng/mL"
  )

  # `depot` receives a weekly patch-application dose that resets the release
  # clock (tad). Its amount is the labelled NGMN content of one patch and is
  # not rate-limiting: the authors' release is the empirical exp(-kdecay*tad)
  # function (Equations 5a/6a), independent of the amount remaining in the
  # patch, so the depot is carried only for mass balance and as the tad anchor.
  dosing <- "depot"
  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "norelgestromin remaining in the patch reservoir",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "norelgestromin in serum",
      units = "ug (concentration reported as ng/mL = ug/L via vc in L)",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    disease_state = "Healthy women of reproductive age using the Ortho Evra (norelgestromin + ethinylestradiol) transdermal contraceptive patch",
    sex_female_pct = 100,
    dose_range = "One 20 cm^2 patch per week for 3 weeks (6 mg NGMN, 0.6 mg EE per patch; labelled release 150 ug/day NGMN, 20 ug/day EE), followed by a patch-free week",
    notes = paste(
      "Structural PK parameters obtained or calculated from Abrams et al.",
      "(the paper's references 6 and 8); the model was validated against",
      "the serum concentration profiles and steady-state / AUC / half-life",
      "values those references report. No individual subjects were fitted;",
      "the model reproduces mean literature profiles."
    )
  )

  ini({
    # Zero-order NGMN release rate at the moment of patch application, k0.
    # Table 1: k0 = 150 ug/day = 6.25 ug/h. (The Discussion also cites an
    # updated Health Canada / Janssen-Ortho figure of 200 ug/day, but Table 1
    # and the Table 2 model fit both use 150 ug/day, so that is used here.)
    lr_central <- fixed(log(6.25))
    label("Zero-order NGMN release rate at patch application k0 (ug/h)")
    # The only adjustable parameter in the model (Results): the exponential
    # decay constant of the release rate, alpha. Table 1: alpha = 0.0028 (1/h).
    kdecay <- 0.0028
    label("Exponential decay constant of the NGMN release rate alpha (1/h)")
    # Table 1: Cl = 7.89 L/h (NGMN clearance, from Abrams et al.).
    lcl <- fixed(log(7.89))
    label("Clearance CL (L/h)")
    # Table 1: Vd = 323300 mL = 323.3 L, computed by the authors as Cl/kel with
    # kel = ln(2)/t_half = ln(2)/28.4 h = 0.0244 1/h. kel is derived in model().
    lvc <- fixed(log(323.3))
    label("Volume of distribution Vd (L)")
    # No residual error reported; the model is deterministic, fitted to mean
    # literature profiles (Model validation). Held at zero.
    propSd <- fixed(0)
    label("Proportional residual error; 0 - not reported, deterministic model (fraction)")
  })

  model({
    r_central <- exp(lr_central)
    cl <- exp(lcl)
    vc <- exp(lvc)
    # kel derived from the authors' definition Vd = Cl/kel (Table 1 footnote d),
    # i.e. kel = Cl/Vd = 7.89/323.3 = 0.0244 1/h, matching ln(2)/28.4 h.
    kel <- cl / vc

    # Release resets at each patch application: tad(depot) is time since the
    # most recent patch, so exp(-kdecay*tad) restarts the decay each week
    # (Equation 6a with k0 reset at replacement). Guard the pre-first-dose NA.
    tad_depot <- tad(depot)
    rel <- 0
    if (!is.na(tad_depot)) {
      rel <- r_central * exp(-kdecay * tad_depot)
    }

    d/dt(depot) <- -rel
    d/dt(central) <- rel - kel * central
    # Cc = central(ug)/vc(L) = ug/L = ng/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
