TrujillodeSantiago_2014_ethinylestradiol <- function() {
  description <- "One-compartment deterministic model of ethinylestradiol (EE) serum concentration released from the Ortho Evra transdermal contraceptive patch (Trujillo-de Santiago 2014). A weekly patch application loads a reservoir (depot) from which the active ingredient enters plasma at a zero-order rate that starts at the labelled daily release rate and attenuates exponentially with time since the patch was applied (lumping patch depletion, stratum-corneum saturation and permeability changes); plasma concentration is eliminated first-order. The release clock resets at every patch replacement. Structural constants are taken from Abrams et al. as tabulated by the authors (Table 1); the single release-decay constant was the authors' only adjustable parameter. No between-subject variability or residual error was reported (the model is fitted to mean literature profiles)."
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
  # clock (tad). Its amount is the labelled EE content of one patch and is not
  # rate-limiting: the authors' release is the empirical exp(-kdecay*tad)
  # function (Equations 5b/6b), independent of the amount remaining in the
  # patch, so the depot is carried only for mass balance and as the tad anchor.
  dosing <- "depot"
  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "ethinylestradiol remaining in the patch reservoir",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "ethinylestradiol in serum",
      units = "ug (concentration reported as ng/mL = ug/L via vc in L; EE is sub-ng/mL, i.e. tens of pg/mL)",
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
    # Zero-order EE release rate at the moment of patch application, k0.
    # Table 1: k0 = 20.5 ug/day = 0.8542 ug/h. (The Discussion also cites an
    # updated Health Canada / Janssen-Ortho figure of 35 ug/day, but Table 1
    # and the Table 2 model fit both use 20.5 ug/day, so that is used here.)
    lr_central <- fixed(log(0.8541667))
    label("Zero-order EE release rate at patch application k0 (ug/h)")
    # The only adjustable parameter in the model (Results): the exponential
    # decay constant of the release rate, beta. Table 1: beta = 0.0034 (1/h).
    kdecay <- 0.0034
    label("Exponential decay constant of the EE release rate beta (1/h)")
    # Table 1: Cl = 18.3 L/h (EE clearance, from Abrams et al.).
    lcl <- fixed(log(18.3))
    label("Clearance CL (L/h)")
    # Table 1: Vd = 401385 mL = 401.385 L, computed by the authors as Cl/kel.
    # The derived kel = Cl/Vd = 18.3/401.385 = 0.0456 1/h, which equals
    # ln(2)/t_half = ln(2)/15.2 h = 0.0456 1/h. The printed kel = 0.0385 1/h in
    # Table 1 is inconsistent with both Cl/Vd and ln(2)/t_half (both give
    # 0.0456) and is treated as a transcription error; kel is derived in model().
    lvc <- fixed(log(401.385))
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
    # i.e. kel = Cl/Vd = 18.3/401.385 = 0.0456 1/h, matching ln(2)/15.2 h.
    kel <- cl / vc

    # Release resets at each patch application: tad(depot) is time since the
    # most recent patch, so exp(-kdecay*tad) restarts the decay each week
    # (Equation 6b with k0 reset at replacement). Guard the pre-first-dose NA.
    tad_depot <- tad(depot)
    rel <- 0
    if (!is.na(tad_depot)) {
      rel <- r_central * exp(-kdecay * tad_depot)
    }

    d/dt(depot) <- -rel
    d/dt(central) <- rel - kel * central
    # Cc = central(ug)/vc(L) = ug/L = ng/mL (report as pg/mL in the vignette).
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
