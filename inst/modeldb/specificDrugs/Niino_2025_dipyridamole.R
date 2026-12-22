Niino_2025_dipyridamole <- function() {
  description <- paste(
    "Two-compartment intravenous disposition sub-model for dipyridamole in",
    "healthy adults, the systemic-PK layer of the Niino 2025 PBBM that",
    "predicts oral dipyridamole exposure from in vitro BE Checker",
    "dissolution, precipitation and permeation data. The paper's novel",
    "content is the gastrointestinal dissolution / precipitation /",
    "membrane-permeation absorption engine (Noyes-Whitney dissolution, a",
    "concentration-dependent precipitation rate, pH- and bile-micelle-",
    "dependent free fraction, first-order gastric emptying), built in",
    "Berkeley Madonna and Stella for the BE Checker apparatus and the",
    "human gut; those formulation- and apparatus-specific dissolution and",
    "precipitation constants are not a transferable PK model and are not",
    "encoded here. What is packaged is the fully specified disposition the",
    "PBBM used downstream: the authors' own two-compartment fit (Phoenix",
    "WinNonlin) to published human intravenous-infusion data",
    "(Section 2.8.1). This is a typical-value simulation model: the source",
    "reports no inter-individual variance components and no residual-error",
    "model, so there are no etas and propSd is fixed at zero.",
    sep = " "
  )
  reference <- paste(
    "Niino T, Masada T, Takagi T, Kataoka M, Yoshida H, Yamashita S,",
    "Kambayashi A. (2025).",
    "Integrating In Vitro BE Checker with In Silico Physiologically Based",
    "Biopharmaceutics Modeling to Predict the Pharmacokinetic Profiles of",
    "Oral Drug Products. Pharmaceutics 17(9):1222.",
    "doi:10.3390/pharmaceutics17091222.",
    "Disposition parameters are the authors' fit to the human intravenous",
    "dipyridamole data of Nielsen-Kudsk and Pedersen (reference 15).",
    sep = " "
  )
  vignette <- "Niino_2025_BE_checker_PBBM"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(
      analyte = "dipyridamole",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "dipyridamole",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 4L,
    n_studies = 1L,
    disease_state = "Healthy adults (average human PK, no patient physiology used).",
    dose_range = paste(
      "Disposition fit to intravenous infusions of 0.30-0.62 mg/kg;",
      "PBBM applied to oral 100 mg (four 25 mg Persantin tablets)."
    ),
    route = "intravenous (disposition fit); oral (PBBM application)",
    notes = paste(
      "Human intravenous and oral dipyridamole PK were taken from a",
      "published crossover study (reference 15; n = 4), digitised from the",
      "published figures with WebPlotDigitizer. The two-compartment",
      "disposition (V1 14,677 mL, K10 1.16 1/h, K12 1.13 1/h, K21",
      "1.34 1/h) was estimated from the intravenous arm with Phoenix",
      "WinNonlin (Section 2.8.1). For the oral PBBM the central volume was",
      "divided by Fg x Fh; that oral-bioavailability adjustment is not part",
      "of this intravenous disposition and is not applied here."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Deterministic disposition: every value is fixed. Source is
    # Section 2.8.1, the authors' two-compartment Phoenix WinNonlin fit
    # to the intravenous arm of reference 15. Micro-constants are
    # converted to canonical clearances / volumes:
    #   V1 = 14,677 mL = 14.677 L                        -> vc
    #   CL = K10 * V1 = 1.16 * 14.677 = 17.025 L/h       -> cl
    #   Q  = K12 * V1 = 1.13 * 14.677 = 16.585 L/h       -> q
    #   Vp = Q / K21  = 16.585 / 1.34 = 12.377 L         -> vp
    # ------------------------------------------------------------------

    # paper value: Section 2.8.1 K10 = 1.16 1/h, V1 = 14.677 L.
    lcl <- fixed(log(17.025))
    label("Clearance CL (L/h)")

    # paper value: Section 2.8.1 V1 = 14,677 mL = 14.677 L.
    lvc <- fixed(log(14.677))
    label("Central compartment volume vc (L)")

    # paper value: Section 2.8.1 K12 = 1.13 1/h, Q = K12 * V1 = 16.585 L/h.
    lq <- fixed(log(16.585))
    label("Intercompartmental clearance Q (L/h)")

    # paper value: Section 2.8.1 K21 = 1.34 1/h, Vp = Q / K21 = 12.377 L.
    lvp <- fixed(log(12.377))
    label("Peripheral compartment volume vp (L)")

    # Niino 2025 reports no residual-error model for the disposition fit;
    # the residual error is fixed at zero rather than invented.
    propSd <- fixed(0)
    label("Proportional residual error SD; zero, no error model reported by the source (fraction)")
  })

  model({
    # No covariates and no random effects.
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # ODE in amounts (mg); intravenous administration only, given through
    # the event table's rate or dur.
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg and vc in L give mg/L, which equals ug/mL, the units of
    # the dipyridamole PK data (Table 5).
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
