Niino_2025_metoprolol <- function() {
  description <- paste(
    "One-compartment intravenous disposition sub-model for metoprolol in",
    "healthy adults, the systemic-PK layer of the Niino 2025 PBBM that",
    "predicts oral metoprolol exposure from in vitro BE Checker",
    "dissolution and permeation data. The paper's novel content is the",
    "gastrointestinal dissolution / membrane-permeation absorption engine",
    "(Noyes-Whitney dissolution, a time-varying hydrophilic-filter surface",
    "area, first-order gastric emptying), built in Berkeley Madonna and",
    "Stella for the BE Checker apparatus and the human gut; those",
    "formulation- and apparatus-specific dissolution constants are not a",
    "transferable PK model and are not encoded here. What is packaged is",
    "the fully specified disposition the PBBM used downstream: the authors'",
    "own one-compartment fit (Phoenix WinNonlin) to published human",
    "intravenous-infusion (15 mg) data (Section 2.8.1). This is a",
    "typical-value simulation model: the source reports no",
    "inter-individual variance components and no residual-error model, so",
    "there are no etas and propSd is fixed at zero.",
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
    "metoprolol data of Johnsson et al. (reference 14).",
    sep = " "
  )
  vignette <- "Niino_2025_BE_checker_PBBM"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    central = list(
      analyte = "metoprolol",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 5L,
    n_studies = 1L,
    disease_state = "Healthy adults (average human PK, no patient physiology used).",
    dose_range = paste(
      "Disposition fit to a single 15 mg intravenous infusion;",
      "PBBM applied to oral doses of 20, 50 and 100 mg (Seloken tablets)."
    ),
    route = "intravenous (disposition fit); oral (PBBM application)",
    notes = paste(
      "Human intravenous and oral metoprolol PK were taken from published",
      "crossover studies (reference 14; n = 5), digitised from the",
      "published figures with WebPlotDigitizer. The one-compartment",
      "disposition (V1 331,432 mL, K10 0.220 1/h) was estimated from the",
      "15 mg intravenous arm with Phoenix WinNonlin (Section 2.8.1)."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Deterministic disposition: every value is fixed. Source is
    # Section 2.8.1, the authors' one-compartment Phoenix WinNonlin fit
    # to the 15 mg intravenous arm of reference 14.
    # ------------------------------------------------------------------

    # paper value: Section 2.8.1 K10 = 0.220 1/h, V1 = 331,432 mL =
    # 331.432 L, so CL = K10 * V1 = 72.915 L/h.
    lcl <- fixed(log(72.915))
    label("Clearance CL (L/h)")

    # paper value: Section 2.8.1 V1 = 331,432 mL = 331.432 L.
    lvc <- fixed(log(331.432))
    label("Central compartment volume vc (L)")

    # Niino 2025 reports no residual-error model for the disposition fit;
    # the residual error is fixed at zero rather than invented.
    propSd <- fixed(0)
    label("Proportional residual error SD; zero, no error model reported by the source (fraction)")
  })

  model({
    # No covariates and no random effects.
    cl <- exp(lcl)
    vc <- exp(lvc)

    kel <- cl / vc

    # ODE in amounts (mg); intravenous administration only, given through
    # the event table's rate or dur.
    d/dt(central) <- -kel * central

    # Dose in mg and vc in L give mg/L; multiply by 1000 for ng/mL, the
    # units of the metoprolol PK data (Table 4).
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
