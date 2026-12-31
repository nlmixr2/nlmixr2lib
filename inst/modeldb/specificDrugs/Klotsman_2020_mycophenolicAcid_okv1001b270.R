Klotsman_2020_mycophenolicAcid_okv1001b270 <- function() {
  description <- paste0(
    "Preclinical (beagle dog). Inhibitory sigmoid Emax exposure-response ",
    "model relating instantaneous mycophenolic acid (MPA) plasma ",
    "concentration to ex vivo mitogen (Concanavalin A)-stimulated T-cell ",
    "proliferation, expressed as percent of baseline Ki67+ CD45+ CD5+ cells, ",
    "in healthy beagle dogs dosed with the canine-specific modified-release ",
    "MPA formulation OKV-1001b (270 mg PO q24h, equivalent to 256 mg total ",
    "daily MPA). Klotsman 2020 fit an inhibitory sigmoid Emax model ",
    "tcell_prolif = emin + (e0 - emin) / (1 + (C/ED50)^Hill) and reported only ",
    "ED50 = 279 ng/mL for the OKV-1001b270 data (text, PK/PD relationship). ",
    "The zero-concentration proliferation e0 = 100 (percent of baseline) is ",
    "definitional; the saturating-concentration minimum emin = 0 is pinned by ",
    "the authors' statement that ED50 is the concentration giving 50% ",
    "inhibition; the Hill (sigmoidicity) coefficient and the fitted Min/Max ",
    "were not reported and are held at Hill = 1 (ordinary Emax) and the ",
    "definitional bounds (recorded as an author query). No PK layer: MPA ",
    "exposure enters as the CP_MPA_NGML covariate (the LC-MS/MS plasma ",
    "concentration). Residual error was not reported and is held at zero for ",
    "deterministic typical-value simulation. One of two sibling fits sharing ",
    "the vignette Klotsman_2020_mycophenolicAcid; the companion ",
    "modellib('Klotsman_2020_mycophenolicAcid_mmf') is the immediate-release ",
    "mycophenolate mofetil fit (ED50 = 672 ng/mL)."
  )
  reference <- paste(
    "Klotsman M, Coquery S, Sathyan G, Naageshwaran V, Shivanand P,",
    "Fairchild AJ, Garden OA, Anderson WH.",
    "Pharmacokinetics and Pharmacodynamics of Immediate- and",
    "Modified-Release Mycophenolic Acid Preparations in Healthy Beagle Dogs.",
    "Front Vet Sci. 2020;7:611404. doi:10.3389/fvets.2020.611404.",
    sep = " "
  )
  vignette <- "Klotsman_2020_mycophenolicAcid"
  units <- list(
    time = "h (the model maps an instantaneous plasma concentration to an instantaneous effect; no ODE and no time integration)",
    dosing = "none (MPA exposure is supplied as the CP_MPA_NGML covariate; no PK layer)",
    concentration = "tcell_prolif (ex vivo mitogen-stimulated T-cell proliferation as percent of baseline; 100 = baseline proliferation, 0 = complete suppression; percent inhibition is 100 - tcell_prolif)"
  )

  covariateData <- list(
    CP_MPA_NGML = list(
      description = "Instantaneous mycophenolic acid (MPA) plasma concentration driving the T-cell proliferation effect. Supplied as data: this model has no PK layer.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Total MPA in canine plasma measured by LC-MS/MS over a validated",
        "range of 1.00-1000 ng/mL (Methods, Pharmacokinetic Blood Sampling",
        "and Assay). The steady-state (Day 8) OKV-1001b270 profile averaged",
        "about 1769 ng/mL Cmax at 2.5 h and 3-4x lower troughs (Table 1,",
        "Figure 2B). The exposure-response was pooled across Days 1, 8 and 15",
        "and all post-dose timepoints (Figure 4C). Set to 0 for a drug-free",
        "baseline sample so the sigmoid term vanishes and the prediction",
        "reduces to e0 (100% of baseline)."
      ),
      source_name = "MPA plasma concentration (LC-MS/MS; Figure 2B, Figure 4C)"
    )
  )

  population <- list(
    species = "beagle dog",
    n_subjects = 5L,
    n_studies = 1L,
    age_range = "2.9-5.3 years (whole study N = 15)",
    weight_range = "9.2-15 kg (whole study N = 15)",
    sex_female_pct = 0,
    disease_state = "healthy purpose-bred male beagle dogs (Study 2, IACUC #18C341Q2)",
    dose_range = "modified-release OKV-1001b 270 mg PO q24h for 15 days (equivalent to 256 mg total daily MPA; MPA dose 18.0-28.8 mg/kg)",
    notes = paste0(
      "Modified-release 270 mg arm of two nearly identical open-label 15-day ",
      "PK/PD studies. OKV-1001b is Na mycophenolate coated on microcrystalline ",
      "cellulose spheres with a release-rate-controlling membrane and enteric ",
      "coat. PD sampled at pre-dose, 2 h, 4 h and 8 h on Days 1, 8 and 15; ",
      "steady state attained by Day 8. T-cell proliferation measured as the ",
      "percent of CD45+ CD5+ cells that are Ki67+ after 72 h Concanavalin A ",
      "stimulation, normalised to each dog's Day 1 pre-dose value. The ED50 ",
      "was estimated by pooling all OKV-1001b270 days and timepoints; ",
      "r = -0.63 (95% CI -0.77 to -0.44) between concentration and percent ",
      "inhibition. A companion 180 mg arm was dosed but no separate ED50 was ",
      "reported for it."
    )
  )

  ini({
    # Klotsman 2020, PK/PD relationship (Results, 'Modified-Release
    # OKV-1001b Pharmacokinetic and Pharmacodynamic Relationship' and
    # Figure 4C). Model form (Statistical Analysis): an inhibitory sigmoid
    # Emax, Y = Min + (Max - Min) / (1 + (X/ED50)^Hill). Trusting the printed
    # equation (text vs equation conflict rule), at X = 0 the response is Max
    # and at saturating X it is Min; Figure 4C confirms the curve runs from
    # ~100% of baseline at zero concentration down to ~0%.

    # e0 = response at zero concentration = 100% of baseline. Definitional:
    # the response is 'percent of baseline', which is 100 by construction at
    # zero drug. Held fixed.
    e0 <- fixed(100)
    label("T-cell proliferation at zero MPA concentration, as percent of baseline (%)") # definitional (response is percent of baseline); the fitted Max was not reported

    # emin = response at saturating concentration. Pinned to 0 by the authors'
    # definition of ED50 as 'the MPA concentration required for 50%
    # effect-inhibition': with e0 = 100, a 50% response at ED50 requires the
    # span to run to 0. Held fixed; the fitted Min was not reported.
    emin <- fixed(0)
    label("T-cell proliferation at saturating MPA concentration, as percent of baseline (%)") # pinned by 'ED50 = 50% inhibition' definition; the fitted Min was not reported

    lec50 <- log(279)
    label("MPA plasma concentration giving 50% inhibition of T-cell proliferation, ED50 (ng/mL)") # Klotsman 2020 text: 'The estimated ED50 for OKV-1001b270 ... were 279 ... ng/mL'

    # Hill (sigmoidicity) coefficient. Klotsman 2020 fit a sigmoid Emax with a
    # Hill coefficient but reported no value for it; held at 1 (ordinary Emax),
    # which reproduces the reported ED50 and the 50%-inhibition threshold.
    # Recorded as an author-query omission.
    hill <- fixed(1)
    label("Hill (sigmoidicity) coefficient of the concentration-effect curve (unitless)") # not reported in Klotsman 2020; held at 1 (ordinary Emax) pending author query

    # Residual error not reported (the paper gives Pearson r only, no residual
    # SD). Held at zero for deterministic typical-value simulation.
    addSd <- fixed(0)
    label("Additive residual SD on T-cell proliferation, percent of baseline (%)") # not reported in Klotsman 2020
  })

  model({
    ec50 <- exp(lec50)

    # Inhibitory sigmoid Emax: proliferation falls from e0 at zero
    # concentration toward emin at saturating concentration, with 50% of the
    # span lost at ec50.
    tcell_prolif <- emin + (e0 - emin) / (1 + (CP_MPA_NGML / ec50)^hill)

    tcell_prolif ~ add(addSd)
  })
}
