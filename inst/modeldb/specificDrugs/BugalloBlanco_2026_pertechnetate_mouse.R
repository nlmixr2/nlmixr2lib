BugalloBlanco_2026_pertechnetate_mouse <- function() {
  description <- paste(
    "Preclinical (mouse; male NSG, subcutaneous PLP PSMA-overexpressing",
    "PC3-LN3 prostate xenograft). Reversible two-compartment tracer-kinetic",
    "(dynamic SPECT) model of the imaging tracer technetium-99m pertechnetate",
    "([99mTc]TcO4-) in a tumour infiltrated by PSMA-targeting CAR T cells, used",
    "to read out CAR T cell infiltration from the sodium-iodide-symporter (hNIS)",
    "reporter gene (Bugallo-Blanco 2026). The blood compartment is not modelled:",
    "the heart region-of-interest blood radioactivity (percentage of injected dose",
    "per gram, %ID/g) is supplied as a time-varying forcing function that drives",
    "tumour uptake through the influx rate constant K1 (kin_tumor) and returns to",
    "blood through the efflux rate constant K2 (kout_tumor). The binary covariate",
    "HNIS_POS selects the group-average rate constants fitted to hNIS-expressing",
    "(4Pm28zeta-N) versus non-hNIS control (4Pm28zeta) CAR T cell treated tumours;",
    "hNIS expression raises influx and lowers efflux, so the distribution volume",
    "K1/K2 is a more consistent surrogate for CAR T cell presence than influx",
    "alone. Deterministic typical-value model (no between-animal variability or",
    "residual error estimated; the per-group fits used weighted least squares in",
    "SAAM II).",
    sep = " "
  )
  reference <- paste(
    "Bugallo-Blanco E, Maher J, Fruhwirth GO, et al. Dynamic SPECT imaging kinetic",
    "modelling characterises tracer influx and efflux in tumour-infiltrating CAR T",
    "cells. EJNMMI Res. 2026;16:160. doi:10.1186/s13550-026-01492-y.",
    "Structural model: Methods ('Compartmental modelling') and Additional file 1;",
    "rate constants: Supplementary Table S1 (Additional file 8), group-average rows,",
    "cross-checked against Table 1 and the Results text.",
    sep = " "
  )
  vignette <- "BugalloBlanco_2026_pertechnetate"

  units <- list(
    time = "min",
    dosing = "n/a (no dosing event; the blood radioactivity CP_PERTECHNETATE_PCTIDG is a forcing function)",
    concentration = "%ID/g"
  )

  compartmentData <- list(
    tumor_tissue = list(
      analyte = "[99mTc]TcO4-",
      units = "%ID/g",
      specimen = "tumor",
      verified = TRUE
    )
  )

  covariateData <- list(
    CP_PERTECHNETATE_PCTIDG = list(
      description = "Blood [99mTc]TcO4- radioactivity concentration (image-derived input-function forcing function)",
      units = "%ID/g",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying error-free regressor, declared linear() so rxode2 interpolates linearly",
        "between the imaging frames. Bugallo-Blanco 2026 Methods: the blood curve is the heart",
        "region-of-interest time-activity curve from dynamic SPECT, fitted with a two-phase",
        "exponential forcing function (Additional file 1, Fig. 9b red dotted line) before the",
        "tumour kinetic parameters K1 and K2 are estimated. The forcing-function coefficients",
        "are not tabulated; supply a measured or representative blood curve, starting with 0 at",
        "the tracer injection (time 0).",
        sep = " "
      ),
      source_name = "Blood q1 forcing function (heart ROI, %ID/g)"
    ),
    HNIS_POS = list(
      description = "Administered CAR T cells co-express functional hNIS reporter gene",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "1 = 4Pm28zeta-N hNIS-expressing PSMA CAR T cells (active tracer concentration by",
        "viable infiltrating cells); 0 = 4Pm28zeta control CAR T cells lacking hNIS (passive",
        "tracer exchange only). Selects the group-average K1/K2 parameter set fitted to each",
        "arm's dynamic SPECT tumour time-activity curves (Supplementary Table S1 group-average",
        "rows).",
        sep = " "
      ),
      source_name = "4Pm28zeta-N vs 4Pm28zeta treatment group"
    )
  )

  population <- list(
    species = "mouse (NSG, NOD.Cg-Prkdc[scid] Il2rg[tm1Wjl]/SzJ)",
    n_subjects = 6,
    disease_state = "subcutaneous PLP (PC3-LN3-PSMA, luciferase-TdTomato) prostate xenograft",
    sex_female_pct = 0,
    age_range = "6-8 weeks at purchase; tumour inoculated, CAR T cells transferred on day 12",
    dose_range = paste(
      "2 x 10^6 PSMA CAR+ T cells i.v. on day 12; 10 MBq [99mTc]TcO4- i.v. on the scanner bed",
      "for each dynamic SPECT acquisition (30 s background frame, then 78 frames over ~60 min)",
      sep = " "
    ),
    regions = "United Kingdom (Queen Mary University of London; project licence PP6127261)",
    notes = paste(
      "Three hNIS-expressing (4Pm28zeta-N) and three non-hNIS control (4Pm28zeta) tumours",
      "underwent dynamic SPECT/CT imaging and were fitted individually in SAAM II; the model",
      "packages the per-group average K1/K2 (Supplementary Table S1). A reversible",
      "two-compartment model was preferred over two-/three-compartment reversible and",
      "irreversible alternatives by Akaike and Bayesian information criteria.",
      sep = " "
    )
  )

  ini({
    # Group-average influx (K1) and efflux (K2) rate constants, Supplementary Table S1
    # (Additional file 8), 'Group average' rows. Each group was fitted separately by
    # weighted least squares in SAAM II, so these are typical-value point estimates held
    # fixed; the SD across the three animals is quoted in each comment but carries no
    # random effect. The main-text Table 1 lists the same three animals per group (with one
    # decimal-point typo on the 4Pm28zeta animal-III K2, resolved in the vignette Errata).

    # 4Pm28zeta-N, hNIS-expressing CAR T cells (HNIS_POS = 1)
    lkin_tumor_hnis <- fixed(log(0.14))
    label("Blood-to-tumour tracer influx rate constant K1; hNIS-expressing CAR T group (1/min)") # Table S1 4Pm28zeta-N 'Group average' K1 = 0.14 +/- 0.014 1/min
    lkout_tumor_hnis <- fixed(log(0.056))
    label("Tumour-to-blood tracer efflux rate constant K2; hNIS-expressing CAR T group (1/min)") # Table S1 4Pm28zeta-N 'Group average' K2 = 0.056 +/- 0.012 1/min (CV 21.6%)

    # 4Pm28zeta, non-hNIS control CAR T cells (HNIS_POS = 0)
    lkin_tumor_ctrl <- fixed(log(0.07))
    label("Blood-to-tumour tracer influx rate constant K1; non-hNIS control CAR T group (1/min)") # Table S1 4Pm28zeta 'Group average' K1 = 0.07 +/- 0.014 1/min
    lkout_tumor_ctrl <- fixed(log(0.21))
    label("Tumour-to-blood tracer efflux rate constant K2; non-hNIS control CAR T group (1/min)") # Table S1 4Pm28zeta 'Group average' K2 = 0.21 +/- 0.051 1/min

    # No residual-error model is reported (per-animal weighted least squares in SAAM II);
    # a zero residual SD keeps the model a typical-value predictor.
    propSd_Ctumor <- fixed(0)
    label("Proportional residual SD of the tumour ROI concentration; not reported (fraction)") # not reported (SAAM II weighted least squares)
  })

  model({
    # Blood radioactivity, an error-free forcing function interpolated linearly between frames.
    linear(CP_PERTECHNETATE_PCTIDG)

    # Group selection: exactly one weight is 1 for a valid HNIS_POS.
    kin_tumor <- HNIS_POS * exp(lkin_tumor_hnis) + (1 - HNIS_POS) * exp(lkin_tumor_ctrl)
    kout_tumor <- HNIS_POS * exp(lkout_tumor_hnis) + (1 - HNIS_POS) * exp(lkout_tumor_ctrl)

    # Blood concentration presented to the tumour (the forcing function itself).
    cblood <- CP_PERTECHNETATE_PCTIDG

    # Reversible two-compartment tracer kinetics in concentration form, Additional file 1:
    # dC_tumour/dt = K1 * C_blood(t) - K2 * C_tumour(t).
    d/dt(tumor_tissue) <- kin_tumor * cblood - kout_tumor * tumor_tissue

    # Tumour region-of-interest concentration (%ID/g); the state is already a concentration.
    Ctumor <- tumor_tissue

    Ctumor ~ prop(propSd_Ctumor)
  })
}
