Sullivan_2025_isoflupredone_horse <- function() {
  description <- paste(
    "Veterinary (Thoroughbred horse). One-compartment population PK model with",
    "first-order absorption for isoflupredone in plasma after a single 20 mg",
    "intramuscular dose of isoflupredone acetate (compounded formulation, cervical",
    "serratus ventralis muscle) to 12 healthy exercised Thoroughbred horses,",
    "fitted in Phoenix NLME (FOCE-ELS). The apparent volume V/F and apparent",
    "clearance CL/F are reported per kilogram of body weight, so both scale",
    "linearly with WT (exponent 1); Ka is not weight-normalized. Between-subject",
    "variability is exponential on Ka, V/F and CL/F (diagonal omega) and the",
    "residual error is multiplicative (proportional). No covariate model was",
    "developed. Doses are entered as mg of isoflupredone ACETATE (the paper's",
    "dose basis; the final-model AUC matches the NCA AUC only on that basis) and",
    "Cc is isoflupredone in ng/mL."
  )
  reference <- paste(
    "Sullivan J, Blea J, Morales CJ, McKemie DS, Kass PH, Knych HK. (2025).",
    "Characterization of intramuscular isoflupredone acetate in horses:",
    "pharmacokinetics and effects on anti-inflammatory mediators and plasma",
    "electrolytes. BMC Veterinary Research 21:685.",
    "doi:10.1186/s12917-025-05135-7.",
    sep = " "
  )
  vignette <- "Sullivan_2025_isoflupredone_horse"

  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL"
  )
  dosing <- "depot"

  compartmentData <- list(
    depot = list(analyte = "isoflupredone acetate", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "isoflupredone", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Body weight recorded immediately before dosing (Methods, Drug administration). Sullivan",
        "2025 Table 3 reports V/F in L/kg and CL/F in mL/min/kg, so WT enters as a linear multiplier",
        "(exponent 1) on vc and cl; this per-kilogram normalization is the base model, not an",
        "estimated covariate effect. Ka (1/h) is not weight-normalized. Study horses weighed",
        "556.5 +/- 58.4 kg (mean +/- SD).",
        sep = " "
      ),
      source_name = "body weight (Methods, Animals and Drug administration)"
    )
  )

  population <- list(
    species = "horse (Thoroughbred)",
    n_subjects = 12L,
    n_studies = 1L,
    age_range = "4-7 years",
    weight_range = "556.5 +/- 58.4 kg (mean +/- SD)",
    sex_female_pct = 33.3,
    disease_state = "healthy, exercised research herd (University of California, Davis)",
    dose_range = "single 20 mg isoflupredone acetate IM (compounded 2 mg/mL; assayed 1.99 mg/mL)",
    sampling = paste(
      "Plasma at 0, 5, 10, 15, 30 and 45 min and 1, 2, 3, 4, 5, 6, 8, 12, 18, 24, 30, 36, 48, 60,",
      "72, 96 and 120 h, then days 7, 8, 9, 10 and 13 (to 312 h). LC-MS/MS; plasma LOQ",
      "0.01 ng/mL, LOD 0.005 ng/mL.",
      sep = " "
    ),
    regions = "United States (University of California, Davis)",
    notes = paste(
      "8 geldings and 4 mares. Cortisol, eicosanoid (ex vivo LPS / calcium-ionophore whole-blood",
      "stimulation), plasma electrolyte and urinary fractional-excretion endpoints were analysed",
      "by mixed-effects ANOVA against baseline only; no PD model was fitted, so none is packaged.",
      "Urine isoflupredone concentrations (Table 4) were not modelled.",
      sep = " "
    )
  )

  ini({
    # Sullivan 2025 Table 3 ('Model typical values (tv) for Isoflupredone').
    # The CV(%) column of Table 3 is the precision (RSE) of each estimate.
    lka <- log(8.34); label("First-order IM absorption rate constant Ka (1/h)")                     # Table 3: tvKa = 8.34 1/h (CV 22.7%)
    lvc <- log(27.9); label("Weight-normalized apparent volume of distribution V/F (L/kg)")       # Table 3: tvV/F = 27.9 L/kg (CV 10.2%)
    # Table 3 tvCl/F = 10.1 mL/min/kg; 10.1 * 60 / 1000 = 0.606 L/h/kg.
    # Cross-check: Ke = 0.606 / 27.9 = 0.0217 1/h (Table 3 Ke = 0.022) and
    # log(2) / 0.0217 = 31.9 h (Table 3 HL Ke = 32.0 h).
    lcl <- log(0.606); label("Weight-normalized apparent clearance CL/F (L/h/kg)")                # Table 3: tvCl/F = 10.1 mL/min/kg (CV 6.17%), converted to L/h/kg

    # Between-subject variability: Table 3 'Between subject variability' rows,
    # Phoenix NLME omega diagonal (variances of the exponential etas). The
    # variance reading reproduces Figure 2 (P50 and P99 detection times of
    # 118 h and 226 h); the SD reading does not. See the vignette.
    etalka ~ 0.596 # Table 3 BSV Ka = 0.596 (CV 90.3%)
    etalvc ~ 0.123 # Table 3 BSV V = 0.123 (CV 36.2%)
    etalcl ~ 0.049 # Table 3 BSV Cl = 0.049 (CV 22.3%)

    # Results: 'a one-compartment population model with a multiplicative
    # residual error structure gave the best fit'; Phoenix C*(1 + eps).
    propSd <- 0.187; label("Proportional residual error (fraction)")                             # Table 3: stdev0 = 0.187 (CV 10.1%)
  })

  model({
    # Per-kilogram volume and clearance scale linearly with body weight.
    ka <- exp(lka + etalka)
    vc <- exp(lvc + etalvc) * WT
    cl <- exp(lcl + etalcl) * WT

    kel <- cl / vc

    # IM depot (dose in mg of isoflupredone acetate) -> central plasma.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # mg/L -> ng/mL
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
