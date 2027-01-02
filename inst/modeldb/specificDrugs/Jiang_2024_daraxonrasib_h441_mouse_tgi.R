Jiang_2024_daraxonrasib_h441_mouse_tgi <- function() {
  description <- paste(
    "Preclinical (mouse; NCI-H441 KRAS G12V NSCLC xenograft).",
    "PK / tumour growth inhibition (TGI) model for the RAS(ON) multi-selective",
    "inhibitor daraxonrasib (RMC-6236) after once-daily oral dosing",
    "(Jiang 2024, Supplementary Methods 'Mouse PK-Efficacy Model').",
    "One-compartment whole-blood PK with first-order absorption and",
    "elimination (apparent CL/F and V/F per kg, from the NCI-H441 PK fit)",
    "drives a Simeoni tumour growth model: exponential-to-linear growth of",
    "proliferating cells (switch psi = 20), a linear kill term k2 * C on the",
    "whole-blood concentration, and three damaged-cell transit compartments",
    "with rate k1. The drug parameters k2 and k1 are the 10 mg/kg estimates the",
    "authors carried into the translational analysis; the tumour-stasis",
    "threshold concentration is CT = lambda0 / k2. The measured initial tumour",
    "volume (TUM_VOL) initialises the proliferating compartment. Typical-value",
    "model fitted in Phoenix WinNonlin to mean tumour volumes; no",
    "between-animal variability or residual error reported."
  )
  reference <- paste(
    "Jiang J, Jiang L, Maldonato BJ, Wang Y, Holderfield M, Aronchik I, et al.",
    "Translational and therapeutic evaluation of RAS-GTP inhibition by RMC-6236",
    "in RAS-driven cancers. Cancer Discov. 2024;14(6):994-1017.",
    "doi:10.1158/2159-8290.CD-24-0027.",
    "Equations from the Supplementary Methods ('PK/PD/Efficacy Modeling');",
    "parameter estimates from the Supplementary Table workbook",
    "'Modeling Parameter Estimates' / 'PKPDTGI Model Estimates'.",
    "Tumour growth model from Simeoni M, et al. Cancer Res. 2004;64(3):1094-1101.",
    "doi:10.1158/0008-5472.CAN-03-2524.",
    "Correction: Cancer Discov. 2025 (PMC12498095; Fig. 3A labels and cell-panel",
    "assay text only, no change to the model)."
  )
  vignette <- "Jiang_2024_daraxonrasib"
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "nmol/L (whole blood); tumour volume in mm^3"
  )

  covariateData <- list(
    TUM_VOL = list(
      description = "Measured tumour volume at the start of treatment (initial condition of the proliferating compartment)",
      units = "mm^3",
      type = "continuous",
      reference_category = NULL,
      notes = "Supplementary Methods: 'W0, which was set to the observed initial tumor volume', dosed as X1 at t = 0. The deposited NCI-H441 dataset gives group-mean initial volumes of 155.3-155.4 mm^3.",
      source_name = "W0"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "daraxonrasib",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "daraxonrasib",
      units = "mg/kg",
      specimen = "whole blood",
      verified = TRUE
    ),
    cycling_cells = list(
      analyte = "proliferating tumour cells (X1)",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells1 = list(
      analyte = "drug-damaged tumour cells, stage 1 (X2)",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells2 = list(
      analyte = "drug-damaged tumour cells, stage 2 (X3)",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells3 = list(
      analyte = "drug-damaged tumour cells, stage 3 (X4)",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (female immunodeficient, NCI-H441 subcutaneous xenograft)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    sex_female_pct = 100,
    disease_state = "subcutaneous NCI-H441 (KRAS G12V/WT, NSCLC) cell-line-derived xenograft",
    dose_range = "vehicle, 1, 5, 10 and 25 mg/kg oral once daily for 28 days",
    regions = "preclinical (Revolution Medicines and contract research facilities)",
    notes = paste(
      "Group-mean tumour volumes from a 28-day efficacy study were fitted;",
      "lambda0 and lambda1 were estimated from the vehicle group and fixed.",
      "k2 and k1 were estimated separately per dose level and decreased with",
      "dose (5 mg/kg: k2 = 6.87e-5, k1 = 47.0; 25 mg/kg: k2 = 2.37e-5, k1 = 3.09);",
      "the 10 mg/kg estimates are packaged because the authors used them for",
      "translation, that dose not saturating cell killing."
    )
  )

  ini({
    lka <- fixed(log(0.64831638)); label("First-order absorption rate constant Ka (1/h)") # Supplementary Table, NCI-H441 PKPD: Ka = 0.6483 1/h; PK fitted first, then held for the efficacy fit
    lvc <- fixed(log(10.199248)); label("Apparent volume of distribution V/F per kg; the table prints L (L/kg)") # Supplementary Table, NCI-H441 PKPD: V/F = 10.20
    lcl <- fixed(log(2.9107614)); label("Apparent clearance CL/F per kg; the table prints L/h (L/h/kg)") # Supplementary Table, NCI-H441 PKPD: CL/F = 2.911

    ltumor_exp_growth <- fixed(log(7.1991303e-3)); label("Exponential-phase tumour growth rate lambda0 (1/h)") # Supplementary Table, NCI-H441 PK-Efficacy: lambda0 = 7.199e-3 1/h, Fixed (vehicle fit)
    ltumor_lin_growth <- fixed(log(4.3136272)); label("Linear-phase tumour growth rate lambda1 (mm^3/h)") # Supplementary Table, NCI-H441 PK-Efficacy: lambda1 = 4.314 mm3/h, Fixed (vehicle fit)
    pow_growth_switch <- fixed(20); label("Switch sharpness between exponential and linear growth psi (unitless)") # Supplementary Table, NCI-H441 PK-Efficacy: Psi = 20, Fixed
    ldrug_slope <- log(4.6862601e-5); label("Drug potency k2 on the whole-blood concentration (L/(h*nmol))") # Supplementary Table, NCI-H441 PK-Efficacy: K2 = 4.686e-5, 'Reported for 10 mg/kg level'
    ldamage_transit <- log(6.5116752); label("Damaged-cell transit rate constant k1 (1/h)") # Supplementary Table, NCI-H441 PK-Efficacy: K1 = 6.512 1/h, 10 mg/kg level
  })
  model({
    # Molecular weight of daraxonrasib (g/mol), implied by the deposited
    # modelling dataset: 10 mg/kg = 12315.27 nmol/kg.
    mw <- 812

    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    kel <- cl / vc
    tumorExpGrowth <- exp(ltumor_exp_growth)
    tumorLinGrowth <- exp(ltumor_lin_growth)
    drugSlope <- exp(ldrug_slope)
    damageTransit <- exp(ldamage_transit)

    # Whole-blood concentration C = A1 / V in nmol/L (mg/kg / (L/kg) = mg/L).
    Cc <- central / vc * 1e6 / mw

    tumor_vol <- cycling_cells + damaged_cells1 + damaged_cells2 + damaged_cells3

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    d/dt(cycling_cells) <- tumorExpGrowth * cycling_cells /
      (1 + (tumor_vol * tumorExpGrowth / tumorLinGrowth)^pow_growth_switch)^(1 / pow_growth_switch) -
      drugSlope * Cc * cycling_cells
    d/dt(damaged_cells1) <- drugSlope * Cc * cycling_cells - damageTransit * damaged_cells1
    d/dt(damaged_cells2) <- damageTransit * (damaged_cells1 - damaged_cells2)
    d/dt(damaged_cells3) <- damageTransit * (damaged_cells2 - damaged_cells3)

    # W0 is administered as X1 at t = 0.
    cycling_cells(0) <- TUM_VOL
  })
}
