oncology_xenograft_simeoni_2004 <- function() {
  description <- "Oncology tumor growth model in xenograft models"
  reference <- "Monica Simeoni, Paolo Magni, Cristiano Cammia, Giuseppe De Nicolao, Valter Croci, Enrico Pesenti, Massimiliano Germani, Italo Poggesi, Maurizio Rocchetti; Predictive Pharmacokinetic-Pharmacodynamic Modeling of Tumor Growth Kinetics in Xenograft Models after Administration of Anticancer Agents. Cancer Res 1 February 2004; 64 (3): 1094–1101. https://doi.org/10.1158/0008-5472.CAN-03-2524"
  depends <- c("Cc", "tumor_vol0")
  units <- list(time = "day", dosing = "dose_unit", concentration = "conc_unit/vol_unit")
  # Values for damageTransit (k1), drugSlope (k2), tumorExpGrowth (lambda0),
  # tumorLinGrowth (lambda1) are from paclitaxel experiment 1 reported in Table
  # 2 from the reference (limits are not from the reference). The values from
  # Table 2 will be estimated on the log scale to ensure positive values.
  # Residual errors are not in the original reference.
  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed by a local model from the
  # model description; units derived from the units block. verified = FALSE
  # means NOT checked against the source paper.
  compartmentData <- list(
    cycling_cells = list(analyte = "tumor cells", units = NA_character_, specimen = "tumor", verified = FALSE),
    damaged_cells1 = list(analyte = "dead tumor cells", units = NA_character_, specimen = "tumor", verified = FALSE),
    damaged_cells2 = list(analyte = "dead tumor cells", units = NA_character_, specimen = "tumor", verified = FALSE),
    damaged_cells3 = list(analyte = "dead tumor cells", units = NA_character_, specimen = "tumor", verified = FALSE)
  )

  ini({
    ldamageTransit <- log(c(0.1, 0.968, 10)) ; label("Transit rate through damage (1/day)")
    ldrugSlope <- log(c(0.00001, 0.000629, 0.1)) ; label("Linear drug effect on cycling cells (1/(day*ng/mL))")
    ltumorExpGrowth <- log(c(0.001, 0.273, 2)) ; label("Tumor exponential growth rate (1/day)")
    ltumorLinGrowth <- log(c(0.01, 0.814, 5)) ; label("Tumor linear growth rate; tumor volume/day (not stated)")
    propSd_tumor_vol <- 0.2 ; label("Proportional residual error (fraction)")
    addSd_tumor_vol <- 30 ; label("Additive residual error; tumor volume (not stated)")
  })
  model({
    damageTransit <- exp(ldamageTransit)
    drugSlope <- exp(ldrugSlope)
    tumorExpGrowth <- exp(ltumorExpGrowth)
    tumorLinGrowth <- exp(ltumorLinGrowth)

    # tumor_vol0 is provided in the data as the initial volume of the tumor.  It
    # can also be estimated.
    cycling_cells(0) <- tumor_vol0
    psi <- 20 # psi is defined in the paper to cause a rapid switch between exponential and linear regimes
    tumor_vol <- cycling_cells + damaged_cells1 + damaged_cells2 + damaged_cells3
    # Cc is provided in the data (or in an appended model) as the drug
    # concentration.  Units for Cc will be apply to k2.
    drugEffectCyclingCells <- drugSlope*Cc
    d/dt(cycling_cells) <- tumorExpGrowth*cycling_cells/(1 + (tumorExpGrowth/tumorLinGrowth * tumor_vol)^psi)^(1/psi) - drugEffectCyclingCells*cycling_cells
    d/dt(damaged_cells1) <- drugEffectCyclingCells*cycling_cells - damageTransit*damaged_cells1
    d/dt(damaged_cells2) <- damageTransit*(damaged_cells1 - damaged_cells2)
    d/dt(damaged_cells3) <- damageTransit*(damaged_cells2 - damaged_cells3)
    tumor_vol ~ prop(propSd_tumor_vol) + add(addSd_tumor_vol)
  })
}

attr(
  oncology_xenograft_simeoni_2004,
  "message"
) <- "You can modify the number of damaged cell compartments in the model using the function updateOncologyXenograftSimeoni2004(model, ncmt)"
oncology_xenograft_simeoni_2004
