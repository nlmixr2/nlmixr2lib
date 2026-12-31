Terranova_2013_drugC2_irinotecan_mouse <- function() {
  description <- paste(
    "Preclinical (mouse; subcutaneous HT29 human colon adenocarcinoma xenograft, Terranova 2013 Experiment c).",
    "Two-drug tumor-growth-inhibition model for Drug C2 (a polo-like kinase inhibitor coded by the authors; no INN disclosed) combined with irinotecan (CPT-11):",
    "the mouse PK models of both drugs (two-compartment first-order oral absorption for Drug C2, two-compartment IV bolus for irinotecan; held at their single-agent",
    "estimates) drive a Simeoni exponential-then-linear tumor-growth model with a four-by-four",
    "grid of damaged-cell transit compartments, one axis per drug, plus an interaction term",
    "gamma * Ca * Cb that moves proliferating cells directly into the doubly damaged state",
    "(gamma > 0 synergy, gamma < 0 antagonism). Typical-value fit to mean tumor weight with",
    "no between-animal variability."
  )
  reference <- paste(
    "Terranova N, Germani M, Del Bene F, Magni P. A predictive pharmacokinetic-pharmacodynamic",
    "model of tumor growth kinetics in xenograft mice after administration of anticancer agents",
    "given in combination. Cancer Chemother Pharmacol. 2013;72(2):471-482.",
    "doi:10.1007/s00280-013-2208-8. PK parameters from Supplementary Table 1; tumor and",
    "single-agent drug parameters from Supplementary Table 2; interaction parameter from the",
    "Results; equations from Equations 1-3 and Figure 1 (right panel). Growth model from",
    "Simeoni M, et al. Cancer Res. 2004;64(3):1094-1101. doi:10.1158/0008-5472.CAN-03-2524."
  )
  vignette <- "Terranova_2013_combination_tgi"
  dosing <- c("depot_drugc2", "central_irinotecan")

  units <- list(
    time = "day",
    dosing = "umol/kg (Drug C2 into depot_drugc2, irinotecan into central_irinotecan)",
    concentration = "uM"
  )

  covariateData <- list()

  # Terranova 2013 Equation 2 grid: damaged_cells_a<i>_b<j> is paper state x_ij, a
  # tumor cell that has progressed i stages along the Drug C2 (drug a) chain and j
  # stages along the irinotecan (drug b) chain; x_00 is cycling_cells.
  paper_specific_compartments <- c(
    "damaged_cells_a0_b1",
    "damaged_cells_a0_b2",
    "damaged_cells_a0_b3",
    "damaged_cells_a1_b0",
    "damaged_cells_a1_b1",
    "damaged_cells_a1_b2",
    "damaged_cells_a1_b3",
    "damaged_cells_a2_b0",
    "damaged_cells_a2_b1",
    "damaged_cells_a2_b2",
    "damaged_cells_a2_b3",
    "damaged_cells_a3_b0",
    "damaged_cells_a3_b1",
    "damaged_cells_a3_b2",
    "damaged_cells_a3_b3"
  )

  compartmentData <- list(
    depot_drugc2 = list(analyte = "Drug C2", units = "umol/kg", specimen = "administration site", verified = TRUE),
    central_drugc2 = list(analyte = "Drug C2", units = "umol/kg", specimen = "plasma", verified = TRUE),
    peripheral1_drugc2 = list(analyte = "Drug C2", units = "umol/kg", specimen = "tissue", verified = TRUE),
    central_irinotecan = list(analyte = "Irinotecan", units = "umol/kg", specimen = "plasma", verified = TRUE),
    peripheral1_irinotecan = list(analyte = "Irinotecan", units = "umol/kg", specimen = "tissue", verified = TRUE),
    cycling_cells = list(analyte = "proliferating tumor cells", units = "g", specimen = "tumor", verified = TRUE),
    damaged_cells_a0_b1 = list(analyte = "drug-damaged tumor cells", units = "g", specimen = "tumor", verified = TRUE),
    damaged_cells_a0_b2 = list(analyte = "drug-damaged tumor cells", units = "g", specimen = "tumor", verified = TRUE),
    damaged_cells_a0_b3 = list(analyte = "drug-damaged tumor cells", units = "g", specimen = "tumor", verified = TRUE),
    damaged_cells_a1_b0 = list(analyte = "drug-damaged tumor cells", units = "g", specimen = "tumor", verified = TRUE),
    damaged_cells_a1_b1 = list(analyte = "drug-damaged tumor cells", units = "g", specimen = "tumor", verified = TRUE),
    damaged_cells_a1_b2 = list(analyte = "drug-damaged tumor cells", units = "g", specimen = "tumor", verified = TRUE),
    damaged_cells_a1_b3 = list(analyte = "drug-damaged tumor cells", units = "g", specimen = "tumor", verified = TRUE),
    damaged_cells_a2_b0 = list(analyte = "drug-damaged tumor cells", units = "g", specimen = "tumor", verified = TRUE),
    damaged_cells_a2_b1 = list(analyte = "drug-damaged tumor cells", units = "g", specimen = "tumor", verified = TRUE),
    damaged_cells_a2_b2 = list(analyte = "drug-damaged tumor cells", units = "g", specimen = "tumor", verified = TRUE),
    damaged_cells_a2_b3 = list(analyte = "drug-damaged tumor cells", units = "g", specimen = "tumor", verified = TRUE),
    damaged_cells_a3_b0 = list(analyte = "drug-damaged tumor cells", units = "g", specimen = "tumor", verified = TRUE),
    damaged_cells_a3_b1 = list(analyte = "drug-damaged tumor cells", units = "g", specimen = "tumor", verified = TRUE),
    damaged_cells_a3_b2 = list(analyte = "drug-damaged tumor cells", units = "g", specimen = "tumor", verified = TRUE),
    damaged_cells_a3_b3 = list(analyte = "drug-damaged tumor cells", units = "g", specimen = "tumor", verified = TRUE)
  )

  population <- list(
    species = "mouse (athymic nude-nu bearing HT29 xenografts)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = "5 weeks at purchase",
    weight_range = "25-35 g",
    sex_female_pct = 0,
    disease_state = "subcutaneous HT29 human colon adenocarcinoma xenograft, randomized at a palpable tumor of about 100-300 mm^3",
    dose_range = "Drug C2 45 mg/kg (84.5 umol/kg, arm c1) or 60 mg/kg (113 umol/kg, arm c2, predicted) orally on days 10, 11, 12, 14, 15 and 16; irinotecan 45 mg/kg (72.9 umol/kg) IV on days 9, 13 and 17 (Table 1)",
    regions = "preclinical (Nerviano Medical Sciences, Italy)",
    notes = paste(
      "Terranova 2013 Experiment c: male Balb athymic nude-nu mice, 5 weeks old, 25-35 g.",
      "Control, two single-agent and the combination arms, usually eight animals per",
      "group (exact counts not reported). Time zero is tumor implantation; tumor weight",
      "was computed from caliper length and width as length * width^2 / 2 at unit density.",
      "The seven tumor and single-agent parameters were estimated in Rocchetti 2009 (Experiment 2) from the control and single-agent arms;",
      "the interaction parameter was then estimated on the combination arm with them held",
      "at those values, by weighted least squares on the arm means."
    )
  )

  ini({
    # --- Drug C2 mouse PK: Supplementary Table 1 (held at the single-agent estimates) ---
    # Table 1 reports no bioavailability for the oral drug, so V1 is read as the
    # apparent volume V/F (bioavailability 1 in the simulation; see the vignette).
    lvc_drugc2 <- fixed(log(2.13)); label("Drug C2 central volume of distribution (L/kg)") # Supplementary Table 1 'Drug C2': V1 = 2.13 l/kg
    lkel_drugc2 <- fixed(log(49.2)); label("Drug C2 elimination rate constant from the central compartment (1/day)") # Supplementary Table 1 'Drug C2': K10 = 49.2 1/day
    lk12_drugc2 <- fixed(log(141)); label("Drug C2 central-to-peripheral rate constant (1/day)") # Supplementary Table 1 'Drug C2': K12 = 141 1/day
    lk21_drugc2 <- fixed(log(10.4)); label("Drug C2 peripheral-to-central rate constant (1/day)") # Supplementary Table 1 'Drug C2': K21 = 10.4 1/day
    lka_drugc2 <- fixed(log(18.8)); label("Drug C2 first-order oral absorption rate constant (1/day)") # Supplementary Table 1 'Drug C2': K01 = 18.8 1/day

    # --- Irinotecan mouse PK: Supplementary Table 1 (held at the single-agent estimates) ---
    lvc_irinotecan <- fixed(log(4.85)); label("Irinotecan central volume of distribution (L/kg)") # Supplementary Table 1 'Irinotecan': V1 = 4.85 l/kg
    lkel_irinotecan <- fixed(log(13.3)); label("Irinotecan elimination rate constant from the central compartment (1/day)") # Supplementary Table 1 'Irinotecan': K10 = 13.3 1/day
    lk12_irinotecan <- fixed(log(0.275)); label("Irinotecan central-to-peripheral rate constant (1/day)") # Supplementary Table 1 'Irinotecan': K12 = 0.275 1/day
    lk21_irinotecan <- fixed(log(1.48)); label("Irinotecan peripheral-to-central rate constant (1/day)") # Supplementary Table 1 'Irinotecan': K21 = 1.48 1/day

    # --- Tumor growth and single-agent effects: Supplementary Table 2, Experiment c ---
    ltumor_exp_growth <- log(0.0880); label("Exponential-phase tumor growth rate lambda0 (1/day)") # Supplementary Table 2 Experiment c: lambda0 = 0.0880 1/day
    # Supplementary Table 2 prints 0.472 g/day; Figure 3 (left panel) shows the control
    # growing linearly at about 0.045 g/day to 2.9 g by day 70, which 0.0472 reproduces
    # and 0.472 does not (about 40 g by day 70). See the vignette.
    ltumor_lin_growth <- log(0.0472); label("Linear-phase tumor growth rate lambda1 (g/day)") # Supplementary Table 2 Experiment c: lambda1 = 0.472 g/day as printed, read as 0.0472
    # Terranova 2013 keeps the Simeoni 2004 growth equation (Methods, Pharmacodynamic
    # model) without printing psi; Simeoni 2004 sets psi = 20 for a sharp switch.
    pow_growth_switch <- fixed(20); label("Exponential-to-linear growth switch sharpness psi (unitless)") # Simeoni 2004: psi = 20 (not printed in Terranova 2013)
    lrbase_tumor <- log(0.0891); label("Tumor weight at implantation w0 (g)") # Supplementary Table 2 Experiment c: w0 = 0.0891 g
    ldamage_transit_drugc2 <- log(2.63); label("Drug C2 damaged-cell transit rate constant k1a (1/day)") # Supplementary Table 2 Experiment c: k1A = 2.63 1/day
    ldrug_slope_drugc2 <- log(0.232); label("Drug C2 potency k2a (1/(uM*day))") # Supplementary Table 2 Experiment c: k2A = 0.232 1/(uM*day)
    ldamage_transit_irinotecan <- log(0.490); label("Irinotecan damaged-cell transit rate constant k1b (1/day)") # Supplementary Table 2 Experiment c: k1B = 0.490 1/day
    ldrug_slope_irinotecan <- log(0.408); label("Irinotecan potency k2b (1/(uM*day))") # Supplementary Table 2 Experiment c: k2B = 0.408 1/(uM*day)

    # --- Drug-effect interaction: Results ---
    # The Results print the unit as uM^-2 day^-2; Equation 1 multiplies gamma by
    # Ca * Cb * x00 to give a rate in g/day, so the unit is 1/(uM^2*day). Signed, so
    # it is carried on the linear scale (positive = synergy, negative = antagonism).
    synergy <- 3.45; label("Drug-effect interaction parameter gamma (1/(uM^2*day))") # Results, arm c1: gamma = 3.45 (CV 11%)

    # Weighted least squares with weights 1/y^2 (Methods, Data analysis), i.e. a
    # proportional error whose magnitude is not reported; held at zero.
    propSd <- fixed(0); label("Proportional residual error on tumor weight (fraction)")
  })

  model({
    # --- PK (Supplementary Table 1 micro-constants); doses in umol/kg over V1 in L/kg give uM ---
    vc_drugc2 <- exp(lvc_drugc2)
    kel_drugc2 <- exp(lkel_drugc2)
    k12_drugc2 <- exp(lk12_drugc2)
    k21_drugc2 <- exp(lk21_drugc2)
    ka_drugc2 <- exp(lka_drugc2)
    d/dt(depot_drugc2) <- -ka_drugc2 * depot_drugc2
    d/dt(central_drugc2) <- ka_drugc2 * depot_drugc2 - (kel_drugc2 + k12_drugc2) * central_drugc2 + k21_drugc2 * peripheral1_drugc2
    d/dt(peripheral1_drugc2) <- k12_drugc2 * central_drugc2 - k21_drugc2 * peripheral1_drugc2
    Cc_drugc2 <- central_drugc2 / vc_drugc2

    vc_irinotecan <- exp(lvc_irinotecan)
    kel_irinotecan <- exp(lkel_irinotecan)
    k12_irinotecan <- exp(lk12_irinotecan)
    k21_irinotecan <- exp(lk21_irinotecan)
    d/dt(central_irinotecan) <- -(kel_irinotecan + k12_irinotecan) * central_irinotecan + k21_irinotecan * peripheral1_irinotecan
    d/dt(peripheral1_irinotecan) <- k12_irinotecan * central_irinotecan - k21_irinotecan * peripheral1_irinotecan
    Cc_irinotecan <- central_irinotecan / vc_irinotecan

    # --- Tumor growth inhibition (Terranova 2013 Equations 1-3, Figure 1 right panel) ---
    tumorExpGrowth <- exp(ltumor_exp_growth)
    tumorLinGrowth <- exp(ltumor_lin_growth)
    rbase_tumor <- exp(lrbase_tumor)
    damageTransit_drugc2 <- exp(ldamage_transit_drugc2)
    drugSlope_drugc2 <- exp(ldrug_slope_drugc2)
    damageTransit_irinotecan <- exp(ldamage_transit_irinotecan)
    drugSlope_irinotecan <- exp(ldrug_slope_irinotecan)

    killRate_drugc2 <- drugSlope_drugc2 * Cc_drugc2
    killRate_irinotecan <- drugSlope_irinotecan * Cc_irinotecan
    killRate_interaction <- synergy * Cc_drugc2 * Cc_irinotecan

    # Equation 3: total tumor weight w(t) is the sum of all 16 states.
    tumor_size <- cycling_cells +
      damaged_cells_a0_b1 +
      damaged_cells_a0_b2 +
      damaged_cells_a0_b3 +
      damaged_cells_a1_b0 +
      damaged_cells_a1_b1 +
      damaged_cells_a1_b2 +
      damaged_cells_a1_b3 +
      damaged_cells_a2_b0 +
      damaged_cells_a2_b1 +
      damaged_cells_a2_b2 +
      damaged_cells_a2_b3 +
      damaged_cells_a3_b0 +
      damaged_cells_a3_b1 +
      damaged_cells_a3_b2 +
      damaged_cells_a3_b3

    # Simeoni growth f_p(w) acting on the proliferating cells.
    growth <- tumorExpGrowth * cycling_cells / (1 + (tumorExpGrowth / tumorLinGrowth * tumor_size)^pow_growth_switch)^(1 / pow_growth_switch)

    # Equation 1; the interaction flux v_11 = gamma * Ca * Cb * x00 leaves x00 and enters x11.
    d/dt(cycling_cells) <- growth - (killRate_drugc2 + killRate_irinotecan + killRate_interaction) * cycling_cells
    # Equation 2 with the flows of Figure 1 (right panel): a damaged cell hit by the
    # other drug leaves its state, so every off-origin state loses k2 * C of the drug
    # it has not yet been damaged by (see the vignette for this reading).
    d/dt(damaged_cells_a0_b1) <- killRate_irinotecan * cycling_cells - (killRate_drugc2 + damageTransit_irinotecan) * damaged_cells_a0_b1
    d/dt(damaged_cells_a0_b2) <- damageTransit_irinotecan * damaged_cells_a0_b1 - (killRate_drugc2 + damageTransit_irinotecan) * damaged_cells_a0_b2
    d/dt(damaged_cells_a0_b3) <- damageTransit_irinotecan * damaged_cells_a0_b2 - (killRate_drugc2 + damageTransit_irinotecan) * damaged_cells_a0_b3
    d/dt(damaged_cells_a1_b0) <- killRate_drugc2 * cycling_cells - (damageTransit_drugc2 + killRate_irinotecan) * damaged_cells_a1_b0
    d/dt(damaged_cells_a1_b1) <- killRate_drugc2 * damaged_cells_a0_b1 + killRate_irinotecan * damaged_cells_a1_b0 + killRate_interaction * cycling_cells - (damageTransit_drugc2 + damageTransit_irinotecan) * damaged_cells_a1_b1
    d/dt(damaged_cells_a1_b2) <- killRate_drugc2 * damaged_cells_a0_b2 + damageTransit_irinotecan * damaged_cells_a1_b1 - (damageTransit_drugc2 + damageTransit_irinotecan) * damaged_cells_a1_b2
    d/dt(damaged_cells_a1_b3) <- killRate_drugc2 * damaged_cells_a0_b3 + damageTransit_irinotecan * damaged_cells_a1_b2 - (damageTransit_drugc2 + damageTransit_irinotecan) * damaged_cells_a1_b3
    d/dt(damaged_cells_a2_b0) <- damageTransit_drugc2 * damaged_cells_a1_b0 - (damageTransit_drugc2 + killRate_irinotecan) * damaged_cells_a2_b0
    d/dt(damaged_cells_a2_b1) <- damageTransit_drugc2 * damaged_cells_a1_b1 + killRate_irinotecan * damaged_cells_a2_b0 - (damageTransit_drugc2 + damageTransit_irinotecan) * damaged_cells_a2_b1
    d/dt(damaged_cells_a2_b2) <- damageTransit_drugc2 * damaged_cells_a1_b2 + damageTransit_irinotecan * damaged_cells_a2_b1 - (damageTransit_drugc2 + damageTransit_irinotecan) * damaged_cells_a2_b2
    d/dt(damaged_cells_a2_b3) <- damageTransit_drugc2 * damaged_cells_a1_b3 + damageTransit_irinotecan * damaged_cells_a2_b2 - (damageTransit_drugc2 + damageTransit_irinotecan) * damaged_cells_a2_b3
    d/dt(damaged_cells_a3_b0) <- damageTransit_drugc2 * damaged_cells_a2_b0 - (damageTransit_drugc2 + killRate_irinotecan) * damaged_cells_a3_b0
    d/dt(damaged_cells_a3_b1) <- damageTransit_drugc2 * damaged_cells_a2_b1 + killRate_irinotecan * damaged_cells_a3_b0 - (damageTransit_drugc2 + damageTransit_irinotecan) * damaged_cells_a3_b1
    d/dt(damaged_cells_a3_b2) <- damageTransit_drugc2 * damaged_cells_a2_b2 + damageTransit_irinotecan * damaged_cells_a3_b1 - (damageTransit_drugc2 + damageTransit_irinotecan) * damaged_cells_a3_b2
    d/dt(damaged_cells_a3_b3) <- damageTransit_drugc2 * damaged_cells_a2_b3 + damageTransit_irinotecan * damaged_cells_a3_b2 - (damageTransit_drugc2 + damageTransit_irinotecan) * damaged_cells_a3_b3

    cycling_cells(0) <- rbase_tumor

    tumor_size ~ prop(propSd)
  })
}
