Nasim_2022_irinotecan_expLinear_sw620_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, SW620 human colorectal adenocarcinoma cell-line-derived xenograft (CDX)).",
    "Exponential-linear tumour growth model (Simeoni 2004 growth law, psi = 20)",
    "fitted by Nasim 2022 as the comparator for its diffusion-limited model:",
    "growth switches from exponential (a0) to linear (a1) once the tumour",
    "volume reaches a1 / a0.",
    "Irinotecan (CPT-11) moves proliferating cells at rate Kkill * w into a",
    "chain of three damaged-cell compartments with transit rate k1 (Simeoni",
    "2004 structure), with w a K-PD exposure that decays mono-exponentially",
    "(alpha = 1.39 1/day, half-life 12 h) after each mg/kg dose.",
    "Time in days, tumour volume in cm^3."
  )
  reference <- paste(
    "Nasim A, Yates J, Derks G, Dunlop C. A spatially resolved mechanistic",
    "growth law for cancer drug development predicting tumor growing",
    "fractions. Cancer Res Commun. 2022;2(8):754-761.",
    "doi:10.1158/2767-9764.CRC-22-0032"
  )
  vignette <- "Nasim_2022_diffusion_limited_tumor_growth"
  units <- list(time = "day", dosing = "mg/kg", concentration = "mg/kg (irinotecan K-PD exposure w)")
  dosing <- "depot_kpd"

  paper_specific_parameters <- c(
    "probitdamage_transit",
    "probitdrug_slope",
    "probittumor_exp_growth",
    "probittumor_lin_growth"
  )

  compartmentData <- list(
    depot_kpd = list(analyte = "irinotecan", units = "mg/kg", specimen = "not applicable", verified = TRUE),
    cycling_cells = list(analyte = "proliferating tumour cells", units = "cm^3", specimen = "tumor", verified = TRUE),
    damaged_cells1 = list(
      analyte = "drug-damaged tumour cells, stage 1",
      units = "cm^3",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells2 = list(
      analyte = "drug-damaged tumour cells, stage 2",
      units = "cm^3",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells3 = list(
      analyte = "drug-damaged tumour cells, stage 3",
      units = "cm^3",
      specimen = "tumor",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (SW620 CDX; strain not reported)",
    n_subjects = 95L,
    n_studies = NA_integer_,
    disease_state = "subcutaneous SW620 human colorectal adenocarcinoma cell-line-derived xenograft (CDX)",
    dose_range = "irinotecan (CPT-11) 50 mg/kg once weekly: days 1, 8 and 15 (protocol 1, 68 mice), days 1, 8, 15 and 22 (protocol 2, 18 mice) or days 4, 11, 18 and 25 (protocol 3, 9 mice)",
    notes = paste(
      "AstraZeneca data (Nasim 2022 Methods, Datasets Used for Model Validation).",
      "Tumour volume from caliper length and width as (pi / 6) * length * width^2.",
      "Fitted in MATLAB 2019a with nlmefitsa (SAEM, linearised likelihood),",
      "probit-transformed parameters and a constant (additive) error model;",
      "population values summarise 10 NLME runs (Table 2 caption)."
    )
  )

  ini({
    # Population values: Table 2 (EL model). nlmefitsa estimated every parameter
    # on the probit scale of a (0, 1) box (Supplementary Information, Numerical
    # implementation), so each typical value is stored as qnorm(value).
    probittumor_exp_growth <- -1.40507; label("Exponential-phase growth rate a0, probit-transformed on (0, 1) (1/day)") # Table 2 EL 'Exponential growth rate (day-1)' = 0.08; qnorm(0.08)
    probittumor_lin_growth <- -0.49585; label("Linear-phase growth rate a1, probit-transformed on (0, 1) (cm^3/day)") # Table 2 EL 'Linear growth rate (day-1)' = 0.31; qnorm(0.31)
    probitdamage_transit <- 0.841621; label("Transit rate k1 of drug-damaged cells, probit-transformed on (0, 30) (1/day)") # Table 2 EL 'Transient death rate (day-1)', fitted as k = k1/30 = 24; qnorm(24/30)
    probitdrug_slope <- -3.03567; label("Irinotecan potency Kkill on proliferating cells, probit-transformed on (0, 1) (kg/(mg*day))") # Table 2 EL 'Drug potency (kg mg-1 day-1)' = 0.0012; qnorm(0.0012)
    probitrbase_tumor <- -0.553385; label("Initial tumour volume V0, probit-transformed on (0, 1) (cm^3)") # Table 2 EL 'Initial volume (cm3)' = 0.29; qnorm(0.29)
    lkel <- fixed(log(1.39)); label("Irinotecan exposure decay rate alpha (1/day)") # Methods: alpha = 1.39 day-1 (irinotecan half-life 12 h), not estimated
    psi <- fixed(20); label("Sharpness of the exponential-to-linear switch psi (unitless)") # Table 2 footnote b: psi = 20 as fixed parameter
    addSd_tumor_vol <- 0.142; label("Additive residual error on tumour volume (cm^3)") # Table 2 EL rmse = 0.142 (MATLAB constant error model)

    # IIV: the source reports the SD of the individual parameters on the natural
    # scale. Each variance below is the probit-scale variance of a normal eta
    # whose back-transformed individual values have that SD around the
    # reported population value (median); derivation in the vignette.
    etaprobittumor_exp_growth ~ 1.716 # derived: probit-scale variance whose natural-scale SD equals the Table 2 EL iiv SD 0.25
    etaprobittumor_lin_growth ~ 0.02946 # derived: probit-scale variance whose natural-scale SD equals the Table 2 EL iiv SD 0.06
    etaprobitdamage_transit ~ 0.6111 # derived: probit-scale variance whose natural-scale SD equals the Table 2 EL iiv SD 6.2
    etaprobitdrug_slope ~ 0.009013 # derived: probit-scale variance whose natural-scale SD equals the Table 2 EL iiv SD 0.0004
    etaprobitrbase_tumor ~ 0.157 # derived: probit-scale variance whose natural-scale SD equals the Table 2 EL iiv SD 0.13
  })

  model({
    tumorExpGrowth <- probitInv(probittumor_exp_growth + etaprobittumor_exp_growth)
    tumorLinGrowth <- probitInv(probittumor_lin_growth + etaprobittumor_lin_growth)
    damageTransit <- probitInv(probitdamage_transit + etaprobitdamage_transit, 0, 30)
    drugSlope <- probitInv(probitdrug_slope + etaprobitdrug_slope)
    rbase_tumor <- probitInv(probitrbase_tumor + etaprobitrbase_tumor)
    kel <- exp(lkel)

    # Irinotecan K-PD exposure w(t): each dose (mg/kg) decays at alpha.
    d/dt(depot_kpd) <- -kel * depot_kpd

    # Exponential-linear growth of proliferating cells (Table 1) with the
    # Simeoni 2004 damaged-cell transit chain for the drug effect.
    cycling_cells(0) <- rbase_tumor
    tumor_vol <- cycling_cells + damaged_cells1 + damaged_cells2 + damaged_cells3
    kill <- drugSlope * depot_kpd
    d/dt(cycling_cells) <- tumorExpGrowth * cycling_cells / (1 + (tumorExpGrowth / tumorLinGrowth * tumor_vol)^psi)^(1 / psi) - kill * cycling_cells
    d/dt(damaged_cells1) <- kill * cycling_cells - damageTransit * damaged_cells1
    d/dt(damaged_cells2) <- damageTransit * (damaged_cells1 - damaged_cells2)
    d/dt(damaged_cells3) <- damageTransit * (damaged_cells2 - damaged_cells3)

    tumor_vol ~ add(addSd_tumor_vol)
  })
}
