Nasim_2022_expLinear_brca_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, breast carcinoma patient-derived xenograft (PDX)).",
    "Exponential-linear tumour growth model (Simeoni 2004 growth law, psi = 20)",
    "fitted by Nasim 2022 as the comparator for its diffusion-limited model:",
    "growth switches from exponential (a0) to linear (a1) once the tumour",
    "volume reaches a1 / a0.",
    "Fitted to untreated (control) tumours, so it has no drug effect.",
    "Time in days, tumour volume in cm^3."
  )
  reference <- paste(
    "Nasim A, Yates J, Derks G, Dunlop C. A spatially resolved mechanistic",
    "growth law for cancer drug development predicting tumor growing",
    "fractions. Cancer Res Commun. 2022;2(8):754-761.",
    "doi:10.1158/2767-9764.CRC-22-0032"
  )
  vignette <- "Nasim_2022_diffusion_limited_tumor_growth"
  units <- list(time = "day", dosing = "not applicable (untreated)", concentration = "not applicable (untreated)")
  dosing <- character(0)

  paper_specific_parameters <- c(
    "probittumor_exp_growth",
    "probittumor_lin_growth"
  )

  compartmentData <- list(
    tumor_vol = list(analyte = "tumour volume", units = "cm^3", specimen = "tumor", verified = TRUE)
  )

  population <- list(
    species = "mouse (BRCA PDX; strain not reported)",
    n_subjects = 39L,
    n_studies = NA_integer_,
    disease_state = "subcutaneous breast carcinoma patient-derived xenograft (PDX)",
    dose_range = "untreated (control) tumours",
    notes = paste(
      "Novartis PDX encyclopedia (Gao 2015) data (Nasim 2022 Methods, Datasets Used for Model Validation).",
      "Tumour volume from caliper length and width as (pi / 6) * length * width^2.",
      "Fitted in MATLAB 2019a with nlmefitsa (SAEM, linearised likelihood),",
      "probit-transformed parameters and a constant (additive) error model;",
      "population values summarise 10 NLME runs (Supplementary Table S.4 caption)."
    )
  )

  ini({
    # Population values: Supplementary Table S.4 (EL model). nlmefitsa estimated every parameter
    # on the probit scale of a (0, 1) box (Supplementary Information, Numerical
    # implementation), so each typical value is stored as qnorm(value).
    probittumor_exp_growth <- -1.61644; label("Exponential-phase growth rate a0, probit-transformed on (0, 1) (1/day)") # Supplementary Table S.4 EL 'Exponential growth rate (day-1)' = 0.053; qnorm(0.053)
    probittumor_lin_growth <- -0.903991; label("Linear-phase growth rate a1, probit-transformed on (0, 1) (cm^3/day)") # Supplementary Table S.4 EL 'Linear growth rate (day-1)' = 0.183; qnorm(0.183)
    probitrbase_tumor <- -0.687131; label("Initial tumour volume V0, probit-transformed on (0, 1) (cm^3)") # Supplementary Table S.4 EL 'Initial volume (cm3)' = 0.246; qnorm(0.246)
    psi <- fixed(20); label("Sharpness of the exponential-to-linear switch psi (unitless)") # Table 1 footnote c: psi = 20, fixed (the EL rows of the Supplementary Tables list three fitted parameters)
    addSd_tumor_vol <- 0.049; label("Additive residual error on tumour volume (cm^3)") # Supplementary Table S.4 EL rmse = 0.049 (MATLAB constant error model)

    # IIV: the source reports the SD of the individual parameters on the natural
    # scale. Each variance below is the probit-scale variance of a normal eta
    # whose back-transformed individual values have that SD around the
    # reported population value (median); derivation in the vignette.
    # No IIV on the following parameter(s): the reported iiv SD exceeds the
    # largest SD any parameter bounded on (0, 1) can have, sqrt(v * (1 - v)),
    # so it cannot be the SD of probit-normal individual values and no
    # probit-scale variance reproduces it:
    #   tumorExpGrowth: Supplementary Table S.4 iiv SD 0.562 vs maximum 0.224.
    #   tumorLinGrowth: Supplementary Table S.4 iiv SD 3.153 vs maximum 0.3867.
    etaprobitrbase_tumor ~ 0.02964 # derived: probit-scale variance whose natural-scale SD equals the Supplementary Table S.4 EL iiv SD 0.054
  })

  model({
    tumorExpGrowth <- probitInv(probittumor_exp_growth)
    tumorLinGrowth <- probitInv(probittumor_lin_growth)
    rbase_tumor <- probitInv(probitrbase_tumor + etaprobitrbase_tumor)

    # Exponential-linear growth law (Table 1): dV/dt = a0 V / (1 + (a0 V / a1)^psi)^(1/psi)
    tumor_vol(0) <- rbase_tumor
    d/dt(tumor_vol) <- tumorExpGrowth * tumor_vol / (1 + (tumorExpGrowth / tumorLinGrowth * tumor_vol)^psi)^(1 / psi)

    tumor_vol ~ add(addSd_tumor_vol)
  })
}
