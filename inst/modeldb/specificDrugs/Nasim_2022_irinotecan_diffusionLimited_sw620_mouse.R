Nasim_2022_irinotecan_diffusionLimited_sw620_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, SW620 human colorectal adenocarcinoma cell-line-derived xenograft (CDX)).",
    "Diffusion-limited (necrotic-core) tumour growth model of Nasim 2022:",
    "a spherical tumour grows exponentially at kp - kd until it reaches the",
    "critical volume V* = 4/3 * pi * R*^3, after which nutrient diffusion",
    "limits proliferation to an outer rim whose volume fraction (growth",
    "fraction GF) is fixed by the tumour volume (Eq. 3) and the necrotic core",
    "is removed at rate kn (Eq. 2).",
    "Irinotecan (CPT-11) kills proliferating cells only, at rate Kkill * w * GF,",
    "with w a K-PD exposure that decays mono-exponentially (alpha = 1.39 1/day,",
    "half-life 12 h) after each mg/kg dose.",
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

  compartmentData <- list(
    depot_kpd = list(analyte = "irinotecan", units = "mg/kg", specimen = "not applicable", verified = TRUE),
    tumor_vol = list(analyte = "tumour volume", units = "cm^3", specimen = "tumor", verified = TRUE)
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

  paper_specific_parameters <- c("probitknecrosis", "probitrcrit")

  ini({
    # Population values: Table 2 (DL model). nlmefitsa estimated every parameter
    # on the probit scale of a (0, 1) box (Supplementary Information, Numerical
    # implementation), so each typical value is stored as qnorm(value).
    probitkgrow <- -1.17499; label("Net tumour growth rate kp - kd of proliferating cells, probit-transformed on (0, 1) (1/day)") # Table 2 DL 'Net growth rate (day-1)' = 0.12; qnorm(0.12)
    probitknecrosis <- -1.64485; label("Removal rate kn of the necrotic core, probit-transformed on (0, 1) (1/day)") # Table 2 DL 'Necrotic loss rate (day-1)' = 0.05; qnorm(0.05)
    probitdrug_slope <- -2.53019; label("Irinotecan potency Kkill on proliferating cells, probit-transformed on (0, 1) (kg/(mg*day))") # Table 2 DL 'Drug potency (kg mg-1 day-1)' = 0.0057; qnorm(0.0057)
    probitrcrit <- -0.227545; label("Critical tumour radius R* at which necrosis starts, probit-transformed on (0, 1) (cm)") # Table 2 DL 'Critical radius (cm)' = 0.41; qnorm(0.41)
    probitrbase_tumor <- -0.67449; label("Initial tumour volume V0, probit-transformed on (0, 1) (cm^3)") # Table 2 DL 'Initial volume (cm3)' = 0.25; qnorm(0.25)
    lkel <- fixed(log(1.39)); label("Irinotecan exposure decay rate alpha (1/day)") # Methods: alpha = 1.39 day-1 (irinotecan half-life 12 h), not estimated
    addSd_tumor_vol <- 0.146; label("Additive residual error on tumour volume (cm^3)") # Table 2 DL rmse = 0.146 (MATLAB constant error model)

    # IIV: the source reports the SD of the individual parameters on the natural
    # scale. Each variance below is the probit-scale variance of a normal eta
    # whose back-transformed individual values have that SD around the
    # reported population value (median); derivation in the vignette.
    etaprobitkgrow ~ 0.009893 # derived: probit-scale variance whose natural-scale SD equals the Table 2 DL iiv SD 0.02
    etaprobitknecrosis ~ 0.06995 # derived: probit-scale variance whose natural-scale SD equals the Table 2 DL iiv SD 0.03
    etaprobitdrug_slope ~ 0.0002177 # derived: probit-scale variance whose natural-scale SD equals the Table 2 DL iiv SD 0.00024
    etaprobitrcrit ~ 0.03342 # derived: probit-scale variance whose natural-scale SD equals the Table 2 DL iiv SD 0.07
    etaprobitrbase_tumor ~ 0.1252 # derived: probit-scale variance whose natural-scale SD equals the Table 2 DL iiv SD 0.11
  })

  model({
    kgrow <- probitInv(probitkgrow + etaprobitkgrow)
    knecrosis <- probitInv(probitknecrosis + etaprobitknecrosis)
    drugSlope <- probitInv(probitdrug_slope + etaprobitdrug_slope)
    rcrit <- probitInv(probitrcrit + etaprobitrcrit)
    rbase_tumor <- probitInv(probitrbase_tumor + etaprobitrbase_tumor)
    kel <- exp(lkel)

    # Irinotecan K-PD exposure w(t): each dose (mg/kg) decays at alpha.
    d/dt(depot_kpd) <- -kel * depot_kpd

    # Growth fraction GF from the nutrient constraint (Eq. 3)
    # V*/V = (1 + 2x)^(3/2) * (1 - x)^3 with x = (1 - GF)^(1/3) = RN / RT,
    # i.e. 2x^3 - 3x^2 + 1 - rho = 0 with rho = (V*/V)^(2/3). Its root in
    # [0, 1) is x = 1/2 + cos(acos(2 * rho - 1) / 3 - 2 * pi / 3). Capping rho
    # at 1 gives x = 0 and GF = 1 for V <= V*, the fully proliferating phase.
    vcrit <- 4 / 3 * pi * rcrit^3
    rho <- min((vcrit / tumor_vol)^(2 / 3), 1)
    xnec <- 0.5 + cos(acos(2 * rho - 1) / 3 - 2 * pi / 3)
    gf <- 1 - xnec^3
    # Necrotic fraction of a central cross-section, (1 - GF)^(2/3)
    necrotic_area <- xnec^2

    tumor_vol(0) <- rbase_tumor
    # Eq. 2 with Eq. 4: dV/dt = [(kp - kd) GF - kn (1 - GF)] V - Kkill GF w V
    d/dt(tumor_vol) <- ((kgrow - drugSlope * depot_kpd) * gf - knecrosis * (1 - gf)) * tumor_vol

    tumor_vol ~ add(addSd_tumor_vol)
  })
}
