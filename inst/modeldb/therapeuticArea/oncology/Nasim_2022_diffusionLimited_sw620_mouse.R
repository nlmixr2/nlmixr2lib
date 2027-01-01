Nasim_2022_diffusionLimited_sw620_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, SW620 human colorectal adenocarcinoma cell-line-derived xenograft (CDX)).",
    "Diffusion-limited (necrotic-core) tumour growth model of Nasim 2022:",
    "a spherical tumour grows exponentially at kp - kd until it reaches the",
    "critical volume V* = 4/3 * pi * R*^3, after which nutrient diffusion",
    "limits proliferation to an outer rim whose volume fraction (growth",
    "fraction GF) is fixed by the tumour volume (Eq. 3) and the necrotic core",
    "is removed at rate kn (Eq. 2).",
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

  compartmentData <- list(
    tumor_vol = list(analyte = "tumour volume", units = "cm^3", specimen = "tumor", verified = TRUE)
  )

  population <- list(
    species = "mouse (SW620 CDX; strain not reported)",
    n_subjects = 29L,
    n_studies = NA_integer_,
    disease_state = "subcutaneous SW620 human colorectal adenocarcinoma cell-line-derived xenograft (CDX)",
    dose_range = "untreated (control) tumours",
    notes = paste(
      "AstraZeneca data (Nasim 2022 Methods, Datasets Used for Model Validation).",
      "Tumour volume from caliper length and width as (pi / 6) * length * width^2.",
      "Fitted in MATLAB 2019a with nlmefitsa (SAEM, linearised likelihood),",
      "probit-transformed parameters and a constant (additive) error model;",
      "population values summarise 10 NLME runs (Supplementary Table S.1 caption)."
    )
  )

  paper_specific_parameters <- c("probitknecrosis", "probitrcrit")

  ini({
    # Population values: Supplementary Table S.1 (DL model). nlmefitsa estimated every parameter
    # on the probit scale of a (0, 1) box (Supplementary Information, Numerical
    # implementation), so each typical value is stored as qnorm(value).
    probitkgrow <- -1.12168; label("Net tumour growth rate kp - kd of proliferating cells, probit-transformed on (0, 1) (1/day)") # Supplementary Table S.1 DL 'Net growth rate (day-1)' = 0.131; qnorm(0.131)
    probitknecrosis <- -2.03352; label("Removal rate kn of the necrotic core, probit-transformed on (0, 1) (1/day)") # Supplementary Table S.1 DL 'Necrotic loss rate (day-1)' = 0.021; qnorm(0.021)
    probitrcrit <- -0.671346; label("Critical tumour radius R* at which necrosis starts, probit-transformed on (0, 1) (cm)") # Supplementary Table S.1 DL 'Critical radius (cm)' = 0.251; qnorm(0.251)
    probitrbase_tumor <- -0.896473; label("Initial tumour volume V0, probit-transformed on (0, 1) (cm^3)") # Supplementary Table S.1 DL 'Initial volume (cm3)' = 0.185; qnorm(0.185)
    addSd_tumor_vol <- 0.086; label("Additive residual error on tumour volume (cm^3)") # Supplementary Table S.1 DL rmse = 0.086 (MATLAB constant error model)

    # IIV: the source reports the SD of the individual parameters on the natural
    # scale. Each variance below is the probit-scale variance of a normal eta
    # whose back-transformed individual values have that SD around the
    # reported population value (median); derivation in the vignette.
    etaprobitkgrow ~ 0.009669 # derived: probit-scale variance whose natural-scale SD equals the Supplementary Table S.1 DL iiv SD 0.021
    etaprobitknecrosis ~ 0.04538 # derived: probit-scale variance whose natural-scale SD equals the Supplementary Table S.1 DL iiv SD 0.012
    etaprobitrcrit ~ 0.0004833 # derived: probit-scale variance whose natural-scale SD equals the Supplementary Table S.1 DL iiv SD 0.007
    etaprobitrbase_tumor ~ 0.1075 # derived: probit-scale variance whose natural-scale SD equals the Supplementary Table S.1 DL iiv SD 0.088
  })

  model({
    kgrow <- probitInv(probitkgrow + etaprobitkgrow)
    knecrosis <- probitInv(probitknecrosis + etaprobitknecrosis)
    rcrit <- probitInv(probitrcrit + etaprobitrcrit)
    rbase_tumor <- probitInv(probitrbase_tumor + etaprobitrbase_tumor)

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
    # Eq. 2 without drug: dV/dt = [(kp - kd) GF - kn (1 - GF)] V
    d/dt(tumor_vol) <- (kgrow * gf - knecrosis * (1 - gf)) * tumor_vol

    tumor_vol ~ add(addSd_tumor_vol)
  })
}
