Mashal_2025_ibuprofen <- function() {
  description <- "Two-compartment population PK model for oral ibuprofen in mountain ultra-trail runners, used to propose dried-blood-spot detection windows (Mashal 2025). The structural disposition and fasted film-coated-tablet absorption are the model of Morse 2022 (first-order absorption with a lag from a depot; clearances scale allometrically, exponent 3/4, with normal fat mass, Ffat = 0.863, and volumes linearly with normal fat mass, Ffat = 0.718, standardised to a 70 kg, 1.76 m male; fat-free mass from Janmahasatian). On top of that, Mashal 2025 adds a sustained-exercise effect: total clearance falls sigmoidally with time since the start of the race by up to 20%, reaching half the reduction 2 h after exercise onset. The exercise clock is a per-subject covariate, so one model covers a standard clearance (no exercise effect), a reduction from the time of intake, and a reduction starting a day after intake when the drug was taken before the race. Combined additive + proportional residual error with between-subject variability on the residual magnitude."
  reference <- "Mashal A, Lelievre B, Moal V, Abbara C, Bretaudeau-Deguigne M, Diquet B. Quantitative analysis of nonsteroidal anti-inflammatory drugs in dried blood spot from mountain ultra-trail runners. Contribution of pharmacokinetic models for the interpretation of the results. Drug Test Anal. 2025;17(6):825-836. doi:10.1002/dta.3781. Structural PK and absorption reused from Morse JD, Stanescu I, Atkinson HC, Anderson BJ. Population Pharmacokinetic Modelling of Acetaminophen and Ibuprofen. Eur J Drug Metab Pharmacokinet. 2022;47(4):497-507. doi:10.1007/s13318-022-00766-9."
  vignette <- "Mashal_2025_ibuprofen"
  paper_specific_etas <- c("etaRUV")
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the Janmahasatian fat-free-mass prediction and the normal fat mass used for both clearances and volumes (Morse 2022). Standard 70 kg. Mashal 2025 virtual runner population mean 69.2 kg.",
      source_name = "weight",
      no_reference = "Input to the normal fat mass NFM = FFM + Ffat * (WT - FFM); the reference belongs to the NFM size effect."
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Converted to metres inside model() for the Janmahasatian fat-free-mass equation (Morse 2022 uses HT in m). Mashal 2025 virtual runner population mean 1.73 m.",
      source_name = "height",
      no_reference = "Input to the fat-free mass computed inside model(); the reference belongs to the FFM size effect."
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Selects the sex-specific WHSmax / WHS50 constants of the Janmahasatian fat-free-mass equation (men 42.92 / 30.93 kg/m^2, women 37.99 / 35.98 kg/m^2). The standard individual (FFM 56.1 kg) is a 70 kg, 1.76 m male. Mashal 2025 used a 50% sex ratio.",
      source_name = "sex-ratio"
    ),
    T_EXERCISE_START = list(
      description = "Per-subject time from the modelled oral intake (time zero) to the start of the race, after which total clearance is reduced by sustained exercise",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = "Drives the exercise clock of the time-varying clearance: the reduction acts on max(t - T_EXERCISE_START, 0). Mashal 2025 scenarios: scenario 1 (standard clearance) uses a value beyond the simulation horizon so no reduction acts; scenario 2 (reduction from the intake) uses 0; scenario 2bis (intake a day before the race) uses 24. In the supplement the half-time is written in absolute time (2 h for scenario 2, 26 h = 24 + 2 for scenario 2bis), which is the same 2 h half-time measured from race start; Figure S1 panel B is flat until the race starts, confirming the gated clock.",
      source_name = "scenario (Figure S1)"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "ibuprofen", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "ibuprofen", units = "mg", specimen = "whole blood", verified = TRUE),
    peripheral1 = list(analyte = "ibuprofen", units = "mg", specimen = "whole blood", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 1000L,
    disease_state = "healthy mountain ultra-trail runners (simulated virtual population)",
    weight_mean = "69.2 kg",
    height_mean = "1.73 m",
    sex_female_pct = 50,
    dose_range = "Single oral 400 mg ibuprofen (fasted film-coated tablet)",
    regions = "France (Ultra-Trail du Mont-Blanc 2021-2022 context)",
    notes = "Mashal 2025 generated 1000 virtual subjects from anthropometrics of long-distance runners (mean weight 69.2 kg, mean height 1.73 m, sex ratio 50%) to simulate ibuprofen concentrations after a single 400 mg oral intake and derive dried-blood-spot detection windows. The underlying structural PK and its between-subject variability are the healthy-adult combination-product model of Morse 2022 (116 subjects, four phase I crossover studies); Mashal 2025 reused that model, restricted to the fasted film-coated tablet, and added the exercise clearance effect."
  )

  ini({
    # Structural disposition and fasted-tablet absorption, standardised to a
    # 70 kg, 1.76 m male (NFM_STD). All values from Morse 2022 Table 3, which
    # Mashal 2025 implemented in Simulx.
    lcl <- log(3.79); label("Clearance CL for the standard individual, 70 kg reference (L/h)") # Morse 2022 Table 3 CL = 3.79
    lvc <- log(6.05); label("Central volume V1 for the standard individual, 70 kg reference (L)") # Morse 2022 Table 3 V1 = 6.05
    lq <- log(10.5); label("Intercompartmental clearance Q2 for the standard individual, 70 kg reference (L/h)") # Morse 2022 Table 3 Q2 = 10.5
    lvp <- log(4.37); label("Peripheral volume V2 for the standard individual, 70 kg reference (L)") # Morse 2022 Table 3 V2 = 4.37
    lfdepot <- log(0.941); label("Oral bioavailability FIBU (fraction)") # Morse 2022 Table 3 FIBU = 0.941
    lthalf_abs <- log(26.7); label("Absorption half-life for the fasted film-coated tablet (min)") # Morse 2022 Table 3 T1/2ABS = 26.7 min
    ltlag <- log(6.66); label("Absorption lag time for the fasted film-coated tablet (min)") # Morse 2022 Table 3 TLAG = 6.66 min

    # Body-composition (normal fat mass) factors (Morse 2022)
    ffat_cl <- fixed(0.863); label("Fat-mass fraction Ffat in the normal fat mass for clearances (unitless)") # Morse 2022 Table 3 FFATCL = 0.863; Mashal 2025 Methods repeats 0.863
    ffat_v <- fixed(0.718); label("Fat-mass fraction Ffat in the normal fat mass for volumes (unitless)") # Morse 2022 Table 3 FFATV = 0.718; Mashal 2025 Methods repeats 0.718
    cov_wt_cl <- fixed(0.75); label("Allometric exponent on CL and Q (unitless)") # Morse 2022, theory-based exponent fixed at 3/4
    cov_wt_vc <- fixed(1); label("Allometric exponent on V1 and V2 (unitless)") # Morse 2022, theory-based exponent fixed at 1

    # Sustained-exercise effect on total clearance (Mashal 2025 Figure S1):
    # CL(texc) = CL * (1 + cl_time_max * texc^gamma / (texc^gamma + T50^gamma)),
    # texc = time since the start of the race. All three values are fixed
    # modelling assumptions, not estimates.
    cl_time_max <- fixed(-0.20); label("Maximal fractional change in CL at texc >> T50; a 20% reduction (unitless)") # Mashal 2025 Figure S1: Imax (maximal reduction) = 20%
    lcl_t50 <- fixed(log(2)); label("log time after race start at which half the clearance reduction is reached (h)") # Mashal 2025 Figure S1: T50 = 2 h after the beginning of the trail
    cl_time_hill <- fixed(1); label("Hill / sigmoid shape exponent of the exercise effect in time (unitless)") # Mashal 2025 Figure S1: gamma arbitrary equal to 1

    # IIV from Morse 2022 Table 3 (PPV% = sqrt(omega^2) * 100). Block order
    # CL, V1, Q2, V2; covariances r * sd_i * sd_j with the ibuprofen
    # correlations of Morse 2022 Supplementary Table S2. SDs 0.221 (CL),
    # 0.302 (V1), 0.660 (Q2), 0.530 (V2); r(V1,CL) = 0.081, r(Q2,CL) = 0.392,
    # r(Q2,V1) = 0.01, r(V2,CL) = 0.580, r(V2,V1) = -0.346, r(V2,Q2) = 0.532.
    etalcl + etalvc + etalq + etalvp ~ c(
      0.048841,
      0.0054061, 0.091204,
      0.0571771, 0.0019932, 0.4356,
      0.0679354, -0.0553808, 0.186094, 0.2809
    )
    etalfdepot ~ 0.002601 # Morse 2022 Table 3 FIBU PPV 5.1% -> 0.051^2
    etalthalf_abs ~ 0.619369 # Morse 2022 Table 3 T1/2ABS PPV 78.7% -> 0.787^2
    etaltlag ~ 0.654481 # Morse 2022 Table 3 TLAG PPV 80.9% -> 0.809^2
    etaRUV ~ 0.356409 # Morse 2022 Table 3 RUV PPV 59.7% -> 0.597^2 (eta on the residual SD)

    # Residual error (Morse 2022 Eq. 8)
    addSd <- 0.422; label("Additive residual SD (mg/L)") # Morse 2022 Table 3 RUV ADD = 0.422 mg/L
    propSd <- 0.240; label("Proportional residual SD (fraction)") # Morse 2022 Table 3 RUV PROP = 24.0%
  })

  model({
    # Fat-free mass, Janmahasatian; HT converted from cm to m
    ht_m <- HT / 100
    whs_max <- 42.92 * (1 - SEXF) + 37.99 * SEXF
    whs_50 <- 30.93 * (1 - SEXF) + 35.98 * SEXF
    ffm <- whs_max * ht_m^2 * WT / (whs_50 * ht_m^2 + WT)

    # Normal fat mass and its standard value for a 70 kg male with FFM 56.1 kg
    nfm_cl <- ffm + ffat_cl * (WT - ffm)
    nfm_v <- ffm + ffat_v * (WT - ffm)
    nfm_std_cl <- 56.1 + ffat_cl * (70 - 56.1)
    nfm_std_v <- 56.1 + ffat_v * (70 - 56.1)
    fsize_cl <- (nfm_cl / nfm_std_cl)^cov_wt_cl
    fsize_v <- (nfm_v / nfm_std_v)^cov_wt_vc

    # Sustained-exercise time-varying clearance (Mashal 2025). texc is the time
    # elapsed since the start of the race; before the race (t < T_EXERCISE_START)
    # it is 0 and the factor is exactly 1 (standard clearance).
    texc <- max(t - T_EXERCISE_START, 0)
    cl_t50 <- exp(lcl_t50)
    td_cl <- 1 + cl_time_max * texc^cl_time_hill / (texc^cl_time_hill + cl_t50^cl_time_hill)

    cl <- exp(lcl + etalcl) * fsize_cl * td_cl
    q <- exp(lq + etalq) * fsize_cl
    vc <- exp(lvc + etalvc) * fsize_v
    vp <- exp(lvp + etalvp) * fsize_v

    # Fasted film-coated tablet absorption (Morse 2022)
    tabs <- exp(lthalf_abs + etalthalf_abs)
    tlag <- exp(ltlag + etaltlag)
    ka <- log(2) / (tabs / 60)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- exp(lfdepot + etalfdepot)
    alag(depot) <- tlag / 60

    Cc <- central / vc

    # Morse 2022 Eq. 8: SD = sqrt((Cc * propSd)^2 + addSd^2) * exp(etaRUV)
    ruv_scale <- exp(etaRUV)
    addSd_i <- addSd * ruv_scale
    propSd_i <- propSd * ruv_scale
    Cc ~ add(addSd_i) + prop(propSd_i)
  })
}
