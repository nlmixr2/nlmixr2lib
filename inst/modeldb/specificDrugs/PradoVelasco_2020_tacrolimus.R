PradoVelasco_2020_tacrolimus <- function() {
  description <- paste(
    "Two-compartment population PK model for oral immediate-release",
    "tacrolimus (Prograf, twice daily) in 21 stable paediatric kidney",
    "transplant recipients, with a three-segment small-intestine",
    "compartmental absorption and transit (CAT3) chain: a zero-order",
    "delivery into the stomach, first-order transit stomach -> three",
    "small-intestine segments -> colon (no colonic absorption), and",
    "absorption into the central compartment from each small-intestine",
    "segment. Systemic clearance and the absorption constant share a 24-h",
    "trapezoidal circadian waveform that drops to a fraction rchr of the",
    "daytime value at night. Body surface area scales the distribution",
    "clearance. Log-normal between-subject variability on CL, the",
    "absorption constant, MTT and both circadian parameters, and an",
    "additive residual error on log whole-blood concentration.",
    sep = " "
  )
  reference <- paste(
    "Prado-Velasco M, Borobia A, Carcas-Sansuan A. (2020). Predictive",
    "engines based on pharmacokinetics modelling for tacrolimus",
    "personalized dosage in paediatric renal transplant patients.",
    "Scientific Reports 10:7542. doi:10.1038/s41598-020-64189-9.",
    sep = " "
  )
  vignette <- "PradoVelasco_2020_tacrolimus"
  # Doses in mg (Methods 'Clinical study'; Supplementary File 2 Dose columns),
  # volumes in L and clearances in L/h (Table 3), so central / vc is mg/L;
  # model() multiplies by 1000 to report whole-blood Cc in ng/mL
  # (Table 1 'Ci ng/ml'). The absorption constant is in mL/h against a
  # small-intestine fluid volume in mL, so the per-segment absorption rate
  # constant is 1/h.
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  # Oral doses enter the stomach as a zero-order delivery over FDT (rate = -2).
  dosing <- "stomach"

  compartmentData <- list(
    stomach = list(
      analyte = "tacrolimus",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "tacrolimus",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit2 = list(
      analyte = "tacrolimus",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit3 = list(
      analyte = "tacrolimus",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    colon = list(
      analyte = "tacrolimus",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "tacrolimus",
      units = "mg",
      specimen = "whole blood",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "tacrolimus",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    BSA = list(
      description = "Body surface area, a power covariate on the distribution clearance Cld",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Du Bois formula from body weight and height (Methods 'Covariates",
        "analysis'). Exponential covariate model Eq. (9),",
        "theta_i = theta_hat_i * (x / x_r)^theta_c, with x_r 'taken as the",
        "median value' and theta_c = 1.17 (Results 'Fitting and evaluation",
        "of PK model'). The paper does not print the median; 1.328443 m^2 is",
        "the median of the 21 per-patient BSA values in the BSA column of",
        "the paper's Supplementary File 2 (range 0.665-1.725 m^2). Baseline",
        "value."
      ),
      source_name = "BSA"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Tested in the forward stepwise covariate search (Methods 'Covariates analysis') and not retained."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Tested in the forward stepwise covariate search and not retained."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Tested in the forward stepwise covariate search and not retained."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Tested in the forward stepwise covariate search and not retained."
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      notes = "Tested in the forward stepwise covariate search and not retained."
    ),
    HGB = list(
      description = "Haemoglobin concentration",
      units = "g/dL",
      type = "continuous",
      notes = paste(
        "Haemoglobin on Vp was tested; Results: 'the MVOF was virtually",
        "unchanged when the Chb - Vp covariate regression model was added',",
        "so it was not retained."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 21L,
    n_studies = 1L,
    age_range = "4-17 years",
    age_mean = "12.9 (SD 4.17) years",
    weight_range = "15.1-63.8 kg",
    weight_mean = "42.85 (SD 15.42) kg",
    height_mean = "143.4 (SD 18.16) cm (range 105-168)",
    bsa_median = "1.33 m^2 (range 0.66-1.72), from Supplementary File 2",
    sex_female_pct = 43,
    race_ethnicity = c(White = 17, Hispanic = 1, Asian = 2, Arabian = 1),
    disease_state = paste(
      "Stable paediatric kidney transplant recipients (mean 5.39, SD 3.25,",
      "years after transplant) with tacrolimus dose and concentration",
      "variation below 20% over the previous 30 days"
    ),
    dose_range = paste(
      "Prograf 0.5-6 mg twice daily (08:00-09:00 and 12 h later), taken",
      "with 200 mL of water; dose individualised by therapeutic drug",
      "monitoring"
    ),
    regions = "Spain (La Paz University Hospital, Madrid)",
    notes = paste(
      "Single-centre open-label Prograf -> Advagraf (1:1 mg:mg) conversion",
      "study (EudraCT 2009-017600-89). The model was fitted to the 18",
      "whole-blood samples per patient of hospital day 1 (Prograf); day-8",
      "Advagraf data were used only to evaluate adaptive re-estimation.",
      "Demographics: Methods 'Clinical study'. Counts in race_ethnicity",
      "are numbers of patients."
    )
  )

  paper_specific_parameters <- c("lclabs", "lcirc_night_ratio", "ltcirc_shift")

  ini({
    # Disposition (Table 3, 'Disposition parameters')
    lcl <- log(5.41); label("Systemic clearance, daytime value (L/h)") # Table 3 'thetaCl' = 5.41 (RSE 5.7%)
    lq <- log(46.5); label("Distribution clearance Cld at BSA 1.328 m^2 (L/h)") # Table 3 'thetaCLd' = 46.5 (RSE 7.5%)
    lvc <- log(23.0); label("Central volume of distribution (L)") # Table 3 'thetaVc' = 23.0 (RSE 7.9%)
    lvp <- log(39.1); label("Peripheral volume of distribution (L)") # Table 3 'thetaVp' = 39.1 (RSE 7.2%)

    # Absorption (Table 3, 'Absorption parameters')
    lclabs <- log(13.8); label("Small-intestine absorption constant Ka, daytime value (mL/h)") # Table 3 'thetaKa' = 13.8 ml/h (RSE 7.3%)
    lmtt <- log(0.72); label("Mean transit time of each GI segment (h)") # Table 3 'thetaMTT' = 0.72 (RSE 5.5%)
    ld1 <- fixed(log(0.0833)); label("Drug-form delivery time FDT, zero-order input duration into the stomach (h)") # Supplement 'Pharmacokinetics model': FDT 'calculated at 0.083 h (5 min)' for Prograf; 'Adaptive WLS optimization': '0.0833 h (5 min) was the value set at Prograf fitting'

    # Circadian modulation (Table 3, 'Circadian parameters')
    lcirc_night_ratio <- log(0.29); label("Night-to-day ratio of the circadian waveform on CL and Ka (fraction)") # Table 3 'thetarchr' = 0.29 pu (RSE 6.4%)
    ltcirc_shift <- fixed(log(0.7)); label("Time shift of the circadian waveform relative to the morning dose (h)") # Table 3 'thetatchr' = 0.7 h, RSE printed as '-' (not estimated)

    # Covariate effect
    cov_bsa_q <- 1.17; label("Power exponent of BSA on Cld (unitless)") # Results 'Fitting and evaluation of PK model': 'estimated exponent thetac for exponential correlation (Eq. (9)) was 1.17'

    # IIV (Table 3 'Interindividual variabilities', variances of exponential etas)
    etalcl ~ 0.10 # Table 3 'IIVCl' = 0.10 (RSE 20%); Results: CV 31%
    etalclabs ~ 0.33 # Table 3 'IIVKa' = 0.33 (RSE 18%); Results: CV 57%
    etalmtt ~ 0.05 # Table 3 'IIVMT' = 0.05 (RSE 40%); Results: CV 22%
    etalcirc_night_ratio ~ 0.003 # Table 3 'IIVchrred' = 0.003 (RSE 30%)
    etaltcirc_shift ~ fixed(0.01) # Table 3 'IIVchrphi' = 0.01, RSE '-'; Supplement 'Model analysis': 'The value of omega2 tchr was set to 0.01 according to exploration results'

    # Residual error: additive on log whole-blood concentration
    expSd <- sqrt(0.027); label("Additive residual error SD on the log-concentration scale (unitless)") # Table 3 'omega_r2' = 0.027 (RSE 3.7%), a variance on the ln(Cc) scale; Supplement Table 3 'resV 16%' = sqrt(0.027)
  })

  model({
    # Individual parameters (exponential IIV, Eq. (7))
    cl <- exp(lcl + etalcl)
    clabs <- exp(lclabs + etalclabs)
    mtt <- exp(lmtt + etalmtt)
    circ_night_ratio <- exp(lcirc_night_ratio + etalcirc_night_ratio)
    tcirc_shift <- exp(ltcirc_shift + etaltcirc_shift)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq) * (BSA / 1.328443)^cov_bsa_q

    # 24-h periodic trapezoidal waveform fw(t - tchr) (Eq. (1), Figure 1):
    # 1 over the diurnal phase (0-10 h), linear 2-h ramp down to rchr
    # (10-12 h), rchr over the nocturnal phase (12-22 h) and a linear 2-h ramp
    # back to 1 (22-24 h). Time zero is the clock time of the morning dose
    # (08:00-09:00, Methods 'Clinical study'); because fw has a 24-h period,
    # any whole number of days added to the time origin gives the same
    # waveform.
    t_circ <- t - tcirc_shift
    ph_circ <- t_circ - 24 * floor(t_circ / 24)
    if (ph_circ < 10) {
      fw <- 1
    } else if (ph_circ < 12) {
      fw <- 1 - (1 - circ_night_ratio) * (ph_circ - 10) / 2
    } else if (ph_circ < 22) {
      fw <- circ_night_ratio
    } else {
      fw <- circ_night_ratio + (1 - circ_night_ratio) * (ph_circ - 22) / 2
    }
    cl_chr <- cl * fw

    # CAT3 absorption (Supplement Eq. (1)). The small-intestine fluid volume
    # is Vsi = fsi * Vcat = 0.13 * 475 mL (Supplement 'Pharmacokinetics
    # model', after Schiller 2005). Absorption from each of the three
    # segments uses the rate constant kta = Ka / Vsi stated in the
    # supplement text and in the Andreu conversion 'Ka * Vsi = Ka * 0.13 *
    # 0.475 * 10^3 = Ka * 61.7' (Supplement Table 3 note).
    vsi <- 0.13 * 475
    d1 <- exp(ld1)
    kabs <- clabs / vsi * fw
    kt <- 1 / mtt

    kel <- cl_chr / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(stomach) <- -kt * stomach
    d/dt(transit1) <- kt * stomach - kt * transit1 - kabs * transit1
    d/dt(transit2) <- kt * transit1 - kt * transit2 - kabs * transit2
    d/dt(transit3) <- kt * transit2 - kt * transit3 - kabs * transit3
    d/dt(colon) <- kt * transit3
    d/dt(central) <- kabs * (transit1 + transit2 + transit3) -
      kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Zero-order delivery of each dose into the stomach over FDT
    # (main-text Eq. (3); dose records need rate = -2).
    dur(stomach) <- d1

    Cc <- central / vc * 1000
    Cc ~ lnorm(expSd)
  })
}
