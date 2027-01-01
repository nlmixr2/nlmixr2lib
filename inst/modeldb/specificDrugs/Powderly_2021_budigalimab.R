Powderly_2021_budigalimab <- function() {
  description <- "Two-compartment population PK model for intravenous budigalimab (ABBV-181, anti-PD-1 Fc-mutated IgG1) in adults with advanced solid tumors, with body-weight power effects on clearance and central volume (Powderly 2021)"
  reference <- paste(
    "Powderly J, Spira A, Kondo S, Doi T, Luke JJ, Rasco D, Gao B, Tanner M,",
    "Cassier PA, Gazzah A, Italiano A, Tosi D, Afar DE, Parikh A, Engelhardt B,",
    "Englert S, Lambert SL, Menon R, Mittapalli RK, Vosganian G, Tolcher A.",
    "Model Informed Dosing Regimen and Phase I Results of the Anti-PD-1 Antibody",
    "Budigalimab (ABBV-181). Clin Transl Sci. 2021;14(1):277-287.",
    "doi:10.1111/cts.12855.",
    sep = " "
  )
  vignette <- "Powderly_2021_budigalimab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effects on CL and V1 with reference weight 80 kg (Supplemental Methods NONMEM control stream: MU_1 = THETA(1) + THETA(5)*LOG(WTKG/80), MU_2 = THETA(2) + THETA(6)*LOG(WTKG/80)). Baseline value, not time-varying.",
      source_name = "WTKG"
    )
  )

  compartmentData <- list(
    central = list(analyte = "budigalimab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "budigalimab", units = "mg", specimen = "tissue", verified = TRUE),
    auc_central = list(analyte = "budigalimab", units = "ug*day/mL", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 16,
    n_studies = 1,
    age_range = "37-84 years (dose-escalation cohorts, Table 1)",
    weight_range = "42-126 kg (dose-escalation cohorts, Table 1)",
    sex_female_pct = 54.5,
    disease_state = "Previously treated advanced solid tumors (multihistology; Table 1)",
    dose_range = "1, 3 or 10 mg/kg IV every 2 weeks (dose escalation)",
    regions = "United States, Australia, Finland, France, Japan",
    notes = paste(
      "Fit-for-purpose model fitted to the first N = 16 dose-escalation subjects",
      "of phase I study NCT03000257 (Methods). The demographics of the 16",
      "modelled subjects are not reported separately; the age, weight and sex",
      "figures above are for all 33 dose-escalation patients (Table 1: 18 of",
      "33 female). The model was used to simulate flat regimens of 250 mg Q2W,",
      "375 mg Q3W and 500 mg Q4W over a body-weight range of 47-128 kg."
    )
  )

  ini({
    # Structural parameters: final estimates at the 80 kg reference weight
    # (Supplementary Table S4). The control stream's $THETA lines are initial
    # estimates and are not used (except where they are FIX).
    lcl <- log(0.19); label("Clearance at 80 kg (L/day)")                             # Table S4 'Clearance' 0.19 L/day
    lvc <- log(3.56); label("Central volume of distribution at 80 kg (L)")           # Table S4 'Central Volume' 3.56 L
    lq  <- log(0.55); label("Intercompartmental clearance (L/day)")                  # Table S4 'Intercompartmental clearance' 0.55 L/day
    lvp <- log(2.80); label("Peripheral volume of distribution (L)")                 # Table S4 'Peripheral Volume' 2.80 L

    # Body-weight power exponents, fixed (control stream $THETA 5 and 6 '.566 FIX', '.597 FIX')
    cov_wt_cl <- fixed(0.566); label("Power exponent of WT on CL (unitless)")          # Supplemental Methods control stream THETA5 '.566 FIX ; WT on CL'
    cov_wt_vc <- fixed(0.597); label("Power exponent of WT on V1 (unitless)")          # Supplemental Methods control stream THETA6 '.597 FIX ; WT on V1'

    # IIV: Table S4 %CV column read as log-normal CV, omega^2 = log(1 + CV^2).
    # Peripheral volume has no %CV entry and carries no IIV. The CL-V1
    # covariance of the control stream's $OMEGA BLOCK(2) is not reported,
    # so the etas are diagonal.
    etalcl ~ 0.109392    # Table S4 Clearance %CV 34; log(1 + 0.34^2)
    etalvc ~ 0.524077    # Table S4 Central Volume %CV 83; log(1 + 0.83^2)
    etalq ~ 0.504465     # Table S4 Intercompartmental clearance %CV 81; log(1 + 0.81^2)

    # Proportional residual error (control stream $ERROR Y = IPRED*(1+EPS(1))).
    # The final $SIGMA estimate is not reported; the stream's $SIGMA 0.1 is an
    # initial estimate, so the magnitude is fixed to zero.
    propSd <- fixed(0); label("Proportional residual error; final estimate not reported (fraction)") # control stream $SIGMA initial 0.1; final value not reported
  })
  model({
    # Individual parameters (control stream $PK: CL = EXP(MU_1 + ETA(1)),
    # MU_1 = THETA(1) + THETA(5)*LOG(WTKG/80); likewise V1 with THETA(6))
    cl <- exp(lcl + etalcl + cov_wt_cl * log(WT / 80))
    vc <- exp(lvc + etalvc + cov_wt_vc * log(WT / 80))
    q <- exp(lq + etalq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Control stream $DES (central = A(1), peripheral = A(2), AUC = A(3))
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg, volume in L: mg/L = ug/mL
    Cc <- central / vc
    d/dt(auc_central) <- Cc

    Cc ~ prop(propSd)
  })
}
