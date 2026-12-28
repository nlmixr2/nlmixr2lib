Shearer_2024_nirogacestat <- function() {
  description <- paste(
    "Population PK/PD model of the oral gamma-secretase inhibitor nirogacestat and",
    "membrane-bound B-cell maturation antigen (mbBCMA) density on whole-blood plasma cells",
    "in healthy men (Shearer 2024). PK: two-compartment model with first-order absorption,",
    "linear clearance and a saturable dose effect on bioavailability. PD: indirect-response",
    "turnover of mbBCMA (kin = E0 x kout) whose loss is inhibited by a sigmoid Emax function",
    "of the plasma nirogacestat concentration in nmol/L. Fitted sequentially in R (the PD",
    "model was driven by individual PK predictions)."
  )
  reference <- paste(
    "Shearer T, Comstock M, Williams RL Jr, Johnson MC, Cendrowicz E, Leonowens C, Smith M,",
    "Baughman TM, Breitbach CJ, Cheng S, Green DJ. Kinetics of Nirogacestat-Mediated",
    "Increases in B-cell Maturation Antigen on Plasma Cells Inform Therapeutic Combinations",
    "in Multiple Myeloma. Cancer Res Commun. 2024;4(12):3114-3123.",
    "doi:10.1158/2767-9764.CRC-24-0075"
  )
  vignette <- "Shearer_2024_nirogacestat"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL (Cc); nmol/L (Cc_nM, the PD driver); MESF (mbbcma)"
  )
  dosing <- "depot"

  # mbBCMA density on whole-blood plasma cells is the PD turnover state of this
  # paper; it has no canonical compartment name.
  paper_specific_compartments <- c("mbbcma")

  covariateData <- list(
    DOSE_NIROGACESTAT_MG = list(
      description = "Amount of the current oral nirogacestat administration (mg); drives the saturable dose effect on bioavailability",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "Per-administration amount (50, 150 or 300 mg single doses; 100 mg for each twice-daily dose), not a cumulative or daily dose. Must equal the amount of the dose record it accompanies.",
      source_name = "Dose (Supplementary Table S2 'D50, mg')"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "nirogacestat", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "nirogacestat", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "nirogacestat", units = "mg", specimen = "not applicable", verified = TRUE),
    mbbcma = list(
      analyte = "membrane-bound BCMA on CD19+CD38+CD138+ plasma cells",
      units = "MESF",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 23,
    n_studies = 1,
    age_range = "19-55 years (arm means 28-35 years)",
    sex_female_pct = 0,
    race_ethnicity = "White 87% (20/23); American Indian or Alaska Native 1; multiple races 2",
    bmi = "arm means 22.7-25.5 kg/m^2",
    disease_state = "Healthy male volunteers",
    dose_range = "Single oral doses of 50 mg (n = 2), 150 mg (n = 9) or 300 mg (n = 8); 100 mg every 12 h for 2 (n = 2) or 4 (n = 2) doses",
    regions = "Netherlands (EudraCT 2022-000386-40)",
    notes = "Open-label randomised adaptive phase 1 study (Supplementary Table S1). PK sampled predose to 48 h; whole-blood mbBCMA predose and 1, 2, 4, 8, 24 and 48 h postdose. Bone-marrow mbBCMA was not modelled."
  )

  ini({
    lka <- log(1.49); label("Absorption rate constant (1/h)") # Supplementary Table S2, 'Ka, h-1 1.49 (1.09, 2.02)'
    lcl <- log(44.2); label("Clearance (L/h)") # Supplementary Table S2, 'CL, L/h 44.2 (36.1, 54.1)'
    lvc <- log(44); label("Central volume of distribution (L)") # Supplementary Table S2, 'V, L 44 (36, 54)'
    lq <- log(28.2); label("Intercompartmental clearance (L/h)") # Supplementary Table S2, 'Q, L/h 28.2 (22.8, 34.9)'
    lvp <- log(352); label("Peripheral volume of distribution (L)") # Supplementary Table S2, 'V2, L 352 (291, 426)'
    lfdepot <- fixed(log(0.171)); label("Bioavailability at zero dose, F1 (fraction)") # Supplementary Table S2, 'F1, fraction 0.171 fixed'
    fdepot_dosespan <- fixed(2); label("Maximal dose-driven increase in bioavailability, Fmax (unitless)") # Supplementary Table S2, 'Fmax 2 fixed'
    lfdepot_dose50 <- fixed(log(150)); label("Dose giving half the maximal bioavailability increase, D50 (mg)") # Supplementary Table S2, 'D50, mg 150 fixed'

    lec50 <- log(37.2); label("Nirogacestat concentration giving half-maximal inhibition of mbBCMA loss (nmol/L)") # Supplementary Table S3, 'EC50, nM 37.2 (26, 53.3)'
    lrbase <- log(2170); label("Baseline mbBCMA density on whole-blood plasma cells, E0, in MESF (molecules/cell)") # Supplementary Table S3, 'E0, MESF 2170 (1630, 2890)'
    logitimax <- fixed(qlogis(0.92)); label("Logit of the maximal fractional inhibition of mbBCMA loss, Emax (unitless)") # Supplementary Table S3, 'Emax 0.92 fixed'
    lkout <- fixed(log(4.16)); label("First-order loss rate constant of mbBCMA (1/h)") # Supplementary Table S3, 'kout, h-1 4.16 fixed'
    lhill <- fixed(log(2)); label("Hill coefficient of the inhibition (unitless)") # Supplementary Table S3, 'Gamma 2 fixed'

    # IIV: Tables S2 and S3 print BSV as CV% for log-normal parameters;
    # omega^2 = log(CV^2 + 1).
    etalka ~ 0.1829 # Supplementary Table S2, Ka IIV 44.8 (CV%): log(0.448^2 + 1)
    etalcl ~ 0.2770 # Supplementary Table S2, CL IIV 56.5 (CV%): log(0.565^2 + 1)
    etalvc ~ 0.2152 # Supplementary Table S2, V IIV 49 (CV%): log(0.49^2 + 1)
    etalrbase ~ 0.2978 # Supplementary Table S3, E0 IIV 58.9 (CV%): log(0.589^2 + 1)
    etalogitimax ~ 1 # Supplementary Table S3, Emax IIV 1 (SD on the logit scale; variance 1)

    propSd <- 0.247; label("Proportional residual error on nirogacestat concentration (fraction)") # Supplementary Table S2, 'Proportional error, % 24.7'
    addSd_mbbcma <- 2940; label("Additive residual error on mbBCMA density, in MESF (molecules/cell)") # Supplementary Table S3, 'Residual additive error, MESF 2940'
  })

  model({
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Saturable dose effect on bioavailability (Results, PK: "a saturable
    # maximum effect on the bioavailability (Fmax) model"). The equation is not
    # printed. The additive form below reproduces the published mean
    # concentrations from 3 h onwards in every dose arm; the multiplicative
    # form F1 * (1 + ...) falls 3- to 5-fold short (see the vignette). F
    # exceeds 1 above about 106 mg because F1 is a fitted scale, not an
    # absolute bioavailability.
    fdepot <- exp(lfdepot)
    fdepot_dose50 <- exp(lfdepot_dose50)
    f(depot) <- fdepot + fdepot_dosespan * DOSE_NIROGACESTAT_MG / (fdepot_dose50 + DOSE_NIROGACESTAT_MG)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg/L -> ng/mL (x 1000); ng/mL -> nmol/L with the nirogacestat free-base
    # molecular weight 489.65 g/mol (C27H41F2N5O). Supplementary Table S3
    # reports EC50 in nM while the PK is in ng/mL.
    Cc <- 1000 * central / vc
    Cc_nM <- Cc * 1000 / 489.65

    # Indirect response: production kin = E0 * kout (Supplementary Table S3
    # note), loss inhibited by nirogacestat (gamma-secretase cleavage of
    # mbBCMA). Emax is bounded in (0, 1) through a logit-normal IIV.
    rbase <- exp(lrbase + etalrbase)
    kout <- exp(lkout)
    hill <- exp(lhill)
    ec50 <- exp(lec50)
    imax <- expit(logitimax + etalogitimax)
    kin <- rbase * kout
    inh <- imax * Cc_nM^hill / (ec50^hill + Cc_nM^hill)
    mbbcma(0) <- rbase
    d/dt(mbbcma) <- kin - kout * (1 - inh) * mbbcma

    Cc ~ prop(propSd)
    mbbcma ~ add(addSd_mbbcma)
  })
}
