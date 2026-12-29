Kane_2021_fosfomycin_adult <- function() {
  description <- paste(
    "Two-compartment plasma PK model with an additional cerebrospinal-fluid",
    "(CSF) compartment for a single 5 g intravenous fosfomycin dose in adult",
    "neurosurgical patients with a CSF drain, fitted by Kane 2021 to the",
    "mean plasma and CSF profiles digitised from Kuhnen 1987 (n = 35). The",
    "fit supplied the fixed central-CSF exchange clearance of the authors'",
    "neonatal model (Kane_2021_fosfomycin). Typical-value model: no",
    "between-subject variability (only mean profiles were available), CSF",
    "volume fixed to 0.15 L, CSF:plasma ratio 19%. Proportional residual",
    "error for plasma, additive for CSF."
  )
  reference <- paste(
    "Kane Z, Gastine S, Obiero C, Williams P, Murunga S, Thitiri J, Ellis S,",
    "Correia E, Nyaoke B, Kipper K, van den Anker J, Sharland M, Berkley JA,",
    "Standing JF. IV and oral fosfomycin pharmacokinetics in neonates with",
    "suspected clinical sepsis. J Antimicrob Chemother. 2021;76(7):1855-1864.",
    "doi:10.1093/jac/dkab083. Parameter values are the final estimates printed",
    "in the 'Adult CSF Modelling' NONMEM control stream of the Supplementary",
    "data, which agree with the Figure S1 estimates table. Source data:",
    "Kuhnen E, et al. Penetration of fosfomycin into cerebrospinal fluid",
    "across non-inflamed and inflamed meninges. Infection. 1987;15:422-424."
  )
  vignette <- "Kane_2021_fosfomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- "central"

  compartmentData <- list(
    central = list(analyte = "fosfomycin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "fosfomycin", units = "mg", specimen = "plasma", verified = TRUE),
    csf = list(analyte = "fosfomycin", units = "mg", specimen = "CSF", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 35,
    n_studies = 1,
    age_range = "18-69 years (mean 47 years)",
    disease_state = paste(
      "adult neurosurgical patients with an intra-operative or therapeutic",
      "CSF drain (Kuhnen 1987)"
    ),
    dose_range = "single 5 g IV fosfomycin",
    notes = paste(
      "Fitted by Kane 2021 to the single published mean plasma and mean CSF",
      "concentration-time profile of the 5 g cohort of Kuhnen 1987,",
      "extracted from that publication (Discussion; Figure S1). A 10 g",
      "cohort (n = 5) was fitted separately to supply the averaged Q2, but",
      "its estimates are not printed. The control stream carries no weight",
      "or age covariate; the 'L/h/70kg' units of the Figure S1 table denote",
      "a typical adult."
    )
  )

  ini({
    lcl <- log(7.53458)
    label("Clearance (L/h)")
    # Adult CSF control stream $THETA 7.53458 (1. TVCL); Figure S1 table 'CL (L/h/70kg)' = 7.53

    lvc <- log(12.0166)
    label("Central volume (L)")
    # Adult CSF control stream $THETA 12.0166 (2.); Figure S1 table 'V2 (L/70kg)' = 12.02

    lq <- log(2.45879)
    label("Intercompartmental clearance central-peripheral (L/h)")
    # Adult CSF control stream $THETA 2.45879 (3.); Figure S1 table 'Q1 (L/h/70kg)' = 2.46

    lvp <- log(5.47297)
    label("Peripheral volume (L)")
    # Adult CSF control stream $THETA 5.47297 (4.); Figure S1 table 'V3 (L/70kg)' = 5.47

    lq_csf <- log(0.0163026)
    label("Intercompartmental clearance between central and CSF (L/h)")
    # Adult CSF control stream $THETA 0.0163026 (5.); Figure S1 table 'Q2 (L/h/70kg)' = 0.0163

    lv_csf <- fixed(log(0.15))
    label("CSF compartment volume (L)")
    # Adult CSF control stream V3 = 0.15 (hardcoded, 'fixed volume of 150 mL CSF in 70Kg adult'); Figure S1 table 'V4' = 0.15 (fixed)

    logitkp_csf <- log(0.194977 / (1 - 0.194977))
    label("Steady-state CSF:plasma concentration ratio UPTK, held on the logit scale (fraction)")
    # Adult CSF control stream $THETA 0.194977 (6. fractional uptake into CSF); Figure S1 table 'UPTK' = 0.19

    # Residual error (control stream $SIGMA are variances; $OMEGA all 0 FIX)
    propSd <- sqrt(0.020363)
    label("Proportional residual SD, plasma (fraction)")
    # $SIGMA 0.020363; Figure S1 table 'Plasma Prop Error (%)' = 14

    addSd_Ccsf <- sqrt(0.717904)
    label("Additive residual SD, CSF concentration (mg/L)")
    # $SIGMA 0.717904; Figure S1 table 'CSF Add Error (mg/L)' = 0.85
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    q_csf <- exp(lq_csf)
    v_csf <- exp(lv_csf)
    kp_csf <- expit(logitkp_csf)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k_central_csf <- q_csf * kp_csf / vc
    k_csf_central <- q_csf / v_csf

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1 -
      k_central_csf * central + k_csf_central * csf
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(csf) <- k_central_csf * central - k_csf_central * csf

    Cc <- central / vc
    Ccsf <- csf / v_csf

    Cc ~ prop(propSd)
    Ccsf ~ add(addSd_Ccsf)
  })
}
