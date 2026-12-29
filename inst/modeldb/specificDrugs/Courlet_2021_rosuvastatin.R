Courlet_2021_rosuvastatin <- function() {
  description <- "Population PK/PD model for oral rosuvastatin and non-HDL-cholesterol in adults living with HIV (Courlet 2021). Two-compartment PK with sequential zero-order (fixed duration D1) then first-order absorption, between-subject variability on CL/F and Vc/F, log-scale additive residual error; the predicted plasma concentration inhibits the zero-order production of non-HDL-cholesterol in an indirect-response model (Imax = 1), with baseline non-HDL-cholesterol modified by age and by two antiretroviral classes (lipid-adverse ARVs +12%, etravirine -14%)."
  reference <- "Courlet P, Guidi M, Alves Saldanha S, Stader F, Traytel A, Cavassini M, Stoeckle M, Buclin T, Marzolini C, Decosterd LA, Csajka C; Swiss HIV Cohort Study. Pharmacokinetic/Pharmacodynamic Modelling to Describe the Cholesterol Lowering Effect of Rosuvastatin in People Living with HIV. Clin Pharmacokinet. 2021;60(3):379-390. doi:10.1007/s40262-020-00946-3"
  vignette <- "Courlet_2021_rosuvastatin"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL (rosuvastatin); mmol/L (non-HDL-cholesterol)"
  )
  dosing <- "depot"

  # Non-HDL-cholesterol turnover pool. `nonhdlc` is also the state name for
  # the same endpoint in Ahn_2023_vupanorsen.R; it is not yet a registered
  # canonical compartment, so it is declared paper-specific here.
  paper_specific_compartments <- c("nonhdlc")

  compartmentData <- list(
    depot = list(analyte = "rosuvastatin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "rosuvastatin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "rosuvastatin", units = "mg", specimen = "tissue", verified = TRUE),
    nonhdlc = list(analyte = "non-HDL-cholesterol", units = "mmol/L", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    AGE = list(
      description = "Subject age in years at the time of the non-HDL-cholesterol measurement",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear effect on baseline non-HDL-cholesterol, centred AND normalised on 60 years: (1 - 0.81 * (AGE - 60) / 60), Courlet 2021 Table 2 footnote 'Final model'. The paper states the baseline is 43% lower at 80 years than at 40 years, which the printed form reproduces (0.73 / 1.27 = 0.575). A time-varying age effect was tested and did not improve the fit (Results), so the value is the age at each record. The multiplier turns non-positive above 134 years and is valid only within the observed range.",
      source_name = "age"
    ),
    CONMED_ANTIRETROVIRAL_LIPID_ADVERSE = list(
      description = "Concomitant antiretroviral drug with a known negative impact on the lipid profile (1 = a protease inhibitor, efavirenz or cobicistat; 0 = none)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no lipid-adverse ARV in the regimen)",
      notes = "Linear multiplicative effect on baseline non-HDL-cholesterol: (1 + 0.12 * CONMED_ANTIRETROVIRAL_LIPID_ADVERSE), Courlet 2021 Table 2 (theta ARV 0.12, RSE 65%, bootstrap 95% CI -0.04 to 0.28). The class follows the European AIDS Clinical Society lipid classification (Methods, Covariate analysis); ESM 1 footnote c lists the drugs counted as 1: ritonavir- or cobicistat-boosted darunavir, ritonavir- or cobicistat-boosted atazanavir, lopinavir, saquinavir, cobicistat-boosted elvitegravir and efavirenz.",
      source_name = "ARV"
    ),
    CONMED_ETRAVIRINE = list(
      description = "Concomitant etravirine (1 = on etravirine, 0 = not)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no etravirine)",
      notes = "Linear multiplicative effect on baseline non-HDL-cholesterol: (1 - 0.14 * CONMED_ETRAVIRINE), Courlet 2021 Table 2 (theta ETV -0.14, RSE 39%). Not mutually exclusive with CONMED_ANTIRETROVIRAL_LIPID_ADVERSE: etravirine was often co-prescribed with ritonavir-boosted darunavir in this cohort, and the two multipliers then apply together.",
      source_name = "ETV"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Biological sex, 1 = female",
      units = "(binary)",
      type = "binary",
      notes = "Tested on the PK parameters and on baseline non-HDL-cholesterol and not retained. Female sex tripled Vc/F in univariate analysis (Delta OFV -6.12) but was not significant in the multivariate step (Courlet 2021 Results)."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Tested on the PK parameters and on baseline non-HDL-cholesterol and not retained (Courlet 2021 Results)."
    ),
    CRCL = list(
      description = "Creatinine clearance (Cockcroft-Gault)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      notes = "Tested on the PK parameters and not retained (Courlet 2021 Results)."
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "IU/L",
      type = "continuous",
      notes = "Tested on the PK parameters and on baseline non-HDL-cholesterol and not retained (Courlet 2021 Results)."
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "IU/L",
      type = "continuous",
      notes = "Tested on the PK parameters and on baseline non-HDL-cholesterol and not retained (Courlet 2021 Results)."
    ),
    CONMED_BOOSTED_PROTEASE_INHIBITOR = list(
      description = "Concomitant boosted protease inhibitor",
      units = "(binary)",
      type = "binary",
      notes = "Not retained in the final PK/PD model. Its univariate effect on Vc/F (-65%, Delta OFV -3.88) is carried by the separate simulation model Courlet_2021_rosuvastatin_boostedpi (ESM 5). The standard error of the effect on CL/F ruled out a CL/F decrease of more than 22% (Courlet 2021 Results)."
    ),
    DIS_DIAB = list(
      description = "Diabetes mellitus",
      units = "(binary)",
      type = "binary",
      notes = "Tested on baseline non-HDL-cholesterol and not retained (Courlet 2021 Methods, Covariate analysis)."
    ),
    CONMED_LIPIDLOWER = list(
      description = "Additional lipid-lowering agent (ezetimibe or fenofibrate)",
      units = "(binary)",
      type = "binary",
      notes = "Tested on baseline non-HDL-cholesterol and not retained (Courlet 2021 Methods, Covariate analysis; ESM 1)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 65L,
    n_studies = 2L,
    n_observations = "154 rosuvastatin concentrations; 403 non-HDL-cholesterol values (253 before and 150 after rosuvastatin start)",
    age_median = "55 years (IQR 49-64) at the PK samples",
    weight_median = "75 kg (IQR 66-85)",
    sex_female_pct = 12,
    disease_state = "People living with HIV on antiretroviral therapy and taking rosuvastatin for hypercholesterolaemia",
    dose_range = "Rosuvastatin 5-20 mg orally once daily (median 10 mg)",
    regions = "Switzerland (Lausanne and Basel)",
    co_medication = "Ritonavir-boosted darunavir in 46% of PK samples, dolutegravir 31%, etravirine 25%, raltegravir 25%, efavirenz 14%, cobicistat-boosted elvitegravir 9% (Table 1)",
    notes = "Swiss HIV Cohort Study: a rich-sampling PK study in aging PLWH (6 subjects, 65 concentrations; NCT03515772) plus sparse samples at cohort visits (62 subjects, 89 concentrations). 55 subjects had at least one pre-treatment non-HDL-cholesterol value. Baseline demographics from Courlet 2021 Table 1 and ESM 1."
  )

  ini({
    # PK. ka and D1 were estimated on the rich profiles and fixed for the
    # full-dataset fit (Results, Pharmacokinetic analysis).
    lka <- fixed(log(0.306)); label("First-order absorption rate constant ka (1/h)") # Table 2, 'ka (h-1)' = 0.306 FIX
    ld1 <- fixed(log(0.461)); label("Duration of the zero-order input into the depot D1 (h)") # Table 2, 'D1 (h)' = 0.461 FIX
    lcl <- log(122); label("Apparent clearance CL/F (L/h)") # Table 2, 'Cl (L.h-1)' = 122 (RSE 9%)
    lvc <- log(144); label("Apparent central volume Vc/F (L)") # Table 2, 'Vc (L)' = 144 (RSE 47%)
    lvp <- log(1610); label("Apparent peripheral volume Vp/F (L)") # Table 2, 'Vp (L)' = 1610 (RSE 33%)
    lq <- log(69); label("Apparent inter-compartmental clearance Q/F (L/h)") # Table 2, 'Q (L.h-1)' = 69 (RSE 19%)

    # PD: indirect response, inhibition of non-HDL-cholesterol production.
    lkin <- log(0.02); label("Zero-order production rate of non-HDL-cholesterol kin (mmol/L/h)") # Table 2, 'kin (mmol.L-1.h-1)' = 0.02 (RSE 20%)
    lrbase <- log(3.6); label("Typical baseline non-HDL-cholesterol at age 60 without ARV effects (mmol/L)") # Table 2, 'Baseline (mmol.L-1)' = 3.6 (RSE 7%)
    lic50 <- log(15.8); label("Rosuvastatin concentration for 50% inhibition of non-HDL-cholesterol production IC50 (ng/mL)") # Table 2, 'IC50 (ng/mL)' = 15.8 (RSE 30%)

    cov_conmed_antiretroviral_lipid_adverse_rbase <- 0.12; label("Fractional change in baseline with a lipid-adverse ARV (unitless)") # Table 2, 'theta ARV' = 0.12 (RSE 65%)
    cov_conmed_etravirine_rbase <- -0.14; label("Fractional change in baseline with etravirine (unitless)") # Table 2, 'theta ETV' = -0.14 (RSE 39%)
    cov_age_rbase <- -0.81; label("Linear effect of (AGE - 60)/60 on baseline (unitless)") # Table 2, 'theta age' = -0.81 (RSE 24%)

    # Between-subject variability, CV% converted with omega^2 = log(1 + CV^2)
    etalcl ~ 0.231191 # Table 2, 'omega Cl (CV%)' = 51
    etalvc ~ 0.633184 # Table 2, 'omega Vc (CV%)' = 94
    etalrbase ~ 0.0392207 # Table 2, 'omega baseline (CV%)' = 20
    etalic50 ~ 0.703147 # Table 2, 'omega IC50 (CV%)' = 101

    expSd <- 0.30; label("Additive residual error on log-transformed rosuvastatin concentrations (unitless)") # Table 2, 'Additive residual error' = 0.30, footnote a: log scale, SD
    propSd_nonhdlc <- 0.42; label("Proportional residual error on non-HDL-cholesterol (fraction)") # Table 2, 'Proportional residual error (%)' = 42
  })

  model({
    ka <- exp(lka)
    d1 <- exp(ld1)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Sequential absorption (NONMEM ADVAN4 with D1): each dose enters the depot
    # as a zero-order input of duration d1 (dose records need rate = -2), then
    # leaves it first-order.
    d/dt(depot) <- -ka * depot
    dur(depot) <- d1
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # central in mg, vc in L -> mg/L; x 1000 -> ng/mL
    Cc <- 1000 * central / vc

    # Table 2 footnote 'Final model':
    # baseline = 3.6 x (1 + 0.12 x ARV) x (1 - 0.14 x ETV) x (1 - 0.81 x (age - 60)/60)
    rbase <- exp(lrbase + etalrbase) *
      (1 + cov_conmed_antiretroviral_lipid_adverse_rbase * CONMED_ANTIRETROVIRAL_LIPID_ADVERSE) *
      (1 + cov_conmed_etravirine_rbase * CONMED_ETRAVIRINE) *
      (1 + cov_age_rbase * (AGE - 60) / 60)
    kin <- exp(lkin)
    ic50 <- exp(lic50 + etalic50)
    # Kout = Kin / baseline (Methods, Pharmacokinetic/Pharmacodynamic model)
    kout <- kin / rbase

    nonhdlc(0) <- rbase
    d/dt(nonhdlc) <- kin * (1 - Cc / (ic50 + Cc)) - kout * nonhdlc

    Cc ~ lnorm(expSd)
    nonhdlc ~ prop(propSd_nonhdlc)
  })
}
