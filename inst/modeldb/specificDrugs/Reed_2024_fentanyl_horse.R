Reed_2024_fentanyl_horse <- function() {
  description <- paste(
    "Preclinical (horse). Three-compartment population PK model for fentanyl",
    "after a single 2 mg intravenous bolus in six healthy adult horses (Reed",
    "2024), fitted in Phoenix NLME (FOCE-ELS) on the macro-constant",
    "(tri-exponential) scale: C(t) = A exp(-alpha t) + B exp(-beta t) +",
    "C exp(-gamma t), with A, B and C the intercepts at the 2 mg study dose.",
    "Exponential between-subject variability on all six macro-constants",
    "(diagonal) and a multiplicative residual error. The micro-constants and",
    "volumes (V1, V2, V3, CL) are derived from the macro-constants inside",
    "model(), so the model can be dosed at any amount or by infusion; doses are",
    "in mg and Cc is in ng/mL. The transdermal-patch data of the same study",
    "were analysed by NCA only (the population fit was poor), so no patch",
    "absorption model is part of this file."
  )
  reference <- paste(
    "Reed RA, Berghaus LJ, Reynolds RM, Holmes BT, Krikorian AM, Sakai DM,",
    "Ishikawa Y, Knych HK. (2024). The pharmacokinetics and pharmacodynamics",
    "of fentanyl administered via transdermal patch in horses.",
    "Frontiers in Pain Research 5:1373759. doi:10.3389/fpain.2024.1373759.",
    sep = " "
  )
  vignette <- "Reed_2024_fentanyl_horse"

  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL"
  )
  dosing <- "central"

  compartmentData <- list(
    central = list(analyte = "fentanyl", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "fentanyl", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "fentanyl", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Not a model covariate. Reed 2024 Table 2 reports Cl (mL/h/kg) and V1, V2, V3 (L/kg)",
        "per kilogram, but these are secondary parameters computed from the macro-constants",
        "after the fit; the fitted parameters (A, B, C, alpha, beta, gamma) are not weight",
        "normalised. Horses weighed 528 +/- 49 kg (mean +/- SD)."
      )
    )
  )

  population <- list(
    species = "horse",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "7-23 years (mean 14)",
    weight_range = "528 +/- 49 kg (mean +/- SD)",
    sex_female_pct = 33.3,
    disease_state = "healthy adult horses",
    dose_range = paste(
      "Population PK model: single 2 mg fentanyl IV bolus (jugular vein), given at least 30 days",
      "after the patch phase. Patch phase (NCA only, not modelled): two, four or six 100 mcg/h",
      "matrix patches on the metatarsi for 72 h, randomised crossover with placebo and a",
      "minimum 7-day washout."
    ),
    sampling = paste(
      "IV phase: pre-dose and 1, 3, 5, 7, 10, 20, 30, 40, 50, 60, 90, 120, 150, 180, 240, 300,",
      "360 and 420 min after the bolus from the contralateral jugular catheter. LC-MS/MS assay",
      "with LOQ 0.005 ng/mL."
    ),
    regions = "United States (University of Georgia)",
    notes = paste(
      "Six horses (4 males, 2 females); breed not reported. IACUC protocol A2020 05-010. A",
      "simultaneous fit of the IV and transdermal data was attempted but abandoned, and the",
      "transdermal parameters are NCA (Reed 2024 Table 1); mean patch bioavailability of the",
      "absorbed dose was 49.9-57.8% (Table 3)."
    )
  )

  ini({
    # Reed 2024 Table 2 ('Model typical values (tv) for fentanyl following a
    # single intravenous (2 mg) administration to horses'). The CV (%) column
    # of the fixed-effect rows is the precision (RSE) of the estimate. The
    # intercepts A, B and C are concentrations (pg/mL) at the 2 mg study dose;
    # model() divides them by that reference dose so the model is linear in
    # dose. Paper symbol -> canonical: A -> macro_a, B -> macro_b,
    # C -> macro_c, Alpha -> alpha, Beta -> beta, Gamma -> gamma_disp.
    lmacro_a <- log(12661.7); label("Intercept A of the fastest exponential at the 2 mg reference dose (pg/mL)") # Table 2 tvA = 12,661.7 pg/ml (CV 19.4%)
    lmacro_b <- log(6613.1); label("Intercept B of the intermediate exponential at the 2 mg reference dose (pg/mL)") # Table 2 tvB = 6,613.1 pg/ml (CV 23.0%)
    lmacro_c <- log(528.6); label("Intercept C of the terminal exponential at the 2 mg reference dose (pg/mL)") # Table 2 tvC = 528.6 pg/ml (CV 27.1%)
    lalpha <- log(17.8); label("Fastest hybrid disposition rate constant alpha (1/h)") # Table 2 tvAlpha = 17.8 1/h (CV 34.8%)
    lbeta <- log(2.12); label("Intermediate hybrid disposition rate constant beta (1/h)") # Table 2 tvBeta = 2.12 1/h (CV 15.4%)
    lgamma_disp <- log(0.375); label("Terminal hybrid disposition rate constant gamma (1/h)") # Table 2 tvGamma = 0.375 1/h (CV 12.5%)

    # Between-subject variability: Table 2 'Between subject variability'
    # rows give the omega^2 (log-scale variance) with the derived CV% in the
    # second column, CV = sqrt(exp(omega^2) - 1): 0.104 -> 33.1%,
    # 0.059 -> 24.5%, 0.209 -> 48.2%, 1.48e-6 -> 0.12%, 0.035 -> 18.9% all
    # agree. The Beta variance is printed to one significant figure (0.004,
    # which would give 6.3%); its printed CV of 5.92% gives
    # omega^2 = log(1 + 0.0592^2) = 0.0035, used here. Diagonal matrix
    # ('A diagonal variance-covariance matrix was used for the random
    # effects', Pharmacokinetic analysis).
    etalmacro_a ~ 0.104 # Table 2 BSV row 'A' = 0.104 (CV 33.1%)
    etalmacro_b ~ 0.059 # Table 2 BSV row 'B' = 0.059 (CV 24.5%)
    etalmacro_c ~ 0.209 # Table 2 BSV row 'C' = 0.209 (CV 48.2%)
    etalalpha ~ 1.48e-6 # Table 2 BSV row 'Alpha' = 1.48e-6 (CV 0.12%)
    etalbeta ~ 0.0035 # Table 2 BSV row 'Beta' = 0.004, CV 5.92%; log(1 + 0.0592^2) = 0.0035
    etalgamma_disp ~ 0.035 # Table 2 BSV row 'Gamma' = 0.035 (CV 18.9%)

    # Residual error: 'A 3-compartment model and a multiplicative residual
    # error gave the best fit' (Results); Table 2 stdev0 = 0.150.
    propSd <- 0.150; label("Proportional residual error (fraction)") # Table 2 stdev0 = 0.150 (CV 10.9%)
  })

  model({
    # Reference dose of the Table 2 intercepts: 'a single 2 mg fentanyl bolus'
    # (Phase II). Dividing by it gives the unit-dose response, so the derived
    # volumes and rate constants do not depend on the dose simulated.
    dref <- 2 # mg

    macro_a <- exp(lmacro_a + etalmacro_a)
    macro_b <- exp(lmacro_b + etalmacro_b)
    macro_c <- exp(lmacro_c + etalmacro_c)
    alpha <- exp(lalpha + etalalpha)
    beta <- exp(lbeta + etalbeta)
    gamma_disp <- exp(lgamma_disp + etalgamma_disp)

    # Central volume: V1 = Dose / (A + B + C). Dose 2 mg = 2e9 pg, and
    # 1 L = 1000 mL, so V1 (L) = dref * 1e6 / (A + B + C) with A, B, C in pg/mL.
    sumcoef <- macro_a + macro_b + macro_c
    vc <- dref * 1e6 / sumcoef

    # Standard conversion of a tri-exponential unit impulse response to
    # mammillary micro-constants. With fractional intercepts fa, fb, fc
    # (summing to 1), k21 and k31 are the roots of x^2 - sk * x + pk = 0,
    #   sk = k21 + k31 = fa (beta + gamma) + fb (alpha + gamma) + fc (alpha + beta)
    #   pk = k21 * k31 = fa beta gamma + fb alpha gamma + fc alpha beta
    # and then kel = alpha beta gamma / (k21 k31), while
    #   k12 + k13          = alpha + beta + gamma - kel - k21 - k31
    #   k12 k31 + k13 k21  = (alpha beta + alpha gamma + beta gamma)
    #                        - kel (k21 + k31) - k21 k31.
    # The larger root is assigned to peripheral1: with the typical values this
    # reproduces Table 2 V2 = 0.185 L/kg and V3 = 0.351 L/kg (at 528 kg,
    # 0.184 and 0.351), whereas the other assignment swaps them.
    fa <- macro_a / sumcoef
    fb <- macro_b / sumcoef
    fc <- macro_c / sumcoef
    sk <- fa * (beta + gamma_disp) + fb * (alpha + gamma_disp) + fc * (alpha + beta)
    pk <- fa * beta * gamma_disp + fb * alpha * gamma_disp + fc * alpha * beta
    rootdisc <- sqrt(sk^2 - 4 * pk)
    k21 <- (sk + rootdisc) / 2
    k31 <- (sk - rootdisc) / 2
    kel <- alpha * beta * gamma_disp / (k21 * k31)
    sum_k1x <- alpha + beta + gamma_disp - kel - k21 - k31
    cross_k <- alpha * beta + alpha * gamma_disp + beta * gamma_disp - kel * (k21 + k31) - k21 * k31
    k12 <- (cross_k - sum_k1x * k21) / (k31 - k21)
    k13 <- sum_k1x - k12

    # Clearance-scale equivalents (L/h, L), for reporting.
    cl <- kel * vc
    vp <- vc * k12 / k21
    vp2 <- vc * k13 / k31
    q <- k12 * vc
    q2 <- k13 * vc

    d/dt(central) <- -(kel + k12 + k13) * central + k21 * peripheral1 + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # mg / L = ug/mL; x 1000 -> ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
