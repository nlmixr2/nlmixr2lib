Delavenne_2013_dabigatran <- function() {
  description <- "Two-compartment population PK/PD model for dabigatran after a single oral dose of dabigatran etexilate in healthy male volunteers (Delavenne 2013), with an inverse-Gaussian absorption input (mean absorption time MAT and relative dispersion CV), a linear ecarin clotting time (ECT) response to the dabigatran plasma concentration, and the clarithromycin (P-glycoprotein inhibitor) drug-drug interaction acting only on bioavailability, F = 6.5% alone (fixed) and 10.1% with clarithromycin, with an additional random effect on F in the clarithromycin period."
  reference <- "Delavenne X, Ollier E, Basset T, Bertoletti L, Accassat S, Garcin A, Laporte S, Zufferey P, Mismetti P. A semi-mechanistic absorption model to evaluate drug-drug interaction with dabigatran: application with clarithromycin. Br J Clin Pharmacol. 2013;76(1):107-113. doi:10.1111/bcp.12055"
  vignette <- "Delavenne_2013_dabigatran"
  units <- list(time = "h", dosing = "mg", concentration = "ug/L")

  covariateData <- list(
    CONMED_CLARITHROMYCIN = list(
      description = "Concomitant clarithromycin (1 = dabigatran etexilate given in the clarithromycin period, 0 = dabigatran etexilate alone)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (dabigatran etexilate alone)",
      notes = "Period-level indicator of the two-way crossover: clarithromycin 500 mg twice daily for 3 days, then 300 mg dabigatran etexilate plus 500 mg clarithromycin on day 4 (Methods, Treatment procedure). Enters the bioavailability as ln(F_i) = ln(F) + beta * Clari + eta + gamma * Clari (Methods, Covariate model equation): the typical F rises from 0.065 to 0.101 (Table 1 'F*') and the subject's random effect gains an extra term gamma that is present only in the clarithromycin period. Constant within a period, so it is the same on every record of one dose's profile.",
      source_name = "Clari"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened as a continuous covariate on the absorption and disposition parameters and not retained (Results, Population PK model)."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened and not retained (Results, Population PK model)."
    ),
    LBM = list(
      description = "Lean body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened (Methods, Covariate model) and not retained."
    ),
    HT = list(
      description = "Height ('size' in the Methods)",
      units = "cm",
      type = "continuous",
      notes = "Screened (Methods, Covariate model) and not retained."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened (Methods, Covariate model) and not retained."
    ),
    CRCL = list(
      description = "Creatinine clearance (MDRD and Cockcroft-Gault)",
      units = "mL/min",
      type = "continuous",
      notes = "Screened (Methods, Covariate model) and not retained (Results, Population PK model)."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "dabigatran", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "dabigatran", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "dabigatran", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 10L,
    n_studies = 1L,
    age_range = "18-33 years",
    age_median = "22 years",
    weight_range = "64-82 kg",
    weight_median = "75 kg",
    height_range = "175-188 cm (median 180)",
    sex_female_pct = 0,
    race_ethnicity = "Caucasian (100%)",
    disease_state = "Healthy male volunteers with normal coagulation tests and no renal or hepatic insufficiency",
    dose_range = "Single 300 mg oral dose of dabigatran etexilate (two Pradaxa 150 mg capsules) alone, and the same dose after 3 days of clarithromycin 500 mg twice daily with a further 500 mg clarithromycin dose given with the dabigatran etexilate",
    regions = "France (single centre, Saint-Etienne)",
    notes = "Randomised, open-label, two-way crossover (NCT01385683) with a 6-day washout. Dabigatran plasma concentration (LC-MS/MS, LLOQ 2 ug/L) and ECT sampled at 0, 0.5, 1, 1.5, 2, 3, 4, 6, 8, 10 and 23.5 h after each dose. Fasted overnight. Fitted in MONOLIX 4.1.2 (SAEM). Median aPTT 1.04 (0.9-1.15), fibrinogen 2.25 (1.6-3) g/L, plasma creatinine 77 (72-95) umol/L (Results, Population description)."
  )

  ini({
    # Inverse-Gaussian absorption input (Methods, Pharmacokinetic model):
    # fA(t) = D * F * sqrt(MAT / (2 pi CV^2 t^3)) * exp(-(t - MAT)^2 / (2 CV^2 MAT t)).
    lmat <- log(1.65); label("Mean absorption time of the inverse-Gaussian input, MAT (h)") # Table 1 'MAT 1.65 (4)'
    lcv_invgauss1 <- log(0.622); label("Relative dispersion (coefficient of variation) of the absorption-time density, CV (unitless)") # Table 1 'CV 0.622 (5)'; the density uses CV^2 = 0.387
    lfdepot <- fixed(log(0.065)); label("Bioavailability of dabigatran after oral dabigatran etexilate alone, F (fraction)") # Table 1 'F 0.065 (fixed)'; Methods: set to 6.5% (Blech 2008) as no IV data
    cov_conmed_clarithromycin_fdepot <- log(0.101 / 0.065); label("Log-scale shift of bioavailability with concomitant clarithromycin, beta (unitless)") # Table 1 'F* 0.101 (1.4)' = exp(ln(0.065) + beta)

    # Two-compartment disposition (Table 1, Disposition model parameters)
    lvc <- log(48.3); label("Central volume of distribution, Vc (L)") # Table 1 'VC 48.3 (12)'
    lvp <- log(68.7); label("Peripheral volume of distribution, Vp (L)") # Table 1 'VP 68.7 (6)'
    lq <- log(20.6); label("Intercompartmental clearance, Q (L/h)") # Table 1 'Q 20.6 (8)'
    lcl <- log(14.8); label("Clearance, CL (L/h)") # Table 1 'CL 14.8 (7)'

    # Linear ECT model ECT = ECT0 + K * C (Results, Population PK/PD model)
    le0 <- log(31.3); label("Baseline ecarin clotting time, ECT0 (s)") # Table 1 'ECT0 31.3 (1)'
    lslope_dabigatran <- log(0.435); label("Slope of ECT on dabigatran plasma concentration, K (s/(ug/L))") # Table 1 'K 0.435 (6)'

    # IIV: Table 1 'Interpatient SD' is the SD of the log-normal random
    # effect (Methods: parameters log-normally distributed); variance = SD^2.
    etalmat ~ 0.00521284 # Table 1 'MAT' interpatient SD 0.0722 -> 0.0722^2
    etalcv_invgauss1 ~ 0.023104 # Table 1 'CV' interpatient SD 0.152 -> 0.152^2
    etalfdepot ~ 0.148996 # Table 1 'F' interpatient SD 0.386 -> 0.386^2
    etalfdepot_conmed_clarithromycin ~ 0.376629 # Table 1 'F*' interpatient SD 0.725 is the total in the clarithromycin period -> 0.725^2 - 0.386^2 for the extra term gamma
    etalvc ~ 0.011025 # Table 1 'VC' interpatient SD 0.105 -> 0.105^2
    etalslope_dabigatran ~ 0.031684 # Table 1 'K' interpatient SD 0.178 -> 0.178^2

    # Residual error (Table 1, Error model)
    addSd <- 4.65; label("Additive residual error on dabigatran concentration (ug/L)") # Table 1 'sigma concentration, additive 4.65 (16)'
    propSd <- 0.105; label("Proportional residual error on dabigatran concentration (fraction)") # Table 1 'sigma concentration proportional 0.105 (11)'
    propSd_ECT <- 0.078; label("Proportional residual error on ECT (fraction)") # Table 1 'sigma ECT, proportional 0.078 (5)'
  })

  model({
    # Individual parameters (Methods, Covariate model equation):
    # ln(theta_i) = ln(mu) + beta * Clari + eta + gamma * Clari. Only F
    # carries a clarithromycin effect (Results, Testing the interaction).
    mat <- exp(lmat + etalmat)
    cv_invgauss1 <- exp(lcv_invgauss1 + etalcv_invgauss1)
    # gamma * Clari on its own line keeps the other etas mu-referenced.
    eta_clari_fdepot <- etalfdepot_conmed_clarithromycin * CONMED_CLARITHROMYCIN
    fdepot <- exp(lfdepot + cov_conmed_clarithromycin_fdepot * CONMED_CLARITHROMYCIN + etalfdepot + eta_clari_fdepot)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp)
    q <- exp(lq)
    cl <- exp(lcl)
    e0 <- exp(le0)
    slope_dabigatran <- exp(lslope_dabigatran + etalslope_dabigatran)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Inverse-Gaussian input with mean MAT and shape lambda = MAT / CV^2,
    # applied as its hazard pdf(t) / S(t) on the bioavailable amount in the
    # depot: after a single dose depot = F * D * S(t), so the input rate is
    # exactly F * D * pdf(t) as in the paper, and mass is conserved when doses
    # overlap. S(t) is the closed-form inverse-Gaussian survivor (phi() is the
    # standard normal CDF); the hazard tends to lambda / (2 MAT^2) as t grows.
    lam_invgauss1 <- mat / cv_invgauss1^2
    hzinf_invgauss1 <- lam_invgauss1 / (2 * mat^2)
    tdose <- max(tad0(depot), 1e-6)
    pdf_invgauss1 <- sqrt(lam_invgauss1 / (2 * pi * tdose^3)) * exp(-lam_invgauss1 * (tdose - mat)^2 / (2 * mat^2 * tdose))
    surv_invgauss1 <- phi(-sqrt(lam_invgauss1 / tdose) * (tdose / mat - 1)) -
      exp(2 * lam_invgauss1 / mat) * phi(-sqrt(lam_invgauss1 / tdose) * (tdose / mat + 1))
    hz_invgauss1 <- hzinf_invgauss1
    if (surv_invgauss1 > 1e-10) {
      hz_invgauss1 <- pdf_invgauss1 / surv_invgauss1
    }

    d/dt(depot) <- -hz_invgauss1 * depot
    d/dt(central) <- hz_invgauss1 * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    f(depot) <- fdepot

    # Dose in mg, volume in L: mg/L * 1000 = ug/L
    Cc <- central / vc * 1000

    # Linear ECT (s). The paper prints ECT = K x C x ECT0, which is 0 s
    # without drug; the additive form ECT0 + K * C matches the baseline
    # definition and Figure 2 (ECT about 31 s before the dose and about
    # 120 s at the median Cmax).
    ECT <- e0 + slope_dabigatran * Cc

    Cc ~ add(addSd) + prop(propSd) + combined1()
    ECT ~ prop(propSd_ECT)
  })
}
