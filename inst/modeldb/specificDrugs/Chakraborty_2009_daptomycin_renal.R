Chakraborty_2009_daptomycin_renal <- function() {
  description <- paste(
    "Simulation variant of the Chakraborty 2009 two-compartment",
    "intravenous daptomycin population PK model in which the typical",
    "clearance is re-parameterised as a linear function of Cockcroft-Gault",
    "creatinine clearance, CL = 0.011 + 0.00514 (CLCR - 91.2) / 60 L/min,",
    "the slope taken by the authors from the Dvorchik 2004 daptomycin",
    "population model. All other parameters, the regimen-specific",
    "zero-order input durations (2 min iv injection vs 30 min iv",
    "infusion) and the random effects are those of the fitted model",
    "(Chakraborty_2009_daptomycin). Used by the authors to predict Cmax",
    "for the two regimens in renal impairment (CLCR 80, 50 and 30 mL/min);",
    "the renal slope was not estimated from the healthy-volunteer data."
  )
  reference <- paste(
    "Chakraborty A, Roy S, Loeffler J, Chaves RL.",
    "Comparison of the pharmacokinetics, safety and tolerability of",
    "daptomycin in healthy adult volunteers following intravenous",
    "administration by 30 min infusion or 2 min injection.",
    "J Antimicrob Chemother. 2009;64(1):151-158. doi:10.1093/jac/dkp155.",
    "Parameter values from Supplementary Table S2 (JAC Online); CLCR",
    "relationship from the unnumbered equation in Results, 'Compartmental",
    "pharmacokinetics of daptomycin', citing Dvorchik B, Arbeit RD, Chung J,",
    "et al. Population pharmacokinetics of daptomycin. Antimicrob Agents",
    "Chemother. 2004;48(8):2799-2807. doi:10.1128/AAC.48.8.2799-2807.2004."
  )
  vignette <- "Chakraborty_2009_daptomycin"
  units <- list(time = "min", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    REGIMEN_IVPUSH = list(
      description = "Administration-mode indicator: 1 = 2 min intravenous injection (push), 0 = 30 min intravenous infusion",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (30 min iv infusion)",
      notes = paste(
        "Selects the estimated zero-order input duration (D1 injection",
        "2.35 min vs D1 infusion 28.0 min) and the inter-individual",
        "variance of the central volume (0.0612 injection vs 0.0474",
        "infusion), Chakraborty 2009 Supplementary Table S2 and its",
        "footnote. Varies within subject in the Study 1 crossover, so carry",
        "it on every record (dose and observation) with the value of the",
        "dose that opened the interval. Dose records must use rate = -2 so",
        "that the modelled duration dur(central) is applied."
      ),
      source_name = "regimen (2 min iv injection / 30 min iv infusion)"
    ),
    OCC = list(
      description = "Occasion index for inter-occasion variability on CL",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Supplementary Table S2 footnote: 'An inter-occasion variance was",
        "included for CL (eta = 0.00253)'. The paper does not define the",
        "occasions; with one crossover period per regimen in Study 1 and",
        "day 1 / day 7 profiles in Study 2, two occasions are encoded",
        "(OCC = 1 and OCC = 2, sharing the variance as in NONMEM",
        "$OMEGA BLOCK SAME). Any other OCC value carries no IOV."
      ),
      source_name = "occasion (not named in the source)"
    ),
    CRCL = list(
      description = "Creatinine clearance estimated by the Cockcroft-Gault equation, raw mL/min (not BSA-normalised)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear-additive effect on typical CL centred at 91.2 mL/min:",
        "CL = 0.011 + 0.00514 * (CRCL - 91.2) / 60 (L/min), the 0.00514",
        "slope being in L/h per mL/min (hence the / 60). The paper names",
        "Cockcroft-Gault as its CLCR estimate (Methods, Study population)",
        "and evaluated the relationship at 80, 50 and 30 mL/min. At",
        "CRCL = 91.2 the model reduces to the fitted Chakraborty 2009 model."
      ),
      source_name = "CLCR"
    )
  )

  compartmentData <- list(
    central = list(analyte = "daptomycin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "daptomycin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 35L,
    n_studies = 2L,
    age_range = "18-45 years (inclusion criterion)",
    weight_range = "50-80 kg (women), 60-90 kg (men) (inclusion criteria)",
    weight_mean = "71.98 kg (Study 1); 74.79 kg (6 mg/kg) and 81.99 kg (4 mg/kg) in Study 2",
    race_ethnicity = "Study 1: 15 Caucasian, 1 mixed race; Study 2: all Caucasian",
    disease_state = "Healthy adult volunteers (Cockcroft-Gault CLCR > 70 mL/min in Study 1, > 80 mL/min in Study 2)",
    dose_range = paste(
      "Study 1: single 6 mg/kg as a 30 min iv infusion and as a 2 min iv",
      "injection (crossover, 5 day washout); Study 2: 4 or 6 mg/kg as a",
      "2 min iv injection once daily for 7 days"
    ),
    regions = "United Kingdom (single site)",
    notes = paste(
      "Pharmacokinetic populations: 15 subjects in Study 1 (of 16 enrolled,",
      "8 male) and 20 daptomycin-treated subjects in Study 2 (12 at 6 mg/kg,",
      "8 at 4 mg/kg; 21 of the 24 randomised subjects, placebo included,",
      "were male). The population model was fitted to the plasma data of",
      "both studies (Supplementary Table S2 title). Demographics from",
      "Chakraborty 2009 Results, Study populations."
    )
  )

  ini({
    # Supplementary Table S2 reports CL and Q in L/min and D1 in min; the
    # model keeps the published time unit (min) so every value is verbatim.
    lcl <- log(0.0110); label("Typical clearance CL at CLCR = 91.2 mL/min (L/min)") # Table S2: CL = 0.0110 L/min (SE 0.000301)
    lvc <- log(4.79); label("Central volume of distribution V1 (L)") # Table S2: V1 (or Vc) = 4.79 L (SE 0.232)
    lq <- log(0.0428); label("Intercompartmental clearance Q (L/min)") # Table S2: Q (or CLd) = 0.0428 L/min (SE 0.00516)
    lvp <- log(2.98); label("Peripheral volume of distribution V2 (L)") # Table S2: V2 (or Vt) = 2.98 L (SE 0.133)
    ld1_ivinf <- log(28.0); label("Zero-order input duration D1 of the 30 min iv infusion (min)") # Table S2: D1 (infusion) = 28.0 min (SE 0.648)
    cov_crcl_cl <- fixed(0.00514); label("Linear slope of CL on CRCL centred at 91.2 mL/min, divided by 60 in model() (L/h/(mL/min))") # Results equation: CL = 0.011 + 0.00514(CLCR - 91.2)/60, slope from Dvorchik 2004 (not estimated here)
    ld1_ivpush <- log(2.35); label("Zero-order input duration D1 of the 2 min iv injection (min)") # Table S2: D1 (injection) = 2.35 min (SE 0.175)

    # Table S2 heads the random-effect column 'Inter-individual variability
    # (eta), CV', but its footnote calls the same quantities variances
    # ('variance (eta) of V1 for the injection regimen was 0.0612'), and as
    # variances they give CVs of 12.8-25.1%, consistent with the NCA spread
    # in Tables 1-2. They are taken as NONMEM omega^2 values.
    etalcl ~ 0.0196 # Table S2: CL eta = 0.0196 (SE 0.00731)
    etalvc_ivinf ~ 0.0474 # Table S2: V1 eta = 0.0474 (SE 0.0154); the injection regimen has its own value (footnote)
    etalvc_ivpush ~ 0.0612 # Table S2 footnote: variance of V1 for the injection regimen was 0.0612
    etalvp ~ 0.0162 # Table S2: V2 eta = 0.0162 (SE 0.0105)
    etaiov_cl_1 ~ 0.00253 # Table S2 footnote: inter-occasion variance for CL = 0.00253
    etaiov_cl_2 ~ fixed(0.00253) # Table S2 footnote: same IOV variance on the second occasion (BLOCK SAME)

    # Table S2 'Residual variability (CV) 0.0175' is read as the NONMEM
    # proportional sigma^2 (the same table labels its omega^2 values 'CV'):
    # SD = sqrt(0.0175) = 0.1323.
    propSd <- 0.1323; label("Proportional residual error (fraction)") # Table S2: residual variability 0.0175 (SE 0.00288) as variance; sqrt = 0.1323
  })

  model({
    # Occasion indicators for the inter-occasion eta on CL
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_cl <- oc1 * etaiov_cl_1 + oc2 * etaiov_cl_2

    # Regimen-specific D1 and central-volume eta
    d1 <- exp(ld1_ivpush) * REGIMEN_IVPUSH + exp(ld1_ivinf) * (1 - REGIMEN_IVPUSH)
    eta_vc <- etalvc_ivpush * REGIMEN_IVPUSH + etalvc_ivinf * (1 - REGIMEN_IVPUSH)

    # Typical CL linear in CLCR (L/min); the printed slope is L/h per mL/min
    tvcl <- exp(lcl) + cov_crcl_cl * (CRCL - 91.2) / 60
    cl <- tvcl * exp(etalcl + iov_cl)
    vc <- exp(lvc + eta_vc)
    q <- exp(lq)
    vp <- exp(lvp + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose records carry rate = -2 so rxode2 applies the modelled duration.
    dur(central) <- d1

    # central in mg, vc in L -> mg/L
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
