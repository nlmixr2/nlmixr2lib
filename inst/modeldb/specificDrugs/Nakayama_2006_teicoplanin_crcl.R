Nakayama_2006_teicoplanin_crcl <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous teicoplanin in 120 Japanese adult",
    "inpatients with MRSA infection (not on haemodialysis), fitted in NONMEM V (Nakayama 2006,",
    "final model 6). Clearance is the through-origin linear sum of a Cockcroft-Gault creatinine",
    "clearance term and a body-weight term, CL (L/h) = 0.00498 x Ccr (mL/min) + 0.00426 x WT (kg);",
    "the central volume and the micro rate constants k12 and k21 carry no covariates. IIV on CL,",
    "Vc and k21; proportional residual error. This is the albumin-free alternative final model;",
    "the albumin-adjusted model 7 is Nakayama_2006_teicoplanin_crclalb. Widely used in Japanese",
    "teicoplanin therapeutic drug monitoring software.",
    sep = " "
  )
  reference <- paste(
    "Nakayama K, Gemma H, Kaibara A, Niwa T. Population pharmacokinetics of teicoplanin in adult",
    "patients. Jpn J Chemother. 2006;54(1):1-6. doi:10.11250/chemotherapy1995.54.1",
    sep = " "
  )
  vignette <- "Nakayama_2006_teicoplanin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Total teicoplanin measured in serum by FPIA (paper section I.4).
  compartmentData <- list(
    central = list(analyte = "teicoplanin", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "teicoplanin", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    CRCL = list(
      description = "Creatinine clearance estimated by the Cockcroft-Gault equation (raw, NOT BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Nakayama 2006 section I.5: Ccr computed from serum creatinine with the Cockcroft-Gault",
        "equation (ref. 11), in mL/min with no 1.73 m^2 normalisation; the weight used inside",
        "Cockcroft-Gault is not stated. Enters CL as the raw additive slope",
        "cov_crcl_cl x CRCL with no centring (Table 3, model 6). Cohort mean 49.7 (SD 23.8),",
        "range 5.3-154.3 mL/min (Table 1). Haemodialysis patients were excluded.",
        sep = " "
      ),
      source_name = "Ccr"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters CL as the raw additive slope cov_wt_cl x WT with no centring (Table 3, model 6).",
        "Cohort mean 45.1 (SD 8.8), range 27.0-75.0 kg (Table 1). Scaling Vc by weight",
        "(Table 2, models 11-13) did not lower the objective function and was not retained.",
        sep = " "
      ),
      source_name = "wt"
    )
  )

  covariatesDataExcluded <- list(
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = paste(
        "Tested as the ratio Ccr/Alb (Alb in g/dL) on CL in Table 2 models 3, 5, 7, 10 and 12.",
        "Model 7 (Ccr/Alb + WT) is the paper's other final model, supplied as",
        "Nakayama_2006_teicoplanin_crclalb; this file is model 6, which the authors recommend for",
        "routine use because albumin is not always measured (Discussion). Cohort mean 2.56",
        "(SD 0.61), range 1.10-4.90 g/dL (Table 1).",
        sep = " "
      )
    )
  )

  # cl has no single log-scale typical value: it is the sum of two
  # covariate slopes, so its IIV cannot pair with an lcl parameter.
  paper_specific_etas <- c("etalcl")

  population <- list(
    species = "human",
    n_subjects = 120L,
    n_studies = 1L,
    n_observations = 305L,
    age_range = "18-96 years",
    age_median = "mean 75.5 (SD 11.6) years",
    weight_range = "27.0-75.0 kg",
    weight_median = "mean 45.1 (SD 8.8) kg",
    sex_female_pct = 30.0,
    race_ethnicity = "Japanese (single-centre cohort)",
    disease_state = "Adult inpatients with MRSA infection receiving teicoplanin with therapeutic drug monitoring; patients on haemodialysis excluded.",
    renal_function = "Cockcroft-Gault creatinine clearance mean 49.7 (SD 23.8), range 5.3-154.3 mL/min; serum creatinine mean 0.97 (SD 0.67), range 0.23-5.00 mg/dL",
    albumin = "Serum albumin mean 2.56 (SD 0.61), range 1.10-4.90 g/dL",
    dose_range = paste(
      "Per the Japanese label: 400 or 800 mg on day 1 split into two doses, then 200 or 400 mg",
      "once daily, each as a 1-hour intravenous infusion; doses were adjusted on the basis of",
      "measured concentrations. Day-1 dose per administration 381 (SD 107) mg, range 200-800 mg.",
      sep = " "
    ),
    regions = "Japan (Fukuroi Municipal Hospital, Shizuoka; August 1998 - September 2004)",
    notes = paste(
      "Nakayama 2006 Table 1 and section I. 84 men / 36 women. Sparse TDM sampling: 305 serum",
      "concentrations, 0.8-66.3 h after the start of the most recent infusion, clustered 72-96 h",
      "after the first dose (Fig. 1). Serum teicoplanin by fluorescence polarisation immunoassay.",
      sep = " "
    )
  )

  ini({
    # Fixed effects -- Nakayama 2006 Table 3, model 6 column. The paper's
    # NONMEM run (ADVAN3, PREDPP) estimated CL, V, k12 and k21 directly.
    cov_crcl_cl <- 0.00498
    label("Additive slope of CL on Cockcroft-Gault creatinine clearance (L/h/(mL/min))") # Table 3 model 6: theta_slope_Ccr = 0.00498
    cov_wt_cl <- 0.00426
    label("Additive slope of CL on body weight (L/h/kg)") # Table 3 model 6: theta_slope_wt = 0.00426
    lvc <- log(10.4)
    label("Central volume of distribution V (L)") # Table 3 model 6: V = 10.4 L (RSE 33.9%)
    lk12 <- log(0.380)
    label("Transfer rate constant central -> peripheral1 k12 (1/h)") # Table 3 model 6: k12 = 0.380 1/h (RSE 39.5%)
    lk21 <- log(0.0485)
    label("Transfer rate constant peripheral1 -> central k21 (1/h)") # Table 3 model 6: k21 = 0.0485 1/h (RSE 9.4%)

    # IIV -- Nakayama 2006 Table 3 model 6 (%CV), no covariances (section I.6).
    # The paper's form is CL_j = CL_pop * (1 + eta_j) with eta ~ N(0, omega^2)
    # and %CV = 100 * omega. Carried here in log-normal form with the same
    # CV: omega^2 = log(1 + CV^2). See vignette Assumptions and deviations.
    etalcl ~ 0.047686 # Table 3 model 6: eta_CL 22.1%; log(1 + 0.221^2)
    etalvc ~ 0.068863 # Table 3 model 6: eta_V 26.7%; log(1 + 0.267^2)
    etalk21 ~ 0.058292 # Table 3 model 6: eta_k21 24.5%; log(1 + 0.245^2)

    # Residual error -- proportional, Cp = Cp_hat * (1 + eps) (section I.6).
    propSd <- 0.156
    label("Proportional residual error (fraction)") # Section II Results: intra-individual variability model 6 = 15.6% (Table 3)
  })

  model({
    # Nakayama 2006 Table 3 model 6:
    #   CL_pop = theta_slope_Ccr * Ccr + theta_slope_wt * wt   (L/h)
    # Ccr in mL/min (Cockcroft-Gault), wt in kg; no intercept, no centring.
    cl <- (cov_crcl_cl * CRCL + cov_wt_cl * WT) * exp(etalcl)
    vc <- exp(lvc + etalvc)
    k12_i <- exp(lk12)
    k21_i <- exp(lk21 + etalk21)

    # The ODEs are driven by q and vp derived from the estimated rate
    # constants so that the closed-form and ODE solvers agree (rxode2 can
    # otherwise rewrite micro-constant-only systems as a one-compartment
    # linCmt). q / vc and q / vp return k12_i and k21_i exactly.
    q <- k12_i * vc
    vp <- q / k21_i

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Total serum teicoplanin; mg / L = ug/mL as reported in the paper.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
