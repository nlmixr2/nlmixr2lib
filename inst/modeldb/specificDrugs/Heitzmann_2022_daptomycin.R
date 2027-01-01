Heitzmann_2022_daptomycin <- function() {
  description <- "Two-compartment population PK model for intravenous daptomycin in adults with bone and joint infection, built for Bayesian therapeutic drug monitoring in the BestDose software. Central volume scales linearly with total body weight standardised to 70 kg. The elimination rate constant is an additive non-renal rate constant plus a renal rate constant proportional to Cockcroft-Gault creatinine clearance standardised to 100 mL/min. Inter-compartmental distribution is parameterised directly as the micro-constants Kcp and Kpc. Estimated with the Pmetrics non-parametric adaptive grid (NPAG); typical values are the medians of the non-parametric joint density and the diagonal omegas are log-normal reconstructions from the published per-parameter CV% (see the vignette Assumptions and deviations). The assay-error polynomial was not published, so the residual error is fixed to zero. Heitzmann 2022, n = 81 patients, 577 plasma concentrations."
  reference <- "Heitzmann J, Thoma Y, Bricca R, Gagnieu MC, Leclerc V, Roux S, Conrad A, Ferry T, Goutelle S, Djerada Z, Delavenne X. Implementation and Comparison of Two Pharmacometric Tools for Model-Based Therapeutic Drug Monitoring and Precision Dosing of Daptomycin. Pharmaceutics. 2022;14(1):114. doi:10.3390/pharmaceutics14010114. PMID 35057009; PMC8779485."
  vignette <- "Heitzmann_2022_daptomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Daptomycin is given intravenously and total plasma daptomycin was
  # measured by HPLC with photodiode-array detection (Heitzmann 2022
  # section 2.2).
  compartmentData <- list(
    central = list(analyte = "daptomycin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "daptomycin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Central volume is reported 'in L per 70 kg' (Table 2; section 2.3 'V1, in L/70 kg') and is carried here as V1 * (WT / 70). Learning-cohort mean +/- SD 79 +/- 20 kg, value at the first TDM occasion (Table 1, footnote a).",
      source_name = "body weight"
    ),
    CRCL = list(
      description = "Creatinine clearance estimated with the Cockcroft-Gault equation",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "RAW Cockcroft-Gault creatinine clearance in mL/min, NOT BSA-normalised (Table 1 footnote b: 'CLCR is creatinine clearance estimated by the Cockcroft-Gault equation'; units mL/min). Enters the renal arm of the elimination rate constant linearly as (CRCL / 100) (Table 2 footnote: 'Ke = Ks * (CLCR/100) + Ki'). Learning-cohort mean +/- SD 100 +/- 41 mL/min, value at the first TDM occasion (Table 1). Same convention as Liu_2020_cefepime.R.",
      source_name = "CLCR"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 81L,
    n_studies = 1L,
    n_samples = 577L,
    age_mean_sd = "60 +/- 18 years (Table 1, learning dataset)",
    weight_mean_sd = "79 +/- 20 kg at the first TDM occasion (Table 1, learning dataset)",
    crcl_mean_sd = "100 +/- 41 mL/min, Cockcroft-Gault, at the first TDM occasion (Table 1, learning dataset)",
    sex_female_pct = 41.9,
    race_ethnicity = "Not reported.",
    disease_state = "Bone and joint infection treated with daptomycin at a regional reference centre for bone and joint infection (Lyon, France), 2012-2016, with routine therapeutic drug monitoring.",
    dose_range = "Initial daptomycin dose 8.0 +/- 1.9 mg/kg every 24 h (Table 1, learning dataset). Route intravenous; infusion duration not reported.",
    regions = "France (Lyon).",
    sampling = "Routine TDM on 2.5 occasions per patient on average; at each occasion approximately pre-dose, 30 min and 5-6 h after administration (section 2.2). Assay LLOQ 2 mg/L, bias < 8%, inter-day precision < 11%.",
    notes = "Learning dataset of the Bricca 2019 ABCB1 analysis (J Antimicrob Chemother 74:1012), reanalysed non-parametrically with NPAG in Pmetrics. External validation in 94 further patients (264 concentrations): ME -0.087 +/- 5.1 mg/L, MAPE 7.8 +/- 34.7% for the BestDose Bayesian individual predictions (section 3.3). Learning-set fit: ME -0.72 +/- 4.3 mg/L, MAPE 6.3 +/- 8.1% (section 3.2)."
  )

  ini({
    # ---------------------------------------------------------------------
    # Structural parameters: Heitzmann 2022 Table 2 ('Population parameter
    # values of daptomycin in the learning dataset (Pmetrics estimation)'),
    # 'Median' column of the NPAG non-parametric joint density. The median
    # is the natural typical value for the log-normal random effects
    # reconstructed below; the 'Mean' column is documented on each line and
    # compared in the vignette.
    # ---------------------------------------------------------------------

    lvc <- log(7.18)
    label("Central volume of distribution V1 at WT = 70 kg (L)")
    # Table 2 'V1 (L per 70 kg)': median 7.18, mean 6.90, variance 7.40,
    # CV 39.4%.

    lkel_renal <- log(0.045)
    label("Renal elimination rate constant Ks at CRCL = 100 mL/min (1/h)")
    # Table 2 'Ks (h-1 per 100 mL/min of CLCR)': median 0.045, mean 0.050,
    # variance 0.0020, CV 89.6%.

    lkel_nonrenal <- log(0.052)
    label("Non-renal elimination rate constant Ki (1/h)")
    # Table 2 'Ki (h-1)': median 0.052, mean 0.060, variance 0.0025,
    # CV 83.2%.

    lk12 <- log(0.287)
    label("Central-to-peripheral rate constant Kcp (1/h)")
    # Table 2 'Kcp (h-1)': median 0.287, mean 0.693, variance 0.669,
    # CV 118.0%.

    lk21 <- log(0.449)
    label("Peripheral-to-central rate constant Kpc (1/h)")
    # Table 2 'Kpc (h-1)': median 0.449, mean 0.667, variance 0.424,
    # CV 97.7%.

    cov_wt_vc <- fixed(1)
    label("Exponent of (WT / 70) on central volume (unitless)")
    # Table 2 and section 2.3: V1 expressed 'in L/70 kg', i.e. linear in
    # body weight. A structural constant, not estimated.

    # ---------------------------------------------------------------------
    # Inter-individual variability. NPAG estimates a discrete
    # non-parametric joint density; Table 2 summarises each marginal by its
    # variance and CV%, carried here as a log-normal random effect with
    # omega^2 = log(CV^2 + 1). The CV% is computed about the MEAN
    # (sqrt(variance) / mean gives 39.4, 89.4, 83.3, 118.0 and 97.6
    # percent, matching every printed CV to within the rounding of the
    # printed variances). This is a parametric approximation of a non-parametric distribution (precedent:
    # Liu_2020_cefepime.R); no covariances were published, so the etas are
    # independent.
    # ---------------------------------------------------------------------
    etalvc ~ 0.144305 # Table 2 V1 CV 39.4% -> log(0.394^2 + 1)
    etalkel_renal ~ 0.589350 # Table 2 Ks CV 89.6% -> log(0.896^2 + 1)
    etalkel_nonrenal ~ 0.526044 # Table 2 Ki CV 83.2% -> log(0.832^2 + 1)
    etalk12 ~ 0.872297 # Table 2 Kcp CV 118.0% -> log(1.18^2 + 1)
    etalk21 ~ 0.670149 # Table 2 Kpc CV 97.7% -> log(0.977^2 + 1)

    # ---------------------------------------------------------------------
    # Residual error. Section 2.3: 'The error model was based on the assay
    # error pattern' -- the Pmetrics assay polynomial SD = C0 + C1 * Y,
    # whose SDs add linearly (hence combined1()). Neither C0, C1 nor the
    # fitted gamma/lambda is reported anywhere in the paper, so both terms
    # are fixed to zero and simulations are noise-free.
    # ---------------------------------------------------------------------
    addSd <- fixed(0)
    label("Additive residual error C0; zero - not reported by the source (mg/L)")
    # Section 2.3: assay-error polynomial not printed.

    propSd <- fixed(0)
    label("Proportional residual error C1; zero - not reported by the source (fraction)")
    # Section 2.3: assay-error polynomial not printed.
  })

  model({
    # Covariate reference values (Table 2 and its footnote).
    wt_ref <- 70 # kg
    crcl_ref <- 100 # mL/min, raw Cockcroft-Gault

    vc <- exp(lvc + etalvc) * (WT / wt_ref)^cov_wt_vc
    kel_renal <- exp(lkel_renal + etalkel_renal)
    kel_nonrenal <- exp(lkel_nonrenal + etalkel_nonrenal)
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)

    # Table 2 footnote: Ke = Ks * (CLCR/100) + Ki
    kel <- kel_renal * CRCL / crcl_ref + kel_nonrenal

    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Total plasma daptomycin (mg / L).
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd) + combined1()
  })
}
