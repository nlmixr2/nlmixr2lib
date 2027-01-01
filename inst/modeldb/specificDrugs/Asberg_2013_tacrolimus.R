Asberg_2013_tacrolimus <- function() {
  description <- "Nonparametric (Pmetrics NPAG) two-compartment population pharmacokinetic model for oral tacrolimus in adult renal-transplant recipients (Asberg 2013, full model with CYP3A5 genotype): first-order absorption with a post-transplant-time-windowed lag time, apparent plasma disposition (CL/F, Q/F, V/F, Vp/F) allometrically scaled on fat-free mass (clearances) and body mass index (central volume), a CYP3A5-expresser effect raising apparent clearance ~26% and lowering relative bioavailability to 63%, and a screened-but-unprinted hematocrit effect on the disposition parameters carried as a documented placeholder. Whole-blood tacrolimus concentration in ug/L."
  reference <- "Asberg A, Midtvedt K, van Guilder M, Storset E, Bremer S, Bergan S, Jelliffe R, Hartmann A, Neely MN. Inclusion of CYP3A5 genotyping in a nonparametric population model improves dosing of tacrolimus early after transplantation. Transpl Int. 2013;26(12):1198-1207. doi:10.1111/tri.12194"
  vignette <- "Asberg_2013_tacrolimus"
  paper_specific_parameters <- c("ltlag1")
  units <- list(time = "h", dosing = "mg", concentration = "ug/L")

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. Derived mechanically; verified = FALSE means it has
  # NOT been checked against the source paper.
  compartmentData <- list(
    depot = list(analyte = "tacrolimus", units = "mg", specimen = "administration site", verified = FALSE),
    central = list(analyte = "tacrolimus", units = "mg", specimen = "whole blood", verified = FALSE),
    peripheral1 = list(analyte = "tacrolimus", units = "mg", specimen = "whole blood", verified = FALSE)
  )

  covariateData <- list(
    FFM = list(
      description = "Predicted fat-free mass (Janmahasatian 2005 formula from total body weight, height, and sex)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric body-size measure on apparent clearance CL/F and intercompartmental clearance Q/F (theory-based exponent 3/4, fixed) and on apparent peripheral volume Vp/F (volume exponent 1, fixed). Asberg 2013 Results 'Covariate analysis': 'Allometric scaling to FFM was superior to WT and BMI for CL/F, Q/F, and Vp/F'; Methods: coefficients fixed at three-fourths for clearances and 1 for volumes, continuous covariates centralized to the population median. FFM also improved lag time (dAIC 1.4); that lag-time effect is carried as a documented placeholder (coefficient not printed). Reference 59 kg (Asberg 2013 modeling-population median, Table 1; also the Monte Carlo typical-patient FFM in Methods 'Tacrolimus dose evaluation').",
      source_name = "predicted fat-free mass (FFM)"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric body-size measure on apparent central volume V/F only (volume exponent 1, fixed). Asberg 2013 Results 'Covariate analysis': 'BMI was most appropriate for the scaling of V/F, with a change in AIC of 9.1', chosen over FFM for V/F despite the added complexity. Reference 26 kg/m^2 (Asberg 2013 modeling-population median, Table 1; also the Monte Carlo typical-patient BMI in Methods).",
      source_name = "body mass index (BMI)"
    ),
    HCT = list(
      description = "Haematocrit -- packed red-blood-cell volume fraction",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "Retained in the final model on all four disposition parameters (CL/F, Q/F, V/F, Vp/F); Asberg 2013 Results 'Covariate analysis': 'scaling CL/F, Q/F, V/F, and Vp/F to hematocrit improved the AIC by 16.1 biologically plausible given the intracellular distribution of Tac into erythrocytes'. The functional form and coefficient are NOT printed in Asberg 2013 (no Table 3 row), so the effect is carried as fixed(0) placeholder power exponents cov_hct_cl/q/vc/vp -- see the model file's in-file comment and the vignette Errata. Time-varying post-transplant. Reference 36% (Asberg 2013 Monte Carlo typical patient, Methods; the modeling-population median in Table 1 is 34%).",
      source_name = "hematocrit"
    ),
    CYP3A5_EXPR = list(
      description = "CYP3A5 functional-expression indicator (rs776746 / CYP3A5*3 polymorphism)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (CYP3A5 *3/*3 non-expresser)",
      notes = "1 = expresser (CYP3A5 *1/*3 -- Asberg 2013 had no *1/*1 homozygotes); 0 = non-expresser (*3/*3). rs776746, NG_007938.1:g.12083G>A (A = CYP3A5*1, G = CYP3A5*3). Time-fixed per subject. Effects in the full model: apparent clearance CL/F 26.7 L/h in expressers vs 21.2 L/h in non-expressers (~26% higher, factor 1.259; Asberg 2013 Table 3), and relative bioavailability FA 0.63 in expressers vs 1.0 (reference) in non-expressers (Asberg 2013 Table 3). Cohort 17/99 expressers overall (modeling population 10/69, validation 7/30; Table 1).",
      source_name = "CYP3A5 genotype"
    ),
    POD = list(
      description = "Post-transplant day -- days elapsed since transplantation",
      units = "days",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying; drives the three-window absorption lag time (Tlag1 for post-transplant week 1, days 1-7; Tlag2 for weeks 2-4, days 8-28; Tlag3 after the first month, day 29 onward). Asberg 2013 Table 2 and Results 'Covariate analysis': 'the most appropriate way to introduce the time effect on lag time was by applying different lag times at the following intervals after transplantation: week 1, week 2-4, and after week 4'. Used only as the window selector for the lag time, not as a continuous covariate on any disposition parameter. Modeling-population median time after transplantation 1 day (range to 921 days; Table 1).",
      source_name = "time after transplantation (TXT)"
    )
  )

  population <- list(
    n_subjects = 99L,
    n_studies = 1L,
    age_median = "41 years (modeling population); 57 years (validation population)",
    age_range = "Adult renal-transplant recipients >18 years",
    weight_median = "78 kg total body weight (modeling); 76 kg (validation)",
    weight_range = "Fat-free mass median 59 kg (modeling) / 58 kg (validation)",
    sex_female_pct = 27.5,
    race_ethnicity = "Not reported (single-centre Norwegian cohort, Oslo University Hospital; predominantly Caucasian inferred from the low CYP3A5-expresser frequency)",
    disease_state = "Adult renal-transplant recipients on oral tacrolimus (Prograf) with mycophenolate mofetil, tapering prednisolone, and basiliximab induction; high-risk patients additionally received IV immunoglobulin and rituximab",
    dose_range = "Initial tacrolimus 0.04 mg/kg total body weight twice daily (rounded to the nearest 0.5 mg), then adjusted to trough targets 3-7 ug/L (8-12 ug/L in high-risk patients); Monte Carlo dose evaluation spanned 0.5-5.0 mg BID",
    regions = "Norway (Oslo University Hospital, single centre); 69 patients for model development (29 intensively sampled over 44 dose intervals + 44 standard-of-care trough patients, 1546 measurements), 30 patients for external validation (576 trough measurements)",
    cyp3a5_distribution = "Modeling population 10 expressers (*1/*3) : 59 non-expressers (*3/*3); validation population 7 : 23; no *1/*1 homozygotes",
    sampling_design = "Mix of intensive 12-h profiles (one-third of 1546 measurements) and routine trough concentrations; trough dose times assumed 08:00 and 20:00 where exact times were unrecorded. Concentrations measured by immunoassay except one trial by HPLC-MS/MS, converted to immunoassay-equivalent by Cimmuno = (C_LC-MS/MS - 0.19) / 0.80.",
    notes = "First published nonparametric population PK model for tacrolimus, fit with Pmetrics NPAG (version 0.40) using the additive (lambda) error model (gamma failed to converge; final-cycle lambda 1.26). Full model converged after 5285 cycles to 56 support points; final-cycle AIC 2919.4. Three-compartment structure in the paper's terminology counts the dosing/depot compartment plus a central and a peripheral disposition compartment (i.e. two-compartment disposition with first-order absorption and lag). The companion no-CYP3A5 ('reduced') fit is packaged as Asberg_2013_tacrolimus_reduced.R. Baseline demographics from Asberg 2013 Table 1."
  )

  ini({
    # ----- Structural PK parameters (Asberg 2013 Table 3, full model) -----
    # Apparent (plasma-referenced, oral CL/F etc.) disposition. Reference
    # values correspond to the typical subject FFM 59 kg, BMI 26 kg/m2,
    # HCT 36%, CYP3A5 non-expresser. Medians from Table 3; the between-subject
    # spread is reconstructed from the printed interquartile ranges (see IIV
    # block). Tacrolimus concentrations and the model are in ug/L.
    lka <- log(1.04)
    label("Absorption rate constant Ka (1/h)") # Asberg 2013 Table 3 full model 1.04 /h (IQR 1.27)
    lcl <- log(21.2)
    label("Apparent clearance CL/F for CYP3A5 non-expressers at FFM 59 kg (L/h)") # Asberg 2013 Table 3 full model 21.2 L/h (IQR 11.0)
    lvc <- log(177)
    label("Apparent central volume V/F at BMI 26 (L)") # Asberg 2013 Table 3 full model 177 L (IQR 295)
    lq <- log(19.5)
    label("Apparent intercompartmental clearance Q/F at FFM 59 kg (L/h)") # Asberg 2013 Table 3 full model 19.5 L/h (IQR 32.3)
    lvp <- log(3707)
    label("Apparent peripheral volume Vp/F at FFM 59 kg (L)") # Asberg 2013 Table 3 full model 3707 L (IQR 7736)

    # ----- Absorption lag time, three post-transplant windows -----
    # Asberg 2013 Table 2 + Table 3: different lag times for week 1 (days 1-7),
    # weeks 2-4 (days 8-28), and after the first month (day 29+).
    ltlag1 <- log(1.00)
    label("Absorption lag time, post-transplant week 1 / days 1-7 (h)") # Asberg 2013 Table 3 full model 1.00 h (IQR 1.55)
    ltlag2 <- log(0.15)
    label("Absorption lag time, post-transplant weeks 2-4 / days 8-28 (h)") # Asberg 2013 Table 3 full model 0.15 h (IQR 0.46)
    ltlag_late <- log(0.59)
    label("Absorption lag time, after first month / day 29 onward (h)") # Asberg 2013 Table 3 full model 0.59 h (IQR 0.57)

    # ----- Allometric exponents (theory-based, fixed) -----
    # Asberg 2013 Methods: exponents fixed at 3/4 for clearances and 1 for
    # volumes; continuous covariates centralized to the population median.
    cov_ffm_cl <- fixed(0.75)
    label("Allometric exponent on CL/F and Q/F (FFM), theory-based 3/4 (unitless)") # Asberg 2013 Methods: exponents fixed at 3/4 for clearances
    cov_ffm_vp <- fixed(1.00)
    label("Allometric exponent on Vp/F (FFM), theory-based 1 (unitless)") # Asberg 2013 Methods: exponents fixed at 1 for volumes
    cov_bmi_vc <- fixed(1.00)
    label("Allometric exponent on V/F (BMI), theory-based 1 (unitless)") # Asberg 2013 Methods: exponents fixed at 1 for volumes

    # ----- CYP3A5 expresser effects (Asberg 2013 Table 3, full model) -----
    cov_cyp3a5_exp_cl <- log(26.7 / 21.2)
    label("Log-multiplicative CYP3A5-expresser effect on CL/F (unitless)") # Asberg 2013 Table 3: CL/F 26.7 (expr) vs 21.2 (non-expr) L/h, factor 1.259, ~26% higher
    cov_cyp3a5_exp_fdepot <- log(0.63)
    label("Log-multiplicative CYP3A5-expresser effect on relative bioavailability (unitless)") # Asberg 2013 Table 3: FA 0.63 in expressers vs 1.0 reference in non-expressers
    lfdepot <- fixed(log(1))
    label("Reference relative bioavailability for CYP3A5 non-expressers (unitless)") # Asberg 2013 Table 3: FA set to 1.0 (reference) for non-expressers in the full model; carries the bioavailability IIV

    # ----- Hematocrit effect: unprinted-coefficient placeholders -----
    # HCT was retained on all four disposition parameters (dAIC 16.1), but
    # Asberg 2013 prints neither the functional form nor the coefficient (no
    # Table 3 row). Per the project's unreported-coefficient policy the
    # structure is kept with fixed(0) placeholder power exponents so a future
    # value can be dropped in; at 0 the factor (HCT/36)^0 = 1, i.e. the
    # packaged model omits the HCT effect. Documented in the vignette Errata;
    # an author query is warranted. One shared value in the source, encoded as
    # four placeholders so each disposition parameter carries its own.
    cov_hct_cl <- fixed(0)
    label("HCT power exponent on CL/F; placeholder, coefficient/form unprinted (unitless)") # Asberg 2013 retained HCT (dAIC 16.1) but prints no coefficient
    cov_hct_q <- fixed(0)
    label("HCT power exponent on Q/F; placeholder, coefficient/form unprinted (unitless)") # Asberg 2013 retained HCT (dAIC 16.1) but prints no coefficient
    cov_hct_vc <- fixed(0)
    label("HCT power exponent on V/F; placeholder, coefficient/form unprinted (unitless)") # Asberg 2013 retained HCT (dAIC 16.1) but prints no coefficient
    cov_hct_vp <- fixed(0)
    label("HCT power exponent on Vp/F; placeholder, coefficient/form unprinted (unitless)") # Asberg 2013 retained HCT (dAIC 16.1) but prints no coefficient

    # ----- FFM effect on lag time: unprinted-coefficient placeholder -----
    # Asberg 2013 Results: 'Scaling the lag time to FFM also improved the AIC
    # by 1.4, and this was retained in the final model'. Coefficient/form not
    # printed; carried as a fixed(0) placeholder power exponent (Errata).
    cov_ffm_tlag <- fixed(0)
    label("FFM power exponent on lag time; placeholder, coefficient/form unprinted (unitless)") # Asberg 2013 retained FFM on lag (dAIC 1.4) but prints no coefficient

    # ----- IIV (between-subject spread, lognormal approximation) -----
    # Asberg 2013 is a nonparametric (NPAG) fit; Table 3 reports each
    # parameter's median and interquartile range (IQR) of the support-point
    # marginal distribution, not an omega. The IQR is mapped to a lognormal SD
    # on the log scale via sd = asinh(IQR / (2*median)) / qnorm(0.75); omega^2
    # is that SD squared. The true marginals may be non-lognormal/multimodal
    # and the joint support-point table is not published, so these are a
    # parametric approximation of the between-subject variability (Errata).
    # Correlations are not reported, so the etas are left uncorrelated.
    etalka  ~ 0.734   # from Ka median 1.04, IQR 1.27 (sd_log 0.857)
    etalcl  ~ 0.145   # from CL/F non-expr median 21.2, IQR 11.0 (sd_log 0.380)
    etalvc  ~ 1.264   # from V/F median 177, IQR 295 (sd_log 1.124)
    etalq   ~ 1.251   # from Q/F median 19.5, IQR 32.3 (sd_log 1.119)
    etalvp  ~ 1.827   # from Vp/F median 3707, IQR 7736 (sd_log 1.352)
    etalfdepot ~ 0.020 # from FA median 0.63, IQR 0.12 (sd_log 0.141)
    etaltlag ~ 1.118  # from Tlag1 median 1.00, IQR 1.55 (sd_log 1.057); single BSV eta on the switched lag

    # ----- Residual error -----
    # Asberg 2013 used the Pmetrics additive (lambda) error model with
    # assay-specific error polynomials (gamma failed to converge); final-cycle
    # lambda 1.26. The assay error polynomials themselves are not printed, so
    # an exact add+prop residual cannot be reconstructed. A proportional
    # residual of 15% is used as a documented stand-in for the vignette's
    # stochastic simulation (Errata); it is not an Asberg 2013 estimate.
    propSd <- 0.15
    label("Proportional residual error; placeholder, assay error polynomials unprinted (fraction)") # Asberg 2013 used a Pmetrics lambda model with unprinted assay polynomials; see Errata
  })

  model({
    # ----- Individual PK parameters -----
    # Apparent clearances scaled on FFM^(3/4), central volume on BMI^1,
    # peripheral volume on FFM^1; CYP3A5-expresser factor on CL/F; hematocrit
    # placeholder (identity at the fixed(0) exponents). Reference subject
    # FFM 59 kg, BMI 26, HCT 36%, CYP3A5 non-expresser.
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * (FFM / 59)^cov_ffm_cl *
      exp(cov_cyp3a5_exp_cl * CYP3A5_EXPR) * (HCT / 36)^cov_hct_cl
    vc <- exp(lvc + etalvc) * (BMI / 26)^cov_bmi_vc * (HCT / 36)^cov_hct_vc
    q  <- exp(lq + etalq) * (FFM / 59)^cov_ffm_cl * (HCT / 36)^cov_hct_q
    vp <- exp(lvp + etalvp) * (FFM / 59)^cov_ffm_vp * (HCT / 36)^cov_hct_vp

    # Relative oral bioavailability: non-expresser reference 1 (at eta 0),
    # CYP3A5-expresser factor 0.63. The log-normal eta gives between-subject
    # variability around the reference.
    fdepot <- exp(lfdepot + cov_cyp3a5_exp_fdepot * CYP3A5_EXPR + etalfdepot)

    # Absorption lag time: piecewise-constant across post-transplant windows
    # (week 1 / weeks 2-4 / after first month), scaled on FFM (placeholder)
    # with a single between-subject eta.
    tlag <- (exp(ltlag1) * (POD <= 7) +
      exp(ltlag2) * (POD > 7 & POD <= 28) +
      exp(ltlag_late) * (POD > 28)) * (FFM / 59)^cov_ffm_tlag * exp(etaltlag)

    # ----- Micro-rate constants -----
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # ----- ODE system (two-compartment disposition, first-order absorption) --
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-                                k12 * central - k21 * peripheral1

    f(depot)   <- fdepot
    alag(depot) <- tlag

    # ----- Whole-blood concentration -----
    # central holds the apparent tacrolimus amount (mg); whole-blood
    # concentration in ug/L (= ng/mL, the unit Asberg 2013 reports throughout)
    # is 1000 * amount(mg) / V/F(L).
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
