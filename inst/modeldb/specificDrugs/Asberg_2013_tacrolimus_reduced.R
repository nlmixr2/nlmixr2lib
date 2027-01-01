Asberg_2013_tacrolimus_reduced <- function() {
  description <- "Nonparametric (Pmetrics NPAG) two-compartment population pharmacokinetic model for oral tacrolimus in adult renal-transplant recipients (Asberg 2013, reduced model without CYP3A5 genotype): first-order absorption with a post-transplant-time-windowed lag time, apparent plasma disposition (CL/F, Q/F, V/F, Vp/F) allometrically scaled on fat-free mass (clearances) and body mass index (central volume), a single population relative bioavailability, and a screened-but-unprinted hematocrit effect on the disposition parameters carried as a documented placeholder. Companion to the full model Asberg_2013_tacrolimus.R; the paper shows the reduced model predicts the next trough as well once 3-4 troughs are known. Whole-blood tacrolimus concentration in ug/L."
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
      notes = "Allometric body-size measure on apparent clearance CL/F and intercompartmental clearance Q/F (theory-based exponent 3/4, fixed) and on apparent peripheral volume Vp/F (volume exponent 1, fixed). Asberg 2013 Methods and Results 'Covariate analysis'. FFM also improved lag time (dAIC 1.4); that lag-time effect is carried as a documented placeholder (coefficient not printed). Reference 59 kg (Asberg 2013 modeling-population median, Table 1).",
      source_name = "predicted fat-free mass (FFM)"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric body-size measure on apparent central volume V/F only (volume exponent 1, fixed). Asberg 2013 Results 'Covariate analysis': 'BMI was most appropriate for the scaling of V/F'. Reference 26 kg/m^2 (Asberg 2013 modeling-population median, Table 1).",
      source_name = "body mass index (BMI)"
    ),
    HCT = list(
      description = "Haematocrit -- packed red-blood-cell volume fraction",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "Retained in the final model on all four disposition parameters (dAIC 16.1) but with neither functional form nor coefficient printed in Asberg 2013; carried as fixed(0) placeholder power exponents cov_hct_cl/q/vc/vp (see model file and vignette Errata). Time-varying post-transplant. Reference 36% (Asberg 2013 Monte Carlo typical patient; the modeling-population median in Table 1 is 34%).",
      source_name = "hematocrit"
    ),
    POD = list(
      description = "Post-transplant day -- days elapsed since transplantation",
      units = "days",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying; drives the three-window absorption lag time (Tlag1 for days 1-7, Tlag2 for days 8-28, Tlag3 from day 29). Asberg 2013 Table 2 and Results 'Covariate analysis'. Used only as the window selector for the lag time. Modeling-population median time after transplantation 1 day (Table 1).",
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
    race_ethnicity = "Not reported (single-centre Norwegian cohort, Oslo University Hospital)",
    disease_state = "Adult renal-transplant recipients on oral tacrolimus (Prograf) with mycophenolate mofetil, tapering prednisolone, and basiliximab induction",
    dose_range = "Initial tacrolimus 0.04 mg/kg total body weight twice daily, then adjusted to trough targets 3-7 ug/L (8-12 ug/L in high-risk patients)",
    regions = "Norway (Oslo University Hospital, single centre); 69 model-development patients, 30 external-validation patients",
    cyp3a5_distribution = "Not used in this reduced model (CYP3A5 genotype removed as a covariate); cohort distribution 17 expressers / 82 non-expressers overall",
    sampling_design = "Mix of intensive 12-h profiles and routine troughs; see the full model Asberg_2013_tacrolimus.R for the assay conversion details.",
    notes = "The 'reduced' / 'No CYP3A5 model' column of Asberg 2013 Table 3: the full model refit with CYP3A5 genotype removed. Here relative bioavailability FA 0.79 is a single population parameter (not relative to a genotype subgroup). Reduced model converged after 6142 cycles to 61 support points; final-cycle AIC 2916.2. Companion full model with CYP3A5 is Asberg_2013_tacrolimus.R. Baseline demographics from Asberg 2013 Table 1."
  )

  ini({
    # ----- Structural PK parameters (Asberg 2013 Table 3, No CYP3A5 model) --
    # Reference subject FFM 59 kg, BMI 26 kg/m2, HCT 36%. Medians from Table 3;
    # between-subject spread reconstructed from the printed IQRs (IIV block).
    lka <- log(1.14)
    label("Absorption rate constant Ka (1/h)") # Asberg 2013 Table 3 No CYP3A5 model 1.14 /h (IQR 1.24)
    lcl <- log(17.3)
    label("Apparent clearance CL/F at FFM 59 kg (L/h)") # Asberg 2013 Table 3 No CYP3A5 model 17.3 L/h (IQR 13.6)
    lvc <- log(190)
    label("Apparent central volume V/F at BMI 26 (L)") # Asberg 2013 Table 3 No CYP3A5 model 190 L (IQR 266)
    lq <- log(13.9)
    label("Apparent intercompartmental clearance Q/F at FFM 59 kg (L/h)") # Asberg 2013 Table 3 No CYP3A5 model 13.9 L/h (IQR 28.5)
    lvp <- log(2982)
    label("Apparent peripheral volume Vp/F at FFM 59 kg (L)") # Asberg 2013 Table 3 No CYP3A5 model 2982 L (IQR 4155)

    lfdepot <- log(0.79)
    label("Population relative bioavailability FA (unitless)") # Asberg 2013 Table 3 No CYP3A5 model 0.79 (IQR 0.26); whole-population F, not genotype-relative

    # ----- Absorption lag time, three post-transplant windows -----
    ltlag1 <- log(1.08)
    label("Absorption lag time, post-transplant week 1 / days 1-7 (h)") # Asberg 2013 Table 3 No CYP3A5 model 1.08 h (IQR 1.59)
    ltlag2 <- log(0.16)
    label("Absorption lag time, post-transplant weeks 2-4 / days 8-28 (h)") # Asberg 2013 Table 3 No CYP3A5 model 0.16 h (IQR 0.46)
    ltlag_late <- log(0.44)
    label("Absorption lag time, after first month / day 29 onward (h)") # Asberg 2013 Table 3 No CYP3A5 model 0.44 h (IQR 0.48)

    # ----- Allometric exponents (theory-based, fixed) -----
    cov_ffm_cl <- fixed(0.75)
    label("Allometric exponent on CL/F and Q/F (FFM), theory-based 3/4 (unitless)") # Asberg 2013 Methods: exponents fixed at 3/4 for clearances
    cov_ffm_vp <- fixed(1.00)
    label("Allometric exponent on Vp/F (FFM), theory-based 1 (unitless)") # Asberg 2013 Methods: exponents fixed at 1 for volumes
    cov_bmi_vc <- fixed(1.00)
    label("Allometric exponent on V/F (BMI), theory-based 1 (unitless)") # Asberg 2013 Methods: exponents fixed at 1 for volumes

    # ----- Hematocrit effect: unprinted-coefficient placeholders -----
    # Retained on all four disposition parameters (dAIC 16.1) but neither form
    # nor coefficient is printed; fixed(0) placeholders keep the structure
    # (identity at 0). Documented in the vignette Errata; author query warranted.
    cov_hct_cl <- fixed(0)
    label("HCT power exponent on CL/F; placeholder, coefficient/form unprinted (unitless)") # Asberg 2013 retained HCT (dAIC 16.1) but prints no coefficient
    cov_hct_q <- fixed(0)
    label("HCT power exponent on Q/F; placeholder, coefficient/form unprinted (unitless)") # Asberg 2013 retained HCT (dAIC 16.1) but prints no coefficient
    cov_hct_vc <- fixed(0)
    label("HCT power exponent on V/F; placeholder, coefficient/form unprinted (unitless)") # Asberg 2013 retained HCT (dAIC 16.1) but prints no coefficient
    cov_hct_vp <- fixed(0)
    label("HCT power exponent on Vp/F; placeholder, coefficient/form unprinted (unitless)") # Asberg 2013 retained HCT (dAIC 16.1) but prints no coefficient

    # ----- FFM effect on lag time: unprinted-coefficient placeholder -----
    cov_ffm_tlag <- fixed(0)
    label("FFM power exponent on lag time; placeholder, coefficient/form unprinted (unitless)") # Asberg 2013 retained FFM on lag (dAIC 1.4) but prints no coefficient

    # ----- IIV (lognormal approximation of the NPAG support-point marginals) -
    # omega^2 from the printed median/IQR via
    # sd = asinh(IQR/(2*median))/qnorm(0.75); a parametric approximation of a
    # nonparametric joint density whose support-point table is not published
    # (Errata). Correlations not reported, so etas are uncorrelated.
    etalka  ~ 0.595   # from Ka median 1.14, IQR 1.24 (sd_log 0.771)
    etalcl  ~ 0.324   # from CL/F median 17.3, IQR 13.6 (sd_log 0.569)
    etalvc  ~ 0.936   # from V/F median 190, IQR 266 (sd_log 0.968)
    etalq   ~ 1.777   # from Q/F median 13.9, IQR 28.5 (sd_log 1.333)
    etalvp  ~ 0.928   # from Vp/F median 2982, IQR 4155 (sd_log 0.964)
    etalfdepot ~ 0.059 # from FA median 0.79, IQR 0.26 (sd_log 0.243)
    etaltlag ~ 1.022  # from Tlag1 median 1.08, IQR 1.59 (sd_log 1.011); single BSV eta on the switched lag

    # ----- Residual error -----
    # Pmetrics additive (lambda) error model with unprinted assay error
    # polynomials (final-cycle lambda 1.26). A 15% proportional residual is a
    # documented stand-in for the vignette's stochastic simulation (Errata);
    # not an Asberg 2013 estimate.
    propSd <- 0.15
    label("Proportional residual error; placeholder, assay error polynomials unprinted (fraction)") # Asberg 2013 used a Pmetrics lambda model with unprinted assay polynomials; see Errata
  })

  model({
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * (FFM / 59)^cov_ffm_cl * (HCT / 36)^cov_hct_cl
    vc <- exp(lvc + etalvc) * (BMI / 26)^cov_bmi_vc * (HCT / 36)^cov_hct_vc
    q  <- exp(lq + etalq) * (FFM / 59)^cov_ffm_cl * (HCT / 36)^cov_hct_q
    vp <- exp(lvp + etalvp) * (FFM / 59)^cov_ffm_vp * (HCT / 36)^cov_hct_vp

    fdepot <- exp(lfdepot + etalfdepot)

    tlag <- (exp(ltlag1) * (POD <= 7) +
      exp(ltlag2) * (POD > 7 & POD <= 28) +
      exp(ltlag_late) * (POD > 28)) * (FFM / 59)^cov_ffm_tlag * exp(etaltlag)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-                                k12 * central - k21 * peripheral1

    f(depot)   <- fdepot
    alag(depot) <- tlag

    # Whole-blood tacrolimus concentration in ug/L = 1000 * amount(mg) / V/F(L).
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
