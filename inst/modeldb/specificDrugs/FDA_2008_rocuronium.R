FDA_2008_rocuronium <- function() {
  description <- "Two-compartment population PK model with zero-order input for intravenous rocuronium in pediatric surgical patients from term neonates to adolescents, with linear body-weight scaling of all parameters and an additive age-decaying component of central volume (FDA NDA 020214/S-030 pediatric review, 2008)"
  reference <- "U.S. Food and Drug Administration. NDA 020214/S-030 (Zemuron, rocuronium bromide injection) Pediatric Clinical Pharmacology Review (BPCA), reviewer Srikanth C. Nallani, signed June 23-24, 2008; decision date August 28, 2008. Sponsor (Organon USA Inc.) population PK analysis of trials 021-048 and 021-049, Section 5 'Population Pharmacokinetic Analysis' (review pages 35-44). https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/020214s030_Rocuronium_Clinpharm_BPCA.pdf"
  vignette <- "FDA_2008_rocuronium"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear scaling (allometric exponent fixed to 1) of CL, Q, V2 and the weight-proportional component of Vc, reference 70 kg (review page 38 text; Vc equation page 39). Age-group median body weights 3.1 (neonates), 5.8 (infants), 9.0 (toddlers), 19.4 (children) and 54.4 kg (adolescents) (review page 44).",
      source_name = "bw"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters only the additive, weight-independent component of Vc as B * exp(A * AGE), uncentred, so the component equals B at birth and has decayed to about 1% of B by 10 years (Vc equation, review page 39). Age-group median ages 0.015, 0.22, 0.85, 5.6 and 14.9 years (review page 44).",
      source_name = "age"
    )
  )

  compartmentData <- list(
    central = list(analyte = "rocuronium", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "rocuronium", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 146L,
    n_studies = 2L,
    age_range = "Term neonates (birth to < 28 days) to adolescents (11 to <= 17 years)",
    age_median = "Age-group medians 0.015, 0.22, 0.85, 5.6 and 14.9 years (review page 44)",
    weight_median = "Age-group medians 3.1, 5.8, 9.0, 19.4 and 54.4 kg (review page 44)",
    age_group_counts = "14 term neonates, 9 infants (28 days to <= 3 months), 29 toddlers (3 months to <= 2 years), 41 children (2 to <= 11 years) and 53 adolescents (11 to <= 17 years) (review page 37)",
    disease_state = "Pediatric patients under general anaesthesia (sevoflurane / nitrous oxide induction) receiving rocuronium for neuromuscular blockade during surgery",
    dose_range = "Trial 021-048: intubating IV bolus 0.6 or 1.0 mg/kg, then maintenance boluses of 0.15 mg/kg at each reappearance of T3 or a maintenance infusion started at 10 ug/kg/min and titrated by 2.0-5.0 ug/kg/min. Trial 021-049: one IV bolus of 0.45, 0.6 or 1.0 mg/kg (review page 2).",
    sampling = "Sparse: predose, 2 (or 4) min, 15 or 30 min and 60 or 120 min after dose in 021-049; 2 min after dose, before the first maintenance bolus and 60 or 120 min after the last bolus or end of infusion in 021-048 (review page 2)",
    regions = "Not stated in the review",
    notes = "Population PK model fitted by the sponsor (Organon USA Inc.) in NONMEM VI with FOCE-I and reviewed by the FDA Office of Clinical Pharmacology (Division of Clinical Pharmacology II). Final model = run 103 of the model-building table (review page 38)."
  )

  ini({
    # Final-model estimates, 'Summary of rocuronium PK parameters based on final
    # model' table, review page 44 (labelled 'Table 4' in the text on page 39),
    # given for a hypothetical 70 kg subject. The central volume is ADDITIVE
    # (review page 39 equation):
    #   Vc = 6.23 * (bw / 70)^1 + 0.779 * exp(-0.463 * age)
    lcl <- log(20.5)
    label("Clearance at 70 kg (L/h)") # Review p.44 table: CL = 20.5 L/hr (RSE 4.3%, 95% CI 18.9-22.4)
    lvc_wtslope <- log(6.23)
    label("Weight-proportional component of the central volume at 70 kg (L)") # Review p.44 table: Vc = 6.23 L (RSE 7.8%); p.39 equation term 6.23 * (bw/70)^1
    lvc <- log(0.779)
    label("Weight-independent, age-decaying component of the central volume at age 0 (L)") # Review p.44 table: B = 0.779 L (RSE 16.9%, 95% CI 0.614-1.02); p.39 equation term 0.779 * exp(-0.463 * age)
    cov_age_vc <- -0.463
    label("Exponential age coefficient of the weight-independent central-volume component (1/year)") # Review p.44 table: A = -0.463 (RSE 36.5%, 95% CI -2.191 to -0.006); p.39 equation exp(-0.463 * age)
    lq <- log(10.7)
    label("Intercompartmental clearance at 70 kg (L/h)") # Review p.44 table: Q = 10.7 L/hr (RSE 31.0%, 95% CI 7.16-39.51)
    lvp <- log(5.95)
    label("Peripheral volume at 70 kg (L)") # Review p.44 table: V2 = 5.95 L (RSE 8.1%, 95% CI 5.270-7.873)

    # Allometric exponents fixed to 1 in the final model (review p.38: 'scaled
    # using allometric scaling based on body weight with the allometric
    # coefficients set to 1'; run 103 'CL,Q~1; Vc,V2~1').
    cov_wt_cl <- fixed(1)
    label("Body-weight exponent on CL and Q (unitless)") # Review p.38 text and model-building table run 103: CL,Q~1
    cov_wt_vc_vp <- fixed(1)
    label("Body-weight exponent on the weight-proportional Vc component and on V2 (unitless)") # Review p.38-39: Vc,V2~1; p.39 equation (bw/70)^1

    # Inter-individual variability (exponential, diagonal omega). Variances as
    # printed; the 'IIV (%)' column is sqrt(variance) (42.9% = sqrt(0.184)).
    etalcl ~ 0.184 # Review p.44 table: omega1^2 (CL) = 0.184, IIV 42.9%; shrinkage 8.5% (p.39)
    etalvc ~ 0.0982 # Review p.44 table: omega2^2 (Vc) = 0.0982, IIV 31.3%; shrinkage 34.7% (p.39); applied to the total Vc

    # Residual error: proportional, sigma^2 = 0.108 printed with 'CV (%)' 32.8.
    propSd <- 0.3286
    label("Proportional residual error (fraction)") # Review p.44 table: sigma1^2 (proportional) = 0.108, CV 32.8%; sqrt(0.108) = 0.3286
  })
  model({
    # Individual parameters; all scaled linearly to a 70 kg reference.
    wt_ratio <- WT / 70
    cl <- exp(lcl + etalcl) * wt_ratio^cov_wt_cl
    q <- exp(lq) * wt_ratio^cov_wt_cl
    vp <- exp(lvp) * wt_ratio^cov_wt_vc_vp
    # Additive central volume (review p.39 equation); the Vc random effect
    # multiplies the whole volume.
    vc <- (exp(lvc_wtslope) * wt_ratio^cov_wt_vc_vp + exp(lvc) * exp(cov_age_vc * AGE)) * exp(etalvc)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Zero-order (infusion) or bolus input into the central compartment.
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg, volume in L: mg/L x 1000 = ng/mL (the units of the review's
    # concentration plots).
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
