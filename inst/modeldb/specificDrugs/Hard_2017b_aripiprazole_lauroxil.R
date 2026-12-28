Hard_2017b_aripiprazole_lauroxil <- function() {
  description <- "Joint parent-metabolite population PK model for aripiprazole and dehydro-aripiprazole after intramuscular aripiprazole lauroxil (lagged zero-order input) and oral aripiprazole (first-order input), with two-compartment disposition for each analyte, in adults with schizophrenia"
  reference <- paste(
    "Hard ML, Mills RJ, Sadler BM, Turncliff RZ, Citrome L (2017).",
    "Aripiprazole Lauroxil: Pharmacokinetic Profile of This Long-Acting Injectable",
    "Antipsychotic in Persons With Schizophrenia.",
    "J Clin Psychopharmacol 37(3):289-295. doi:10.1097/JCP.0000000000000691.",
    "Parameter estimates from Supplemental Table 2 of Supplemental Digital Content 1;",
    "model structure from Figure 2 and the supplement section 'Description of Base Model'.",
    "The later 2-month-regimen model of the same group is",
    "modellib('Hard_2017_aripiprazole_lauroxil') (CNS Drugs, doi:10.1007/s40263-017-0447-7),",
    "which carries this model's Vp/F, Q/F and 70 kg weight centring.",
    sep = " "
  )
  vignette <- "Hard_2017b_aripiprazole_lauroxil"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  # Supplemental Table 2 prints the typical values on the natural scale; the
  # supplement says the model was mu-referenced with exponential IIV, so the
  # structural values are log()-wrapped here and carry exponential etas. The
  # three covariate multipliers (FIM FORM1, ALAG FORM1, CL/F PMs) have 95% CIs
  # that are symmetric on the log scale around the printed value, i.e. they are
  # exp(theta) multipliers 'in reference to' the base value.

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Subject-level, baseline. Power effect on the aripiprazole central apparent volume",
        "VC/F with the exponent fixed at 1.0 and the weight centred at 70 kg (Supplemental",
        "Table 2 row 'WT on VC/F' = 1.00 with no uncertainty, footnote 'power effect = VC/F *",
        "(WT/70)^1.0'; supplement section 'Final Model', 'VC/F = 268 * (WT/70)^1.0').",
        "Weight on CL/F was tested and removed (Supplemental Table 1). The PopPK dataset",
        "spanned 43-144 kg, median 81.7 kg."
      ),
      source_name = "WT"
    ),
    CYP2D6_PM = list(
      description = "CYP2D6 poor-metabolizer phenotype indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (extensive, intermediate or unknown CYP2D6 metabolizer status)",
      notes = paste(
        "Subject-level. Multiplicative effect on aripiprazole apparent clearance: CL/F in",
        "poor metabolizers = 0.767 x the non-PM value (Supplemental Table 2 row 'CL/F PMs' =",
        "0.767, footnote 'In reference to CL/F non-PM'; main text '20% decrease', supplement",
        "'23% lower'). Phenotype from genotype: PM = two non-functioning alleles,",
        "intermediate = one non-functioning and one normal allele, extensive = any other",
        "combination (main text Methods). Intermediate and unknown metabolizers share the",
        "non-PM reference."
      ),
      source_name = "CYP2D6 phenotype (PM vs non-PM)"
    ),
    FORM_ARIPIPRAZOLELAUROXIL_F1 = list(
      description = "Aripiprazole lauroxil early clinical Formulation 1 indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Formulation 2, the commercial formulation)",
      notes = paste(
        "Subject-level. 1 = the injection used Formulation 1, given only in the first",
        "clinical study (single-ascending-dose study ALK9072-001); 0 = Formulation 2, used in",
        "the other four studies and marketed. Multiplies the IM bioavailability by 1.57 and",
        "the IM lag time by 0.247 (Supplemental Table 2 rows 'FIM FORM1' and 'ALAG FORM 1',",
        "footnotes 'In reference to FIM FORM2' / 'In reference to ALAG FORM2'). Set to 0 for",
        "any simulation of the marketed product."
      ),
      source_name = "Formulation (Formulation 1 vs Formulation 2)"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "aripiprazole", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "aripiprazole", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "aripiprazole", units = "mg", specimen = "plasma", verified = TRUE),
    central_dhari = list(analyte = "dehydro-aripiprazole", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_dhari = list(analyte = "dehydro-aripiprazole", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 616,
    n_studies = 5,
    age_range = "adults (per-study median age 40-47 years)",
    age_median = "per-study medians 45, 46, 45.5, 47 and 40 years (Table 1)",
    weight_range = "43-144 kg",
    weight_median = "81.7 kg",
    sex_female_pct = 30,
    disease_state = "schizophrenia (chronic stable in the four phase 1 studies; acute exacerbation in the phase 3 study)",
    dose_range = paste(
      "aripiprazole lauroxil 221-882 mg IM single or every 4 weeks (gluteal or deltoid),",
      "modelled as aripiprazole equivalents (441, 662 and 882 mg = 300, 450 and 600 mg);",
      "oral aripiprazole 10 mg once daily for 5 days or 15 mg once daily for 21 days"
    ),
    regions = "not reported (multicenter)",
    notes = paste(
      "21,620 aripiprazole and dehydro-aripiprazole plasma concentrations from 616 patients",
      "in four phase 1 studies (ALK9072-001, n = 40; -002, n = 84; -101, n = 46; -102,",
      "n = 39) and the phase 3 study ALK9072-003 (n = 407) (Table 1). The female share is",
      "derived from the per-study percent male in Table 1 (about 70% male overall). Lower",
      "limit of quantification 1.00 ng/mL; below-LLOQ data were handled with the M3 method.",
      "The phase 3 extension study (ALK9072-003EXT) was not part of the model data."
    )
  )

  ini({
    # ---- Oral aripiprazole input (Supplemental Table 2) ---------------------
    lka <- log(0.574)
    label("First-order absorption rate constant for oral aripiprazole; Ka (1/h)")
    # Supplemental Table 2 row 'Ka (h-1)' = 0.574 (%RSE 24.3; 95% CI 0.440-0.748)

    lfdepot <- fixed(log(1))
    label("Bioavailability of oral aripiprazole, the reference route; FPO (unitless)")
    # Supplemental Table 2 row 'FPO' = 1.00, footnote '*Fixed as 1.0'; its IIV is 0.

    # ---- Intramuscular aripiprazole lauroxil input ---------------------------
    lfdepot_im <- log(0.581)
    label("Bioavailability of IM aripiprazole lauroxil (Formulation 2) relative to oral aripiprazole; FIM (unitless)")
    # Supplemental Table 2 row 'FIM FORM 2' = 0.581 (%RSE 6.30; 95% CI 0.543-0.621),
    # footnote 'In reference to FPO'

    ld1 <- log(854)
    label("Duration of the zero-order aripiprazole input after an IM injection; D1 (h)")
    # Supplemental Table 2 row 'D1 (h)' = 854 (%RSE 0.387; 95% CI 812-898); 854 h = 35.6 days

    ltlag <- log(129)
    label("Lag time from IM injection to appearance of aripiprazole in the central compartment (Formulation 2); ALAG (h)")
    # Supplemental Table 2 row 'ALAG (h) FORM 2' = 129 (%RSE 1.17; 95% CI 116-144); 129 h = 5.4 days

    # ---- Aripiprazole disposition --------------------------------------------
    lcl <- log(2.02)
    label("Apparent clearance of aripiprazole in CYP2D6 non-poor-metabolizers; CL/F (L/h)")
    # Supplemental Table 2 row 'CL/F (L/h) non-PM' = 2.02 (%RSE 4.02; 95% CI 1.91-2.14)

    lvc <- log(268)
    label("Apparent central volume of aripiprazole at 70 kg; VC/F (L)")
    # Supplemental Table 2 row 'VC/F (L)' = 268 (%RSE 0.537; 95% CI 252-284)

    lq <- log(0.423)
    label("Apparent intercompartmental clearance of aripiprazole; Q/F (L/h)")
    # Supplemental Table 2 row 'Q/F (L/h)' = 0.423 (%RSE 7.37; 95% CI 0.374-0.479)

    lvp <- log(2122)
    label("Apparent peripheral volume of aripiprazole; VP/F (L)")
    # Supplemental Table 2 row 'VP/F (L)' = 2122 (%RSE 1.21; 95% CI 1772-2540)

    # ---- Dehydro-aripiprazole disposition (apparent, divided by fm) ----------
    lcl_dhari <- log(5.16)
    label("Apparent clearance of dehydro-aripiprazole; CLM/F/fm (L/h)")
    # Supplemental Table 2 row 'CLM/F/fm (L/h)' = 5.16 (%RSE 1.84; 95% CI 4.85-5.47)

    lvc_dhari <- log(354)
    label("Apparent central volume of dehydro-aripiprazole; VCM/F/fm (L)")
    # Supplemental Table 2 row 'VCM/F/fm (L)' = 354 (%RSE 0.756; 95% CI 324-388)

    lq_dhari <- log(0.868)
    label("Apparent intercompartmental clearance of dehydro-aripiprazole; QM/F/fm (L/h)")
    # Supplemental Table 2 row 'QM/F/fm (L/h)' = 0.868 (%RSE 74.6; 95% CI 0.705-1.07)

    lvp_dhari <- log(351)
    label("Apparent peripheral volume of dehydro-aripiprazole; VPM/F/fm (L)")
    # Supplemental Table 2 row 'VPM/F/fm (L)' = 351 (%RSE 1.86; 95% CI 284-433)

    # ---- Baseline (pre-first-dose) concentrations ----------------------------
    lc0 <- log(0.915)
    label("Baseline aripiprazole plasma concentration; ARI(0) (ng/mL)")
    # Supplemental Table 2 row 'ARI(0) (ng/mL)' = 0.915 (%RSE 134; 95% CI 0.725-1.15)

    lc0_dhari <- log(0.188)
    label("Baseline dehydro-aripiprazole plasma concentration; DHA(0) (ng/mL)")
    # Supplemental Table 2 row 'DHA(0) (ng/mL)' = 0.188 (%RSE 7.07; 95% CI 0.150-0.237)

    # ---- Covariate effects ---------------------------------------------------
    cov_wt_vc <- fixed(1)
    label("Power exponent of body weight on VC/F, centred at 70 kg (unitless)")
    # Supplemental Table 2 row 'WT on VC/F' = 1.00 with no uncertainty; supplement
    # 'with the power effect fixed at 1.0'.

    cov_cyp2d6_pm_cl <- 0.767
    label("Multiplicative effect of CYP2D6 poor-metabolizer status on CL/F (unitless)")
    # Supplemental Table 2 row 'CL/F PMs' = 0.767 (%RSE 22.7; 95% CI 0.682-0.863),
    # footnote 'In reference to CL/F non-PM'

    cov_form_f1_fdepot_im <- 1.57
    label("Multiplicative effect of Formulation 1 on IM bioavailability FIM (unitless)")
    # Supplemental Table 2 row 'FIM FORM1' = 1.57 (%RSE 21.6; 95% CI 1.29-1.89),
    # footnote 'In reference to FIM FORM2'

    cov_form_f1_tlag <- 0.247
    label("Multiplicative effect of Formulation 1 on the IM lag time ALAG (unitless)")
    # Supplemental Table 2 row 'ALAG FORM 1' = 0.247 (%RSE 12.3; 95% CI 0.176-0.346),
    # footnote 'In reference to ALAG FORM2'

    # ---- Inter-individual variability ----------------------------------------
    # Supplemental Table 2 'Inter-individual variability' Value column is the
    # omega^2 variance on the log scale: its CV% column equals 100*sqrt(Value)
    # for every row (Ka sqrt(4.36) = 2.09 -> 209%; D1 sqrt(0.247) = 0.497 -> 49.7%).
    etalka ~ 4.36 # Supplemental Table 2 Ka IIV variance 4.36 (CV 209%)
    etalfdepot_im ~ 0.394 # Supplemental Table 2 FIM IIV variance 0.394 (CV 62.8%)
    etald1 ~ 0.247 # Supplemental Table 2 D1 IIV variance 0.247 (CV 49.7%)
    etaltlag ~ 0.866 # Supplemental Table 2 ALAG IIV variance 0.866 (CV 93.1%)
    etalvc ~ 0.396 # Supplemental Table 2 VC/F IIV variance 0.396 (CV 62.9%)
    etalq ~ 1.16 # Supplemental Table 2 Q/F IIV variance 1.16 (CV 108%)
    etalvp ~ 1.74 # Supplemental Table 2 VP/F IIV variance 1.74 (CV 132%)
    etalq_dhari ~ 3.06 # Supplemental Table 2 QM/F/fm IIV variance 3.06 (CV 175%)
    etalvp_dhari ~ 0.938 # Supplemental Table 2 VPM/F/fm IIV variance 0.938 (CV 96.9%)

    # Correlated block CL/F, CLM/F/fm, VCM/F/fm. Variances: Supplemental Table 2
    # CL/F 0.329, CLM/F/fm 0.389, VCM/F/fm 0.685. Correlations: supplement
    # 'Final Model' reports CL/F-CLM/F/fm 0.892 and CLM/F/fm-VCM/F/fm 0.806 and
    # says only three correlations exceeded 0.7. CL/F-VCM/F/fm is not printed;
    # zero is not admissible (the 3x3 matrix is then not positive definite), so it
    # is set to 0.70, the value in the admissible range (0.452, 0.70] that
    # maximises the matrix determinant. Covariance = r * sqrt(var_i * var_j).
    etalcl + etalcl_dhari + etalvc_dhari ~ c(
      0.329,
      0.319108, 0.389,
      0.332308, 0.416059, 0.685
    )

    # Separate block for the two baselines (supplement: 'another separate block
    # for baseline ARI and DHA'). Variances: Supplemental Table 2 ARI(0) 2.55,
    # DHA(0) 2.16; correlation 0.784 (supplement 'Final Model');
    # covariance 0.784 * sqrt(2.55 * 2.16) = 1.83998.
    etalc0 + etalc0_dhari ~ c(
      2.55,
      1.83998, 2.16
    )

    # ---- Residual error ------------------------------------------------------
    propSd <- 0.261
    label("Proportional residual SD for aripiprazole (fraction)")
    # Supplemental Table 2 'sigma2prop aripiprazole' = 0.261 (CV 26.1%); the supplement
    # text reads 'two proportional residual error terms ... 26.1% and 22.1%', so the
    # printed 0.261 is the SD (a variance of 0.261 would be a 51% CV).

    propSd_dhari <- 0.221
    label("Proportional residual SD for dehydro-aripiprazole (fraction)")
    # Supplemental Table 2 'sigma2prop dehydro-aripiprazole' = 0.221 (CV 22.1%); SD as above.
  })

  model({
    # ---- 1. Individual parameters -------------------------------------------
    ka <- exp(lka + etalka)
    fdepot <- exp(lfdepot)
    fdepot_im <- exp(lfdepot_im + etalfdepot_im) * cov_form_f1_fdepot_im^FORM_ARIPIPRAZOLELAUROXIL_F1
    d1 <- exp(ld1 + etald1)
    tlag <- exp(ltlag + etaltlag) * cov_form_f1_tlag^FORM_ARIPIPRAZOLELAUROXIL_F1

    cl <- exp(lcl + etalcl) * cov_cyp2d6_pm_cl^CYP2D6_PM
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)

    cl_dhari <- exp(lcl_dhari + etalcl_dhari)
    vc_dhari <- exp(lvc_dhari + etalvc_dhari)
    q_dhari <- exp(lq_dhari + etalq_dhari)
    vp_dhari <- exp(lvp_dhari + etalvp_dhari)

    c0 <- exp(lc0 + etalc0)
    c0_dhari <- exp(lc0_dhari + etalc0_dhari)

    # ---- 2. Micro-constants --------------------------------------------------
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    kel_dhari <- cl_dhari / vc_dhari
    k12_dhari <- q_dhari / vc_dhari
    k21_dhari <- q_dhari / vp_dhari

    # ---- 3. ODE system -------------------------------------------------------
    # Figure 2: four IM depots and one oral depot feed the aripiprazole central
    # compartment. The four IM depots are one per injection (supplement 'Description
    # of Base Model') and share D1, ALAG and FIM, so their lagged zero-order inputs
    # superpose exactly onto a single lagged modelled-duration input to central:
    # IM dose records use cmt = "central" with rate = -2, which also allows more
    # than four injections. All aripiprazole clearance forms dehydro-aripiprazole
    # (supplement: 'It was assumed that all ARI was converted to DHA'), and the
    # metabolite parameters are apparent values divided by fm, so the full
    # cleared amount enters central_dhari with no molar or fm scaling.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(central_dhari) <- kel * central - kel_dhari * central_dhari -
      k12_dhari * central_dhari + k21_dhari * peripheral1_dhari
    d/dt(peripheral1_dhari) <- k12_dhari * central_dhari - k21_dhari * peripheral1_dhari

    # Baselines ARI(0) and DHA(0) enter as initial conditions that wash out with
    # each analyte's own disposition. ng/mL * L = ug, so /1000 gives mg.
    central(0) <- c0 * vc / 1000
    central_dhari(0) <- c0_dhari * vc_dhari / 1000

    # ---- 4. Route-specific input ---------------------------------------------
    f(depot) <- fdepot # oral aripiprazole, the FPO = 1 reference route
    f(central) <- fdepot_im # IM aripiprazole lauroxil (aripiprazole-equivalent mg)
    dur(central) <- d1
    alag(central) <- tlag

    # ---- 5. Observation and error --------------------------------------------
    # Amounts in mg and volumes in L give ug/mL; *1000 gives ng/mL.
    Cc <- 1000 * central / vc
    Cc_dhari <- 1000 * central_dhari / vc_dhari
    Cc ~ prop(propSd)
    Cc_dhari ~ prop(propSd_dhari)
  })
}
