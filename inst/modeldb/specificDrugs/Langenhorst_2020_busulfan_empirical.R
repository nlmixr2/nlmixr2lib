Langenhorst_2020_busulfan_empirical <- function() {
  description <- "Empirical two-compartment IV popPK model for busulfan in children and adults (0.16-73 years) receiving targeted once-daily busulfan conditioning before allogeneic hematopoietic cell transplantation, with a stepwise 6.8% lower clearance from conditioning day 2 onwards; body-weight-dependent allometric exponent on CL, estimated exponent on V1, fixed exponents on V2 and Q (reference 43 kg). The expanded Bartelink 2012 model re-estimated as the comparator for the semi-mechanistic glutathione model (Langenhorst 2020, empirical model)."
  reference <- "Langenhorst JB, Boss J, van Kesteren C, Lalmohamed A, Kuball J, Boelens JJ, Huitema ADR, van Maarseveen EM. A semi-mechanistic model based on glutathione depletion to describe intra-individual reduction in busulfan clearance. Br J Clin Pharmacol. 2020;86(8):1499-1508. doi:10.1111/bcp.14256"
  vignette <- "Langenhorst_2020_busulfan"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description = "Body weight at hematopoietic cell transplantation",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed. Reference weight 43 kg for every size relationship (Table 2 units 'L/43 kg', 'L/h/43 kg'; Equation 2). CL uses a body-weight-dependent exponent, (WT/43)^(cov_wt_cl_bdecoef * WT^cov_wt_cl_bdeexp), with the inner WT in raw kg exactly as Equation 2 prints it; V1 uses an estimated constant exponent; V2 and Q use fixed exponents of 1 and 0.75. Table 1: median 50 kg, range 3.7-130 kg.",
      source_name = "BW"
    ),
    DAY2 = list(
      description = "Conditioning-day indicator: 1 = day 2 or later of busulfan conditioning, 0 = day 1",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (conditioning day 1)",
      notes = "Time-varying. Gates the stepwise clearance decrement, cl * (1 - cov_day2_cl * DAY2) ('A stepwise effect of time on clearance was estimated using separate values for day = 1 and day > 1', Methods). With once-daily dosing from t = 0, DAY2 = as.integer(t >= 24).",
      source_name = "(day of conditioning; no column name printed)"
    ),
    OCC = list(
      description = "Conditioning-day occasion index for inter-occasion variability on CL and V1",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "One occasion per day of busulfan conditioning, OCC = 1, 2, 3, 4 for the four once-daily 3-h infusions (Methods: 'goodness-of-fit plots stratified for different days (occasions)'). Records outside a defined occasion should carry OCC = 0, which zeroes every indicator and leaves CL and V1 at their between-subject values.",
      source_name = "OCC"
    ),
    ASSAY_LCMSMS = list(
      description = "Bioanalytical method indicator: 1 = liquid chromatography with mass-spectrometric detection, 0 = HPLC with ultraviolet detection",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (HPLC-UV)",
      notes = "Per-sample. Selects the proportional residual SD: 9% for HPLC-UV (ASSAY_LCMSMS = 0) and 6.6% for LC-MS (ASSAY_LCMSMS = 1) (Table 2). HPLC-UV was used only for children treated before September 2008; all other samples were quantified by the validated LC-MS method of Langman et al. (Methods, Procedures).",
      source_name = "(assay method; no column name printed)"
    )
  )

  compartmentData <- list(
    central = list(analyte = "busulfan", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "busulfan", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 385,
    n_studies = 1,
    n_centers = 1,
    n_observations = 3994,
    age_range = "0.16-73 years (median 14; 41% 0-12 years, 24% 12-20 years, 35% adults)",
    weight_range = "3.7-130 kg (median 50)",
    sex_female_pct = 40,
    disease_state = "Children and adults undergoing (non)myeloablative conditioning before allogeneic hematopoietic cell transplantation (leukemia 46%, benign disorders 34%, MDS 8.5%, plasma cell disorders 6.2%, lymphoma 4.9%)",
    dose_range = "Once-daily 3-h IV infusion on 4 consecutive days, dosed by a body-weight algorithm and therapeutic drug monitoring to a cumulative 4-day AUC of 90 mg*h/L (current target), 80, 60 (reduced intensity) or 30 mg*h/L (Fanconi anaemia)",
    regions = "Netherlands (University Medical Centre Utrecht)",
    notes = "Same dataset as the semi-mechanistic model Langenhorst_2020_busulfan (Methods, Patients; Table 1). Routine TDM data, September 2005 to January 2017; median 15 samples per patient (range 5-24)."
  )

  ini({
    # Structural parameters at the 43 kg reference (Table 2, 'Fixed effects:
    # Empirical model').
    lcl <- log(7.58); label("Busulfan clearance on conditioning day 1, 43 kg reference (L/h)") # Table 2 'Clearance at day 1 (L/h/43 kg)' = 7.58
    lvc <- log(23.4); label("Central volume of distribution V1, 43 kg reference (L)")          # Table 2 'V 1 (L/43 kg)' = 23.4
    lvp <- log(4.83); label("Peripheral volume of distribution V2, 43 kg reference (L)")       # Table 2 'V 2 (L/43 kg)' = 4.83
    lq <- log(5.6); label("Intercompartmental clearance Q, 43 kg reference (L/h)")             # Table 2 'Q (L/h/43 kg)' = 5.6

    # Body-weight-dependent exponent on CL (Equation 2): exponent = l * WT^p.
    cov_wt_cl_bdecoef <- 1.03; label("Coefficient l of the body-weight-dependent CL exponent (unitless)") # Table 2 'Exponent1 CL: l' = 1.03
    cov_wt_cl_bdeexp <- -0.138; label("Power p of the body-weight-dependent CL exponent (unitless)")      # Table 2 'Exponent2 CL: p' = -0.138
    cov_wt_vc <- 0.869; label("Allometric exponent on V1 (unitless)")                                     # Table 2 'Exponent V 1' = 0.869
    cov_wt_vp <- fixed(1); label("Allometric exponent on V2 (unitless)")                                  # Methods: V2 scaled with a fixed exponent of 1
    cov_wt_q <- fixed(0.75); label("Allometric exponent on Q (unitless)")                                 # Methods: Q scaled with a fixed exponent of 0.75

    # Stepwise time effect on CL.
    cov_day2_cl <- 0.0676; label("Fractional decrement of CL from conditioning day 2 onwards (fraction)") # Table 2 'CLdecrement after day1 (%)' = 0.0676; Results: '7% (95% CI: 5-8%) lower than day 1'

    # Between-subject variability. Table 2 reports %CV; omega^2 = log(CV^2 + 1).
    # Covariance = correlation * sqrt(omega2_CL * omega2_V1).
    etalcl + etalvc ~ c(0.036945, 0.019774, 0.018865) # Table 2 IIV CL 19.4%, IIV V1 13.8%, correlation 74.9%
    etalvp ~ 0.072391                                 # Table 2 IIV V2 27.4%

    # Inter-occasion variability on CL and V1, one occasion per conditioning day.
    etaiov_cl_1 ~ 0.015259        # Table 2 IOV CL 12.4% -> log(1 + 0.124^2)
    etaiov_cl_2 ~ fixed(0.015259) # same magnitude for every occasion
    etaiov_cl_3 ~ fixed(0.015259) # same magnitude for every occasion
    etaiov_cl_4 ~ fixed(0.015259) # same magnitude for every occasion
    etaiov_vc_1 ~ 0.014297        # Table 2 IOV V1 12% -> log(1 + 0.12^2)
    etaiov_vc_2 ~ fixed(0.014297) # same magnitude for every occasion
    etaiov_vc_3 ~ fixed(0.014297) # same magnitude for every occasion
    etaiov_vc_4 ~ fixed(0.014297) # same magnitude for every occasion

    # Proportional residual error, one magnitude per bioanalytical method.
    propSd_hplc <- 0.09; label("Proportional residual SD, HPLC-UV samples (fraction)")  # Table 2 'Proportional error (HPLC)' = 9%
    propSd_lcmsms <- 0.066; label("Proportional residual SD, LC-MS samples (fraction)") # Table 2 'Proportional error (LC-MS)' = 6.6%
  })

  model({
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    iov_cl <- oc1 * etaiov_cl_1 + oc2 * etaiov_cl_2 + oc3 * etaiov_cl_3 + oc4 * etaiov_cl_4
    iov_vc <- oc1 * etaiov_vc_1 + oc2 * etaiov_vc_2 + oc3 * etaiov_vc_3 + oc4 * etaiov_vc_4

    # Size relationships referenced to 43 kg; the CL exponent varies with raw
    # body weight (Equation 2).
    wt_ratio <- WT / 43
    cov_wt_cl_bde <- cov_wt_cl_bdecoef * WT^cov_wt_cl_bdeexp

    cl <- exp(lcl + etalcl + iov_cl) * wt_ratio^cov_wt_cl_bde * (1 - cov_day2_cl * DAY2)
    vc <- exp(lvc + etalvc + iov_vc) * wt_ratio^cov_wt_vc
    vp <- exp(lvp + etalvp) * wt_ratio^cov_wt_vp
    q <- exp(lq) * wt_ratio^cov_wt_q

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    propSd <- ASSAY_LCMSMS * propSd_lcmsms + (1 - ASSAY_LCMSMS) * propSd_hplc
    Cc ~ prop(propSd)
  })
}
