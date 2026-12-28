Langenhorst_2020_busulfan <- function() {
  description <- "Semi-mechanistic two-compartment IV popPK model for busulfan in children and adults (0.16-73 years) receiving targeted once-daily busulfan conditioning before allogeneic hematopoietic cell transplantation, in which a baseline-normalised glutathione pool multiplies busulfan elimination and is depleted in proportion to busulfan metabolism, so clearance falls gradually over the 4-day course; body-weight-dependent allometric exponent on CL, estimated exponent on V1, fixed exponents on V2 and Q (reference 43 kg), and a depletion scaling factor that rises linearly with age above 40 years (Langenhorst 2020, final model)."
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
    AGE = list(
      description = "Age at hematopoietic cell transplantation",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed. Acts only above 40 years, through a linear increase of the glutathione depletion scaling factor: sdep = sdep_gsh * (1 + cov_age_sdep_gsh * max(AGE - 40, 0)) (Equation 7; 'slopeage was assumed to be 0 below 40 years of age'). Table 1: median 14 years, range 0.16-73 years.",
      source_name = "age"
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
      notes = "Per-sample. Selects the proportional residual SD: 9.1% for HPLC-UV (ASSAY_LCMSMS = 0) and 6.6% for LC-MS (ASSAY_LCMSMS = 1) (Table 2). HPLC-UV (Bleyzac / Vassal methods) was used only for children treated before September 2008; all other samples were quantified by the validated LC-MS method of Langman et al. (Methods, Procedures). The paper writes LC-MS; it is the mass-spectrometric arm of a chromatographic contrast, which is what this canonical encodes.",
      source_name = "(assay method; no column name printed)"
    )
  )

  compartmentData <- list(
    central = list(analyte = "busulfan", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "busulfan", units = "mg", specimen = "plasma", verified = TRUE),
    gsh_pool = list(
      analyte = "glutathione",
      units = "(relative to baseline; dimensionless, initialised at 1)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariatesDataExcluded <- list(
    ATG = list(
      description = "Rabbit antithymocyte globulin serotherapy, tested as a surrogate for paracetamol co-administration",
      units = "(binary)",
      type = "binary",
      notes = "Tested on the time-dependent decline of clearance (the glutathione depletion term); 'no improvement in the model was found' (Results, Semi-mechanistic model)."
    )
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
    notes = "Routine TDM data, September 2005 to January 2017 (Methods, Patients; Table 1). Samples typically 5 min and 1, 2 and 3 h after the end of infusion on days 1 and/or 2 and day 4, with 4-20 h samples in a subset; median 15 samples per patient (range 5-24). Busulfan was combined with fludarabine (+/- clofarabine) or cyclophosphamide; 78% received rATG. Table 1 counts 387 patient-transplantation combinations (one patient transplanted twice)."
  )

  ini({
    # Structural parameters at the 43 kg reference (Table 2, 'Fixed effects:
    # Semi-mechanistic model').
    lcl <- log(7.61); label("Busulfan clearance at time zero, 43 kg reference (L/h)")    # Table 2 'CL at T = 0 (L/h/43 kg)' = 7.61
    lvc <- log(23.3); label("Central volume of distribution V1, 43 kg reference (L)")    # Table 2 'V 1 (L/43 kg)' = 23.3
    lvp <- log(4.73); label("Peripheral volume of distribution V2, 43 kg reference (L)") # Table 2 'V 2 (L/43 kg)' = 4.73
    lq <- log(5.9); label("Intercompartmental clearance Q, 43 kg reference (L/h)")       # Table 2 'Q (L/h/43 kg)' = 5.9

    # Body-weight-dependent exponent on CL (Equation 2): exponent = l * WT^p.
    cov_wt_cl_bdecoef <- 1.04; label("Coefficient l of the body-weight-dependent CL exponent (unitless)") # Table 2 'Exponent1 CL: l' = 1.04
    cov_wt_cl_bdeexp <- -0.14; label("Power p of the body-weight-dependent CL exponent (unitless)")       # Table 2 'Exponent2 CL: p' = -0.14
    cov_wt_vc <- 0.863; label("Allometric exponent on V1 (unitless)")                                     # Table 2 'Exponent V 1' = 0.863
    cov_wt_vp <- fixed(1); label("Allometric exponent on V2 (unitless)")                                  # Methods: V2 scaled with a fixed exponent of 1
    cov_wt_q <- fixed(0.75); label("Allometric exponent on Q (unitless)")                                 # Methods: Q scaled with a fixed exponent of 0.75

    # Glutathione-pool coupling (Equations 3, 6, 7).
    sdep_gsh <- 0.00259; label("Scaling factor coupling busulfan metabolism to glutathione depletion, age <= 40 years (L/mg)") # Table 2 'S GSH (h/mg, age <= 40 years)' = 0.00259
    cov_age_sdep_gsh <- 0.0419; label("Proportional increase of the depletion scaling factor per year of age above 40 (1/year)") # Table 2 'Age effect (proportional/year, age > 40 years)' = 0.0419

    # Between-subject variability. Table 2 reports %CV; omega^2 = log(CV^2 + 1).
    # Covariance = correlation * sqrt(omega2_CL * omega2_V1).
    etalcl + etalvc ~ c(0.037320, 0.018149, 0.018865) # Table 2 IIV CL 19.5%, IIV V1 13.8%, correlation 68.4%
    etalvp ~ 0.078623                                 # Table 2 IIV V2 28.6%

    # Inter-occasion variability on CL and V1, one occasion per conditioning day.
    etaiov_cl_1 ~ 0.014535        # Table 2 IOV CL 12.1% -> log(1 + 0.121^2)
    etaiov_cl_2 ~ fixed(0.014535) # same magnitude for every occasion
    etaiov_cl_3 ~ fixed(0.014535) # same magnitude for every occasion
    etaiov_cl_4 ~ fixed(0.014535) # same magnitude for every occasion
    etaiov_vc_1 ~ 0.013138        # Table 2 IOV V1 11.5% -> log(1 + 0.115^2)
    etaiov_vc_2 ~ fixed(0.013138) # same magnitude for every occasion
    etaiov_vc_3 ~ fixed(0.013138) # same magnitude for every occasion
    etaiov_vc_4 ~ fixed(0.013138) # same magnitude for every occasion

    # Proportional residual error, one magnitude per bioanalytical method.
    propSd_hplc <- 0.091; label("Proportional residual SD, HPLC-UV samples (fraction)") # Table 2 'Proportional error (HPLC)' = 9.1%
    propSd_lcmsms <- 0.066; label("Proportional residual SD, LC-MS samples (fraction)") # Table 2 'Proportional error (LC-MS)' = 6.6%
  })

  model({
    # Inter-occasion variability: one occasion per conditioning day.
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    iov_cl <- oc1 * etaiov_cl_1 + oc2 * etaiov_cl_2 + oc3 * etaiov_cl_3 + oc4 * etaiov_cl_4
    iov_vc <- oc1 * etaiov_vc_1 + oc2 * etaiov_vc_2 + oc3 * etaiov_vc_3 + oc4 * etaiov_vc_4

    # Size relationships referenced to 43 kg. The CL exponent varies with raw
    # body weight (Equation 2): 1.04 * WT^-0.14 runs from 0.87 at 3.7 kg down
    # to 0.53 at 130 kg.
    wt_ratio <- WT / 43
    cov_wt_cl_bde <- cov_wt_cl_bdecoef * WT^cov_wt_cl_bdeexp

    cl <- exp(lcl + etalcl + iov_cl) * wt_ratio^cov_wt_cl_bde
    vc <- exp(lvc + etalvc + iov_vc) * wt_ratio^cov_wt_vc
    vp <- exp(lvp + etalvp) * wt_ratio^cov_wt_vp
    q <- exp(lq) * wt_ratio^cov_wt_q

    # Age raises the depletion scaling factor linearly above 40 years only
    # (Equation 7).
    sdep <- sdep_gsh * (1 + cov_age_sdep_gsh * max(AGE - 40, 0))

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Glutathione pool, normalised to 1 at baseline. It multiplies busulfan
    # elimination (Equation 3) and is depleted by the busulfan metabolic flux
    # kel * gsh_pool * central, scaled by sdep / V1 (Equation 6). Synthesis and
    # baseline turnover are neglected, as the paper assumes, so the pool never
    # recovers between doses. Equation 6 is printed without a minus sign; the
    # paper's text ('busulfan-dependent depletion', 'net relevant GSH reduction
    # of 0.26% per hour') and the falling clearance of its Figure 3 both
    # require depletion, which is what is encoded here.
    gsh_pool(0) <- 1
    d/dt(central) <- -(kel * gsh_pool + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(gsh_pool) <- -(sdep / vc) * gsh_pool * kel * central

    Cc <- central / vc
    propSd <- ASSAY_LCMSMS * propSd_lcmsms + (1 - ASSAY_LCMSMS) * propSd_hplc
    Cc ~ prop(propSd)
  })
}
