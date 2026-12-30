Kerbusch_2004_topotecan_lactone <- function() {
  description <- "Two-compartment population PK model for topotecan lactone (the active closed-ring form) given as a 30-min IV infusion in adult cancer patients, coupled to landmark sigmoidal-Emax exposure-response models relating the per-course lactone AUC to the percentage decrease in absolute neutrophil count and in thrombocytes at nadir; estimated in combination with ifosfamide in a phase I trial (Kerbusch 2004). The apparent clearance and volumes are CL/F, V/F etc. with F the lactone fraction of total topotecan."
  reference <- paste(
    "Kerbusch T, Herben VMM, Rosing H, Huinink WWtB, Mathot RAA,",
    "Schellens JHM, Beijnen JH (2004).",
    "Phase I and pharmacokinetic study of the combination of topotecan and",
    "ifosfamide administered intravenously every 3 weeks.",
    "British Journal of Cancer 90(12):2268-2276.",
    "doi:10.1038/sj.bjc.6601861.",
    sep = " "
  )
  vignette <- "Kerbusch_2004_topotecan"
  units <- list(time = "h", dosing = "nmol", concentration = "nmol/L")

  # d/dt(auc) accumulates the running plasma AUC (nmol/L*h) that drives the
  # landmark exposure-response outputs; it is a bookkeeping integrator, not a
  # physiologic compartment.
  paper_specific_compartments <- c("auc")

  # Issue #482: analyte / specimen / state units per ODE state.
  compartmentData <- list(
    central = list(analyte = "topotecan lactone", units = "nmol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "topotecan lactone", units = "nmol", specimen = "plasma", verified = TRUE),
    auc = list(analyte = "topotecan lactone", units = "nmol/L*h", specimen = "not applicable", verified = TRUE)
  )

  covariateData <- list(
    OCC = list(
      description = "Treatment course (occasion): 1 = cycle 1, 2 = cycle 2. Pharmacokinetic and exposure-response sampling was performed in the first two 3-weekly courses.",
      units = "(categorical)",
      type = "categorical",
      reference_category = "n/a -- decomposed into occasion indicators that select the per-occasion eta on CL and on the exposure-response AUC50 terms",
      notes = "Carries the interoccasion variability reported by Kerbusch 2004 Table 6 (IOV on CL = 9%) and Table 8 (IOV on AUC50). Two occasions, one per course. Set OCC = 1 throughout for single-occasion simulation; an OCC value other than 1 or 2 switches every IOV term off (typical-occasion simulation).",
      source_name = "OCC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 36L,
    n_subjects_pk = 16L,
    n_subjects_pd = 23L,
    n_studies = 1L,
    age_range = "32 to 77 years",
    age_median = "57 years",
    sex_female_pct = 83,
    race_ethnicity = "not reported",
    disease_state = "Advanced/metastatic solid tumours refractory to standard therapy; predominantly ovarian cancer (61%), also non-small-cell lung, colon, gastric and other sites.",
    dose_range = "Topotecan 0.4 to 1.4 mg/m^2/day as a 30-min IV infusion daily for 3 or 5 consecutive days, in combination with ifosfamide 1.2 g/m^2/day as a 1-h IV infusion daily for 3 days, every 3 weeks. Recommended dose 1.0 mg/m^2/day x 3 days.",
    regions = "Netherlands (Antoni van Leeuwenhoek Hospital/Netherlands Cancer Institute, Amsterdam; University Medical Center Utrecht)",
    notes = "Open phase I dose-escalation trial; 36 patients, 144 courses. Topotecan lactone PK obtained in course 1 (n=16) and course 2 (n=15); exposure-response (percentage decrease in ANC / thrombocytes vs per-course lactone AUC) in 23 patients over courses 1 and 2. Baseline demographics from Kerbusch 2004 Table 1."
  )

  ini({
    # --- Topotecan lactone two-compartment PK (Kerbusch 2004 Table 6,
    #     'Topotecan lactone' columns). Apparent (CL/F, V/F, ...) with F the
    #     lactone fraction of total topotecan (see Discussion). Estimated in
    #     NONMEM V (FOCE) with proportional/exponential IIV and a combined
    #     proportional + additive residual error.
    lcl <- log(68.0)
    label("Apparent clearance CL/F of topotecan lactone (L/h)") # Kerbusch 2004 Table 6: CL = 68.0 L/h (s.e. 3.2)
    lvc <- log(29.5)
    label("Apparent central volume V/F of topotecan lactone (L)") # Kerbusch 2004 Table 6: V = 29.5 L (s.e. 1.2)
    lvp <- log(103.5)
    label("Apparent peripheral volume Vp/F of topotecan lactone (L)") # Kerbusch 2004 Table 6: Vp = Vss - V = 133 - 29.5 = 103.5 L (Vss = 133 L, s.e. 7)
    lq <- log(66.3)
    label("Apparent intercompartmental clearance Q/F of topotecan lactone (L/h)") # Kerbusch 2004 Table 6: Q = 66.3 L/h (s.e. 2.3)

    # IIV: proportional / exponential on log-scale; omega^2 = log(1 + CV^2).
    etalcl ~ 0.02528 # Kerbusch 2004 Table 6: IIV CL = 16% CV; omega^2 = log(1 + 0.16^2)
    etalvc ~ 0.04679 # Kerbusch 2004 Table 6: IIV V = 22% CV; omega^2 = log(1 + 0.22^2)
    etalvp ~ 0.02528 # Kerbusch 2004 Table 6: IIV on Vss = 16% CV (used as the peripheral-volume IIV because Vp is derived from Vss); omega^2 = log(1 + 0.16^2)
    etalq ~ 0.001599 # Kerbusch 2004 Table 6: IIV Q = 4% CV; omega^2 = log(1 + 0.04^2)

    # IOV on CL between courses 1 and 2 (shared variance per occasion).
    etaiov_cl_1 ~ 0.00807 # Kerbusch 2004 Table 6: IOV CL = 9% CV; omega^2 = log(1 + 0.09^2), occasion 1
    etaiov_cl_2 ~ fixed(0.00807) # Kerbusch 2004 Table 6: IOV CL = 9% CV; shared variance, occasion 2

    # Combined residual error on lactone plasma concentration (Kerbusch 2004
    # Table 6). The additive term is in nmol/L: the figures give topotecan in
    # nM and the long tail reaches ~0.006 nM (Figure 1), so the Table 6 'AE
    # (um)' label is a unit typo for nM; 0.150 uM would exceed most of the
    # observed data. See the vignette Errata.
    propSd <- 0.159
    label("Proportional residual error on lactone concentration (fraction)") # Kerbusch 2004 Table 6: P.E. = 15.9%
    addSd <- 0.150
    label("Additive residual error on lactone concentration (nmol/L)") # Kerbusch 2004 Table 6: A.E. = 0.150 (nmol/L; Table label 'um' is a unit typo, see Errata)

    # --- Landmark sigmoidal-Emax exposure-response: percentage decrease at
    #     nadir vs the per-course lactone AUC (Kerbusch 2004 Table 8,
    #     'Topotecan lactone' columns; modified Hill equation, Emax fixed to
    #     100% because the percentage decrease cannot exceed 100%). AUC50 is
    #     in nmol/L*h (figure axes read nM*h; the Table 8 'um' label is the
    #     same unit typo). The only variability on AUC50 is interoccasion.
    emax <- fixed(100)
    label("Maximum percentage decrease (%)") # Kerbusch 2004 Table 8: Emax = 100 fixed

    lauc50_anc <- log(105)
    label("Lactone AUC at 50% of the maximal decrease in ANC (nmol/L*h)") # Kerbusch 2004 Table 8: AUC50 (ANC) = 105 nM*h (s.e. 8)
    hill_anc <- 4.54
    label("Hill coefficient for the ANC decrease (unitless)") # Kerbusch 2004 Table 8: gamma (ANC) = 4.54 (s.e. 1.14)
    etaiov_auc50_anc_1 ~ 0.04679 # Kerbusch 2004 Table 8: IOV AUC50 (ANC) = 22% CV; omega^2 = log(1 + 0.22^2), occasion 1
    etaiov_auc50_anc_2 ~ fixed(0.04679) # shared variance, occasion 2

    lauc50_thr <- log(131)
    label("Lactone AUC at 50% of the maximal decrease in thrombocytes (nmol/L*h)") # Kerbusch 2004 Table 8: AUC50 (THR) = 131 nM*h (s.e. 11)
    hill_thr <- 1.77
    label("Hill coefficient for the thrombocyte decrease (unitless)") # Kerbusch 2004 Table 8: gamma (THR) = 1.77 (s.e. 0.58)
    etaiov_auc50_thr_1 ~ 0.15537 # Kerbusch 2004 Table 8: IOV AUC50 (THR) = 41% CV; omega^2 = log(1 + 0.41^2), occasion 1
    etaiov_auc50_thr_2 ~ fixed(0.15537) # shared variance, occasion 2
    # No residual error is estimated for the lactone thrombocyte decrease:
    # Kerbusch 2004 Results state RV and IIV were confounded (insufficient
    # data), so decTHR is returned as a deterministic prediction.
  })

  model({
    # Occasion indicators (course 1 / course 2).
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)

    # --- Individual PK parameters (log-normal IIV; IOV on CL).
    iov_cl <- oc1 * etaiov_cl_1 + oc2 * etaiov_cl_2
    cl <- exp(lcl + etalcl + iov_cl)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + etalvp)
    q <- exp(lq + etalq)

    # Micro-constants for the two-compartment system.
    k12 <- q / vc
    k21 <- q / vp
    kel <- cl / vc

    # Lactone plasma concentration (nmol/L).
    Cc <- central / vc

    # --- PK ODE system (two-compartment, IV into central) plus the running
    #     AUC integrator that drives the exposure-response outputs.
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(auc) <- Cc

    # --- Individual exposure-response AUC50 (IOV only, no IIV).
    iov_auc50_anc <- oc1 * etaiov_auc50_anc_1 + oc2 * etaiov_auc50_anc_2
    auc50_anc <- exp(lauc50_anc + iov_auc50_anc)
    iov_auc50_thr <- oc1 * etaiov_auc50_thr_1 + oc2 * etaiov_auc50_thr_2
    auc50_thr <- exp(lauc50_thr + iov_auc50_thr)

    # Percentage decrease at nadir as a function of the accumulated per-course
    # lactone AUC (modified Hill / sigmoidal-Emax, Emax fixed at 100%). These
    # are deterministic PD predictions (derived outputs); the small additive
    # residual errors Kerbusch 2004 Table 8 reports for the ANC relationship
    # (0.4%) are observation-level noise and are not encoded (the thrombocyte
    # residual was not estimable at all). The structural exposure-response,
    # including the interoccasion variability on AUC50, is retained.
    decANC <- emax * auc^hill_anc / (auc50_anc^hill_anc + auc^hill_anc)
    decTHR <- emax * auc^hill_thr / (auc50_thr^hill_thr + auc^hill_thr)

    # --- Residual error (plasma concentration is the fitted endpoint).
    Cc ~ add(addSd) + prop(propSd)
  })
}
