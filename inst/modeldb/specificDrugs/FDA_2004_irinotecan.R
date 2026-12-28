FDA_2004_irinotecan <- function() {
  description <- paste(
    "Joint five-compartment population PK model of intravenous irinotecan",
    "(CPT-11; three-compartment) and its active metabolite SN-38",
    "(two-compartment) in pediatric patients with solid tumors, developed and",
    "fitted by the FDA pharmacometrics reviewer (NDA 020571 SUPPL-21,",
    "approved 2004-06-24). Based on the adult structural model of Xie et al.",
    "(2002), all irinotecan clearance forms SN-38 on the apparent (CL/Fm,",
    "V/Fm) scale. Irinotecan peripheral volumes (V2, V3) and peripheral",
    "intercompartmental clearance (Q3) scale linearly with body weight",
    "(WT/40 kg), and irinotecan clearance scales as (WT/40)^0.46; V1, Q2, and",
    "SN-38 CL4/Fm, V4/Fm, and V5/Fm have no body-size covariate. Per the",
    "fitted NONMEM control stream in Appendix 1 (cptsnped_8_wt7b.out), SN-38",
    "intercompartmental clearance Q5 uses TVQ3 (175 * WT/40 L/h) rather than",
    "the declared fixed THETA(8) (1530 L/h), and SN-38 peripheral volume",
    "V5/Fm (71,600 L) and IIVs on Q5 and V5 are fixed to Xie et al. (2002)."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research. Clinical Pharmacology and Biopharmaceutics Review for",
    "Camptosar (irinotecan hydrochloride), NDA 020571 SUPPL-21 (SE8-021,",
    "Pediatric Supplement), approved June 24, 2004 (Primary Reviewer: Roshni",
    "Ramchandani, Ph.D.; Pharmacometrics Team Leader: Joga Gobburu, Ph.D.;",
    "Appendix C Pharmacometric Review, pp. 133-159, PDF pp. 93-119).",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/020571s021_irinotecan_Campostar-%20ClinPharmRev-2_BPCA.pdf.",
    "Structural backbone and fixed SN-38 peripheral parameters adapted from",
    "Xie R, Mathijssen RHJ, Sparreboom A, Verweij J, Karlsson MO. Clin",
    "Pharmacol Ther. 2002;72(3):265-275 (doi:10.1067/mcp.2002.126741); see",
    "modellib('Xie_2002_irinotecan')."
  )
  vignette <- "FDA_2004_irinotecan"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL"
  )

  dosing <- c("central")

  # Metabolite states hold amounts on the apparent (CL/Fm, V/Fm) scale of the
  # Xie 2002 backbone, absorbing the unidentifiable formation fraction Fm (and
  # molar-mass ratio) so central_sn38 / vc_sn38 * 1000 gives SN-38 plasma
  # concentration directly in ng/mL (doc pp. 136-137, 156-157).
  compartmentData <- list(
    central = list(analyte = "irinotecan", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "irinotecan", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "irinotecan", units = "mg", specimen = "tissue", verified = TRUE),
    central_sn38 = list(analyte = "SN-38", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_sn38 = list(analyte = "SN-38", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Normalized to 40 kg: linear scaling (WT / 40) on irinotecan V2, V3,",
        "and Q3 (and on SN-38 Q5 via Q5 = TVQ3 * exp(ETA(8)) in the fitted",
        "NONMEM code, Appendix 1 pp. 156-157), and power scaling",
        "(WT / 40)^0.46 on irinotecan CL. V1, Q2, CL4/Fm, V4/Fm, and V5/Fm",
        "carry no body-weight covariate (p. 137; Appendix 1 pp. 156-157).",
        "Weight range in Figure PM3a: approximately 8-113 kg."
      ),
      source_name = "WT"
    )
  )

  covariatesDataExcluded <- list(
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened on irinotecan and SN-38 PK parameters; body weight provided",
        "a lower objective function value than BSA on irinotecan, and neither",
        "BSA nor weight was significant for SN-38 (doc pp. 137, 142)."
      ),
      source_name = "BSA"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on irinotecan CL; not significant after accounting for body weight (doc p. 137, Figure PM3b).",
      source_name = "AGE"
    ),
    SEXF = list(
      description = "Sex (1 = female)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Screened on irinotecan CL; not significant after accounting for body weight (doc p. 137, Figure PM3c).",
      source_name = "SEX"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 109L,
    n_studies = 6L,
    n_observations = 1774L,
    age_range = "1-23.5 years (protocol eligibility 1 month to <22 years; Figure PM3b)",
    weight_range = "8-113 kg (reference 40 kg; Figure PM3a)",
    disease_state = paste(
      "Pediatric patients with refractory solid or CNS tumors (4 Phase 1",
      "studies: H6957, P9571, P9871, St. Jude; 1 Phase 2 study: P9761) and",
      "newly diagnosed Stage 4/Clinical Group IV rhabdomyosarcoma (Phase 2",
      "window study D9802)."
    ),
    dose_range = paste(
      "IV infusions (60 or 90 min) across three schedules: weekly x 4 every",
      "6 weeks (125-200 mg/m^2, H6957), daily x 5 every 3 weeks (30-130",
      "mg/m^2, P9571/P9871/P9761), and daily x 5 x 2 every 3 weeks (20-29",
      "mg/m^2, St. Jude/D9802)."
    ),
    regions = "United States and Canada (POG, COG, IRS-V, and St. Jude centers).",
    notes = paste(
      "Fitted by the FDA pharmacometrics reviewer using NONMEM (FO method,",
      "METH0 POSTHOC, ADVAN5 TRANS1, run cptsnped_8_wt7b.out: 109 subjects,",
      "1,774 total-concentration observations, OFV = 12015.686; Appendix 1,",
      "doc pp. 155-158). Across the 6 studies, 122 of 267 patients had PK",
      "evaluations (Table PM-I, doc p. 134); St. Jude measured lactone only.",
      "Prior pretreatment intensity (heavily vs less heavily pretreated,",
      "HPRE) was also screened on irinotecan CL and not retained (doc p. 137,",
      "Figure PM3d). Sequential fit: irinotecan parameters were estimated in",
      "Steps 1-2 and held constant in Step 3 while estimating SN-38 CL4/Fm,",
      "V4/Fm, their IIVs, and SN-38 additive residual error."
    )
  )

  ini({
    # ---------------------------------------------------------------
    # Irinotecan (CPT-11) structural parameters.
    # Estimated on the pediatric dataset in Steps 1-2 and held constant in
    # Step 3 (Appendix 1 cptsnped_8_wt7b.out, doc pp. 155, 157; Table PM-II,
    # doc p. 148). Reference body weight = 40 kg.
    # ---------------------------------------------------------------
    lvc <- log(6.36); label("Irinotecan central volume, V1 (L)") # Appendix 1 cptsnped_8_wt7b.out THETA(1) = 6.36 L (Table PM-II rounds to 6.4 L)
    lvp <- log(78.9); label("Irinotecan first peripheral volume at 40 kg, V2 (L)") # Appendix 1 THETA(2) = 78.9 L/40 kg; Table PM-II V2 = 78.9 L/40 kg
    lvp2 <- log(72.8); label("Irinotecan second peripheral volume at 40 kg, V3 (L)") # Appendix 1 THETA(3) = 72.8 L/40 kg; Table PM-II V3 = 72.8 L/40 kg
    lcl <- log(29.5); label("Irinotecan clearance at 40 kg, CL (L/h)") # Appendix 1 THETA(4) = 29.5 L/h/40 kg; Table PM-II CL = 29.5 L/hr/40 kg
    lq <- log(5.1); label("Irinotecan intercompartmental clearance to peripheral1, Q2 (L/h)") # Appendix 1 THETA(5) = 5.1 L/h (no WT scaling in $PK or p. 137); Table PM-II Q2 = 5.1
    lq2 <- log(175); label("Irinotecan intercompartmental clearance to peripheral2 at 40 kg, Q3 (L/h)") # Appendix 1 THETA(6) = 175 L/h/40 kg; Table PM-II Q3 = 175.0 L/hr/40 kg
    cov_wt_cl <- 0.46; label("Body-weight power exponent on irinotecan clearance, CL2 (unitless)") # Appendix 1 THETA(11) = 0.46; Table PM-II CL2 = 0.46

    # ---------------------------------------------------------------
    # SN-38 apparent structural parameters (divided by formation fraction Fm).
    # Estimated in Step 3 (Appendix 1 cptsnped_8_wt7b.out, doc pp. 155, 157;
    # Table PM-II, doc p. 148). Note: THETA(8) = 1530 FIX was assigned to TVQ5
    # in $PK but never used because the next line wrote Q5 = TVQ3 * EXP(ETA(8))
    # (doc pp. 156-157); see model() and vignette Assumptions and deviations.
    # ---------------------------------------------------------------
    lcl_sn38 <- log(641); label("SN-38 apparent clearance, CL4/Fm (L/h)") # Appendix 1 THETA(7) = 641 L/h (RSE 29.3%); Table PM-II CL4/Fm = 641 L/hr
    lvc_sn38 <- log(498); label("SN-38 apparent central volume, V4/Fm (L)") # Appendix 1 THETA(9) = 498 L (RSE 21.3%); Table PM-II V4/Fm = 498 L
    lvp_sn38 <- fixed(log(71600)); label("SN-38 apparent peripheral volume, V5/Fm, from Xie 2002 (L)") # Appendix 1 THETA(10) = 71600 FIX (Xie 2002); Table PM-II V5/Fm = 71600 L

    # ---------------------------------------------------------------
    # Inter-individual variability (log-normal variances, omega^2).
    # Exact $OMEGA / ETASD^2 values from Appendix 1 cptsnped_8_wt7b.out
    # (doc pp. 155, 157-158). Table PM-II reports 100 * sqrt(omega^2) and
    # transposes the four SN-38 ETAs onto the V4/V5/CL4/Q5 rows; the NONMEM
    # control stream and output establish the true parameter mapping below.
    # ---------------------------------------------------------------
    etalvc ~ 1.13 # Appendix 1 $OMEGA(1) V1 = 1.13 (ETASD 1.06301; Table PM-II 106%)
    etalvp ~ 0.57 # Appendix 1 $OMEGA(2) V2 = 0.57 (ETASD 0.754983; Table PM-II 75%)
    etalvp2 ~ 0.33 # Appendix 1 $OMEGA(3) V3 = 0.33 (ETASD 0.574456; Table PM-II 57%)
    etalcl ~ 0.65 # Appendix 1 $OMEGA(4) CL = 0.65 (ETASD 0.806226; Table PM-II 81%)
    etalq ~ 0.76 # Appendix 1 $OMEGA(5) Q2 = 0.76 (ETASD 0.87178; Table PM-II 87%)
    etalq2 ~ 1.19 # Appendix 1 $OMEGA(6) Q3 = 1.19 (ETASD 1.09087; Table PM-II 109%)
    etalcl_sn38 ~ 0.970000 # Appendix 1 ETASD(7) CL4 = 0.984886 (0.984886^2 = 0.970000, RSE 58.2%; misprinted on V4 row of Table PM-II as 98%)
    etalq_sn38 ~ fixed(0.56) # Appendix 1 $OMEGA(8) Q5 = 0.56 FIX (ETASD 0.748331; Xie 2002 Q5 CV 56% entered as variance; misprinted on V5 row of Table PM-II as 75%)
    etalvc_sn38 ~ 0.724999 # Appendix 1 ETASD(9) V4 = 0.851469 (0.851469^2 = 0.724999, RSE 57.5%; misprinted on CL4 row of Table PM-II as 85%)
    etalvp_sn38 ~ fixed(0.59) # Appendix 1 $OMEGA(10) V5 = 0.59 FIX (ETASD 0.768115; Xie 2002 V5 CV 59% entered as variance; misprinted on Q5 row of Table PM-II as 77%)

    # ---------------------------------------------------------------
    # Residual unexplained variability (SDs).
    # Appendix 1 $ERROR uses (CPT*EXP(ERR(1)) + ERR(2))*IND1 + (SN + ERR(3))*IND2
    # under FO (METH0), where CPT*EXP(ERR(1)) linearizes to proportional error.
    # Exact ERRSD values from cptsnped_8_wt7b.out (doc pp. 155, 157-158).
    # ---------------------------------------------------------------
    propSd <- 0.447214; label("Proportional residual SD, irinotecan (fraction)") # Appendix 1 ERRSD(1) CEXP = sqrt(0.2) = 0.447214 (Table PM-II e1 = 45%)
    addSd <- 0.387298; label("Additive residual SD, irinotecan (ng/mL)") # Appendix 1 ERRSD(2) CADD = sqrt(0.15) = 0.387298 ng/mL (Table PM-II e2 = 0.39 ng/mL)
    addSd_sn38 <- 5.76194; label("Additive residual SD, SN-38 (ng/mL)") # Appendix 1 ERRSD(3) SNADD = 5.76194 ng/mL (RSE 34.9%; Table PM-II e3 = 5.7 ng/mL)
  })

  model({
    # 1. Derived body-size scaling (doc p. 137; Appendix 1 $PK, doc p. 156)
    wt_scale <- WT / 40

    # 2. Individual PK parameters
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + etalvp) * wt_scale
    vp2 <- exp(lvp2 + etalvp2) * wt_scale
    cl <- exp(lcl + etalcl) * wt_scale^cov_wt_cl
    q <- exp(lq + etalq)
    q2_tv <- exp(lq2) * wt_scale
    q2 <- q2_tv * exp(etalq2)

    cl_sn38 <- exp(lcl_sn38 + etalcl_sn38)
    # Appendix 1 $PK (doc pp. 156-157) defines TVQ5=THETA(8) then sets
    # Q5=TVQ3*EXP(ETA(8)), so the fitted typical Q5 equals q2_tv (175 * WT/40).
    q_sn38 <- q2_tv * exp(etalq_sn38)
    vc_sn38 <- exp(lvc_sn38 + etalvc_sn38)
    vp_sn38 <- exp(lvp_sn38 + etalvp_sn38)

    # 3. Micro-constants (Appendix 1 $PK, doc p. 157; Figure PM1, doc p. 136)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2
    kel_sn38 <- cl_sn38 / vc_sn38
    k12_sn38 <- q_sn38 / vc_sn38
    k21_sn38 <- q_sn38 / vp_sn38

    # 4. ODE system (ADVAN5 TRANS1, 5 compartments; Figure PM1, doc p. 136)
    d/dt(central) <- -(kel + k12 + k13) * central + k21 * peripheral1 + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2
    d/dt(central_sn38) <- kel * central - (kel_sn38 + k12_sn38) * central_sn38 + k21_sn38 * peripheral1_sn38
    d/dt(peripheral1_sn38) <- k12_sn38 * central_sn38 - k21_sn38 * peripheral1_sn38

    # 5. Observations (mg/L -> ng/mL) and residual error
    Cc <- central / vc * 1000
    Cc_sn38 <- central_sn38 / vc_sn38 * 1000

    Cc ~ prop(propSd) + add(addSd)
    Cc_sn38 ~ add(addSd_sn38)
  })
}
