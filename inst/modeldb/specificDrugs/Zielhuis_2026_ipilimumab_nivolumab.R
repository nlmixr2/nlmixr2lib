Zielhuis_2026_ipilimumab_nivolumab <- function() {
  description <- "Combined two-drug population PK model for intravenous ipilimumab and nivolumab in adults with locoregionally advanced urothelial cancer given three pre-operative cycles in the NABUCCO trial (Zielhuis 2026): two two-compartment models with sigmoid time-varying clearance, the structure and covariate effects of each carried over (fixed) from the Sanghavi 2020 ipilimumab and Zhang 2019 nivolumab models, and baseline clearances correlated between the two drugs"
  reference <- paste(
    "Zielhuis SWJ, de Jong KAM, Huisman-Siebinga H, van der Heijden LT,",
    "Jacobs BAW, Beijnen JH, Rosing H, Stockem CF, van Dorp J,",
    "van der Heijden MS, Huitema ADR. The Relationship Between Pre-Operative",
    "Ipilimumab and Nivolumab Pharmacokinetics and Treatment Outcome in",
    "Locoregionally Advanced Urothelial Cancer. Clin Transl Sci.",
    "2026;19(11):e70777.",
    "doi:10.1111/cts.70777. PMCID PMC13768919. Final estimates are from",
    "Table 2; fixed covariate effects, fixed time-varying clearance",
    "parameters and the model structure are from the NONMEM control stream",
    "in Supplementary File 3.",
    sep = " "
  )
  vignette <- "Zielhuis_2026_ipilimumab_nivolumab"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central_ipilimumab = list(analyte = "ipilimumab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1_ipilimumab = list(analyte = "ipilimumab", units = "mg", specimen = "serum", verified = TRUE),
    auc_central_ipilimumab = list(analyte = "ipilimumab", units = "mg*h/L", specimen = "serum", verified = TRUE),
    central_nivolumab = list(analyte = "nivolumab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1_nivolumab = list(analyte = "nivolumab", units = "mg", specimen = "serum", verified = TRUE),
    auc_central_nivolumab = list(analyte = "nivolumab", units = "mg*h/L", specimen = "serum", verified = TRUE)
  )

  dosing <- c("central_ipilimumab", "central_nivolumab")

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power scaling, reference 80 kg, for both drugs. Ipilimumab: exponent 0.694 on CL and Q, 0.600 on V1 and V2 (Sanghavi 2020). Nivolumab: exponent 0.530 on CL and Q, 0.534 on V1 and V2 (Zhang 2019). All four exponents are fixed in Supplementary File 3. A missing weight was imputed to 80 kg in the source analysis.",
      source_name = "BBWT"
    ),
    LDH = list(
      description = "Baseline serum lactate dehydrogenase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Ipilimumab CL only, in the Sanghavi 2020 ratio-of-logs form (log(LDH)/log(217))^0.703, exponent fixed. A missing LDH (8 of 52 NABUCCO patients, Table 1 footnote) was imputed to 217 U/L, the Sanghavi 2020 reference, in Supplementary File 3.",
      source_name = "BLDH"
    ),
    LINE_1L = list(
      description = "Line-of-therapy indicator: 1 = first-line, 0 = second-line or greater",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (second line or greater, the Sanghavi 2020 reference)",
      notes = "Ipilimumab CL multiplied by exp(-0.0949) when LINE_1L = 1 (fixed). Line of therapy was not available for NABUCCO and was set to the model reference value (LINE_1L = 0) for all patients (Supplementary File 2).",
      source_name = "LINEN"
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Nivolumab CL power scaling (CRCL/90)^0.202, fixed (Zhang 2019). eGFR was not available for NABUCCO and was set to the 90 mL/min reference for all patients (Supplementary File 2).",
      source_name = "BGFR"
    ),
    SEXF = list(
      description = "Biological sex indicator: 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Nivolumab only: CL multiplied by exp(-0.181) and V1 by exp(-0.161) for females (fixed). Source column SEX with 1 = male, 2 = female; SEXF = SEX - 1. A missing sex was imputed to male.",
      source_name = "SEX"
    ),
    ECOG_GE1 = list(
      description = "Performance status >= 1 indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (performance status 0)",
      notes = "Nivolumab only: CL multiplied by exp(0.181), and -0.138 added to the time-varying clearance maximum, when PS >= 1 (both fixed, Zhang 2019). NABUCCO recorded the WHO performance status, which uses the same 0-5 grades as ECOG; all patients were WHO 0 or 1 (Table 1). A missing PS was imputed to 1 in Supplementary File 3.",
      source_name = "PS"
    ),
    RACE_BLACK = list(
      description = "Race indicator: African American",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (white or other)",
      notes = "Nivolumab CL multiplied by exp(0.0374) (fixed, Zhang 2019). Race was not available for NABUCCO and was set to the white/other reference for all patients (Supplementary File 2).",
      source_name = "RACEN"
    ),
    RACE_ASIAN = list(
      description = "Race indicator: Asian",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (white or other)",
      notes = "Nivolumab CL multiplied by exp(-0.0354) (fixed, Zhang 2019). Set to the reference for all NABUCCO patients, as for RACE_BLACK.",
      source_name = "RACEN"
    ),
    CONMED_CHEMO = list(
      description = "Chemotherapy co-administration indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no chemotherapy)",
      notes = "Nivolumab CL multiplied by exp(-0.104) (fixed, Zhang 2019); source column COMBO = 2. No NABUCCO patient received chemotherapy, so CONMED_CHEMO = 0 throughout.",
      source_name = "COMBO"
    )
  )

  covariatesDataExcluded <- list(
    TUMTP_SCLC = list(
      description = "Tumor-type indicator for small cell lung cancer",
      units = "(binary)",
      type = "binary",
      notes = "In the Sanghavi 2020 prior model; not in the Zielhuis 2026 control stream, which models urothelial cancer only (the non-SCLC reference)."
    ),
    NIVO_1Q3W = list(
      description = "Nivolumab 1 mg/kg Q3W regimen indicator acting on ipilimumab CL",
      units = "(binary)",
      type = "binary",
      notes = "In the Sanghavi 2020 prior model; omitted by Zielhuis 2026 because no pharmacological mechanism for an ipilimumab-nivolumab interaction has been described (Supplementary File 2). The same applies to NIVO_3Q2W and to the combination effect on the ipilimumab time-varying clearance maximum."
    ),
    CONMED_IPI_ANY = list(
      description = "Ipilimumab co-administration indicator acting on nivolumab CL",
      units = "(binary)",
      type = "binary",
      notes = "In the Zhang 2019 prior model (regimen effects on CL0 and on the time-varying clearance maximum); omitted by Zielhuis 2026 for the same reason as the nivolumab-on-ipilimumab effects (Supplementary File 2)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 52L,
    n_studies = 1L,
    n_observations = 139L,
    age_range = "median 66-70 years by cohort (interquartile ranges 64-73; Table 1)",
    weight_range = "52-118 kg (cohort medians 74-86 kg; Table 1)",
    sex_female_pct = 24,
    disease_state = "Stage III locoregionally advanced resectable urothelial cancer, cisplatin-ineligible or refusing cisplatin-based chemotherapy (NABUCCO trial, NCT03387761)",
    dose_range = "Three cycles 3 weeks apart (weeks 1, 4 and 7) then resection at weeks 9-11. Cohort 1 (n = 24): ipilimumab 3 mg/kg; ipilimumab 3 mg/kg + nivolumab 1 mg/kg; nivolumab 3 mg/kg. Cohort 2A (n = 15): ipilimumab 3 mg/kg + nivolumab 1 mg/kg twice; nivolumab 3 mg/kg. Cohort 2B (n = 15): ipilimumab 1 mg/kg + nivolumab 3 mg/kg twice; nivolumab 3 mg/kg.",
    regions = "Netherlands (single-centre phase 1b trial)",
    performance_status = "WHO 0 in 73.1%, WHO 1 in the rest (Table 1)",
    notes = "Mostly trough samples taken before each cycle and before surgery; 22 of 139 samples below the 3 ug/mL limit of quantification (included at 1.5 ug/mL). Baseline albumin median 40-43 g/L and LDH median 162-176 U/L by cohort, with LDH missing for 8 patients (Table 1)."
  )

  ini({
    # Final estimates (Zielhuis 2026 Table 2). Table 2 prints CL and Q in
    # mL/h; Supplementary File 3 carries them in L/h, as here. V1, Q and V2
    # were supported by informative NONMEM $PRIOR distributions from the
    # Sanghavi 2020 / Zhang 2019 models; CL by a non-informative prior.
    lcl_ipilimumab <- log(0.0120); label("Ipilimumab baseline clearance CL0 at the reference covariates (L/h)") # Table 2: CL 12.0 mL/h
    lvc_ipilimumab <- log(3.95); label("Ipilimumab central volume V1 (L)") # Table 2: V1 3.95 L
    lq_ipilimumab <- log(0.0287); label("Ipilimumab intercompartmental clearance Q (L/h)") # Table 2: Q 28.7 mL/h
    lvp_ipilimumab <- log(3.15); label("Ipilimumab peripheral volume V2 (L)") # Table 2: V2 3.15 L

    lcl_nivolumab <- log(0.0130); label("Nivolumab baseline clearance CL0 at the reference covariates (L/h)") # Table 2: CL 13.0 mL/h
    lvc_nivolumab <- log(4.27); label("Nivolumab central volume V1 (L)") # Table 2: V1 4.27 L
    lq_nivolumab <- log(0.0346); label("Nivolumab intercompartmental clearance Q (L/h)") # Table 2: Q 34.6 mL/h
    lvp_nivolumab <- log(2.72); label("Nivolumab peripheral volume V2 (L)") # Table 2: V2 2.72 L

    # Ipilimumab time-varying clearance and covariate effects, all fixed to
    # the Sanghavi 2020 values (Supplementary File 3 THETA 13-19, FIX).
    cl_time_max_ipilimumab <- fixed(-0.0644); label("Ipilimumab maximal change in log CL over time (unitless)") # Suppl. File 3 THETA(16) IPI_AEMAX -0.0644 FIX
    lcl_t50_ipilimumab <- fixed(log(2540)); label("Ipilimumab time to half the maximal CL change (h)") # Suppl. File 3 THETA(17) IPI_AT50 2540 FIX
    cl_time_hill_ipilimumab <- fixed(7.43); label("Ipilimumab Hill coefficient of the time-varying CL (unitless)") # Suppl. File 3 THETA(18) IPI_HILL 7.43 FIX
    cov_wt_cl_ipilimumab <- fixed(0.694); label("Ipilimumab power exponent of WT on CL and Q (unitless)") # Suppl. File 3 THETA(13) IPI_CL_BW 0.694 FIX
    cov_wt_vc_ipilimumab <- fixed(0.600); label("Ipilimumab power exponent of WT on V1 and V2 (unitless)") # Suppl. File 3 THETA(14) IPI_V_BW 0.600 FIX
    cov_logldh_cl_ipilimumab <- fixed(0.703); label("Ipilimumab power exponent of log(LDH)/log(217) on CL (unitless)") # Suppl. File 3 THETA(15) IPI_CL_LDH 0.703 FIX
    cov_line_cl_ipilimumab <- fixed(-0.0949); label("Ipilimumab exponential effect of first-line therapy on CL (unitless)") # Suppl. File 3 THETA(19) IPI_LINE -0.0949 FIX

    # Nivolumab time-varying clearance and covariate effects, all fixed to
    # the Zhang 2019 values (Supplementary File 3 THETA 20-32, FIX).
    cl_time_max_nivolumab <- fixed(-0.240); label("Nivolumab maximal change in log CL over time at PS 0 (unitless)") # Suppl. File 3 THETA(28) NIVO_CL_EMAX -0.240 FIX
    lcl_t50_nivolumab <- fixed(log(2200)); label("Nivolumab time to half the maximal CL change (h)") # Suppl. File 3 THETA(29) NIVO_CL_T50 2200 FIX
    cl_time_hill_nivolumab <- fixed(2.77); label("Nivolumab Hill coefficient of the time-varying CL (unitless)") # Suppl. File 3 THETA(30) NIVO_CL_HILL 2.77 FIX
    cov_ecog_cl_time_max_nivolumab <- fixed(-0.138); label("Nivolumab additive effect of PS >= 1 on the maximal CL change (unitless)") # Suppl. File 3 THETA(32) NIVO_EMAX_PS_1 -0.138 FIX
    cov_wt_cl_nivolumab <- fixed(0.530); label("Nivolumab power exponent of WT on CL and Q (unitless)") # Suppl. File 3 THETA(20) NIVO_CL_BBWT 0.530 FIX
    cov_egfr_cl_nivolumab <- fixed(0.202); label("Nivolumab power exponent of eGFR on CL (unitless)") # Suppl. File 3 THETA(21) NIVO_CL_GFR 0.202 FIX
    cov_sexf_cl_nivolumab <- fixed(-0.181); label("Nivolumab exponential effect of female sex on CL (unitless)") # Suppl. File 3 THETA(22) NIVO_CL_FEMALE -0.181 FIX
    cov_ecog_cl_nivolumab <- fixed(0.181); label("Nivolumab exponential effect of PS >= 1 on CL (unitless)") # Suppl. File 3 THETA(23) NIVO_CL_PS_1 0.181 FIX
    cov_black_cl_nivolumab <- fixed(0.0374); label("Nivolumab exponential effect of African American race on CL (unitless)") # Suppl. File 3 THETA(24) NIVO_CL_RAAA 0.0374 FIX
    cov_asian_cl_nivolumab <- fixed(-0.0354); label("Nivolumab exponential effect of Asian race on CL (unitless)") # Suppl. File 3 THETA(25) NIVO_CL_RAAS -0.0354 FIX
    cov_chemo_cl_nivolumab <- fixed(-0.104); label("Nivolumab exponential effect of chemotherapy co-administration on CL (unitless)") # Suppl. File 3 THETA(31) NIVO_CL_CHEMO -0.104 FIX
    cov_wt_vc_nivolumab <- fixed(0.534); label("Nivolumab power exponent of WT on V1 and V2 (unitless)") # Suppl. File 3 THETA(26) NIVO_V1_BBWT 0.534 FIX
    cov_sexf_vc_nivolumab <- fixed(-0.161); label("Nivolumab exponential effect of female sex on V1 (unitless)") # Suppl. File 3 THETA(27) NIVO_V1_FEMALE -0.161 FIX

    # IIV (Table 2). Table 2 prints CV% for the variances and the raw
    # covariance for CL:V1; variances are log(CV^2 + 1). The ipilimumab and
    # nivolumab CL etas correlate with r = 0.57, so
    # cov = 0.57 * sqrt(log(1 + 0.298^2) * log(1 + 0.299^2)). The other
    # three cross-drug covariances of the NONMEM BLOCK(4) are not reported
    # and are set to zero.
    etalcl_ipilimumab + etalvc_ipilimumab + etalcl_nivolumab + etalvc_nivolumab ~ c(
      0.08510,
      0.0400, 0.14158,
      0.04866, 0, 0.08563,
      0, 0, 0.0432, 0.22314
    ) # Table 2: CL 29.8%, V1 39.0%, CL:V1 0.0400 (ipilimumab); CL 29.9%, V1 50.0%, CL:V1 0.0432 (nivolumab); CLIPI:CLNIVO r 0.57

    # IIV on the time-varying clearance maxima, additive on the linear scale
    # and fixed to the prior-model values (Supplementary File 3 $OMEGA 5 and 8).
    etacl_time_max_ipilimumab ~ fixed(0.0158) # Suppl. File 3 OMEGA(5) IPI_ZEMAX 0.0158 FIX
    etacl_time_max_nivolumab ~ fixed(0.0874) # Suppl. File 3 OMEGA(8) NIVO_ZEMAX 0.0874 FIX

    # Combined proportional + additive residual error; SIGMA 1 FIX with the
    # SDs as THETAs (Supplementary File 3 $ERROR), so these are SDs.
    propSd_ipilimumab <- 0.236; label("Ipilimumab proportional residual error SD (fraction)") # Table 2: proportional error 23.6%
    addSd_ipilimumab <- fixed(1.5); label("Ipilimumab additive residual error SD (ug/mL)") # Table 2: additional error 1.5 ug/mL (fixed)
    propSd_nivolumab <- 0.162; label("Nivolumab proportional residual error SD (fraction)") # Table 2: proportional error 16.2%
    addSd_nivolumab <- fixed(1.5); label("Nivolumab additive residual error SD (ug/mL)") # Table 2: additional error 1.5 ug/mL (fixed)
  })
  model({
    # Ipilimumab (Supplementary File 3 $PK, Ipilimumab block). t is the time
    # since the first dose in hours, as TIME in the source data.
    cl0_ipilimumab <- exp(lcl_ipilimumab + etalcl_ipilimumab) *
      (WT / 80)^cov_wt_cl_ipilimumab *
      (log(LDH) / log(217))^cov_logldh_cl_ipilimumab *
      exp(cov_line_cl_ipilimumab * LINE_1L)
    cl_time_max_i_ipilimumab <- cl_time_max_ipilimumab + etacl_time_max_ipilimumab
    cl_t50_ipilimumab <- exp(lcl_t50_ipilimumab)
    cl_ipilimumab <- cl0_ipilimumab *
      exp(cl_time_max_i_ipilimumab * t^cl_time_hill_ipilimumab /
        (cl_t50_ipilimumab^cl_time_hill_ipilimumab + t^cl_time_hill_ipilimumab))
    vc_ipilimumab <- exp(lvc_ipilimumab + etalvc_ipilimumab) * (WT / 80)^cov_wt_vc_ipilimumab
    q_ipilimumab <- exp(lq_ipilimumab) * (WT / 80)^cov_wt_cl_ipilimumab
    vp_ipilimumab <- exp(lvp_ipilimumab) * (WT / 80)^cov_wt_vc_ipilimumab

    # Nivolumab (Supplementary File 3 $PK, Nivolumab block).
    cl0_nivolumab <- exp(lcl_nivolumab + etalcl_nivolumab) *
      (WT / 80)^cov_wt_cl_nivolumab *
      (CRCL / 90)^cov_egfr_cl_nivolumab *
      exp(cov_sexf_cl_nivolumab * SEXF) *
      exp(cov_ecog_cl_nivolumab * ECOG_GE1) *
      exp(cov_black_cl_nivolumab * RACE_BLACK) *
      exp(cov_asian_cl_nivolumab * RACE_ASIAN) *
      exp(cov_chemo_cl_nivolumab * CONMED_CHEMO)
    cl_time_max_i_nivolumab <- cl_time_max_nivolumab + cov_ecog_cl_time_max_nivolumab * ECOG_GE1 + etacl_time_max_nivolumab
    cl_t50_nivolumab <- exp(lcl_t50_nivolumab)
    cl_nivolumab <- cl0_nivolumab *
      exp(cl_time_max_i_nivolumab * (t / cl_t50_nivolumab)^cl_time_hill_nivolumab /
        (1 + (t / cl_t50_nivolumab)^cl_time_hill_nivolumab))
    vc_nivolumab <- exp(lvc_nivolumab + etalvc_nivolumab) * (WT / 80)^cov_wt_vc_nivolumab * exp(cov_sexf_vc_nivolumab * SEXF)
    q_nivolumab <- exp(lq_nivolumab) * (WT / 80)^cov_wt_cl_nivolumab
    vp_nivolumab <- exp(lvp_nivolumab) * (WT / 80)^cov_wt_vc_nivolumab

    kel_ipilimumab <- cl_ipilimumab / vc_ipilimumab
    k12_ipilimumab <- q_ipilimumab / vc_ipilimumab
    k21_ipilimumab <- q_ipilimumab / vp_ipilimumab
    kel_nivolumab <- cl_nivolumab / vc_nivolumab
    k12_nivolumab <- q_nivolumab / vc_nivolumab
    k21_nivolumab <- q_nivolumab / vp_nivolumab

    d/dt(central_ipilimumab) <- -kel_ipilimumab * central_ipilimumab - k12_ipilimumab * central_ipilimumab + k21_ipilimumab * peripheral1_ipilimumab
    d/dt(peripheral1_ipilimumab) <- k12_ipilimumab * central_ipilimumab - k21_ipilimumab * peripheral1_ipilimumab
    d/dt(central_nivolumab) <- -kel_nivolumab * central_nivolumab - k12_nivolumab * central_nivolumab + k21_nivolumab * peripheral1_nivolumab
    d/dt(peripheral1_nivolumab) <- k12_nivolumab * central_nivolumab - k21_nivolumab * peripheral1_nivolumab

    # Dose in mg and volumes in L, so amount / volume is mg/L = ug/mL.
    Cc_ipilimumab <- central_ipilimumab / vc_ipilimumab
    Cc_nivolumab <- central_nivolumab / vc_nivolumab

    # Cumulative AUC from the first dose (Supplementary File 3 compartments
    # IPIAUC and NIVOAUC), in mg*h/L; the ipilimumab value at surgery is the
    # exposure input of Zielhuis_2026_ipilimumab_nivolumab_response.
    d/dt(auc_central_ipilimumab) <- Cc_ipilimumab
    d/dt(auc_central_nivolumab) <- Cc_nivolumab

    Cc_ipilimumab ~ prop(propSd_ipilimumab) + add(addSd_ipilimumab)
    Cc_nivolumab ~ prop(propSd_nivolumab) + add(addSd_nivolumab)
  })
}
