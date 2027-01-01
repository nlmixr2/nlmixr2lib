Minichmayr_2024_bevacizumab <- function() {
  description <- "Two-compartment serum population PK model for IV bevacizumab in children, adolescents and young adults with recurrent brain tumours, extended with a cerebrospinal-fluid (CSF) compartment (Minichmayr 2024). The serum part is the Han 2016 paediatric model with all parameters fixed (allometric weight, albumin, sex and primary-CNS-tumour effects); the CSF compartment exchanges with the central compartment at the brain plasma flow (12% of an allometric cardiac output, corrected by haematocrit), with influx scaled by an estimated uptake factor that equals the steady-state CSF:serum concentration ratio (0.158%)."
  reference <- paste(
    "Minichmayr IK, Knaack U, Gojo J, Senfter D, Haberler C, Azizi AA, Mayr L, Zeitlinger M, Peyrl A.",
    "Distribution of bevacizumab into the cerebrospinal fluid of children and adolescents with recurrent brain tumors.",
    "Paediatr Drugs. 2024;26(4):463-472. doi:10.1007/s40272-024-00624-y.",
    "Serum part fixed from: Han K, Peyret T, Quartino A, Gosselin NH, Gururangan S, Casanova M, et al.",
    "Bevacizumab dosing strategy in paediatric cancer patients based on population pharmacokinetic analysis with external validation.",
    "Br J Clin Pharmacol. 2016;81(1):148-160. doi:10.1111/bcp.12778"
  )
  vignette <- "Minichmayr_2024_bevacizumab"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "bevacizumab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "bevacizumab", units = "mg", specimen = "serum", verified = TRUE),
    csf = list(analyte = "bevacizumab", units = "mg", specimen = "CSF", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric power scaling of the fixed Han 2016 serum parameters, reference 70 kg (Han 2016 final-model equations, CL_i = 9.90 x (BWT_i/70)^0.75 x ...; Minichmayr 2024 Table 1 prints the exponents without the reference). Also scales the CSF volume linearly (VCSF = 150 mL x TBW/70) and the cardiac output (15 L/h x TBW^0.74) that sets QCSF (Minichmayr 2024 Table 1 footnotes a and b). Study range 18-60 kg (Table 2).",
      source_name = "TBW"
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL, exponent -0.3, reference 39 g/L (Han 2016 cohort median; Minichmayr 2024 Discussion reports 39 g/L in both the Han cohort and the study cohort). Individual albumin values of the 12 study patients are not published.",
      source_name = "ALB"
    ),
    SEXF = list(
      description = "Sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 = female (the fixed typical CL and V1 are for a female patient)",
      notes = "Minichmayr 2024 Table 1 reports 'Male on CL' = 1.11 and 'Male on V1' = 1.14 as multiplicative factors (Han 2016 male indicator); applied here on the (1 - SEXF) axis.",
      source_name = "Male (= 1 - SEXF)"
    ),
    TUMTP_CNS_PRIM = list(
      description = "Primary CNS tumour indicator (1 = primary CNS tumour, 0 = sarcoma reference of Han 2016)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = paediatric sarcoma (Han 2016 reference cohort)",
      notes = "Multiplicative factors 0.725 on CL and 0.854 on V1 (Minichmayr 2024 Table 1 'CNS tumor on CL' / 'CNS tumor on V1'). Every patient in Minichmayr 2024 had a primary CNS tumour (medulloblastoma, ependymoma, choroid plexus carcinoma, pineoblastoma, CNS germ cell tumour, CNS embryonal tumour NOS, ATRT; Table 2), and the Methods state that the parameters for children with primary CNS tumours were used, so TUMTP_CNS_PRIM = 1 reproduces the paper's application.",
      source_name = "CNS tumor"
    ),
    HCT = list(
      description = "Haematocrit",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters only the CSF exchange flow QCSF = CO x 0.12 x (1 - HCT/100) (Minichmayr 2024 Table 1 footnote b). The paper did not measure haematocrit: 'Median reference values for Hct were assumed (0.41-0.46%)' (the '%' is a misprint for a volume fraction, i.e. 41-46%). Because QCSF / VCSF is about 150 1/h, the CSF compartment equilibrates within minutes and the CSF concentrations are insensitive to HCT over any physiological range.",
      source_name = "Hct"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 12L,
    n_studies = 1L,
    age_range = "5-27 years",
    age_median = "13 years",
    weight_range = "18-60 kg",
    sex_female_pct = 41.7,
    disease_state = "Children, adolescents and young adults with recurrent malignant primary brain tumours (medulloblastoma n = 5, pineoblastoma n = 2, ependymoma, choroid plexus carcinoma, CNS germ cell tumour, CNS embryonal tumour NOS and ATRT n = 1 each), all with an Ommaya reservoir, treated with a metronomic antiangiogenic regimen (MEMMAT-type).",
    dose_range = "Bevacizumab 10 mg/kg IV over 30 min every 2 weeks, sampled after a median of 22 (7-41) prior doses; co-administered oral thalidomide, celecoxib, fenofibrate, alternating etoposide / cyclophosphamide, and intraventricular etoposide / liposomal cytarabine.",
    regions = "Austria (Medical University of Vienna; EudraCT 2009-013024-23).",
    n_observations = "24 serum concentrations (one trough and one peak per patient) and 38 CSF concentrations from the Ommaya reservoir (3-4 per patient, 1-15 days after a dose; one below the 30 ng/mL LLOQ).",
    notes = "Only the CSF part (uptake factor, its IIV and the CSF residual error) was estimated in this study; the serum part is the Han 2016 paediatric model with parameters fixed to the primary-CNS-tumour values (Minichmayr 2024 Table 1, 'Serum pharmacokinetics (prior information)'), and individual serum parameters were obtained post hoc from the two serum samples per patient. Estimation in NONMEM 7.4 (FOCEI)."
  )

  ini({
    # ---- Serum pharmacokinetics: Han 2016 paediatric model, fixed ----
    # Minichmayr 2024 Table 1 'Serum pharmacokinetics (prior information [23])'.
    # Typical values are for a 70 kg female sarcoma patient with albumin 39 g/L
    # (Han 2016 final-model equations normalise BWT to 70 kg and ALBU to 39 g/L); mL/h and mL converted to L/h and L.
    lcl <- fixed(log(9.9 / 1000)); label("Clearance (L/h)") # Table 1: CL = 9.9 mL/h
    lvc <- fixed(log(2850 / 1000)); label("Central volume of distribution (L)") # Table 1: V1 = 2850 mL
    lq <- fixed(log(28 / 1000)); label("Intercompartmental clearance (L/h)") # Table 1: Q = 28 mL/h
    lvp <- fixed(log(2564 / 1000)); label("Peripheral volume of distribution (L)") # Table 1: V2 = 2564 mL

    cov_wt_cl <- fixed(0.75); label("Allometric exponent of WT/70 on CL (unitless)") # Table 1: TBW on CL = 0.75
    cov_wt_vc <- fixed(0.701); label("Allometric exponent of WT/70 on V1 (unitless)") # Table 1: TBW on V1 = 0.701
    cov_wt_q <- fixed(0.75); label("Allometric exponent of WT/70 on Q (unitless)") # Table 1: TBW on Q = 0.75
    cov_wt_vp <- fixed(0.766); label("Allometric exponent of WT/70 on V2 (unitless)") # Table 1: TBW on V2 = 0.766

    cov_alb_cl <- fixed(-0.3); label("Power exponent of ALB/39 on CL (unitless)") # Table 1: ALB on CL = -0.3
    cov_sex_cl <- fixed(1.11); label("Multiplicative male-vs-female factor on CL (unitless)") # Table 1: Male on CL = 1.11
    cov_sex_vc <- fixed(1.14); label("Multiplicative male-vs-female factor on V1 (unitless)") # Table 1: Male on V1 = 1.14
    cov_cns_prim_cl <- fixed(0.725); label("Multiplicative primary-CNS-tumour factor on CL (unitless)") # Table 1: CNS tumor on CL = 0.725
    cov_cns_prim_vc <- fixed(0.854); label("Multiplicative primary-CNS-tumour factor on V1 (unitless)") # Table 1: CNS tumor on V1 = 0.854

    # ---- CSF pharmacokinetics ----
    # VCSF fixed to 150 mL / 70 kg with linear weight scaling (Table 1 footnote a).
    lv_csf <- fixed(log(0.15)); label("CSF volume for a 70 kg patient (L)") # Table 1: VCSF = 150 mL x (TBW/70)
    # Uptake factor UPTK = steady-state CSF:serum concentration ratio. Table 1
    # prints 0.158 without a unit; it is a PERCENTAGE: Results report the
    # sensitivity rerun as 'UPTK 0.0016', and the observed CSF concentrations
    # (median 0.35 mg/L) are about 0.16% of the serum concentrations
    # (Cmin median 144, Cmax median 417 mg/L). Encoded as the fraction 0.00158.
    lkp_csf <- log(0.158 / 100); label("CSF:serum uptake factor UPTK (fraction)") # Table 1: UPTK = 0.158 (%), RSE 27.2%

    # ---- Inter-individual variability ----
    # Serum block fixed from Han 2016 as reprinted in Minichmayr 2024 Table 1:
    # diagonal = (CV/100)^2 (Han 2016 reports IIV% = 100 x sqrt(omega^2), the
    # same encoding as Han_2015_bevacizumab), off-diagonals printed as raw
    # covariances. Table 1 prints 'IIV_V1_V2 0.0248', identical to IIV_CL-V1.
    etalcl + etalvc + etalvp ~ fixed(
      0.045796,
      0.0248, 0.030976,
      0.0228, 0.0248, 0.3364
    ) # Table 1: IIV_CL 21.4%, IIV_V1 17.6%, IIV_V2 58.0%; IIV_CL-V1 0.0248, IIV_CL_V2 0.0228, IIV_V1_V2 0.0248
    # UPTK: log-normal, omega^2 = log(1 + 1.07^2) = 0.7635. This reading
    # reproduces the paper's simulated 95% PI of the CSF/serum AUC ratio
    # (see vignette).
    etalkp_csf ~ 0.7635 # Table 1: IIV UPTK = 107 CV%, RSE 31.0%

    # ---- Residual error ----
    # Serum: Han 2016 combined error, fixed (not reprinted in Minichmayr 2024
    # Table 1; the serum model is used with its published final estimates).
    propSd <- fixed(0.139); label("Proportional residual error on serum Cc (fraction)") # Han 2016 Table 2: Prop. error 13.9%
    addSd <- fixed(3.06); label("Additive residual error on serum Cc (mg/L)") # Han 2016 Table 2: Add. error 3.06 ug/mL
    propSd_Ccsf <- 0.342; label("Proportional residual error on CSF Ccsf (fraction)") # Table 1: RUVprop = 34.2 CV%
  })
  model({
    # Han 2016 serum model (Minichmayr 2024 Methods: covariates albumin, sex and
    # tumour type on CL, tumour type on V1, body weight on all four parameters).
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * (ALB / 39)^cov_alb_cl *
      cov_sex_cl^(1 - SEXF) * cov_cns_prim_cl^TUMTP_CNS_PRIM
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc *
      cov_sex_vc^(1 - SEXF) * cov_cns_prim_vc^TUMTP_CNS_PRIM
    q <- exp(lq) * (WT / 70)^cov_wt_q
    vp <- exp(lvp + etalvp) * (WT / 70)^cov_wt_vp

    # CSF compartment (Table 1 footnotes a and b; Results).
    v_csf <- exp(lv_csf) * (WT / 70)
    # Cardiac output CO = 15,000 mL/h x TBW^0.74 (15 L/h x TBW^0.74); 12% of CO
    # goes to the brain, and (1 - Hct) converts blood flow to plasma flow.
    qc <- 15 * WT^0.74
    qcsf <- qc * 0.12 * (1 - HCT / 100)
    kp_csf <- exp(lkp_csf + etalkp_csf)

    Cc <- central / vc
    Ccsf <- csf / v_csf

    # Fig. 1: central exchanges with the peripheral compartment (Q) and with
    # the CSF compartment (QCSF), with uptake into the CSF scaled by UPTK so
    # that Ccsf / Cc equilibrates at UPTK.
    d/dt(central) <- -cl * Cc - q * (Cc - peripheral1 / vp) -
      qcsf * kp_csf * Cc + qcsf * Ccsf
    d/dt(peripheral1) <- q * (Cc - peripheral1 / vp)
    d/dt(csf) <- qcsf * kp_csf * Cc - qcsf * Ccsf

    Cc ~ add(addSd) + prop(propSd)
    Ccsf ~ prop(propSd_Ccsf)
  })
}
