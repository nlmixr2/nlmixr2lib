FDA_2014_omalizumab_tmdd <- function() {
  description <- paste(
    "Quasi-equilibrium target-mediated population PK/PD model for subcutaneous",
    "omalizumab and serum IgE in adolescents and adults with chronic idiopathic",
    "(spontaneous) urticaria (CIU), fitted by the sponsor (Genentech) to",
    "studies Q4577g (MYSTIQUE), Q4881g (ASTERIA I), Q4882g (ASTERIA II) and",
    "Q4883g (GLACIAL) and summarised in the FDA clinical pharmacology review",
    "of BLA 103976 supplement 5211 (2014). Same structure as the",
    "allergic-asthma binding model (modellib('Lowe_2009_omalizumab')): free",
    "omalizumab, free IgE and the omalizumab-IgE complex each have their own",
    "apparent clearance and volume (V of free omalizumab = V of free IgE),",
    "coupled by instantaneous binding with a dissociation constant that",
    "varies with the total-omalizumab to total-IgE molar ratio, first-order",
    "absorption with a lag time, and zero-order IgE synthesis. Body weight",
    "scales all clearances, all volumes and IgE synthesis; BMI,",
    "anti-FcepsilonRI autoantibodies and concomitant H2 antihistamines act on",
    "free-omalizumab clearance; baseline IgE acts on IgE clearance, IgE",
    "synthesis and Kd. Outputs are total omalizumab (ug/mL) and total and",
    "free IgE (IU/mL). The same model is published in Oh et al. 2023, which",
    "prints the lag time, the Kd ratio exponent, the full random-effect set",
    "and the residual error that the review omits."
  )
  reference <- paste(
    "US Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Clinical Pharmacology Review (Pharmacometrics Review, section 3.1",
    "'Sponsor's Population Pharmacokinetics/Pharmacodynamics (PK/PD) analysis'),",
    "Xolair (omalizumab), BLA 103976 supplement 5211 (chronic idiopathic",
    "urticaria), approval 21 March 2014. Drugs@FDA review package",
    "103976Orig1s5211, PDF pages 254-259.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2014/103976Orig1s5211.pdf.",
    "Same model published as: Oh E, Wada R, Le K, Zheng Y, Jin J, Poon V,",
    "Wong K, Owen R, Yoshida K. PK/PD modeling to characterize placebo and",
    "treatment effect of omalizumab for chronic spontaneous urticaria.",
    "CPT Pharmacometrics Syst Pharmacol. 2023;12:795-807.",
    "doi:10.1002/psp4.12953 (PMC10272305); Table 2 and Supplementary Text S1",
    "(NONMEM control stream)."
  )
  vignette <- "FDA_2014_omalizumab_ciu"
  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "ug/mL (total omalizumab, Cc); IU/mL (total and free IgE)"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline body weight (BWT). Power covariate centred at 80 kg: one shared exponent (0.605) on CL of free omalizumab, free IgE and complex; one shared exponent (0.756) on the volumes of free omalizumab/free IgE and complex; a separate exponent (0.514) on IgE synthesis. Missing values were imputed as 80 kg (Oh 2023 Methods).",
      source_name = "BWT"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline BMI. Power covariate on CL of free omalizumab centred at 30 kg/m^2 (exponent 0.587). Missing values imputed as 30 kg/m^2 (Oh 2023 Methods; control stream BMII).",
      source_name = "BMI"
    ),
    IMMUNOGLOBULIN_E = list(
      description = "Baseline serum total IgE concentration (pretreatment)",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "The source covariate BIGE is in IU/mL with reference 80 IU/mL. This model takes the canonical ng/mL column and converts inside model() with the control stream's own factor, BIGE = IMMUNOGLOBULIN_E / 2.42 (Oh 2023 Text S1: 'BIGENM = BIGE*2.42 ; IU/mL*ng/IU'), so the reference is 80 IU/mL = 193.6 ng/mL. Power covariate on CL of free IgE (-0.158), IgE synthesis (0.838) and Kd0 (-0.0780). Not used for the initial IgE state, which starts at the model steady state RE*VE/CLE (control stream A_0(3)).",
      source_name = "BIGE"
    ),
    ANTIFCERI_POS = list(
      description = "Anti-FcepsilonRI IgG autoantibody present (functional test)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (negative or missing)",
      notes = "XFC in the review equation (control stream AATB = 1). Multiplies CL of free omalizumab by exp(-0.0672). Missing status was imputed as negative (Oh 2023 Methods).",
      source_name = "XFC / AATB"
    ),
    CONMED_H2RA = list(
      description = "Concomitant H2 antihistamine (H2-receptor antagonist) use",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no H2 antihistamine)",
      notes = "XH2 in the review equation (control stream H2 = 1 when COMT is 2, 4, 6 or 7, the codes for H2 antihistamine alone or with an LTRA). Multiplies CL of free omalizumab by exp(-0.0700). Use as recorded at study entry in the CIU trials (background therapy); missing status imputed as absent (Oh 2023 Methods).",
      source_name = "XH2 / H2"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "omalizumab", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(
      analyte = "omalizumab (total: free + IgE-bound)",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    target_total = list(
      analyte = "IgE (total: free + omalizumab-bound)",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 756L,
    n_studies = 4L,
    age_range = "12-75 years (median 42)",
    weight_range = "34.8-188 kg (median 79)",
    bmi_range = "14.9-69.3 kg/m^2 (median 28.0)",
    baseline_ige_range = "2-5000 IU/mL (median 79.5); patients with baseline IgE below the limit of quantification excluded",
    sex_female_pct = 72.7,
    race_ethnicity = "White 85.5%, Black or African American 8.4%, other or unknown 6.0%; Hispanic or Latino 7.0%",
    disease_state = "Chronic idiopathic (spontaneous) urticaria, symptomatic despite H1 antihistamines (Q4881g, Q4882g) or despite H1 plus H2 antihistamines and/or leukotriene receptor antagonists (Q4883g)",
    dose_range = "Omalizumab 75, 150 or 300 mg SC every 4 weeks (3 or 6 doses), or a single 75-600 mg SC dose (Q4577g); placebo patients excluded from the PK/PD fit",
    co_medication = "H2 antihistamines in 352 of 1030 screened patients (282 in Q4883g); leukotriene receptor antagonists 189 of 1030 (not a significant covariate)",
    regions = "Multinational (USA, Europe)",
    notes = "The FDA review does not print the analysis population size. Counts are from Oh 2023 (Results and Table 1): the PK/PD fit used 756 of the 1030 patients in the four studies (773 in the dataset before outlier and baseline-IgE exclusions); demographics in Table 1 are for all 1030. The review names the studies Q4577g, Q4881g, Q4882g and Q4883g; Oh 2023 names them MYSTIQUE, ASTERIA I, ASTERIA II and GLACIAL."
  )

  ini({
    # Reference patient: 80 kg, BMI 30 kg/m^2, baseline IgE 80 IU/mL,
    # anti-FcepsilonRI negative, no H2 antihistamine. All clearances and
    # volumes are apparent (divided by SC bioavailability).
    lcl <- log(0.259); label("Apparent clearance of free omalizumab, CLX (L/day)") # FDA review p.256 (PDF), CLX = 0.259*(BWT/80)^0.605...; Oh 2023 Table 2 0.26
    lcl_ige <- log(1.68); label("Apparent clearance of free IgE, CLE (L/day)") # FDA review p.256, CLE = 1.68*(BWT/80)^0.605*(BIGE/80)^-0.158
    lcl_complex <- log(0.444); label("Apparent clearance of omalizumab-IgE complex, CLC (L/day)") # FDA review p.256, CLC = 0.444*(BWT/80)^0.605
    lvc <- log(8.92); label("Apparent volume of free omalizumab and of free IgE, VX = VE (L)") # FDA review p.256, VX = VE = 8.92*(BWT/80)^0.756
    lvc_complex <- fixed(log(5.79)); label("Apparent volume of omalizumab-IgE complex, VC (L)") # FDA review p.256, VC = 5.79*(BWT/80)^0.756; Oh 2023 Table 2 footnote a 'fixed from phase II estimation'; Text S1 '5.79 FIX'
    lkprod_ige <- log(289); label("Apparent IgE synthesis rate, RE (ug/day)") # FDA review p.256, RE = 289*(BWT/80)^0.514*(BIGE/80)^0.838
    lkd_omalizumab_ige_ref <- log(2.12); label("Apparent binding (dissociation) constant at equal molar total omalizumab and total IgE, KD0 (nmol/L)") # FDA review p.256, KD0 = 2.12*(BIGE/80)^-0.0780
    pow_kd_omalizumab_ige_ratio <- 0.12; label("Exponent of the total-omalizumab to total-IgE molar ratio in KD = KD0*(XT/ET)^alpha (unitless)") # not printed in the FDA review; Oh 2023 Table 2 'Alpha 0.12' and footnote b
    lka <- log(0.92); label("Absorption rate constant, ka (1/day)") # FDA review p.256 'ka was 0.92 day-1'
    ltlag <- log(0.060); label("Absorption lag time, Tlag (day)") # FDA review p.255 Figure 5 names Tlag without a value; Oh 2023 Table 2 'Lag time, day 0.060'

    # Covariate effects (FDA review p.256 equations; Oh 2023 Table 2 gives the same values rounded)
    cov_wt_cl <- 0.605; label("Body-weight exponent shared by CLX, CLE and CLC (unitless)") # FDA review p.256; control stream CLEWT = CLCWT = CLXWT
    cov_bmi_cl <- 0.587; label("BMI exponent on CLX (unitless)") # FDA review p.256
    cov_antifceri_pos_cl <- -0.0672; label("Anti-FcepsilonRI autoantibody effect on CLX, exp(theta*XFC) (unitless)") # FDA review p.256 e^(-0.0672*XFC)
    cov_conmed_h2ra_cl <- -0.0700; label("H2 antihistamine effect on CLX, exp(theta*XH2) (unitless)") # FDA review p.256 e^(-0.0700*XH2)
    cov_immunoglobulin_e_cl_ige <- -0.158; label("Baseline-IgE exponent on CLE (unitless)") # FDA review p.256
    cov_wt_vc <- 0.756; label("Body-weight exponent shared by VX = VE and VC (unitless)") # FDA review p.256; control stream VCWT = VXWT
    cov_wt_kprod_ige <- 0.514; label("Body-weight exponent on RE (unitless)") # FDA review p.256
    cov_immunoglobulin_e_kprod_ige <- 0.838; label("Baseline-IgE exponent on RE (unitless)") # FDA review p.256
    cov_immunoglobulin_e_kd_omalizumab_ige_ref <- -0.0780; label("Baseline-IgE exponent on KD0 (unitless)") # FDA review p.256

    # Between-subject variability. Oh 2023 Table 2 reports IIV as the square
    # root of the log-normal variance (abbreviations line), so omega^2 = (IIV/100)^2;
    # the fixed VC value 0.224 in Text S1 gives sqrt(0.224) = 47%, as printed.
    # No IIV on RE (Text S1 '0 FIX ;4 RE').
    etalcl + etalvc ~ c(
      0.1225,
      0.080, 0.0841
    ) # CL 35% and V 29%: FDA review p.256 and Oh 2023 Table 2; covariance 0.080: Oh 2023 Table 2 'Covariance CL X and V X'
    etalcl_ige ~ 0.0036 # Oh 2023 Table 2 CLE IIV 6% (not printed in the FDA review)
    etalcl_complex ~ 0.2401 # Oh 2023 Table 2 CLC IIV 49% (not printed in the FDA review)
    etalvc_complex ~ fixed(0.224) # Oh 2023 Table 2 VC IIV 47% FIX; Text S1 '0.224 FIX ;6 VC'
    etalka ~ 1.4884 # Oh 2023 Table 2 ka IIV 122% (not printed in the FDA review)
    etalkd_omalizumab_ige_ref ~ 0.0961 # KD IIV 31%: FDA review p.256 and Oh 2023 Table 2

    # Residual error: additive on the natural-log scale for each analyte
    # (Text S1 'Y=IPRE+EPS(n) ;Additive error model in log domain'). Oh 2023
    # Table 2 rows 'IIV omalizumab / total IgE / free IgE' (footnote c) are the
    # square roots of these three EPS variances. Not printed in the FDA review.
    expSd <- 0.24; label("Residual SD on the log scale, total omalizumab (unitless)") # Oh 2023 Table 2 'IIV omalizumab (%) 24'
    expSd_IgE_total <- 0.25; label("Residual SD on the log scale, total IgE (unitless)") # Oh 2023 Table 2 'IIV total IgE (%) 25'
    expSd_IgE_unbound <- 0.43; label("Residual SD on the log scale, free IgE (unitless)") # Oh 2023 Table 2 'IIV free IgE (%) 43'
  })

  model({
    # Constants from the control stream (Oh 2023 Text S1): molecular weights
    # in kDa (= ng/nmol, = ug/umol) and the IgE unit factor 2.42 ng per IU.
    mw_omalizumab <- 150 # UGPNM = 150; MGPNM = 0.150 mg/nmol
    mw_ige <- 190 # UGPNME = 190
    ige_ng_per_iu <- 2.42 # BIGENM = BIGE*2.42

    bige <- IMMUNOGLOBULIN_E / ige_ng_per_iu # baseline IgE in IU/mL, the source covariate

    cl <- exp(lcl + etalcl) * (WT / 80)^cov_wt_cl * (BMI / 30)^cov_bmi_cl *
      exp(cov_antifceri_pos_cl * ANTIFCERI_POS) * exp(cov_conmed_h2ra_cl * CONMED_H2RA)
    cl_ige <- exp(lcl_ige + etalcl_ige) * (WT / 80)^cov_wt_cl * (bige / 80)^cov_immunoglobulin_e_cl_ige
    cl_complex <- exp(lcl_complex + etalcl_complex) * (WT / 80)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 80)^cov_wt_vc
    v_ige <- vc # VE = VX
    vc_complex <- exp(lvc_complex + etalvc_complex) * (WT / 80)^cov_wt_vc
    # RE in ug/day converted to nmol/day: ug * 1000 ng/ug / (190000 ng/nmol)
    kprod_ige <- exp(lkprod_ige) * (WT / 80)^cov_wt_kprod_ige * (bige / 80)^cov_immunoglobulin_e_kprod_ige * 1000 / (mw_ige * 1000)
    kd_omalizumab_ige_ref <- exp(lkd_omalizumab_ige_ref + etalkd_omalizumab_ige_ref) * (bige / 80)^cov_immunoglobulin_e_kd_omalizumab_ige_ref
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag)

    # Ratio-dependent Kd (Oh 2023 Table 2 footnote b; Text S1 KDR). Negative
    # states from integration noise are floored at zero as in the control
    # stream ('IF (A(2).GE.0) XT = A(2)').
    xt <- max(central, 0)
    et <- max(target_total, 0)
    kd <- kd_omalizumab_ige_ref * (xt / et)^pow_kd_omalizumab_ige_ratio

    # Complex amount from the binding quadratic (Text S1 CT)
    s_bind <- kd * vc * v_ige / vc_complex + xt + et
    complex_amt <- (s_bind - sqrt(s_bind * s_bind - 4 * xt * et)) / 2
    free_omalizumab_amt <- xt - complex_amt
    free_ige_amt <- et - complex_amt

    # Dose in mg enters the depot; ka*depot (mg/day) / 0.150 mg/nmol gives
    # nmol/day into the total-omalizumab state (control stream F1 = 1/MGPNM).
    d/dt(depot) <- -ka * depot
    alag(depot) <- tlag
    d/dt(central) <- ka * depot * 1000 / mw_omalizumab -
      (cl / vc) * free_omalizumab_amt - (cl_complex / vc_complex) * complex_amt
    d/dt(target_total) <- kprod_ige - (cl_ige / v_ige) * free_ige_amt -
      (cl_complex / vc_complex) * complex_amt

    # Pretreatment total IgE at the model's own steady state (Text S1
    # 'A_0(3) = RE*VE/CLE'), so it follows baseline IgE through RE and CLE
    # rather than being set from the BIGE value itself.
    target_total(0) <- kprod_ige * v_ige / cl_ige

    # Outputs. nmol/L * kDa = ng/mL; /1000 gives ug/mL for omalizumab
    # (the review reports troughs in ug/mL); /2.42 gives IU/mL for IgE
    # (Text S1 XTCE, ETCE, EFCE).
    Cc <- mw_omalizumab * (free_omalizumab_amt / vc + complex_amt / vc_complex) / 1000
    IgE_total <- mw_ige * (free_ige_amt / v_ige + complex_amt / vc_complex) / ige_ng_per_iu
    IgE_unbound <- mw_ige * (free_ige_amt / v_ige) / ige_ng_per_iu

    Cc ~ lnorm(expSd)
    IgE_total ~ lnorm(expSd_IgE_total)
    IgE_unbound ~ lnorm(expSd_IgE_unbound)
  })
}
