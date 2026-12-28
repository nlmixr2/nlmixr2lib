Schilling_2022_selatogrel <- function() {
  description <- paste(
    "Joint population PK/PD model for subcutaneous selatogrel and",
    "inhibition of platelet aggregation (IPA, VerifyNow P2Y12 assay) in",
    "healthy subjects and subjects with mild (Child-Pugh A) or moderate",
    "(Child-Pugh B) hepatic impairment following a single 16 mg s.c. dose",
    "(Schilling 2022). Two-compartment PK disposition with a single",
    "absorption transit compartment sharing the absorption rate constant",
    "ka; body weight scales CL and Vc as power functions centred on",
    "83.3429 kg, and mild or moderate hepatic impairment reduces CL and Vc.",
    "Indirect-response PD turnover model on normalized P2Y12 reaction",
    "units (pru, baseline 1) where selatogrel plasma concentration",
    "inhibits zero-order synthesis kin via a sigmoidal Imax = 1 function",
    "to yield IPA = 100 * (1 - pru) (%); hepatic impairment lowers both",
    "IC50 and the Hill coefficient."
  )
  reference <- paste(
    "Schilling U, Hsin CH, Delahaye S, Krause A, Wuelfrath H, Halabi A,",
    "Dingemanse J. Influence of hepatic impairment on the pharmacokinetics",
    "and pharmacodynamics of the P2Y12 receptor antagonist selatogrel.",
    "Clin Transl Sci. 2022;15(8):1906-1915. doi:10.1111/cts.13298"
  )
  vignette <- "Schilling_2022_selatogrel"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(
      analyte = "selatogrel",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "selatogrel",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "selatogrel",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "selatogrel",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    pru = list(
      analyte = "normalized P2Y12 reaction unit (PRU / baseline)",
      units = "unitless",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline body weight. Enters CL and Vc as power functions",
        "(WT / 83.3429)^beta (Mlxtran setup in Supplement 1: logtWT =",
        "log(WT/83.3429); Table S1 footnote prints the rounded typical",
        "weight 83.34 kg). Mean (SD) weight: 82.4 (8.9) kg healthy,",
        "89.0 (17.4) kg mild HI, 84.5 (15.9) kg moderate HI (Table 1)."
      ),
      source_name = "WT"
    ),
    HEPIMP_MILD = list(
      description = "Mild hepatic impairment indicator (1 = Child-Pugh A, 0 = healthy or moderate)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (healthy control when HEPIMP_MOD = 0)",
      notes = paste(
        "Child-Pugh Class A (score 5-6) due to liver cirrhosis (n = 8:",
        "6 score 5, 2 score 6; Table 1). Mutually exclusive with",
        "HEPIMP_MOD; both 0 selects matched healthy controls. Maps the",
        "categorical LiverStatus = 'mild' level in Mlxtran. Enters",
        "multiplicatively as exp(cov_hepimp_mild_* * HEPIMP_MILD) on CL",
        "(-32%), Vc (-18%), IC50 (-49%), and Hill coefficient (-32%)",
        "(Table S1)."
      ),
      source_name = "LiverStatus (mild)"
    ),
    HEPIMP_MOD = list(
      description = "Moderate hepatic impairment indicator (1 = Child-Pugh B, 0 = healthy or mild)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (healthy control when HEPIMP_MILD = 0)",
      notes = paste(
        "Child-Pugh Class B (score 7-9) due to liver cirrhosis (n = 8:",
        "5 score 7, 1 score 8, 2 score 9; Table 1). Mutually exclusive",
        "with HEPIMP_MILD; both 0 selects matched healthy controls.",
        "Maps the categorical LiverStatus = 'moderate' level in Mlxtran.",
        "Enters multiplicatively as exp(cov_hepimp_mod_* * HEPIMP_MOD) on",
        "CL (-66%), Vc (-50%), IC50 (-97%), and Hill coefficient (-58%)",
        "(Table S1)."
      ),
      source_name = "LiverStatus (moderate)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 23L,
    n_studies = 1L,
    n_observations = paste(
      "368 selatogrel plasma concentrations and 222 IPA observations from",
      "23 evaluable subjects (24 enrolled; 1 healthy male subject excluded",
      "from PK/PD analysis due to unmeasurable plasma concentrations and",
      "absent PD response; Methods 'Pharmacokinetic/pharmacodynamic modeling'",
      "and Results 'Study population')."
    ),
    age_range = paste(
      "18-79 years by protocol; mean (SD): 60.0 (4.6) healthy,",
      "64.5 (7.5) mild HI, 55.4 (10.2) moderate HI years (Table 1)"
    ),
    weight_range = paste(
      "mean (SD): 82.4 (8.9) healthy, 89.0 (17.4) mild HI,",
      "84.5 (15.9) moderate HI kg; reference weight 83.34 kg (Table 1, Table S1)"
    ),
    bmi_range = paste(
      "18.5-35.0 kg/m^2 by protocol; mean (SD): 27.6 (1.7) healthy,",
      "28.6 (4.0) mild HI, 27.7 (4.9) moderate HI kg/m^2 (Table 1)"
    ),
    sex_female_pct = 29.2,
    race_ethnicity = c(White = 100),
    disease_state = paste(
      "Matched healthy controls (n = 8 enrolled, 7 evaluable), mild",
      "hepatic impairment due to liver cirrhosis (Child-Pugh A, n = 8),",
      "and moderate hepatic impairment due to liver cirrhosis",
      "(Child-Pugh B, n = 8)"
    ),
    hepatic_function = paste(
      "Child-Pugh A (n = 8: 6 score 5, 2 score 6; mean albumin 42.9 g/L,",
      "PT 9.4 s, total bilirubin 0.7 mg/dL); Child-Pugh B (n = 8: 5 score 7,",
      "1 score 8, 2 score 9; mean albumin 38.0 g/L, PT 10.4 s, total",
      "bilirubin 1.6 mg/dL); healthy controls (n = 8: mean albumin 40.5 g/L,",
      "PT 9.4 s, total bilirubin 0.5 mg/dL) (Table 1)"
    ),
    dose_range = "Single 16 mg subcutaneous (s.c.) injection in the right thigh under fasted conditions",
    regions = "Single center in Germany (BfArM; Ethics Committee Schleswig-Holstein)",
    notes = paste(
      "Prospective, open-label, single-center, single-dose phase I study",
      "(NCT04406896; Study 108 in Mlxtran). Of 24 enrolled subjects (17 male,",
      "7 female; 29.2% female overall, 30.4% among 23 PK/PD-evaluable), one",
      "healthy male had no measurable selatogrel concentrations or PD",
      "response and was excluded from PK/PD analysis. PK sampled predose",
      "through 48 h (LC-MS/MS, LLOQ 1.0 ng/mL; BLQ left-censored). PD",
      "measured via VerifyNow P2Y12 assay in PPACK whole blood through 48 h",
      "and expressed as %IPA relative to mean baseline PRU (day -1 and day 1",
      "predose). Estimated by SAEM in Monolix 2020R1; simulated in Simulx",
      "2020R1. Demographics from Schilling 2022 Table 1."
    )
  )

  ini({
    # ==================================================================
    # STRUCTURAL PK PARAMETERS (Supplement 1 Table S1)
    # ==================================================================
    # Table S1 reports final population estimates at reference weight
    # 83.3429 kg (printed as 83.34 kg in Table S1 footnote) for healthy
    # controls. PK parameters were estimated in the PK step and held
    # fixed during sequential PD fitting (Mlxtran method=FIXED); they
    # remain estimable here because they are the final PK estimates with
    # reported RSEs in Table S1.
    lcl <- log(13.90); label("Apparent clearance at 83.3429 kg in healthy subjects, CL/F (L/h)") # Supplement 1 Table S1: CL = 13.90 L/h (RSE 9.42%)
    lvc <- log(20.64); label("Apparent central volume at 83.3429 kg in healthy subjects, Vc/F (L)") # Supplement 1 Table S1: Vc = 20.64 L (RSE 0.03%; table prints '(L/h)' unit typo)
    lq  <- log(1.57);  label("Apparent intercompartmental clearance, Q/F (L/h)") # Supplement 1 Table S1: Q = 1.57 L/h (RSE 11.40%; table prints '(L)' unit typo)
    lvp <- log(9.72);  label("Apparent peripheral volume, Vp/F (L)") # Supplement 1 Table S1: Vp = 9.72 L (RSE 9.90%)
    lka <- log(5.24);  label("First-order absorption and transit rate constant, Ka (1/h)") # Supplement 1 Table S1: Ka = 5.24 1/h (RSE 11.00%)

    # ==================================================================
    # PK COVARIATE EFFECTS (Supplement 1 Table S1 & Mlxtran)
    # ==================================================================
    # Body-weight power exponents on CL and Vc: (WT / 83.3429)^beta.
    cov_wt_cl <- 0.70; label("Power exponent of body weight on CL (unitless)") # Supplement 1 Table S1: beta_CL_WT = 0.70 (RSE 46.70%, p = 0.032)
    cov_wt_vc <- 1.00; label("Power exponent of body weight on Vc (unitless)") # Supplement 1 Table S1: beta_Vc_WT = 1.00 (RSE 0.11%, p < 0.001)

    # Hepatic impairment effects on CL and Vc. Monolix applies
    # exp(beta * indicator) to log-normal parameters; Table S1 reports
    # relative changes (exp(beta) - 1) * 100%, so beta = log(1 + rel_chg).
    cov_hepimp_mild_cl <- log(1 - 0.32); label("Log-scale effect of mild hepatic impairment on CL (unitless)") # Supplement 1 Table S1: CL_mild_HI = -32% (RSE 34.40%, p = 0.004)
    cov_hepimp_mod_cl  <- log(1 - 0.66); label("Log-scale effect of moderate hepatic impairment on CL (unitless)") # Supplement 1 Table S1: CL_moderate_HI = -66% (RSE 12.30%, p < 0.001)
    cov_hepimp_mild_vc <- log(1 - 0.18); label("Log-scale effect of mild hepatic impairment on Vc (unitless)") # Supplement 1 Table S1: Vc_mild_HI = -18% (RSE 0.23%, p < 0.001)
    cov_hepimp_mod_vc  <- log(1 - 0.50); label("Log-scale effect of moderate hepatic impairment on Vc (unitless)") # Supplement 1 Table S1: Vc_moderate_HI = -50% (RSE 0.064%, p < 0.001)

    # ==================================================================
    # INDIRECT-RESPONSE PD PARAMETERS (Supplement 1 Table S1)
    # ==================================================================
    # Normalized PRU turnover: d(pru)/dt = kin * (1 - I(Cc)) - kout * pru,
    # with pru(0) = 1 and IPA = 100 * (1 - pru). Kin is the only
    # parameter reported as Fixed in Table S1.
    lkin  <- fixed(log(130.54)); label("Zero-order synthesis rate constant of normalized PRU, Kin (1/h)") # Supplement 1 Table S1: Kin = 130.54 (RSE Fixed; table prints '(h)' unit typo)
    lkout <- log(131.36);        label("First-order degradation rate constant of normalized PRU, Kout (1/h)") # Supplement 1 Table S1: Kout = 131.36 1/h (RSE 0.49%)
    lic50 <- log(6.62);          label("Selatogrel concentration at half-maximal inhibition in healthy subjects, IC50 (ng/mL)") # Supplement 1 Table S1 & main text p. 1913: IC50 = 6.62 ng/mL (RSE 46.30%)
    hill  <- 1.24;               label("Hill coefficient (steepness of concentration-effect curve) in healthy subjects, gamma (unitless)") # Supplement 1 Table S1: gamma = 1.24 (RSE 10.70%); bare hill per Monolix gamma_pop scale

    # Hepatic impairment effects on IC50 and Hill coefficient (gamma).
    # Table S1 relative changes reproduce main text p. 1913 IC50 values:
    # 6.62 * (1 - 0.49) = 3.38 ng/mL (mild), 6.62 * (1 - 0.97) = 0.20 ng/mL (moderate).
    cov_hepimp_mild_ic50 <- log(1 - 0.49); label("Log-scale effect of mild hepatic impairment on IC50 (unitless)") # Supplement 1 Table S1: IC50_mild_HI = -49% (RSE 96.20%, p = 0.30)
    cov_hepimp_mod_ic50  <- log(1 - 0.97); label("Log-scale effect of moderate hepatic impairment on IC50 (unitless)") # Supplement 1 Table S1: IC50_moderate_HI = -97% (RSE 32.40%, p = 0.0020)
    cov_hepimp_mild_hill <- log(1 - 0.32); label("Log-scale effect of mild hepatic impairment on Hill coefficient (unitless)") # Supplement 1 Table S1: gamma_mild_HI = -32% (RSE 39.80%, p = 0.012)
    cov_hepimp_mod_hill  <- log(1 - 0.58); label("Log-scale effect of moderate hepatic impairment on Hill coefficient (unitless)") # Supplement 1 Table S1: gamma_moderate_HI = -58% (RSE 22.70%, p < 0.001)

    # ==================================================================
    # INTER-INDIVIDUAL VARIABILITY (Supplement 1 Table S1)
    # ==================================================================
    # Table S1 reports omega (SD of log-normal random effect) and CV% =
    # 100 * sqrt(exp(omega^2) - 1); nlmixr2 takes variance omega^2.
    # Table S1 reports corr_Vc_CL = 1.00 (RSE 0.53%), which yields a
    # rank-1 singular 2x2 matrix; the off-diagonal is nudged to 0.99 *
    # 0.24 * 0.00079 so the covariance matrix is positive definite while
    # preserving both published variances exactly.
    etalcl + etalvc ~ c(
      0.24^2,
      0.99 * 0.24 * 0.00079,
      0.00079^2
    ) # Supplement 1 Table S1: omega_CL = 0.24 (CV 24.35%), omega_Vc = 0.00079 (CV 0.080%), corr_Vc_CL = 1.00 (nudged to 0.99 for positive-definiteness)
    etalq    ~ 0.45^2    # Supplement 1 Table S1: omega_Q = 0.45 (CV 47.38%, RSE 20.60%)
    etalvp   ~ 0.43^2    # Supplement 1 Table S1: omega_Vp = 0.43 (CV 45.07%, RSE 17.20%)
    etalka   ~ 0.48^2    # Supplement 1 Table S1: omega_Ka = 0.48 (CV 50.09%, RSE 18.60%)
    etalkin  ~ 0.0026^2  # Supplement 1 Table S1: omega_Kin = 0.0026 (CV 0.26%, RSE 47.20%)
    etalkout ~ 0.0027^2  # Supplement 1 Table S1: omega_Kout = 0.0027 (CV 0.27%, RSE 142.00%)
    etalic50 ~ 1.12^2    # Supplement 1 Table S1: omega_IC50 = 1.12 (CV 158.30%, RSE 21.90%)
    etahill  ~ 0.23^2    # Supplement 1 Table S1: omega_gamma = 0.23 (CV 23.31%, RSE 29.60%)

    # ==================================================================
    # RESIDUAL UNEXPLAINED VARIABILITY (Supplement 1 Table S1)
    # ==================================================================
    # PK: proportional error (Mlxtran: y1 = proportional(b1)).
    # PD: combined1 additive + proportional error on %IPA (Table S1:
    # a2 = 6.45, b2 = 0.043; Mlxtran: errorModel=combined1(a2, b2)).
    propSd     <- 0.18;  label("Selatogrel proportional residual SD (fraction)") # Supplement 1 Table S1: b1 = 0.18 (RSE 5.22%)
    addSd_IPA  <- 6.45;  label("IPA additive residual SD (%)") # Supplement 1 Table S1: a2 = 6.45 (RSE 13.38%)
    propSd_IPA <- 0.043; label("IPA proportional residual SD (fraction)") # Supplement 1 Table S1: b2 = 0.043 (RSE 48.0%)
  })

  model({
    # 1. Individual PK parameters (Monolix Mlxtran [INDIVIDUAL] block)
    cl <- exp(
      lcl +
        cov_hepimp_mild_cl * HEPIMP_MILD +
        cov_hepimp_mod_cl * HEPIMP_MOD +
        etalcl
    ) * (WT / 83.3429)^cov_wt_cl
    vc <- exp(
      lvc +
        cov_hepimp_mild_vc * HEPIMP_MILD +
        cov_hepimp_mod_vc * HEPIMP_MOD +
        etalvc
    ) * (WT / 83.3429)^cov_wt_vc
    q  <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)
    ka <- exp(lka + etalka)

    # 2. Individual PD parameters (Monolix Mlxtran [INDIVIDUAL] block)
    kin  <- exp(lkin + etalkin)
    kout <- exp(lkout + etalkout)
    ic50 <- exp(
      lic50 +
        cov_hepimp_mild_ic50 * HEPIMP_MILD +
        cov_hepimp_mod_ic50 * HEPIMP_MOD +
        etalic50
    )
    hill_i <- hill * exp(
      cov_hepimp_mild_hill * HEPIMP_MILD +
        cov_hepimp_mod_hill * HEPIMP_MOD +
        etahill
    )

    # 3. Micro-constants (Monolix PK block)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. PK ODE system (Supplement 1 Figure S1 & Monolix PK block):
    #    s.c. depot -> single transit compartment (rate ka) -> central (rate ka),
    #    with two-compartment disposition (central <-> peripheral1).
    d/dt(depot)       <- -ka * depot
    d/dt(transit1)    <-  ka * depot - ka * transit1
    d/dt(central)     <-  ka * transit1 - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 5. PD indirect-response ODE (Supplement 1 Monolix EQUATION block):
    #    R_0 = 1; ddt_R = kin * (1 - max(Cc,0)^gamma / (max(Cc,0)^gamma + IC50^gamma)) - kout * R.
    #    Concentration is written inline as max(central, 0) / vc * 1000
    #    (mg/L * 1000 = ng/mL, matching IC50 in ng/mL) so it never depends
    #    on an algebraic intermediate inside d/dt().
    d/dt(pru) <- kin * (
      1 - (max(central, 0) / vc * 1000)^hill_i /
        ((max(central, 0) / vc * 1000)^hill_i + ic50^hill_i)
    ) - kout * pru
    pru(0) <- 1

    # 6. Observations and residual error
    #    Doses are in mg and volumes in L -> central / vc * 1000 gives ng/mL.
    Cc  <- central / vc * 1000
    IPA <- 100 * (1 - pru)

    Cc  ~ prop(propSd)
    IPA ~ add(addSd_IPA) + prop(propSd_IPA) + combined1()
  })
}
