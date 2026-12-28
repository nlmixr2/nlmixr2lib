Buurman_2015_infliximab <- function() {
  description <- paste(
    "Two-compartment population PK model of infliximab (anti-TNF-alpha) in",
    "adult patients with inflammatory bowel disease (Crohn's disease and",
    "ulcerative colitis), with effects of treatment phase (induction vs.",
    "maintenance), anti-infliximab antibodies, sex, and baseline",
    "Harvey-Bradshaw Index (Buurman 2015)"
  )
  reference <- paste(
    "Buurman DJ, Maurer JM, Keizer RJ, Kosterink JGW, Dijkstra G.",
    "Population pharmacokinetics of infliximab in patients with inflammatory",
    "bowel disease: potential implications for dosing in clinical practice.",
    "Aliment Pharmacol Ther. 2015;42:529-539. doi:10.1111/apt.13299.",
    sep = " "
  )
  vignette <- "Buurman_2015_infliximab"
  units <- list(time = "day", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "infliximab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "infliximab", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    SEXF = list(
      description = "Biological sex indicator, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female) in this paper - see notes",
      notes = paste(
        "Canonical SEXF orientation is preserved (1 = female, 0 = male), while",
        "keeping Buurman 2015's verbatim female reference CL_pop = 0.199 L/day",
        "and male multiplier 1.345 (+34.5% higher CL in males) via",
        "(1 + cov_sexf_cl * (1 - SEXF)). Although the prose below Equation (2)",
        "on p. 534 prints 'SEX is defined as 0 for males and 1 for females',",
        "Results (p. 533: 'CL for male patients was estimated to be 35% higher",
        "than in females'), Discussion (p. 537), Figures 5-6, and Table 4 all",
        "confirm males have 1.345-fold higher CL and females are the 0.199 L/day",
        "reference. Cohort: 22 female / 20 male (Table 1a)."
      ),
      source_name = "SEX"
    ),
    ADA_POS = list(
      description = "Anti-drug antibody positivity (antibodies against infliximab, ATI)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ATI-negative)",
      notes = paste(
        "Time-invariant indicator for antibodies against infliximab (ATI)",
        "assayed at week 54 by radioimmunoassay (2/42 patients positive).",
        "Multiplicative factor 1.722 (+72.2%, reported as +72% in Table 3) on",
        "CL (Equation 1, p. 533). Renamed from source column 'ATI' to canonical",
        "ADA_POS per inst/references/covariate-columns.md."
      ),
      source_name = "ATI"
    ),
    TRTPH_MAINTENANCE = list(
      description = "Maintenance treatment-phase indicator, 1 = maintenance phase, 0 = induction phase",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (induction phase, weeks 0-6)",
      notes = paste(
        "Time-varying treatment-period indicator (Methods p. 530: 'induction",
        "(week 0-6) and maintenance (week 14, 22 and 54)'; p. 534: 'PERIOD is 0",
        "for induction phase and 1 for the maintenance phase'). Multiplicative",
        "factor 1.40 (+40%) on CL during maintenance (Equation 1, Table 3).",
        "Renamed from source column 'PERIOD' to canonical TRTPH_MAINTENANCE."
      ),
      source_name = "PERIOD"
    ),
    SCORE_HBI = list(
      description = "Baseline Harvey-Bradshaw Index (HBI) clinical disease-activity score",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-invariant baseline Harvey-Bradshaw Index (Table 1a: median 6,",
        "range 3-24; 8 missing values imputed to the cohort median of 6 per",
        "Methods p. 531, including UC patients). Applied to central volume Vc",
        "as (1 + cov_score_hbi_vc)^(SCORE_HBI - 6) = 0.964^(SCORE_HBI - 6),",
        "resolving the printed Equation (2) dropped-superscript typo",
        "('V_i = V_pop * 0.964 * (HBI - 6)') while staying strictly positive",
        "over the full lognormal(1.96, 0.53) simulation distribution and",
        "bootstrap CI. The linear alternative 1 - 0.036 * (SCORE_HBI - 6)",
        "agrees within ~0.5% on median trough over the observed HBI range 3-24."
      ),
      source_name = "HBI"
    )
  )

  covariatesDataExcluded <- list(
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = paste(
        "Baseline median 41 g/L (range 33-50; 1 missing; Table 1a). Retained in",
        "stepwise covariate modelling (negative effect on CL) but excluded from",
        "the final model because its relative effect size was below the 25%",
        "clinical-relevance threshold and its bootstrap 95% CI included 0",
        "(Results p. 533, Figure 2)."
      )
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Baseline median 75 kg (range 51-145; Table 1a). Tested on CL and Vc;",
        "not retained (published allometric weight relationships worsened fit",
        "in this cohort; Results p. 533, Discussion p. 537)."
      )
    ),
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      notes = "Baseline median 44 years (range 19-80; Table 1a). Screened; not retained."
    ),
    CRP = list(
      description = "C-reactive protein",
      units = "mg/L",
      type = "continuous",
      notes = paste(
        "Time-varying; baseline median 5.0 mg/L (range 5.0-105; Table 1a).",
        "Correlated with week-2 trough (R = 0.408, P = 0.010) but not retained",
        "in the final popPK model."
      )
    ),
    WBC = list(
      description = "White blood cell (leucocyte) count",
      units = "10^9/L",
      type = "continuous",
      notes = "Time-varying; baseline median 5.8 x 10^9/L (range 2.6-16; Table 1a). Screened; not retained."
    ),
    SMOKE = list(
      description = "Current-smoker binary indicator",
      units = "(binary)",
      type = "binary",
      notes = "Baseline 11 smokers / 31 non-smokers (Table 1a). Screened; not retained."
    ),
    IBD_CD = list(
      description = "Crohn's disease indicator (vs. ulcerative colitis)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "34 Crohn's disease / 8 ulcerative colitis (Table 1a). No significant",
        "difference in CL between UC and CD (Results p. 533); not retained."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 42L,
    n_studies = 1L,
    n_observations = 183L,
    age_range = "19-80 years",
    age_median = "44 years",
    weight_range = "51-145 kg",
    weight_median = "75 kg",
    sex_female_pct = 52.4,
    disease_state = "Inflammatory bowel disease: 34 Crohn's disease (81.0%) and 8 ulcerative colitis (19.0%), all responders in clinical remission at week 54",
    dose_range = "5 mg/kg IV infusion at weeks 0, 2, and 6 (induction) followed by maintenance every 8 weeks for >=40 weeks",
    regions = "Single-center retrospective cohort, University Medical Center Groningen, Groningen, The Netherlands (2007-2012)",
    baseline_hbi = "median 6 (range 3-24; 8 missing); declined to median 2.5 (range 0-9) at week 54",
    baseline_albumin = "median 41 g/L (range 33-50; 1 missing)",
    baseline_crp = "median 5.0 mg/L (range 5.0-105)",
    ati_positive = "2/42 patients (4.8%) at week 54",
    co_medication = paste(
      "Baseline immunomodulators/steroids: thiopurines 26/42 (azathioprine 20,",
      "mercaptopurine 6), steroids 19/42 (budesonide 11, prednisolone 5),",
      "mesalazine/5-ASA 10/42, methotrexate 8/42; no baseline medication 4,",
      "monotherapy 20, combination therapy 18 (Tables 1a-1b)"
    ),
    notes = paste(
      "Baseline demographics per Buurman 2015 Tables 1a and 1b (n = 42).",
      "188 serum IFX trough samples were collected before infusions at weeks",
      "0, 2, 6, 14, 22, and 54 (Sanquin ELISA, LLOQ 0.002 mg/L; none BLQ);",
      "5 observations with CWRES > 3.5 were excluded as outliers, leaving 183",
      "observations. ATI was assayed at week 54 by radioimmunoassay.",
      "Reference subject: female, ATI-negative, induction phase (PERIOD = 0),",
      "baseline HBI = 6."
    )
  )

  ini({
    # Structural PK parameters for reference subject (female, ATI-negative,
    # induction phase PERIOD = 0, baseline HBI = 6); Buurman 2015 Table 3.
    lcl <- log(0.199);  label("Population clearance CL for female ATI-negative induction reference (L/day)")  # Buurman 2015 Table 3: CL = 0.199 L/day (RSE 6%, 95% CI 0.161-0.228)
    lvc <- log(4.94);   label("Central volume of distribution Vc at median baseline HBI of 6 (L)")            # Buurman 2015 Table 3: Vcc = 4.94 L (RSE 10%, 95% CI 3.030-5.800)
    lq  <- log(0.0618); label("Inter-compartmental clearance Q (L/day)")                                      # Buurman 2015 Table 3: Q = 0.0618 L/day (RSE 23%, 95% CI 0.038-0.104)
    lvp <- log(3.13);   label("Peripheral volume of distribution Vp (L)")                                     # Buurman 2015 Table 3: Vp = 3.13 L (RSE 32%, 95% CI 1.360-5.940)

    # Covariate effects on CL and Vc (Buurman 2015 Equations 1-2 and Table 3).
    # Equation (1) reports 3-significant-digit multipliers (1.345^SEX,
    # 1.722^ATI, 1.40^PERIOD) corresponding to Table 3's rounded percentages
    # (+35%, +72%, +40%).
    cov_trtph_maintenance_cl <-  0.40;   label("Fractional increase in CL during maintenance phase (fraction)")                       # Buurman 2015 Eq. 1: 1.40^PERIOD; Table 3 row 'theta_period' = +40% (RSE 11%, 95% CI 15-94%)
    cov_ada_cl               <-  0.722;  label("Fractional increase in CL with anti-infliximab antibodies (fraction)")                # Buurman 2015 Eq. 1: 1.722^ATI; Table 3 row 'theta_ATI' = +72% (RSE 35%, 95% CI 24-136%)
    cov_sexf_cl              <-  0.345;  label("Fractional increase in CL for male sex relative to female reference (fraction)")       # Buurman 2015 Eq. 1: 1.345^SEX; Table 3 row 'theta_sex' = +35% (RSE 34%, 95% CI 12-59%)
    cov_score_hbi_vc         <- -0.036;  label("Fractional change in Vc per baseline HBI point from median 6 (unitless)")              # Buurman 2015 Eq. 2: 0.964 (= 1 - 0.036); Table 3 row 'Theta_HBI' = -3.6% per HBI point (RSE 28%, 95% CI -7.5 to -0.4)

    # Inter-individual variability (diagonal; no off-diagonal covariance
    # reported in Table 3; EBE shrinkage 3% for both CL and Vc).
    # CV% converted to log-normal variance via omega^2 = log(CV^2 + 1).
    etalcl ~ 0.031886  # Buurman 2015 Table 3: BSV in CL = 18.0% (RSE 18%, 95% CI 7.7-27%); omega^2 = log(0.180^2 + 1) = 0.031886
    etalvc ~ 0.028821  # Buurman 2015 Table 3: BSV in Vc = 17.1% (RSE 31%, 95% CI 1.5-33%); omega^2 = log(0.171^2 + 1) = 0.028821

    # Residual error (combined proportional + additive; shrinkage 11%).
    propSd <- 0.217; label("Proportional residual error SD (fraction)")  # Buurman 2015 Table 3: sigma_prop = 21.7% (RSE 30%, 95% CI 8.0-32%)
    addSd  <- 0.98;  label("Additive residual error SD (mg/L)")          # Buurman 2015 Table 3: sigma_add = 0.98 mg/L (RSE 18%, 95% CI 0.61-1.54)
  })

  model({
    # 1. Derived covariate terms
    # Canonical SEXF is 1 = female, 0 = male. Buurman 2015 Eq. (1) has CL_pop =
    # 0.199 L/day as the female reference and multiplies CL by 1.345 for males.
    sex_male <- 1 - SEXF

    # 2. Individual PK parameters (Buurman 2015 Eqs. 1 and 2)
    # Eq. (1): CL_i = CL_pop * 1.345^SEX * 1.722^ATI * 1.40^PERIOD.
    # For binary 0/1 indicators, (1 + e * cov) equals (1 + e)^cov identically.
    cl <- exp(lcl + etalcl) *
      (1 + cov_sexf_cl * sex_male) *
      (1 + cov_ada_cl * ADA_POS) *
      (1 + cov_trtph_maintenance_cl * TRTPH_MAINTENANCE)

    # Eq. (2): geometric/power form V_i = V_pop * 0.964^(HBI - 6), resolving
    # the printed dropped superscript 'V_i = V_pop * 0.964 * (HBI - 6)'.
    vc <- exp(lvc + etalvc) * (1 + cov_score_hbi_vc)^(SCORE_HBI - 6)

    q  <- exp(lq)
    vp <- exp(lvp)

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. ODE system (two-compartment IV model)
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-                   k12 * central - k21 * peripheral1

    # 5. Observation and residual error
    # Dose in mg and central volume in L -> concentration in mg/L (= ug/mL).
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
