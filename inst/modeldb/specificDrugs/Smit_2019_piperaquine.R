Smit_2019_piperaquine <- function() {
  description <- paste(
    "Three-compartment oral population PK and simultaneous direct-effect Emax",
    "PD model for piperaquine (venous and capillary plasma concentrations and",
    "heart-rate-corrected QTcF interval) administered as 3-day",
    "dihydroartemisinin-piperaquine with or without high-dose ivermectin in",
    "141 Kenyan adults with uncomplicated malaria (IVERMAL trial; Smit 2019).",
    "Fitted simultaneously with Pmetrics NPAG; body-weight allometric scaling",
    "(centered on 60 kg) applies to CL/F (exponent 0.75) and Vc/F (exponent",
    "1), while Q1/F, Vp1/F, Q2/F, and Vp2/F are weight-independent, and ka is",
    "held at 1 1/h. Companion ivermectin model: modellib('Smit_2019_ivermectin').",
    sep = " "
  )
  reference <- paste(
    "Smit MR, Ochomo EO, Waterhouse D, Kwambai TK, Abong'o BO, Bousema T,",
    "Bayoh NM, Gimnig JE, Samuels AM, Desai MR, Phillips-Howard PA,",
    "Kariuki SK, Wang D, ter Kuile FO, Ward SA, Aljayyoussi G.",
    "Pharmacokinetics-Pharmacodynamics of High-Dose Ivermectin with",
    "Dihydroartemisinin-Piperaquine on Mosquitocidal Activity and",
    "QT-Prolongation (IVERMAL). Clin Pharmacol Ther. 2019;105(2):388-401.",
    "doi:10.1002/cpt.1219. PMID: 30125353. PMCID: PMC6585895.",
    sep = " "
  )
  vignette <- "Smit_2019_ivermectin_piperaquine"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling centered on 60 kg applied only to CL/F",
        "(exponent 0.75, Eq. S12) and Vc/F (exponent 1, Eq. S13). Q1/F,",
        "Vp1/F, Q2/F, and Vp2/F are explicitly weight-independent",
        "(Supplement 2 Text S2: 'Q1, VP1, Q2 and VP2 values were assumed to",
        "be weight independent as weight scaling for these parameters",
        "resulted in similar or poorer PK predictions'). Study range",
        "45-101 kg, median 60 kg.",
        sep = " "
      ),
      source_name = "WT"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = paste(
        "Screened in post hoc Spearman bivariate correlation analysis",
        "against primary and secondary piperaquine PK parameters and QTcF",
        "(Methods, Table S6; threshold rho > 0.3 and P < 0.05); not",
        "retained in the structural PK/PD model.",
        sep = " "
      )
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened in post hoc Spearman bivariate correlation analysis",
        "(Methods, Table S6); correlated with baseline QTcF (rho = 0.415)",
        "but not retained in the structural PK/PD model.",
        sep = " "
      )
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      notes = paste(
        "Screened in post hoc Spearman bivariate correlation analysis",
        "(Methods, Table S6); not retained in the structural PK/PD model.",
        sep = " "
      )
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "piperaquine",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "piperaquine",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "piperaquine",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral2 = list(
      analyte = "piperaquine",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 141L,
    n_studies = 1L,
    age_range = "nonpregnant adults (exact age range not tabulated in Smit 2019; see main trial Smit et al. 2018)",
    weight_range = "45-101 kg (Methods, PK and PD analysis)",
    weight_median = "60 kg",
    disease_state = "Uncomplicated Plasmodium falciparum malaria",
    dose_range = paste(
      "Oral dihydroartemisinin-piperaquine (DP; 960 mg/day piperaquine",
      "phosphate for a 60 kg adult for 3 days), co-administered with 3 days",
      "of ivermectin 0 (n = 46), 300 (n = 48), or 600 (n = 47) ug/kg/day;",
      "ivermectin did not alter piperaquine PK or QTcF prolongation",
      sep = " "
    ),
    regions = "Western Kenya",
    study = "IVERMAL (NCT02511353), randomized double-blind placebo-controlled parallel three-arm trial",
    notes = paste(
      "During 28 days of follow-up, 1,246 venous plasma piperaquine samples",
      "above LLOQ (1.5 ng/mL; 3/1,248 = 0.2% posttreatment BLOQ), 333 paired",
      "capillary plasma samples above LLOQ (1.5 ng/mL; 0% BLOQ), and 524",
      "QTcF intervals (251 paired with quantifiable venous piperaquine",
      "concentrations on days 0, 2, 2+4h, and 28) were collected (Table S2).",
      "Fitted simultaneously with Pmetrics v1.5.0 NPAG nonparametric maximum",
      "likelihood.",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters: Smit 2019 Table 1 ('Piperaquine' column;
    # median at reference body weight 60 kg)
    lka <- fixed(log(1)); label("First-order absorption rate constant ka (1/h)") # Table 1 'ka (hour-1)' Piperaquine = 1 (Fixed); Text S2 p. 4
    lcl <- log(97.1); label("Apparent clearance CL/F at 60 kg (L/h)") # Table 1 'CL/F (L/hour)' Piperaquine median = 97.1 (p5-p95: 20.0-177.3)
    lvc <- log(803.7); label("Apparent central volume of distribution Vc/F at 60 kg (L)") # Table 1 'V/F (L)' Piperaquine median = 803.7 (p5-p95: 149.1-1,999)
    lq <- log(1017.0); label("Apparent intercompartmental clearance to peripheral1 Q1/F (L/h)") # Table 1 'Q1/F (L/hour)' Piperaquine median = 1,017.0 (p5-p95: 197.5-4,079); weight-independent per Text S2
    lvp <- log(3796); label("Apparent first peripheral volume of distribution Vp1/F (L)") # Table 1 'VP1/F (L)' Piperaquine median = 3,796 (p5-p95: 415.1-14,918); weight-independent per Text S2
    lq2 <- log(156.4); label("Apparent intercompartmental clearance to peripheral2 Q2/F (L/h)") # Table 1 'Q2/F (L/hour)' Piperaquine median = 156.4 (p5-p95: 32.6-545.7); weight-independent per Text S2
    lvp2 <- log(35993); label("Apparent second peripheral volume of distribution Vp2/F (L)") # Table 1 'VP2/F (L)' Piperaquine median = 35,993 (p5-p95: 7,586-146,968); weight-independent per Text S2
    lcfcap <- log(1.55); label("Capillary-to-venous plasma piperaquine concentration ratio (unitless)") # Table 1 'Capillary/venous ratio' Piperaquine median = 1.55 (p5-p95: 1.1-2.8)

    # Allometric exponents (Supplement 2 Text S2, Eqs. S12-S13; Table 1)
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL/F (unitless)") # Table 1 and Eq. S12: (WT/60)^0.75
    cov_wt_vc <- fixed(1); label("Allometric exponent of body weight on Vc/F (unitless)") # Table 1 and Eq. S13: (WT/60)^1

    # Structural PD parameters: simultaneous direct-effect Emax model of
    # QTcF interval (Eq. 1; Hill coefficient = 1). Results ('Piperaquine PD')
    # and Supplement 2 Table S5 ('All Patients (N=141)').
    le0 <- log(399.3); label("Baseline heart-rate-corrected QTcF interval Emin (ms)") # Results & Table S5 'QTcF, baseline (Emin)' median = 399.3 ms (p5-p95: 377.5-416.3)
    lemax <- log(53.5); label("Maximum piperaquine-induced QTcF prolongation Emax (ms)") # Results & Table S5 'DeltaQTcF, maximum possible change from baseline (Emax)' median = 53.5 ms (p5-p95: 31.1-122.9)
    lec50 <- log(181.7); label("Venous piperaquine concentration giving half-maximal QTcF prolongation EC50 (ng/mL)") # Results & Table S5 'EC50' median = 181.7 ng/mL (p5-p95: 16.0-1200.0)

    # Inter-individual variability (Table 1 Piperaquine column).
    # Pmetrics NPAG estimates a nonparametric discrete joint distribution;
    # here each published marginal %CV is approximated by an independent
    # log-normal random effect with omega^2 = log(1 + CV^2) centered at the
    # published median. ka was fixed to 1 1/h without IIV. Correlation
    # matrix and PD parameter %CVs are not reported (Table S5 reports only
    # p5-p95, with 18 subjects capped at EC50 = 1200 ng/mL).
    etalcl ~ log(1 + 0.491^2) # Table 1 'CL/F' Piperaquine IIV = 49.1%; omega^2 = log(1 + 0.491^2) = 0.21598
    etalvc ~ log(1 + 0.690^2) # Table 1 'V/F' Piperaquine IIV = 69.0%; omega^2 = log(1 + 0.690^2) = 0.38940
    etalq ~ log(1 + 0.875^2) # Table 1 'Q1/F' Piperaquine IIV = 87.5%; omega^2 = log(1 + 0.875^2) = 0.56850
    etalvp ~ log(1 + 1.658^2) # Table 1 'VP1/F' Piperaquine IIV = 165.8%; omega^2 = log(1 + 1.658^2) = 1.32148
    etalq2 ~ log(1 + 0.828^2) # Table 1 'Q2/F' Piperaquine IIV = 82.8%; omega^2 = log(1 + 0.828^2) = 0.52211
    etalvp2 ~ log(1 + 0.962^2) # Table 1 'VP2/F' Piperaquine IIV = 96.2%; omega^2 = log(1 + 0.962^2) = 0.65516
    etalcfcap ~ log(1 + 0.361^2) # Table 1 'Capillary/venous ratio' Piperaquine IIV = 36.1%; omega^2 = log(1 + 0.361^2) = 0.12250

    # Residual error: Supplement 2 Text S2 ('Error model', p. 4).
    # Pmetrics weighted observations using SD = C0 + C1 * [obs] (plus fixed
    # process noise lambda = 0.1), with C0 set to LLOQ (1.5 ng/mL for both
    # venous and capillary) and C1 = 0.15 (or 0.20 within 10% of LLOQ).
    # PD residual error for QTcF is not published.
    addSd <- fixed(1.5); label("Additive assay error SD for venous piperaquine, set to LLOQ (ng/mL)") # Supplement 2 Text S2 p. 4: piperaquine venous C0 = 1.5 ng/mL (= LLOQ)
    propSd <- fixed(0.15); label("Proportional intra-assay error SD for venous piperaquine (fraction)") # Supplement 2 Text S2 p. 4: C1 = 0.15 (0.20 within 10% of LLOQ)
    addSd_Ccap <- fixed(1.5); label("Additive assay error SD for capillary piperaquine, set to LLOQ (ng/mL)") # Supplement 2 Text S2 p. 4: piperaquine capillary C0 = 1.5 ng/mL (= LLOQ)
    propSd_Ccap <- fixed(0.15); label("Proportional intra-assay error SD for capillary piperaquine (fraction)") # Supplement 2 Text S2 p. 4: C1 = 0.15 (0.20 within 10% of LLOQ)
    addSd_QTcF <- fixed(0); label("Additive residual SD for QTcF interval; not published (ms)") # PD residual error magnitude not published in Smit 2019
  })

  model({
    # 1. Individual PK parameters (Eqs. S12-S13; Q1/F, Vp1/F, Q2/F, Vp2/F
    # are weight-independent per Supplement 2 Text S2)
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (WT / 60)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 60)^cov_wt_vc
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)
    q2 <- exp(lq2 + etalq2)
    vp2 <- exp(lvp2 + etalvp2)
    cfcap <- exp(lcfcap + etalcfcap)

    # Individual PD parameters (Hill coefficient = 1)
    e0 <- exp(le0)
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    # 2. Micro-constants (Eqs. S7-S11)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # 3. Three-compartment oral PK ODEs (Eqs. S1-S4, Figure S1; amounts in mg).
    # Note: Supplement 2 Eq. S4 has a typographical slip printing '- k42 * X2'
    # instead of '- k42 * X4'; Eq. S2 and Figure S1 confirm '- k42 * X4'.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12 + k13) * central +
      k21 * peripheral1 + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # 4. Observations: venous (Eq. S5) and capillary (Eq. S6) concentrations
    # in ng/mL (1000 * mg / L = ng/mL), and absolute QTcF interval in ms
    # (Eq. 1).
    Cc <- 1000 * central / vc
    Ccap <- Cc * cfcap
    cc_pos <- max(Cc, 0)
    QTcF <- e0 + emax * cc_pos / (ec50 + cc_pos)

    # 5. Residual error (combined1 matches SD = C0 + C1 * pred)
    Cc ~ add(addSd) + prop(propSd) + combined1()
    Ccap ~ add(addSd_Ccap) + prop(propSd_Ccap) + combined1()
    QTcF ~ add(addSd_QTcF)
  })
}
