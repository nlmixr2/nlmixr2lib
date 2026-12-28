Smit_2019_ivermectin <- function() {
  description <- paste(
    "Two-compartment oral population PK and simultaneous direct-effect Emax",
    "PD model for high-dose ivermectin (venous and capillary plasma",
    "concentrations and Anopheles gambiae mosquitocidal mortality rate) when",
    "co-administered for 3 days with dihydroartemisinin-piperaquine in 141",
    "Kenyan adults with uncomplicated malaria (IVERMAL trial; Smit 2019).",
    "Fitted simultaneously with Pmetrics NPAG; body-weight allometric scaling",
    "(centered on 60 kg) applies to CL/F (exponent 0.75) and Vc/F (exponent",
    "1), while Q1/F and Vp1/F are weight-independent. Companion piperaquine",
    "model: modellib('Smit_2019_piperaquine').",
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
        "(exponent 0.75, Eq. S12) and Vc/F (exponent 1, Eq. S13). Q1/F and",
        "Vp1/F are explicitly weight-independent (Supplement 2 Text S2:",
        "'Q1, VP1, Q2 and VP2 values were assumed to be weight independent",
        "as weight scaling for these parameters resulted in similar or",
        "poorer PK predictions'). Study range 45-101 kg, median 60 kg.",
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
        "against primary and secondary ivermectin PK parameters",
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
        "(Methods, Table S6); not retained in the structural PK/PD model.",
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
      analyte = "ivermectin",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "ivermectin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "ivermectin",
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
      "Oral ivermectin 0 (placebo, n = 46), 300 (n = 48), or 600 (n = 47)",
      "ug/kg/day for 3 days, co-administered with 3 days of",
      "dihydroartemisinin-piperaquine (DP)",
      sep = " "
    ),
    regions = "Western Kenya",
    study = "IVERMAL (NCT02511353), randomized double-blind placebo-controlled parallel three-arm trial",
    notes = paste(
      "During 28 days of follow-up, 1,393 venous plasma samples (534 above",
      "ivermectin venous LLOQ of 5 ng/mL; 277/805 = 34.4% BLOQ in ivermectin",
      "arms), 335 paired capillary plasma samples (181 above capillary LLOQ",
      "of 10 ng/mL; 44/224 = 19.6% BLOQ), and 850 mosquito-cluster mortality",
      "rates (from 91,109 Anopheles gambiae s.s. mosquitoes; 246 paired with",
      "quantifiable venous ivermectin concentrations) were collected (Table S2).",
      "Fitted with Pmetrics v1.5.0 NPAG nonparametric maximum likelihood.",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters: Smit 2019 Table 1 ('Ivermectin simultaneous
    # PK/PD model' column; median at reference body weight 60 kg)
    lka <- log(0.474); label("First-order absorption rate constant ka (1/h)") # Table 1 'ka (hour-1)' simultaneous PK/PD median = 0.474 (p5-p95: 0.15-6.93)
    lcl <- log(10.9); label("Apparent clearance CL/F at 60 kg (L/h)") # Table 1 'CL/F (L/hour)' simultaneous PK/PD median = 10.9 (p5-p95: 6.6-26.1)
    lvc <- log(161.7); label("Apparent central volume of distribution Vc/F at 60 kg (L)") # Table 1 'V/F (L)' simultaneous PK/PD median = 161.7 (p5-p95: 70.9-760.4)
    lq <- log(21.1); label("Apparent intercompartmental clearance Q1/F (L/h)") # Table 1 'Q1/F (L/hour)' simultaneous PK/PD median = 21.1 (p5-p95: 9.7-116.4); weight-independent per Text S2
    lvp <- log(612.4); label("Apparent peripheral volume of distribution Vp1/F (L)") # Table 1 'VP1/F (L)' simultaneous PK/PD median = 612.4 (p5-p95: 253.0-1,879); weight-independent per Text S2
    lcfcap <- log(1.33); label("Capillary-to-venous plasma ivermectin concentration ratio (unitless)") # Table 1 'Capillary/venous ratio' simultaneous PK/PD median = 1.33 (p5-p95: 0.98-1.63)

    # Allometric exponents (Supplement 2 Text S2, Eqs. S12-S13; Table 1)
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL/F (unitless)") # Table 1 and Eq. S12: (WT/60)^0.75
    cov_wt_vc <- fixed(1); label("Allometric exponent of body weight on Vc/F (unitless)") # Table 1 and Eq. S13: (WT/60)^1

    # Structural PD parameters: simultaneous direct-effect Emax model of
    # mosquito mortality incidence density rate (deaths per 100 mosquito-days
    # observed over a 14-day survival assay; Hill coefficient = 1 per Eq. 1
    # and Discussion). Table 2 ('Simultaneous PK/PD model') and Supplement 1
    # ('IVERMAL dose-response calculator').
    le0 <- log(3.9); label("Baseline mosquito mortality incidence density rate Emin, per 100 mosquito-days (1/day)") # Table 2 'Emin (deaths/100 days)' simultaneous PK/PD median = 3.9 (p5-p95: 2.9-5.8); Supplement 1 Emin = 3.9
    lemax <- log(49.5); label("Maximum ivermectin-induced increase in mosquito mortality rate Emax, per 100 mosquito-days (1/day)") # Supplement 1 'Emax' = 49.5 deaths/100 days; Table 2 'Emax + Emin' simultaneous PK/PD median = 53.4 (p5-p95: 36.7-67.5), 53.4 - 3.9 = 49.5
    lec50 <- log(15.9); label("Venous ivermectin concentration giving half-maximal mosquitocidal effect EC50 (ng/mL)") # Table 2 'EC50 (ng/mL)' simultaneous PK/PD median = 15.9 (p5-p95: 5.3-36.4); Supplement 1 EC50 = 15.9

    # Inter-individual variability (Table 1 simultaneous PK/PD column).
    # Pmetrics NPAG estimates a nonparametric discrete joint distribution;
    # here each published marginal %CV is approximated by an independent
    # log-normal random effect with omega^2 = log(1 + CV^2) centered at the
    # published median. Correlation matrix and PD parameter %CVs are not
    # reported (Table 2 reports only p5-p95 for PD parameters).
    etalka ~ log(1 + 1.635^2) # Table 1 'ka' simultaneous PK/PD IIV = 163.5%; omega^2 = log(1 + 1.635^2) = 1.30106
    etalcl ~ log(1 + 0.574^2) # Table 1 'CL/F' simultaneous PK/PD IIV = 57.4%; omega^2 = log(1 + 0.574^2) = 0.28479
    etalvc ~ log(1 + 1.127^2) # Table 1 'V/F' simultaneous PK/PD IIV = 112.7%; omega^2 = log(1 + 1.127^2) = 0.81984
    etalq ~ log(1 + 1.005^2) # Table 1 'Q1/F' simultaneous PK/PD IIV = 100.5%; omega^2 = log(1 + 1.005^2) = 0.69815
    etalvp ~ log(1 + 0.821^2) # Table 1 'VP1/F' simultaneous PK/PD IIV = 82.1%; omega^2 = log(1 + 0.821^2) = 0.51524
    etalcfcap ~ log(1 + 0.291^2) # Table 1 'Capillary/venous ratio' simultaneous PK/PD IIV = 29.1%; omega^2 = log(1 + 0.291^2) = 0.08129

    # Residual error: Supplement 2 Text S2 ('Error model', p. 4).
    # Pmetrics weighted observations using SD = C0 + C1 * [obs] (plus fixed
    # process noise lambda = 0.1), with C0 set to LLOQ (5 ng/mL venous,
    # 10 ng/mL capillary) and C1 = 0.15 (or 0.20 within 10% of LLOQ).
    # PD residual error for mosquito mortality rate is not published.
    addSd <- fixed(5); label("Additive assay error SD for venous ivermectin, set to LLOQ (ng/mL)") # Supplement 2 Text S2 p. 4: ivermectin venous C0 = 5 ng/mL (= LLOQ)
    propSd <- fixed(0.15); label("Proportional intra-assay error SD for venous ivermectin (fraction)") # Supplement 2 Text S2 p. 4: C1 = 0.15 (0.20 within 10% of LLOQ)
    addSd_Ccap <- fixed(10); label("Additive assay error SD for capillary ivermectin, set to LLOQ (ng/mL)") # Supplement 2 Text S2 p. 4: ivermectin capillary C0 = 10 ng/mL (= LLOQ)
    propSd_Ccap <- fixed(0.15); label("Proportional intra-assay error SD for capillary ivermectin (fraction)") # Supplement 2 Text S2 p. 4: C1 = 0.15 (0.20 within 10% of LLOQ)
    addSd_mortality_rate <- fixed(0); label("Additive residual SD for mosquito mortality rate; not published, per 100 mosquito-days (1/day)") # PD residual error magnitude not published in Smit 2019
  })

  model({
    # 1. Individual PK parameters (Eqs. S12-S13; Q1/F and Vp1/F weight-independent)
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * (WT / 60)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 60)^cov_wt_vc
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)
    cfcap <- exp(lcfcap + etalcfcap)

    # Individual PD parameters (Hill coefficient = 1)
    e0 <- exp(le0)
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    # 2. Micro-constants (Eqs. S7-S9)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 3. Two-compartment oral PK ODEs (Eqs. S1-S3, Figure S1; amounts in mg)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 4. Observations: venous (Eq. S5) and capillary (Eq. S6) concentrations
    # in ng/mL (1000 * mg / L = ng/mL), and mosquito mortality incidence
    # density rate in deaths per 100 mosquito-days (Eq. 1).
    Cc <- 1000 * central / vc
    Ccap <- Cc * cfcap
    cc_pos <- max(Cc, 0)
    mortality_rate <- e0 + emax * cc_pos / (ec50 + cc_pos)

    # 5. Residual error (combined1 matches SD = C0 + C1 * pred)
    Cc ~ add(addSd) + prop(propSd) + combined1()
    Ccap ~ add(addSd_Ccap) + prop(propSd_Ccap) + combined1()
    mortality_rate ~ add(addSd_mortality_rate)
  })
}
