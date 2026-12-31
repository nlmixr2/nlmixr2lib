Eser_2021_infliximab <- function() {
  description <- paste0(
    "Two-compartment population PK model of intravenous infliximab and its ",
    "biosimilar CT-P13 (pooled) in adults with rheumatoid arthritis ",
    "(PLANETRA, 3 mg/kg) and ankylosing spondylitis (PLANETAS, 5 mg/kg) ",
    "(Eser 2021). Linear clearance with power effects of body weight, ",
    "serum albumin, anti-drug antibody titer, serum glucose and C-reactive ",
    "protein and a fractional female-sex effect; body weight scales Vc, Q ",
    "and Vp with fixed exponents. Log-transform-both-sides residual error. ",
    "The paper prints coefficients but not the covariate equations; forms ",
    "and reference values are back-solved from the Results text (see ",
    "vignette). Companion logistic model of ADA formation: ",
    "Eser_2021_infliximab_ada."
  )
  reference <- paste(
    "Eser A, Reinisch W, Schreiber S, Ahmad T, Boulos S, Mould DR.",
    "Increased Induction Infliximab Clearance Predicts Early Antidrug",
    "Antibody Detection. J Clin Pharmacol. 2021;61(2):224.",
    "doi:10.1002/jcph.1732.",
    sep = " "
  )
  vignette <- "Eser_2021_infliximab"
  units <- list(time = "day", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "infliximab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "infliximab", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Power effect on CL (estimated exponent 0.726) and on Vc, Q and Vp ",
        "(exponents fixed at 1, 0.75 and 1), Table 3. Reference 70 kg is ",
        "not printed: it is back-solved from the Results statement that ",
        "baseline CL ranged 0.16-0.43 L/day over 34-139 kg ",
        "(0.262 x (34/70)^0.726 = 0.155, 0.262 x (139/70)^0.726 = 0.431)."
      ),
      source_name = "Weight"
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Power effect on CL, exponent -0.34 (Table 3). Reference 40 g/L is ",
        "not printed: back-solved from the Results statement that baseline ",
        "CL ranged 0.32-0.23 L/day over 22-59 g/L (0.262 x (22/40)^-0.34 = ",
        "0.321, 0.262 x (59/40)^-0.34 = 0.230). Whether the analysis used ",
        "baseline or time-varying albumin is not stated."
      ),
      source_name = "Albumin"
    ),
    ADA_TITER = list(
      description = "Anti-drug antibody titer (time-varying)",
      units = "(reciprocal dilution)",
      type = "continuous",
      negative_value = 0,
      reference_category = NULL,
      notes = paste0(
        "Linear-titer zero-encoding convention: ADA-negative records carry ",
        "0, so the (1 + ADA_TITER)^0.304 factor on CL is 1. The supplement ",
        "states ADA entered as 'continuous values of titer'; the article ",
        "labels it 'ADA concentration'. Range in the PK database 0 to ",
        "2.097e7 (Results); baseline values 0-640 (Table 1). The functional ",
        "form is not printed. The (1 + ADA)^theta form with the Table 3 ",
        "exponent reproduces the Figure 1B covariate curve at ADA = 1e6 ",
        "(17.5 vs about 16.7 L/day digitized) but not its knot at 1e5 ",
        "(8.7 vs about 2.9 L/day) nor the Results statement that CL reached ",
        "167.30 L/day at 2.097e7 (model: 44 L/day); see vignette.",
        " Units: titer as recorded in the study database; assay units not reported."
      ),
      source_name = "ADA concentration"
    ),
    FPG = list(
      description = "Serum glucose",
      units = "mmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Power effect on CL, exponent 0.0709 (Table 3). The paper reports ",
        "'serum glucose' against the fasting normal range 3.9-5.6 mmol/L ",
        "(Table 1) but does not state that samples were fasting. Reference ",
        "5 mmol/L is not printed: it is the rounded study median (5.05 RA, ",
        "5.16 AS, Table 1). The Discussion's 'approximately 15% higher' CL ",
        "at the highest vs lowest glucose matches the power form ",
        "((28.6/3.16)^0.0709 = 1.17); the Results' absolute range ",
        "0.33-0.48 L/day cannot be reproduced by any reference value."
      ),
      source_name = "Glucose"
    ),
    CRP = list(
      description = "Serum C-reactive protein (standard assay)",
      units = "nmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Carried in the paper's unit nmol/L, NOT the register's mg/L ",
        "(1 mg/L is about 9.52 nmol/L); convert mg/L data before use. ",
        "Power effect on CL, exponent 0.0316 (Table 3). Reference 10 nmol/L ",
        "is not printed: back-solved from the Results statement that ",
        "baseline CL ranged 0.24-0.31 L/day over 1-2927 nmol/L ",
        "(0.262 x (1/10)^0.0316 = 0.244, 0.262 x (2927/10)^0.0316 = 0.313); ",
        "any reference between about 8 and 30 nmol/L also rounds to the ",
        "printed values, while the study median (106 nmol/L) does not."
      ),
      source_name = "CRP"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste0(
        "Fractional effect on CL, (1 + cov_sexf_cl * SEXF) with ",
        "cov_sexf_cl = -0.075 (Table 3); Results: 'women had a 7% lower ",
        "baseline clearance than men'."
      ),
      source_name = "Sex"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 859L,
    n_studies = 2L,
    n_observations = "18990 measurable + 2188 below-LLOQ (M3) infliximab concentrations",
    age_range = "18-75 years",
    age_mean = "48.8 years (RA), 39.2 years (AS)",
    weight_range = "36-134 kg (RA), 45-122 kg (AS)",
    weight_mean = "70.3 kg (RA), 75.6 kg (AS)",
    sex_female_pct = 63.6,
    race_ethnicity = "White 628, Asian 99, other 132 (Table 2)",
    disease_state = "Active rheumatoid arthritis on methotrexate (PLANETRA, n = 602) or active ankylosing spondylitis (PLANETAS, n = 257)",
    dose_range = "3 mg/kg (RA) or 5 mg/kg (AS) infliximab or CT-P13 as 2-hour IV infusions at weeks 0, 2 and 6, then every 8 weeks to week 54",
    regions = "Europe, Asia, Latin America and the Middle East (PLANETRA, 19 countries; PLANETAS, 10 countries)",
    co_medication = "Methotrexate 12.5-25 mg/week in 596 of 602 RA patients; corticosteroids in 374 RA and 63 AS patients",
    notes = "Baseline demographics from Eser 2021 Tables 1-2. Infliximab (Remicade) and CT-P13 data pooled; no PK difference between products. LLOQ 0.5 ug/mL."
  )

  ini({
    lcl <- log(0.262); label("Baseline clearance at the reference covariates (L/day)") # Table 3 'Baseline CL, L/day' = 0.262
    lvc <- log(2.8); label("Central volume of distribution at 70 kg (L)") # Table 3 'Vc, L' = 2.8
    lq <- log(0.0511); label("Intercompartmental clearance at 70 kg (L/day)") # Table 3 'Q, L/day' = 0.0511
    lvp <- log(0.868); label("Peripheral volume of distribution at 70 kg (L)") # Table 3 'Vp, L' = 0.868

    cov_wt_cl <- 0.726; label("Power exponent of body weight on CL (unitless)") # Table 3 'Effect of weight on baseline CL' = 0.726
    cov_wt_vc <- fixed(1); label("Power exponent of body weight on Vc (unitless)") # Table 3 'Effect of weight on Vc' = 1, Fixed
    cov_wt_q <- fixed(0.75); label("Power exponent of body weight on Q (unitless)") # Table 3 'Effect of weight on Q' = 0.75, Fixed
    cov_wt_vp <- fixed(1); label("Power exponent of body weight on Vp (unitless)") # Table 3 'Effect of weight on Vp' = 1, Fixed
    cov_alb_cl <- -0.34; label("Power exponent of serum albumin on CL (unitless)") # Table 3 'Effect of albumin on baseline CL' = -0.34
    cov_ada_titer_cl <- 0.304; label("Power exponent of (1 + ADA titer) on CL (unitless)") # Table 3 'Effect of ADA concentration on baseline CL' = 0.304
    cov_fpg_cl <- 0.0709; label("Power exponent of serum glucose on CL (unitless)") # Table 3 'Effect of glucose on baseline CL' = 0.0709
    cov_sexf_cl <- -0.075; label("Fractional change in CL for women (fraction)") # Table 3 'Effect of patient sex on baseline CL' = -0.075
    cov_crp_cl <- 0.0316; label("Power exponent of C-reactive protein on CL (unitless)") # Table 3 'Effect of CRP on baseline CL' = 0.0316

    # Table 3 'IIV baseline CL' = 28 (%CV); omega^2 = 0.28^2 (the paper reports
    # SDs directly as %CV, cf. residual error 0.449 printed with a 42.3-47.5%
    # bootstrap interval).
    etalcl ~ 0.0784

    expSd <- 0.449; label("Additive residual error on log-transformed concentrations (unitless)") # Table 3 'Residual error, %CV' = 0.449
  })
  model({
    cl <- exp(lcl + etalcl) *
      (WT / 70)^cov_wt_cl *
      (ALB / 40)^cov_alb_cl *
      (1 + ADA_TITER)^cov_ada_titer_cl *
      (FPG / 5)^cov_fpg_cl *
      (1 + cov_sexf_cl * SEXF) *
      (CRP / 10)^cov_crp_cl
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc
    q <- exp(lq) * (WT / 70)^cov_wt_q
    vp <- exp(lvp) * (WT / 70)^cov_wt_vp

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
