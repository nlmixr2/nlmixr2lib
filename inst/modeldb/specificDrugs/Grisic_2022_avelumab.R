Grisic_2022_avelumab <- function() {
  description <- paste(
    "Joint population PK / tumor-growth-dynamics (TGD) model of avelumab",
    "(anti-PD-L1 IgG1) with a bidirectional PK-tumor interaction, in adults",
    "with metastatic Merkel cell carcinoma (tumor size) pooled with advanced",
    "solid-tumor dose-escalation patients (PK only). Two-compartment PK with",
    "linear clearance that rises linearly with the model-predicted tumor size",
    "(sum of longest diameters, centred on 51 mm) and falls linearly with",
    "baseline serum albumin (centred on 40 g/L). Tumor size follows",
    "first-order growth KG and first-order shrinkage KD * exp(-lambda * t),",
    "where the effect-decay constant lambda = lambda0 * (1 - slope * Cc) is",
    "slowed by avelumab concentration. Box-Cox-transformed IIV on baseline",
    "tumor size and lambda0, log-normal IIV on CL, Vc, KD and KG, and IIV on",
    "the residual-error magnitude of each endpoint. Companion logistic",
    "dropout model: modellib('Grisic_2022_avelumab_dropout').",
    sep = " "
  )
  reference <- paste(
    "Grisic A-M, Xiong W, Tanneau L, Jonsson S, Friberg LE, Karlsson MO,",
    "Dai H, Zheng J, Girard P, Khandelwal A. Model-Based Characterization of",
    "the Bidirectional Interaction Between Pharmacokinetics and Tumor Growth",
    "Dynamics in Patients with Metastatic Merkel Cell Carcinoma Treated with",
    "Avelumab. Clin Cancer Res. 2022;28(7):1363-1371.",
    "doi:10.1158/1078-0432.CCR-21-2662.",
    "Final estimates are in Table 1; equations 1-6 in Results.",
    sep = " "
  )
  vignette <- "Grisic_2022_avelumab"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  paper_specific_etas <- c("etaRUV_Cc", "etaRUV_tumor_size")
  # Claret resistance-type effect-decay constant of KD; the same paper-specific
  # declaration as Schindler_2017_axitinib_os.
  compartmentData <- list(
    central = list(analyte = "avelumab", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "avelumab", units = "mg", specimen = "tissue", verified = TRUE),
    tumor_size = list(
      analyte = "sum of longest diameters of target lesions (RECIST 1.1)",
      units = "mm",
      specimen = "tumor",
      verified = TRUE
    )
  )

  covariateData <- list(
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed (baseline). Linear effect on CL, (1 + cov_alb_cl * (ALB - 40)),",
        "centred on the 40 g/L median baseline albumin (Table 1 row 'Effect of",
        "albumin on CL'; Eq. 3)."
      ),
      source_name = "Albbaseline"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 147L,
    n_studies = 3L,
    disease_state = paste(
      "Metastatic Merkel cell carcinoma after prior chemotherapy (77 patients,",
      "JAVELIN Merkel 200 part A, the only patients with tumor-size data) pooled",
      "with metastatic or locally advanced solid tumors (53 patients from the",
      "JAVELIN Solid Tumor and 17 from the JAVELIN Solid Tumor JPN dose-escalation",
      "parts, PK only)."
    ),
    dose_range = paste(
      "Avelumab 10 mg/kg IV every 2 weeks in JAVELIN Merkel 200; various",
      "dose-escalation levels in the two phase I trials (Supplementary Table S1",
      "does not print them)."
    ),
    regions = "Multinational (JAVELIN Merkel 200, JAVELIN Solid Tumor) and Japan (JAVELIN Solid Tumor JPN).",
    sampling_window = paste(
      "Tumor assessments every 6 weeks for 12 months then every 12 weeks",
      "(every 6 weeks in JAVELIN Solid Tumor JPN); sparse PK in JAVELIN",
      "Merkel 200 and rich PK in the phase I trials (Supplementary Table S1)."
    ),
    n_observations = "1,835 PK and 338 tumor-size observations; median 14 PK (range 1-24) and 3 tumor-size (range 1-13) observations per patient.",
    notes = paste(
      "The paper prints no demographic table; baseline albumin median is 40 g/L",
      "and the tumor-size centring value 51 mm (Table 1 row labels). Fitted with",
      "NONMEM 7.3 FOCEI."
    )
  )

  ini({
    # PK (Table 1; Eqs. 1-4). Clearance and volumes in L/h and L.
    lcl <- log(0.0236); label("Typical avelumab clearance at TS = 51 mm and albumin = 40 g/L, CL (L/h)") # Table 1 'CL, L/h' = 0.0236
    lvc <- log(3.29); label("Central volume of distribution, Vc (L)") # Table 1 'Vc, L' = 3.29
    lq <- log(0.022); label("Intercompartmental clearance, Q (L/h)") # Table 1 'Q, L/h' = 0.022
    lvp <- log(1.1); label("Peripheral volume of distribution, Vp (L)") # Table 1 'Vp, L' = 1.1

    # Linear covariate effects on CL, as fractional change per unit (Eqs. 2-3:
    # TSeffect = 1 + TS_CL * (TS - 51), Albeffect = 1 + Alb_CL * (Alb - 40)).
    cov_alb_cl <- -0.0193; label("Fractional change in CL per g/L baseline albumin from 40 g/L (1/(g/L))") # Table 1 'Effect of albumin on CL (Albeffect)' = -0.0193; Eq. 3
    cov_tumor_size_cl <- 0.00476; label("Fractional change in CL per mm predicted tumor size from 51 mm (1/mm)") # Table 1 'Effect of TS on CL (TSeffect)' = 0.00476; Eq. 2

    # Tumor growth dynamics (Table 1; Eqs. 5-6). Rate constants per month.
    lrbase <- log(93.5); label("Typical baseline tumor size, sum of longest diameters (mm)") # Table 1 'Baseline TS, mm' = 93.5
    lkkill <- log(0.105); label("Typical tumor shrinkage rate constant KD (1/month)") # Table 1 'KD, month-1' = 0.105
    lkgrow <- log(0.0321); label("Typical tumor growth rate constant KG (1/month)") # Table 1 'KG, month-1' = 0.0321
    lkdecay_drug_effect <- log(0.199); label("Typical exponential effect-decay constant of KD at zero concentration, lambda0 (1/month)") # Table 1 'lambda, month-1' = 0.199
    cov_conc_kdecay_drug_effect <- 0.00052; label("Fractional reduction of lambda per ug/mL avelumab concentration (1/(ug/mL))") # Table 1 'Effect of drug concentration on effect decay (Exposureeffect), 1/(ug/mL)' = 0.00052; Eq. 6

    # Box-Cox shape parameters of the etas on baseline TS and lambda0.
    boxcox_lrbase <- -0.391; label("Box-Cox shape of the baseline tumor size eta (unitless)") # Table 1 'Box-Cox for baseline TS' = -0.391
    boxcox_llambda <- -2.97; label("Box-Cox shape of the lambda0 eta (unitless)") # Table 1 'Box-Cox for effect decay' = -2.97

    # IIV. Table 1 prints variances for the two Box-Cox etas and %CV for the
    # others; %CV is read as sqrt(omega^2) * 100 (see the vignette).
    etalcl ~ 0.0961 # Table 1 'IIV of CL, % CV' = 31 -> 0.31^2
    etalvc ~ 0.0625 # Table 1 'IIV of Vc, % CV' = 25 -> 0.25^2
    etalrbase ~ 0.483 # Table 1 'IIV of baseline TS, variance' = 0.483
    etalkkill ~ 2.9241 # Table 1 'IIV of KD, % CV' = 171 -> 1.71^2
    etalkgrow ~ 0.3969 # Table 1 'IIV of KG, % CV' = 63 -> 0.63^2
    etalkdecay_drug_effect ~ 0.415 # Table 1 'IIV of effect decay, variance' = 0.415
    etaRUV_Cc ~ 0.2916 # Table 1 'IIV of PK RUV, % CV' = 54 -> 0.54^2
    etaRUV_tumor_size ~ 0.3481 # Table 1 'IIV of TS RUV, % CV' = 59 -> 0.59^2

    # Residual error: combined additive + proportional on each endpoint.
    propSd <- 0.139; label("Proportional residual error on avelumab concentration (fraction)") # Table 1 'RUV PK (proportional error), % CV' = 13.9
    addSd <- 2.55; label("Additive residual error on avelumab concentration (ug/mL)") # Table 1 'RUV PK (additive error), ug/mL' = 2.55
    propSd_tumor_size <- 0.196; label("Proportional residual error on tumor size (fraction)") # Table 1 'RUV TS (proportional error), % CV' = 19.6
    addSd_tumor_size <- 0.0113; label("Additive residual error on tumor size (mm)") # Table 1 'RUV TS (additive error), mm' = 0.0113
  })

  model({
    # Table 1 rate constants are per month; model time is in hours. One month
    # is taken as 365.25 / 12 days (the paper does not print the conversion).
    month_h <- 365.25 / 12 * 24

    # Box-Cox transform of the etas (Petersson 2009 form).
    phi_lrbase <- (exp(etalrbase)^boxcox_lrbase - 1) / boxcox_lrbase
    phi_llambda <- (exp(etalkdecay_drug_effect)^boxcox_llambda - 1) / boxcox_llambda

    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)
    rbase <- exp(lrbase + phi_lrbase)
    kkill <- exp(lkkill + etalkkill) / month_h
    kgrow <- exp(lkgrow + etalkgrow) / month_h
    lambda0 <- exp(lkdecay_drug_effect + phi_llambda) / month_h

    Cc <- central / vc

    # Eqs. 2-3: tumor-size and albumin effects on CL. TS is the model-predicted
    # tumor size at the current time.
    ts_effect <- 1 + cov_tumor_size_cl * (tumor_size - 51)
    alb_effect <- 1 + cov_alb_cl * (ALB - 40)
    cl <- exp(lcl + etalcl) * ts_effect * alb_effect

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Eqs. 1 and 4.
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Eq. 6: concentration slows the effect decay.
    kdecay_drug_effect <- lambda0 * (1 - cov_conc_kdecay_drug_effect * Cc)

    # Eq. 5, as printed: KD * TS * exp(-lambda * t) with t the time since the
    # first dose and lambda evaluated at the current concentration.
    tumor_size(0) <- rbase
    d/dt(tumor_size) <- kgrow * tumor_size - kkill * tumor_size * exp(-kdecay_drug_effect * t)

    # IIV on the magnitude of each endpoint's residual error.
    addSd_i <- addSd * exp(etaRUV_Cc)
    propSd_i <- propSd * exp(etaRUV_Cc)
    addSd_tumor_size_i <- addSd_tumor_size * exp(etaRUV_tumor_size)
    propSd_tumor_size_i <- propSd_tumor_size * exp(etaRUV_tumor_size)

    Cc ~ add(addSd_i) + prop(propSd_i)
    tumor_size ~ add(addSd_tumor_size_i) + prop(propSd_tumor_size_i)
  })
}
