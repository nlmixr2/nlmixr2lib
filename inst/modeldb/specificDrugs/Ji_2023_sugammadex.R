Ji_2023_sugammadex <- function() {
  description <- paste(
    "Three-compartment population PK model for total plasma sugammadex in",
    "Korean children (aged 3.5-16 years) reversing rocuronium-induced intense",
    "neuromuscular blockade (Ji 2023)"
  )
  reference <- paste(
    "Ji SH, Huh KY, Oh J, Jeong HJ, Jang YE, Kim EH, Lee JH, Kim JT, Kim HS.",
    "Reversal of rocuronium-induced intense neuromuscular blockade by",
    "sugammadex in Korean children: A pharmacokinetic and pharmacodynamic",
    "analysis. Clin Transl Sci. 2023;16(1):92-103.",
    "doi:10.1111/cts.13429. PMID: 36181377. PMCID: PMC9841294.",
    sep = " "
  )
  vignette <- "Ji_2023_sugammadex"
  units <- list(time = "min", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(analyte = "sugammadex", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "sugammadex", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "sugammadex", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Reference weight 30 kg (Table 3; Methods notes 'MeanBW_i' in the",
        "general allometric equation, rounded to 30 kg in the final model).",
        "Scales V1, V2, and V3 linearly (exponent fixed at 1) and CL",
        "allometrically (exponent fixed at 0.75). Not applied to",
        "inter-compartmental clearances Q1 and Q2.",
        sep = " "
      ),
      source_name = "WT"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in covariate analysis (Methods) and not retained in the final model.",
      source_name = "Age"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened in covariate analysis (Methods) and not retained in the final model.",
      source_name = "Sex"
    ),
    HT = list(
      description = "Subject body height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in covariate analysis (Methods) and not retained in the final model.",
      source_name = "Height"
    ),
    CREAT = list(
      description = "Serum creatinine concentration",
      units = "not stated",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened in covariate analysis (Methods) and not retained in the",
        "final model; study enrolled only healthy children (ASA 1-2) without",
        "renal impairment (Discussion).",
        sep = " "
      ),
      source_name = "Serum creatinine"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 30L,
    n_studies = 1L,
    n_samples = 203L,
    age_range = "3.5-16 years (inclusion criterion 2-17 years; arm medians 6.5, 10, and 6 years)",
    weight_range = "12.3-98.9 kg (arm medians 23.0, 33.8, and 22.0 kg; model reference 30 kg)",
    sex_female_pct = round(16 / 30 * 100, 1),
    race_ethnicity = c(Asian = 100),
    disease_state = paste(
      "Korean pediatric surgical patients (ASA physical status 1 or 2)",
      "undergoing brain (n = 17 in sugammadex arms) or spine (n = 13)",
      "surgery under propofol/remifentanil anesthesia requiring early",
      "reversal of rocuronium-induced intense neuromuscular blockade",
      "(post-tetanic count = 0).",
      sep = " "
    ),
    dose_range = paste(
      "Single IV bolus of 2, 4, or 8 mg/kg sugammadex (n = 10 per group)",
      "administered after 1 mg/kg IV rocuronium upon confirmation of zero",
      "post-tetanic count (median 13.2 min after rocuronium).",
      sep = " "
    ),
    regions = "Republic of Korea (single center: Seoul National University Hospital, Seoul)",
    notes = paste(
      "Baseline demographics per Table 1, CONSORT diagram (Figure 1), and",
      "age histogram (Figure 2). Forty children were randomized across four",
      "arms (neostigmine control n = 10; sugammadex 2, 4, and 8 mg/kg,",
      "n = 10 each). The 30 children receiving sugammadex contributed 203",
      "arterial plasma samples (drawn at pre-dose, 2, 5, 15, 60, 120, 240,",
      "and 480 min) assayed by LC-MS/MS for total sugammadex (free plus",
      "rocuronium-sugammadex complex; LLOQ 0.1 ug/mL, ULOQ 100 ug/mL).",
      "Elimination of the complex was assumed identical to free sugammadex.",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters at 30 kg reference weight (Table 3, Final model)
    lvc  <- log(1.46);   label("Central volume of distribution at 30 kg (L)")                                        # Table 3 Final model: V1 = theta1 * (WT/30), theta1 = 1.46 L (RSE 6.8%, bootstrap median 1.45, 95% CI 1.23-1.63)
    lvp  <- log(2.22);   label("Rapid-equilibrating peripheral volume of distribution at 30 kg (L)")                 # Table 3 Final model: V2 = theta2 * (WT/30), theta2 = 2.22 L (RSE 5.3%, bootstrap median 2.23, 95% CI 2.01-2.50)
    lvp2 <- log(2.80);   label("Slow-equilibrating peripheral volume of distribution at 30 kg (L)")                  # Table 3 Final model: V3 = theta3 * (WT/30), theta3 = 2.80 L (RSE 6.1%, bootstrap median 2.81, 95% CI 2.47-3.17)
    lcl  <- log(0.0647); label("Clearance at 30 kg (L/min)")                                                         # Table 3 Final model: CL = theta4 * (WT/30)^0.75, theta4 = 0.0647 L/min (RSE 3.7%, bootstrap median 0.0648, 95% CI 0.0603-0.0698)
    lq   <- log(0.187);  label("Inter-compartmental clearance to rapid-equilibrating peripheral compartment (L/min)") # Table 3 Final model: Q1 = 0.187 L/min (RSE 18.1%, bootstrap median 0.190, 95% CI 0.142-0.263)
    lq2  <- log(0.0227); label("Inter-compartmental clearance to slow-equilibrating peripheral compartment (L/min)")  # Table 3 Final model: Q2 = 0.0227 L/min (RSE 13.0%, bootstrap median 0.0229, 95% CI 0.0169-0.0290)

    # Allometric scaling exponents (Methods Eq. 1 and Table 3, Final model)
    cov_wt_cl    <- fixed(0.75); label("Allometric exponent of body weight on CL (unitless)")                    # Methods Eq. 1 and Table 3 Final model: CL = theta4 * (WT/30)^0.75
    cov_wt_vc_vp <- fixed(1);    label("Allometric exponent of body weight shared on V1, V2, and V3 (unitless)") # Table 3 Final model: V1, V2, V3 = theta * (WT/30)

    # Inter-individual variability (Table 3, Final model).
    # Table 3 prints final-model IIV rows as 'omega^2 for ... (%)' with values
    # 22.1, 19.8, 21.8, and 18.7; comparison with the base model (CV 66.7,
    # 78.1, 17.9, 42.6%; omega^2 0.368, 0.476, 0.0317, 0.167) and the Figure S3
    # pcVPC confirms these are %CV values converted via omega^2 = log(1 + CV^2)
    # per the Table 3 footnote CV = sqrt(exp(omega^2) - 1).
    etalvc  ~ log(1 + 0.221^2) # Table 3 Final model: 'omega^2 for V1 (%)' = 22.1 (RSE 20%, shrinkage 20%, bootstrap 21.7, 95% CI 11.0-29.6); omega^2 = 0.04769
    etalvp  ~ log(1 + 0.198^2) # Table 3 Final model: 'omega^2 for V2 (%)' = 19.8 (RSE 28%, shrinkage 29%, bootstrap 19.4, 95% CI 6.19-28.7); omega^2 = 0.03845
    etalvp2 ~ log(1 + 0.218^2) # Table 3 Final model: 'omega^2 for V3 (%)' = 21.8 (RSE 29%, shrinkage 24%, bootstrap 21.3, 95% CI 5.91-30.9); omega^2 = 0.04643
    etalcl  ~ log(1 + 0.187^2) # Table 3 Final model: 'omega^2 for CL (%)' = 18.7 (RSE 11%, shrinkage 2%, bootstrap 18.3, 95% CI 14.2-22.7); omega^2 = 0.03437

    # Residual error (Table 3, Final model)
    propSd <- 0.130; label("Proportional residual error (fraction)") # Table 3 Final model: 'Residual proportional error (%)' = 13.0% (RSE 10%, bootstrap 12.5%, 95% CI 10.1-15.1)
  })

  model({
    # 1. Allometric scaling factors (reference WT = 30 kg, Table 3)
    allom_v  <- (WT / 30)^cov_wt_vc_vp
    allom_cl <- (WT / 30)^cov_wt_cl

    # 2. Individual PK parameters
    vc  <- exp(lvc  + etalvc)  * allom_v
    vp  <- exp(lvp  + etalvp)  * allom_v
    vp2 <- exp(lvp2 + etalvp2) * allom_v
    cl  <- exp(lcl  + etalcl)  * allom_cl
    q   <- exp(lq)
    q2  <- exp(lq2)

    # 3. Micro-constants (1/min)
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # 4. Three-compartment ODE system (amounts in mg, time in min)
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1 - k13 * central + k31 * peripheral2
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1
    d/dt(peripheral2) <-  k13 * central - k31 * peripheral2

    # 5. Observation and residual error (mg / L = ug/mL)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
