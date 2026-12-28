Gupta_2019_mepolizumab <- function() {
  description <- paste(
    "Two-compartment population PK model for subcutaneous mepolizumab",
    "(40 mg for <40 kg or 100 mg for >=40 kg every 4 weeks) in children aged",
    "6 to 11 years with severe eosinophilic asthma (Study 200363 Part A,",
    "NCT02377427; n = 36), with estimated body-weight allometric exponents on",
    "clearances and volumes, IIV on CL, exponential residual error, and",
    "subcutaneous bioavailability and inter-compartmental distribution rate",
    "constants fixed to adult meta-analysis values (Gupta 2019 Table 2;",
    "EMA/CHMP/547698/2018 Tables 3-4; EMA/CHMP/672504/2015 Table 12)."
  )
  reference <- paste(
    "Gupta A, Pouliquen I, Austin D, Price RG, Kempsford R, Steinfeld J,",
    "Bradford ES, Yancey SW. Subcutaneous mepolizumab in children aged 6 to",
    "11 years with severe eosinophilic asthma. Pediatr Pulmonol.",
    "2019;54(12):1957-1967. doi:10.1002/ppul.24508 (PMID 31502421, PMC6972599).",
    "Additional full-precision Study 200363 Part A estimates (Vc, 4-digit",
    "Table 2.4 values) and fixed adult 13-study meta-analysis distribution",
    "parameters (GSK Report 2015N238436_00) sourced from European Medicines",
    "Agency Variation Assessment Report EMEA/H/C/003860/II/0013/G",
    "(EMA/CHMP/547698/2018, Tables 3-4, pp. 18-20) and Nucala EPAR",
    "(EMA/CHMP/672504/2015 rev. 1, Table 12, p. 28). Cross-checked against",
    "FDA Multi-Disciplinary Review BLA 125526/S-12 (Reference ID 4489958,",
    "2019-09-11)."
  )
  vignette <- "Gupta_2019_mepolizumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
  dosing <- "depot"

  compartmentData <- list(
    depot = list(
      analyte = "mepolizumab",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "mepolizumab",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "mepolizumab",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power allometric scaling centred on 70 kg with estimated exponents",
        "on clearance / inter-compartmental clearance (0.8443) and central /",
        "peripheral volumes (0.7215). Study 200363 Part A weight: mean (SD)",
        "27.4 (4.7) kg in 40 mg group (<40 kg, n = 26; median 27, range",
        "20-37 kg), 49.5 (6.3) kg in 100 mg group (>=40 kg, n = 10; median",
        "50, range 41-61 kg), and 33.5 (11.2) kg overall (Gupta 2019 Table 1;",
        "FDA BLA 125526/S-12 review p. 23)."
      ),
      source_name = "BWT"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 36L,
    n_studies = 1L,
    age_range = "6-11 years (5-12 years at screening per FDA review; mean 8.6, SD 1.9 years)",
    age_median = "8.5 years (FDA BLA 125526/S-12 review p. 23)",
    weight_range = "20-61 kg (mean 33.5, SD 11.2 kg; <40 kg arm 20-37 kg, >=40 kg arm 41-61 kg)",
    weight_median = "29 kg overall (27 kg in <40 kg arm, 50 kg in >=40 kg arm)",
    sex_female_pct = 31,
    disease_state = "Severe eosinophilic asthma (blood eosinophils >=150 cells/uL at screening or >=300 cells/uL in prior 12 months; >=2 exacerbations in prior year)",
    dose_range = "40 mg SC (<40 kg, n = 26) or 100 mg SC (>=40 kg, n = 10) every 4 weeks for 3 doses (weeks 0, 4, 8)",
    regions = "Japan, Poland, United Kingdom, United States (13 centers)",
    notes = paste(
      "Phase 2 open-label repeat-dose Study 200363 Part A (NCT02377427);",
      "36 children contributed 202 sparse plasma PK samples at weeks 4, 8",
      "(pre-dose), 9 (approximate Cmax), 12, 16, and 20. Demographics from",
      "Gupta 2019 Table 1 (p. 1960) and FDA BLA 125526/S-12 review (p. 23).",
      "Primary model fitted in SAS NLMIXED (v9.2). Post-hoc GLMSELECT",
      "covariate screening found no residual effect of age, BMI, height,",
      "sex, or race (Japanese / African American) after bodyweight scaling",
      "(EMA/CHMP/547698/2018 p. 32)."
    )
  )

  ini({
    # Structural PK parameters normalized to a 70 kg reference body weight
    # Gupta 2019 Table 2 (p. 1961) and EMA/CHMP/547698/2018 Tables 3-4 (pp. 18, 20; CSR 200363 Table 2.4)
    lcl     <- log(0.1968 * 0.76);       label("Systemic clearance for a 70 kg subject (L/day)")                                            # EMA/CHMP/547698/2018 Table 4 'CL/F (L/day) 70 kg' 0.1968 (SE 0.01618; Gupta Table 2: 0.20) x F 0.76 = 0.14957 L/day (EMA Table 3 'CL (L/day)' 0.150, 95% CI 0.125-0.175)
    lvc     <- log(2.56);                label("Central volume of distribution for a 70 kg subject (L)")                                    # EMA/CHMP/547698/2018 Table 3 (p. 18, Source Table 2.4 200363 CSR) 'Vc (L)' 2.56 (95% CI 2.21-2.91) at 70 kg
    lk12    <- fixed(log(0.406 / 3.46)); label("Central-to-peripheral transfer rate constant at 70 kg, from adult meta-analysis (1/day)")   # EMA/CHMP/672504/2015 rev. 1 Table 12 (p. 28, Report 2015N238436_00) Q = 0.406 L/day / V2 = 3.46 L = 0.11734 /day
    lk21    <- fixed(log(0.406 / 2.18)); label("Peripheral-to-central transfer rate constant at 70 kg, from adult meta-analysis (1/day)")   # EMA/CHMP/672504/2015 rev. 1 Table 12 (p. 28, Report 2015N238436_00) Q = 0.406 L/day / V3 = 2.18 L = 0.18624 /day
    lka     <- log(0.1676);              label("First-order subcutaneous absorption rate constant (1/day)")                                 # EMA/CHMP/547698/2018 Table 4 'KA (/day)' 0.1676 (SE 0.01752, 95% CI 0.1320-0.2032; Gupta Table 2: 0.17)
    lfdepot <- fixed(log(0.76));         label("Subcutaneous absolute bioavailability, from adult meta-analysis (fraction)")                # EMA/CHMP/547698/2018 Table 3 'F(%)' fixed to meta-analysis 76% (95% CI 71-79; EMA/CHMP/672504/2015 Table 12: 0.76)

    # Estimated allometric body-weight exponents (EMA/CHMP/547698/2018 Table 4; Gupta 2019 Table 2)
    cov_wt_cl_q  <- 0.8443; label("Allometric body-weight exponent on clearance and inter-compartmental clearance (unitless)") # EMA/CHMP/547698/2018 Table 4 'CL (BWT) allometric exponent' 0.8443 (SE 0.09775, 95% CI 0.6456-1.0429; Gupta Table 2: 0.84)
    cov_wt_vc_vp <- 0.7215; label("Allometric body-weight exponent on central and peripheral volumes (unitless)")              # EMA/CHMP/547698/2018 Table 4 'V (BWT) allometric exponent' 0.7215 (SE 0.07874, 95% CI 0.5615-0.8815; Gupta Table 2: 0.72)

    # Inter-individual variability (variance on log-CL; single random effect retained by BIC)
    etalcl ~ 0.02388 # EMA/CHMP/547698/2018 Table 4 'BSV (CL)' variance 0.02388 (SE 0.006253, 95% CI 0.01117-0.03658); Gupta 2019 Table 2 reports 15.5% CV (sqrt(0.02388) = 15.45%, sqrt(exp(0.02388)-1) = 15.55%)

    # Exponential (log-scale) residual error: Y = IPRED * exp(eps), Var(eps) = 0.02924 (EMA/CHMP/672504/2015 Table 12 form)
    expSd <- sqrt(0.02924); label("Exponential residual error SD on plasma concentration (unitless)") # EMA/CHMP/547698/2018 Table 4 'Residual' variance 0.02924 (SE 0.003204, 95% CI 0.02273-0.03575; Gupta Table 2: 0.029); SD = sqrt(0.02924) = 0.1710
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl_q
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc_vp
    q  <- exp(lk12) * exp(lvc) * (WT / 70)^cov_wt_cl_q
    vp <- (exp(lk12) / exp(lk21)) * exp(lvc) * (WT / 70)^cov_wt_vc_vp

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    f(depot) <- exp(lfdepot)

    # mg / L = ug/mL
    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
