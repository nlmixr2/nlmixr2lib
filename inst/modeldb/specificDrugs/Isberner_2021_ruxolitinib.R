Isberner_2021_ruxolitinib <- function() {
  description <- "Two-compartment population PK model for oral ruxolitinib in adults with acute and chronic graft-versus-host disease (GvHD) after allogeneic hematopoietic stem cell transplantation in routine clinical practice (Isberner 2021), with first-order absorption and lag time, linear elimination, inter-individual variability on CL/F and Vc/F, proportional residual error, and a 15% reduction in CL/F with concomitant strong CYP3A4 or CYP2C9 inhibitors."
  reference <- "Isberner N, Kraus S, Grigoleit GU, Aghai F, Kurlbaum M, Zimmermann S, Klinker H, Scherf-Clavel O. Ruxolitinib exposure in patients with acute and chronic graft versus host disease in routine clinical practice--a prospective single-center trial. Cancer Chemother Pharmacol. 2021;88(6):973-983. doi:10.1007/s00280-021-04351-w. Fixed absorption and peripheral distribution parameters adapted from Chen X, Williams WV, Sandor V, Yeleswaram S. J Clin Pharmacol. 2013;53(7):721-730."
  vignette <- "Isberner_2021_ruxolitinib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- "depot"

  compartmentData <- list(
    depot       = list(analyte = "ruxolitinib", units = "mg", specimen = "administration site", verified = TRUE),
    central     = list(analyte = "ruxolitinib", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "ruxolitinib", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    CONMED_CYP3A4_INH_STRONG = list(
      description        = "Concomitant strong CYP3A4 or CYP2C9 inhibitor coadministration (1 = at least one strong CYP3A4 or CYP2C9 inhibitor, 0 = none)",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (no strong CYP3A4 or CYP2C9 inhibitor)",
      notes              = "Exponential effect on CL/F: exp(-0.16 * CONMED_CYP3A4_INH_STRONG), corresponding to a 15% reduction in CL/F (exp(-0.16) = 0.852; Isberner 2021 Results and Supplementary Table 3). All four agents classified as strong CYP3A4 or CYP2C9 inhibitors in this cohort (fluconazole, loperamide, posaconazole, voriconazole; Supplementary Table 4) are classified as strong CYP3A4 inhibitors. Time-varying per sample (three patients contributed samples both with and without strong CYP inhibitors).",
      source_name        = "STRONG_INH"
    )
  )

  covariatesDataExcluded <- list(
    CONMED_CYP3A4_INH_MOD = list(
      description = "Concomitant moderate CYP3A4 or CYP2C9 inhibitor coadministration",
      units       = "(binary)",
      type        = "binary",
      notes       = "Screened on CL/F during stepwise covariate modeling (Methods, 'Exploratory popPK analysis') and not retained (backward elimination p < 0.05)."
    ),
    CONMED_PPI = list(
      description = "Concomitant proton pump inhibitor use",
      units       = "(binary)",
      type        = "binary",
      notes       = "Screened on relative bioavailability F (72.4% of patients at inclusion; Table 1) and not retained."
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units       = "U/L",
      type        = "continuous",
      notes       = "Screened on CL/F (baseline mean 40.3 U/L, range 11.7-99.0 U/L; Supplementary Table 2) and not retained."
    ),
    WT = list(
      description = "Total body weight",
      units       = "kg",
      type        = "continuous",
      notes       = "Screened on Vc/F (mean 74.1 kg, range 46-111 kg; Table 1) and not retained."
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate (eGFR)",
      units       = "mL/min/1.73m^2",
      type        = "continuous",
      notes       = "Screened on CL/F scaled to population mean 70.2 mL/min/1.73m^2 (Eq. 2; baseline range 30.5-119.0 mL/min/1.73m^2, Supplementary Table 2; 28.2% of samples with eGFR < 60 mL/min/1.73m^2) and not retained.",
      source_name = "eGFR"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female",
      units       = "(binary)",
      type        = "binary",
      notes       = "Screened on CL/F (41.4% female; Table 1) and not retained."
    ),
    SMOKE = list(
      description = "Smoking habit, 1 = current smoker",
      units       = "(binary)",
      type        = "binary",
      notes       = "Screened on CL/F (6.9% smokers, n = 2; Table 1) and not retained."
    ),
    AGE = list(
      description = "Age",
      units       = "years",
      type        = "continuous",
      notes       = "Screened in covariate analysis (median 53 years, range 22-78 years; Table 1 and Results) and not retained."
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 29L,
    n_studies      = 1L,
    n_observations = 262L,
    age_range      = "22-78 years",
    age_median     = "53 years (IQR 18)",
    weight_range   = "46-111 kg",
    weight_mean    = "74.1 kg",
    height_range   = "156-196 cm (mean 174 cm)",
    bmi_range      = "16.8-43.4 kg/m^2 (median 23.8, IQR 6.3)",
    sex_female_pct = 41.4,
    race_ethnicity = c(Caucasian = 100),
    disease_state  = "Acute GvHD (n = 3, 10.3%) and chronic GvHD (n = 26, 89.7%) after allogeneic hematopoietic stem cell transplantation; no patient had ongoing gastrointestinal or liver GvHD > stage 1 at sample collection",
    dose_range     = "5-40 mg/day orally (mean 17.8 mg/day; 66.8% of samples at 20 mg/day, predominantly 10 mg twice daily; 87.4% twice daily, 9.9% three times daily, 2.7% once daily)",
    regions        = "Germany (University Hospital of Wurzburg, single-center)",
    co_medication  = "At inclusion: >= 1 strong CYP3A4 or CYP2C9 inhibitor in 24/29 patients (82.8%: fluconazole, loperamide, posaconazole, voriconazole), moderate or strong CYP3A4/CYP2C9 inhibitor in 26/29 (89.7%), proton pump inhibitor in 21/29 (72.4%)",
    renal_function = "Baseline eGFR mean 70.2 (SD 19.6), median 67.2, range 30.5-119.0 mL/min/1.73m^2; 28.2% of samples collected at eGFR < 60 mL/min/1.73m^2 (Supplementary Tables 1 and 2)",
    notes          = "Prospective noninterventional single-center trial (February 2019 to February 2021); 30 patients enrolled, 1 excluded due to self-reported non-adherence. 262 steady-state serum concentrations (including 182 trough concentrations; 8 samples < LLOQ of 2 ng/mL included as censored in the popPK analysis). Median 8 samples/patient (IQR 12, range 1-23); median duration of ruxolitinib treatment at enrollment 76 days (range 3-1425 days). Demographics from Table 1, sample characteristics from Supplementary Table 1, and baseline laboratories from Supplementary Table 2."
  )

  ini({
    lka   <- fixed(log(4.12));   label("First-order absorption rate constant, taken from Chen 2013 (1/h)") # Supplementary Table 3, 'ka (h-1)' = 4.12 (fixed, from Chen et al. 2013)
    ltlag <- fixed(log(0.0545)); label("Absorption lag time, taken from Chen 2013 (h)") # Supplementary Table 3, 'TLag (h)' = 0.0545 (fixed, from Chen et al. 2013)
    lcl   <- log(9.74);          label("Apparent oral clearance without a strong CYP3A4 or CYP2C9 inhibitor (L/h)") # Supplementary Table 3, Covariate model 'CL/F (L/h)' = 9.74 (RSE 11.1%)
    lvc   <- log(61.9);          label("Apparent central volume of distribution (L)") # Supplementary Table 3, Covariate model 'Vc/F (L)' = 61.9 (RSE 10.9%)
    lq    <- fixed(log(2.53));   label("Apparent inter-compartmental clearance, taken from Chen 2013 (L/h)") # Supplementary Table 3, 'Q/F (L/h)' = 2.53 (fixed, from Chen et al. 2013)
    lvp   <- fixed(log(11.2));   label("Apparent peripheral volume of distribution, taken from Chen 2013 (L)") # Supplementary Table 3, 'Vper/F (L)' = 11.2 (fixed, from Chen et al. 2013)

    cov_conmed_cyp3a4_inh_strong_cl <- -0.16; label("Log-scale effect of strong CYP3A4 or CYP2C9 inhibitor on CL/F (unitless)") # Supplementary Table 3, Covariate model 'beta_CL, STRONG_INH' = -0.16 (RSE 30.5%); exp(-0.16) = 0.852 (15% reduction)

    etalcl ~ 0.2304 # Supplementary Table 3, Covariate model 'omega CL/F' = 0.48 SD (RSE 18.2%); variance = 0.48^2 = 0.2304
    etalvc ~ 0.0841 # Supplementary Table 3, Covariate model 'omega V' = 0.29 SD (RSE 41.3%); variance = 0.29^2 = 0.0841

    propSd <- 0.50; label("Proportional residual error SD (fraction)") # Supplementary Table 3, Covariate model 'RUV b' = 0.50 SD (RSE 5.51%); Eq. 4 Conc_obs = Conc_pred * (1 + eps), eps ~ N(0, b^2)
  })

  model({
    ka   <- exp(lka)
    tlag <- exp(ltlag)
    # Eq. 1 (Monolix log-linear form beta * COV; printed as beta^COV in paper, confirmed by
    # exp(-0.16) = 0.852 -> 15% CL/F reduction in Results) and Eq. 3
    cl   <- exp(lcl + cov_conmed_cyp3a4_inh_strong_cl * CONMED_CYP3A4_INH_STRONG + etalcl)
    vc   <- exp(lvc + etalvc)
    q    <- exp(lq)
    vp   <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    alag(depot) <- tlag

    # central in mg, vc in L -> mg/L (= ug/mL); multiply by 1000 -> ng/mL
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
