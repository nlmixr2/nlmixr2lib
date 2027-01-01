FDA_2011_denosumab <- function() {
  description <- paste(
    "Two-compartment population PK model for subcutaneous denosumab with first-order absorption,",
    "parallel linear and Michaelis-Menten elimination from the central compartment, in pooled",
    "healthy subjects, postmenopausal women with low bone mass or osteoporosis and patients with",
    "cancer (N = 1771). Fitted by the FDA pharmacometrics reviewer, re-running the sponsor's",
    "(Amgen report 109957) model, in the Office of Clinical Pharmacology Pharmacometric Review",
    "of BLA 125320 (Prolia), reproduced in the BLA 125320 SUPPL-5 and SUPPL-6 approval packages",
    "(2011). Body weight enters Km and ka as power terms (reference 66 kg); solid tumour, Black",
    "race and Hispanic ethnicity enter linear clearance as multiplicative factors. Log-normal IIV",
    "on CL, Vc, Vmax and ka; proportional residual error whose magnitude switches at an estimated",
    "concentration cut-off of 341 ng/mL."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA). Office of Clinical Pharmacology Pharmacometric",
    "Review, BLA 125320 / 125331 / 125332 / 125333 (Prolia / denosumab), submission dated",
    "2008-12-19 (Primary reviewer: Ping Ji; secondary reviewer: Pravin Jadhav), Appendix 2",
    "'Reviewer's results for the population pharmacokinetic analysis'. Reproduced in the",
    "approval packages of BLA 125320 SUPPL-5 (document 1, PDF pages 868-881) and SUPPL-6",
    "(document 2, PDF pages 763-776), action date 2011-09-16.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2011/125320Orig1s005.pdf;",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2011/125320Orig1s006.pdf"
  )
  vignette <- "FDA_2011_denosumab"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    depot = list(
      analyte = "denosumab",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(analyte = "denosumab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(
      analyte = "denosumab",
      units = "mg",
      specimen = "tissue",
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
        "Enters Km and ka as power terms with the exponents printed in Appendix 2 ('Exponent",
        "Body Weight Scaling' rows: -0.771 under Km, 0.242 under Ka). The review prints neither",
        "the covariate equations nor the reference weight; 66 kg is the mean body weight of the",
        "reference cohort in Table 1 (66.0 kg, SD 10.2) and the median line of the Appendix 4",
        "weight histogram. No weight term is printed for CL, Vc, Q, V2 or Vmax and none is",
        "applied."
      ),
      source_name = "WT"
    ),
    DIS_CANCER = list(
      description = "1 = subject with a solid tumour, 0 = healthy subject or postmenopausal woman",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (healthy subjects and postmenopausal women with low bone mass or osteoporosis)",
      notes = paste(
        "Appendix 2 row 'Solid Tumor factor' = 2.1 under linear clearance, applied as",
        "CL * 2.1^DIS_CANCER. See the vignette Errata: as a multiplier on linear CL this does not",
        "reproduce the sponsor's Table 1 exposure ratio (0.969)."
      ),
      source_name = "Solid Tumor"
    ),
    RACE_BLACK = list(
      description = "1 = Black, 0 = other",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (White, Asian and Other; Hispanic carries its own factor)",
      notes = paste(
        "Appendix 2 row 'Black factor' = 1.49 under linear clearance, applied as",
        "CL * 1.49^RACE_BLACK. Appendix 4 race counts: White 1348, Black 33, Hispanic 151,",
        "Asian 228, Other 11."
      ),
      source_name = "Black"
    ),
    RACE_HISPANIC = list(
      description = "1 = Hispanic, 0 = other",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (White, Asian and Other; Black carries its own factor)",
      notes = paste(
        "Appendix 2 row 'Hispanic factor' = 1.54 under linear clearance, applied as",
        "CL * 1.54^RACE_HISPANIC. Hispanic is a race category in Appendix 4, mutually exclusive",
        "with Black."
      ),
      source_name = "Hispanic"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1771L,
    age_range = "approximately 30-90 years (Appendix 4 histogram; median about 65 years)",
    weight_range = "approximately 40-125 kg (Appendix 4 histogram; median about 66 kg); label: 36-140 kg",
    sex_female_pct = 92.3,
    race_ethnicity = c(White = 76.1, Black = 1.9, Hispanic = 8.5, Asian = 12.9, Other = 0.6),
    disease_state = paste(
      "Healthy subjects, postmenopausal women with low bone mass or osteoporosis, and patients",
      "with solid tumours or multiple myeloma (including bone loss during hormone-ablation therapy)"
    ),
    dose_range = "Single and repeated SC and IV doses; registered regimen 60 mg SC every 6 months",
    regions = "Multinational",
    notes = paste(
      "Pooled phase 1-3 denosumab studies of the bone-loss marketing application. Subject counts",
      "from Appendix 4 of the Pharmacometric Review: male 136, female 1635; White 1348, Black 33,",
      "Hispanic 151, Asian 228, Other 11. The FDA reviewer re-ran the sponsor's population PK",
      "analysis (Amgen Pharmacometric report 109957; 'the significant covariates identified by",
      "the sponsor were reproduced', Section 3) and printed the estimates in Appendix 2. The",
      "estimation method and software are not stated."
    )
  )

  ini({
    # Appendix 2 prints volumes in mL, clearances in mL/h, Vmax in ug/h and
    # Km in ng/mL. They are stored here in L, L/h, mg/h and ug/mL so that a
    # dose in mg gives Cc in mg/L = ug/mL.
    lcl <- log(0.00301)
    label("Linear clearance in the reference group (L/h)") # Appendix 2 'Linear Clearance (CL)' = 3.01 mL/h (RSE 2.08%)
    lvc <- log(2.52)
    label("Central volume of distribution (L)") # Appendix 2 'Central Volume (Vc)' = 2520 mL (RSE 2.86%)
    lq <- log(0.0125)
    label("Intercompartmental clearance (L/h)") # Appendix 2 'Intercompartmental Clearance (Q)' = 12.5 mL/h (RSE 5.32%)
    lvp <- log(1.26)
    label("Peripheral volume of distribution (L)") # Appendix 2 'Peripheral Volume (V2)' = 1260 mL (RSE 3.43%)
    lvmax <- log(0.00329)
    label("Maximum Michaelis-Menten elimination rate (mg/h)") # Appendix 2 'Maximal Velocity (Vmax)' = 3.29 ug/h (RSE 2.41%)
    lkm <- log(0.239)
    label("Michaelis-Menten constant at 66 kg (ug/mL)") # Appendix 2 'Michaelis-Menten Rate Constant (Km)' = 239 ng/mL (RSE 2.75%)
    lka <- log(0.00623)
    label("First-order SC absorption rate constant at 66 kg (1/h)") # Appendix 2 'Absorption Rate (Ka)' = 0.00623 /h (RSE 1.77%)
    lfdepot <- log(0.592)
    label("Subcutaneous bioavailability (fraction)") # Appendix 2 'Bioavailability (F)' = 59.2% (RSE 1.91%)

    cov_wt_km <- -0.771
    label("Power exponent of (WT/66) on Km (unitless)") # Appendix 2 '- Exponent Body Weight Scaling' under Km = -0.771 (RSE 6.03%)
    cov_wt_ka <- 0.242
    label("Power exponent of (WT/66) on ka (unitless)") # Appendix 2 '- Exponent Body Weight Scaling' under Ka = 0.242 (RSE 16.5%)
    cov_dis_cancer_cl <- 2.1
    label("Multiplicative factor on linear CL for solid tumour (unitless)") # Appendix 2 '- Solid Tumor factor' under CL = 2.1 (RSE 1.66%)
    cov_race_black_cl <- 1.49
    label("Multiplicative factor on linear CL for Black race (unitless)") # Appendix 2 '- Black factor' under CL = 1.49 (RSE 1.74%)
    cov_race_hispanic_cl <- 1.54
    label("Multiplicative factor on linear CL for Hispanic subjects (unitless)") # Appendix 2 '- Hispanic factor' under CL = 1.54 (RSE 0.81%)

    # Appendix 2 prints between-subject variability as a percentage; read as a
    # CV of a log-normal parameter, omega^2 = log(1 + CV^2).
    etalcl ~ 0.149110 # Appendix 2 BSV on CL = 40.1% (RSE 34.7%)
    etalvc ~ 0.227155 # Appendix 2 BSV on Vc = 50.5% (RSE 5.45%)
    etalvmax ~ 0.227155 # Appendix 2 BSV on Vmax = 50.5% (RSE 6.63%)
    etalka ~ 0.167486 # Appendix 2 BSV on Ka = 42.7% (RSE 6.10%)

    lcthres_residual <- log(0.341)
    label("Concentration separating the low- and high-concentration residual-error regimes (ug/mL)") # Appendix 2 '- Cut-off High vs Low Cp' = 341 ng/mL (RSE 1.53%)
    propSd_Cc_high <- 0.263
    label("Proportional residual error at concentrations at or above the cut-off (fraction)") # Appendix 2 '- High Cp' = 26.3% (RSE 0.710%)
    propSd_Cc_low <- 0.807
    label("Proportional residual error at concentrations below the cut-off (fraction)") # Appendix 2 '- Low Cp' = 80.7% (RSE 1.16%)
  })

  model({
    # Covariate equations are not printed in the review. Body weight is
    # applied as power terms normalised to 66 kg on Km and ka (the two
    # parameters under which Appendix 2 lists a weight exponent); the three
    # categorical factors multiply linear clearance (Appendix 2 lists them
    # under 'Linear Clearance (CL)').
    cl <- exp(lcl + etalcl) *
      cov_dis_cancer_cl^DIS_CANCER *
      cov_race_black_cl^RACE_BLACK *
      cov_race_hispanic_cl^RACE_HISPANIC
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)
    vmax <- exp(lvmax + etalvmax)
    km <- exp(lkm) * (WT / 66)^cov_wt_km
    ka <- exp(lka + etalka) * (WT / 66)^cov_wt_ka
    cthres_residual <- exp(lcthres_residual)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    Cc <- central / vc

    # Two compartments, first-order SC absorption, parallel linear and
    # Michaelis-Menten elimination from the central compartment (Section 3,
    # item 1; Appendix 2). Vmax is an amount rate (printed in ug/h).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1 -
      vmax * Cc / (km + Cc)
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- exp(lfdepot)

    # Two-regime proportional residual error: the magnitude switches at the
    # estimated cut-off 'Cut-off High vs Low Cp'. The review does not say
    # whether the switch reads the prediction or the observation; the model
    # prediction is used.
    sd_cc <- propSd_Cc_low * (Cc < cthres_residual) + propSd_Cc_high * (Cc >= cthres_residual)
    Cc ~ prop(sd_cc)
  })
}
