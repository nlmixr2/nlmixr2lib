FDA_2007_oxaliplatin <- function() {
  description <- paste(
    "Three-compartment population PK model for ultrafilterable platinum in",
    "plasma following intravenous oxaliplatin in 105 pediatric cancer patients",
    "(FDA 2007, NDA 021492 SUPPL-8 Pediatric Clinical Pharmacology Review,",
    "Table 7). Total clearance is the sum of a weight-scaled component",
    "(4.41 * (WT / 27.1)^0.435 L/h) and a linear glomerular filtration rate",
    "component (0.873 * (GFR / 92.3) L/h), and the fast peripheral volume V3",
    "scales linearly with body weight (41.2 + 45.6 * (WT / 27.1) L). Exponential",
    "inter-individual variability is placed on CL, V2 and V3, with proportional",
    "residual error. Doses in `amt` are platinum mass in mg",
    "(oxaliplatin dose in mg * 0.491, atomic weight 195 / MW 397)."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research (CDER). Clinical Pharmacology and Biopharmaceutics Review:",
    "ELOXATIN (oxaliplatin), NDA 021492 SUPPL-8 (SE8-s008, Pediatric Supplement;",
    "primary reviewer Roshni Ramchandani, Ph.D.; pharmacometrics team leader",
    "Joga Gobburu, Ph.D.; team leader Brian Booth, Ph.D.; signed 2006-12-22;",
    "action/PDUFA date 2007-01-10). Available at:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/021492s008_oxaliplatin_Eloxatin-ClinPharmRev.pdf.",
    "Companion Pediatric Medical Review (NDA 021492 SUPPL-8, 2007-01-10):",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/021492s008_oxaliplatin_Eloxatin-MedRev.pdf.",
    "Final model parameters are from Table 7 (page 18; Model 7 in Table 6).",
    sep = " "
  )
  vignette <- "FDA_2007_oxaliplatin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Dose basis (ClinPharm Review, page 16, Population PK Analysis):
  #   "The dose of platinum administered and used in the pharmacokinetic
  #    analysis was based on the atomic weight of platinum and the molecular
  #    weight of oxaliplatin. Therefore, the total oxaliplatin dose each
  #    patient received during the sample collection period was multiplied by
  #    the conversion factor of 0.491 (=195/397) to derive the dose of
  #    platinum."
  # Supply `amt` in mg of platinum (oxaliplatin_mg * 0.491) as a 2-hour IV
  # infusion into `central`. With volumes in L and clearances in L/h, `Cc` is
  # in mg/L (= ug/mL; multiply by 1000 for ng/mL).
  compartmentData <- list(
    central     = list(analyte = "ultrafilterable platinum", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "ultrafilterable platinum", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "ultrafilterable platinum", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Reference body weight is 27.1 kg (ClinPharm Review Table 7 and page",
        "20). Enters the weight-scaled clearance arm as (WT / 27.1)^0.435 and",
        "the second peripheral volume V3 (vp2) linearly as",
        "41.2 + 45.6 * (WT / 27.1) L. Observed body weights in Figures 3 and 4",
        "span approximately 7 to 140 kg."
      ),
      source_name        = "WT"
    ),
    CRCL = list(
      description        = "Glomerular filtration rate (un-indexed pediatric GFR in raw mL/min, NOT normalized to 1.73 m^2 BSA)",
      units              = "mL/min",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Source column name is GFR (ClinPharm Review Table 7, page 20, and",
        "Figures 3 and 4; reference value 92.3 mL/min). Observed values in",
        "Figures 3 and 4 span approximately 18 to 235 mL/min and scale",
        "strongly with body size, confirming raw un-indexed mL/min rather than",
        "BSA-normalized mL/min/1.73 m^2. The specific pediatric GFR estimating",
        "equation is not named in the review. Enters total clearance as an",
        "additive linear term + 0.873 * (CRCL / 92.3) L/h."
      ),
      source_name        = "GFR"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description        = "Age",
      units              = "year",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Evaluated in the covariate analysis (ClinPharm Review Section D1,",
        "pages 20-22, Figures 5a and 5b). Clearance correlated with age",
        "univariately, but body size and age were highly correlated (r = 0.77)",
        "and age had no significant effect after accounting for body size."
      ),
      source_name        = "AGE"
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 105L,
    n_studies      = 4L,
    age_range      = "7 months to 22 years (across all 159 treated patients; 6.9% >1 mo-2 yr, 50.3% >2-12 yr, 16.4% >12-16 yr, 26.4% >16 yr)",
    weight_median  = "27.1 kg (reference value in final model, Table 7 / page 20; Figure 4 spans ~7-140 kg)",
    sex_female_pct = 35.2,
    race_ethnicity = c(White = 57.2, Black = 10.1, Other = 5.0, Unknown_or_NotCollected = 27.7),
    disease_state  = paste(
      "Pediatric patients with refractory or relapsed malignant solid tumors",
      "(Phase 1 studies ARD5531 and DFI7434; Phase 2 COG study ARD5530) or",
      "recurrent/refractory embryonal CNS tumors (Phase 2 study ARD5021)."
    ),
    dose_range     = paste(
      "Single-agent oxaliplatin 2-hour IV infusion: ARD5531 40-110 mg/m^2",
      "(RD 90 mg/m^2) on Days 1, 8, 15 q4w (infants <1 yr: 1.3-3.7 mg/kg);",
      "DFI7434 100-160 mg/m^2 q3w (and 160 mg/m^2 + carbamazepine) or",
      "85 mg/m^2 q2w; ARD5021 and ARD5530 130 mg/m^2 q3w (infants <10 kg or",
      "<=12 mo: 4.3 mg/kg)."
    ),
    renal_function = "Reference GFR 92.3 mL/min (Table 7 / page 20; Figure 4 spans ~18-235 mL/min)",
    regions        = "United States (DFI7434, ARD5021, ARD5530 via NCI/COG) and European Union (ARD5531, Institut Gustave Roussy; race not collected in EU)",
    notes          = paste(
      "Pooled PK analysis of 105 patients with plasma ultrafiltrate (PUF)",
      "platinum concentrations (rich sampling in Phase 1 studies ARD5531 and",
      "DFI7434; sparse sampling in Phase 2 studies ARD5021 and ARD5530) out of",
      "159 treated patients across the 4 pediatric studies (ClinPharm Review",
      "Table I, page 9; Medical Review Tables 6-7, demographics of all 159",
      "treated patients). Race was not collected in ARD5531 (N=43, 27.0% of",
      "159); 1 additional patient (0.6%) had unknown race. Assay: validated",
      "ICP-MS for platinum in plasma (LLOQ 3 ng/mL) and PUF (LLOQ 1 ng/mL;",
      "linear range 1-1000 ng/mL). Fitted in NONMEM version V by the FDA",
      "Clinical Pharmacology reviewer (Model 7 in Table 6, improving on",
      "sponsor's final model Model 9 by adding GFR on CL and ETA on V3)."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Structural PK parameters -- ClinPharm Review Table 7 (page 18),
    # 'Estimates from final model for oxaliplatin' (Model 7 in Table 6).
    # All 9 THETAs were estimated (every entry has a printed SE%).
    #
    # CL (L/h) = THETA(1) * (WT / 27.1)^THETA(7) + THETA(8) * (GFR / 92.3)
    #   Typical CL at WT = 27.1 kg, GFR = 92.3 mL/min:
    #   4.41 + 0.873 = 5.283 L/h (review page 20 reports 5.3 L/hr).
    #
    # V3 (L)   = THETA(6) + THETA(9) * (WT / 27.1)
    #   Note: Table 7 prints 'V3 (L/H)' as a typographical error for 'V3 (L)'.
    #   Typical V3 at WT = 27.1 kg: 41.2 + 45.6 = 86.8 L (Table 8 median 86 L).
    # ------------------------------------------------------------------
    lcl  <- log(4.41); label("Weight-scaled clearance component THETA(1) at 27.1 kg (L/h)")          # Table 7 p.18: CL THETA(1) = 4.41 L/h (SE 9%)
    lvc  <- log(4.53); label("Central volume of distribution V1 (L)")                                # Table 7 p.18: V1 = THETA(2) = 4.53 L (SE 21%)
    lq   <- log(1.70); label("Intercompartmental clearance to peripheral1, Q2 (L/h)")                # Table 7 p.18: Q2 = THETA(3) = 1.70 L/h (SE 20%)
    lvp  <- log(505);  label("First (slow/deep) peripheral volume of distribution V2 (L)")             # Table 7 p.18: V2 = THETA(4) = 505 L (SE 24%)
    lq2  <- log(17.3); label("Intercompartmental clearance to peripheral2, Q3 (L/h)")                # Table 7 p.18: Q3 = THETA(5) = 17.3 L/h (SE 22%)
    lvp2 <- log(41.2); label("Intercept of second (fast) peripheral volume V3, THETA(6) (L)")        # Table 7 p.18: V3 THETA(6) = 41.2 L (SE 18%; typo 'L/H' in Table 7)

    # ------------------------------------------------------------------
    # Covariate effect parameters -- ClinPharm Review Table 7 (page 18)
    # ------------------------------------------------------------------
    e_wt_cl   <- 0.435; label("Power exponent of (WT / 27.1) on weight-scaled clearance arm (unitless)") # Table 7 p.18: THETA(7) = 0.435 (SE 54%)
    e_crcl_cl <- 0.873; label("Additive GFR clearance component per (GFR / 92.3 mL/min) (L/h)")          # Table 7 p.18: THETA(8) = 0.873 L/h (SE 31%)
    e_wt_vp2  <- 45.6;  label("Additive body-weight slope on V3 per (WT / 27.1 kg) (L)")                 # Table 7 p.18: THETA(9) = 45.6 L (SE 26%)

    # ------------------------------------------------------------------
    # Inter-individual variability -- ClinPharm Review Table 7 (page 18)
    # Exponential error terms on CL, V2 and V3 (page 16). Table 7 reports
    # %CV, converted to log-normal variance via omega^2 = log(CV^2 + 1).
    # For V3, Table 7 prints 6% (SE 338%) and Table 6 row 7 prints 6.2%.
    # ------------------------------------------------------------------
    etalcl  ~ log(1 + 0.37^2)   # Table 7 p.18: %CV for CL = 37% (SE 28%); omega^2 = log(1 + 0.37^2) = 0.1283
    etalvp  ~ log(1 + 3.61^2)   # Table 7 p.18: %CV for V2 = 361% (SE 82%); omega^2 = log(1 + 3.61^2) = 2.6413
    etalvp2 ~ log(1 + 0.06^2)   # Table 7 p.18: %CV for V3 = 6% (SE 338%; Table 6 prints 6.2%); omega^2 = log(1 + 0.06^2) = 0.00359

    # ------------------------------------------------------------------
    # Residual error -- ClinPharm Review Table 7 (page 18)
    # Proportional residual error model (page 16, Table 7).
    # ------------------------------------------------------------------
    propSd <- 0.41; label("Proportional residual error on plasma ultrafiltrate platinum Cc (fraction)") # Table 7 p.18: %CV (Proportional) = 41% (SE 48%)
  })

  model({
    # 1. Individual PK parameters (Table 7, page 18; exponential IIV on CL, V2, V3)
    cl  <- (exp(lcl) * (WT / 27.1)^e_wt_cl + e_crcl_cl * (CRCL / 92.3)) * exp(etalcl)
    vc  <- exp(lvc)
    q   <- exp(lq)
    vp  <- exp(lvp + etalvp)
    q2  <- exp(lq2)
    vp2 <- (exp(lvp2) + e_wt_vp2 * (WT / 27.1)) * exp(etalvp2)

    # 2. Micro-constants (3-compartment mammillary system)
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # 3. ODE system for ultrafilterable platinum (mg); IV infusion into central
    d/dt(central)     <- -(kel + k12 + k13) * central + k21 * peripheral1 + k31 * peripheral2
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1
    d/dt(peripheral2) <-  k13 * central - k31 * peripheral2

    # 4. Observation (mg/L = ug/mL) and proportional residual error
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
