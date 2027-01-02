Krzyzanski_2023_indomethacin <- function() {
  description <- paste(
    "One-compartment population PK model for intravenous indomethacin in",
    "preterm neonates (<34 weeks gestational age). Total clearance is split",
    "into renal and non-renal (presumably hepatic) clearance, each a power",
    "function of time-varying postnatal age centred on 29.9 h (1.25 days);",
    "renal clearance additionally depends on CYP2C9 genotype (two normal-",
    "function alleles vs variant carrier) and feeds a cumulative urine-amount",
    "compartment. Plasma and dried blood spot (DBS, pre-converted to",
    "plasma-equivalent) concentrations share the same structural prediction",
    "with matrix-specific log-normal residual errors.",
    sep = " "
  )
  reference <- paste(
    "Krzyzanski W, Stockard B, Gaedigk A, Scott A, Nolte W, Gibson K,",
    "Leeder JS, Lewis T (2023). Developmental pharmacokinetics of",
    "indomethacin in preterm neonates: Severely decreased drug clearance in",
    "the first week of life. CPT Pharmacometrics Syst Pharmacol",
    "12(1):110-121. doi:10.1002/psp4.12881.",
    "Corrigendum: CPT Pharmacometrics Syst Pharmacol 2024;13(12):2210.",
    "doi:10.1002/psp4.13289.",
    sep = " "
  )
  vignette <- "Krzyzanski_2023_indomethacin"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    PNA = list(
      description = "Postnatal age, time-varying (updated at every record).",
      units = "months",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The published NONMEM control stream (Appendix S1,",
        "PSP4_12881_PSP-2022-0107-s04.ctl) enters PNA in hours as a power",
        "term (PNA / PNAmean)^theta with PNAmean = 29.9 h (1.246 days,",
        "rounded to 1.25 days in Results), updating PNA at every observation.",
        "Canonical PNA is in months, so model() recovers hours via",
        "PNA * 30.4375 * 24. Supply PNA > 0 because the renal PNA exponent",
        "(-0.172) is negative and renal clearance diverges at PNA = 0."
      ),
      source_name = "PNA"
    ),
    CYP2C9_EM = list(
      description = paste(
        "CYP2C9 genotype category indicator: 1 = two normal-function alleles",
        "(Category 1, CYP2C9*1/*1, no variants); 0 = one or two variant",
        "alleles (Category 0)."
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (one or two variant alleles; Category 0)",
      notes = paste(
        "Matches the 0/1 coding of column CYP2C9 in Appendix S1",
        "(PSP4_12881_PSP-2022-0107-s03.csv and -s04.ctl) with no value",
        "inversion: CYP2C9_EM = 1 gives CLR = 0.0000133 L/h (THETA(2)) and",
        "CYP2C9_EM = 0 gives CLR = 0.0000274 L/h (THETA(6)) at PNA = 29.9 h."
      ),
      source_name = "CYP2C9"
    ),
    SAMPLE_DBS = list(
      description = paste(
        "Per-observation sampling-matrix indicator (1 = dried blood spot",
        "converted to plasma-equivalent concentration; 0 = venous plasma)."
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (venous plasma)",
      notes = paste(
        "Selects the matrix-specific log-normal residual SD only (Equation 7;",
        "CMT = 2 vs CMT = 1 in Appendix S1 .ctl). DBS concentrations were",
        "converted to plasma-equivalent concentrations prior to modeling via",
        "C(plasma) = 1.837 * (C(DBS) / (1 - Hct/100)) - 236.6 per the",
        "published Corrigendum (doi:10.1002/psp4.13289; correcting the formula",
        "printed in Bioanalytical methods without changing any model results).",
        "Has no effect on cumulative urine observations."
      ),
      source_name = "DBS"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Time-varying body weight (updated at each dosing event).",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Source column WT (in grams; Table 1 development median 779 g, IQR",
        "680-908 g; Appendix S1 .ctl WTmean = 822.4 g). Screened on Vp, CLH,",
        "and CLR in Table S1; CLH_WT was significant alone (p = 2e-10) but",
        "not retained after PNA entered on CLH (p = 0.0133 > alpha = 0.005)."
      ),
      source_name = "WT"
    ),
    GA = list(
      description = "Gestational age at birth.",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Table 1 development median 26.1 weeks (IQR 25.0-27.1 weeks).",
        "Screened on Vp, CLH, and CLR in Table S1; not significant at",
        "alpha = 0.005 (CLH_GA p = 0.014)."
      ),
      source_name = "GA"
    ),
    SEXF = list(
      description = "Sex indicator (1 = female, 0 = male).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Source column SEX (Table 1 development 16 female / 22 male).",
        "Screened on Vp, CLH, and CLR in Table S1; not significant."
      ),
      source_name = "SEX"
    ),
    RACE_BLACK = list(
      description = "Race indicator (1 = African American, 0 = Caucasian).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Caucasian)",
      notes = paste(
        "Source column RACE (Table 1 development 22 African American / 16",
        "Caucasian). Screened on Vp, CLH, and CLR in Table S1; Vp_RACE met",
        "p = 0.005 in single-covariate screening but was not retained after",
        "PNA entered on CLH (p = 0.009 > alpha = 0.005)."
      ),
      source_name = "RACE"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "indomethacin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    urine = list(
      analyte = "indomethacin",
      units = "mg",
      specimen = "urine",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 38,
    n_studies = 1,
    age_range = paste(
      "Postnatal age at first dose: development cohort median 0.26 days",
      "(IQR 0.19-0.42 days, mean 29.9 h = 1.25 days); validation cohort",
      "median 0.25 days (IQR 0.20-3.6 days); one infant up to PNA 18-21 days",
      "(Table 1, Figure S4)"
    ),
    age_median = "0.26 days postnatal age at first dose (development cohort)",
    weight_range = paste(
      "Development cohort median 779 g (IQR 680-908 g, mean 822.4 g);",
      "validation cohort median 790 g (IQR 695-925 g); up to 2630-2812 g",
      "(Table 1, Figure S4)"
    ),
    weight_median = "779 g (0.779 kg) at first dose (development cohort)",
    ga_range = paste(
      "Preterm infants <34 weeks GA at birth; development median 26.1 weeks",
      "(IQR 25.0-27.1 weeks); validation median 25.4 weeks (IQR 25.1-26.7",
      "weeks) (Table 1)"
    ),
    sex_female_pct = 42.1,
    race_ethnicity = c(Black = 57.9, White = 42.1),
    disease_state = paste(
      "Preterm neonates (<34 weeks GA at birth) receiving IV indomethacin",
      "for intraventricular hemorrhage (IVH) prophylaxis or patent ductus",
      "arteriosus (PDA) closure"
    ),
    dose_range = paste(
      "0.1 mg/kg IV bolus q24h x 3 doses (IVH prophylaxis, first 72 h) or",
      "q12h x 3 doses (PDA closure, day of life 3 onward; second course if",
      "PDA failed to close)"
    ),
    regions = "USA (Children's Mercy Hospital, Kansas City, MO)",
    notes = paste(
      "Prospective cohort study of 53 analyzed preterm neonates (2 additional",
      "enrolled subjects excluded: 1 missing genotype, 1 with >10-fold",
      "outlier cumulative urine amount): 38 in the model development cohort",
      "(502 plasma/DBS observations including 25 BLQ; 584 cumulative urine",
      "observations) and 15 in the external validation cohort (127 plasma/DBS",
      "observations including 24 BLQ; 209 cumulative urine observations;",
      "Table 1 and Results). Sex/race percentages above reflect the 38-infant",
      "development cohort (16/38 female, 22/38 African American, 16/38",
      "Caucasian; validation cohort: 6/15 female, 5/15 African American, 10/15",
      "Caucasian). Genotypes (Category 1 two normal-function alleles /",
      "Category 0 variant carrier) in development cohort: CYP2C9 24/14",
      "(validation 8/7; retained on CLR), CYP2C8 30/8, UGT1A1 15/23, UGT1A9",
      "38/0 (not tested due to zero variants), UGT2B7 31/7 (Table 1, Table",
      "S1, Table S2)."
    )
  )

  ini({
    lvc <- log(0.438); label("Volume of distribution (L)") # Table 2 final 'Vp, L' = 0.438 (RSE 6.8%); Appendix S1 .ctl THETA(1)
    lcl_renal <- log(0.0000274); label("Renal clearance at PNA 29.9 h for CYP2C9 variant carriers (L/h)") # Table 2 final 'CLR1, L/h' (CYP2C9 = 0) = 0.0000274 (RSE 49.6%); Appendix S1 .ctl THETA(6)
    lcl_nonrenal <- log(0.000624); label("Non-renal (hepatic) clearance at PNA 29.9 h (L/h)") # Table 2 final 'CLH, L/h' = 0.000624 (RSE 53.2%); Appendix S1 .ctl THETA(3)
    cov_cyp2c9_em_cl_renal <- log(0.0000133 / 0.0000274); label("Log-scale effect of CYP2C9 normal-function genotype on renal clearance (unitless)") # Table 2 final 'CLR0' (CYP2C9 = 1) = 0.0000133 (RSE 19.5%) vs 'CLR1' (CYP2C9 = 0) = 0.0000274; Appendix S1 .ctl THETA(2) vs THETA(6)
    cov_pna_cl_renal <- -0.172; label("Power exponent of PNA on renal clearance (unitless)") # Table 2 final 'CLR_PNA' = -0.172 (RSE 22.8%); Appendix S1 .ctl THETA(5)
    cov_pna_cl_nonrenal <- 0.906; label("Power exponent of PNA on non-renal clearance (unitless)") # Table 2 final 'CLH_PNA' = 0.906 (RSE 10.4%); Appendix S1 .ctl THETA(4)

    etalvc ~ 0.140 # Appendix S1 .ctl $OMEGA(1) = 0.140; Table 2 final 'IIV Vp' = 38.8% (RSE 34.0%)
    etalcl_renal ~ 0.320 # Appendix S1 .ctl $OMEGA(2) = 0.320; Table 2 final 'IIV CLR' = 61.4% (RSE 36.6%)
    etalcl_nonrenal ~ 1.67 # Appendix S1 .ctl $OMEGA(3) = 1.67; Table 2 final 'IIV CLH' = 207% (RSE 119%)

    expSd <- sqrt(0.1); label("Log-scale residual SD, plasma concentrations (unitless)") # Table 2 final 'sigma_Cp^2' = 0.1 (RSE 12.4%); Appendix S1 .ctl $SIGMA(1)
    expSd_Cc_dbs <- sqrt(0.272); label("Log-scale residual SD, dried blood spot concentrations (unitless)") # Table 2 final 'sigma_DBS^2' = 0.272 (RSE 9.5%); Appendix S1 .ctl $SIGMA(2)
    expSd_Aurine <- sqrt(0.0977); label("Log-scale residual SD, cumulative urine amount (unitless)") # Table 2 final 'sigma_Au^2' = 0.0977 (RSE 6.5%); Appendix S1 .ctl $SIGMA(3)
  })

  model({
    # Canonical PNA is in months; Appendix S1 .ctl uses PNA in hours centred
    # on PNAmean = 29.9 h (1.246 days, reported as 1.25 days in Results).
    pna_h <- PNA * 30.4375 * 24

    vc <- exp(lvc + etalvc)
    cl_renal <- exp(lcl_renal + cov_cyp2c9_em_cl_renal * CYP2C9_EM + etalcl_renal) * (pna_h / 29.9)^cov_pna_cl_renal
    cl_nonrenal <- exp(lcl_nonrenal + etalcl_nonrenal) * (pna_h / 29.9)^cov_pna_cl_nonrenal

    # Equations 1-3 and Appendix S1 .ctl $DES: IV bolus into central (mg);
    # renal outflow accumulates in urine (mg).
    d/dt(central) <- -(cl_renal + cl_nonrenal) / vc * central
    d/dt(urine) <- cl_renal / vc * central

    # Appendix S1 .ctl $ERROR: convert mg/L -> ng/mL (* 1000) and mg -> ng (* 1e6).
    Cc <- central / vc * 1000
    Aurine <- urine * 1e6

    # Equations 7-8 and Appendix S1 .ctl $ERROR: constant log-scale residual
    # error with a separate variance for DBS-derived concentrations.
    expSdCc <- expSd * (1 - SAMPLE_DBS) + expSd_Cc_dbs * SAMPLE_DBS
    Cc ~ lnorm(expSdCc)
    Aurine ~ lnorm(expSd_Aurine)
  })
}
