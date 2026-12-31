FDA_2017_abatacept <- function() {
  description <- paste(
    "Two-compartment population PK model for abatacept (CTLA4-Ig Fc-fusion)",
    "pooled across adults with rheumatoid arthritis (RA; n = 2213) and",
    "pediatric patients aged 6-17 years with polyarticular juvenile",
    "idiopathic arthritis (pJIA; n = 357), with zero-order IV infusion",
    "support, first-order SC absorption, logit-scale SC bioavailability,",
    "linear elimination, and combined additive plus proportional residual",
    "error (FDA BLA 125118 SUPPL-211 Pediatric Clinical Pharmacology Review,",
    "2017; sponsor Bristol-Myers Squibb Study Report POH0428)."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Office of Clinical Pharmacology,",
    "Division of Pharmacometrics. Pediatric Clinical Pharmacology Review:",
    "BLA 125118 SUPPL-211 (Orencia / abatacept, subcutaneous injection in",
    "polyarticular juvenile idiopathic arthritis). Reference ID 4066547;",
    "signed 2017-03-08; decision date 2017-03-30. Sponsor popPK-ER report",
    "POH0428 (Bristol-Myers Squibb). URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/100_125118%20abatacept%20clinpharm%20bpca.pdf"
  )
  vignette <- "FDA_2017_abatacept"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(analyte = "abatacept", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "abatacept", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "abatacept", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Reference 70 kg (Table 17 footnote b, p. 37; Figure 10 P05-P95:",
        "36.5-108.0 kg, p. 33). Power effect on CL (exponent 0.728), VC",
        "(exponent 0.591), and VP (exponent 0.632); the only clinically",
        "relevant covariate."
      ),
      source_name = "BWT"
    ),
    AGE = list(
      description = "Baseline age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Reference 50 years (Table 17 footnote b, p. 37; Figure 10 P05-P95:",
        "11.0-69.0 years, p. 33). Power effect on VC (exponent 0.119). Not",
        "retained on CL in the final model."
      ),
      source_name = "AGE"
    ),
    CRCL = list(
      description = "Baseline calculated glomerular filtration rate (BSA-normalized)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Reference 98.66 mL/min/1.73 m^2 (Table 17 footnote b, p. 37; Figure",
        "10 shows 98.7, P05-P95: 58.5-177.6 mL/min/1.73 m^2, p. 33). Power",
        "effect on CL (exponent 0.270)."
      ),
      source_name = "CGFR"
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Canonical SI units are g/L; converted inline to g/dL (ALB * 0.1)",
        "to match the source reference of 4.1 g/dL (Table 17 footnote b,",
        "p. 37; Figure 10 P05-P95: 3.5-4.7 g/dL, p. 33). Power effect on CL",
        "(exponent -0.755)."
      ),
      source_name = "ALB"
    ),
    SWOL_28JOINT = list(
      description = "Baseline swollen joint count",
      units = "(count)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Reference 15 (Table 17 footnote b, p. 37; Figure 10 P05-P95:",
        "3.0-37.0, p. 33). Applied as ((SWOL_28JOINT + 1)/(15 + 1))^0.0783",
        "on CL per Table 17 footnote c (p. 37) to accommodate zero counts.",
        "Table 16 footnote b notes that in JIA swollen joint count is a",
        "subset of active joints."
      ),
      source_name = "BSJC"
    ),
    SEXF = list(
      description = "Biological sex indicator, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male; Table 17 footnote b, p. 37)",
      notes = paste(
        "Exponential effect on CL: exp(SEXF * (-0.0721)) per Table 17",
        "(p. 37: 'CL: Exponent of Female Gender on CL' = -0.0721; Section",
        "2.1.3 p. 36: 'CL ... was lower in females'; Figure 10 p. 33:",
        "Female:Male = 93.21%, N = 2129:539). Direct 1:1 mapping from",
        "source SEX (1 = female, 0 = male)."
      ),
      source_name = "SEX"
    ),
    CONMED_NSAID = list(
      description = "Baseline concomitant NSAID use indicator, 1 = yes, 0 = no",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not on NSAIDs; Table 17 footnote b, p. 37)",
      notes = paste(
        "Exponential effect on CL: exp(CONMED_NSAID * 0.0844) per Table 17",
        "(p. 37: 'CL: Exponent of NSAID on CL' = 0.0844; Figure 10 p. 33:",
        "NSAID:No NSAID = 109.18%, N = 776:1898)."
      ),
      source_name = "NSAID"
    )
  )

  covariatesDataExcluded <- list(
    RACE_WHITE = list(
      description = "Race indicator (White vs. non-White)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Evaluated on CL in Table 16 (p. 36) and retained in the full model",
        "(Figure 10 p. 33: Other:White = 103.21%, 95% CI 100.22-106.29%,",
        "N = 543:2125), then dropped during backward elimination (p < 0.001)",
        "and absent from the parsimonious final model (Table 17, p. 37)."
      ),
      source_name = "Race"
    ),
    CREAT = list(
      description = "Baseline serum creatinine",
      units = "mg/dL",
      type = "continuous",
      notes = "Evaluated on CL in Table 16 (p. 36); not retained in the final model (Table 17).",
      source_name = "Baseline Scr"
    ),
    TBILI = list(
      description = "Baseline total bilirubin",
      units = "mg/dL",
      type = "continuous",
      notes = "Evaluated on CL in Table 16 (p. 36); not retained in the final model (Table 17).",
      source_name = "Baseline Total Bilirubin"
    ),
    TEND_28JOINT = list(
      description = "Baseline tender joint count",
      units = "(count)",
      type = "continuous",
      notes = "Evaluated on CL in Table 16 (p. 36); not retained in the final model (Table 17).",
      source_name = "Baseline Tender Joint Count"
    ),
    CONMED_MTX = list(
      description = "Baseline concomitant methotrexate use",
      units = "(binary)",
      type = "binary",
      notes = "Evaluated on CL in Table 16 (p. 36); not retained in the final model (Table 17).",
      source_name = "Baseline MTX Use"
    ),
    PRIOR_TNF = list(
      description = "Baseline anti-TNF use",
      units = "(binary)",
      type = "binary",
      notes = "Evaluated on CL in Table 16 (p. 36); not retained in the final model (Table 17).",
      source_name = "Baseline anti-TNF Use"
    ),
    CONMED_STEROID = list(
      description = "Baseline concomitant corticosteroid use",
      units = "(binary)",
      type = "binary",
      notes = "Evaluated on CL in Table 16 (p. 36); not retained in the final model (Table 17).",
      source_name = "Baseline Corticosteroid Use"
    ),
    DIS_PJIA = list(
      description = "Disease indicator (JIA vs. adult RA)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Evaluated on CL in Table 16 (p. 36); not statistically significant",
        "(Section 2.1.3, p. 36) and not retained in the final model."
      ),
      source_name = "Disease (JIA vs RA)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 2570L,
    n_observations = 12097L,
    n_studies = 13L,
    age_range = "6-17 years in JIA (IM101301 6-17 yr cohort mean 12.3, median 13.0 years, Table 12 p. 24); pooled RA + JIA P05-P95 11.0-69.0 years (Figure 10 p. 33)",
    weight_range = "16.0-146.3 kg in JIA SC cohort (median 45.0 kg, Table 12 p. 24); pooled RA + JIA P05-P95 36.5-108.0 kg (Figure 10 p. 33)",
    sex_female_pct = 79.8,
    race_ethnicity = "In Study IM101301 6-17 yr JIA cohort (n = 173, Table 12 p. 24): White 83.2%, Black/African American 8.1%, Other 8.7%; pooled full-model figure (Figure 10 p. 33): White 2125 / Other 543 (79.6% White)",
    disease_state = "Pooled adults with rheumatoid arthritis (n = 2213 across 11 Phase 2/3 studies) and pediatric patients aged 6-17 years with polyarticular juvenile idiopathic arthritis (n = 357: Study IM101033 IV n = 184, Study IM101301 SC n = 173). The 2-5 yr JIA cohort (n = 31 PK-evaluable) was excluded from this popPK analysis.",
    dose_range = "Adult RA: IV and SC regimens across 11 Phase 2/3 studies (approved adult SC 125 mg QW, IV ~10 mg/kg Q4W); JIA: 10 mg/kg IV Q4W (IM101033) and weekly weight-tiered SC 50 mg (10-<25 kg), 87.5 mg (25-<50 kg), or 125 mg (>=50 kg) QW (IM101301).",
    regions = "Multinational (IM101301 6-17 yr cohort: Europe 45.1%, South America 32.4%, North America 12.7%, Rest of World 9.8%; Table 12 p. 24)",
    reference_subject = "50-year-old male, baseline weight 70 kg, calculated GFR 98.66 mL/min/1.73 m^2, baseline albumin 4.1 g/dL, swollen joint count 15, not on NSAIDs (Table 17 footnote b, p. 37).",
    notes = paste(
      "Sponsor population PK analysis (Bristol-Myers Squibb, Study Report",
      "POH0428) reviewed in Appendix 2 of FDA BLA 125118 SUPPL-211 (Section",
      "2.1.1, p. 35): 12097 serum abatacept concentrations from 2213 adult",
      "RA patients (IM103002, IM101100, IM101101, IM101063, IM101102,",
      "IM101029, IM101031, IM101167, IM101173, IM101174, IM101185) and 357",
      "JIA patients aged 6-17 years (IM101033 IV, IM101301 SC). Female %",
      "above is 2129/(2129+539) = 79.8% from Figure 10 (IM101301 6-17 yr",
      "cohort: 78.6% female, Table 12). Note that Gandhi_2021_abatacept",
      "represents a later data cut adding the 2-5 yr pJIA cohort."
    )
  )

  ini({
    # Structural PK parameters -- Table 17 (p. 37, Source: Table 5.1.1.4-1 of
    # sponsor popPK-ER report POH0428). Native units: h, L, mg, ug/mL (= mg/L).
    lka         <- log(0.00789);            label("First-order SC absorption rate constant KA (1/h)")                     # Table 17, p. 37: KA = 0.00789 1/h (%RSE 20.7)
    lvc         <- log(3.36);               label("Central compartment volume VC at reference covariates (L)")            # Table 17, p. 37: VC = 3.36 L (%RSE 1.52)
    lcl         <- log(0.0200);             label("Clearance CL at reference covariates (L/h)")                           # Table 17, p. 37: CL = 0.0200 L/h (%RSE 1.82)
    lvp         <- log(4.02);               label("Peripheral compartment volume VP at reference covariates (L)")         # Table 17, p. 37: VP = 4.02 L (%RSE 4.77)
    lq          <- log(0.0265);             label("Intercompartmental clearance Q (L/h)")                                 # Table 17, p. 37: Q = 0.0265 L/h (%RSE 9.41)
    logitfdepot <- log(0.823 / (1 - 0.823)); label("Logit-scale absolute SC bioavailability F1 (fraction)")               # Table 17, p. 37: F1 = 0.823 (%RSE 8.73); logit(0.823) = 1.5369

    # Covariate effects -- Table 17 (p. 37) and footnote c equations.
    # Reference subject (footnote b): 50-year-old male, WT 70 kg, CGFR
    # 98.66 mL/min/1.73 m^2, ALB 4.1 g/dL, BSJC 15, not on NSAIDs.
    cov_wt_vc    <-  0.591;  label("Power exponent of baseline body weight on VC (unitless)")                               # Table 17, p. 37: 'VC: Power of BWT on VC' = 0.591 (%RSE 7.29)
    cov_age_vc   <-  0.119;  label("Power exponent of baseline age on VC (unitless)")                                       # Table 17, p. 37: 'VC: Power of Age on VC' = 0.119 (%RSE 22.0)
    cov_wt_cl    <-  0.728;  label("Power exponent of baseline body weight on CL (unitless)")                               # Table 17, p. 37: 'CL: Power of BWT on CL' = 0.728 (%RSE 3.06)
    cov_crcl_cl  <-  0.270;  label("Power exponent of baseline calculated GFR on CL (unitless)")                            # Table 17, p. 37: 'CL: Power of CGFR on CL' = 0.270 (%RSE 6.84)
    cov_alb_cl   <- -0.755;  label("Power exponent of baseline serum albumin on CL (unitless)")                             # Table 17, p. 37: 'CL: Power of ALB on CL' = -0.755 (%RSE 9.50)
    cov_swol_cl  <-  0.0783; label("Power exponent of shifted baseline swollen joint count on CL (unitless)")               # Table 17, p. 37: 'CL: Power of BSJC on CL' = 0.0783 (%RSE 12.6)
    cov_nsaid_cl <-  0.0844; label("Exponential coefficient of concomitant NSAID use on CL (unitless)")                     # Table 17, p. 37: 'CL: Exponent of NSAID on CL' = 0.0844 (%RSE 15.7)
    cov_sexf_cl  <- -0.0721; label("Exponential coefficient of female sex on CL (unitless)")                                # Table 17, p. 37: 'CL: Exponent of Female Gender on CL' = -0.0721 (%RSE 20.5)
    cov_wt_vp    <-  0.632;  label("Power exponent of baseline body weight on VP (unitless)")                               # Table 17, p. 37: 'VP: Power of BWT on VP' = 0.632 (%RSE 7.27)

    # Inter-individual variability -- Table 17 (p. 37) reports diagonal
    # omega^2 variances; no IIV estimated on Q ('NE'). Shrinkage per
    # footnote a: ETA CL 15.5%, VC 60.3%, VP 52.3%, KA 83.0%, F1 55.6%.
    etalka         ~ 0.661   # Table 17, p. 37: KA IIV variance = 0.661 (%RSE 42.4; shrinkage 83.0%)
    etalvc         ~ 0.0505  # Table 17, p. 37: VC IIV variance = 0.0505 (%RSE 13.7; shrinkage 60.3%)
    etalcl         ~ 0.0642  # Table 17, p. 37: CL IIV variance = 0.0642 (%RSE 4.18; shrinkage 15.5%)
    etalvp         ~ 0.183   # Table 17, p. 37: VP IIV variance = 0.183 (%RSE 14.7; shrinkage 52.3%)
    etalogitfdepot ~ 0.788   # Table 17, p. 37: F1 IIV variance = 0.788 on logit scale (%RSE 14.4; shrinkage 55.6%)

    # Residual error -- Table 17 (p. 37) reports SIGMA variances in the same
    # column as IIV variances (epsilon shrinkage: 13.3% each). Converted to
    # standard deviations via sqrt() for nlmixr2 prop() / add() conventions.
    propSd <- sqrt(0.0552);  label("Proportional residual error SD (fraction)")                                           # Table 17, p. 37: Proportional Residual Error variance = 0.0552 (%RSE 3.35); SD = 0.235
    addSd  <- sqrt(0.00165); label("Additive residual error SD (ug/mL)")                                                  # Table 17, p. 37: Additive Residual Error variance = 0.00165 (%RSE 50.9); SD = 0.0406 ug/mL
  })

  model({
    # Convert canonical SI ALB (g/L) to source units (g/dL).
    alb_gdL <- ALB * 0.1

    # Individual PK parameters per Table 17 footnote c (p. 37).
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) *
          (WT / 70)^cov_wt_cl *
          (CRCL / 98.66)^cov_crcl_cl *
          (alb_gdL / 4.1)^cov_alb_cl *
          ((SWOL_28JOINT + 1) / (15 + 1))^cov_swol_cl *
          exp(SEXF * cov_sexf_cl + CONMED_NSAID * cov_nsaid_cl)
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc * (AGE / 50)^cov_age_vc
    vp <- exp(lvp + etalvp) * (WT / 70)^cov_wt_vp
    q  <- exp(lq)

    # SC bioavailability bounded in (0, 1) via inverse logit.
    fdepot <- expit(logitfdepot + etalogitfdepot)

    # Micro-constants and 2-compartment ODE system.
    # IV infusions enter central directly; SC injections enter depot with f(depot).
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    f(depot) <- fdepot

    # Serum concentration in mg/L = ug/mL (dose mg / volume L).
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
