FDA_2004_tolterodine_pooled <- function() {
  description <- "Final parent-metabolite population PK model for oral tolterodine and its active 5-hydroxymethyl metabolite (DD 01, 5-HMT) in children aged 5-15 years, fitted to the pooled rich data of Study 044 (immediate-release tablet, 5-10 years) and Study 018 (prolonged-release capsule, 11-15 years); 63 patients (sponsor's final, refined model as summarised in the FDA Clinical Pharmacology and Biopharmaceutics Review of the Detrol / Detrol LA pediatric exclusivity submission, NDA 21-228 / 20-771). First-order absorption, with a lag time for the prolonged-release capsule only, into a single tolterodine compartment; tolterodine is eliminated by a non-DD 01 clearance and by CYP2D6 conversion to DD 01 (zero in poor metabolizers), and DD 01 has its own clearance and volume. All parameters are apparent (oral). Covariates: formulation (IR vs MR, confounded with age), CYP2D6 phenotype, age, age group, Caucasian race, body weight, height, body surface area, alpha-1 acid glycoprotein and concomitant CYP3A4 inhibitor. IIV on ka, tolterodine clearance, DD 01 formation clearance, both volumes and the lag time. The review prints no residual error for this model; the formulation-specific residual errors of the two per-study base models are carried forward."
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Detrol and Detrol LA (tolterodine tartrate), NDA 21-228 / 20-771 (Pfizer),",
    "Pediatric Exclusivity Submission (submitted 2003-10-10): Clinical",
    "Pharmacology and Biopharmaceutics Review (primary reviewer S. R. Ortiz;",
    "pharmacometrics reviewer H. Sun; team leader A. Parekh), Appendix A",
    "Pharmacometrics Review, covariate equations (4)-(10) of the final, refined",
    "model (review p. 60), the model structure figure (p. 56) and the Study 018",
    "and Study 044 base-model tables (pp. 57 and 59). Signed 2004-04-12.",
    "Drugs@FDA application NDA021228 ORIG-1 (decision date 2000-12-22).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/tolterodine_DetrolLA_ClinPharmRev-21228s006.pdf",
    sep = " "
  )
  vignette <- "FDA_2004_tolterodine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- "depot"

  compartmentData <- list(
    depot = list(
      analyte = "tolterodine",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "tolterodine",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    central_5hmt = list(
      analyte = "5-hydroxymethyl tolterodine (DD 01)",
      units = "mg tolterodine-equivalents",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    FORM_TOLTERODINE_IR = list(
      description = "Formulation: 1 = immediate-release tablet (twice daily), 0 = prolonged-release (MR) capsule (once daily)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (prolonged-release capsule)",
      notes = "Enters ka as (1 + 3.03 * IR), CL as (1 - 0.627 * (IR - 0.52)), DD 01 CL as (1 - 0.228 * (IR - 0.52)) and V as (1 - 1.16 * (IR - 0.52)); its complement PR = 1 - IR switches the lag time on (equations 4, 5, 7, 8, 10, review p. 60). In the pooled data every IR patient was 5-10 years old and every MR patient 11-15 years old, so the IR terms also carry age.",
      source_name = "IR (PR = 1 - IR)"
    ),
    CYP2D6_PM = list(
      description = "CYP2D6 poor metabolizer (1 = PM, 0 = extensive metabolizer)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (extensive metabolizer)",
      notes = "The review's EM indicator is 1 - CYP2D6_PM (phenotype classes EM and PM only; 58 of 63 pooled patients EM). EM enters ka as (1 + 0.615 * (EM - 0.92)) and multiplies the DD 01 formation clearance, which is therefore zero in poor metabolizers (equations 4 and 6, review p. 60).",
      source_name = "EM"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect (AGE/10)^-0.353 on ka (equation 4, review p. 60). Also defines the age-group indicator AGEC used on V (see the model body and the article).",
      source_name = "AGE"
    ),
    RACE_WHITE = list(
      description = "Caucasian race (1 = Caucasian, 0 = other)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Caucasian: Black or other)",
      notes = "Linear effects centred on the pooled Caucasian fraction 0.905 on ka, DD 01 formation clearance, DD 01 clearance and V (equations 4, 6, 7, 8, review p. 60).",
      source_name = "RACC"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect (WT/43.7)^0.975 on tolterodine clearance (equation 5, review p. 60); 43.7 kg is the pooled mean weight.",
      source_name = "WTKG"
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effects (HT/141)^1.54 on DD 01 formation clearance and (HT/141)^2.05 on DD 01 clearance (equations 6 and 7, review p. 60); 141 cm is the pooled mean height.",
      source_name = "HTCM"
    ),
    BSA = list(
      description = "Body surface area (Gehan and George)",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect (BSA/1.30)^1.67 on DD 01 volume (equation 9, review p. 60); 1.30 m^2 is the pooled mean.",
      source_name = "BSA"
    ),
    AAG = list(
      description = "Serum alpha-1 acid glycoprotein",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effects (AGP/0.848)^b on DD 01 formation clearance (b = -1.60), DD 01 clearance (-1.23), tolterodine volume (-1.61) and DD 01 volume (-1.53) (equations 6-9, review p. 60). The review's demographic tables label AGP 'mg/dL' with values 0.4-1.5 (mean 0.85), which is the normal adult range of AGP in g/L (about 50-120 mg/dL); the column is read as g/L.",
      source_name = "AGP"
    ),
    CONMED_CYP3A4_INH = list(
      description = "Concomitant CYP3A4 inhibitor (1 = yes)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no CYP3A4 inhibitor)",
      notes = "Multiplies tolterodine clearance by (1 - 0.858) = 0.142 (equation 5, review p. 60). 3 of 63 pooled patients (2 in Study 018, 1 in Study 044).",
      source_name = "DEC3"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Sex (1 = female)",
      units = "(binary)",
      type = "binary",
      notes = "Named among the influential covariates in the review's summary (p. 2) but absent from the final covariate equations (p. 60)."
    ),
    CRCL = list(
      description = "Creatinine clearance (Schwartz)",
      units = "mL/min",
      type = "continuous",
      notes = "Explored (review p. 55); not in the final equations."
    ),
    CONMED_CYP2D6_INH = list(
      description = "Concomitant CYP2D6 inhibitor (1 = yes)",
      units = "(binary)",
      type = "binary",
      notes = "Recorded as DEC2 in the demographic tables (4 Study 018 patients); not in the final equations."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 63L,
    n_studies = 2L,
    age_range = "5.0-14.7 years",
    weight_range = "17-125.3 kg (pooled mean 43.7)",
    sex_female_pct = round(31 / 63 * 100, 1),
    race_ethnicity = "Caucasian 90.5%, Black 7.9%, Other 1.6%",
    disease_state = "Children with urinary urgency and frequency and/or urge incontinence (overactive bladder)",
    dose_range = "Tolterodine tartrate 0.5, 1 or 2 mg twice daily as the immediate-release tablet (Study 044, 5-10 years) or 2 or 4 mg once daily as the prolonged-release capsule (Study 018, 11-15 years)",
    regions = "Not stated in the review",
    cyp2d6_phenotype = "58 extensive, 5 poor metabolizers",
    notes = "Pooled Study 018 (n = 30) and Study 044 (n = 33) rich PK data. The centring values of the covariate equations (IR 0.52, EM 0.92, Caucasian 0.905, WT 43.7 kg, HT 141 cm, AGP 0.848, BSA 1.30 m^2) are the pooled means of these 63 patients. NONMEM; fitted by the sponsor. A later sponsor refit that added the sparse phase 3 data (Studies 008 and 020) is described in the review without estimates."
  )

  paper_specific_parameters <- c("ratio_cl_met_cl_5hmt", "cov_agec_vc")

  ini({
    lka <- log(0.0473)
    label("Absorption rate constant ka for an MR, reference-covariate patient (1/h)") # Eq. (4) p. 60: Ka = 0.0473 * ...
    lcl <- log(17.9)
    label("Tolterodine clearance other than DD 01 formation at the reference covariates (L/h)") # Eq. (5) p. 60: CL_TTD = 17.9 * ...
    lcl_met <- log(15.4)
    label("DD 01 formation clearance factor; formation CL = 15.4 x 2.10 in an EM at the reference covariates (L/h)") # Eq. (6) p. 60: CL_TTD->DD01 = 15.4 * 2.10 * EM * ...
    ratio_cl_met_cl_5hmt <- fixed(2.10)
    label("Clearance ratio multiplying the DD 01 formation clearance factor (unitless)") # Eq. (6) p. 60: factor 2.10; base-model tables (pp. 57, 59) 'Clearance ratio: CL23/CL30 2.10 FIXED'
    lcl_5hmt <- log(67.8)
    label("DD 01 elimination clearance at the reference covariates (L/h)") # Eq. (7) p. 60: CL_DD01 = 67.8 * ...
    lvc <- log(46.7)
    label("Tolterodine volume of distribution at the reference covariates (L)") # Eq. (8) p. 60: V_TTD = 46.7 * ...
    lvc_5hmt <- log(25.5)
    label("DD 01 volume of distribution at the reference covariates (L)") # Eq. (9) p. 60: V_DD01 = 25.5 * ...
    ltlag <- log(0.715)
    label("Absorption lag time for the MR capsule (h)") # Eq. (10) p. 60: Tlag = 0.715 * PR

    cov_form_tolterodine_ir_ka <- 3.03
    label("Fractional increase in ka for the IR tablet (unitless)") # Eq. (4) p. 60: (1 + 3.03 * IR)
    cov_cyp2d6_em_ka <- 0.615
    label("Linear effect of CYP2D6 EM, centred at 0.92, on ka (unitless)") # Eq. (4) p. 60: (1 + 0.615 * (EM - 0.92))
    cov_age_ka <- -0.353
    label("Power exponent of (AGE/10) on ka (unitless)") # Eq. (4) p. 60: (AGE/10)^-0.353
    cov_race_white_ka <- -0.299
    label("Linear effect of Caucasian race, centred at 0.905, on ka (unitless)") # Eq. (4) p. 60: (1 - 0.299 * (RACC - 0.905))

    cov_wt_cl <- 0.975
    label("Power exponent of (WT/43.7) on tolterodine clearance (unitless)") # Eq. (5) p. 60: (WTKG/43.7)^0.975
    cov_form_tolterodine_ir_cl <- -0.627
    label("Linear effect of the IR tablet, centred at 0.52, on tolterodine clearance (unitless)") # Eq. (5) p. 60: (1 - 0.627 * (IR - 0.52))
    cov_conmed_cyp3a4_inh_cl <- -0.858
    label("Fractional change in tolterodine clearance with a CYP3A4 inhibitor (unitless)") # Eq. (5) p. 60: (1 - 0.858 * DEC3)

    cov_aag_cl_met <- -1.60
    label("Power exponent of (AAG/0.848) on DD 01 formation clearance (unitless)") # Eq. (6) p. 60: (AGP/0.848)^-1.60
    cov_ht_cl_met <- 1.54
    label("Power exponent of (HT/141) on DD 01 formation clearance (unitless)") # Eq. (6) p. 60: (HTCM/141)^1.54
    cov_race_white_cl_met <- 0.770
    label("Linear effect of Caucasian race, centred at 0.905, on DD 01 formation clearance (unitless)") # Eq. (6) p. 60: (1 + 0.770 * (RACC - 0.905))

    cov_ht_cl_5hmt <- 2.05
    label("Power exponent of (HT/141) on DD 01 clearance (unitless)") # Eq. (7) p. 60: (HTCM/141)^2.05
    cov_aag_cl_5hmt <- -1.23
    label("Power exponent of (AAG/0.848) on DD 01 clearance (unitless)") # Eq. (7) p. 60: (AGP/0.848)^-1.23
    cov_form_tolterodine_ir_cl_5hmt <- -0.228
    label("Linear effect of the IR tablet, centred at 0.52, on DD 01 clearance (unitless)") # Eq. (7) p. 60: (1 - 0.228 * (IR - 0.52))
    cov_race_white_cl_5hmt <- 0.538
    label("Linear effect of Caucasian race, centred at 0.905, on DD 01 clearance (unitless)") # Eq. (7) p. 60: (1 + 0.538 * (RACC - 0.905))

    cov_form_tolterodine_ir_vc <- -1.16
    label("Linear effect of the IR tablet, centred at 0.52, on tolterodine volume (unitless)") # Eq. (8) p. 60: (1 - 1.16 * (IR - 0.52))
    cov_agec_vc <- 0.758
    label("Linear effect of the 5-10-year age group, centred at 0.52, on tolterodine volume (unitless)") # Eq. (8) p. 60: (1 + 0.758 * (AGEC - 0.52))
    cov_aag_vc <- -1.61
    label("Power exponent of (AAG/0.848) on tolterodine volume (unitless)") # Eq. (8) p. 60: (AGP/0.848)^-1.61
    cov_race_white_vc <- -1.28
    label("Linear effect of Caucasian race, centred at 0.905, on tolterodine volume (unitless)") # Eq. (8) p. 60: (1 - 1.28 * (RACC - 0.905))

    cov_aag_vc_5hmt <- -1.53
    label("Power exponent of (AAG/0.848) on DD 01 volume (unitless)") # Eq. (9) p. 60: (AGP/0.848)^-1.53
    cov_bsa_vc_5hmt <- 1.67
    label("Power exponent of (BSA/1.30) on DD 01 volume (unitless)") # Eq. (9) p. 60: (BSA/1.30)^1.67

    # IIV printed as e^N(0, omega^2) in each equation; the second argument
    # is read as the variance. DD 01 clearance (equation 7) has no eta.
    etalka ~ 0.0983 # Eq. (4) p. 60: e^N(0, 0.0983)
    etalcl ~ 1.50 # Eq. (5) p. 60: e^N(0, 1.50)
    etalcl_met ~ 0.624 # Eq. (6) p. 60: e^N(0, 0.624)
    etalvc ~ 4.66 # Eq. (8) p. 60: e^N(0, 4.66)
    etalvc_5hmt ~ 1.79 # Eq. (9) p. 60: e^N(0, 1.79)
    etaltlag ~ 0.127 # Eq. (10) p. 60: e^N(0, 0.127)

    # Not printed for the final model: carried forward from the per-study
    # base models, IR values from Study 044 and MR values from Study 018.
    propSd_Cc_ir <- 0.385
    label("Proportional residual error SD for tolterodine, IR tablet (fraction)") # Study 044 base table (p. 59): residual variability of TTD 38.5 %CV (carried forward)
    propSd_Cc_sr <- 0.324
    label("Proportional residual error SD for tolterodine, MR capsule (fraction)") # Study 018 base table (p. 57): residual variability of TTD 32.4 %CV (carried forward)
    propSd_5hmt_ir <- 0.373
    label("Proportional residual error SD for DD 01, IR tablet (fraction)") # Study 044 base table (p. 59): residual variability of DD 01 37.3 %CV (carried forward)
    propSd_5hmt_sr <- 0.170
    label("Proportional residual error SD for DD 01, MR capsule (fraction)") # Study 018 base table (p. 57): residual variability of DD 01 17.0 %CV (carried forward)
  })
  model({
    ir <- FORM_TOLTERODINE_IR
    em <- 1 - CYP2D6_PM
    # Age-group indicator AGEC (not defined in the review): 1 for the
    # 5-10-year-olds of Study 044. Its centring value 0.52 equals the pooled
    # fraction 33/63 of Study 044 patients, whose ages (5.0-10.2 years) and
    # those of Study 018 (10.9-14.7 years) are split by a 10.5-year cut.
    agec <- 1 * (AGE < 10.5)

    ka <- exp(lka + etalka) * (1 + cov_form_tolterodine_ir_ka * ir) *
      (1 + cov_cyp2d6_em_ka * (em - 0.92)) * (AGE / 10)^cov_age_ka *
      (1 + cov_race_white_ka * (RACE_WHITE - 0.905))
    cl <- exp(lcl + etalcl) * (WT / 43.7)^cov_wt_cl *
      (1 + cov_form_tolterodine_ir_cl * (ir - 0.52)) *
      (1 + cov_conmed_cyp3a4_inh_cl * CONMED_CYP3A4_INH)
    cl_met <- exp(lcl_met + etalcl_met) * ratio_cl_met_cl_5hmt * em *
      (AAG / 0.848)^cov_aag_cl_met * (HT / 141)^cov_ht_cl_met *
      (1 + cov_race_white_cl_met * (RACE_WHITE - 0.905))
    cl_5hmt <- exp(lcl_5hmt) * (HT / 141)^cov_ht_cl_5hmt *
      (AAG / 0.848)^cov_aag_cl_5hmt *
      (1 + cov_form_tolterodine_ir_cl_5hmt * (ir - 0.52)) *
      (1 + cov_race_white_cl_5hmt * (RACE_WHITE - 0.905))
    vc <- exp(lvc + etalvc) * (1 + cov_form_tolterodine_ir_vc * (ir - 0.52)) *
      (1 + cov_agec_vc * (agec - 0.52)) * (AAG / 0.848)^cov_aag_vc *
      (1 + cov_race_white_vc * (RACE_WHITE - 0.905))
    vc_5hmt <- exp(lvc_5hmt + etalvc_5hmt) * (AAG / 0.848)^cov_aag_vc_5hmt *
      (BSA / 1.30)^cov_bsa_vc_5hmt
    tlag <- exp(ltlag + etaltlag) * (1 - ir)

    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - (cl + cl_met) / vc * central
    d / dt(central_5hmt) <- cl_met / vc * central - cl_5hmt / vc_5hmt * central_5hmt
    alag(depot) <- tlag

    # mg / L x 1000 = ng/mL; DD 01 in tolterodine mass equivalents
    Cc <- 1000 * central / vc
    Cc_5hmt <- 1000 * central_5hmt / vc_5hmt

    propSd <- propSd_Cc_ir * ir + propSd_Cc_sr * (1 - ir)
    propSd_5hmt <- propSd_5hmt_ir * ir + propSd_5hmt_sr * (1 - ir)
    Cc ~ prop(propSd)
    Cc_5hmt ~ prop(propSd_5hmt)
  })
}
