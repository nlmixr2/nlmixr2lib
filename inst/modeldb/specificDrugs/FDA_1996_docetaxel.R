FDA_1996_docetaxel <- function() {
  description <- "Three-compartment population PK model for intravenous docetaxel (1-h infusion) in adults with solid tumours, first treatment cycle (sponsor model No. 5, NONMEM run 43, 547 patients: 26 Phase I and 521 Phase II), fitted by the sponsor (Bruno and Sheiner, Rhone-Poulenc Rorer report IBP/Biodyn 1835) and reviewed by the FDA (NDA 20-449, 1996). Clearance is body-surface-area proportional with a linear regression on alpha-1 acid glycoprotein, age and albumin, and is reduced by 33.4% in patients with combined transaminase and alkaline phosphatase elevation (HEP12). Parameterised with the central volume and the four inter-compartmental rate constants (PREDPP ADVAN5); exponential IIV on CL, V1, K21, K13 and K31 (diagonal) and a proportional residual error."
  reference <- paste(
    "US Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Clinical Pharmacology and Biopharmaceutics Review, NDA 20-449",
    "(docetaxel, Taxotere for Injection Concentrate), submission ORIG-1,",
    "approval date 1996-05-14; pharmacokinetic review by L.C. Kaus and",
    "P.N. Zannikos (population PK section, reviewer pages 59-67, and the",
    "sponsor report IBP/Biodyn 1835 tables reprinted on reviewer pages 72-81).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/pre96/020449Orig1s000rev.pdf.",
    "Sponsor analysis: Bruno R, Sheiner LB. Population pharmacokinetics of",
    "docetaxel (RP 56976, Taxotere): analysis of data from Phase II studies,",
    "first cycle of treatment. Rhone-Poulenc Rorer report IBP/Biodyn No. 1835,",
    "11 July 1994. The model building and validation were later published",
    "as Bruno R, et al. A population pharmacokinetic model for docetaxel",
    "(Taxotere): model building and validation. J Pharmacokinet Biopharm.",
    "1996;24:153. doi:10.1007/BF02353487 (not consulted; all values here",
    "are from the FDA review).",
    sep = " "
  )
  vignette <- "FDA_1996_docetaxel"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(analyte = "docetaxel", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "docetaxel", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "docetaxel", units = "mg", specimen = "tissue", verified = TRUE)
  )
  dosing <- "central"

  covariateData <- list(
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Clearance is directly proportional to BSA (no exponent, no reference value): CL = BSA * (theta1 + theta7*AAG + theta8*AGE + theta9*ALB) * (1 - theta14*HEP12), so theta1 is a clearance per m^2. Cohort mean 1.78 m^2 (n = 547; reviewer page 13 of the 1995 Biopharmaceutics review); 5th-95th percentiles 1.47-2.16 m^2 (sponsor Table 13). BSA formula not stated.",
      source_name = "BSA"
    ),
    AAG = list(
      description = "Plasma alpha-1 acid glycoprotein concentration",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the clearance regression LINEARLY and UNCENTRED (theta7 = -3.55 L/h/m^2 per g/L). Cohort mean 1.46 g/L (n = 547; the simulated-profile legend prints 'g/dl', a slip for g/L: the 5th-95th percentiles in sponsor Table 13 are 0.8-2.6 g/L). Baseline (first-cycle) value.",
      source_name = "AAG"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the clearance regression LINEARLY and UNCENTRED (theta8 = -0.095 L/h/m^2 per year). Cohort mean 56 years; 5th-95th percentiles 39-71 years (sponsor Table 13).",
      source_name = "AGE"
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the clearance regression LINEARLY and UNCENTRED in g/L (theta9 = 0.225 L/h/m^2 per g/L). Cohort mean 40.1 g/L (printed 'g/dl' in the simulated-profile legend, a slip); 5th-95th percentiles 31-48 g/L (sponsor Table 13). The review's remark 'ALB was normalized' is not explained further; the predicted clearances of sponsor Table 13 (18.6 and 22.4 L/h/m^2 at 31 and 48 g/L, slope 0.224 per g/L) confirm the raw g/L value enters the regression.",
      source_name = "ALB"
    ),
    HEPIMP = list(
      description = "Hepatic impairment indicator HEP12: 1 = (SGOT > 60 IU/L or SGPT > 60 IU/L) AND alkaline phosphatase > 300 IU/L at baseline; 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Source HEP12 is the interaction of HEP1 (SGOT > 60 or SGPT > 60 IU/L) and HEP2 (ALKPH > 300 IU/L). Multiplicative (1 - 0.334 * HEP12) on clearance. Only 18 of 547 patients (3.3%) had HEP12 = 1. In the May 1995 re-analysis with enzymes normalised to the upper limit of normal (SGOT/SGPT > 1.5 x ULN and ALKPH > 2.5 x ULN) 23 of 535 patients were flagged and the decrease was 26.8%; that re-fit printed only the clearance coefficients and is not packaged.",
      source_name = "HEP12"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 547L,
    age_range = "5th-95th percentiles 39-71 years (index set 39-71, validation set 37-71)",
    age_mean = "56 years",
    weight_range = "5th-95th percentiles 48-95 kg (index set), 49-95 kg (validation set)",
    bsa_mean = "1.78 m^2",
    sex_female_pct = 53.7,
    race_ethnicity = "not recorded in the European studies (race missing for 305 of 547); among those recorded, predominantly Caucasian (index set 79/14/5/2 and validation set 121/9/9/3 Caucasian/Hispanic/Black/Oriental)",
    disease_state = "Adults with advanced solid tumours (breast cancer, non-small cell lung cancer and other tumour types) in two pivotal Phase I studies and the Phase II programme (the 577-patient PK/PD extension of the same database drew on 22 Phase II studies)",
    dose_range = "Docetaxel 75-100 mg/m^2 (Phase II; most patients 100 mg/m^2) or 70-115 mg/m^2 (Phase I) as a 1-h intravenous infusion every 3 weeks; first cycle only",
    regions = "Europe and North America",
    notes = "Index set of 280 patients (26 data-rich Phase I + 254 Phase II; sponsor Table 4) and validation set of 267 Phase II patients (sponsor Table 9), combined for the final model No. 5. Phase II sampling was sparse (2-4 samples per patient, D-optimal windows). Mean covariates of the 547 patients (used by the sponsor for the 'mean patient'): BSA 1.78 m^2, AGE 56 years, AAG 1.46 g/L, ALB 40.1 g/L. 253 men / 294 women (114/166 index + 139/128 validation). HEP12 = 1 in 18 patients."
  )

  ini({
    # Sponsor model No. 5 (run 43), final estimates on 547 patients:
    # sponsor report IBP/Biodyn 1835 Table 12 'Parameter estimates of
    # alternative final models', column 'N 5 whole set run 43' (review
    # PDF page 693, reviewer page 80), reprinted as Table 9 'Final' on
    # reviewer page 64 (PDF page 677). Clearance regression (reviewer
    # page 63-64): CL = BSA * (theta1 + theta7*AAG + theta8*AGE +
    # theta9*ALB) * (1 - theta14*HEP12).
    lcl <- log(22.1)
    label("Clearance intercept per m^2 body surface area at AAG = AGE = ALB = 0, theta1 (L/h/m^2)") # Table 12 run 43: theta1 = 22.1 (CV 26.9%)
    cov_aag_cl <- -3.55
    label("Linear AAG coefficient in the per-m^2 clearance regression, theta7 (L/h/m^2/(g/L))") # Table 12 run 43: theta7 = -3.55 (CV 30.4%)
    cov_age_cl <- -0.095
    label("Linear age coefficient in the per-m^2 clearance regression, theta8 (L/h/m^2/year)") # Table 12 run 43: theta8 = -0.095 (CV 49.4%)
    cov_alb_cl <- 0.225
    label("Linear albumin coefficient in the per-m^2 clearance regression, theta9 (L/h/m^2/(g/L))") # Table 12 run 43: theta9 = 0.225 (CV 44.9%)
    cov_hepimp_cl <- 0.334
    label("Fractional decrease in clearance when HEP12 = 1, theta14 (fraction)") # Table 12 run 43: theta14 = 0.334 (CV 16.1%)

    lvc <- log(8.31)
    label("Central volume of distribution, V1 (L)") # Table 12 run 43: V1 = 8.31 (CV 8.8%)
    lk12 <- log(1.07)
    label("Central-to-peripheral1 rate constant, K12 (1/h)") # Table 12 run 43: K12 = 1.07 (CV 21.8%)
    lk21 <- log(1.74)
    label("Peripheral1-to-central rate constant, K21 (1/h)") # Table 12 run 43: K21 = 1.74 (CV 8.5%)
    lk13 <- log(1.28)
    label("Central-to-peripheral2 rate constant, K13 (1/h)") # Table 12 run 43: K13 = 1.28 (CV 8.9%)
    lk31 <- log(0.0787)
    label("Peripheral2-to-central rate constant, K31 (1/h)") # Table 12 run 43: K31 = 0.0787 (CV 6.4%)

    # DIAG(5) Omega (reviewer page 62). Reported as omega in % (constant-CV
    # model, CL_j = CL_typ * exp(eta), reviewer page 60); variance =
    # (omega%/100)^2. No IIV on K12.
    etalcl ~ 0.112225 # Table 12 run 43: omega_CL = 33.5% (0.335^2)
    etalvc ~ 0.314721 # Table 12 run 43: omega_V1 = 56.1% (0.561^2)
    etalk21 ~ 1.7161 # Table 12 run 43: omega_K21 = 131% (1.31^2)
    etalk13 ~ 0.227529 # Table 12 run 43: omega_K13 = 47.7% (0.477^2)
    etalk31 ~ 0.021609 # Table 12 run 43: omega_K31 = 14.7% (0.147^2)

    propSd <- 0.205
    label("Proportional residual error (fraction)") # Table 12 run 43: sigma1 = 20.5% (CV 22.4%)
  })

  model({
    # Clearance regression, reviewer page 63 (model No. 5).
    cl <- BSA *
      (exp(lcl) + cov_aag_cl * AAG + cov_age_cl * AGE + cov_alb_cl * ALB) *
      (1 - cov_hepimp_cl * HEPIMP) *
      exp(etalcl)
    vc <- exp(lvc + etalvc)
    k12 <- exp(lk12)
    k21 <- exp(lk21 + etalk21)
    k13 <- exp(lk13 + etalk13)
    k31 <- exp(lk31 + etalk31)

    # ADVAN5 TRANS1: elimination constant K14 = CL / V1 (reviewer page 60).
    kel <- cl / vc

    d / dt(central) <- -kel * central - k12 * central + k21 * peripheral1 - k13 * central + k31 * peripheral2
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1
    d / dt(peripheral2) <- k13 * central - k31 * peripheral2

    # mg / L = ug/mL
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
