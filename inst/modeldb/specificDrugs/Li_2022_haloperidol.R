Li_2022_haloperidol <- function() {
  description <- paste(
    "One-compartment population PK model for intravenous haloperidol in",
    "critically ill adults with ICU delirium (Li 2022). Intravenous bolus",
    "dosing; clearance depends on C-reactive protein through a power",
    "function centred on 131 mg/L (exponent -0.23), with IIV on clearance",
    "only and an additive residual error on log-transformed concentrations."
  )
  reference <- paste(
    "Li L, Sassen SDT, van der Jagt M, Endeman H, Koch BCP, Hunfeld NGM,",
    "Vasarhelyi B, Karvaly GB.",
    "Pharmacokinetics of Haloperidol in Critically Ill Patients: Is There",
    "an Association with Inflammation?",
    "Pharmaceutics. 2022;14(3):549. doi:10.3390/pharmaceutics14030549."
  )
  vignette <- "Li_2022_haloperidol"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ug/L"
  )
  dosing <- "central"

  covariateData <- list(
    CRP = list(
      description = "C-reactive protein (standard assay, Cobas 8000 routine chemistry)",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying (one value per data record in the NONMEM data set).",
        "Enters clearance as (CRP / 131)^cov_crp_cl. The centring value",
        "131 mg/L is the one coded in Supplementary File B ($PK",
        "COV = (CRP/131)**THETA(4)); the Methods describe it as the median",
        "CRP, and it differs from the admission median of 171 mg/L in",
        "Table 1. The control stream sets the CRP factor to 1 when CRP is",
        "missing (coded -99); supply CRP = 131 mg/L for such records to",
        "reproduce that."
      ),
      source_name = "CRP"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened in stepwise covariate modelling; not retained (Results 3.2)."
    ),
    SEXF = list(
      description = "Sex (1 = female)",
      units = "(binary)",
      type = "binary",
      notes = "Screened as GENDER; not retained (Results 3.2)."
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      notes = "Screened as LEN (length); not retained (Results 3.2)."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened; not retained (Results 3.2)."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened; not retained (Results 3.2)."
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      notes = "Screened; not retained (Results 3.2)."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      notes = "Screened as CREATIN; not retained (Results 3.2)."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Screened; not retained (Results 3.2)."
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Screened as BILIRUB; not retained (Results 3.2)."
    )
  )

  compartmentData <- list(
    central = list(analyte = "haloperidol", units = "mg", specimen = "serum", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 22,
    n_studies = 1,
    n_observations = 139,
    age_range = "48-77 years",
    age_median = "67 years",
    weight_range = "52-137 kg",
    weight_median = "80 kg",
    sex_female_pct = 45.5,
    race_ethnicity = c(Caucasian = 100),
    disease_state = paste(
      "Critically ill adults with ICU delirium (admission reasons: surgery",
      "32%, sepsis 14%, respiratory failure 14%, vascular aneurysm 9%);",
      "admission CRP median 171 mg/L (range 4.1-368); CYP2D6 EM/IM/PM",
      "54/32/14%; CYP3A4 EM/IM 82/18%."
    ),
    dose_range = paste(
      "Intravenous bolus 0.5-2 mg every 8 h (routine 1 mg q8h; 0.5 mg for",
      "patients aged >= 80 years; 2 mg with agitation); total daily dose",
      "1.5-6 mg."
    ),
    regions = "The Netherlands (Erasmus University Medical Centre ICU, Rotterdam)",
    notes = paste(
      "Demographics from Li 2022 Table 1. Single-centre study,",
      "October 2014 - April 2017. 145 samples collected, 6 censored for",
      "sampling during infusion, 139 analysed. LC-MS/MS assay, LLOQ",
      "0.5 ug/L, ULOQ 20 ug/L. NONMEM 7.4 FOCE-I on log-transformed",
      "concentrations; 1000-sample bootstrap."
    )
  )

  ini({
    lcl <- log(51.7); label("Clearance at CRP = 131 mg/L (L/h)") # Table 2 final model CL = 51.7 L/h (RSE 12%)
    lvc <- log(1490); label("Volume of distribution (L)") # Table 2 final model Vd = 1490 L (RSE 31%)

    cov_crp_cl <- -0.23; label("Power exponent of (CRP / 131 mg/L) on clearance (unitless)") # Table 2 final model CRP = -0.23 (RSE 50%); Supplementary File B THETA(4)

    # Table 2 final model IIV-CL 29.9% (RSE 27%, shrinkage 24%); the paper
    # does not define the percentage, so it is read as a CV of a log-normal eta.
    etalcl ~ log(1 + 0.299^2)

    expSd <- 0.461; label("Additive residual SD on log-transformed concentrations (unitless)") # Table 2 final model residual variability = 0.461 (RSE 9%); THETA(1) in Supplementary File B, $SIGMA 1 FIX
  })

  model({
    cl <- exp(lcl + etalcl) * (CRP / 131)^cov_crp_cl
    vc <- exp(lvc)
    kel <- cl / vc

    d/dt(central) <- -kel * central

    # Dose in mg and volume in L give mg/L; x 1000 gives ug/L (S1 = V/1000
    # in Supplementary File B).
    Cc <- central / vc * 1000
    Cc ~ lnorm(expSd)
  })
}
