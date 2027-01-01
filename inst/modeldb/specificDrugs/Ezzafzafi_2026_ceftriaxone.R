Ezzafzafi_2026_ceftriaxone <- function() {
  description <- "One-compartment population PK model for unbound (free) intravenous ceftriaxone in hospitalised adults with decompensated liver cirrhosis (TACTILE study), with first-order elimination and MDRD-estimated glomerular filtration rate as a power covariate on clearance (centred on 68 mL/min/1.73 m^2). Fitted in NONMEM 7.4.1 directly to unbound plasma concentrations measured by ultrafiltration LC-MS/MS against the total administered dose, so CL and V are apparent unbound-drug parameters. Typical unbound clearance (4.3 L/h) is lower than in non-cirrhotic hospitalised patients (7.2 L/h) at the same renal function. Ezzafzafi 2026, n = 19 patients, 77 unbound concentrations after ceftriaxone 2 g by 30-min infusion."
  reference <- "Ezzafzafi S, van Hest RM, Mulder MB, de Winter BCM, Bernts LHP, Drenth JPH, Mathot RAA, Maan R, Lantinga MA. Increased Ceftriaxone Exposure in Hospitalized Patients with Decompensated Cirrhosis (TACTILE Study). Clin Pharmacol Ther. 2026. doi:10.1002/cpt.70607. PMID 43200221; PMC13877847."
  vignette <- "Ezzafzafi_2026_ceftriaxone"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    CRCL = list(
      description = "Estimated glomerular filtration rate by the Modification of Diet in Renal Disease (MDRD) equation, BSA-normalised",
      units = "mL/min/1.73m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "MDRD eGFR (source label 'MDRD'). Modelled as time-varying in the source analysis (Methods, 'Measures for renal function were modeled as time-varying covariates'). Enters clearance as the power term (CRCL / 68)^0.745 (Table 2 footnote and Eq. 1). The 68 mL/min/1.73 m^2 reference is NOT the TACTILE cohort median (MDRD median 81, range 23-184, Table 1): it is the MDRD equivalent of the CKD-EPI 2009 reference of 72 used by the comparator non-cirrhosis model (van den Broek 2023), chosen so that the typical CL of the two populations can be compared directly. Among MDRD, CKD-EPI 2009 and 2021, and normalised Cockcroft-Gault clearance, MDRD gave the largest drop in OFV and IIV and was the only covariate retained after backward elimination.",
      source_name = "MDRD"
    )
  )

  covariatesDataExcluded <- list(
    TBILI = list(
      description = "Baseline serum total bilirubin",
      units = "umol/L (converted to mmol/L for the source analysis)",
      type = "continuous",
      notes = "Significant on unbound CL in the univariate screen but not retained after backward elimination (Results). Cohort median 51 umol/L (range 5-559, Table 1)."
    ),
    MELD = list(
      description = "Model for End-Stage Liver Disease score",
      units = "(score)",
      type = "continuous",
      notes = "Significant on unbound CL in the univariate screen but not retained after backward elimination (Results). Cohort median 17 (range 11-25, Table 1). Child-Pugh class, MELD-Na, MELD 3.0, reMELD-Na, albumin, TIPS, ICU admission, drained ascites volume and the remaining screened covariates (Methods) were not significant."
    )
  )

  compartmentData <- list(
    central = list(analyte = "ceftriaxone", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 19L,
    n_studies = 1L,
    n_observations = 77L,
    age_range = "30-77 years (median 62)",
    weight_range = "44-146 kg (median 80.5)",
    sex_female_pct = 37,
    disease_state = "Hospitalised adults with established liver cirrhosis and portal hypertension (decompensated cirrhosis) requiring diagnostic and/or therapeutic paracentesis. Child-Pugh B 7 (37%), C 12 (63%); MELD median 17 (11-25); MELD-Na median 18 (11-27). Etiology: alcohol-related 53%, MASLD 21%, genetic 11%, cholestatic, cryptogenic and Budd-Chiari 5% each. TIPS present in 8 (42%); ICU admission 3 (16%). Albumin median 24 g/L (13-36); bilirubin median 51 umol/L (5-559). Indications: treatment of SBP or other infection (10), prophylaxis before TIPS (6), acute variceal bleeding (3).",
    renal_function = "eGFR CKD-EPI 2009 median 84 mL/min/1.73 m^2 (range 22-139); MDRD median 81 (23-184); plasma creatinine median 82 umol/L (36-189) (Table 1).",
    dose_range = "Ceftriaxone 2 g once daily by 30-minute intravenous infusion; 89 administrations recorded (1-10 doses per patient, Table S1).",
    regions = "The Netherlands (Amsterdam UMC and Erasmus MC Rotterdam), July 2023 - April 2025",
    notes = "Prospective observational multicentre study (NCT05960006). Opportunistic sampling of waste material from routine blood draws from the first dose until at least 48 h after the last dose. Unbound concentrations measured by ultrafiltration LC-MS/MS (LLOQ 0.1 mg/L); 80 samples from 20 patients, of which one patient (3 samples, post liver-kidney transplant) was excluded; the 2 samples below LLOQ were included in the refit by the M5 method (LLOQ/2), giving 77 concentrations from 19 patients. The analysis was run on the molar scale (mmol/L, molar mass 554.58 g/mol); because the model is linear the same CL and V apply with dose in mg and concentration in mg/L."
  )

  ini({
    # Final model: Ezzafzafi 2026 Table 2 'Final' column, with the more
    # precise values printed in the Table 2 footnote:
    #   CFXuCL = 4.27 * (MDRD/68)^0.745 * exp(eta), var(eta) = 0.078
    #   CFXuV  = 64.7 * exp(eta),                   var(eta) = 0.079
    lcl <- log(4.27)
    label("Unbound ceftriaxone clearance at MDRD eGFR 68 mL/min/1.73 m^2 (L/h)")
    # Table 2 footnote: 4.27; Table 2 'Final' 4.3 L/h (RSE 9.1%); bootstrap 4.2 (3.5-5.0)

    lvc <- log(64.7)
    label("Unbound ceftriaxone volume of distribution (L)")
    # Table 2 footnote: 64.7; Table 2 'Final' 64.7 L (RSE 18.9%); bootstrap 64.1 (45.5-98.6)

    cov_crcl_cl <- 0.745
    label("Power exponent of MDRD eGFR on unbound CL (unitless)")
    # Table 2 footnote: exponent 0.745; Table 2 'Final' 'eGFR (MDRD) on CFXu CL' 0.7 (RSE 20.5%); bootstrap 0.7 (0.5-1.2)

    # IIV: variances printed in the Table 2 footnote. They agree with the
    # Table 2 CV% via CV = sqrt(exp(omega^2) - 1): 0.078 -> 28.5%, 0.079 -> 28.6%.
    # The final model carries no CL-V correlation (Table 2 'Final' row is '-').
    etalcl ~ 0.078 # Table 2 footnote: variance 0.078; Table 2 'Final' IIV CL 28.5% (RSE 29.1%); shrinkage 14%
    etalvc ~ 0.079 # Table 2 footnote: variance 0.079; Table 2 'Final' IIV V 28.6% (RSE 28.3%); shrinkage 38%

    propSd <- 0.427
    label("Proportional residual error on unbound ceftriaxone concentration (fraction)")
    # Table 2 'Final' 'Proportional error CFXu' 42.7% (RSE 17.8%); bootstrap 40.5 (26.1-56.9)
  })

  model({
    # Reference MDRD eGFR (Eq. 1 and Results): the MDRD equivalent of the
    # CKD-EPI 2009 reference of 72 mL/min/1.73 m^2 in the comparator model.
    crcl_ref <- 68

    cl <- exp(lcl + etalcl) * (CRCL / crcl_ref)^cov_crcl_cl
    vc <- exp(lvc + etalvc)

    kel <- cl / vc

    d/dt(central) <- -kel * central

    # Unbound (free) ceftriaxone plasma concentration; the free fraction is
    # absorbed into the apparent unbound CL and V, so no binding term appears.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
