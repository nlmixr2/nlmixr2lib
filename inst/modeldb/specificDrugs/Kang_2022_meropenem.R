Kang_2022_meropenem <- function() {
  description <- "Two-compartment IV population PK model for meropenem in critically ill adult cardiac patients on or weaned off venoarterial extracorporeal membrane oxygenation (VA-ECMO) (Kang 2022). Final-model covariate: continuous renal replacement therapy (CRRT) on CL (0.44-fold when on CRRT); ECMO status was screened and not retained."
  reference <- paste(
    "Kang S, Yang S, Hahn J, Jang JY, Min KL, Wi J, Chang MJ.",
    "Dose Optimization of Meropenem in Patients on Veno-Arterial Extracorporeal",
    "Membrane Oxygenation in Critically Ill Cardiac Patients:",
    "Pharmacokinetic/Pharmacodynamic Modeling.",
    "J Clin Med. 2022;11(22):6621. doi:10.3390/jcm11226621.",
    sep = " "
  )
  vignette <- "Kang_2022_meropenem"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "meropenem", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(
      analyte = "meropenem",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    RRT_CRRT_STATUS = list(
      description = "Binary indicator: 1 = patient receiving continuous renal replacement therapy (CRRT; continuous venovenous hemodiafiltration) during the meropenem sampling period, 0 = no CRRT",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Source column CRRT (Kang 2022 Results Equation 1: 'where the use of CRRT = 1, no use of CRRT = 0'). Modality: continuous venovenous hemodiafiltration (CV-VHDF, Prismaflex with ST100 filter; Methods). Recorded per sampling period (ECMO-ON or ECMO-OFF); one patient (no. 4) was on CRRT during ECMO and off CRRT after weaning (Table 1). All non-CRRT patients had eGFR > 30 mL/min/1.73 m^2 (Results), so the reference category describes patients with preserved renal function. Effect is a power-form multiplier: CL = 3.79 * 0.44^CRRT.",
      source_name = "CRRT"
    )
  )

  covariatesDataExcluded <- list(
    ECMO_STATUS = list(
      description = "Binary indicator: 1 = sampled during VA-ECMO (ECMO-ON), 0 = sampled after weaning (ECMO-OFF)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Screened in the stepwise covariate model (Methods) together with ECMO flow rate and time since ECMO initiation / termination; not retained in the final model (Results: 'not shown to be statistically significant and did not improve the goodness-of-fit').",
      source_name = "ECMO"
    ),
    CRCL = list(
      description = "Renal function: creatinine clearance by Cockcroft-Gault (mL/min) and eGFR by the MDRD study equation (mL/min/1.73 m^2), each screened",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Both CrCL (Cockcroft-Gault) and eGFR (MDRD) were screened in the stepwise covariate model (Methods) and neither was retained (Results: 'The CrCL and eGFR were not selected for the same reason').",
      source_name = "CrCL, eGFR"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 13L,
    n_studies = 1L,
    age_range = "45-79 years (Table 1 reports 5-year age bands)",
    age_median = "55 years (IQR 53-58)",
    weight_range = "48.2-93.3 kg",
    weight_median = "67.4 kg (IQR 57-74.6)",
    sex_female_pct = 23,
    race_ethnicity = "Not reported (single-centre South Korean cohort; presumed predominantly Korean)",
    disease_state = "Critically ill adult cardiac patients who received VA-ECMO (11/13 for acute myocardial infarction; others ventricular fibrillation arrest) and meropenem. 6 patients sampled during ECMO (ECMO-ON; 5 on CRRT) and 9 after weaning (ECMO-OFF; 2 on CRRT); 2 patients sampled in both periods.",
    dose_range = "Meropenem 1 g IV over 20 min q8h (normal renal function) or 1 g q12h (eGFR < 30 mL/min/1.73 m^2 or on CRRT).",
    regions = "South Korea (cardiac ICU, Severance Hospital, Seoul; May 2016 - January 2019; NCT02581280).",
    renal_function = "Serum creatinine median 1.2 mg/dL (IQR 0.7-1.56); eGFR (MDRD) median 70.4 mL/min/1.73 m^2 (IQR 57.6-101.3) in non-CRRT patients, all > 30 mL/min/1.73 m^2. 7 patients on CRRT (CV-VHDF).",
    apache2_score = "Median 30 (IQR 28.5-35)",
    notes = "Prospective cohort. Samples pre-dose and at 0.5, 1, 3 and 6 h after dose and before the next dose. LC-MS assay, LLOQ 0.1 mg/L. NONMEM 7.4.1 FOCE-I; SIR and pcVPC evaluation."
  )

  ini({
    lcl <- log(3.79); label("Clearance without CRRT (L/h)") # Table 2 final model: CL = 3.79 L/h (RSE 26%); Eq. 1
    lvc <- log(2.4); label("Central volume of distribution V1 (L)") # Table 2 final model: V1 = 2.4 L (RSE 38%); Eq. 2
    lvp <- log(8.56); label("Peripheral volume of distribution V2 (L)") # Table 2 final model: V2 = 8.56 L (RSE 22%); Eq. 3
    lq <- log(21.3); label("Intercompartmental clearance Q (L/h)") # Table 2 final model: Q = 21.3 L/h (RSE 17%); Eq. 4

    cov_crrt_cl <- 0.44; label("Multiplicative factor on CL when on CRRT, CL = 3.79 * 0.44^CRRT (unitless)") # Table 2 final model: theta_CRRT on CL = 0.44 (RSE 30%); Eq. 1

    # Table 2 reports the random effects as '% CV'; omega^2 = log(CV^2 + 1)
    # for the exponential (log-normal) IIV model stated in Methods.
    etalcl ~ 0.19978 # Table 2 final model: IIV CL 47.1 %CV -> log(0.471^2 + 1)
    etalvp ~ 0.17690 # Table 2 final model: IIV V2 44 %CV -> log(0.44^2 + 1)

    # Exponential residual error (Results) reported as 47.3 %CV; under FOCE-I on
    # untransformed concentrations Y = F * exp(EPS), which is log-normal.
    expSd <- 0.473; label("Exponential residual error, SD on the log scale (unitless)") # Table 2 final model: RUV = 47.3 %CV (RSE 21%)
  })
  model({
    cl <- exp(lcl + etalcl) * cov_crrt_cl^RRT_CRRT_STATUS
    vc <- exp(lvc)
    vp <- exp(lvp + etalvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg, volumes in L -> mg/L.
    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
