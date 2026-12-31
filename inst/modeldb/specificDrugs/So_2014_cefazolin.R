So_2014_cefazolin <- function() {
  description <- "Three-compartment population PK model for intravenous cefazolin in serum and in the interstitial fluid (ISF) of infected lower-limb tissue, in adults with complicated skin and soft tissue infections (lower-extremity wound infections, mostly diabetic foot) and normal renal function (So 2014). The dose enters a central serum compartment with linear clearance; the central compartment exchanges first-order with an unobserved peripheral compartment (K12 / K21) and with a second peripheral compartment that represents the microdialysis-sampled tissue ISF (K13 / K31), whose concentration is its amount divided by the estimated ISF volume. No covariates were retained. Estimated with the Pmetrics non-parametric adaptive grid (NPAG); the non-parametric distribution is approximated here by independent log-normal IIV from the reported CV%."
  reference <- "So W, Kuti JL, Nicolau DP. Population Pharmacokinetics of Cefazolin in Serum and Tissue for Patients with Complicated Skin and Soft Tissue Infections (cSSTI). Infect Dis Ther. 2014;3(2):269-279. doi:10.1007/s40121-014-0049-3. PMCID PMC4269627."
  vignette <- "So_2014_cefazolin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(
      analyte = "cefazolin (total)",
      units = "mg",
      specimen = "serum",
      verified = TRUE,
      notes = "Central compartment (volume Vc), receiving the intravenous infusion; dividing by Vc gives the total serum concentration fitted to the venous blood samples. Clearance CL acts here."
    ),
    peripheral1 = list(
      analyte = "cefazolin",
      units = "mg",
      specimen = "tissue",
      verified = TRUE,
      notes = "Unobserved peripheral compartment exchanging with central through K12 / K21 (So 2014 Table 2 footnote: 'transfer rate constant from central to peripheral compartment'). Its volume is not a model parameter."
    ),
    peripheral2 = list(
      analyte = "cefazolin (unbound)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE,
      notes = "The 'sampled interstitial fluid of tissue compartment' of So 2014 (Table 2 footnote), exchanging with central through K13 / K31. Dividing by V_ISF gives the ISF concentration fitted to the recovery-corrected microdialysate concentrations from the infected lower limb. ISF concentrations are treated as unbound by the authors."
    )
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    CRCL = list(
      description = "Creatinine clearance (Cockcroft-Gault)",
      units = "mL/min",
      type = "continuous",
      notes = "Screened by linear regression against the Bayesian CL estimates (r^2 = 0.822, P = 0.005), the only covariate significantly correlated with any parameter, but adding it to the base model did not improve the AIC, so it was not retained (So 2014 Results, 'Population Pharmacokinetics'). Cohort range 69-215 mL/min (Table 1).",
      source_name = "CrCl"
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened by linear regression against CL, Vc and V_ISF; not significantly correlated with any parameter and not retained (So 2014 Methods and Results). Cohort range 73-120 kg (Table 1).",
      source_name = "TBW"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened by linear regression against CL, Vc and V_ISF; not significantly correlated with any parameter and not retained (So 2014 Methods and Results). Cohort range 21.2-37.0 kg/m^2 (Table 1).",
      source_name = "BMI"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 6L,
    n_studies = 1L,
    n_samples = "53 serum and 53 ISF (microdialysate) cefazolin concentrations",
    age_range = "35-83 years (mean 55, SD 17)",
    weight_range = "73-120 kg (mean 96, SD 17)",
    sex_female_pct = 16.7,
    bmi_range = "21.2-37.0 kg/m^2 (mean 28.3, SD 5.3)",
    disease_state = "Hospitalised adults with mild-to-moderate (IDSA) or PEDIS grade 2-3 lower-extremity wound infections requiring surgical debridement (complicated skin and soft tissue infection). Five of six had diabetes (one type 1, four type 2); the sixth had significant neuropathy. Diagnoses included gangrene, chronic or necrotic ulcers, abscess and osteomyelitis of the foot. None had peripheral vascular disease. Sampling followed surgical debridement or amputation in five of six patients.",
    renal_function = "Normal: CrCl (Cockcroft-Gault) 69-215 mL/min (mean 124, SD 49); CrCl < 50 mL/min was an exclusion criterion.",
    dose_range = "Cefazolin 1 g IV every 8 h infused over 30 or 60 min via a peripheral catheter or PICC; sampled at steady state (after at least four doses).",
    regions = "USA (Hartford Hospital, Hartford, CT)",
    protein_binding = "Serum protein binding 85% (fraction unbound 0.15), consistent across the six patients and across the dosing interval; applied by the authors after simulation to convert total serum to free serum concentrations. ISF concentrations were treated as unbound.",
    notes = "Demographics from So 2014 Table 1. Re-analysis of a previously published open-label in vivo microdialysis study: 7-9 venous blood samples per patient over one steady-state dosing interval (pre-infusion, end of infusion, hourly, and pre-next-dose) with ISF microdialysate collected at the matching times from a catheter in the infected lower limb, calibrated per patient by retrodialysis. Total serum and dialysate cefazolin by validated HPLC. Fitted with Pmetrics NPAG."
  )

  ini({
    # Structural parameters: So 2014 Table 2 'Mean' row of the Pmetrics NPAG
    # population distribution. The Methods state 'Mean values were used as
    # the measure of central tendency for population parameter estimates';
    # the Table 2 median is noted per line. The model is parameterised in
    # CL, Vc, V_ISF and the four first-order transfer rate constants, as
    # tabulated.
    lcl <- log(3.8)
    label("Clearance from the central compartment CL (L/h)") # Table 2 CL mean 3.8 (SD 2.1, CV 55.2%, median 2.8)
    lvc <- log(8.6)
    label("Central (serum) volume of distribution Vc (L)") # Table 2 Vc mean 8.6 (SD 6.4, CV 74.6%, median 6.5)
    lk12 <- log(1.6)
    label("Central-to-peripheral transfer rate constant K12 (1/h)") # Table 2 K12 mean 1.6 (SD 1.6, CV 103.7%, median 2.1)
    lk21 <- log(4.0)
    label("Peripheral-to-central transfer rate constant K21 (1/h)") # Table 2 K21 mean 4.0 (SD 1.6, CV 40.9%, median 5.0)
    lk13 <- log(1.4)
    label("Central-to-ISF transfer rate constant K13 (1/h)") # Table 2 K13 mean 1.4 (SD 1.3, CV 94.2%, median 0.9)
    lk31 <- log(2.0)
    label("ISF-to-central transfer rate constant K31 (1/h)") # Table 2 K31 mean 2.0 (SD 1.5, CV 72.2%, median 0.9)
    lvp2 <- log(36.6)
    label("Volume of the sampled interstitial-fluid compartment V_ISF (L)") # Table 2 V_ISF mean 36.6 (SD 17.9, CV 48.8%, median 41.0)

    # IIV. Pmetrics NPAG estimates a discrete non-parametric joint
    # distribution; Table 2 summarises its marginals by mean, SD and CV%.
    # Each CV% is carried into a log-normal random effect through
    # omega^2 = log(CV^2 + 1). This is a parametric approximation of the
    # non-parametric distribution; no correlations are reported, so the
    # etas are independent.
    etalcl ~ 0.265976 # Table 2 CL CV 55.2%
    etalvc ~ 0.442450 # Table 2 Vc CV 74.6%
    etalk12 ~ 0.730139 # Table 2 K12 CV 103.7%
    etalk21 ~ 0.154677 # Table 2 K21 CV 40.9%
    etalk13 ~ 0.635181 # Table 2 K13 CV 94.2%
    etalk31 ~ 0.419555 # Table 2 K31 CV 72.2%
    etalvp2 ~ 0.213613 # Table 2 V_ISF CV 48.8%

    # Residual error: Pmetrics assay-error polynomials printed in the
    # Methods ('Population Pharmacokinetics'):
    #   SD_serum = gamma * (0.0071 + 0.0449 * C1)
    #   SD_ISF   = gamma * (0.0002 + 0.0560 * C2)
    # with the estimated noise factor gamma = 3.76. The gamma-scaled
    # coefficients are carried here; the linear sum of the additive and
    # proportional terms is nlmixr2's combined1 form.
    addSd <- 0.026696
    label("Additive residual error on serum Cc (mg/L)") # Methods: 3.76 * 0.0071
    propSd <- 0.168824
    label("Proportional residual error on serum Cc (fraction)") # Methods: 3.76 * 0.0449
    addSd_Cisf <- 0.000752
    label("Additive residual error on ISF Cisf (mg/L)") # Methods: 3.76 * 0.0002
    propSd_Cisf <- 0.21056
    label("Proportional residual error on ISF Cisf (fraction)") # Methods: 3.76 * 0.0560
  })

  model({
    # Individual parameters.
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)
    k13 <- exp(lk13 + etalk13)
    k31 <- exp(lk31 + etalk31)
    vp2 <- exp(lvp2 + etalvp2)

    kel <- cl / vc

    # Three-compartment model with first-order transfer rate constants
    # (Table 2); the intravenous infusion enters central.
    d/dt(central) <- -(kel + k12 + k13) * central + k21 * peripheral1 + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # Total serum concentration and (unbound) interstitial-fluid
    # concentration of the sampled tissue.
    Cc <- central / vc
    Cisf <- peripheral2 / vp2

    Cc ~ add(addSd) + prop(propSd) + combined1()
    Cisf ~ add(addSd_Cisf) + prop(propSd_Cisf) + combined1()
  })
}
