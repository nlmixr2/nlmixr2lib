Romano_2021_remdesivir <- function() {
  description <- paste(
    "Preclinical (rhesus macaque) parent-metabolite PK model for intravenous",
    "remdesivir and its nucleoside metabolite GS-441524 (Romano 2021),",
    "fitted to the mean GS-441524 plasma profile after 10 mg/kg remdesivir",
    "in rhesus macaques and extrapolated to humans with fixed allometric",
    "scaling on body weight (exponent 0.75 on clearances, 1 on volumes,",
    "reference weight 7.7 kg). Remdesivir is a one-compartment parent",
    "converted completely to GS-441524 (non-metabolic parent clearance",
    "fixed to zero); GS-441524 follows two-compartment disposition. Amounts",
    "in umol and concentrations in umol/L. Used by the authors for clinical",
    "trial simulations of COVID-19 dosing in children aged 2-17 years.",
    sep = " "
  )
  reference <- paste(
    "Romano F, D'Agate S, Della Pasqua O. Model-Informed Repurposing of",
    "Medicines for SARS-CoV-2: Extrapolation of Antiviral Activity and Dose",
    "Rationale for Paediatric Patients. Pharmaceutics. 2021;13(8):1299.",
    "doi:10.3390/pharmaceutics13081299.",
    sep = " "
  )
  vignette <- "Romano_2021_sarscov2_paediatric_repurposing"
  units <- list(time = "h", dosing = "umol", concentration = "umol/L")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling of every clearance (exponent 0.75) and every",
        "volume (exponent 1) with reference weight 7.7 kg, the rhesus",
        "macaque scale on which the parameters were estimated (Table S14",
        "$PK). Human simulations use the subject's own weight (paediatric",
        "cohort 12.5-100 kg; adult check cohort mean 70 kg)."
      ),
      source_name = "WT"
    )
  )

  compartmentData <- list(
    central = list(analyte = "remdesivir", units = "umol", specimen = "plasma", verified = TRUE),
    central_gs441524 = list(analyte = "GS-441524", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral1_gs441524 = list(analyte = "GS-441524", units = "umol", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "rhesus macaque (fit); human (allometric projection)",
    n_subjects = NA_integer_,
    age_range = "2-17 years (virtual paediatric simulation cohort)",
    weight_range = "12.5-100 kg (virtual paediatric simulation cohort)",
    disease_state = paste(
      "Healthy rhesus macaques (source of the mean GS-441524 profile,",
      "Warren 2016); projected to a virtual paediatric cohort (NHANES",
      "demographics, n = 963) simulated for SARS-CoV-2 infection."
    ),
    dose_range = paste(
      "Macaque fit: 10 mg/kg remdesivir IV. Paediatric simulation:",
      "5 mg/kg on day 1 then 2.5 mg/kg daily for 9 days (WT < 40 kg) or",
      "200 mg on day 1 then 100 mg daily for 9 days (WT >= 40 kg), each",
      "infused over 30 min (Table 2)."
    ),
    regions = "Not applicable (preclinical fit); United States NHANES virtual cohort",
    notes = paste(
      "The model was fitted to a single MEAN GS-441524 concentration-time",
      "profile (Romano 2021 Section 2.3, data from Warren 2016,",
      "doi:10.1038/nature17180), so the number of animals is not reported",
      "and no interindividual variability could be estimated: the 30%",
      "(omega^2 = 0.1) IIV on CL and V is a fixed simulation assumption."
    )
  )

  ini({
    lcl_met <- log(68.5)
    label("Remdesivir to GS-441524 formation clearance CLM at 7.7 kg (L/h)") # Table S14 $THETA(1) 68.5 'CLM'; Table S4 'CL RDV' 68.5
    lvc <- log(32.1)
    label("Remdesivir volume of distribution V1 at 7.7 kg (L)") # Table S14 $THETA(4) 32.1; Table S4 'V RDV' 32.1
    lcl_gs441524 <- log(13.6)
    label("GS-441524 clearance CL20 at 7.7 kg (L/h)") # Table S14 $THETA(3) 13.6 'CL20'; Table S4 'CL GS-441524' 13.6
    lvc_gs441524 <- log(74.3)
    label("GS-441524 central volume V2 at 7.7 kg (L)") # Table S14 $THETA(5) 74.3; Table S4 'VC GS-441524' 74.3
    lq_gs441524 <- log(22.7)
    label("GS-441524 inter-compartmental clearance Q at 7.7 kg (L/h)") # Table S14 $THETA(6) 22.7; Table S4 'Q GS-441524' 22.7
    lvp_gs441524 <- log(78.6)
    label("GS-441524 peripheral volume V3 at 7.7 kg (L)") # Table S14 $THETA(7) 78.6; Table S4 'VP GS-441524' 78.6

    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of body weight on all clearances (unitless)") # Table S14 $PK (WT/7.7)**0.75 on CLM, CL20, Q
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on all volumes (unitless)") # Table S14 $PK (WT/7.7) on V1, V2, V3

    etalcl_met ~ fixed(0.1) # Table S14 $OMEGA(1) 0.1 FIX on CLM; Section 2.3 '30%' added IIV
    etalcl_gs441524 ~ fixed(0.1) # Table S14 $OMEGA(2) 0.1 FIX on CL20
    etalvc ~ fixed(0.1) # Table S14 $OMEGA(3) 0.1 FIX on V1
    etalvc_gs441524 ~ fixed(0.1) # Table S14 $OMEGA(4) 0.1 FIX on V2

    propSd_gs441524 <- sqrt(0.0187)
    label("Proportional residual SD for GS-441524 plasma concentration (fraction)") # Table S14 $SIGMA 0.0187 (variance); Table S4 'Proportional RUV (%)' 13.7
  })
  model({
    # Table S14 $PK: fixed allometry on the 7.7 kg macaque reference weight
    wtcl <- (WT / 7.7)^cov_wt_cl
    wtv <- (WT / 7.7)^cov_wt_vc

    cl_met <- exp(lcl_met + etalcl_met) * wtcl
    vc <- exp(lvc + etalvc) * wtv
    cl_gs441524 <- exp(lcl_gs441524 + etalcl_gs441524) * wtcl
    vc_gs441524 <- exp(lvc_gs441524 + etalvc_gs441524) * wtv
    q_gs441524 <- exp(lq_gs441524) * wtcl
    vp_gs441524 <- exp(lvp_gs441524) * wtv

    kform <- cl_met / vc
    kel_gs441524 <- cl_gs441524 / vc_gs441524
    k12_gs441524 <- q_gs441524 / vc_gs441524
    k21_gs441524 <- q_gs441524 / vp_gs441524

    # Table S14 $DES; the non-metabolic parent clearance THETA(2) is 0 FIX
    d/dt(central) <- -kform * central
    d/dt(central_gs441524) <- kform * central - (kel_gs441524 + k12_gs441524) * central_gs441524 +
      k21_gs441524 * peripheral1_gs441524
    d/dt(peripheral1_gs441524) <- k12_gs441524 * central_gs441524 - k21_gs441524 * peripheral1_gs441524

    # Concentrations in umol/L (Table S14 S1 = V1, S2 = V2, doses in umol)
    Cc <- central / vc
    Cc_gs441524 <- central_gs441524 / vc_gs441524

    Cc_gs441524 ~ prop(propSd_gs441524)
  })
}
