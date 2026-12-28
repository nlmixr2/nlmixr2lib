Liu_2026_vancomycin <- function() {
  description <- "Population PK model for intravenous and intra-articular vancomycin in adults with periprosthetic joint infection (Liu 2026). A central plasma compartment (CL with a power effect of Cockcroft-Gault creatinine clearance) is linked to a two-compartment joint space: a synovial-fluid compartment (fixed 0.02 L volume) that receives intra-articular doses and exchanges with plasma through asymmetric permeability-surface-area clearances PS1 (plasma to synovial fluid) and PS2 (synovial fluid to plasma, power effect of age), and a compartment for the other tissues of the joint cavity that exchanges with synovial fluid through PS3. Proportional residual errors on plasma and synovial-fluid concentrations."
  reference <- "Liu W, Wang W-J, Ding M, Zhang M, Lin L, Lai S, Jiang Q, Xu R. A target-based population pharmacokinetic and pharmacodynamic analysis for intra-articular dosing regimen optimization of vancomycin in patients with periprosthetic joint infections. Bone Joint Res. 2026;15(8):951-960. doi:10.1302/2046-3758.158.BJR-2025-0536.R2"
  vignette <- "Liu_2026_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("central", "synovial")

  covariateData <- list(
    CRCL = list(
      description = "Cockcroft-Gault creatinine clearance (raw, not BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Liu 2026 Methods: 'Creatinine clearance (CLCR) was calculated using the Cockcroft-Gault formula.' Enters CL as (CRCL / 104)^0.762; 104 mL/min is close to the modelling-cohort median of 104.5 mL/min (Table I, IQR 80.6-128.4). The observed range reaches down to 25 mL/min (Discussion); lower values are extrapolations.",
      source_name = "CLCR"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the synovial-fluid-to-plasma permeation clearance PS2 as (AGE / 68)^-0.204; 68 years is the modelling-cohort median (Table I, IQR 59-73).",
      source_name = "AGE"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Sex (1 = female)",
      units = "(binary)",
      type = "binary",
      notes = "Collected (Table I) and screened in the stepwise covariate search (Supplementary Table S2, not on file) but not retained in the final model."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Collected (Table I) and screened in the stepwise covariate search but not retained in the final model."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Collected (Table I) and screened in the stepwise covariate search but not retained in the final model."
    ),
    JOINT_KNEE = list(
      description = "Infected joint is a knee (vs hip)",
      units = "(binary)",
      type = "binary",
      notes = "Discussion: 'joint type (knee vs hip) was not a significant influence on the PS in patients with PJI.' Not retained."
    )
  )

  compartmentData <- list(
    central = list(analyte = "vancomycin", units = "mg", specimen = "plasma", verified = TRUE),
    synovial = list(analyte = "vancomycin", units = "mg", specimen = "synovial fluid", verified = TRUE),
    joint_tissue = list(analyte = "vancomycin", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 109L,
    n_studies = 1L,
    age_range = "IQR 59-73 years",
    age_median = "68 years",
    weight_range = "IQR 58-74 kg",
    weight_median = "67 kg",
    sex_female_pct = 58.7,
    race_ethnicity = "Chinese (single centre, Nanjing Drum Tower Hospital)",
    disease_state = "Periprosthetic joint infection of the knee (59.6%) or hip (40.4%), treated by one-stage revision (91.7%) or debridement, antibiotics and implant retention (8.3%).",
    dose_range = "Intravenous infusion and/or intra-articular injection (typically 500 mg in 20 mL normal saline, once daily); median 10 days of intra-articular treatment.",
    regions = "China",
    renal_function = "Cockcroft-Gault CLCR median 104.5 mL/min (IQR 80.6-128.4)",
    notes = "Retrospective therapeutic-drug-monitoring data, June 2022 to March 2024: 301 samples (plasma and synovial fluid) from 109 patients for model development. A further 52 patients (149 samples, April 2024 to December 2025) served as external validation (MDPE 3.87%, MAPE 28.53%). Overall 281 plasma and 169 synovial-fluid samples from 161 patients, quantified by EMIT. Synovial fluid was sampled before the next intra-articular dose. NONMEM 7.5.0, FOCE-I."
  )

  ini({
    # Structural parameters: Liu 2026 Table II final-model estimates and the
    # Results equations:
    #   CL (L/h)  = 4.28 * (CLCR/104)^0.762 * exp(etaCL);  V1 (L) = 61.4
    #   PS1 (L/h) = 0.0064 * exp(etaPS1)
    #   PS2 (L/h) = 0.0067 * (AGE/68)^-0.204 * exp(etaPS2)
    #   PS3 (L/h) = 0.161;  V3 (L) = 0.076;  V2 fixed at 0.02 L
    lcl <- log(4.28); label("Plasma clearance CL at CRCL = 104 mL/min (L/h)") # Table II 'theta CL' = 4.28 L/h (RSE 4.3%)
    lvc <- log(61.4); label("Central (plasma) volume V1 (L)") # Table II 'theta V1' = 61.4 L (RSE 8.7%)
    lps_synovial_influx <- log(0.0064); label("Plasma-to-synovial-fluid permeation clearance PS1 (L/h)") # Table II 'theta PS1' = 0.0064 L/h (RSE 7.3%)
    lps_synovial_efflux <- log(0.0067); label("Synovial-fluid-to-plasma permeation clearance PS2 at AGE = 68 years (L/h)") # Table II 'theta PS2' = 0.0067 L/h (RSE 5.8%)
    lq_joint_tissue <- log(0.161); label("Distribution clearance PS3 between synovial fluid and the other joint-cavity tissues (L/h)") # Table II 'theta PS3' = 0.161 L/h (RSE 22.9%)
    lv_synovial <- fixed(log(0.02)); label("Synovial-fluid volume V2 (L)") # Table II 'theta V2' = 0.02 L (fixed); Methods: fixed to the average drainage-fluid volume
    lv_joint_tissue <- log(0.076); label("Volume of the other joint-cavity tissues V3 (L)") # Table II 'theta V3' = 0.076 L (RSE 25.7%)

    # Covariate effects (Table II and the Results equations)
    cov_crcl_cl <- 0.762; label("Power exponent of CRCL on CL; reference 104 mL/min (unitless)") # Table II 'theta CLCR' = 0.762 (RSE 8.1%)
    cov_age_ps_synovial_efflux <- -0.204; label("Power exponent of age on PS2; reference 68 years (unitless)") # Table II 'theta age' = -0.204 (RSE 28.2%)

    # IIV: exponential (theta_i = theta * exp(eta_i), Methods); Table II reports
    # omega as %CV, converted to the log-scale variance log(1 + CV^2).
    etalcl ~ 0.033998 # Table II 'omega CL (%CV)' = 18.6; log(1 + 0.186^2)
    etalps_synovial_influx ~ 0.020806 # Table II 'omega PS1 (%CV)' = 14.5; log(1 + 0.145^2)
    etalps_synovial_efflux ~ 0.014774 # Table II 'omega PS2 (%CV)' = 12.2; log(1 + 0.122^2)

    # Proportional residual errors (Methods: 'Residual variability was modelled
    # by a proportional error'; eps_Prop1 central, eps_Prop2 joint)
    propSd <- 0.195; label("Proportional residual error, plasma (fraction)") # Table II 'eps Prop1' = 19.5 (RSE 14.5%)
    propSd_Csynovial <- 0.193; label("Proportional residual error, synovial fluid (fraction)") # Table II 'eps Prop2' = 19.3 (RSE 17.2%)
  })
  model({
    cl <- exp(lcl + etalcl) * (CRCL / 104)^cov_crcl_cl
    vc <- exp(lvc)
    ps_synovial_influx <- exp(lps_synovial_influx + etalps_synovial_influx)
    ps_synovial_efflux <- exp(lps_synovial_efflux + etalps_synovial_efflux) * (AGE / 68)^cov_age_ps_synovial_efflux
    q_joint_tissue <- exp(lq_joint_tissue)
    v_synovial <- exp(lv_synovial)
    v_joint_tissue <- exp(lv_joint_tissue)

    Cc <- central / vc
    Csynovial <- synovial / v_synovial
    Cjoint_tissue <- joint_tissue / v_joint_tissue

    # Liu 2026 Methods Eqs. 1-3 written in amounts. Eq. 2 prints the PS3 terms
    # as '+ C2*PS3 - C3*PS3', which creates drug (synovial fluid would gain
    # what it sends to the joint tissue) and diverges; the mass-balanced
    # '- C2*PS3 + C3*PS3' of Figure 1 and Eq. 3 is used.
    d/dt(central) <- ps_synovial_efflux * Csynovial - ps_synovial_influx * Cc - cl * Cc
    d/dt(synovial) <- ps_synovial_influx * Cc - ps_synovial_efflux * Csynovial -
      q_joint_tissue * Csynovial + q_joint_tissue * Cjoint_tissue
    d/dt(joint_tissue) <- q_joint_tissue * Csynovial - q_joint_tissue * Cjoint_tissue

    Cc ~ prop(propSd)
    Csynovial ~ prop(propSd_Csynovial)
  })
}
