Zhu_2015_rilotumumab <- function() {
  description <- "Two-compartment IV population PK model for rilotumumab (fully human anti-HGF IgG2 monoclonal antibody) in patients with advanced solid tumours (first-in-human phase 1) and with unresectable locally advanced or metastatic gastric or oesophagogastric junction adenocarcinoma receiving rilotumumab plus epirubicin, cisplatin and capecitabine (phase 2), used to generate the individual steady-state trough exposures for the exposure-survival analysis of Zhu 2015. Body weight effects on CL and V1 (percent per 10 kg), correlated IIV on CL, V1 and V2, and separate proportional residual errors for intensive and sparse sampling."
  reference <- "Zhu M, Tang R, Doshi S, Oliner KS, Dubey S, Jiang Y, Donehower RC, Iveson T, Loh EY, Zhang Y. Exposure-response analysis of rilotumumab in gastric cancer: the role of tumour MET expression. Br J Cancer. 2015;112(3):429-437. doi:10.1038/bjc.2014.649"
  vignette <- "Zhu_2015_rilotumumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. Derived mechanically; verified = FALSE means it has
  # NOT been checked against the source paper.
  compartmentData <- list(
    central = list(analyte = "rilotumumab", units = "mg", specimen = "serum", verified = FALSE),
    peripheral1 = list(analyte = "rilotumumab", units = "mg", specimen = "serum", verified = FALSE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Effect on CL (9.50 %/10 kg) and on V1 (9.22 %/10 kg), Zhu 2015 Table 2, centred on 70 kg (Table 2 units 'l per day per 70 kg' and 'l per 70 kg'). The paper prints the effect size and its units but not the equation; the model encodes a constant percentage change per 10 kg, (1 + pct/100)^((WT - 70)/10). See the vignette Assumptions and deviations section.",
      source_name = "WT"
    ),
    SAMPLE_INTENSIVE = list(
      description = "Per-observation sampling-intensity indicator, 1 = intensive (rich) PK sampling, 0 = sparse PK sampling",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (sparse PK sampling)",
      notes = "Switches the proportional residual error between 24.9% (intensive PK) and 33.3% (sparse PK), Zhu 2015 Table 2. The intensive data come from the first-in-human phase 1 dose-escalation study and the sparse data from the phase 2 gastric cancer study (Zhu 2015 Methods, 'Data and population pharmacokinetic model').",
      source_name = "Intensive PK / Sparse PK"
    )
  )

  population <- list(
    species = "human",
    n_studies = 2L,
    phases = "First-in-human phase 1 dose-escalation study in advanced solid tumours (Gordon 2010) and randomised double-blind phase 2 study of rilotumumab plus ECX in gastric or oesophagogastric junction cancer (Iveson 2014, NCT00719550)",
    age_range = ">= 18 years (phase 2 mean 58.8, SD 11.5)",
    weight_range = "phase 2 mean 69.1 kg (SD 16.0)",
    sex_female_pct = 27.5,
    disease_state = "Advanced solid tumours (phase 1) and unresectable locally advanced or metastatic gastric or oesophagogastric junction adenocarcinoma without prior systemic therapy (phase 2).",
    dose_range = "0.5-20 mg/kg IV (phase 1); 7.5 or 15 mg/kg IV every 3 weeks with epirubicin 50 mg/m^2, cisplatin 60 mg/m^2 and capecitabine 625 mg/m^2 twice daily (phase 2).",
    regions = "Multinational.",
    notes = "The paper does not report the number of subjects or observations in the PK dataset. Demographics are for the 120 phase 2 patients of the exposure-response analysis (Zhu 2015 Table 1; 81 received rilotumumab: 42 at 7.5 mg/kg and 39 at 15 mg/kg). Tumour MET status was positive in 58, negative in 33 and missing in 29. Primary tumour location, tumour MET expression, plasma HGF and ECX co-administration had no significant effect on PK."
  )

  ini({
    # Zhu 2015 Table 2 'Rilotumumab population pharmacokinetic parameter
    # estimates'; typical values for a 70 kg patient.
    lcl <- log(0.216); label("Clearance CL for a 70 kg patient (L/day)") # Table 2: CL 0.216 L/day per 70 kg (RSE 4.40%)
    lvc <- log(3.74); label("Central volume V1 for a 70 kg patient (L)") # Table 2: V1 3.74 L per 70 kg (RSE 3.50%)
    lq <- log(0.895); label("Intercompartmental clearance Q (L/day)") # Table 2: Q 0.895 L/day (RSE 34.6%)
    lvp <- log(2.22); label("Peripheral volume V2 (L)") # Table 2: V2 2.22 L (RSE 11.2%)

    # Body weight effects, printed as percent change per 10 kg; stored as the
    # fraction per 10 kg.
    cov_wt_cl <- 0.0950; label("Fractional change in CL per 10 kg of body weight (unitless)") # Table 2: WT on CL 9.50 %/10 kg (RSE 25.2%)
    cov_wt_vc <- 0.0922; label("Fractional change in V1 per 10 kg of body weight (unitless)") # Table 2: WT on V1 9.22 %/10 kg (RSE 20.5%)

    # IIV printed as %CV; omega^2 = log(1 + CV^2). The two off-diagonal
    # elements are the printed covariances (Table 2 'Coviariance' rows,
    # rho CL-V1 = 0.0464 and rho V1-V2 = 0.0645); no CL-V2 covariance is
    # reported, so that element is 0.
    # CL 37.5% -> 0.13158; V1 20.7% -> 0.041956; V2 48.5% -> 0.21122
    etalcl + etalvc + etalvp ~ c(
      0.13158,
      0.0464, 0.041956,
      0, 0.0645, 0.21122
    )
    etalq ~ 0.74313 # Table 2: omega Q 105% CV -> log(1 + 1.05^2) = 0.74313

    propSd_Cc_intensive <- 0.249; label("Proportional residual error, intensive PK sampling (fraction)") # Table 2: sigma Intensive PK 24.9% CV
    propSd_Cc_sparse <- 0.333; label("Proportional residual error, sparse PK sampling (fraction)") # Table 2: sigma Sparse PK 33.3% CV
  })

  model({
    # Linear two-compartment model after IV infusion (Zhu 2015 Results,
    # 'Population pharmacokinetic analysis'). Body weight changes CL and V1
    # by a constant percentage per 10 kg away from 70 kg.
    cl <- exp(lcl + etalcl) * (1 + cov_wt_cl)^((WT - 70) / 10)
    vc <- exp(lvc + etalvc) * (1 + cov_wt_vc)^((WT - 70) / 10)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg and volumes in L give mg/L = ug/mL, the unit of the paper's
    # Cminss threshold (94 ug/mL).
    Cc <- central / vc

    propSd <- propSd_Cc_intensive * SAMPLE_INTENSIVE + propSd_Cc_sparse * (1 - SAMPLE_INTENSIVE)
    Cc ~ prop(propSd)
  })
}
