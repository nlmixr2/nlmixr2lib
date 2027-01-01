Onita_2026_flomoxef <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous flomoxef in adults",
    "(Onita 2026), built by pooled analysis of 219 total serum concentrations",
    "from 39 patients transcribed from six published Japanese clinical PK",
    "studies. Clearance is a power function of Cockcroft-Gault creatinine",
    "clearance normalised to the cohort median of 36.9 mL/min; central",
    "volume, intercompartmental clearance and peripheral volume carry no",
    "covariates. Exponential interindividual variability on all four",
    "structural parameters and proportional residual error. The model also",
    "returns the unbound serum concentration Cu (65% free fraction), which",
    "indexes the paper's 70% fT > MIC probability-of-target-attainment",
    "analysis against extended-spectrum beta-lactamase-producing bacteria."
  )
  reference <- paste(
    "Onita T, Sano Y, Kuruma N, Ikawa K, Ishihara N, Tamaki H, Yagi K,",
    "Yano T. Optimized flomoxef",
    "dosing strategy for extended-spectrum beta-lactamase-producing bacteria,",
    "based on pooled pharmacokinetic and pharmacodynamic analysis.",
    "Pharmaceutics. 2026;18(10):1297. doi:10.3390/pharmaceutics18101297.",
    "All structural, covariate, interindividual-variability and",
    "residual-error estimates are from Table 2; the free fraction and the",
    "70% fT > MIC target are from Methods section 2.4.",
    sep = " "
  )
  vignette <- "Onita_2026_flomoxef"
  # Doses in mg and volumes in L give concentrations in mg/L, numerically
  # equal to the ug/mL the paper uses for concentrations and MICs.
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # The pooled data are total flomoxef concentrations in serum (Methods 2.1,
  # 'total blood concentrations'; Results 3.2, 'serum concentrations').
  compartmentData <- list(
    central = list(analyte = "flomoxef", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "flomoxef", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    CRCL = list(
      description = "Cockcroft-Gault creatinine clearance (raw, NOT BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Onita 2026 Methods 2.2: 'CLcr was then calculated using the Cockcroft",
        "and Gault equation'; no BSA normalisation is described and Table 1",
        "reports the unit as mL/min, so values are raw mL/min (CRCL accepts raw",
        "Cockcroft-Gault when the source does not BSA-normalize, as in",
        "Delattre_2010_amikacin and Zhou_2019_vancomycin). Enters CL as",
        "(CRCL / 36.9)^0.474, 36.9 mL/min being the median of the 39 subjects",
        "(Table 2 footnote a). Values below 5 mL/min were set to 2.5 mL/min",
        "in the analysis data set (Methods 2.1). Cohort mean 44.1 mL/min,",
        "range 2.5-193.4 (Table 1). The paper simulated only up to 90 mL/min",
        "because the model under-predicted observed concentrations at",
        "90-120 mL/min (Discussion; Figure S3A)."
      ),
      source_name = "CLcr"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Tested on CL (Figure S2: R = 0.574 against base-model individual CL)",
        "and on central volume (Table S2: OFV 1032.3 versus 1011.4 for the",
        "base model); not retained. Only the most strongly correlated of age,",
        "body weight and CLcr was tested on CL (Methods 2.2)."
      ),
      source_name = "Body weight"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Correlated with base-model individual CL (Figure S2: R = 0.507) but",
        "not retained; CLcr had the strongest correlation (R = 0.586) and was",
        "the one covariate tested on CL (Methods 2.2)."
      ),
      source_name = "Age"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 39L,
    n_studies = 6L,
    n_observations = 219L,
    age_range = "19-85 years (mean 58.2, SD 16.9; one value missing and imputed with the median)",
    weight_range = "26-92 kg (mean 52.7, SD 12.6; six values missing and imputed with the median)",
    sex_female_pct = 38.5,
    renal_function = "Cockcroft-Gault CLcr 2.5-193.4 mL/min (mean 44.1, SD 36.5; median 36.9)",
    disease_state = paste(
      "Adults with lung cancer (9), pyelonephritis (3), pneumonia (1), other",
      "conditions (3), healthy volunteers (4) and unknown status (19)."
    ),
    dose_range = paste(
      "0.5 g (9 patients), 1.0 g (29) or 2.0 g (1) flomoxef, given as an IV",
      "bolus (29) or a 1 h infusion (10); sampled 0.083-8 h after the dose."
    ),
    regions = "Japan (all six source studies were published in Jpn J Chemother 1987)",
    notes = paste(
      "Pooled meta-analysis of individual total serum concentrations",
      "(0.14-162 ug/mL) transcribed from the written values of six studies",
      "(Itoh, Hojo, Kumada, Shimada, Nagatake and Kanimoto, 1987; Table S1);",
      "four patients were excluded for unknown administration details.",
      "Fitted with NONMEM 7.5; 1000-replicate bootstrap success rate 97%."
    )
  )

  ini({
    # Structural parameters (Table 2). CL = thetaCL x (CLcr/36.9)^thetaCLcr.
    lcl <- log(4.39)
    label("Clearance at CRCL = 36.9 mL/min (L/h)") # Table 2: thetaCL (L/h) 4.39 (RSE 12.7%), 95% CI 3.15-6.04
    lvc <- log(8.93)
    label("Central volume of distribution (L)") # Table 2: Vcentral (L) = thetaVcentral 8.93 (RSE 15.1%), 95% CI 6.70-11.06
    lq <- log(9.68)
    label("Intercompartmental clearance (L/h)") # Table 2: Q (L/h) = thetaQ 9.68 (RSE 13.1%), 95% CI 7.49-12.29
    lvp <- log(8.88)
    label("Peripheral volume of distribution (L)") # Table 2: Vperipheral (L) = thetaVperipheral 8.88 (RSE 15.1%), 95% CI 5.76-10.98
    cov_crcl_cl <- 0.474
    label("Power exponent on (CRCL/36.9) for clearance (unitless)") # Table 2: theta CLcr on CL 0.474 (RSE 35.4%), 95% CI 0.0329-0.696

    # Interindividual variability (Table 2, 'exponential error model'). The
    # entries are VARIANCES: Methods 2.2 defines eta as 'normally distributed
    # with mean zero and variance omega2' and the Table 2 footnote repeats it.
    # Table 2 lists no covariances.
    etalcl ~ 0.208 # Table 2: etaCL 0.208 (RSE 45.3%), 95% CI 0.0820-0.688
    etalvc ~ 0.160 # Table 2: etaVcentral 0.160 (RSE 68.8%), 95% CI 0.00141-0.315
    etalq ~ 0.0919 # Table 2: etaQ 0.0919 (RSE 67.9%), 95% CI 0.00989-0.341
    etalvp ~ 0.797 # Table 2: etaVperipheral 0.797 (RSE 30.2%), 95% CI 0.230-1.26

    # Residual variability (Table 2, 'proportional error model'). The
    # tabulated epsilon 0.0120 is a VARIANCE (footnote: 'random error which
    # is normally distributed with a mean of zero and variance'), so the SD
    # is sqrt(0.0120) = 0.1095, an 11% proportional error.
    propSd <- 0.1095
    label("Proportional residual error (fraction)") # Table 2: epsilon 0.0120 (RSE 36.5%), 95% CI 0.00407-0.0196; sqrt(0.0120) = 0.1095

    # Unbound fraction used by the PK/PD simulation, not estimated from the
    # concentration data.
    fu <- fixed(0.65)
    label("Unbound fraction of flomoxef in serum (unitless)") # Methods 2.4: 'a fixed protein binding of 35%, that is, a fixed unbound fraction of 65%'
  })

  model({
    # Individual parameters (Table 2 parameter equations, theta_i =
    # theta x exp(eta_i), Methods 2.2). The covariate model is the Methods
    # 2.2 power form CL_i = CL x (x_i / median(x))^theta_x with median 36.9.
    cl <- exp(lcl + etalcl) * (CRCL / 36.9)^cov_crcl_cl
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment model with IV input into central (Results 3.2: 'best
    # described by a two-compartment model'; bolus and infusion doses only).
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Total serum concentration is the fitted endpoint. Cu is the unbound
    # concentration of Methods 2.4 ('Free concentrations were simulated using
    # the fixed-effects parameters and a non-protein-bound fraction ... of
    # 65%'); it is a derived column with no residual error of its own, and
    # fT > MIC is computed from it by post-processing in the vignette.
    Cc <- central / vc
    Cc_unbound <- fu * Cc
    Cc ~ prop(propSd)
  })
}
