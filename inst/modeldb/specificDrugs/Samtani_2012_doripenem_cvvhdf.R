Samtani_2012_doripenem_cvvhdf <- function() {
  description <- "Two-compartment IV (zero-order infusion) PK simulation model for doripenem in adults on continuous venovenous hemodiafiltration (CVVHDF) (Samtani 2012). Typical values are the means of individual two-compartment fits to 7 hemodialysis-dependent stage 5 chronic kidney disease subjects given a single 500 mg 1 h infusion during a CVVHDF session. Total clearance is non-renal clearance plus CVVHDF clearance (effluent flow times a fixed saturation coefficient of 0.7) plus, for residual kidney function, a renal clearance derived from the Nandy 2010 doripenem creatinine-clearance relationship; non-renal clearance doubles for acute kidney injury. Between-subject variability is the inflated 40% CV the authors used for Monte Carlo target-attainment simulations."
  reference <- "Samtani MN, Vaccaro N, Cirillo I, Matzke GR, Redman R, Nandy P. Doripenem dosing recommendations for critically ill patients receiving continuous renal replacement therapy. ISRN Pharmacol. 2012;2012:782656. doi:10.5402/2012/782656"
  vignette <- "Samtani_2012_doripenem_crrt"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "doripenem", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "doripenem", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    RRT_CRRT_EFFLUENT_FLOW = list(
      description = "Effluent flow rate of the CVVHDF circuit",
      units = "mL/h",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Samtani 2012 Supplementary Table 1: QCRRT = 2.0 (SD 0.04) L/h in the fitted CVVHDF",
        "cohort, fixed per subject from Cirillo 2011. CVVHDF clearance = QCRRT x Sc with Sc the",
        "fixed saturation coefficient. The target-attainment simulations (Table 3, Supplementary",
        "Tables 3, 4, 6, 7, 9 and 10) vary the CVVHDF flow over 1.25-4.5 L/h. Supply in mL/h (L/h x",
        "1000); set to 0 when the circuit is off."
      ),
      source_name = "QCRRT"
    ),
    CRCL = list(
      description = "Creatinine clearance, raw mL/min (NOT BSA-normalized); estimating equation not stated in Samtani 2012",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives the residual renal clearance arm only. The fitted cohort was anephric (CrCL < 5",
        "mL/min; renal arm = 0). The simulations use CrCL = 0 (anephric) or 30 mL/min (residual",
        "kidney function, upper end of severe impairment), for which Samtani 2012 Section 2.5",
        "states a renal clearance of 2.5 L/h 'based on the population pharmacokinetic model",
        "reported by Nandy et al. [6] and the CLNR reported by Cirillo et al. [5]', i.e. the",
        "Nandy total clearance 13.6 x (CrCL/98)^0.659 (Introduction) minus the 3.7 L/h healthy",
        "non-renal clearance. Values between 0 and 30 mL/min are an extrapolation of that",
        "derivation (see the vignette)."
      ),
      source_name = "CrCL"
    ),
    DIS_ARF = list(
      description = "Acute kidney injury (acute renal insufficiency) indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (stable stage 5 chronic kidney disease, the fitted cohort)",
      notes = paste(
        "Samtani 2012 Sections 2.5 and 2.6 assumption (1): for patients with acute kidney",
        "impairment the non-renal clearance was doubled (to 9.4 L/h for CVVHDF), a simulation",
        "scenario rather than an estimated effect. Reference level here is chronic kidney",
        "disease, not normal renal function."
      ),
      source_name = "acute kidney impairment scenario"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 6L,
    n_studies = 1L,
    disease_state = "Hemodialysis-dependent stage 5 chronic kidney disease (all CrCL < 5 mL/min, classed as anephric) undergoing a 12 h CVVHDF session on a non-dialysis day (Cirillo 2011 study DORI-NOS-1010).",
    dose_range = "Single 500 mg doripenem 1 h IV infusion, started about 1 h after the CVVHDF session began.",
    renal_function = "Anephric (CrCL < 5 mL/min); CVVHDF effluent flow 2.0 (SD 0.04) L/h.",
    notes = "Demographics are not reported in Samtani 2012 (see Cirillo 2011). Parameters were estimated per subject (NONMEM V, first-order method) and summarized as mean (SD) in Supplementary Table 1; the paper's Monte Carlo simulations used those means with an inflated 40% CV on all parameters."
  )

  ini({
    # Structural parameters: Samtani 2012 Supplementary Table 1, CVVHDF 'Mean'
    # row (mean of 7 individual two-compartment fits; SD in the comment).
    lcl_nonrenal <- log(4.7); label("Non-renal clearance CLNR (L/h)") # Supplementary Table 1, CVVHDF: CLNR mean 4.7 (SD 1.0) L/h; Results 3.2.1: 4.7 L/h
    lvc <- log(7.3); label("Central volume of distribution V1 (L)") # Supplementary Table 1, CVVHDF: V1 mean 7.3 (SD 5.4) L
    lq <- log(57.6); label("Intercompartmental clearance Q (L/h)") # Supplementary Table 1, CVVHDF: Q mean 57.6 (SD 67.6) L/h
    lvp <- log(23.7); label("Peripheral volume of distribution V2 (L)") # Supplementary Table 1, CVVHDF: V2 mean 23.7 (SD 8.2) L

    # CVVHDF clearance = QCRRT x Sc; Sc fixed from Cirillo 2011.
    sieving_crrt <- fixed(0.7); label("Doripenem saturation coefficient across the CVVHDF membrane (unitless)") # Supplementary Table 1, CVVHDF: Sc mean 0.7 (SD 0.1); footnote 'QCRRT and Sc are fixed parameters based on Cirillo et al. (2011)'

    # Residual renal clearance (simulations only): Nandy 2010 total-clearance
    # relationship CL = 13.6 x (CrCL/98)^0.659 (Introduction) less the 3.7 L/h
    # healthy-subject non-renal clearance of Cirillo [5] (Section 2.5), which
    # gives the stated 2.5 L/h at CrCL = 30 mL/min.
    lcl_crcl98 <- fixed(log(13.6)); label("Nandy 2010 typical total doripenem clearance at CrCL = 98 mL/min (L/h)") # Introduction: CL = 13.6 x (CrCL/98)^0.659 [6]
    cov_crcl_cl <- fixed(0.659); label("Nandy 2010 power exponent of CrCL/98 on total clearance (unitless)") # Introduction: CL = 13.6 x (CrCL/98)^0.659 [6]
    cl_nonrenal_healthy <- fixed(3.7); label("Healthy-subject non-renal clearance subtracted to give renal clearance (L/h)") # Section 2.5 and Results 3.2.1: CLNR of 3.7 L/h in healthy subjects (Cirillo [5])

    # Acute kidney injury scenario: non-renal clearance doubled.
    cov_dis_arf_cl_nonrenal <- fixed(2); label("Multiplier on non-renal clearance for acute kidney injury (unitless)") # Section 2.5: 'CLNR for doripenem that was twice the value'; Section 2.6 (1): doubled to 9.4 L/h for CVVHDF

    # Plasma protein binding of 8.5% (Section 2.2.2), applied to obtain the
    # free concentration used for the fT > MIC target.
    fu <- fixed(0.915); label("Unbound fraction of doripenem in plasma (fraction)") # Section 2.2.2: 'Protein binding of 8.5% was applied'; 1 - 0.085

    # Between-subject variability: the inflated 40% CV used for all
    # simulations (Section 2.5), log-normal, omega^2 = log(0.4^2 + 1).
    etalcl_nonrenal ~ 0.14842 # Section 2.5: 'inflated between-subject variability of 40% CV for all parameters'; log(0.4^2 + 1)
    etalvc ~ 0.14842 # Section 2.5: 40% CV; log(0.4^2 + 1)
    etalq ~ 0.14842 # Section 2.5: 40% CV; log(0.4^2 + 1)
    etalvp ~ 0.14842 # Section 2.5: 40% CV; log(0.4^2 + 1)

    # Residual error: 'additive error model with log-transformed data'
    # (Section 2.4); magnitude not reported and 'found to be insignificant'.
    expSd <- fixed(0); label("Residual SD on the log scale, not reported (unitless)") # Section 2.4 (form); Sections 2.5 and 2.6 (8): residual variability not introduced in simulations
  })

  model({
    cl_nonrenal <- exp(lcl_nonrenal + etalcl_nonrenal) * cov_dis_arf_cl_nonrenal^DIS_ARF
    cl_renal <- max(0, exp(lcl_crcl98) * (CRCL / 98)^cov_crcl_cl - cl_nonrenal_healthy)
    cl_crrt <- sieving_crrt * RRT_CRRT_EFFLUENT_FLOW / 1000
    cl <- cl_nonrenal + cl_renal + cl_crrt
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Total plasma doripenem (mg / L).
    Cc <- central / vc
    # Unbound plasma doripenem, the concentration compared with the MIC.
    Cc_unbound <- fu * Cc
    Cc ~ lnorm(expSd)
  })
}
