Andrews_2021_artefenomel_fullstudy <- function() {
  description <- paste(
    "Population PK / PD model of the synthetic ozonide antimalarial artefenomel",
    "(OZ439) in healthy adult volunteers inoculated with Plasmodium falciparum",
    "blood-stage parasites (induced blood-stage malaria challenge): the",
    "PD parameters of the Andrews 2021 '2-2-4' model re-estimated on all 24",
    "subjects of the McCarthy 2016 study (8 each on 100, 200 and 500 mg), with",
    "the 2-2-4 PK model unchanged (Table 3, Table S3). PK is three-compartment",
    "with a 3-h zero-order input into a gut depot followed by first-order",
    "absorption, allometric body weight on clearance (fixed exponent 0.75) and",
    "relative bioavailability 1.694-fold higher at doses of 200 mg and above.",
    "PD is a generalized Gompertz (Richards) parasite growth from the inoculum",
    "at time 0 (1800 parasites in 5 L) towards a fixed ceiling, minus a",
    "Hill-type drug-induced kill rate driven by the plasma concentration."
  )
  reference <- paste(
    "Andrews KA, Owen JS, McCarthy J, Wesche D, Gobeau N, Grasela TH,",
    "Mohrle JJ. Retrospective analysis using",
    "pharmacokinetic/pharmacodynamic modeling and simulation offers improvements",
    "in efficiency of the design of volunteer infection studies for antimalarial",
    "drug development. Clin Transl Sci. 2021;14(2):712-719.",
    "doi:10.1111/cts.12934."
  )
  vignette <- "Andrews_2021_artefenomel"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- "depot"

  compartmentData <- list(
    depot = list(analyte = "artefenomel", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "artefenomel", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "artefenomel", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "artefenomel", units = "mg", specimen = "tissue", verified = TRUE),
    parasites = list(
      analyte = "Plasmodium falciparum blood-stage parasites (qPCR)",
      units = "parasites/mL",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed per subject. Allometric scaling of clearance with a fixed",
        "exponent of 0.75 (Results 'Pharmacokinetic model', Table 1). The paper",
        "does not state the reference weight; 70 kg is assumed (2-2-4 cohort",
        "median 68.1 kg, Table S1)."
      ),
      source_name = "weight"
    ),
    DOSE_ARTEFENOMEL_MG = list(
      description = "Administered single oral artefenomel dose",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed per subject (100, 200 or 500 mg). Relative bioavailability",
        "takes a proportional shift at doses >= 200 mg against the 100 mg",
        "reference: F = 1 + cov_dose200_fdepot (Table 1 'F1')."
      ),
      source_name = "dose group"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 24L,
    n_studies = 1L,
    age_range = "20-34 years (McCarthy 2016 Table S1; not tabulated in Andrews 2021)",
    weight_range = "53.9-97.6 kg (McCarthy 2016 Table S1; not tabulated in Andrews 2021)",
    sex_female_pct = 50,
    disease_state = paste(
      "Healthy volunteers inoculated intravenously with about 1800",
      "P. falciparum-infected erythrocytes (induced blood-stage malaria)"
    ),
    dose_range = "Single oral dose 168 h after inoculation: 100, 200 or 500 mg (n = 8 each)",
    regions = "Australia (QIMR Berghofer; ACTRN12612000814875)",
    notes = paste(
      "All 24 subjects of the McCarthy 2016 single-dose-per-cohort IBSM study.",
      "Andrews 2021 took the final 2-2-4 PK/PD model, fitted it to the full",
      "study data and re-estimated the PD parameters only (Methods 'Model",
      "comparison'); the PK parameters, the PK residual error, Gamma, the",
      "baseline parasite count, alpha and phi are those of the 2-2-4 model.",
      "Age and body-weight ranges of the full study are from McCarthy 2016."
    )
  )

  ini({
    # ---- PK: Table 1 (2-2-4 cohort) ---------------------------------------
    lka <- log(0.271); label("First-order absorption rate constant ka (1/h)") # Table 1 'Ka: absorption rate, 1/h' = 0.271 (RSE 10.6%)
    lcl <- log(86.9); label("Apparent clearance CL at 70 kg and the 100 mg reference bioavailability (L/h)") # Table 1 'CL: clearance, L/h' = 86.9 (RSE 11.6%)
    lvc <- log(72.8); label("Apparent central volume V2 (L)") # Table 1 'V2: volume of central compartment, L' = 72.8 (RSE 22.2%)
    lq <- log(12.8); label("Apparent intercompartmental clearance Q3, central to first peripheral (L/h)") # Table 1 'Q3' = 12.8 (RSE 13.4%)
    lvp <- log(2530); label("Apparent first peripheral volume V3 (L)") # Table 1 'V3: volume of first peripheral compartment, L' = 2530 (RSE 27.2%)
    lq2 <- log(27.6); label("Apparent intercompartmental clearance Q4, central to second peripheral (L/h)") # Table 1 'Q4' = 27.6 (RSE 19.7%)
    lvp2 <- log(280); label("Apparent second peripheral volume V4 (L)") # Table 1 'V4: volume of second peripheral compartment, L' = 280 (RSE 18.5%)
    ld1 <- log(3.00); label("Duration of the zero-order input into the gut depot D1 (h)") # Table 1 'D1: duration of zero-order input, hours' = 3.00 (RSE 10.0%)
    cov_dose200_fdepot <- 0.694; label("Proportional shift in relative bioavailability at doses >= 200 mg vs the 100 mg reference (unitless)") # Table 1 'F1: proportional shift in relative bioavailability for 200 and 500 mg' = 0.694 (RSE 27.1%)
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on clearance (unitless)") # Table 1 'CL: exponent of weight on CL' = 0.750 FIXED

    # ---- PD: Table 3 'Full study' column and Table S3; fixed terms as Table 2
    lkgrow <- log(0.00920); label("First-order parasite growth rate constant Kg (1/h)") # Table S3 'Kg' = 0.00920 (RSE 7.34%); Table 3 'Full study' 0.0092
    lec50 <- log(21.2); label("Artefenomel concentration at half the maximum parasite death rate EC50 (ng/mL)") # Table S3 'EC50' = 21.2 (RSE 81.2%); Table 3 'Full study' 21.2
    hill <- fixed(1); label("Hill coefficient gamma of the concentration-kill relationship (unitless)") # Table S3 'Gamma: steepness parameter' = 1.00 FIXED
    lemax <- log(0.163); label("Maximum drug-induced parasite death rate Emax (1/h)") # Table S3 'Emax' = 0.163 (RSE 11.9%); Table 3 'Full study' 0.163
    lrbase_parasites <- fixed(log(1800 / 5000)); label("Parasite concentration at inoculation, time 0 (parasites/mL)") # Table 2 'Parasite count at baseline, parasites/mL' = 1800/5000 FIXED (1800 parasites in 5 L extracellular fluid; Results)
    ltsmax_parasites <- fixed(log(1e6)); label("Ceiling alpha of the generalized Gompertz parasite growth (parasites/mL)") # Supplement text: alpha set to 1x10^6 parasites/mL (Figure 3 prints 500000000; see vignette)
    lgamma_parasites <- fixed(log(0.1)); label("Deceleration (shape) exponent phi of the generalized Gompertz parasite growth (unitless)") # Figure 3 'phi: deceleration value, fixed to 0.1'; Supplement text 'fixed to 0.1'

    # ---- IIV: %CV = 100 * sqrt(omega^2) (cross-checked against Table 3) ------
    etalcl ~ 0.052441 # Table 1 CL IIV 22.9 %CV; 0.229^2
    etalvp2 ~ 0.2704 # Table 1 V4 IIV 52.0 %CV; 0.520^2
    etalrbase_parasites ~ 3.29 # Table 3 'Full study' IIV on baseline parasite count = 3.29; Table S3 181 %CV
    etalec50 ~ 5.35 # Table 3 'Full study' IIV on EC50 = 5.35; Table S3 231 %CV
    etalemax ~ 0.0627 # Table 3 'Full study' IIV on Emax = 0.0627; Table S3 25.0 %CV

    # ---- Residual error ----------------------------------------------------
    propSd <- fixed(0.273); label("Proportional residual error on artefenomel concentration (fraction)") # Table S3 'Pharmacokinetic residual variability' = 0.0747 FIXED (variance), 27.3 %CV
    expSd_parasites <- 0.520; label("Log-scale additive residual error on parasite count, SD in natural-log units (unitless)") # Table S3 'Pharmacodynamic residual variability' = 0.271 (variance), 0.520 SD
  })
  model({
    # ---- Individual PK parameters ------------------------------------------
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    q2 <- exp(lq2)
    vp2 <- exp(lvp2 + etalvp2)
    d1 <- exp(ld1)

    # Results 'Pharmacokinetic model': proportional shift in F for doses >= 200 mg
    fdepot <- 1
    if (DOSE_ARTEFENOMEL_MG >= 200) fdepot <- 1 + cov_dose200_fdepot

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # ---- Individual PD parameters ------------------------------------------
    kgrow <- exp(lkgrow)
    ec50 <- exp(lec50 + etalec50)
    emax <- exp(lemax + etalemax)
    rbase_parasites <- exp(lrbase_parasites + etalrbase_parasites)
    tsmax_parasites <- exp(ltsmax_parasites)
    gamma_parasites <- exp(lgamma_parasites)

    # ---- PK: zero-order input (D1) into the gut, first-order to central ----
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1 -
      k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2
    f(depot) <- fdepot
    dur(depot) <- d1

    # Dose in mg and volume in L give mg/L; x 1000 gives ng/mL.
    Cc <- 1000 * central / vc

    # ---- PD: Figure 3 -------------------------------------------------------
    #   NETG = Kg/phi * P * (1 - (P/alpha)^phi)
    #   NETD = Emax * C^gamma / (EC50^gamma + C^gamma) * P
    #   dP/dt = NETG - NETD; P(0) = inoculum / 5 L at the time of inoculation
    # The floor at 0 only keeps the fractional power real when the integrator
    # undershoots a cleared (about 1e-9 parasites/mL) state below zero.
    netg <- kgrow / gamma_parasites * parasites * (1 - (max(parasites, 0) / tsmax_parasites)^gamma_parasites)
    netd <- emax * Cc^hill / (ec50^hill + Cc^hill) * parasites
    d/dt(parasites) <- netg - netd
    parasites(0) <- rbase_parasites

    Cc ~ prop(propSd)
    parasites ~ lnorm(expSd_parasites)
  })
}
