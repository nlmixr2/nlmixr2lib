Mohamed_2020_upadacitinib_pstat5 <- function() {
  description <- "Direct-effect sigmoid Emax exposure-response model for the inhibition of ex vivo IL-7-induced STAT5 phosphorylation (pSTAT5, a whole-blood flow-cytometry readout of JAK1/JAK3 activity, arbitrary fluorescence units) by upadacitinib and tofacitinib in healthy adults and adults with rheumatoid arthritis (Mohamed 2020). Intercept with an additive between-subject effect and a linear placebo drift in time since first dose (additive between-subject effect on the slope), a common Emax fixed to minus the typical intercept (100% inhibition), a common Hill coefficient and drug-specific EC50s. Driven by typical-value oral PK layers for upadacitinib (two-compartment with absorption lag) and tofacitinib (one-compartment)."
  reference <- paste(
    "Mohamed M-EF, Beck D, Camp HS, Othman AA. Preferential Inhibition of JAK1 Relative to JAK3 by Upadacitinib:",
    "Exposure-Response Analyses of Ex Vivo Data From 2 Phase 1 Clinical Trials and Comparison to Tofacitinib.",
    "J Clin Pharmacol. 2020;60(2):188-197. doi:10.1002/jcph.1513.",
    "Correction (adds co-author Jeffrey Voss; no change to any value): J Clin Pharmacol. 2020;60:551. doi:10.1002/jcph.1597.",
    "PK layer: Vc/Vp split, Q, ka and lag time of upadacitinib from Klunder B, Mohamed M-EF, Othman AA. Clin Pharmacokinet. 2018;57(8):977-988. doi:10.1007/s40262-017-0605-6."
  )
  vignette <- "Mohamed_2020_upadacitinib_pstat"
  units <- list(time = "h", dosing = "mg", concentration = "nM")
  dosing <- c("depot", "depot_tofacitinib")

  covariateData <- list(
    DIS_HEALTHY = list(
      description = "Healthy-participant cohort indicator (1 = healthy adult, 0 = adult with rheumatoid arthritis).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (adult with rheumatoid arthritis on background methotrexate, Study 2 Part 2).",
      notes = "Enters only the upadacitinib PK layer: apparent oral clearance is 45 L/h in healthy subjects and 36 L/h in subjects with RA (Mohamed 2020 Methods, 'Pharmacokinetic Models for Upadacitinib and Tofacitinib'). The PD parameters do not depend on population: subject population was tested on upadacitinib EC50 and was not significant (Discussion).",
      source_name = "population (healthy / RA)"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "upadacitinib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "upadacitinib", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "upadacitinib", units = "mg", specimen = "plasma", verified = TRUE),
    depot_tofacitinib = list(analyte = "tofacitinib", units = "mg", specimen = "administration site", verified = TRUE),
    central_tofacitinib = list(analyte = "tofacitinib", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 100,
    n_studies = 2,
    age_range = "18-55 years (tofacitinib cohort, Study 2 Part 3); phase 1 healthy adults and adults with RA otherwise (demographics not tabulated in this paper)",
    weight_range = "not reported (tofacitinib cohort BMI 19-29 kg/m^2)",
    disease_state = "90 healthy volunteers and 10 adults with mild to moderate rheumatoid arthritis on background methotrexate (10-25 mg/week). 68 received upadacitinib, 23 placebo and 9 tofacitinib.",
    dose_range = "Upadacitinib immediate-release 1-48 mg single dose (Study 1), 3-24 mg BID for 14 days (Study 2 Part 1, healthy) or 6-24 mg BID for 26 days (Study 2 Part 2, RA); tofacitinib 5 mg BID for 14 days (Study 2 Part 3); placebo.",
    regions = "United States (phase 1 units).",
    notes = "Ex vivo whole-blood samples before and 1, 6 and 12 h after dosing on day 1 and day 14 (healthy) or days 3 and 28 (RA) (Mohamed 2020 Methods and Table 1). Covariates screened on placebo effect and EC50: RA population, age, weight, BMI, BSA, baseline IL-6-induced pSTAT3, sex and race; none was retained in the IL-7 model (Results)."
  )

  paper_specific_compartments <- c("phospho_stat5_il7")

  ini({
    # Upadacitinib PK layer (typical values; the PD fit used individual Bayes
    # PK estimates, and no PK variability is printed).
    lcl <- fixed(log(36)); label("Upadacitinib apparent oral clearance CL/F, RA patients (L/h)") # Mohamed 2020 Methods: CL/F 36 L/h in subjects with RA
    cov_dis_healthy_cl <- fixed(log(45 / 36)); label("Log ratio of upadacitinib CL/F, healthy vs RA (unitless)") # Mohamed 2020 Methods: CL/F 45 L/h in healthy subjects vs 36 L/h in RA
    lvc <- fixed(log(218 * 146 / (146 + 64.3))); label("Upadacitinib apparent central volume Vc/F (L)") # Mohamed 2020 Methods: Vss/F 218 L, split in the Klunder 2017 Table 3 ratio Vc 146 : Vp 64.3
    lvp <- fixed(log(218 * 64.3 / (146 + 64.3))); label("Upadacitinib apparent peripheral volume Vp/F (L)") # Mohamed 2020 Methods: Vss/F 218 L, split in the Klunder 2017 Table 3 ratio Vc 146 : Vp 64.3
    lq <- fixed(log(3.23)); label("Upadacitinib apparent intercompartmental clearance Q/F (L/h)") # Not printed in Mohamed 2020; Klunder 2017 Table 3 Q/F = 3.23 L/h (Mohamed 2020 ref 28)
    lka <- fixed(log(12.3)); label("Upadacitinib first-order absorption rate constant (1/h)") # Not printed in Mohamed 2020; Klunder 2017 Table 3 Ka = 12.3 1/h (Mohamed 2020 ref 28)
    ltlag <- fixed(log(0.48)); label("Upadacitinib absorption lag time (h)") # Not printed in Mohamed 2020 (lag named in Methods); Klunder 2017 Table 3 ALAG1 = 0.48 h

    # Tofacitinib PK layer (typical values)
    lcl_tofacitinib <- fixed(log(34.9)); label("Tofacitinib apparent oral clearance CL/F (L/h)") # Mohamed 2020 Methods: CL/F 34.9 L/h
    lvc_tofacitinib <- fixed(log(110)); label("Tofacitinib apparent volume V/F (L)") # Mohamed 2020 Methods: steady-state apparent volume 110 L (one-compartment model)
    lka_tofacitinib <- fixed(log(2.0)); label("Tofacitinib first-order absorption rate constant (1/h)") # Not printed; back-solved from the Mohamed 2020 Results day-14 NCA (median tmax 1 h, mean Ctrough 1.23 ng/mL) with CL/F 34.9 L/h and V/F 110 L

    # IL-7-induced pSTAT5 exposure-response (Mohamed 2020 Table 2)
    e0 <- 23; label("Intercept: typical drug-free IL-7-induced pSTAT5 at the first dose (unitless)") # Table 2 IL-7: Intercept (AU) = 23 (RSE 3.4%)
    slope_placebo <- -0.009; label("Linear placebo slope in time since first dose; AU/h (1/h)") # Table 2 IL-7: Slope of placebo effect = -0.009 AU/h (RSE 25%)
    lec50 <- log(125); label("Upadacitinib EC50 (nM)") # Table 2 IL-7: EC50 for upadacitinib = 125 nM (RSE 9.4%)
    lec50_tofacitinib <- log(79); label("Tofacitinib EC50 (nM)") # Table 2 IL-7: EC50 for tofacitinib = 79 nM (RSE 16%)
    hill <- 1.3; label("Hill coefficient, common to both drugs (unitless)") # Table 2 IL-7: Hill factor = 1.3 (RSE 10%)

    etae0 ~ 31.36 # Table 2 IL-7: SD of additive ISV of intercept and residual error = 5.6 AU (RSE 3.3%); 5.6^2
    etaslope_placebo ~ 0.000064 # Table 2 IL-7: SD of additive ISV of slope of placebo effect = 0.008 AU/h (RSE 20%); 0.008^2

    addSd_phospho_stat5_il7 <- 5.6; label("Additive residual SD of IL-7-induced pSTAT5 (unitless)") # Table 2 IL-7: SD of additive ISV of intercept and residual error = 5.6 AU, shared with the intercept ISV; additive-only residual error (Results)
  })

  model({
    # Molecular weights of the free bases (g/mol); they reproduce the paper's
    # nM <-> ng/mL conversions (125 nM = 47.7 ng/mL; 79 nM = 24.7 ng/mL).
    mw_upadacitinib <- 380.37
    mw_tofacitinib <- 312.37

    # Upadacitinib PK
    cl <- exp(lcl + cov_dis_healthy_cl * DIS_HEALTHY)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)
    ka <- exp(lka)
    tlag <- exp(ltlag)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Tofacitinib PK
    cl_tofacitinib <- exp(lcl_tofacitinib)
    vc_tofacitinib <- exp(lvc_tofacitinib)
    ka_tofacitinib <- exp(lka_tofacitinib)
    kel_tofacitinib <- cl_tofacitinib / vc_tofacitinib

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(depot_tofacitinib) <- -ka_tofacitinib * depot_tofacitinib
    d/dt(central_tofacitinib) <- ka_tofacitinib * depot_tofacitinib - kel_tofacitinib * central_tofacitinib

    alag(depot) <- tlag

    # Plasma concentrations in nM: mg/L * 1e6 / (g/mol)
    Cc <- central / vc * 1e6 / mw_upadacitinib
    Cc_tofacitinib <- central_tofacitinib / vc_tofacitinib * 1e6 / mw_tofacitinib

    # Exposure-response: intercept with a linear placebo drift in time since
    # the first dose (Eq. 2; t must be 0 at the first dose) plus a sigmoid Emax
    # drug effect. Emax is the negative of the TYPICAL intercept (Table 2: -23,
    # fixed).
    ec50 <- exp(lec50)
    ec50_tofacitinib <- exp(lec50_tofacitinib)
    emax <- -e0
    rbase <- e0 + etae0
    slope_placebo_i <- slope_placebo + etaslope_placebo
    # Each study subject received one drug; the sum of potency-normalised
    # concentrations reduces exactly to C^h / (EC50^h + C^h) for either drug alone.
    conc_norm <- Cc / ec50 + Cc_tofacitinib / ec50_tofacitinib
    phospho_stat5_il7 <- rbase + slope_placebo_i * t + emax * conc_norm^hill / (1 + conc_norm^hill)
    phospho_stat5_il7 ~ add(addSd_phospho_stat5_il7)
  })
}
