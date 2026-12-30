Lill_2022_oral2cmt_malariaBliss <- function() {
  description <- paste(
    "Methodology reference. Population PK/PD model of a HYPOTHETICAL",
    "single-dose two-drug antimalarial combination in children, the malaria",
    "case example of Lill 2022 (confidence-level response surfaces for",
    "combination dosing; fastIsoboles / aggregateIsoboles algorithms). The",
    "authors state that all parameter and covariate values were obfuscated",
    "('changed to be unrecognizable and not associated with any real drugs,",
    "but still realistic'), so there is no named molecule and every value is",
    "an author-chosen constant encoded with fixed(). Each compound (drugx1,",
    "drugx2; 'Drug1' / 'Drug2' or 'compound one / two' in the source) has",
    "first-order absorption with a lag time into a two-compartment",
    "disposition model with linear elimination and allometric body-weight",
    "scaling referenced to 71.2 kg; drug 1 absorption rate and clearance",
    "also depend on the adult-equivalent dose normalised by WT^0.75. The",
    "natural-log blood parasitaemia (parasites/mL) grows at a constant net",
    "rate and is killed at a rate given by an Emax-sigmoid effect of each",
    "drug combined by the empirical Bliss independence model modified for",
    "unequal maximal kill rates (Wicha 2017 form; interaction gamma = 1).",
    "The clinical read-out is cure, parasitaemia below 10 parasites/mL",
    "(log_parasites < log(10)) at day 28 after the single dose."
  )
  reference <- paste(
    "Lill D, Kuemmel A, Mitov V, Kaschek D, Gobeau N, Schmidt H, Timmer J.",
    "Efficient simulation of",
    "clinical target response surfaces. CPT Pharmacometrics Syst Pharmacol.",
    "2022;11(4):512-523. doi:10.1002/psp4.12779. PMCID PMC9007598.",
    "Structure and values from Supplementary Text S2 (equations table and",
    "parameter table) and from the authors' deposited IQRtools model",
    "(SI-Code/01-Models/01-Malaria/Model.txt, Parameters.xlsx, Covariates.csv,",
    "EquivalentDoseInfo.csv and 02-Scripts/Resources/",
    "generateEventTable_malariaModel.R), published as Supplementary Material 4",
    "and at https://github.com/IntiQuan/populationIsoboles."
  )
  vignette <- "Lill_2022_combination_response_surfaces"
  units <- list(
    time = "h",
    dosing = "mg (actual administered dose of each compound)",
    concentration = "mg/L (= ug/mL) for Cc_drugx1 / Cc_drugx2; log_parasites is ln(parasites/mL)"
  )
  dosing <- c("depot_drugx1", "depot_drugx2")

  paper_specific_parameters <- c("gamma_bliss")

  compartmentData <- list(
    depot_drugx1 = list(
      analyte = "hypothetical compound 1",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central_drugx1 = list(analyte = "hypothetical compound 1", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_drugx1 = list(
      analyte = "hypothetical compound 1",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    depot_drugx2 = list(
      analyte = "hypothetical compound 2",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central_drugx2 = list(analyte = "hypothetical compound 2", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_drugx2 = list(
      analyte = "hypothetical compound 2",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    log_parasites = list(
      analyte = "asexual Plasmodium blood-stage parasitaemia",
      units = "ln(parasites/mL)",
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
        "Time-fixed baseline weight (source column WT0). Allometric",
        "scaling (WT/71.2)^0.75 on CL and Q and (WT/71.2)^1 on Vc and Vp",
        "of both compounds (Text S2 parameter table). Also enters the",
        "drug 1 dose covariate as DOSE_DRUGX1_MG / WT^0.75. The deposited",
        "covariate file holds 356 children of 15.1-22.2 kg (median 17.6 kg)."
      ),
      source_name = "WT0"
    ),
    PARA = list(
      description = "Baseline asexual Plasmodium parasitaemia at the time of dosing",
      units = "parasites/uL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed. Seeds the parasite state: log_parasites(0) =",
        "log(PARA * 1000), i.e. natural log of parasites/mL. The source",
        "supplies this directly as PLbase = ln(parasites/mL) (deposited",
        "Covariates.csv, 13.0-19.7, median 16.7, i.e. about 440 to",
        "360,000 parasites/uL); PARA = exp(PLbase) / 1000."
      ),
      source_name = "PLbase"
    ),
    DOSE_DRUGX1_MG = list(
      description = "Adult-equivalent single dose of hypothetical compound 1",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The NOMINAL adult-equivalent dose, before the weight-band dose",
        "reduction that turns it into the administered amount. The deposited",
        "event-table generator computes AUC1 = AMT_AE / WT0^0.75 from it and",
        "multiplies the individual ka and CL of compound 1 by",
        "(AUC1 / 7.37021451809472)^beta (beta = -0.4 on ka, -0.35 on CL).",
        "For children of 15-24 kg the administered dose is 0.5 x this value",
        "(EquivalentDoseInfo.csv bands: < 35 kg 0.75, < 24 kg 0.5,",
        "< 15 kg 0.375, < 10 kg 0.25). Set to 0 when compound 1 is not",
        "given; the dose term is then switched off because ka and CL of a",
        "compound that is never dosed do not matter."
      ),
      source_name = "AMT (ADM = 1) in generateEventTable_malariaModel.R"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Present in the deposited Covariates.csv (1-6 years) but used by no parameter of the model."
    )
  )

  population <- list(
    species = "human (hypothetical; methodology paper with obfuscated parameter values, not a fit of any named molecule)",
    n_subjects = 356L,
    n_studies = NA_integer_,
    age_range = "1-6 years (deposited covariate file)",
    weight_range = "15.1-22.2 kg (deposited covariate file)",
    disease_state = "Uncomplicated Plasmodium falciparum malaria (blood-stage parasitaemia 440-360,000 parasites/uL at dosing)",
    dose_range = paste(
      "Single oral dose of each compound at t = 0. The isobole grid spans",
      "0-10,240 mg (compound 1) and 0-5,120 mg (compound 2) adult-equivalent",
      "dose; the paper's figures relabel these axes to 0-1000 mg, on which",
      "the hypothetical maximum feasible dose is 800 mg for each compound."
    ),
    regions = NA_character_,
    scope_note = paste(
      "Filed under inst/modeldb/pharmacodynamics/ (not specificDrugs/)",
      "because there is no named drug: Text S2 states that the values were",
      "obfuscated from a real, preclinical-plus-clinical parameterisation",
      "so that they are not associated with any real drug."
    ),
    notes = paste(
      "The 356-subject covariate file is the virtual population the authors",
      "resampled for each simulated population (750 populations of 1500",
      "subjects for Figure 5). Parameter-uncertainty (RSE) values in Text S2",
      "drive the population-ensemble layer of the method and are not part",
      "of this model."
    )
  )

  paper_specific_compartments <- c("log_parasites")

  ini({
    # All values come from the Text S2 parameter table, identical to the
    # 'estimates' sheet of the deposited Parameters.xlsx. The authors
    # obfuscated them, so they are author-chosen constants and all fixed().

    # ---- Compound 1 PK ----
    lfdepot_drugx1 <- fixed(log(1)); label("Relative bioavailability of compound 1 (fraction)")  # Text S2 'Fabs1x1 = 1 (0)'
    lka_drugx1 <- fixed(log(0.2)); label("Absorption rate constant of compound 1 (1/h)")  # Text S2 'kax1 = 0.2 (3)'
    ltlag_drugx1 <- fixed(log(0.4)); label("Absorption lag time of compound 1 (h)")  # Text S2 'Tlag1 = 0.4 (1.5)'
    lcl_drugx1 <- fixed(log(70)); label("Apparent clearance of compound 1 at 71.2 kg and the reference dose covariate (L/h)")  # Text S2 'CLx1 = 70 (4.5)'
    lvc_drugx1 <- fixed(log(85)); label("Apparent central volume of compound 1 at 71.2 kg (L)")  # Text S2 'Vcx1 = 85 (9)'
    lq_drugx1 <- fixed(log(10)); label("Apparent intercompartmental clearance of compound 1 at 71.2 kg (L/h)")  # Text S2 'Q1x1 = 10 (3.5)'
    lvp_drugx1 <- fixed(log(1000)); label("Apparent peripheral volume of compound 1 at 71.2 kg (L)")  # Text S2 'Vp1x1 = 1000 (5.5)'
    cov_dose_ka_drugx1 <- fixed(-0.4); label("Exponent of the weight-normalised dose (AUC1) on compound 1 ka (unitless)")  # Text S2 'beta_kax1(AUC1) = -0.4 (8)'
    cov_dose_cl_drugx1 <- fixed(-0.35); label("Exponent of the weight-normalised dose (AUC1) on compound 1 CL (unitless)")  # Text S2 'beta_CLx1(AUC1) = -0.35 (15)'
    cov_wt_cl_q_drugx1 <- fixed(0.75); label("Allometric exponent of WT on compound 1 CL and Q (unitless)")  # Text S2 'beta_CLx1(WT0) = 0.75 (0)', 'beta_Q1x1(WT0) = 0.75 (0)'
    cov_wt_vc_vp_drugx1 <- fixed(1); label("Allometric exponent of WT on compound 1 Vc and Vp (unitless)")  # Text S2 'beta_Vcx1(WT0) = 1 (0)', 'beta_Vp1x1(WT0) = 1 (0)'

    # ---- Compound 2 PK ----
    lfdepot_drugx2 <- fixed(log(1)); label("Relative bioavailability of compound 2 (fraction)")  # Text S2 'Fabs1x2 = 1 (0)'
    lka_drugx2 <- fixed(log(0.08)); label("Absorption rate constant of compound 2 (1/h)")  # Text S2 'kax2 = 0.08 (7)'
    ltlag_drugx2 <- fixed(log(0.4)); label("Absorption lag time of compound 2 (h)")  # Text S2 'Tlag2 = 0.4 (2)'
    lcl_drugx2 <- fixed(log(70)); label("Apparent clearance of compound 2 at 71.2 kg (L/h)")  # Text S2 'CLx2 = 70 (7.5)'
    lvc_drugx2 <- fixed(log(550)); label("Apparent central volume of compound 2 at 71.2 kg (L)")  # Text S2 'Vcx2 = 550 (10)'
    lq_drugx2 <- fixed(log(300)); label("Apparent intercompartmental clearance of compound 2 at 71.2 kg (L/h)")  # Text S2 'Q1x2 = 300 (7)'
    lvp_drugx2 <- fixed(log(30000)); label("Apparent peripheral volume of compound 2 at 71.2 kg (L)")  # Text S2 'Vp1x2 = 30000 (7)'
    cov_wt_cl_q_drugx2 <- fixed(0.75); label("Allometric exponent of WT on compound 2 CL and Q (unitless)")  # Text S2 'beta_CLx2(WT0) = 0.75 (0)', 'beta_Q1x2(WT0) = 0.75 (0)'
    cov_wt_vc_vp_drugx2 <- fixed(1); label("Allometric exponent of WT on compound 2 Vc and Vp (unitless)")  # Text S2 'beta_Vcx2(WT0) = 1 (0)', 'beta_Vp1x2(WT0) = 1 (0)'

    # ---- Parasite dynamics and drug effect ----
    lkgrow <- fixed(log(0.065)); label("Net parasite growth rate (1/h)")  # Text S2 'GR = 0.065 (6)'
    lemax_drugx1 <- fixed(log(0.19)); label("Maximum parasite kill rate of compound 1 (1/h)")  # Text S2 'EMAXx1 = 0.19 (4.5)'
    lec50_drugx1 <- fixed(log(0.004)); label("Compound 1 concentration giving half the maximum kill rate (mg/L)")  # Text S2 'EC50x1 = 0.004 (30)'; Parameters.xlsx unit ug/mL
    lhill_drugx1 <- fixed(log(3)); label("Hill coefficient of compound 1 (unitless)")  # Text S2 'hillx1 = 3 (15)'
    lemax_drugx2 <- fixed(log(0.26)); label("Maximum parasite kill rate of compound 2 (1/h)")  # Text S2 'EMAXx2 = 0.26 (3)'
    lec50_drugx2 <- fixed(log(0.0085)); label("Compound 2 concentration giving half the maximum kill rate (mg/L)")  # Text S2 'EC50x2 = 0.0085 (20)'; Parameters.xlsx unit ug/mL
    lhill_drugx2 <- fixed(log(6)); label("Hill coefficient of compound 2 (unitless)")  # Text S2 'hillx2 = 6 (15)'
    gamma_bliss <- fixed(1); label("Bliss independence interaction parameter, 1 = Bliss independence (unitless)")  # Text S2 'Gamma = 1 (1.5)'; 'The interaction parameter gamma was set to gamma = 1'

    # ---- IIV ----
    # IQRtools reports log-normal IIV as omega, the SD of eta, so each
    # variance is omega^2.
    etalka_drugx1 ~ fixed(0.0064)  # omega 0.08; Text S2 'omega(kax1) = 0.08 (40)'
    # corr(CLx1, Vcx1) = -2e-04: covariance = -0.0002 * 0.35 * 0.7 = -4.9e-05
    etalcl_drugx1 + etalvc_drugx1 ~ fix(0.1225, -4.9e-05, 0.49)  # omega 0.35 and 0.7; Text S2 'omega(CLx1) = 0.35', 'omega(Vcx1) = 0.7', 'corr(CLx1,Vcx1) = -2e-04'
    etalq_drugx1 ~ fixed(0.0025)  # omega 0.05; Text S2 'omega(Q1x1) = 0.05 (0)'
    etalvp_drugx1 ~ fixed(0.3025)  # omega 0.55; Text S2 'omega(Vp1x1) = 0.55 (15)'
    etaltlag_drugx1 ~ fixed(0.01)  # omega 0.1; Text S2 'omega(Tlag1) = 0.1 (15)'
    etalka_drugx2 ~ fixed(0.2025)  # omega 0.45; Text S2 'omega(kax2) = 0.45 (10)'
    # corr(CLx2, Vcx2) = 1 makes the 2 x 2 block singular, so one eta drives
    # both; Vc uses it scaled by omega(Vcx2) / omega(CLx2) = 0.7 / 0.65 in model().
    etalcl_drugx2 ~ fixed(0.4225)  # omega 0.65; Text S2 'omega(CLx2) = 0.65 (8.5)', 'omega(Vcx2) = 0.7 (10)', 'corr(CLx2,Vcx2) = 1 (5)'
    etalq_drugx2 ~ fixed(0.36)  # omega 0.6; Text S2 'omega(Q1x2) = 0.6 (9)'
    etalvp_drugx2 ~ fixed(0.36)  # omega 0.6; Text S2 'omega(Vp1x2) = 0.6 (9)'
    etaltlag_drugx2 ~ fixed(0.0225)  # omega 0.15; Text S2 'omega(Tlag2) = 0.15 (10)'
    etalemax_drugx1 ~ fixed(0.0025)  # omega 0.05; Text S2 'omega(EMAXx1) = 0.05 (0)'
    etalec50_drugx1 ~ fixed(0.09)  # omega 0.3; Text S2 'omega(EC50x1) = 0.3 (0)'
    etalemax_drugx2 ~ fixed(0.0025)  # omega 0.05; Text S2 'omega(EMAXx2) = 0.05 (0)'
    etalec50_drugx2 ~ fixed(0.09)  # omega 0.3; Text S2 'omega(EC50x2) = 0.3 (0)'

    # ---- Residual error ----
    # The source is a simulation model whose read-out is the true state; it
    # defines no residual error.
    addSd <- fixed(0); label("Additive residual error on ln(parasites/mL), not defined in the source (unitless)")  # not in Text S2 or the deposited Model.txt
  })
  model({
    # ---- Compound 1 dose covariate (generateEventTable_malariaModel.R) ----
    # AUC1 = adult-equivalent dose / WT^0.75, reference 7.37021451809472.
    # Switched off when compound 1 is not given (0^-0.4 would be infinite).
    fdose_ka_drugx1 <- 1
    fdose_cl_drugx1 <- 1
    if (DOSE_DRUGX1_MG > 0) {
      auc1 <- DOSE_DRUGX1_MG / WT^0.75
      fdose_ka_drugx1 <- (auc1 / 7.37021451809472)^cov_dose_ka_drugx1
      fdose_cl_drugx1 <- (auc1 / 7.37021451809472)^cov_dose_cl_drugx1
    }

    # ---- Individual PK parameters, compound 1 ----
    fdepot_drugx1 <- exp(lfdepot_drugx1)
    ka_drugx1 <- exp(lka_drugx1 + etalka_drugx1) * fdose_ka_drugx1
    tlag_drugx1 <- exp(ltlag_drugx1 + etaltlag_drugx1)
    cl_drugx1 <- exp(lcl_drugx1 + etalcl_drugx1) * (WT / 71.2)^cov_wt_cl_q_drugx1 * fdose_cl_drugx1
    vc_drugx1 <- exp(lvc_drugx1 + etalvc_drugx1) * (WT / 71.2)^cov_wt_vc_vp_drugx1
    q_drugx1 <- exp(lq_drugx1 + etalq_drugx1) * (WT / 71.2)^cov_wt_cl_q_drugx1
    vp_drugx1 <- exp(lvp_drugx1 + etalvp_drugx1) * (WT / 71.2)^cov_wt_vc_vp_drugx1

    # ---- Individual PK parameters, compound 2 ----
    fdepot_drugx2 <- exp(lfdepot_drugx2)
    ka_drugx2 <- exp(lka_drugx2 + etalka_drugx2)
    tlag_drugx2 <- exp(ltlag_drugx2 + etaltlag_drugx2)
    cl_drugx2 <- exp(lcl_drugx2 + etalcl_drugx2) * (WT / 71.2)^cov_wt_cl_q_drugx2
    # corr(CLx2, Vcx2) = 1: the Vc eta is the CL eta times 0.7 / 0.65
    vc_drugx2 <- exp(lvc_drugx2 + etalcl_drugx2 * 0.7 / 0.65) * (WT / 71.2)^cov_wt_vc_vp_drugx2
    q_drugx2 <- exp(lq_drugx2 + etalq_drugx2) * (WT / 71.2)^cov_wt_cl_q_drugx2
    vp_drugx2 <- exp(lvp_drugx2 + etalvp_drugx2) * (WT / 71.2)^cov_wt_vc_vp_drugx2

    # ---- Individual PD parameters ----
    kgrow <- exp(lkgrow)
    emax_drugx1 <- exp(lemax_drugx1 + etalemax_drugx1)
    ec50_drugx1 <- exp(lec50_drugx1 + etalec50_drugx1)
    hill_drugx1 <- exp(lhill_drugx1)
    emax_drugx2 <- exp(lemax_drugx2 + etalemax_drugx2)
    ec50_drugx2 <- exp(lec50_drugx2 + etalec50_drugx2)
    hill_drugx2 <- exp(lhill_drugx2)

    # ---- PK ODEs (Text S2 equations table) ----
    d/dt(depot_drugx1) <- -ka_drugx1 * depot_drugx1
    d/dt(central_drugx1) <- ka_drugx1 * depot_drugx1 -
      q_drugx1 / vc_drugx1 * central_drugx1 + q_drugx1 / vp_drugx1 * peripheral1_drugx1 -
      cl_drugx1 / vc_drugx1 * central_drugx1
    d/dt(peripheral1_drugx1) <- q_drugx1 / vc_drugx1 * central_drugx1 - q_drugx1 / vp_drugx1 * peripheral1_drugx1

    d/dt(depot_drugx2) <- -ka_drugx2 * depot_drugx2
    d/dt(central_drugx2) <- ka_drugx2 * depot_drugx2 -
      q_drugx2 / vc_drugx2 * central_drugx2 + q_drugx2 / vp_drugx2 * peripheral1_drugx2 -
      cl_drugx2 / vc_drugx2 * central_drugx2
    d/dt(peripheral1_drugx2) <- q_drugx2 / vc_drugx2 * central_drugx2 - q_drugx2 / vp_drugx2 * peripheral1_drugx2

    f(depot_drugx1) <- fdepot_drugx1
    alag(depot_drugx1) <- tlag_drugx1
    f(depot_drugx2) <- fdepot_drugx2
    alag(depot_drugx2) <- tlag_drugx2

    Cc_drugx1 <- central_drugx1 / vc_drugx1
    Cc_drugx2 <- central_drugx2 / vc_drugx2

    # ---- Drug effect (deposited Model.txt) ----
    # Model.txt adds yps = 1e-6 mg/L to each concentration inside the Hill
    # term (a guard against 0^hill); the effect at zero drug is < 2e-8.
    eff_drugx1 <- (Cc_drugx1 + 1e-6)^hill_drugx1 / (ec50_drugx1^hill_drugx1 + (Cc_drugx1 + 1e-6)^hill_drugx1)
    eff_drugx2 <- (Cc_drugx2 + 1e-6)^hill_drugx2 / (ec50_drugx2^hill_drugx2 + (Cc_drugx2 + 1e-6)^hill_drugx2)
    # Text S2 writes min(EMAXx1, EMAXx2); the as-run Model.txt uses this
    # smooth minimum, frac = 1 / (1 + (EMAXx1 / EMAXx2)^20).
    frac_min <- 1 / (1 + (emax_drugx1 / emax_drugx2)^20)
    emax_min <- frac_min * emax_drugx1 + (1 - frac_min) * emax_drugx2
    # Modified Bliss independence (Wicha 2017 form)
    kkill <- emax_drugx1 * eff_drugx1 + emax_drugx2 * eff_drugx2 -
      gamma_bliss * eff_drugx1 * eff_drugx2 * emax_min

    # ---- Parasite dynamics on the natural-log scale ----
    log_parasites(0) <- log(PARA * 1000)
    d/dt(log_parasites) <- kgrow - kkill

    log_parasites ~ add(addSd)
  })
}
