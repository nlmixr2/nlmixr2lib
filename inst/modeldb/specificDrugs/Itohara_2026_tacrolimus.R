Itohara_2026_tacrolimus <- function() {
  description <- "Two-compartment population PK model for oral tacrolimus with an Erlang transit absorption chain (depot plus three transit compartments) and a nirmatrelvir/ritonavir drug-drug interaction layer, in Japanese adults co-treated with nirmatrelvir/ritonavir for COVID-19 (Itohara 2026). The tacrolimus disposition is the Woillard 2011 model (haematocrit and CYP3A5 effects on CL/F, formulation effects on the transit rate and Vc/F); during nirmatrelvir/ritonavir therapy tacrolimus clearance is fully inhibited and relative bioavailability rises 7.99-fold, and both effects wane at a shared first-order rate (kout = 0.0125 1/h) starting 12 h after the last nirmatrelvir/ritonavir dose."
  reference <- paste(
    "Itohara K, et al. Model-Based Tacrolimus Dosing Using the Population",
    "Pharmacokinetic Analysis Under the Nirmatrelvir/Ritonavir Therapy.",
    "CPT Pharmacometrics Syst Pharmacol 2026. doi:10.1002/psp4.70341.",
    "Tacrolimus PK structure and typical values from Woillard JB et al.,",
    "Br J Clin Pharmacol 2011; 71(3):391-402, doi:10.1111/j.1365-2125.2010.03837.x;",
    "see modellib('Woillard_2011_tacrolimus').",
    sep = " "
  )
  vignette <- "Itohara_2026_tacrolimus"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    HCT = list(
      description = "Haematocrit, expressed as a percentage (packed red-blood-cell volume fraction times 100).",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "Power-law effect on CL/F with reference HCT = 35 %, as printed in the Itohara 2026 Methods equation 'CL/F = 21.2 x (Hematocrit/35)^-1.14 x 2.00^CYP' (taken from Woillard 2011). Itohara 2026 does not list haematocrit among the collected laboratory data and does not say what value entered the post hoc Bayesian step; its dosing simulations use the population mean parameters, which corresponds to HCT = 35 %.",
      source_name = "Hematocrit"
    ),
    CYP3A5_EXPR = list(
      description = "CYP3A5 expresser indicator: 1 if the patient carries at least one functional CYP3A5*1 allele (genotype *1/*1 or *1/*3), 0 if homozygous *3/*3.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (CYP3A5 *3/*3 nonexpresser)",
      notes = "Multiplicative factor 2.00^CYP3A5_EXPR on CL/F (Itohara 2026 Methods, from Woillard 2011). Genotype was available for 4 of the 15 analysed patients, all *3/*3; patients with unknown genotype were assumed to be nonexpressers in the post hoc Bayesian step (Itohara 2026 Methods and Results).",
      source_name = "CYP"
    ),
    FORM_TAC_IR = list(
      description = "Tacrolimus formulation indicator: 1 if the subject received the twice-daily immediate-release formulation, 0 if the subject received a once-daily extended-release formulation.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (extended-release, once daily)",
      notes = "Itohara 2026 Methods: 'formulation ... equals 0 for extended-release formulations and 1 for immediate-release formulations'. Enters the transit rate as 1.53^FORM_TAC_IR and Vc/F as 0.29^FORM_TAC_IR. 9 of the 15 analysed patients took the immediate-release and 6 the extended-release formulation (Table 1).",
      source_name = "formulation"
    ),
    CONMED_RTV = list(
      description = "1 = the subject receives a course of nirmatrelvir/ritonavir (ritonavir-boosted nirmatrelvir) at some time during the record; 0 = never.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no nirmatrelvir/ritonavir)",
      notes = "Time-fixed per subject. Gates the whole interaction layer: with CONMED_RTV = 0 the model is the Woillard 2011 tacrolimus model with the Itohara 2026 residual error. With CONMED_RTV = 1 the interaction switches on at T_CONMED (the first nirmatrelvir/ritonavir dose) and stays on, waning after 12 h past T_CONMED_LAST. Ritonavir is the CYP3A and P-glycoprotein inhibitor; the estimated effect sizes are those of the 5-day nirmatrelvir/ritonavir course (300/100 mg or the renally reduced 150/100 mg twice daily; the dose was tested as a covariate and not retained, Table S1). The NONMEM data set encodes the same switch with the per-record flags Pax (during therapy) and PPD (after therapy).",
      source_name = "Pax"
    ),
    T_CONMED = list(
      description = "Time of the first nirmatrelvir/ritonavir dose relative to model time zero.",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed per subject. The interaction indicator inside model() is CONMED_RTV * (t >= T_CONMED); before T_CONMED the subject has baseline tacrolimus clearance and bioavailability (the NONMEM PaxF = 0 branch).",
      source_name = "Pax"
    ),
    T_CONMED_LAST = list(
      description = "Time of the last nirmatrelvir/ritonavir dose relative to model time zero.",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed per subject. The end of maximal inhibition, tend, is T_CONMED_LAST + 12 h (one nirmatrelvir/ritonavir dosing interval; Itohara 2026 Methods 'tend is defined as 12 h after the final dose of nirmatrelvir/ritonavir', and Results: a free tend did not improve the fit). The NONMEM data column 'stoptime' holds tend itself, so stoptime = T_CONMED_LAST + 12.",
      source_name = "stoptime"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "tacrolimus", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "tacrolimus", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "tacrolimus", units = "mg", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "tacrolimus", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tacrolimus", units = "mg", specimen = "whole blood", verified = TRUE),
    peripheral1 = list(analyte = "tacrolimus", units = "mg", specimen = "whole blood", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 15L,
    n_studies = 1L,
    n_observations = 83L,
    n_sites = 13L,
    age_range = "23-77 years",
    age_median = "56 years",
    weight_range = "54.6-93 kg",
    weight_median = "65.6 kg",
    sex_female_pct = 20,
    race_ethnicity = "Japanese (national university hospitals in Japan).",
    disease_state = "Adults on maintenance tacrolimus who received nirmatrelvir/ritonavir for COVID-19: 12 transplant recipients (kidney 7, liver 2, lung 1, haematopoietic stem cell 2), 2 with dermatomyositis-polymyositis and 1 with systemic lupus erythematosus.",
    dose_range = "Tacrolimus maintenance doses (immediate-release 9 patients, extended-release 6) with trough monitoring; nirmatrelvir/ritonavir 300/100 mg (7) or 150/100 mg (8) twice daily for 5 days.",
    regions = "Japan (13 national university hospitals).",
    co_medication = "Prednisolone or methylprednisolone 11, mycophenolate mofetil 8, itraconazole 2, letermovir 1, isavuconazole 1 (Table 1); the azole/letermovir doses were unchanged over the tacrolimus period.",
    cyp3a5_distribution = "*3/*3 n = 4, unknown n = 11 (assumed nonexpressers).",
    renal_function = "eGFR median 49.0 (29.4-99.5) mL/min/1.73 m2; creatinine 1.13 (0.80-1.92) mg/dL.",
    baseline_trough = "Baseline tacrolimus trough 5.3 (2.7-14.7) ng/mL; maximum measured during/after nirmatrelvir/ritonavir 40.0 (3.2-96.4) ng/mL; fold change 7.3 (1.2-23.0).",
    notes = "Retrospective data February 2022 to December 2023; 16 patients collected, one excluded because itraconazole was started after nirmatrelvir/ritonavir (Results, Patient Data). Baseline demographics in Table 1. Whole-blood tacrolimus measured by ACMIA (1), CLIA (6) or ECLIA (8)."
  )

  ini({
    # Tacrolimus disposition: Woillard 2011 population means as printed in the
    # Itohara 2026 Methods equations (and confirmed against Woillard 2011
    # Table 4, whole-dataset column). Itohara 2026 used them as the prior of a
    # post hoc Bayesian step and then fixed each patient's estimates; for
    # simulation the typical values below are what the paper used ('mean
    # values of the tacrolimus pharmacokinetic ... parameters', Simulation
    # Studies).
    lktr <- log(3.34); label("Transit rate constant ktr for the extended-release reference (1/h)") # Methods equation 'ktr = 3.34 x 1.53^formulation /hr'
    cov_form_tac_ir_ktr <- 1.53; label("Immediate-release multiplier on ktr (unitless)") # Methods equation 'ktr = 3.34 x 1.53^formulation /hr'
    lcl <- log(21.2); label("Apparent clearance CL/F at HCT = 35 %, CYP3A5 nonexpresser (L/h)") # Methods equation 'CL/F = 21.2 x (Hematocrit/35)^-1.14 x 2.00^CYP L/h'
    cov_hct_cl <- -1.14; label("Haematocrit power exponent on CL/F, reference 35 % (unitless)") # Methods equation 'CL/F = 21.2 x (Hematocrit/35)^-1.14 x 2.00^CYP L/h'
    cov_cyp3a5_expr_cl <- 2.00; label("CYP3A5 expresser multiplier on CL/F (unitless)") # Methods equation 'CL/F = 21.2 x (Hematocrit/35)^-1.14 x 2.00^CYP L/h'
    lq <- log(79); label("Apparent inter-compartmental clearance Q/F (L/h)") # Methods equation 'Q/F = 79 L/h'
    lvc <- log(486); label("Apparent central volume Vc/F for the extended-release reference (L)") # Methods equation 'Vc/F = 486 x 0.29^formulation L'
    cov_form_tac_ir_vc <- 0.29; label("Immediate-release multiplier on Vc/F (unitless)") # Methods equation 'Vc/F = 486 x 0.29^formulation L'
    lvp <- log(271); label("Apparent peripheral volume Vp/F (L)") # Methods equation 'Vp/F = 271 L'

    # Nirmatrelvir/ritonavir interaction (Itohara 2026 Table 2 and the
    # 'final model' equations in Results).
    cov_conmed_rtv_cl <- fixed(0); label("Multiplier on CL/F during nirmatrelvir/ritonavir; complete inhibition (unitless)") # Table 2 'thetaCL 0 FIXED'
    cov_conmed_rtv_f <- 7.99; label("Multiplier on relative bioavailability during nirmatrelvir/ritonavir (unitless)") # Table 2 'thetaF 7.99' (RSE 24.3 %)
    lkout <- log(0.0125); label("First-order rate at which the inhibition of CL/F and F wanes after tend (1/h)") # Table 2 'kout (/h) 0.0125' (RSE 31.2 %)

    # IIV on the tacrolimus disposition: Woillard 2011 Table 4 inter-patient
    # variability, the prior Itohara 2026 used for the post hoc Bayesian step
    # (Methods: 'estimated using the reported inter-patient variability ...
    # [14]'). Converted from CV% as omega^2 = log(1 + CV^2).
    etalktr ~ 0.05600 # Woillard 2011 Table 4 IPV ktr 24 %
    etalcl ~ 0.07548 # Woillard 2011 Table 4 IPV CL/F 28 %
    etalvc ~ 0.09176 # Woillard 2011 Table 4 IPV Vc/F 31 %
    etalq ~ 0.25588 # Woillard 2011 Table 4 IPV Q/F 54 %
    etalvp ~ 0.30748 # Woillard 2011 Table 4 IPV Vp/F 60 %

    # IIV on the bioavailability multiplier, exponential: Table 2 120 CV%,
    # omega^2 = log(1 + 1.20^2) = 0.8920.
    etacov_conmed_rtv_f ~ 0.8920 # Table 2 'IIV for thetaF' 120 CV% (RSE 18.0 %, shrinkage 8.9 %)

    # Residual error, NONMEM Y = F*(1+EPS(1)) + EPS(2) (Data S1 control stream)
    propSd <- 0.334; label("Proportional residual error (fraction)") # Table 2 'Proportional error, CV%' 33.4
    addSd <- 0.936; label("Additive residual error (ng/mL)") # Table 2 'Additive error, ng/mL' 0.936
  })

  model({
    # Tacrolimus disposition (Woillard 2011 covariate model).
    ktr <- exp(lktr + etalktr) * cov_form_tac_ir_ktr^FORM_TAC_IR
    clbase <- exp(lcl + etalcl) * (HCT / 35)^cov_hct_cl * cov_cyp3a5_expr_cl^CYP3A5_EXPR
    vc <- exp(lvc + etalvc) * cov_form_tac_ir_vc^FORM_TAC_IR
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)
    kout <- exp(lkout)

    # Interaction switch (control stream PaxF): on from the first
    # nirmatrelvir/ritonavir dose onwards, during and after therapy.
    conmed_on <- CONMED_RTV * (t >= T_CONMED)

    # Time after tend, floored at 0 (control stream TAP = TIME - stoptime);
    # tend is 12 h after the last nirmatrelvir/ritonavir dose.
    tap <- t - (T_CONMED_LAST + 12)
    if (tap < 0) {
      tap <- 0
    }
    recov <- exp(-kout * tap)

    # Equations 1-4 as coded in the control stream:
    # CL = CL_i * (1 + (CL_change - 1) * exp(-kout * TAP)),
    # F1 = 1 + (F_change - 1) * exp(-kout * TAP), F_change = (thetaF * exp(eta))^PaxF.
    clchange <- 1 + (cov_conmed_rtv_cl - 1) * conmed_on
    fchange <- (cov_conmed_rtv_f * exp(etacov_conmed_rtv_f))^conmed_on
    cl <- clbase * (1 + (clchange - 1) * recov)
    frel <- 1 + (fchange - 1) * recov

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Depot plus three transit compartments sharing ktr (control stream
    # COMP = DEPOT, TR1, TR2, TR3, CENTRAL, PERIPHERAL).
    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(central) <- ktr * transit3 - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- frel

    # Whole-blood concentration: dose mg, volume L -> x 1000 for ng/mL
    # (control stream S5 = V5/1000).
    Cc <- central / vc * 1000
    Cc ~ add(addSd) + prop(propSd)
  })
}
