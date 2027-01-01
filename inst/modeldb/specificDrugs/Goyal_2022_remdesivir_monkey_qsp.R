Goyal_2022_remdesivir_monkey_qsp <- function() {
  description <- paste(
    "Preclinical (rhesus macaque). QSP (within-host PK/PD viral dynamics).",
    "Coupled compartmental remdesivir pharmacokinetic and dual-site",
    "SARS-CoV-2 viral dynamics model in rhesus macaques (Goyal 2022).",
    "Seven PK ODE states track intravenous prodrug GS-5734 (A1, A1T),",
    "alanine metabolite GS-704277 (A2, A2T), parent nucleoside GS-441524",
    "(A3, A3T) in plasma and tissue, and intracellular active nucleoside",
    "triphosphate GS-443902 (NTP, A4T) in tissue/PBMCs, with IV dosing in",
    "mg/kg into central and effective distribution volumes that directly",
    "yield plasma/PBMC concentrations in nM and tissue GS-441524 in nM/gm.",
    "Seven viral-dynamics ODE states (reduced best model, Figure 4B) track",
    "susceptible cells, infected cells, and free SARS-CoV-2 RNA in nasal",
    "passages (SU, IU, VU) and lung/BAL (SL, IL, VL), plus infection-driven",
    "refractory cells (RL) and logistic epithelial proliferation (rL) in",
    "the lung only, with density-dependent infected-cell death (delta*I^(1+k)).",
    "Tissue GS-441524 inhibits viral production via an Emax term",
    "C/(C + EC50) after site-specific pharmacological delays (nu_nasal,",
    "nu_lung) from treatment initiation (t_tx = 0.5 day). Untreated",
    "natural-history dynamics are recovered identically when no drug is",
    "dosed. Residual error SDs were not reported and are held at fixed(0)."
  )
  reference <- paste(
    "Goyal A, Duke ER, Cardozo-Ojeda EF, Schiffer JT. (2022).",
    "Modeling explains prolonged SARS-CoV-2 nasal shedding relative to",
    "lung shedding in remdesivir-treated rhesus macaques.",
    "iScience 25(6):104448. doi:10.1016/j.isci.2022.104448.",
    "Equations from STAR Methods; population parameters from Document S1",
    "Tables S2, S4, S6 and S7; initial conditions and dosing details",
    "cross-checked against the authors' published R code",
    "(https://github.com/ashish2goyal/Simulating-remdesevir-effect-in-RMs)."
  )
  vignette <- "Goyal_2022_remdesivir_monkey_qsp"

  # Intravenous remdesivir (GS-5734) is dosed into central in mg/kg.
  dosing <- c("central")

  # Dual-site viral-dynamics states with no single-site canonical analogue in
  # data-raw/registers/compartments/. The seven remdesivir PK states use
  # canonical compartments with registered metabolite suffixes (gs704277,
  # gs441524, gs443902).
  paper_specific_compartments <- c(
    "target_nasal",
    "infected_nasal",
    "virus_nasal",
    "target_lung",
    "infected_lung",
    "virus_lung",
    "refractory_lung"
  )

  # Mechanistic viral-dynamics and metabolite-formation random effects whose
  # stems sit outside the classical PK eta vocabulary.
  paper_specific_etas <- c(
    "etalkmet_gs441524",
    "etalkmet_gs443902",
    "etalkdeath_infected_nasal",
    "etalkdeath_infected_lung",
    "etalk_density",
    "etalprod_virus_nasal",
    "etalprod_virus_lung",
    "etalkrefractory_lung",
    "etaltdelay_nasal",
    "etaltdelay_lung"
  )

  paper_specific_parameters <- c(
    "lk_density",
    "lprod_virus_nasal",
    "lprod_virus_lung",
    "lkrefractory_lung",
    "lr_lung",
    "multiplicity_of_infection",
    "time_treatment_start"
  )

  units <- list(
    time = "day",
    dosing = "mg/kg",
    concentration = paste(
      "nM for plasma GS-5734 (Cc), plasma GS-704277 (Cc_gs704277),",
      "plasma GS-441524 (Cc_gs441524) and PBMC NTP (Cpbmc_gs443902);",
      "nM/gm for tissue GS-441524 (Ctissue_gs441524);",
      "copies/mL for viral loads (observed as log10 copies/mL)"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "remdesivir (GS-5734)",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "remdesivir (GS-5734)",
      units = "mg/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    central_gs704277 = list(
      analyte = "GS-704277 (alanine metabolite)",
      units = "mg/kg (remdesivir equivalents)",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1_gs704277 = list(
      analyte = "GS-704277 (alanine metabolite)",
      units = "mg/kg (remdesivir equivalents)",
      specimen = "tissue",
      verified = TRUE
    ),
    central_gs441524 = list(
      analyte = "GS-441524 (parent nucleoside, Nuc)",
      units = "mg/kg (remdesivir equivalents)",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1_gs441524 = list(
      analyte = "GS-441524 (parent nucleoside, Nuc)",
      units = "mg/kg (remdesivir equivalents)",
      specimen = "tissue",
      verified = TRUE
    ),
    peripheral1_gs443902 = list(
      analyte = "GS-443902 (active nucleoside triphosphate, NTP)",
      units = "mg/kg (remdesivir equivalents)",
      specimen = "blood cell",
      verified = TRUE
    ),
    target_nasal = list(
      analyte = "uninfected susceptible nasal epithelial cells (SU)",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    infected_nasal = list(
      analyte = "SARS-CoV-2-infected nasal epithelial cells (IU)",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    virus_nasal = list(
      analyte = "free SARS-CoV-2 RNA in nasal passages (VU)",
      units = "copies/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    target_lung = list(
      analyte = "uninfected susceptible lung alveolar epithelial cells (SL)",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    infected_lung = list(
      analyte = "SARS-CoV-2-infected lung epithelial cells (IL)",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    virus_lung = list(
      analyte = "free SARS-CoV-2 RNA in bronchoalveolar lavage / lung (VL)",
      units = "copies/mL",
      specimen = "bronchoalveolar lavage",
      verified = TRUE
    ),
    refractory_lung = list(
      analyte = "interferon-induced refractory lung epithelial cells (RL)",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "rhesus macaque (Macaca mulatta)",
    n_subjects = 23L,
    n_studies = 3L,
    disease_state = paste(
      "20 rhesus macaques inoculated with 2.6e6 TCID50 SARS-CoV-2",
      "(nCoV-WA1-2020) via intranasal, oral, ocular and intratracheal",
      "routes (6 remdesivir-treated, 6 vehicle controls, 8 additional",
      "untreated animals) plus 3 healthy uninfected rhesus macaques for",
      "rich single-dose remdesivir PK."
    ),
    dose_range = paste(
      "Healthy single-dose PK: 10 mg/kg IV (n = 3, Warren 2016).",
      "SARS-CoV-2 treatment arm: 10 mg/kg IV loading dose at 12 h",
      "(0.5 day) post-infection followed by 5 mg/kg IV daily on days",
      "1 to 6 (n = 6, Williamson 2020)."
    ),
    notes = paste(
      "PK model fitted in Monolix to averaged single-dose profiles from 3",
      "healthy rhesus macaques (Warren 2016) and multi-dose plasma trough",
      "plus day-7 necropsy tissue GS-441524 levels from 6 infected macaques",
      "(RM1-RM6, Williamson 2020; Tables S1-S2). Viral dynamics fitted in",
      "Monolix (SAEM/MCMC) in two stages: stage 1 on 14 untreated macaques",
      "(RM7-RM12 vehicle from Williamson 2020; RM13-RM20 from Munster 2020;",
      "Table S4), then stage 2 on all 20 infected macaques (RM1-RM20;",
      "Tables S5-S7) with stage-1 population parameters held fixed."
    )
  )

  ini({
    # =========================================================================
    # Remdesivir PK parameters (Methods 'Pharmacokinetics model fitting' and
    # Document S1 Table S2). Plasma and tissue volumes are effective scale
    # factors mapping amounts in mg/kg directly to concentrations in nM
    # (plasma / PBMC) or nM/gm (tissue GS-441524); Table S2 prints nominal
    # labels mL (V1, V2, V3) and gm (V3T, V4T). k3T, k3e and k24T are absent
    # from Tables S1-S2 (fixed to 1e-10 /day in the authors' CSV) and are
    # omitted (zero).
    # =========================================================================
    lkel <- fixed(log(24 * log(2)))
    label("Plasma elimination rate constant of GS-5734 kc1; t1/2 = 1 h (1/day)") # Methods: ln(2)/kc1 = 1/24 day
    lkel_gs704277 <- fixed(log(log(2)))
    label("Plasma elimination rate constant of GS-704277 kc2; t1/2 = 1 day (1/day)") # Methods: ln(2)/kc2 = 1 day
    lkel_gs441524 <- log(7.9)
    label("Plasma elimination rate constant of GS-441524 k3 (1/day)") # Table S2: k3 = 7.9 /day (RSE 7.8%)
    lkel_gs443902 <- fixed(log(log(2)))
    label("Tissue elimination rate constant of NTP GS-443902 kcT4; t1/2 = 1 day (1/day)") # Methods: ln(2)/kcT4 = 1 day

    lk12 <- log(33.0)
    label("Plasma-to-tissue distribution rate of GS-5734 k1T (1/day)") # Table S2: k1T = 33.0 /day (RSE 5.8%)
    lk21 <- log(0.02)
    label("Tissue-to-plasma distribution rate of GS-5734 k1e (1/day)") # Table S2: k1e = 0.02 /day (RSE 17%)
    lk12_gs704277 <- log(10^3.77)
    label("Plasma-to-tissue distribution rate of GS-704277 k2T (1/day)") # Table S2: Log10(k2T) = 3.77 (RSE 36.8%)
    lk21_gs704277 <- log(12.3)
    label("Tissue-to-plasma distribution rate of GS-704277 k2e (1/day)") # Table S2: k2e = 12.3 /day (RSE 737%)

    lkmet_gs704277 <- log(1.0)
    label("Metabolic conversion rate of GS-5734 to GS-704277 k12 (1/day)") # Table S2: k12 = 1.0 /day (RSE 10.4%)
    lkmet_gs441524 <- log(10^3.0)
    label("Metabolic conversion rate of GS-704277 to GS-441524 k23 (1/day)") # Table S2: Log10(k23) = 3.0 (RSE 105%)
    lkmet_gs443902 <- log(167.9)
    label("Phosphorylation rate of tissue GS-441524 to NTP GS-443902 k34 (1/day)") # Table S2: k34 = 167.9 /day (RSE 5.2e3%)

    lvc <- log(10^(-2.55))
    label("Effective plasma volume of GS-5734 V1; mg/kg per nM (mL)") # Table S2: Log10(V1) = -2.55 (RSE 1.4%)
    lvc_gs704277 <- log(10^(-6.96))
    label("Effective plasma volume of GS-704277 V2; mg/kg per nM (mL)") # Table S2: Log10(V2) = -6.96 (RSE 14.8%)
    lvc_gs441524 <- log(10^(-4.77))
    label("Effective plasma volume of GS-441524 V3; mg/kg per nM (mL)") # Table S2: Log10(V3) = -4.77 (RSE 68.3%)
    lvp_gs441524 <- log(10^(-2.42))
    label("Effective tissue volume of GS-441524 V3T; mg/kg per nM/gm (g)") # Table S2: Log10(V3T) = -2.42 (RSE 749%)
    lvp_gs443902 <- log(10^(-4.24))
    label("Effective tissue/PBMC volume of NTP GS-443902 V4T; mg/kg per nM (g)") # Table S2: Log10(V4T) = -4.24 (RSE 6.0%)

    # =========================================================================
    # Viral dynamics and PD parameters (Document S1 Tables S4, S6 and S7;
    # STAR Methods). Table S4 omits 'Log10()' on the pi_U and pi_L row labels,
    # whereas Table S6 and the authors' R scripts (Fig_5A.R, Fig_5B.R) confirm
    # both are log10 values: pi_U = 10^2.77 /day, pi_L = 10^1.0 /day.
    # =========================================================================
    lkinfect <- log(10^(-6.73))
    label("Target cell infection rate constant betaU = betaL (1/(virion*day))") # Table S4: Log10(beta) = -6.73 (RSE 2.44%)
    lkdeath_infected_nasal <- log(0.95)
    label("Infected nasal cell death rate coefficient deltaU; day^-1 cells^-k (1/day)") # Table S4: deltaU = 0.95 (RSE 18.6%)
    lkdeath_infected_lung <- log(0.4)
    label("Infected lung cell death rate coefficient deltaL; day^-1 cells^-k (1/day)") # Table S4: deltaL = 0.4 (RSE 33.4%)
    lk_density <- log(0.09)
    label("Density-dependent infected cell death exponent kU = kL (unitless)") # Table S4: k = 0.09 (RSE 25.6%)
    lprod_virus_nasal <- log(10^2.77)
    label("Nasal viral production rate per infected cell piU (1/day)") # Table S4/S6 & Fig_5A.R: Log10(piU) = 2.77 (RSE 5.8%)
    lprod_virus_lung <- log(10^1.0)
    label("Lung viral production rate per infected cell piL (1/day)") # Table S4/S6 & Fig_5A.R: Log10(piL) = 1.0 (RSE 16.1%)
    lkel_virus <- fixed(log(15))
    label("Free SARS-CoV-2 clearance rate gammaU = gammaL (1/day)") # Methods: gammaL = gammaU = 15 /day

    lkrefractory_lung <- log(10^(-6.88))
    label("Infection-dependent refractory conversion rate in lung rhoL (1/(cell*day))") # Table S7: Log10(rhoL) = -6.88 (RSE 3.17%)
    lr_lung <- log(2)
    label("Maximum logistic proliferation rate of lung epithelial cells rL (1/day)") # Table S7: rL = 2 /day (RSE 0.08%; upper bound in Methods)
    lec50 <- log(10^0.34)
    label("In vivo EC50 of tissue GS-441524 in nasal and lung compartments (nM/g)") # Table S7: Log10(EC50) = 0.34 (RSE 32%); Table S6: 2.2 nM/gm
    ltdelay_nasal <- log(0.29)
    label("Pharmacological delay of remdesivir antiviral activity in nasal mucosa nuU (day)") # Table S7: nuU = 0.29 day (RSE 42%)
    ltdelay_lung <- log(0.09)
    label("Pharmacological delay of remdesivir antiviral activity in lung nuL (day)") # Table S7: nuL = 0.09 day (RSE 176%)

    # Fixed initial conditions and study protocol timing (Methods & Fig_5A.R / Fig_5B.R)
    multiplicity_of_infection <- fixed(1e-5)
    label("Multiplicity of infection at inoculation m (unitless)") # Methods & Table S3/S4: m = 10^-5
    rbase_target_nasal <- fixed(3 * 3.7e8 / 430)
    label("Initial susceptible nasal epithelial cells SU(0) (cells)") # Fig_5A.R/Fig_5B.R: 3*3.7e8/430 = 2.581e6 (Methods rounds to 2.6e6)
    rbase_target_lung <- fixed(3.7e8)
    label("Initial susceptible lung alveolar epithelial cells SL(0) = NL (cells)") # Methods & Fig_5A.R/Fig_5B.R: 3.7e8 cells
    time_treatment_start <- fixed(0.5)
    label("Treatment initiation time post-infection for antiviral delay anchor (day)") # Methods & Fig_5B.R: 0.5 day (12 h post-infection)

    # =========================================================================
    # Inter-animal variability (Document S1 Tables S2, S4 and S7).
    # Monolix reports random-effect SD (omega). For parameters tabulated as
    # Log10(X), normal IIV on log10(X) with SD omega_10 equals natural-log
    # variance (omega_10 * log(10))^2. For linear-scale parameters, Monolix
    # uses log-normal IIV with natural-log variance omega^2.
    # =========================================================================
    etalkmet_gs441524 ~ 0.0003393215 # Table S2: Log10(k23) SD 0.008 -> (0.008*ln(10))^2
    etalkmet_gs443902 ~ 0.0625       # Table S2: k34 SD 0.25 -> 0.25^2
    etalvc ~ 0.0003393215            # Table S2: Log10(V1) SD 0.008 -> (0.008*ln(10))^2
    etalvc_gs704277 ~ 0.004771709    # Table S2: Log10(V2) SD 0.03 -> (0.03*ln(10))^2
    etalvc_gs441524 ~ 0.0004294538   # Table S2: Log10(V3) SD 0.009 -> (0.009*ln(10))^2
    etalvp_gs441524 ~ 0.01908684     # Table S2: Log10(V3T) SD 0.06 -> (0.06*ln(10))^2
    etalvp_gs443902 ~ 0.05301898     # Table S2: Log10(V4T) SD 0.10 -> (0.10*ln(10))^2

    etalkdeath_infected_nasal ~ 0.1296         # Table S4: deltaU SD 0.36 -> 0.36^2
    etalkdeath_infected_lung ~ 0.0169          # Table S4: deltaL SD 0.13 -> 0.13^2
    etalk_density ~ 0.0036           # Table S4: k SD 0.06 -> 0.06^2
    etalprod_virus_nasal ~ 0.002120759       # Table S4: Log10(piU) SD 0.02 -> (0.02*ln(10))^2
    etalprod_virus_lung ~ 0.1357286          # Table S4: Log10(piL) SD 0.16 -> (0.16*ln(10))^2

    etalkrefractory_lung ~ fixed(0.05301898) # Table S7: Log10(rhoL) SD 0.1 -> (0.1*ln(10))^2
    etaltdelay_nasal ~ fixed(0.01)       # Table S7: nuU SD 0.1 -> 0.1^2
    etaltdelay_lung ~ fixed(0.01)        # Table S7: nuL SD 0.1 -> 0.1^2

    # Residual error: additive on log10 viral load per STAR Methods; magnitudes
    # are not reported in the paper or supplement and are held at fixed(0).
    addSd_log10_vl_nasal <- fixed(0)
    label("Additive residual SD on log10 nasal viral load; not reported (log10 copies/mL)") # Methods: log10 y = fV + epsV; magnitude not reported
    addSd_log10_vl_lung <- fixed(0)
    label("Additive residual SD on log10 BAL viral load; not reported (log10 copies/mL)") # Methods: log10 y = fV + epsV; magnitude not reported
  })

  model({
    # 1. Individual PK parameters
    kel <- exp(lkel)
    kel_gs704277 <- exp(lkel_gs704277)
    kel_gs441524 <- exp(lkel_gs441524)
    kel_gs443902 <- exp(lkel_gs443902)

    k12 <- exp(lk12)
    k21 <- exp(lk21)
    k12_gs704277 <- exp(lk12_gs704277)
    k21_gs704277 <- exp(lk21_gs704277)

    kmet_gs704277 <- exp(lkmet_gs704277)
    kmet_gs441524 <- exp(lkmet_gs441524 + etalkmet_gs441524)
    kmet_gs443902 <- exp(lkmet_gs443902 + etalkmet_gs443902)

    vc <- exp(lvc + etalvc)
    vc_gs704277 <- exp(lvc_gs704277 + etalvc_gs704277)
    vc_gs441524 <- exp(lvc_gs441524 + etalvc_gs441524)
    vp_gs441524 <- exp(lvp_gs441524 + etalvp_gs441524)
    vp_gs443902 <- exp(lvp_gs443902 + etalvp_gs443902)

    # 2. Individual viral dynamics and PD parameters
    kinfect <- exp(lkinfect)
    kdeath_infected_nasal <- exp(lkdeath_infected_nasal + etalkdeath_infected_nasal)
    kdeath_infected_lung <- exp(lkdeath_infected_lung + etalkdeath_infected_lung)
    k_density <- exp(lk_density + etalk_density)
    prod_virus_nasal <- exp(lprod_virus_nasal + etalprod_virus_nasal)
    prod_virus_lung <- exp(lprod_virus_lung + etalprod_virus_lung)
    kel_virus <- exp(lkel_virus)
    krefractory_lung <- exp(lkrefractory_lung + etalkrefractory_lung)
    r_lung <- exp(lr_lung)
    ec50 <- exp(lec50)
    tdelay_nasal <- exp(ltdelay_nasal + etaltdelay_nasal)
    tdelay_lung <- exp(ltdelay_lung + etaltdelay_lung)

    # 3. Initial viral-dynamics states (Fig_5A.R / Fig_5B.R). Note that the
    # authors' published code initializes IL(0) = 4 * moi * SU(0) (matching
    # Figure 5A/5B/7 t=0 BAL viral load ~1.9 log10 copies/mL), whereas the
    # Methods prose prints 4 * m * SL(0).
    iu0 <- multiplicity_of_infection * rbase_target_nasal
    il0 <- 4 * multiplicity_of_infection * rbase_target_nasal
    virus_upper0 <- prod_virus_nasal * iu0 / kel_virus
    vl0 <- prod_virus_lung * il0 / kel_virus

    # 4. Remdesivir PK ODEs (STAR Methods & Fig_5B.R; k3T = k3e = k24T = 0)
    d/dt(central) <- -(kel + kmet_gs704277 + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - (kmet_gs704277 + k21) * peripheral1
    d/dt(central_gs704277) <- -(kel_gs704277 + kmet_gs441524 + k12_gs704277) * central_gs704277 +
      kmet_gs704277 * central + k21_gs704277 * peripheral1_gs704277
    d/dt(peripheral1_gs704277) <- k12_gs704277 * central_gs704277 +
      kmet_gs704277 * peripheral1 - (kmet_gs441524 + k21_gs704277) * peripheral1_gs704277
    d/dt(central_gs441524) <- -kel_gs441524 * central_gs441524 + kmet_gs441524 * central_gs704277
    d/dt(peripheral1_gs441524) <- kmet_gs441524 * peripheral1_gs704277 - kmet_gs443902 * peripheral1_gs441524
    d/dt(peripheral1_gs443902) <- kmet_gs443902 * peripheral1_gs441524 - kel_gs443902 * peripheral1_gs443902

    # 5. PK concentrations (nM in plasma/PBMC; nM/gm for tissue GS-441524)
    Cc <- central / vc
    Cc_gs704277 <- central_gs704277 / vc_gs704277
    Cc_gs441524 <- central_gs441524 / vc_gs441524
    Ctissue_gs441524 <- peripheral1_gs441524 / vp_gs441524
    Cpbmc_gs443902 <- peripheral1_gs443902 / vp_gs443902

    # 6. Pharmacodynamic antiviral efficacy (tissue GS-441524 as surrogate for
    # active triphosphate, gated by site-specific onset delays after t_tx).
    c_nuc_pos <- max(Ctissue_gs441524, 0)
    efficacy_nasal <- (t > time_treatment_start + tdelay_nasal) * c_nuc_pos / (c_nuc_pos + ec50)
    efficacy_lung <- (t > time_treatment_start + tdelay_lung) * c_nuc_pos / (c_nuc_pos + ec50)

    # 7. Dual-site SARS-CoV-2 viral dynamics ODEs (Figure 4B reduced best model)
    # Nasal passages (no proliferation, no refractory cells)
    iu_pos <- max(infected_nasal, 0)
    d/dt(target_nasal) <- -kinfect * virus_nasal * target_nasal
    d/dt(infected_nasal) <- kinfect * virus_nasal * target_nasal -
      kdeath_infected_nasal * iu_pos^(1 + k_density)
    d/dt(virus_nasal) <- prod_virus_nasal * infected_nasal * (1 - efficacy_nasal) -
      kel_virus * virus_nasal

    # Lung / BAL (logistic epithelial proliferation + infection-dependent refractory cells)
    il_pos <- max(infected_lung, 0)
    lung_cap_frac <- 1 - (target_lung + infected_lung + refractory_lung) / rbase_target_lung
    d/dt(target_lung) <- r_lung * target_lung * lung_cap_frac -
      kinfect * virus_lung * target_lung - krefractory_lung * target_lung * infected_lung
    d/dt(infected_lung) <- kinfect * virus_lung * target_lung -
      kdeath_infected_lung * il_pos^(1 + k_density)
    d/dt(virus_lung) <- prod_virus_lung * infected_lung * (1 - efficacy_lung) -
      kel_virus * virus_lung
    d/dt(refractory_lung) <- krefractory_lung * target_lung * infected_lung +
      r_lung * refractory_lung * lung_cap_frac

    target_nasal(0) <- rbase_target_nasal
    infected_nasal(0) <- iu0
    virus_nasal(0) <- virus_upper0
    target_lung(0) <- rbase_target_lung
    infected_lung(0) <- il0
    virus_lung(0) <- vl0
    refractory_lung(0) <- 0

    # 8. Viral-load and lung-damage outputs (Methods & Figure S4)
    log10_vl_nasal <- log10(max(virus_nasal, 1e-12))
    log10_vl_lung <- log10(max(virus_lung, 1e-12))
    dead_cells_lung <- rbase_target_lung - target_lung - infected_lung - refractory_lung
    dead_cells_lung_pct <- 100 * dead_cells_lung / rbase_target_lung

    log10_vl_nasal ~ add(addSd_log10_vl_nasal)
    log10_vl_lung ~ add(addSd_log10_vl_lung)
  })
}
