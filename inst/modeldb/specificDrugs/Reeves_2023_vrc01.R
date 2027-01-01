Reeves_2023_vrc01 <- function() {
  description <- "Two-compartment population PK model for the anti-HIV-1 broadly neutralizing antibody VRC01 (10 or 30 mg/kg IV every 8 weeks) driving a Holte-Cardozo target-cell-limited HIV-1 viral-dynamics model (PKPD-V) of breakthrough infections in the AMP trials: serum VRC01 neutralizes infection through a Hill function of the titer against the acquired virus (IC50, IC80) divided by a 628-fold in vivo potency reduction, and the acquired virus IC80 lowers the viral production rate (Reeves 2023)"
  reference <- paste(
    "Reeves DB, Mayer BT, deCamp AC, Huang Y, Zhang B, Carpp LN, Magaret CA,",
    "Juraska M, Gilbert PB, Montefiori DC, Bar KJ, Cardozo-Ojeda EF,",
    "Schiffer JT, Rossenkhan R, Edlefsen P, Morris L, Mkhize NN, Williamson C,",
    "Mullins JI, Seaton KE, Tomaras GD, Andrew P, Mgodi N, Ledgerwood JE,",
    "Cohen MS, Corey L, Naidoo L, Orrell C, Goepfert PA, Casapia M,",
    "Sobieszczyk ME, Karuna ST, Edupuganti S.",
    "High monoclonal neutralization titers reduced breakthrough HIV-1 viral",
    "loads in the Antibody Mediated Prevention trials.",
    "Nat Commun. 2023;14:8299. doi:10.1038/s41467-023-43384-y.",
    "Author Correction: Nat Commun. 2024;15:2603. doi:10.1038/s41467-024-46805-8",
    "(citation corrections only; no change to the model).",
    sep = " "
  )
  vignette <- "Reeves_2023_vrc01"
  # VRC01 IV infusions into central; the HIV-1 acquisition seed into virus and infected (scaled by f(infected)).
  dosing <- c("central", "virus", "infected")
  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "ug/mL",
    viral_load = "copies/mL",
    cells = "cells/uL"
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on VRC01 CL, (WT / 70)^0.331 (Supplementary Table 4, 'Body weight influence on CL'). The source does not print the centring weight; 70 kg is used (see the vignette, Assumptions and deviations). Also sets the mg/kg dose: amt = dose (mg/kg) * WT.",
      source_name = "body weight"
    ),
    STUDY_HVTN704 = list(
      description = "AMP trial indicator: 1 = HVTN 704/HPTN 085, 0 = HVTN 703/HPTN 081",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (HVTN 703/HPTN 081)",
      notes = "Time-fixed per subject. Log-scale effect on VRC01 CL (0.111) and Vp (0.165), Supplementary Table 4. HVTN 703/HPTN 081 is the reference: the placebo rows of Supplementary Data 3 carry the typical values CL = 0.575 L/day and Vp = 4.749 L for HVTN 703 and 0.575 * exp(0.111) = 0.6425 L/day and 4.749 * exp(0.165) = 5.601 L for HVTN 704.",
      source_name = "protocol"
    ),
    IC50_HIV_ENVELOPE = list(
      description = "VRC01 IC50 against the participant's acquired HIV-1 Env-pseudotyped virus (TZM-bl neutralization assay), least-sensitive isolate",
      units = "ug/mL",
      type = "continuous",
      no_reference = paste(
        "Enters a logit or log-hazard linear predictor directly, without being normalised to a",
        "reference value, so the effect is never one at any value of the covariate."
      ),
      reference_category = NULL,
      notes = "Time-fixed per subject. Divides the serum VRC01 concentration to give the 50% titer PT50 = Cc / IC50 of the neutralization Hill function (Methods, Eq. 7). Where a participant had several isolates, the least-sensitive one is used (Supplementary Data 1 'IC80(ls)'; column gmt50ls of Supplementary Data 3). Assay upper limit 100 ug/mL: a resistant virus is supplied as 100 (Methods, Dose-response curve analysis). Only enters when VRC01 is present; supply any positive value for placebo records.",
      source_name = "gmt50ls"
    ),
    IC80_HIV_ENVELOPE = list(
      description = "VRC01 IC80 against the participant's acquired HIV-1 Env-pseudotyped virus (TZM-bl neutralization assay), least-sensitive isolate",
      units = "ug/mL",
      type = "continuous",
      notes = paste(
        "Time-fixed per subject. Two roles: (1) indirect fitness-cost effect on the viral production rate, log10(pi) = log10(pi_pop) + b_pi * (log10(IC80) - 0.638) (Methods Eq. 6; centring constant from the authors' Monolix script); (2) with IC50, sets the Hill exponent h = -ln(4) / ln(IC50 / IC80) (Methods Eq. 3). An IC80 at the assay upper limit of 100 ug/mL is censored and takes the population mean Hill exponent 1.2318 instead (Methods; Supplementary Fig. 3). Required for placebo records too, since the fitness-cost effect applies to every acquired virus.",
        "Reference as the source reports it: log10(IC80) centred at 0.638 (IC80 = 4.35 ug/mL)."
      ),
      source_name = "gmt80ls"
    )
  )

  paper_specific_parameters <- c(
    "lpow_infected_density",
    "log10_kinfect",
    "log10_ic80_ref",
    "log10_prod_virus",
    "log10_sf_ic50_invivo"
  )

  compartmentData <- list(
    central = list(analyte = "vrc01", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "vrc01", units = "mg", specimen = "tissue", verified = TRUE),
    target = list(
      analyte = "HIV-1-susceptible CD4+ target cells",
      units = "cells/uL",
      specimen = "not applicable",
      verified = TRUE
    ),
    infected = list(
      analyte = "productively HIV-1-infected cells",
      units = "cells/uL",
      specimen = "not applicable",
      verified = TRUE
    ),
    virus = list(analyte = "HIV-1 RNA (virions)", units = "copies/uL", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 158L,
    n_studies = 2L,
    age_range = "18-50 years (AMP eligibility)",
    weight_range = "Not reported for the analysis cohort",
    sex_female_pct = NA_real_,
    race_ethnicity = "Not tabulated; HVTN 703/HPTN 081 enrolled women in sub-Saharan Africa and HVTN 704/HPTN 085 enrolled cisgender men and transgender persons in the Americas and Switzerland",
    disease_state = "Adults without HIV-1 at enrolment who acquired HIV-1 by week 80 of the AMP trials (breakthrough infections), pre-ART viral loads",
    dose_range = "VRC01 10 mg/kg or 30 mg/kg IV, or saline placebo, every 8 weeks for ten infusions",
    regions = "Sub-Saharan Africa (HVTN 703/HPTN 081); Brazil, Peru, USA and Switzerland (HVTN 704/HPTN 085)",
    n_by_arm = "Viral-dynamics parameters in Supplementary Data 3 for 62 placebo and 96 VRC01 recipients (53 at 10 mg/kg, 43 at 30 mg/kg); the PKPD-V fit (estimation of rho) used the 96 VRC01 recipients",
    notes = "Reeves 2023 Methods (AMP trials, AMP study participants, Post-acquisition viral load analysis); Supplementary Table 1 and Supplementary Data 3. The VRC01 PK parameters come from the AMP popPK model of Seaton 2023 (ref. 84), refitted here and reported in Supplementary Table 4. The viral-dynamics fixed effects come from the authors' RV217 acute-infection model (Reeves 2021, ref. 43)."
  )

  ini({
    # ---- VRC01 PK: Supplementary Table 4 (Monolix SAEM). Typical values are
    # for HVTN 703/HPTN 081 (STUDY_HVTN704 = 0) at 70 kg.
    lcl <- log(0.575); label("Clearance from the central compartment (L/day)") # Suppl. Table 4: CL = 0.575 L/day (RSE 2.06%)
    lvc <- log(3.532); label("Volume of the central compartment (L)") # Suppl. Table 4: Vc = 3.532 L (RSE 4.46%)
    lq <- log(0.676); label("Inter-compartmental distribution clearance (L/day)") # Suppl. Table 4: Q = 0.676 L/day (RSE 1.93%)
    lvp <- log(4.749); label("Volume of the peripheral compartment (L)") # Suppl. Table 4: Vp = 4.749 L (RSE 2.12%)
    cov_wt_cl <- 0.331; label("Power exponent of body weight on CL (unitless)") # Suppl. Table 4: 'Body weight influence on CL' = 0.331 (RSE 21.39%)
    cov_study_hvtn704_cl <- 0.111; label("Log-scale effect of HVTN 704/HPTN 085 vs HVTN 703/HPTN 081 on CL (unitless)") # Suppl. Table 4: 'Study influence on CL' = 0.111 (RSE 24.99%)
    cov_study_hvtn704_vp <- 0.165; label("Log-scale effect of HVTN 704/HPTN 085 vs HVTN 703/HPTN 081 on Vp (unitless)") # Suppl. Table 4: 'Study influence on Vp' = 0.165 (RSE 16.41%)

    # ---- Viral dynamics, Methods Eq. 5 with the authors' Monolix model
    # PKPD_Holte.txt. Values carried from the authors' RV217 model ('Previous
    # RV217' column of Supplementary Table 5) were held fixed in every AMP fit.
    lkprod_target <- fixed(log(38.26)); label("Production rate of susceptible target cells alpha_S (cells/uL/day)") # Suppl. Table 5: alpha_S = 38.26 (Previous RV217); no IIV
    lkdeath_target <- fixed(log(6.77e-4)); label("Death rate of susceptible target cells delta_S (1/day)") # Suppl. Table 5: delta_S x 10^4 = 6.77 (Previous RV217)
    log10_kinfect <- fixed(-4.33); label("log10 viral infectivity beta (log10 uL/virion/day)") # Suppl. Table 5: log10 beta = -4.33 (Previous RV217)
    log10_prod_virus <- fixed(1.32); label("log10 viral production rate pi at the reference IC80 (log10 virions/cell/day)") # Suppl. Table 5: log10 pi = 1.32 (Previous RV217)
    lkdeath_infected <- fixed(log(0.43)); label("Density-dependent infected-cell removal rate kappa; units (cells/uL)^-n per day, shown at the typical n ((cells/uL)^-0.14/day)") # Suppl. Table 5: kappa = 0.43 (Previous RV217)
    lpow_infected_density <- fixed(log(0.14)); label("Holte-Cardozo power-law exponent n of infected-cell density (unitless)") # Suppl. Table 5: n = 0.14 (Previous RV217)
    lkel_virus <- fixed(log(23)); label("Viral clearance rate gamma (1/day)") # Suppl. Table 5: gamma = 23 (Previous RV217); hard-coded g = 23 in PKPD_Holte.txt

    # Indirect (fitness-cost) effect of the acquired virus IC80 on log10 pi,
    # Methods Eq. 6, estimated on AMP placebo recipients.
    cov_ic80_hiv_envelope_prod_virus <- -0.07; label("Change in log10 pi per log10 unit of acquired-virus IC80 (unitless)") # Suppl. Table 5: b_pi = -0.07 (RSE 40.54%), 'Indirect effects' column
    log10_ic80_ref <- fixed(0.638); label("Centring value of log10 IC80 for the fitness-cost effect (log10 ug/mL)") # Methods Eq. 6 (median IC80, value not printed); 'log10(gmt80ls) - 0.638' in the authors' 03_placebo-pkpd-model.Rmd and 04_vrc01-pkpd-model.Rmd

    # Direct VRC01 effect, Methods Eq. 7.
    log10_sf_ic50_invivo <- 2.79823; label("log10 in vivo potency reduction factor rho (log10 unitless)") # Suppl. Table 5: log10 rho = 2.80 (RSE 5.52%); Supplementary Data 3 lrho_mode = 2.79823; Results rho = 628 (95% CI 313-1262)
    hill_imp <- fixed(1.2318108); label("Mean Hill exponent used when the IC80 is censored at 100 ug/mL (unitless)") # Methods (Dose-response curve analysis) 'population mean Hill slope'; Supplementary Data 3 hill_ls of the 21 censored VRC01 recipients = 1.2318108

    # ---- IIV. VRC01 PK: SDs of log-normal random effects, Suppl. Table 4.
    etalcl ~ 0.029584 # Suppl. Table 4: SD 0.172 (CV 17.19%); 0.172^2
    etalvc ~ 0.061504 # Suppl. Table 4: SD 0.248 (CV 24.77%); 0.248^2
    etalq ~ 0.004096 # Suppl. Table 4: SD 0.064 (CV 6.38%); 0.064^2
    etalvp ~ 0.021025 # Suppl. Table 4: SD 0.145 (CV 14.55%); 0.145^2

    # Viral dynamics: delta_S and kappa log-normal, log10 beta and log10 pi
    # normal on the log10 scale (Suppl. Table 5 legend). One correlation block
    # {delta_S, log10 beta, kappa, log10 pi} as in set_holte_corr_rsif() of the
    # authors' code. SDs 1.37, 0.61, 0.39 (Previous RV217) and 0.14
    # (Indirect effects); correlations from the 'Present RV217' column:
    # r(dS,lb) 0.91, r(dS,k) -0.77, r(dS,lp) -0.22, r(lb,k) -0.71,
    # r(lb,lp) -0.41, r(k,lp) 0.18. Covariance = r * SD_i * SD_j.
    etalkdeath_target + etalog10_kinfect + etalkdeath_infected + etalog10_prod_virus ~ c(
      1.8769,
      0.760487, 0.3721,
      -0.411411, -0.168909, 0.1521,
      -0.042196, -0.035014, 0.009828, 0.0196
    )
    etalpow_infected_density ~ fixed(0.0676) # Suppl. Table 5: omega_n = 0.26 (Previous RV217); 0.26^2

    # ---- Residual error
    propSd <- 0.188; label("Proportional residual error on VRC01 concentration (fraction)") # Suppl. Table 4: 'Residual error (proportional)' = 0.188
    expSd_viral_load <- fixed(1.16); label("Log-normal residual error SD on viral load; natural-log scale (unitless)") # Suppl. Table 5: sigma_V = 1.16 (Previous RV217); Monolix obs_dist = 'lognormal', error_model = 'constant' in the authors' scripts, so the SD is on the natural-log scale (0.504 log10)
  })
  model({
    # VRC01 PK (dose in mg, volumes in L, so Cc is mg/L = ug/mL)
    cl <- exp(lcl + etalcl + cov_study_hvtn704_cl * STUDY_HVTN704) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp + cov_study_hvtn704_vp * STUDY_HVTN704)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Viral-dynamics parameters
    kprod_target <- exp(lkprod_target)
    kdeath_target <- exp(lkdeath_target + etalkdeath_target)
    beta_v <- 10^(log10_kinfect + etalog10_kinfect)
    pi_v <- 10^(log10_prod_virus + cov_ic80_hiv_envelope_prod_virus * (log10(IC80_HIV_ENVELOPE) - log10_ic80_ref) + etalog10_prod_virus)
    kdeath_infected <- exp(lkdeath_infected + etalkdeath_infected)
    pow_infected_density <- exp(lpow_infected_density + etalpow_infected_density)
    kel_virus <- exp(lkel_virus)
    rho <- 10^log10_sf_ic50_invivo

    # Hill exponent of the in vitro neutralization curve (Methods Eq. 3); an
    # IC80 censored at the 100 ug/mL assay limit takes the mean exponent.
    hill <- hill_imp
    if (IC80_HIV_ENVELOPE < 100) {
      hill <- -log(4) / log(IC50_HIV_ENVELOPE / IC80_HIV_ENVELOPE)
    }

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    Cc <- central / vc

    # Neutralization nu = 1 / (1 + (PT50 / rho)^-h), PT50 = Cc / IC50 (Eq. 7);
    # infection proceeds at beta * (1 - nu).
    beta_eff <- beta_v / (1 + (Cc / (IC50_HIV_ENVELOPE * rho))^hill)

    # Target-cell-limited model with Holte-Cardozo density-dependent death
    # kappa * I^n * I (Eq. 5). The virion loss on infection (- beta S V) in the
    # virus equation is in the authors' Monolix and rxode code, not in the
    # printed equation. Before infection all three viral terms are zero and
    # target cells sit at alpha_S / delta_S. The max(., 0) guards keep the
    # fractional power and the infection terms defined if round-off takes a
    # state below zero; they do not change a non-negative solution.
    infected_pos <- max(infected, 0)
    virus_pos <- max(virus, 0)
    infection <- beta_eff * target * virus_pos
    target(0) <- kprod_target / kdeath_target
    d/dt(target) <- kprod_target - kdeath_target * target - infection
    d/dt(infected) <- infection - kdeath_infected * infected_pos^pow_infected_density * infected
    d/dt(virus) <- pi_v * infected - kel_virus * virus - infection

    # Acquisition is two simultaneous doses of amount 1e-5 (0.01 copies/mL):
    # one into `virus` and one into `infected`, the latter scaled to the
    # quasi-equilibrium I0 = gamma * V0 / pi (Methods initial conditions;
    # depot(target = P, p = g/pv) in PKPD_Holte.txt).
    f(infected) <- kel_virus / pi_v

    # Model virus is copies/uL; observed viral load is copies/mL.
    viral_load <- virus * 1000
    log10_viral_load <- log10(max(viral_load, 1e-10))

    Cc ~ prop(propSd)
    viral_load ~ lnorm(expSd_viral_load)
  })
}
