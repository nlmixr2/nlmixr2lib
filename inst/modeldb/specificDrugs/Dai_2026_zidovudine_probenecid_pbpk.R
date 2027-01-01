Dai_2026_zidovudine_probenecid_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, transporter-mediated drug-drug interaction with",
    "endoplasmic-reticulum transport). The Dai 2026 zidovudine (ZDV),",
    "ZDV-glucuronide (GZDV) and probenecid (PROB) PBPK models solved",
    "simultaneously as the four-site inhibition DDI model. ZDV and its",
    "glucuronide move across the hepatocyte plasma membrane (PM) by",
    "passive diffusion and OAT2-mediated active uptake, and across the ER",
    "membrane by bidirectional OAT2-mediated transport; UGT irreversibly",
    "converts ER-luminal ZDV to GZDV. PROB (the perpetrator) inhibits four",
    "sites: PM uptake of ZDV (Ki_PM_ZDV), ER transport of ZDV and of GZDV",
    "(fixed in vitro Ki scaled by lambda_ER_ZDV / lambda_ER_GZDV), and UGT",
    "metabolism (fixed Ki scaled by lambda_UGT). The paper's headline",
    "finding is that only ER-associated ZDV transport inhibition",
    "(lambda_ER_ZDV ~ 2, fmER ~ 1) converges stably and reproduces the",
    "clinical interaction; the simplified model (ER-ZDV inhibition alone)",
    "is recovered by setting fmPM, lambda_ER_GZDV and lambda_UGT so only",
    "that term is active. Dosing the PROB states with zero amount recovers",
    "the ZDV-administered-alone arm. The renal DDI is NOT mechanistic: the",
    "paper swaps fixed renal-clearance inputs between scenarios. The model",
    "ships the pre-PROB (undisturbed) CLR values clr_zdv = 12.3 and",
    "clr_gzdv = 19.21 L/h, so the bare model with no PROB dose is the",
    "ZDV-alone control; the DDI reproduction sets the post-PROB CLR 7.47",
    "and 5.71 L/h alongside the PROB dose (see the vignette). Transport and",
    "metabolism parameters are the bottom-up IVIVE-scaled in vitro values;",
    "VB1, VB2, KGI, CLother and SF are the bottom-up CGNM fits; the DDI",
    "inhibition parameters are the four-site, post-PROB-CLR fit. No",
    "between-subject variability or residual-error model is reported (CGNM",
    "fitting), so propSd is a placeholder and there are no etas."
  )
  reference <- paste(
    "Dai S, Kito T, Maeda K, et al.",
    "Endoplasmic Reticulum-Localized Organic Anion Transporter 2 Mediates",
    "the Zidovudine-Probenecid Interaction.",
    "Clin Pharmacol Ther. 2026.",
    "doi:10.1002/cpt.70592. PMID:43200689. PMCID:PMC13878263.",
    "The 15-state ODE system is transcribed from the Supplementary Text",
    "('Construction of the in vitro and PBPK models'); parameters are",
    "Table 1 (base, PROB and four-site DDI fits), Table S1 (fixed",
    "physiology and Ki values) and Table S3 (in vitro Km values).",
    "Clinical ZDV/GZDV data are de Miranda et al., Clin Pharmacol Ther.",
    "1989;46:494-500 (doi:10.1038/clpt.1989.176); PROB data are",
    "Emanuelsson et al. (as cited therein).",
    sep = " "
  )
  vignette <- "Dai_2026_zidovudine_probenecid"
  units <- list(time = "h", dosing = "nmol", concentration = "nmol/L")
  dosing <- c("depot_zdv", "depot_prob")

  covariateData <- list()

  # Every state carries a `_zdv`, `_gzdv` or `_prob` suffix because the
  # three species are solved in one system, so none is the bare canonical
  # name. `eh` = extracellular hepatic (sinusoidal/interstitial) space,
  # `hc` = total hepatocyte intracellular, `extraer` = hepatocyte space
  # outside the ER; ER-luminal amounts are the differences (hc - extraer).
  paper_specific_compartments <- c(
    "depot_zdv",
    "gut_zdv",
    "eh_zdv",
    "central_zdv",
    "hc_zdv",
    "extraer_zdv",
    "hc_gzdv",
    "extraer_gzdv",
    "eh_gzdv",
    "central_gzdv",
    "depot_prob",
    "liver_prob",
    "central_prob",
    "adipose_zdv",
    "muscle_zdv"
  )
  paper_specific_parameters <- c(
    "ivive_scale",
    "k_gut_zdv_eh_zdv",
    "foat2_pm",
    "foat2_er",
    "sf_ki_er_zdv",
    "sf_ki_er_gzdv",
    "sf_ki_ugt",
    "psdif_zdv",
    "psdif_gzdv",
    "psact_zdv",
    "clr_zdv",
    "clr_gzdv",
    "ki_oat2_zdv",
    "ki_oat2_gzdv",
    "ki_u_ugt",
    "ki_pm_zdv",
    "f_zdv",
    "f_prob",
    "lk_gastric_emptying_zdv"
  )

  compartmentData <- list(
    depot_zdv = list(analyte = "zidovudine", units = "nmol", specimen = "administration site", verified = TRUE),
    gut_zdv = list(analyte = "zidovudine", units = "nmol", specimen = "administration site", verified = TRUE),
    eh_zdv = list(analyte = "zidovudine", units = "nmol/L", specimen = "tissue", verified = TRUE),
    central_zdv = list(analyte = "zidovudine", units = "nmol/L", specimen = "plasma", verified = TRUE),
    hc_zdv = list(analyte = "zidovudine", units = "nmol/L", specimen = "tissue", verified = TRUE),
    extraer_zdv = list(analyte = "zidovudine", units = "nmol/L", specimen = "tissue", verified = TRUE),
    hc_gzdv = list(analyte = "zidovudine glucuronide", units = "nmol/L", specimen = "tissue", verified = TRUE),
    extraer_gzdv = list(analyte = "zidovudine glucuronide", units = "nmol/L", specimen = "tissue", verified = TRUE),
    eh_gzdv = list(analyte = "zidovudine glucuronide", units = "nmol/L", specimen = "tissue", verified = TRUE),
    central_gzdv = list(analyte = "zidovudine glucuronide", units = "nmol/L", specimen = "plasma", verified = TRUE),
    depot_prob = list(analyte = "probenecid", units = "nmol", specimen = "administration site", verified = TRUE),
    liver_prob = list(analyte = "probenecid", units = "nmol/L", specimen = "tissue", verified = TRUE),
    central_prob = list(analyte = "probenecid", units = "nmol/L", specimen = "plasma", verified = TRUE),
    adipose_zdv = list(analyte = "zidovudine", units = "nmol/L", specimen = "tissue", verified = TRUE),
    muscle_zdv = list(analyte = "zidovudine", units = "nmol/L", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 7L,
    n_studies = 2L,
    disease_state = "adults with AIDS or AIDS-related complex (ZDV/GZDV); healthy adults (PROB)",
    dose_range = paste(
      "2 mg/kg oral ZDV with and without 500 mg oral PROB (de Miranda",
      "1989); 500 mg oral PROB alone (Emanuelsson)"
    ),
    notes = paste(
      "The interaction reproduced is the seven-patient study of de Miranda",
      "et al. 1989, in which PROB raised the ZDV plasma AUC 1.88-fold and",
      "Cmax 1.47-fold and the GZDV AUC 2.18-fold and Cmax 1.15-fold, and",
      "lowered renal clearance from 12.3 to 7.47 L/h (ZDV) and 19.21 to",
      "5.71 L/h (GZDV). Body physiology is the standard 70 kg adult, so the",
      "subjects enter only as the observed summary statistics the",
      "simulation is compared against, not as a fitted population."
    )
  )

  ini({
    # =========================================================
    # Fixed physiology and physicochemistry -- Table S1.
    # =========================================================
    bpr <- fixed(0.86)
    label("Blood-to-plasma concentration ratio (unitless)") # Table S1: BP 0.86
    fu_zdv <- fixed(0.75)
    label("Unbound fraction of ZDV in plasma (fraction)") # Table S1: fuZDV 0.75
    fu_gzdv <- fixed(0.9)
    label("Unbound fraction of GZDV in plasma (fraction)") # Table S1: fuGZDV 0.9
    fu_prob <- fixed(0.12)
    label("Unbound fraction of PROB in plasma (fraction)") # Table S1: fuPROB 0.12
    v_extracellular <- fixed(0.51)
    label("Hepatic extracellular (sinusoidal/interstitial) volume (L)") # Table S1: VExtracellular Space 0.51 L
    v_liver <- fixed(1.69)
    label("Liver volume (L)") # Table S1: VLiver 1.69 L
    v_adipose <- fixed(10)
    label("Adipose volume (L)") # Table S1: Vadipose 10 L
    v_muscle <- fixed(35)
    label("Muscle volume (L)") # Table S1: Vmuscle 35 L
    q_liver <- fixed(87)
    label("Hepatic blood flow (L/h)") # Table S1: QLiver 87.00 L/h/body
    q_adipose <- fixed(15.6)
    label("Adipose blood flow (L/h)") # Table S1: Qadipose 15.60 L/h/body
    q_muscle <- fixed(45)
    label("Muscle blood flow (L/h)") # Table S1: Qmuscle 45.00 L/h/body
    kp_prob_liver <- fixed(2.21)
    label("PROB liver-to-plasma partition coefficient (unitless)") # Table S1: Kph,PB 2.21
    kp_adipose_zdv <- fixed(0.86)
    label("ZDV adipose-to-plasma partition coefficient (unitless)") # Table S1: Kpadipose_ZDV 0.86
    kp_muscle_zdv <- fixed(1.15)
    label("ZDV muscle-to-plasma partition coefficient (unitless)") # Table S1: Kpmuscle_ZDV 1.15
    f_zdv <- fixed(0.64)
    label("ZDV oral bioavailability (fraction)") # Table S1: FZDV 0.64
    f_prob <- fixed(1)
    label("PROB oral bioavailability (fraction)") # Table S1: FPROB 1
    lk_gastric_emptying_zdv <- fixed(log(2.11))
    label("ZDV gastric emptying rate constant (1/h)") # Table S1: Ka1 2.11 /h (gastric emptying, Guo 2013)

    # Renal clearances -- Table S1. Shipped at the pre-PROB (undisturbed)
    # values; the DDI arm uses the post-PROB values 7.47 (ZDV) and 5.71
    # (GZDV) L/h, set in the vignette. See the vignette Errata.
    clr_zdv <- fixed(12.3)
    label("ZDV renal clearance (L/h)") # Table S1: CLRZDV 12.3 (pre-PROB); 7.47 post-PROB
    clr_gzdv <- fixed(19.21)
    label("GZDV renal clearance (L/h)") # Table S1: CLRGZDV 19.21 (pre-PROB); 5.71 post-PROB

    # =========================================================
    # Fixed inhibition constants -- Table S1. [inhibitor] in the ODE
    # inhibition terms is the UNBOUND hepatic PROB concentration
    # (fu_prob * liver_prob), per the main-text definition of Eqs (1)-(3);
    # see the vignette Errata for the supplement's bare-Y12 shorthand.
    # =========================================================
    ki_oat2_zdv <- fixed(3.25e3)
    label("PROB inhibition constant for OAT2-mediated ZDV transport (nmol/L)") # Table S1: KiOAT2_ZDV 3.25e3 nM
    ki_oat2_gzdv <- fixed(1.51e5)
    label("PROB inhibition constant for OAT2-mediated GZDV transport (nmol/L)") # Table S1: KiOAT2_GZDV 1.51e5 nM
    ki_u_ugt <- fixed(6.08e3)
    label("PROB unbound inhibition constant for UGT (nmol/L)") # Table S1: Ki,u,UGT 6.08e3 nM

    # =========================================================
    # Fixed Michaelis constants -- Table S3 (oocyte-derived for OAT2;
    # literature with 1% BSA for UGT), incorporated into the PBPK model.
    # =========================================================
    km_oat2_zdv <- fixed(87.9e3)
    label("Michaelis constant for OAT2-mediated ZDV transport (nmol/L)") # Table S3: KmOAT2_ZDV 87.9e3 nM
    km_oat2_gzdv <- fixed(75.0e3)
    label("Michaelis constant for OAT2-mediated GZDV transport (nmol/L)") # Table S3: KmOAT2_GZDV 75.0e3 nM
    km_ugt <- fixed(76.7e3)
    label("Michaelis constant for ZDV glucuronidation (nmol/L)") # Table S3: KmUGT 76.7e3 nM

    # =========================================================
    # Base PBPK model -- bottom-up IVIVE fit (Table 1). VB1, VB2, KGI,
    # CLother and SF are the CGNM fits; the PS and Vmax values are fixed to
    # the IVIVE-scaled in vitro ('Extrapolated values from in vitro').
    # =========================================================
    lvc_zdv <- fixed(log(6.96))
    label("Central (systemic) volume of distribution for ZDV (L)") # Table 1: VB1 bottom-up 6.96 L [6.95-6.98]
    lvc_gzdv <- fixed(log(5.06))
    label("Central (systemic) volume of distribution for GZDV (L)") # Table 1: VB2 bottom-up 5.06 L [5.06-5.07]
    k_gut_zdv_eh_zdv <- fixed(11.05)
    label("GI-to-hepatic-extracellular transfer rate constant (1/h)") # Table 1: KGI bottom-up 11.05 /h [11.04-11.06]
    lcl_other <- fixed(log(23.63))
    label("ZDV non-glucuronidation systemic clearance (L/h)") # Table 1: CLother bottom-up 23.63 L/h [23.63-23.65]
    ivive_scale <- fixed(31.25)
    label("IVIVE correction factor for transport and metabolism (unitless)") # Table 1: SF bottom-up 31.25 [31.24-31.25]
    psdif_zdv <- fixed(1.42)
    label("ZDV passive diffusion clearance across the PM (L/h)") # Table 1: PSdif_ZDV IVIVE-extrapolated 1.42 L/h
    psact_zdv <- fixed(0.54)
    label("ZDV active uptake clearance across the PM (L/h)") # Table 1: PSact_ZDV IVIVE-extrapolated 0.54 L/h
    psdif_gzdv <- fixed(53.76)
    label("GZDV passive diffusion clearance across the PM (L/h)") # Table 1: PSdif_GZDV IVIVE-extrapolated 53.76 L/h
    vmax_oat2_zdv <- fixed(2.60e6)
    label("Maximum OAT2-mediated ZDV transport rate (nmol/h)") # Table 1: VmaxOAT2_ZDV IVIVE-extrapolated 2.60e6 nmol/h
    vmax_oat2_gzdv <- fixed(2.07e8)
    label("Maximum OAT2-mediated GZDV transport rate (nmol/h)") # Table 1: VmaxOAT2_GZDV IVIVE-extrapolated 2.07e8 nmol/h
    vmax_ugt <- fixed(3.84e6)
    label("Maximum ZDV glucuronidation rate (nmol/h)") # Table 1: VmaxUGT IVIVE-extrapolated 3.84e6 nmol/h

    # =========================================================
    # PROB PBPK model -- CGNM fit (Table 1), fixed in the DDI model.
    # =========================================================
    lka_prob <- fixed(log(0.20))
    label("PROB first-order absorption rate constant (1/h)") # Table 1: ka_prob 0.20 /h [0.18-0.24]
    clint_h <- fixed(9.44)
    label("PROB hepatic intrinsic clearance (L/h)") # Table 1: CLint,h 9.44 L/h [9.24-9.58]
    lvc_prob <- fixed(log(4.19))
    label("Central (systemic) volume of distribution for PROB (L)") # Table 1: VB3 4.19 L [3.77-4.95]

    # =========================================================
    # DDI inhibition parameters -- four-site inhibition model with
    # post-PROB CLR (Table 1, bottom-up IVIVE median fit).
    # =========================================================
    ki_pm_zdv <- fixed(1.05e4)
    label("PROB inhibition constant for PM ZDV uptake (nmol/L)") # Table 1: Ki_PM_ZDV 1.05e4 nM [1.94e2-5.00e4]
    foat2_pm <- fixed(0.98)
    label("OAT2 fraction of total PM transport clearance (fraction)") # Table 1: fmPM 0.98 [2.17e-4-1.00]
    sf_ki_er_zdv <- fixed(2.34)
    label("Empirical scaling factor on the ER ZDV Ki (unitless)") # Table 1: lambda_ER_ZDV 2.34 [0.91-4.26]
    sf_ki_er_gzdv <- fixed(2.29e3)
    label("Empirical scaling factor on the ER GZDV Ki (unitless)") # Table 1: lambda_ER_GZDV 2.29e3 [5.61e-2-7.33e8]
    foat2_er <- fixed(1.00)
    label("OAT2 fraction of total ER transport clearance (fraction)") # Table 1: fmER 1.00 [0.97-1.00]
    sf_ki_ugt <- fixed(9.47)
    label("Empirical scaling factor on the UGT Ki (unitless)") # Table 1: lambda_UGT 9.47 [8.87e-2-6.59e6]
    fm_ugt <- fixed(0.78)
    label("OAT2-dependent fraction of UGT metabolic clearance (fraction)") # Table 1: fmUGT 0.78 [1.45e-6-1.00]

    # Residual error. CGNM fitting reports no residual-error model, so this
    # is a placeholder held constant to keep the model simulable; see the
    # vignette Errata.
    propSd <- fixed(0.1)
    label("Proportional residual error (fraction)") # not reported; placeholder
  })

  model({
    # VExtra-ER was assumed to be the hepatocyte volume minus the ER volume,
    # with the ER taken as 3% of hepatocyte volume (Table S3 note b), so the
    # in vivo Y6/Y8 denominator VExtra-ER x VLiver / Vhepatocyte reduces to
    # 0.97 x VLiver.
    v_er_denom <- 0.97 * v_liver
    cl_other <- exp(lcl_other)
    k_gastric_emptying_zdv <- exp(lk_gastric_emptying_zdv)
    ka_prob <- exp(lka_prob)
    vc_zdv <- exp(lvc_zdv)
    vc_gzdv <- exp(lvc_gzdv)
    vc_prob <- exp(lvc_prob)

    # ER-luminal (ER - extra-ER) amounts drive OAT2 ER transport and UGT.
    er_zdv <- hc_zdv - extraer_zdv
    er_gzdv <- hc_gzdv - extraer_gzdv

    # Inhibition denominators (Eqs. 1-3). [inhibitor] is the UNBOUND hepatic
    # PROB concentration (fu_prob * liver_prob): the main-text Eqs (1)-(3)
    # and prose define [inhibitor] as unbound PROB, and the in vitro Ki
    # values are unbound constants, so fu_prob is applied even though the
    # supplement's expanded ODE writes the inhibitor as the bare state Y12.
    # See the vignette Errata.
    liver_prob_unbound <- fu_prob * liver_prob
    inh_pm <- 1 + liver_prob_unbound / ki_pm_zdv
    inh_er_zdv <- 1 + liver_prob_unbound * sf_ki_er_zdv / ki_oat2_zdv
    inh_er_gzdv <- 1 + liver_prob_unbound * sf_ki_er_gzdv / ki_oat2_gzdv
    inh_ugt <- 1 + liver_prob_unbound * sf_ki_ugt / ki_u_ugt

    # PM ZDV uptake from hepatic extracellular (eh_zdv): passive + OAT2
    # (PROB-inhibitable fmPM part) + non-OAT2 (1-fmPM) part.
    pm_in_zdv <- ivive_scale * psdif_zdv * eh_zdv * fu_zdv * bpr +
      ivive_scale * psact_zdv * foat2_pm * eh_zdv * fu_zdv * bpr / inh_pm +
      ivive_scale * psact_zdv * (1 - foat2_pm) * eh_zdv * fu_zdv * bpr

    # UGT conversion of ER-luminal ZDV to GZDV (PROB-inhibitable fmUGT part
    # + non-inhibitable (1-fmUGT) part).
    ugt_flux <- ivive_scale * vmax_ugt * er_zdv * bpr * fm_ugt / (inh_ugt * (km_ugt + er_zdv)) +
      (1 - fm_ugt) * ivive_scale * vmax_ugt * er_zdv * bpr / (km_ugt + er_zdv)

    # ZDV absorption (stomach -> GI -> hepatic extracellular).
    d/dt(depot_zdv) <- -k_gastric_emptying_zdv * depot_zdv
    f(depot_zdv) <- f_zdv
    d/dt(gut_zdv) <- k_gastric_emptying_zdv * depot_zdv - k_gut_zdv_eh_zdv * gut_zdv

    # Hepatic extracellular ZDV (Y3).
    d/dt(eh_zdv) <- (k_gut_zdv_eh_zdv * gut_zdv - q_liver * eh_zdv * fu_zdv * bpr +
      q_liver * central_zdv * bpr - pm_in_zdv +
      ivive_scale * psdif_zdv * extraer_zdv * bpr - cl_other * eh_zdv * fu_zdv * bpr) / v_extracellular

    # Central ZDV (Y4).
    d/dt(central_zdv) <- (q_liver * eh_zdv * fu_zdv * bpr - q_liver * central_zdv * bpr -
      clr_zdv * central_zdv * bpr * fu_zdv -
      q_adipose * (central_zdv - adipose_zdv / kp_adipose_zdv) -
      q_muscle * (central_zdv - muscle_zdv / kp_muscle_zdv)) / vc_zdv

    # Total hepatocyte ZDV (Y5): PM influx in, UGT and ER-reflux out.
    d/dt(hc_zdv) <- (pm_in_zdv - ugt_flux - ivive_scale * psdif_zdv * extraer_zdv * bpr) / v_liver

    # Extra-ER ZDV (Y6): PM influx, passive reflux, bidirectional OAT2 ER
    # transport between extra-ER and ER lumen.
    d/dt(extraer_zdv) <- (pm_in_zdv - ivive_scale * psdif_zdv * extraer_zdv * bpr -
      ivive_scale * vmax_oat2_zdv * foat2_er * extraer_zdv * bpr / (inh_er_zdv * (km_oat2_zdv + extraer_zdv)) +
      ivive_scale * vmax_oat2_zdv * foat2_er * er_zdv * bpr / (inh_er_zdv * (km_oat2_zdv + er_zdv)) -
      ivive_scale * vmax_oat2_zdv * (1 - foat2_er) * extraer_zdv * bpr / (km_oat2_zdv + extraer_zdv) +
      ivive_scale * vmax_oat2_zdv * (1 - foat2_er) * er_zdv * bpr / (km_oat2_zdv + er_zdv)) / v_er_denom

    # Total hepatocyte GZDV (Y7): UGT formation, PM exchange with eh_gzdv.
    d/dt(hc_gzdv) <- (ugt_flux - ivive_scale * psdif_gzdv * extraer_gzdv * bpr +
      ivive_scale * psdif_gzdv * eh_gzdv * fu_gzdv * bpr) / v_liver

    # Extra-ER GZDV (Y8): bidirectional OAT2 ER transport, PM exchange.
    d/dt(extraer_gzdv) <- (ivive_scale * vmax_oat2_gzdv * foat2_er * er_gzdv * bpr / (inh_er_gzdv * (km_oat2_gzdv + er_gzdv)) -
      ivive_scale * vmax_oat2_gzdv * foat2_er * extraer_gzdv * bpr / (inh_er_gzdv * (km_oat2_gzdv + extraer_gzdv)) +
      ivive_scale * vmax_oat2_gzdv * (1 - foat2_er) * er_gzdv * bpr / (km_oat2_gzdv + er_gzdv) -
      ivive_scale * vmax_oat2_gzdv * (1 - foat2_er) * extraer_gzdv * bpr / (km_oat2_gzdv + extraer_gzdv) -
      ivive_scale * psdif_gzdv * extraer_gzdv * bpr +
      ivive_scale * psdif_gzdv * eh_gzdv * fu_gzdv * bpr) / v_er_denom

    # Hepatic extracellular GZDV (Y9).
    d/dt(eh_gzdv) <- (ivive_scale * psdif_gzdv * extraer_gzdv * bpr -
      ivive_scale * psdif_gzdv * eh_gzdv * fu_gzdv * bpr -
      q_liver * eh_gzdv * fu_gzdv * bpr + q_liver * central_gzdv * bpr) / v_extracellular

    # Central GZDV (Y10).
    d/dt(central_gzdv) <- (q_liver * eh_gzdv * fu_gzdv * bpr - q_liver * central_gzdv * bpr -
      clr_gzdv * central_gzdv * bpr * fu_gzdv) / vc_gzdv

    # PROB absorption, hepatic and central disposition (rapid liver
    # equilibrium, Y11-Y13).
    d/dt(depot_prob) <- -ka_prob * depot_prob
    f(depot_prob) <- f_prob
    d/dt(liver_prob) <- (ka_prob * depot_prob - q_liver * liver_prob * bpr / kp_prob_liver +
      q_liver * central_prob * bpr - clint_h * liver_prob * fu_prob / kp_prob_liver) / v_liver
    d/dt(central_prob) <- (q_liver * liver_prob * bpr / kp_prob_liver -
      q_liver * central_prob * bpr) / vc_prob

    # ZDV peripheral tissues (Yadipose, Ymuscle).
    d/dt(adipose_zdv) <- q_adipose * (central_zdv - adipose_zdv / kp_adipose_zdv) / v_adipose
    d/dt(muscle_zdv) <- q_muscle * (central_zdv - muscle_zdv / kp_muscle_zdv) / v_muscle

    # Observations: plasma ZDV (the DDI endpoint), plasma GZDV and plasma
    # PROB. States Y3-Y13 and the tissue states are concentrations, so the
    # central states are plasma concentrations directly.
    Cc <- central_zdv
    Cgzdv <- central_gzdv
    Cprob <- central_prob
    Cc ~ prop(propSd)
  })
}
