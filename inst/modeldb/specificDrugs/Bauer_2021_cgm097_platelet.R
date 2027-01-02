Bauer_2021_cgm097_platelet <- function() {
  description <- paste0(
    "Sequential PK-PD model of platelet count for oral CGM097 (an HDM2 / ",
    "p53 inhibitor) in 46 patients with advanced solid tumours in the ",
    "first-in-human phase I study CGM097X2101 (NCT01760525; Bauer 2021). ",
    "A two-compartment pharmacokinetic model with a lagged first-order ",
    "absorption drives a semi-mechanistic myelosuppression model modified ",
    "from Friberg et al.: a self-renewing progenitor compartment ",
    "(precursor1) feeds a three-stage maturation chain (precursor2-4) and ",
    "a circulating platelet compartment (circ_plt), with a systemic ",
    "feedback on progenitor proliferation and a local feedback between ",
    "maturation stages. CGM097 reduces progenitor proliferation through a ",
    "direct concentration effect and an indirect effect driven by a slow ",
    "cumulative-exposure effect compartment, and additionally impairs the ",
    "systemic feedback. Platelet transfusion events enter circ_plt as ",
    "doses. The companion GDF-15 biomarker model is Bauer_2021_cgm097_gdf15."
  )
  reference <- paste(
    "Bauer S, Demetri GD, Halilovic E, Dummer R, Meille C, Tan DSW,",
    "Guerreiro N, Jullion A, Ferretti S, Jeay S, Van Bree L, Hourcade-Potelleret F,",
    "Wuerthner JU, Fabre C, Cassier PA.",
    "Pharmacokinetic-pharmacodynamic guided optimisation of dose and schedule",
    "of CGM097, an HDM2 inhibitor, in preclinical and clinical studies.",
    "Br J Cancer. 2021;125(5):687-698. doi:10.1038/s41416-021-01444-4.",
    "Model equations in Supplementary Data; parameter estimates in",
    "Supplementary Table S2 (PK and PD Platelet rows).",
    pow_drug_effect_indirect = " "
  )
  vignette <- "Bauer_2021_cgm097"
  paper_specific_parameters <- c("lincrement_plt_transfusion", "coef_effect_pow_feedback_systemic")

  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL (Cc, CGM097 plasma); platelet count circ_plt in 10^9/L (G/L)"
  )

  compartmentData <- list(
    depot = list(analyte = "CGM097", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "CGM097", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "CGM097", units = "mg", specimen = "plasma", verified = TRUE),
    effect = list(
      analyte = "CGM097 cumulative-exposure effect site",
      units = "ng/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    precursor1 = list(
      analyte = "platelet progenitors (self-renewing)",
      units = "10^9/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    precursor2 = list(
      analyte = "maturing platelet precursors",
      units = "10^9/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    precursor3 = list(
      analyte = "maturing platelet precursors",
      units = "10^9/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    precursor4 = list(
      analyte = "maturing platelet precursors",
      units = "10^9/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    circ_plt = list(analyte = "platelets", units = "10^9/L", specimen = "whole blood", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Only covariate retained in the final model: a power effect on the",
        "apparent central volume V1/F (Supplementary Table S2, 'beta V_tBWkg'",
        "= 1.12). The reference weight is not reported in the paper; the",
        "standard 70 kg is assumed here (see vignette Assumptions and",
        "deviations)."
      ),
      source_name = "WT"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 46L,
    n_studies = 1L,
    age_range = "mean 53.6 years (SD 10.33), 82.4% < 65 years (Table 1, all 51 enrolled patients)",
    sex_female_pct = 56.9,
    disease_state = paste(
      "Locally advanced or metastatic solid tumours (melanoma, colorectal,",
      "soft-tissue sarcoma, osteosarcoma, renal cell carcinoma and others)",
      "with TP53 wild-type status; baseline platelet count typical value 276 x 10^9/L"
    ),
    dose_range = paste(
      "CGM097 10-400 mg orally three times weekly continuously (regimen 1)",
      "or 300-700 mg three times weekly 2 weeks on / 1 week off (regimen 3)"
    ),
    regions = "Five centres across five countries",
    notes = paste(
      "Modelling dataset: 1919 observations (924 plasma PK, 717 platelet,",
      "278 GDF-15) and 20 platelet transfusion events from 46 patients (data",
      "cutoff January 2016). Platelet profiles followed up to ~20 months of",
      "treatment. See Bauer 2021 'Pharmacokinetic and pharmacodynamic",
      "modelling' and Table 1."
    )
  )

  ini({
    # ================================================================
    # PHARMACOKINETIC LAYER -- two-compartment, lagged first-order
    # absorption, linear elimination. Supplementary Table S2, PK rows.
    #
    # TEXT-VS-TABLE CONFLICT. The Results prose quotes Vc/F = 67 L,
    # ka = 1.42 /h and Tlag = 0.39 h, but Supplementary Table S2 (the
    # model-derived estimate table carrying RSE% and IIV) reports
    # V1/F = 92.6, ka = 2.05, Tlag = 0.383. The table is the final-model
    # source, so its values are used here; CL/F agrees (1.62 L/h). See
    # vignette Assumptions and deviations.
    # ================================================================
    lka <- log(2.05); label("First-order absorption rate constant (1/h)") # Table S2 PK: Ka 2.05 (RSE 17%)
    ltlag <- log(0.383); label("Absorption lag time (h)") # Table S2 PK: Tlag 0.383 (RSE 4%)
    lvc <- log(92.6); label("Apparent central volume of distribution (L)") # Table S2 PK: V1/F 92.6 (RSE 6%)
    cov_wt_vc <- 1.12; label("Power exponent on (WT / 70) for central volume (unitless)") # Table S2 PK: beta V_tBWkg 1.12 (RSE 20%)
    lcl <- log(1.62); label("Apparent clearance (L/h)") # Table S2 PK: CL/F 1.62 (RSE 10%)
    lq <- log(2.81); label("Apparent inter-compartmental clearance (L/h)") # Table S2 PK: Q/F 2.81 (RSE 31%)
    lvp <- log(7.11); label("Apparent peripheral volume of distribution (L)") # Table S2 PK: V2/F 7.11 (RSE 50%)

    # IIV reported as CV%; variance = log(1 + CV^2).
    etalka ~ 0.680295 # Table S2 PK: IIV Ka 98.7% CV; log(1 + 0.987^2)
    etaltlag ~ 0.046889 # Table S2 PK: IIV Tlag 21.9% CV; log(1 + 0.219^2)
    etalvc ~ 0.107599 # Table S2 PK: IIV V1/F 33.7% CV; log(1 + 0.337^2)
    etalcl ~ 0.370888 # Table S2 PK: IIV CL/F 67% CV; log(1 + 0.67^2)
    etalq ~ 0.223144 # Table S2 PK: IIV Q/F 50% CV; log(1 + 0.5^2)
    etalvp ~ 1.609438 # Table S2 PK: IIV V2/F 200% CV; log(1 + 2^2)

    # PK residual error (sigma_add 1 ng/mL fixed, sigma_prop 0.389) is in
    # the plasma-PK model Bauer_2021_cgm097; this sequential PK-PD model
    # observes only platelet count, so the PK layer is a driver here.

    # ================================================================
    # PLATELET LAYER -- modified Friberg semi-mechanistic model.
    # Supplementary Data equations; Supplementary Table S2, PD Platelet
    # rows. Positive structural parameters are carried on the log scale;
    # SEP, Spw and lPW are shape exponents (bare); cfr is signed (bare).
    # ================================================================
    lrbase <- log(276); label("Baseline platelet count PLTz (10^9/L)") # Table S2 PD Platelet: PLTz 276 (RSE 6%)
    lmtt <- log(264); label("Mean maturation time of drug-affected cells MMT (h)") # Table S2 PD Platelet: MMT 264 (RSE 13%)
    lincrement_plt_transfusion <- log(27.8); label("Platelet transfusion dose increment Alp (10^9/L)") # Table S2 PD Platelet: Alp 27.8 (RSE 27%)
    lke0 <- log(3.29e-08); label("Effect-compartment equilibration rate ke0 (1/h)") # Table S2 PD Platelet: ke0 3.29e-08 (RSE 12%)
    lslope_direct <- log(3.93e-05); label("Direct thrombocytopenia potency SlPd (mL/ng)") # Table S2 PD Platelet: SlPd 3.93e-05 (RSE 9%)
    lslope_indirect <- fixed(log(0.0176)); label("Indirect thrombocytopenia potency through the effect compartment SlPi (mL/ng)") # Table S2 PD Platelet: SlPi 0.0176 (fixed)
    pow_drug_effect_indirect <- 0.74; label("Power on the effect-compartment term in the indirect drug effect SEP (unitless)") # Table S2 PD Platelet: SEP 0.74 (RSE 0.46%)
    pow_feedback_systemic <- 0.595; label("Systemic feedback power Spw (unitless)") # Table S2 PD Platelet: Spw 0.595 (RSE 7%)
    coef_effect_pow_feedback_systemic <- -1.62; label("Drug effect potency on systemic feedback cfr (mL/ng)") # Table S2 PD Platelet: cfr -1.62 (RSE 20%)
    pow_feedback_local <- 0.146; label("Local feedback power lPW (unitless)") # Table S2 PD Platelet: lPW 0.146 (RSE 6%)

    etalrbase ~ 0.154651 # Table S2 PD Platelet: IIV PLTz 40.9% CV; log(1 + 0.409^2)
    etalmtt ~ fixed(0.115614) # Table S2 PD Platelet: IIV MMT 35% CV; log(1 + 0.35^2)
    etalincrement_plt_transfusion ~ fixed(0.398776) # Table S2 PD Platelet: IIV Alp 70% CV; log(1 + 0.7^2)
    etalke0 ~ fixed(0.086178) # Table S2 PD Platelet: IIV ke0 30% CV; log(1 + 0.3^2)
    etalslope_direct ~ fixed(0.086178) # Table S2 PD Platelet: IIV SlPd 30% CV; log(1 + 0.3^2)
    etalslope_indirect ~ 2.385086 # Table S2 PD Platelet: IIV SlPi 314% CV (RSE 17%); log(1 + 3.14^2)
    etapow_feedback_systemic ~ fixed(0.039221) # Table S2 PD Platelet: IIV Spw 20% CV; log(1 + 0.2^2)
    etacoef_effect_pow_feedback_systemic ~ fixed(0.693147) # Table S2 PD Platelet: IIV cfr 100% CV; log(1 + 1^2)
    etapow_feedback_local ~ fixed(0.039221) # Table S2 PD Platelet: IIV lPW 20% CV; log(1 + 0.2^2)

    addSd_circ_plt <- fixed(5); label("Additive residual error on platelet count (10^9/L)") # Table S2 PD Platelet: sigma_add 5 (fixed)
    propSd_circ_plt <- 0.152; label("Proportional residual error on platelet count (fraction)") # Table S2 PD Platelet: sigma_prop 0.152 (RSE 4%)
  })

  model({
    # ---- PK layer ----
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag + etaltlag)
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    cl <- exp(lcl + etalcl)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    alag(depot) <- tlag

    # CGM097 plasma concentration (ng/mL): dose mg, V1 L -> mg/L = ug/mL;
    # x 1000 converts ug/mL to ng/mL to match the assay units.
    Cc <- central / vc * 1000

    # ---- Platelet layer (modified Friberg) ----
    rbase <- exp(lrbase + etalrbase)
    mtt <- exp(lmtt + etalmtt)
    increment_plt_transfusion <- exp(lincrement_plt_transfusion + etalincrement_plt_transfusion)
    ke0 <- exp(lke0 + etalke0)
    slope_direct <- exp(lslope_direct + etalslope_direct)
    slope_indirect <- exp(lslope_indirect + etalslope_indirect)
    spw_i <- pow_feedback_systemic * exp(etapow_feedback_systemic)
    cfr_i <- coef_effect_pow_feedback_systemic * exp(etacoef_effect_pow_feedback_systemic)
    locpw_i <- pow_feedback_local * exp(etapow_feedback_local)

    ktr <- 4 / mtt

    # Effect compartment accumulates cumulative exposure very slowly
    # (ke0 ~ 3e-8/h), reproducing the delayed, cumulative thrombocytopenia.
    d/dt(effect) <- ke0 * Cc - ke0 * effect
    effect(0) <- 0

    # max(., 0): past-dose integration noise can take the effect state or
    # Cc slightly negative, where the non-integer power SEP is NaN.
    epos <- max(effect, 0)
    ep <- slope_indirect * epos^pow_drug_effect_indirect + slope_direct * Cc

    # Feedbacks; floor the denominators so a transient near-zero count
    # cannot make the ratio Inf/NaN.
    p1_pos <- max(precursor1, 1e-8)
    circ_pos <- max(circ_plt, 1e-8)
    sfbk <- (rbase / circ_pos)^(spw_i * exp(cfr_i * effect))
    lfbk <- (rbase / p1_pos)^locpw_i

    precursor1(0) <- rbase
    precursor2(0) <- rbase
    precursor3(0) <- rbase
    precursor4(0) <- rbase
    circ_plt(0) <- rbase

    d/dt(precursor1) <- ktr * (sfbk - ep) * precursor1 - ktr * precursor1
    d/dt(precursor2) <- ktr * lfbk * precursor1 - ktr * precursor2
    d/dt(precursor3) <- ktr * lfbk * precursor2 - ktr * precursor3
    d/dt(precursor4) <- ktr * lfbk * precursor3 - ktr * precursor4
    d/dt(circ_plt) <- ktr * lfbk * precursor4 - ktr * circ_plt

    # Platelet transfusions enter circ_plt as dose events; each unit dose
    # delivers the fixed transfusion increment Alp (10^9/L).
    f(circ_plt) <- increment_plt_transfusion

    circ_plt ~ add(addSd_circ_plt) + prop(propSd_circ_plt)
  })
}
