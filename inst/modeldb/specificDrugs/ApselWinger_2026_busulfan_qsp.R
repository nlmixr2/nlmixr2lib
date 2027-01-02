# Quantitative systems pharmacology (QSP) model of host and donor neutrophil
# dynamics following paediatric haematopoietic cell transplantation (HCT)
# with busulfan-based conditioning, published by Apsel Winger et al. (2026),
# Br J Clin Pharmacol 92(2):568-578, doi:10.1002/bcp.70251.
#
# Complete model structure, species, initial parameters, reactions, and key
# parameter ranges were published by the authors in the companion Zenodo
# archive (https://zenodo.org/records/15831437, doi:10.5281/zenodo.15831437,
# Appendix 2.xlsx, Tabs 1-5) alongside individual patient data (Appendix 1.xlsx).
#
# Deterministic mechanistic QSP model: the paper does not estimate population
# fixed effects or IIV variances; instead, 100,000 parameterisations were
# sampled uniformly across the nine key-parameter ranges in Appendix 2 Tab 5
# and filtered per patient via Metropolis-Hastings Bayesian inference to form
# patient-specific digital twins. All parameters below are therefore wrapped
# in fixed() at their nominal reference values (Appendix 2 Tabs 3 and 5).

ApselWinger_2026_busulfan_qsp <- function() {
  description <- paste(
    "QSP. Mechanistic PK/PD model of host and donor neutrophil nadir and",
    "recovery following paediatric haematopoietic cell transplantation (HCT)",
    "with busulfan conditioning (Apsel Winger 2026; Zenodo Appendix 2).",
    "Twenty-five ODE states: one-compartment IV busulfan PK (central), five",
    "concomitant conditioning chemotherapy effect states (fludarabine,",
    "clofarabine, melphalan, thiotepa, cyclophosphamide; 8 h lag, 12 h",
    "half-life), a 5-stage delayed busulfan DNA-damage transit chain",
    "(ddamage1-ddamage5), parallel host (hpc, hn1-hn4, hanc) and donor",
    "(dpc_central, dpc_marrow, dn1-dn4, danc) neutrophil maturation pathways",
    "with bone-marrow crowding feedback, donor-host immune cross-killing, and",
    "endogenous/exogenous G-CSF receptor-binding feedback (gcsf).",
    "Deterministic (no IIV or residual error; per-patient calibration used",
    "uniform sampling over nine key parameter bounds)."
  )
  reference <- paste(
    "Apsel Winger B, Polli JW, Long-Boyle J, Weber A, Brooks J, Parikh J,",
    "Damian V (2026). Prediction of neutrophil nadir and recovery following",
    "paediatric haematopoietic cell transplantation with busulfan",
    "conditioning. Br J Clin Pharmacol 92(2):568-578.",
    "doi:10.1002/bcp.70251.",
    "Full SimBiology model specification and key parameter ranges in Zenodo",
    "Appendix 2.xlsx (doi:10.5281/zenodo.15831437)."
  )
  vignette <- "ApselWinger_2026_busulfan_qsp"

  paper_specific_compartments <- c(
    "ce_fludarabine",
    "ce_clofarabine",
    "ce_melphalan",
    "ce_thiotepa",
    "ce_cyclophosphamide",
    "ddamage1",
    "ddamage2",
    "ddamage3",
    "ddamage4",
    "ddamage5",
    "hpc",
    "hn1",
    "hn2",
    "hn3",
    "hn4",
    "hanc",
    "dpc_central",
    "dpc_marrow",
    "dn1",
    "dn2",
    "dn3",
    "dn4",
    "danc",
    "gcsf"
  )

  paper_specific_parameters <- c(
    "lt12_circ",
    "lthoming",
    "dhealth",
    "prfact",
    "trfact",
    "lrpc_gcsf",
    "ltarget_small_total",
    "lt12_gcsf_zero",
    "lt12_gcsf_homeo",
    "lap1_fludarabine",
    "lap1_clofarabine",
    "lap1_melphalan",
    "lap1_thiotepa",
    "lap1_cyclophosphamide",
    "lth_fludarabine",
    "lth_clofarabine",
    "lth_melphalan",
    "lth_thiotepa",
    "lth_cyclophosphamide"
  )

  units <- list(
    time = "h",
    dosing = paste(
      "mg (busulfan into central); item (unit bolus = 1 per administration",
      "into ce_fludarabine, ce_clofarabine, ce_melphalan, ce_thiotepa, or",
      "ce_cyclophosphamide); cells (donor graft into dpc_central); ng",
      "(exogenous G-CSF into gcsf)"
    ),
    concentration = "mg/L (busulfan Cc); 10^9 cell/L (ANC); ng/L (gcsf, ddamage1-5); cell/L (marrow and circulating cell states)",
    notes = paste(
      "Busulfan is dosed in mg into central (Cc = central / vc in mg/L;",
      "converted internally via * 1e6 to ng/L to match Appendix 2 EC50 and",
      "DD50 in ng/L). Donor progenitor cells dosed in cells into dpc_central",
      "use f(dpc_central) = 1 / vc to yield cell/L in blood and transfer to",
      "dpc_marrow with volume ratio vc / v_marrow so total cell count is",
      "conserved. Exogenous G-CSF dosed in ng into gcsf uses f(gcsf) =",
      "1 / vss_gcsf to yield ng/L."
    )
  )

  dosing <- c(
    "central",
    "ce_fludarabine",
    "ce_clofarabine",
    "ce_melphalan",
    "ce_thiotepa",
    "ce_cyclophosphamide",
    "dpc_central",
    "gcsf"
  )

  covariateData <- list(
    WT = list(
      description = "Actual body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Scales bone marrow volume (v_marrow = v_marrow_ref / wt_ref * WT)",
        "and G-CSF distribution volume (vss_gcsf = vss_gcsf_wt * WT).",
        "Reference weight in Appendix 2 Tab 3 is 70 kg; cohort median 15.4 kg",
        "(range 4.9-150 kg, Table 1)."
      ),
      source_name = "BW"
    ),
    NEUT = list(
      description = "Initial (pre-conditioning) absolute neutrophil count",
      units = "10^9 cell/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Sets initial host circulating neutrophils hanc(0) = NEUT * 1e9 cell/L",
        "and initial host bone marrow compartments hpc(0) = hn1(0) = ... =",
        "hn4(0) = ANC0 * kcirc / ktr, plus homeostatic baseline receptor pool",
        "rtot0. Supply in 10^9 cell/L (e.g. 1.2 for 1.2e9 cell/L; converted",
        "internally by * 1e9 to cell/L). Distinct from the model parameter",
        "rbase_anc (ANC0ss, homeostatic ANC setpoint)."
      ),
      source_name = "ANC0"
    )
  )

  compartmentData <- list(
    central = list(analyte = "busulfan", units = "mg", specimen = "plasma", verified = TRUE),
    ce_fludarabine = list(
      analyte = "fludarabine PD effect",
      units = "item/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    ce_clofarabine = list(
      analyte = "clofarabine PD effect",
      units = "item/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    ce_melphalan = list(
      analyte = "melphalan PD effect",
      units = "item/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    ce_thiotepa = list(analyte = "thiotepa PD effect", units = "item/L", specimen = "not applicable", verified = TRUE),
    ce_cyclophosphamide = list(
      analyte = "cyclophosphamide PD effect",
      units = "item/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    ddamage1 = list(
      analyte = "busulfan delayed damage stage 1",
      units = "ng/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    ddamage2 = list(
      analyte = "busulfan delayed damage stage 2",
      units = "ng/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    ddamage3 = list(
      analyte = "busulfan delayed damage stage 3",
      units = "ng/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    ddamage4 = list(
      analyte = "busulfan delayed damage stage 4",
      units = "ng/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    ddamage5 = list(
      analyte = "busulfan delayed damage stage 5",
      units = "ng/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    hpc = list(
      analyte = "host proliferating neutrophil progenitors",
      units = "cell/L",
      specimen = "tissue",
      verified = TRUE
    ),
    hn1 = list(analyte = "host maturing neutrophils stage 1", units = "cell/L", specimen = "tissue", verified = TRUE),
    hn2 = list(analyte = "host maturing neutrophils stage 2", units = "cell/L", specimen = "tissue", verified = TRUE),
    hn3 = list(analyte = "host maturing neutrophils stage 3", units = "cell/L", specimen = "tissue", verified = TRUE),
    hn4 = list(analyte = "host maturing neutrophils stage 4", units = "cell/L", specimen = "tissue", verified = TRUE),
    hanc = list(analyte = "host circulating neutrophils", units = "cell/L", specimen = "whole blood", verified = TRUE),
    dpc_central = list(
      analyte = "donor proliferating neutrophil progenitors in blood",
      units = "cell/L",
      specimen = "whole blood",
      verified = TRUE
    ),
    dpc_marrow = list(
      analyte = "donor proliferating neutrophil progenitors in bone marrow",
      units = "cell/L",
      specimen = "tissue",
      verified = TRUE
    ),
    dn1 = list(analyte = "donor maturing neutrophils stage 1", units = "cell/L", specimen = "tissue", verified = TRUE),
    dn2 = list(analyte = "donor maturing neutrophils stage 2", units = "cell/L", specimen = "tissue", verified = TRUE),
    dn3 = list(analyte = "donor maturing neutrophils stage 3", units = "cell/L", specimen = "tissue", verified = TRUE),
    dn4 = list(analyte = "donor maturing neutrophils stage 4", units = "cell/L", specimen = "tissue", verified = TRUE),
    danc = list(analyte = "donor circulating neutrophils", units = "cell/L", specimen = "whole blood", verified = TRUE),
    gcsf = list(analyte = "granulocyte colony-stimulating factor", units = "ng/L", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 146L,
    n_studies = 1L,
    age_range = "0.2-28.7 years (91.1% < 17 years: 31.5% infants, 47.9% children, 11.6% adolescents, 8.9% young adults)",
    age_median = "4.4 years",
    weight_range = "4.9-150 kg",
    weight_median = "15.4 kg",
    sex_female_pct = 35,
    disease_state = paste(
      "Paediatric and young adult haematopoietic cell transplantation (HCT):",
      "haeme malignancy (47%, n=68), nonmalignant disorders (39%, n=57),",
      "and solid tumours (14%, n=21); 84% allogeneic (n=123), 16% autologous (n=23)"
    ),
    dose_range = paste(
      "IV busulfan over 2 or 3 h q6h/q12h/q24h for 2 or 4 days (Day -10 to -1),",
      "TDM-targeted cumulative AUC 15-107 mg*h/L (median 86 haeme malignancy,",
      "64 solid tumour, 65 nonmalignant), with concomitant conditioning chemo",
      "(fludarabine, clofarabine, melphalan, cyclophosphamide, thiotepa) and",
      "exogenous SC G-CSF in 86% of patients (median start Day +16)"
    ),
    regions = "United States (UCSF Benioff Children's Hospital, 2010-2019)",
    notes = paste(
      "Single-centre retrospective cohort (Tables 1-3, Tables S1-S3, and",
      "Zenodo Appendix 1.xlsx). Pretransplant immune status: 72% inherently",
      "immunocompromised, 14% immunocompromised secondary to chemotherapy,",
      "14% immune-competent. Chimerism goals: 55% 100% donor, 29% mixed",
      "chimerism, 16% autologous (Table 1 prints 26% for n=23/146, an",
      "arithmetic typo in the published table)."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Busulfan one-compartment IV PK (Appendix 2 Tab 3; patient-specific
    # values are set per patient from TDM; nominal adult reference below).
    # ------------------------------------------------------------------
    lcl <- fixed(log(4.32))
    label("Busulfan clearance, CL (L/h)") # Appendix 2 Tab 3 row 18: CL = 4.32 L/hour (patient data default)
    lvc <- fixed(log(15.7))
    label("Busulfan central volume of distribution, Vcc (L)") # Appendix 2 Tab 3 row 78: Vcc = 15.7 L (patient data default)

    # ------------------------------------------------------------------
    # Busulfan direct and delayed myelosuppression parameters
    # (Appendix 2 Tab 3 and Tab 5 key parameter ranges).
    # ------------------------------------------------------------------
    lec50 <- fixed(log(200000))
    label("Busulfan direct-effect EC50 on proliferation, EC50 (ng/L)") # Appendix 2 Tab 3 row 27 & Tab 5 row 2: EC50 = 200000 ng/L (range 1e5-2e6)
    lemax <- fixed(log(1))
    label("Busulfan direct-effect maximum inhibition, Emax (unitless)") # Appendix 2 Tab 3 row 28: Emax = 1
    lkkill_busulfan <- fixed(log(1 / 24))
    label("Delayed busulfan bone-marrow neutrophil apoptosis rate, dkr (1/h)") # Appendix 2 Tab 3 row 23 & Tab 5 row 3: dkr = 0.04166667 1/h (1/24; range 1.3889e-3 to 1.25)
    lec50_delayed_damage <- fixed(log(1e7))
    label("Busulfan delayed-damage EC50, DD50 (ng/L)") # Appendix 2 Tab 5 row 4: DD50 = 1e7 ng/L (range 1e6-3e7; note Tab 3 row 19 lists 1e6)
    lmtt_damage <- fixed(log(168))
    label("Transit delay time for busulfan delayed damage, tau (h)") # Appendix 2 Tab 3 row 68 & Tab 5 row 5: tau = 168 h (range 12-504)
    lkdam <- fixed(log(1))
    label("Busulfan delayed-damage formation rate constant, kdam (1/h)") # Appendix 2 Tab 3 row 40: kdam = 1 1/h

    # ------------------------------------------------------------------
    # Neutrophil maturation, turnover, homing, and immune cross-killing
    # (Appendix 2 Tab 3 and Tab 5).
    # ------------------------------------------------------------------
    lmtt <- fixed(log(210))
    label("Neutrophil mean maturation transit time, MMT (h)") # Appendix 2 Tab 3 row 56 & Tab 5 row 8: MMT = 210 h (range 150-300)
    lt12_circ <- fixed(log(7))
    label("Half-life of circulating neutrophils, t12circ (h)") # Appendix 2 Tab 3 row 67 & Tab 5 row 9: t12circ = 7 h (range 3-12)
    lrbase_anc <- fixed(log(1.2e9))
    label("Homeostatic circulating ANC setpoint, ANC0ss (cell/L)") # Appendix 2 Tab 3 row 6: ANC0ss = 1.2e9 cell/L (Tab 5 row 10 range 1-3 x10^9 cell/L)
    lkkill_host_cells <- fixed(log(1 / 168))
    label("Host-cell apoptosis rate induced by donor cells, dikr (1/h)") # Appendix 2 Tab 3 row 21 & Tab 5 row 6: dikr = 5.952381e-3 1/h (1/168; range 5.952e-4 to 5.952e-2)
    lkkill_donor_cells <- fixed(log(3 / 168))
    label("Donor-cell apoptosis rate induced by host cells, hikr (1/h)") # Appendix 2 Tab 5 row 7: hikr = 1.785714e-2 1/h (3/168; range 1.786e-3 to 0.1786; note Tab 3 row 35 lists 5.952e-3)
    lec50_allee_proliferating_cells <- fixed(log(7.5e7))
    label("Proliferating-cell growth half-saturation constant, PC50 (cell/L)") # Appendix 2 Tab 3 row 58: PC50 = 75000000 cell/L
    hill <- fixed(2)
    label("Proliferating-cell growth Hill exponent, Phi (unitless)") # Appendix 2 Tab 3 row 59: Phi = 2
    lthoming <- fixed(log(10))
    label("Mean homing time of donor progenitor cells to marrow, thoming (h)") # Appendix 2 Tab 3 row 74: thoming = 10 h
    dhealth <- fixed(1)
    label("Donor cell proliferation health factor, dhealth (unitless)") # Appendix 2 Tab 3 row 20: dhealth = 1 (healthy donor)

    # ------------------------------------------------------------------
    # Endogenous/exogenous G-CSF dynamics and receptor-binding feedback
    # (Appendix 2 Tab 3; modified Melhem model).
    # ------------------------------------------------------------------
    prfact <- fixed(1)
    label("G-CSF bound-receptor feedback gain on proliferation, prfact (unitless)") # Appendix 2 Tab 3 row 60: prfact = 1
    trfact <- fixed(0.3)
    label("G-CSF bound-receptor feedback gain on transit rate, trfact (unitless)") # Appendix 2 Tab 3 row 75: trfact = 0.3
    lec50_gcsf_receptor_occupancy <- fixed(log(0.05))
    label("G-CSF bound-receptor fraction EC50, br50 (unitless)") # Appendix 2 Tab 3 row 13: br50 = 0.05
    lrbase_gcsf <- fixed(log(24.3))
    label("Homeostatic G-CSF concentration, GCSF0 (ng/L)") # Appendix 2 Tab 3 row 34: GCSF0 = 24.3 ng/L
    lkd_gcsf <- fixed(log(0.0237))
    label("G-CSF receptor dissociation constant, kdGCSF (nmol/L)") # Appendix 2 Tab 3 row 41: kdGCSF = 0.0237 nmol/L
    lmw_gcsf <- fixed(log(19600))
    label("G-CSF molecular weight, MWGCSF (ng/nmol)") # Appendix 2 Tab 3 row 57: MWGCSF = 19600 ng/nmol
    lrpc_gcsf <- fixed(log(5.9e-11))
    label("G-CSF receptors per neutrophil cell, rpc (nmol/cell)") # Appendix 2 Tab 3 row 61: rpc = 5.9e-11 nmol/cell
    ltarget_small_total <- fixed(log(1e-10))
    label("Numerical floor for total G-CSF receptor concentration, rtotsmall (nmol/L)") # Appendix 2 Tab 3 row 64: rtotsmall = 1e-10 nmol/L
    lt12_gcsf_zero <- fixed(log(8))
    label("Maximum G-CSF clearance half-life at zero ANC, t12_0 (h)") # Appendix 2 Tab 3 row 65: t12_0 = 8 h
    lt12_gcsf_homeo <- fixed(log(3.5))
    label("Homeostatic G-CSF clearance half-life, t12_h (h)") # Appendix 2 Tab 3 row 66: t12_h = 3.5 h

    # ------------------------------------------------------------------
    # Physiological and G-CSF distribution volumes (Appendix 2 Tab 3).
    # ------------------------------------------------------------------
    lv_marrow_ref <- fixed(log(1.75))
    label("Reference bone marrow volume at 70 kg, Vbm_ref (L)") # Appendix 2 Tab 3 row 77: Vbm_ref = 1.75 L
    lwt_ref <- fixed(log(70))
    label("Reference body weight for bone marrow volume, BW_ref (kg)") # Appendix 2 Tab 3 row 17: BW_ref = 70 kg
    lvss_gcsf_wt <- fixed(log(0.15))
    label("G-CSF volume of distribution per kg body weight, Vss_GCSF_perKg (L/kg)") # Appendix 2 Tab 3 row 80: Vss_GCSF_perKg = 0.15 L/kg

    # ------------------------------------------------------------------
    # Concomitant conditioning chemotherapy PD parameters (Appendix 2
    # Tab 3 rows 7-11, 48-52, 69-73; Methods: 12 h half-life, 8 h lag).
    # ------------------------------------------------------------------
    lap1_fludarabine <- fixed(log(10))
    label("Apoptosis rate induced by fludarabine per dose-item, ap1_flu (L/h)") # Appendix 2 Tab 3 row 9: ap1_flu = 10 L/item/hour
    lap1_clofarabine <- fixed(log(10))
    label("Apoptosis rate induced by clofarabine per dose-item, ap1_clo (L/h)") # Appendix 2 Tab 3 row 7: ap1_clo = 10 L/item/hour
    lap1_melphalan <- fixed(log(10))
    label("Apoptosis rate induced by melphalan per dose-item, ap1_mel (L/h)") # Appendix 2 Tab 3 row 10: ap1_mel = 10 L/item/hour
    lap1_thiotepa <- fixed(log(10))
    label("Apoptosis rate induced by thiotepa per dose-item, ap1_TT (L/h)") # Appendix 2 Tab 3 row 11: ap1_TT = 10 L/item/hour
    lap1_cyclophosphamide <- fixed(log(10))
    label("Apoptosis rate induced by cyclophosphamide per dose-item, ap1_CY (L/h)") # Appendix 2 Tab 3 row 8: ap1_CY = 10 L/item/hour

    lth_fludarabine <- fixed(log(12))
    label("Effect half-life of fludarabine, th_flu (h)") # Appendix 2 Tab 3 row 71: th_flu = 12 hour
    lth_clofarabine <- fixed(log(12))
    label("Effect half-life of clofarabine, th_clo (h)") # Appendix 2 Tab 3 row 69: th_clo = 12 hour
    lth_melphalan <- fixed(log(12))
    label("Effect half-life of melphalan, th_mel (h)") # Appendix 2 Tab 3 row 72: th_mel = 12 hour
    lth_thiotepa <- fixed(log(12))
    label("Effect half-life of thiotepa, th_TT (h)") # Appendix 2 Tab 3 row 73: th_TT = 12 hour
    lth_cyclophosphamide <- fixed(log(12))
    label("Effect half-life of cyclophosphamide, th_CY (h)") # Appendix 2 Tab 3 row 70: th_CY = 12 hour

    ltlag_fludarabine <- fixed(log(8))
    label("Effect lag time of fludarabine, lag_flu (h)") # Appendix 2 Tab 3 row 50: lag_flu = 8 hour
    ltlag_clofarabine <- fixed(log(8))
    label("Effect lag time of clofarabine, lag_clo (h)") # Appendix 2 Tab 3 row 48: lag_clo = 8 hour
    ltlag_melphalan <- fixed(log(8))
    label("Effect lag time of melphalan, lag_mel (h)") # Appendix 2 Tab 3 row 51: lag_mel = 8 hour
    ltlag_thiotepa <- fixed(log(8))
    label("Effect lag time of thiotepa, lag_TT (h)") # Appendix 2 Tab 3 row 52: lag_TT = 8 hour
    ltlag_cyclophosphamide <- fixed(log(8))
    label("Effect lag time of cyclophosphamide, lag_CY (h)") # Appendix 2 Tab 3 row 49: lag_CY = 8 hour
  })

  model({
    # ------------------------------------------------------------------
    # 1. Back-transform parameters
    # ------------------------------------------------------------------
    cl <- exp(lcl)
    vc <- exp(lvc)
    ec50 <- exp(lec50)
    emax <- exp(lemax)
    kkill_busulfan <- exp(lkkill_busulfan)
    ec50_delayed_damage <- exp(lec50_delayed_damage)
    mtt_damage <- exp(lmtt_damage)
    kdam <- exp(lkdam)
    mtt <- exp(lmtt)
    t12_circ <- exp(lt12_circ)
    rbase_anc <- exp(lrbase_anc)
    kkill_host_cells <- exp(lkkill_host_cells)
    kkill_donor_cells <- exp(lkkill_donor_cells)
    ec50_allee_proliferating_cells <- exp(lec50_allee_proliferating_cells)
    thoming <- exp(lthoming)
    ec50_gcsf_receptor_occupancy <- exp(lec50_gcsf_receptor_occupancy)
    rbase_gcsf <- exp(lrbase_gcsf)
    kd_gcsf <- exp(lkd_gcsf)
    mw_gcsf <- exp(lmw_gcsf)
    rpc_gcsf <- exp(lrpc_gcsf)
    target_small_total <- exp(ltarget_small_total)
    t12_gcsf_zero <- exp(lt12_gcsf_zero)
    t12_gcsf_homeo <- exp(lt12_gcsf_homeo)
    v_marrow_ref <- exp(lv_marrow_ref)
    wt_ref <- exp(lwt_ref)
    vss_gcsf_wt <- exp(lvss_gcsf_wt)

    ap1_fludarabine <- exp(lap1_fludarabine)
    ap1_clofarabine <- exp(lap1_clofarabine)
    ap1_melphalan <- exp(lap1_melphalan)
    ap1_thiotepa <- exp(lap1_thiotepa)
    ap1_cyclophosphamide <- exp(lap1_cyclophosphamide)

    th_fludarabine <- exp(lth_fludarabine)
    th_clofarabine <- exp(lth_clofarabine)
    th_melphalan <- exp(lth_melphalan)
    th_thiotepa <- exp(lth_thiotepa)
    th_cyclophosphamide <- exp(lth_cyclophosphamide)

    tlag_fludarabine <- exp(ltlag_fludarabine)
    tlag_clofarabine <- exp(ltlag_clofarabine)
    tlag_melphalan <- exp(ltlag_melphalan)
    tlag_thiotepa <- exp(ltlag_thiotepa)
    tlag_cyclophosphamide <- exp(ltlag_cyclophosphamide)

    # ------------------------------------------------------------------
    # 2. Derived volumes, homeostatic rates, and baseline receptor terms
    #    (Appendix 2 Tab 3 calculated assignments)
    # ------------------------------------------------------------------
    ln2 <- log(2)
    kel <- cl / vc
    v_marrow <- v_marrow_ref / wt_ref * WT
    vss_gcsf <- vss_gcsf_wt * WT

    kcirc <- ln2 / t12_circ
    ktr <- 5 / mtt
    kprolh <- ktr
    kprold <- ktr * dhealth
    bm_ss <- rbase_anc * kcirc / ktr
    allcells0 <- rbase_anc * mtt / t12_circ * ln2

    ke_gcsf <- ln2 / t12_gcsf_zero
    kanc <- ln2 * (1 / t12_gcsf_homeo - 1 / t12_gcsf_zero) / rbase_anc
    kin_gcsf <- rbase_gcsf * (ke_gcsf + kanc * rbase_anc)
    mgcsf0 <- rbase_gcsf / mw_gcsf

    anc0 <- NEUT * 1e9
    bm0 <- anc0 * kcirc / ktr
    target0_total <- target_small_total + rpc_gcsf * (5 * bm0 + anc0)
    b0_term <- (mgcsf0 + target0_total + kd_gcsf) / target0_total
    brfrac0 <- 0.5 * (b0_term - sqrt(max(0, b0_term^2 - 4 * mgcsf0 / target0_total)))

    # ------------------------------------------------------------------
    # 3. Initial conditions (Appendix 2 Tab 2)
    # ------------------------------------------------------------------
    hpc(0) <- bm0
    hn1(0) <- bm0
    hn2(0) <- bm0
    hn3(0) <- bm0
    hn4(0) <- bm0
    hanc(0) <- anc0
    gcsf(0) <- rbase_gcsf

    # ------------------------------------------------------------------
    # 4. Dynamic algebraic feedback and drug-effect terms (Appendix 2 Tab 3)
    # ------------------------------------------------------------------
    Cc <- central / vc
    drug_ngl <- Cc * 1e6
    ddamage <- ddamage5

    hostcells <- hpc + hn1 + hn2 + hn3 + hn4
    donorcells <- dpc_marrow + dn1 + dn2 + dn3 + dn4
    allcells <- hostcells + donorcells
    anc_total <- hanc + danc

    dis <- donorcells / allcells0
    his <- hostcells / allcells0

    dpr_effect <- 1 - emax * drug_ngl / (ec50 + drug_ngl)
    dkr_effect <- ddamage / (ec50_delayed_damage + ddamage)
    fbspace <- min(1, allcells0 / max(allcells, 1e-12))

    mgcsf <- gcsf / mw_gcsf
    target_total <- target_small_total + rpc_gcsf * (allcells + anc_total)
    b_term <- (mgcsf + target_total + kd_gcsf) / target_total
    brfrac <- 0.5 * (b_term - sqrt(max(0, b_term^2 - 4 * mgcsf / target_total)))
    fbkprol1 <- 1 + prfact * (brfrac / (brfrac + ec50_gcsf_receptor_occupancy) - brfrac0 / (brfrac0 + ec50_gcsf_receptor_occupancy))
    fbktr1 <- 1 + trfact * (brfrac / (brfrac + ec50_gcsf_receptor_occupancy) - brfrac0 / (brfrac0 + ec50_gcsf_receptor_occupancy))

    chemo_apop <- ap1_fludarabine * ce_fludarabine +
      ap1_clofarabine * ce_clofarabine +
      ap1_melphalan * ce_melphalan +
      ap1_thiotepa * ce_thiotepa +
      ap1_cyclophosphamide * ce_cyclophosphamide

    hpc_pos <- max(hpc, 0)
    dpc_pos <- max(dpc_marrow, 0)
    allee_host <- (hpc_pos / ec50_allee_proliferating_cells)^hill / (1 + (hpc_pos / ec50_allee_proliferating_cells)^hill)
    allee_donor <- (dpc_pos / ec50_allee_proliferating_cells)^hill / (1 + (dpc_pos / ec50_allee_proliferating_cells)^hill)

    homing_rate <- (1 / thoming) * dpc_central *
      max(0, 1 - (hpc + dpc_marrow) / bm_ss)

    # ------------------------------------------------------------------
    # 5. ODE system (Appendix 2 Tab 4 Reactions)
    # ------------------------------------------------------------------
    # Busulfan PK
    d/dt(central) <- -kel * central

    # Concomitant conditioning chemotherapy PD effect states
    d/dt(ce_fludarabine) <- -(ln2 / th_fludarabine) * ce_fludarabine
    d/dt(ce_clofarabine) <- -(ln2 / th_clofarabine) * ce_clofarabine
    d/dt(ce_melphalan) <- -(ln2 / th_melphalan) * ce_melphalan
    d/dt(ce_thiotepa) <- -(ln2 / th_thiotepa) * ce_thiotepa
    d/dt(ce_cyclophosphamide) <- -(ln2 / th_cyclophosphamide) * ce_cyclophosphamide

    # Busulfan 5-stage delayed DNA-damage transit chain
    k_dam_tr <- 5 / mtt_damage
    d/dt(ddamage1) <- kdam * drug_ngl - k_dam_tr * ddamage1
    d/dt(ddamage2) <- k_dam_tr * (ddamage1 - ddamage2)
    d/dt(ddamage3) <- k_dam_tr * (ddamage2 - ddamage3)
    d/dt(ddamage4) <- k_dam_tr * (ddamage3 - ddamage4)
    d/dt(ddamage5) <- k_dam_tr * (ddamage4 - ddamage5)

    # Host neutrophil pathway
    d/dt(hpc) <- kprolh * fbkprol1 * fbspace * dpr_effect * hpc * allee_host -
      ktr * hpc * fbktr1 - kkill_host_cells * dis * hpc
    d/dt(hn1) <- ktr * hpc * fbktr1 - ktr * hn1 * fbktr1 -
      kkill_busulfan * dkr_effect * hn1 - kkill_host_cells * dis * hn1 - chemo_apop * hn1
    d/dt(hn2) <- ktr * hn1 * fbktr1 - ktr * hn2 * fbktr1 -
      kkill_busulfan * dkr_effect * hn2 - kkill_host_cells * dis * hn2
    d/dt(hn3) <- ktr * hn2 * fbktr1 - ktr * hn3 * fbktr1 -
      kkill_busulfan * dkr_effect * hn3 - kkill_host_cells * dis * hn3
    d/dt(hn4) <- ktr * hn3 * fbktr1 - ktr * hn4 * fbktr1 -
      kkill_busulfan * dkr_effect * hn4 - kkill_host_cells * dis * hn4
    d/dt(hanc) <- ktr * hn4 * fbktr1 - kcirc * hanc - kkill_host_cells * dis * hanc

    # Donor neutrophil pathway (cell count conserved across cc -> bm homing)
    d/dt(dpc_central) <- -homing_rate
    d/dt(dpc_marrow) <- homing_rate * (vc / v_marrow) +
      kprold * fbkprol1 * fbspace * dpr_effect * dpc_marrow * allee_donor -
      ktr * dpc_marrow * fbktr1 - kkill_donor_cells * his * dpc_marrow
    d/dt(dn1) <- ktr * dpc_marrow * fbktr1 - ktr * dn1 * fbktr1 -
      kkill_busulfan * dkr_effect * dn1 - kkill_donor_cells * his * dn1 - chemo_apop * dn1
    d/dt(dn2) <- ktr * dn1 * fbktr1 - ktr * dn2 * fbktr1 -
      kkill_busulfan * dkr_effect * dn2 - kkill_donor_cells * his * dn2
    d/dt(dn3) <- ktr * dn2 * fbktr1 - ktr * dn3 * fbktr1 -
      kkill_busulfan * dkr_effect * dn3 - kkill_donor_cells * his * dn3
    d/dt(dn4) <- ktr * dn3 * fbktr1 - ktr * dn4 * fbktr1 -
      kkill_busulfan * dkr_effect * dn4 - kkill_donor_cells * his * dn4
    d/dt(danc) <- ktr * dn4 * fbktr1 - kcirc * danc - kkill_donor_cells * his * danc

    # Endogenous / exogenous G-CSF dynamics
    d/dt(gcsf) <- kin_gcsf - (ke_gcsf + kanc * anc_total) * gcsf

    # ------------------------------------------------------------------
    # 6. Lag times and dosing-unit bioavailability conversions
    # ------------------------------------------------------------------
    alag(ce_fludarabine) <- tlag_fludarabine
    alag(ce_clofarabine) <- tlag_clofarabine
    alag(ce_melphalan) <- tlag_melphalan
    alag(ce_thiotepa) <- tlag_thiotepa
    alag(ce_cyclophosphamide) <- tlag_cyclophosphamide

    f(dpc_central) <- 1 / vc
    f(gcsf) <- 1 / vss_gcsf

    # ------------------------------------------------------------------
    # 7. Derived clinical outputs (10^9 cell/L)
    # ------------------------------------------------------------------
    ANC <- anc_total / 1e9
    hANC <- hanc / 1e9
    dANC <- danc / 1e9
  })
}
