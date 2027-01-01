Bordeau_2022_trastuzumabEmtansine_mouse_qsp <- function() {
  description <- "Preclinical (mouse, HER2+ xenograft). QSP. Mechanistic sphere PK/PD model of ado-trastuzumab emtansine (T-DM1) tumor penetration past the binding-site barrier, with transient competitive inhibition of trastuzumab-HER2 binding by the anti-idiotype single-domain antibody 1HE. Systemic disposition is five parallel two-compartment systems (free T-DM1, T-DM1:1HE, T-DM1:(1HE)2, free 1HE, and deconjugated trastuzumab), coupled by 1HE association/dissociation and by T-DM1 deconjugation to trastuzumab. A single tumor blood vessel is represented as five concentric well-mixed sub-compartments (layers A-E, 15 um each, 75 um inter-vessel radius; Shah et al. sphere model): drug extravasates into layer A and diffuses outward; in every layer T-DM1, T-DM1:1HE and trastuzumab bind HER2 (mono- and bivalent) and internalize, intracellular DM1 is released and binds tubulin, and tubulin-bound DM1 drives a Hill cell-kill of a parallel five-layer tumor-growth model. Whole-tumor plasma exchange is scaled from the single vessel by the time-varying tumor-to-sphere volume ratio. 85 ODEs. Deterministic (Berkeley Madonna simulation; Monte Carlo variability on permeability, diffusion, antigen, internalization and growth is applied in simulation, not as population random effects)."
  reference <- "Bordeau BM, Abuqayyas L, Nguyen TD, Chen P, Balthasar JP. Development and Evaluation of Competitive Inhibitors of Trastuzumab-HER2 Binding to Bypass the Binding-Site Barrier. Front Pharmacol. 2022;13:837744. doi:10.3389/fphar.2022.837744. Equations CP1-CP5, CT1-CT5, CTA1-CTA14 and A1 (Sections 2.11-2.12); parameters from Tables 1 and 2 and Supplementary Table 1."
  vignette <- "Bordeau_2022_trastuzumab_bsb"
  units <- list(
    time = "h",
    dosing = "nM",
    concentration = "nM"
  )
  # Systemic and tumor states are concentrations (nM), so an IV bolus is entered
  # as the resulting central-compartment concentration increment (dose amount /
  # central volume); the validation vignette converts mg/kg to nM.
  dosing <- "cp_tdm1"

  # The sphere model carries no canonical PK compartments: five parallel 2-cmt
  # systemic systems (cp_/ct_ = central/peripheral) for the five mAb species,
  # plus five concentric tumor layers (ta_..te_) of 14 species each, plus the
  # five tumor-growth volume states (vtum_a..vtum_e). Species suffixes:
  # tdm1 = free T-DM1; tdm1i1/tdm1i2 = T-DM1 with one/two 1HE bound;
  # inh = free 1HE; tras = deconjugated trastuzumab; her2 = free HER2;
  # tdm1her2/tdm1her2b = T-DM1:HER2 / T-DM1:(HER2)2; tdm1inhher2 = T-DM1:1HE-HER2;
  # trasher2/trasher2b = trastuzumab:HER2 / trastuzumab:(HER2)2;
  # tdm1ic = intracellular T-DM1; dm1ic = intracellular DM1; dm1tub = tubulin-bound DM1.
  paper_specific_compartments <- c(
    "cp_tdm1",
    "ct_tdm1",
    "cp_tdm1i1",
    "ct_tdm1i1",
    "cp_tdm1i2",
    "ct_tdm1i2",
    "cp_inh",
    "ct_inh",
    "cp_tras",
    "ct_tras",
    "ta_tdm1",
    "ta_tdm1i1",
    "ta_tdm1i2",
    "ta_inh",
    "ta_tras",
    "ta_her2",
    "ta_tdm1her2",
    "ta_tdm1her2b",
    "ta_tdm1inhher2",
    "ta_trasher2",
    "ta_trasher2b",
    "ta_tdm1ic",
    "ta_dm1ic",
    "ta_dm1tub",
    "tb_tdm1",
    "tb_tdm1i1",
    "tb_tdm1i2",
    "tb_inh",
    "tb_tras",
    "tb_her2",
    "tb_tdm1her2",
    "tb_tdm1her2b",
    "tb_tdm1inhher2",
    "tb_trasher2",
    "tb_trasher2b",
    "tb_tdm1ic",
    "tb_dm1ic",
    "tb_dm1tub",
    "tc_tdm1",
    "tc_tdm1i1",
    "tc_tdm1i2",
    "tc_inh",
    "tc_tras",
    "tc_her2",
    "tc_tdm1her2",
    "tc_tdm1her2b",
    "tc_tdm1inhher2",
    "tc_trasher2",
    "tc_trasher2b",
    "tc_tdm1ic",
    "tc_dm1ic",
    "tc_dm1tub",
    "td_tdm1",
    "td_tdm1i1",
    "td_tdm1i2",
    "td_inh",
    "td_tras",
    "td_her2",
    "td_tdm1her2",
    "td_tdm1her2b",
    "td_tdm1inhher2",
    "td_trasher2",
    "td_trasher2b",
    "td_tdm1ic",
    "td_dm1ic",
    "td_dm1tub",
    "te_tdm1",
    "te_tdm1i1",
    "te_tdm1i2",
    "te_inh",
    "te_tras",
    "te_her2",
    "te_tdm1her2",
    "te_tdm1her2b",
    "te_tdm1inhher2",
    "te_trasher2",
    "te_trasher2b",
    "te_tdm1ic",
    "te_dm1ic",
    "te_dm1tub",
    "vtum_a",
    "vtum_b",
    "vtum_c",
    "vtum_d",
    "vtum_e"
  )
  paper_specific_parameters <- c(
    "cld2d",
    "cldec",
    "diffusivity_1he",
    "diffusivity_mab",
    "killmin",
    "k_efflux_dm1",
    "perm_vascular_mab",
    "perm_vascular_1he",
    "sa_tumor_layer_ab",
    "sa_tumor_layer_bc",
    "sa_tumor_layer_cd",
    "sa_tumor_layer_de",
    "tubulin_total",
    "tv0_mm3",
    "sa_tumor_vascular",
    "width_tumor_layer"
  )

  compartmentData <- list(
    cp_tdm1 = list(
      analyte = "free T-DM1 (ado-trastuzumab emtansine) (central/plasma)",
      units = "nM",
      specimen = "plasma",
      verified = TRUE
    ),
    ct_tdm1 = list(
      analyte = "free T-DM1 (ado-trastuzumab emtansine) (peripheral)",
      units = "nM",
      specimen = "plasma",
      verified = TRUE
    ),
    cp_tdm1i1 = list(
      analyte = "T-DM1:1HE complex (central/plasma)",
      units = "nM",
      specimen = "plasma",
      verified = TRUE
    ),
    ct_tdm1i1 = list(analyte = "T-DM1:1HE complex (peripheral)", units = "nM", specimen = "plasma", verified = TRUE),
    cp_tdm1i2 = list(
      analyte = "T-DM1:(1HE)2 complex (central/plasma)",
      units = "nM",
      specimen = "plasma",
      verified = TRUE
    ),
    ct_tdm1i2 = list(analyte = "T-DM1:(1HE)2 complex (peripheral)", units = "nM", specimen = "plasma", verified = TRUE),
    cp_inh = list(analyte = "free 1HE inhibitor (central/plasma)", units = "nM", specimen = "plasma", verified = TRUE),
    ct_inh = list(analyte = "free 1HE inhibitor (peripheral)", units = "nM", specimen = "plasma", verified = TRUE),
    cp_tras = list(
      analyte = "deconjugated trastuzumab (central/plasma)",
      units = "nM",
      specimen = "plasma",
      verified = TRUE
    ),
    ct_tras = list(
      analyte = "deconjugated trastuzumab (peripheral)",
      units = "nM",
      specimen = "plasma",
      verified = TRUE
    ),
    ta_tdm1 = list(
      analyte = "free T-DM1 (ado-trastuzumab emtansine), tumor layer A (perivascular)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ta_tdm1i1 = list(
      analyte = "T-DM1:1HE complex, tumor layer A (perivascular)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ta_tdm1i2 = list(
      analyte = "T-DM1:(1HE)2 complex, tumor layer A (perivascular)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ta_inh = list(
      analyte = "free 1HE inhibitor, tumor layer A (perivascular)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ta_tras = list(
      analyte = "deconjugated trastuzumab, tumor layer A (perivascular)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ta_her2 = list(
      analyte = "free HER2, tumor layer A (perivascular)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ta_tdm1her2 = list(
      analyte = "T-DM1:HER2 complex, tumor layer A (perivascular)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ta_tdm1her2b = list(
      analyte = "T-DM1:(HER2)2 complex, tumor layer A (perivascular)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ta_tdm1inhher2 = list(
      analyte = "T-DM1:1HE:HER2 complex, tumor layer A (perivascular)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ta_trasher2 = list(
      analyte = "trastuzumab:HER2 complex, tumor layer A (perivascular)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ta_trasher2b = list(
      analyte = "trastuzumab:(HER2)2 complex, tumor layer A (perivascular)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ta_tdm1ic = list(
      analyte = "intracellular T-DM1, tumor layer A (perivascular)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ta_dm1ic = list(
      analyte = "intracellular free DM1, tumor layer A (perivascular)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ta_dm1tub = list(
      analyte = "tubulin-bound DM1, tumor layer A (perivascular)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    tb_tdm1 = list(
      analyte = "free T-DM1 (ado-trastuzumab emtansine), tumor layer B",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    tb_tdm1i1 = list(analyte = "T-DM1:1HE complex, tumor layer B", units = "nM", specimen = "tumor", verified = TRUE),
    tb_tdm1i2 = list(
      analyte = "T-DM1:(1HE)2 complex, tumor layer B",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    tb_inh = list(analyte = "free 1HE inhibitor, tumor layer B", units = "nM", specimen = "tumor", verified = TRUE),
    tb_tras = list(
      analyte = "deconjugated trastuzumab, tumor layer B",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    tb_her2 = list(analyte = "free HER2, tumor layer B", units = "nM", specimen = "tumor", verified = TRUE),
    tb_tdm1her2 = list(
      analyte = "T-DM1:HER2 complex, tumor layer B",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    tb_tdm1her2b = list(
      analyte = "T-DM1:(HER2)2 complex, tumor layer B",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    tb_tdm1inhher2 = list(
      analyte = "T-DM1:1HE:HER2 complex, tumor layer B",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    tb_trasher2 = list(
      analyte = "trastuzumab:HER2 complex, tumor layer B",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    tb_trasher2b = list(
      analyte = "trastuzumab:(HER2)2 complex, tumor layer B",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    tb_tdm1ic = list(analyte = "intracellular T-DM1, tumor layer B", units = "nM", specimen = "tumor", verified = TRUE),
    tb_dm1ic = list(
      analyte = "intracellular free DM1, tumor layer B",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    tb_dm1tub = list(analyte = "tubulin-bound DM1, tumor layer B", units = "nM", specimen = "tumor", verified = TRUE),
    tc_tdm1 = list(
      analyte = "free T-DM1 (ado-trastuzumab emtansine), tumor layer C",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    tc_tdm1i1 = list(analyte = "T-DM1:1HE complex, tumor layer C", units = "nM", specimen = "tumor", verified = TRUE),
    tc_tdm1i2 = list(
      analyte = "T-DM1:(1HE)2 complex, tumor layer C",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    tc_inh = list(analyte = "free 1HE inhibitor, tumor layer C", units = "nM", specimen = "tumor", verified = TRUE),
    tc_tras = list(
      analyte = "deconjugated trastuzumab, tumor layer C",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    tc_her2 = list(analyte = "free HER2, tumor layer C", units = "nM", specimen = "tumor", verified = TRUE),
    tc_tdm1her2 = list(
      analyte = "T-DM1:HER2 complex, tumor layer C",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    tc_tdm1her2b = list(
      analyte = "T-DM1:(HER2)2 complex, tumor layer C",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    tc_tdm1inhher2 = list(
      analyte = "T-DM1:1HE:HER2 complex, tumor layer C",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    tc_trasher2 = list(
      analyte = "trastuzumab:HER2 complex, tumor layer C",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    tc_trasher2b = list(
      analyte = "trastuzumab:(HER2)2 complex, tumor layer C",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    tc_tdm1ic = list(analyte = "intracellular T-DM1, tumor layer C", units = "nM", specimen = "tumor", verified = TRUE),
    tc_dm1ic = list(
      analyte = "intracellular free DM1, tumor layer C",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    tc_dm1tub = list(analyte = "tubulin-bound DM1, tumor layer C", units = "nM", specimen = "tumor", verified = TRUE),
    td_tdm1 = list(
      analyte = "free T-DM1 (ado-trastuzumab emtansine), tumor layer D",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    td_tdm1i1 = list(analyte = "T-DM1:1HE complex, tumor layer D", units = "nM", specimen = "tumor", verified = TRUE),
    td_tdm1i2 = list(
      analyte = "T-DM1:(1HE)2 complex, tumor layer D",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    td_inh = list(analyte = "free 1HE inhibitor, tumor layer D", units = "nM", specimen = "tumor", verified = TRUE),
    td_tras = list(
      analyte = "deconjugated trastuzumab, tumor layer D",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    td_her2 = list(analyte = "free HER2, tumor layer D", units = "nM", specimen = "tumor", verified = TRUE),
    td_tdm1her2 = list(
      analyte = "T-DM1:HER2 complex, tumor layer D",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    td_tdm1her2b = list(
      analyte = "T-DM1:(HER2)2 complex, tumor layer D",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    td_tdm1inhher2 = list(
      analyte = "T-DM1:1HE:HER2 complex, tumor layer D",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    td_trasher2 = list(
      analyte = "trastuzumab:HER2 complex, tumor layer D",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    td_trasher2b = list(
      analyte = "trastuzumab:(HER2)2 complex, tumor layer D",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    td_tdm1ic = list(analyte = "intracellular T-DM1, tumor layer D", units = "nM", specimen = "tumor", verified = TRUE),
    td_dm1ic = list(
      analyte = "intracellular free DM1, tumor layer D",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    td_dm1tub = list(analyte = "tubulin-bound DM1, tumor layer D", units = "nM", specimen = "tumor", verified = TRUE),
    te_tdm1 = list(
      analyte = "free T-DM1 (ado-trastuzumab emtansine), tumor layer E (outermost)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    te_tdm1i1 = list(
      analyte = "T-DM1:1HE complex, tumor layer E (outermost)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    te_tdm1i2 = list(
      analyte = "T-DM1:(1HE)2 complex, tumor layer E (outermost)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    te_inh = list(
      analyte = "free 1HE inhibitor, tumor layer E (outermost)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    te_tras = list(
      analyte = "deconjugated trastuzumab, tumor layer E (outermost)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    te_her2 = list(analyte = "free HER2, tumor layer E (outermost)", units = "nM", specimen = "tumor", verified = TRUE),
    te_tdm1her2 = list(
      analyte = "T-DM1:HER2 complex, tumor layer E (outermost)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    te_tdm1her2b = list(
      analyte = "T-DM1:(HER2)2 complex, tumor layer E (outermost)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    te_tdm1inhher2 = list(
      analyte = "T-DM1:1HE:HER2 complex, tumor layer E (outermost)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    te_trasher2 = list(
      analyte = "trastuzumab:HER2 complex, tumor layer E (outermost)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    te_trasher2b = list(
      analyte = "trastuzumab:(HER2)2 complex, tumor layer E (outermost)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    te_tdm1ic = list(
      analyte = "intracellular T-DM1, tumor layer E (outermost)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    te_dm1ic = list(
      analyte = "intracellular free DM1, tumor layer E (outermost)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    te_dm1tub = list(
      analyte = "tubulin-bound DM1, tumor layer E (outermost)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    vtum_a = list(
      analyte = "tumor-growth-model volume, layer A (perivascular)",
      units = "L",
      specimen = "tumor",
      verified = TRUE
    ),
    vtum_b = list(analyte = "tumor-growth-model volume, layer B", units = "L", specimen = "tumor", verified = TRUE),
    vtum_c = list(analyte = "tumor-growth-model volume, layer C", units = "L", specimen = "tumor", verified = TRUE),
    vtum_d = list(analyte = "tumor-growth-model volume, layer D", units = "L", specimen = "tumor", verified = TRUE),
    vtum_e = list(
      analyte = "tumor-growth-model volume, layer E (outermost)",
      units = "L",
      specimen = "tumor",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (HER2+ xenograft-bearing; plasma PK from non-tumor-bearing Swiss-Webster)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    weight_range = "25 g assumed body weight for the per-mouse PK scaling",
    disease_state = "Subcutaneous HER2+ human tumor xenografts (NCI-N87 gastric carcinoma for efficacy; SKOV3 ovarian carcinoma for the trastuzumab tumor-uptake check), inter-vessel radius 75 um, initial tumor volume ~250 mm^3",
    dose_range = "Single IV doses simulated: trastuzumab 1-10 mg/kg; T-DM1 1.8 mg/kg alone or co-administered with 1HE; recombinant immunotoxin 0.14 mg/kg",
    regions = "Preclinical (University at Buffalo)",
    notes = "Proof-of-concept simulation model. Systemic 2-compartment PK for trastuzumab and 1HE fit in ADAPT 5 to Swiss-Webster plasma data (Supplementary Table 1); tumor-disposition, binding, internalization, DM1-tubulin and growth/kill parameters taken from Tables 1-2 (literature and in-house). Simplifying assumptions: homogeneous antigen expression, no antigen shedding, diffusion-only interstitial transport, deconjugated trastuzumab does not bind 1HE. Monte Carlo (n = 1000) variability on vascular permeability, antibody diffusion, tumor blood-volume fraction, HER2 antigens/cell, HER2 internalization rate, tumor growth rate and initial tumor volume was used for the published simulations and is reproduced in the vignette rather than carried as population random effects."
  )

  ini({
    # --- Systemic PK: T-DM1 / trastuzumab backbone (per 25 g mouse) ---
    # Table 2 gives the per-mouse values used in Berkeley Madonna; they match
    # the Supplementary Table 1 ADAPT fits in L/kg and L/(day.kg) scaled to a
    # 25 g mouse (e.g. trastuzumab Cl 9.57e-3 L/day/kg * 0.025 kg / 24 ~ 1.0e-5 L/h).
    cl_tdm1 <- fixed(1.0e-5)
    label("T-DM1 systemic clearance (L/h)") # Table 2 'T-DM1 clearance CL1' = 1.0E-5 L/h
    q_tdm1 <- fixed(8.4e-5)
    label("T-DM1 systemic distribution clearance (L/h)") # Table 2 'T-DM1 distribution clearance CLd1' = 8.4E-5 L/h (eqs: Cld)
    vc_tdm1 <- fixed(2.1e-3)
    label("T-DM1 central volume (L)") # Table 2 'T-DM1 central volume V1' = 2.1E-3 L
    vp_tdm1 <- fixed(2.2e-3)
    label("T-DM1 peripheral volume (L)") # Table 2 'T-DM1 peripheral volume V2' = 2.2E-3 L

    # --- Systemic PK: 1HE inhibitor (per 25 g mouse) ---
    cl_1he <- fixed(1.9e-2)
    label("1HE systemic clearance (L/h)") # Table 2 '1HE clearance CL2' = 1.9E-2 L/h
    cld2d <- fixed(5.2e-3)
    label("1HE systemic distribution clearance (L/h)") # Table 2 '1HE distribution clearance CLd2' = 5.2E-3 L/h (eqs: Cld2)
    vc_1he <- fixed(2.3e-3)
    label("1HE central volume (L)") # Table 2 '1HE central volume V3' = 2.3E-3 L
    vp_1he <- fixed(6.6e-3)
    label("1HE peripheral volume (L)") # Table 2 '1HE peripheral volume V4' = 6.6E-3 L

    # --- Deconjugation, DAR, and 1HE:T-DM1 / HER2 binding ---
    cldec <- fixed(1.5e-5)
    label("T-DM1 deconjugation clearance to trastuzumab (L/h)") # Table 2 'T-DM1 deconjugation CLdec' = 1.5E-5 L/h (Bender 2014; Singh 2016)
    mdar <- fixed(3.5)
    label("DM1-to-antibody ratio (unitless)") # Table 2 'DM1 Conjugation Ratio DAR' = 3.5
    kon_1he <- fixed(0.89)
    label("1HE:T-DM1 association rate (1/nM/h)") # Table 2 'kon 1HE:T-DM1 konI' = 0.89 nM-1 h-1 (Bordeau 2021)
    koff_1he <- fixed(0.04)
    label("1HE:T-DM1 dissociation rate (1/h)") # Table 2 'koff 1HE:T-DM1 koffI' = 0.04 h-1
    kon_trastuzumab <- fixed(2.6)
    label("trastuzumab:HER2 association rate (1/nM/h)") # Table 2 'kon Tmab:HER2 konA' = 2.6 nM-1 h-1 (Bostrom 2011)
    koff_trastuzumab <- fixed(1.3)
    label("trastuzumab:HER2 dissociation rate (1/h)") # Table 2 'koff TmAb:HER2 koffA' = 1.3 h-1 (Bostrom 2011)

    # --- Intracellular DM1 release and tubulin binding ---
    k_efflux_dm1 <- fixed(0.14)
    label("DM1 cellular loss/efflux rate (1/h)") # Table 2 'DM1 Loss Rate kloss' = 0.14 h-1 (Khera 2018)
    kon_tubulin <- fixed(0.018)
    label("DM1:tubulin association rate (1/nM/h)") # Table 2 'kon DM1:tubulin kond' = 0.018 nM-1 h-1 (Shah 2012)
    koff_tubulin <- fixed(0.55)
    label("DM1:tubulin dissociation rate (1/h)") # Table 2 'koff DM1:tubulin koffd' = 0.55 1/h (Shah 2012)
    tubulin_total <- fixed(14750)
    label("intracellular tubulin concentration (nM)") # Table 2 'Tubulin Concentration Tub' = 14,750 nM (Goldmacher 2015)

    # --- HER2 antigen and internalization ---
    kint <- fixed(4.9e-2)
    label("HER2 internalization/degradation rate (1/h)") # Table 2 'HER2 internalization rate kint' = 4.9E-2 h-1
    rbase_target <- fixed(2075)
    label("baseline free HER2 tumor concentration (nM)") # Table 2 'HER2 tumor concentration Ag0' = 2075 nM (initial free HER2 each layer)

    # --- Tumor growth and cell killing ---
    kgrow_tumor <- fixed(3e-3)
    label("tumor exponential growth rate (1/h)") # Table 2 'Tumor growth rate kgex' = 3E-3 h-1
    kkill_max <- fixed(0.014)
    label("maximum cell-kill rate constant (1/h)") # Table 2 'Maximum kill rate constant Kkill' = 0.014 h-1 (Menezes 2020)
    km <- fixed(800)
    label("tubulin-bound DM1 at half-maximal kill (nM)") # Table 2 'DM1 conc. for 50% of Kkill Km' = 800 nM (Menezes 2020)
    killmin <- fixed(120)
    label("minimum tubulin-bound DM1 for killing (nM)") # Table 2 'Minimum conc. for killing' = 120 nM tubulin-bound DM1 (Menezes 2020)

    # --- Physiology ---
    hct <- fixed(0.45)
    label("hematocrit (fraction)") # Table 2 'Hematocrit Hct' = 0.45 (Green 1966)
    fvol_tumor_void <- fixed(0.24)
    label("tumor void volume fraction (fraction)") # Table 2 'Void Volume Fraction VF' = 0.24 (Schmidt and Wittrup 2009)

    # --- Sphere geometry (Table 1; W = IVR/5, IVR = 75 um) ---
    width_tumor_layer <- fixed(1.5e-3)
    label("tumor layer width (cm)") # Table 1 'Width of tumor layer W' = 1.5E-3 cm (= IVR/5)
    v_tumor_layer_a <- fixed(1.4e-11)
    label("tumor layer A volume (L)") # Table 1 'Tumor layer A volume Va' = 1.4E-11 L
    v_tumor_layer_b <- fixed(9.9e-11)
    label("tumor layer B volume (L)") # Table 1 'Tumor layer B volume Vb' = 9.9E-11 L
    v_tumor_layer_c <- fixed(2.7e-10)
    label("tumor layer C volume (L)") # Table 1 'Tumor layer C volume Vc' = 2.7E-10 L
    v_tumor_layer_d <- fixed(5.2e-10)
    label("tumor layer D volume (L)") # Table 1 'Tumor layer D volume Vd' = 5.2E-10 L
    v_tumor_layer_e <- fixed(8.6e-10)
    label("tumor layer E volume (L)") # Table 1 'Tumor layer E volume Ve' = 8.6E-10 L
    sa_tumor_layer_ab <- fixed(2.8e-5)
    label("surface area between layers A and B (cm^2)") # Table 1 'Surface area layer A SAa' = 2.8E-5 cm2 (= 4 pi W^2)
    sa_tumor_layer_bc <- fixed(1.1e-4)
    label("surface area between layers B and C (cm^2)") # Table 1 'Surface area layer B SAb' = 1.1E-4 cm2
    sa_tumor_layer_cd <- fixed(2.5e-4)
    label("surface area between layers C and D (cm^2)") # Table 1 'Surface area layer C SAc' = 2.5E-4 cm2
    sa_tumor_layer_de <- fixed(4.5e-4)
    label("surface area between layers D and E (cm^2)") # Table 1 'Surface area layer D SAd' = 4.5E-4 cm2
    sa_tumor_vascular <- fixed(1.7e-4)
    label("tumor vascular surface area (cm^2)") # Table 1 'Vascular surface area VSA' = 1.7E-4 cm2 (PSpa = P1 * VSA / 10^3)

    # --- Transport fundamentals (Tables 1-2) ---
    diffusivity_mab <- fixed(4.7e-4)
    label("mAb interstitial diffusion coefficient (cm^2/h)") # Table 2 'MAb diffusion D1' = 4.7E-4 cm2/h (Berk 1997; Netti 2000; Pluen 2001)
    diffusivity_1he <- fixed(5.1e-2)
    label("1HE interstitial diffusion coefficient (cm^2/h)") # Table 1 'Inhibitor diffusion coefficient D2' = 5.1E-2 cm2/h (Stokes-Einstein)
    perm_vascular_mab <- fixed(1.0e-3)
    label("mAb vascular permeability (cm/h)") # Table 2 'MAb Vasculature permeability P1' = 1.0E-3 cm/h (Yuan 1995/1996; Dellian 2000)
    perm_vascular_1he <- fixed(1.7e-3)
    label("1HE vascular permeability (cm/h)") # Table 2 'Vasculature permeability 1HE P2' = 1.7E-3 cm/h (Yuan 1995)

    # --- Initial whole-tumor volume (scales the single-vessel sphere to a tumor) ---
    tv0_mm3 <- fixed(250)
    label("initial whole-tumor volume (mm^3)") # Methods / Figure 7: initial tumor volume ~250 mm^3 (per-group means 255-312 mm^3)
  })

  model({
    # Interstitial (void) volume of each layer = layer volume * void fraction (Table 1: VaVF..VeVF)
    vaVF <- v_tumor_layer_a * fvol_tumor_void
    vbVF <- v_tumor_layer_b * fvol_tumor_void
    vcVF <- v_tumor_layer_c * fvol_tumor_void
    vdVF <- v_tumor_layer_d * fvol_tumor_void
    veVF <- v_tumor_layer_e * fvol_tumor_void

    # Inter-layer diffusion clearances (Table 1 source column: CLd = D * SA / (10^3 * W)).
    # Table 1 tabulates CLdAB..CLdDE and CLdAB2; CLdBC2/CLdCD2/CLdDE2 follow the same formula.
    cldAB <- diffusivity_mab * sa_tumor_layer_ab / (1000 * width_tumor_layer)
    cldBC <- diffusivity_mab * sa_tumor_layer_bc / (1000 * width_tumor_layer)
    cldCD <- diffusivity_mab * sa_tumor_layer_cd / (1000 * width_tumor_layer)
    cldDE <- diffusivity_mab * sa_tumor_layer_de / (1000 * width_tumor_layer)
    cld2AB <- diffusivity_1he * sa_tumor_layer_ab / (1000 * width_tumor_layer)
    cld2BC <- diffusivity_1he * sa_tumor_layer_bc / (1000 * width_tumor_layer)
    cld2CD <- diffusivity_1he * sa_tumor_layer_cd / (1000 * width_tumor_layer)
    cld2DE <- diffusivity_1he * sa_tumor_layer_de / (1000 * width_tumor_layer)

    # Vascular permeability-surface-area products (Table 1: PSpa = P * VSA / 10^3)
    PSpa <- perm_vascular_mab * sa_tumor_vascular / 1000
    PSpa2 <- perm_vascular_1he * sa_tumor_vascular / 1000

    # HER2 synthesis balances internalization at the baseline antigen level (steady
    # state of the CTA6 equation with no drug: ksyn = kint * Ag0; no growth-dilution on HER2).
    ksyn <- kint * rbase_target

    # Single-vessel sphere volume and the time-varying whole-tumor/sphere scaling ratio TVs
    vsphere <- v_tumor_layer_a + v_tumor_layer_b + v_tumor_layer_c + v_tumor_layer_d + v_tumor_layer_e
    TVs <- (vtum_a + vtum_b + vtum_c + vtum_d + vtum_e) / vsphere

    # Cell-kill rate is gated off below the minimum tubulin-bound DM1 concentration (120 nM)
    kkill_a <- kkill_max * (ta_dm1tub >= killmin)
    kkill_b <- kkill_max * (tb_dm1tub >= killmin)
    kkill_c <- kkill_max * (tc_dm1tub >= killmin)
    kkill_d <- kkill_max * (td_dm1tub >= killmin)
    kkill_e <- kkill_max * (te_dm1tub >= killmin)

    # ================= Systemic pharmacokinetics (CP1-CP5, CT1-CT5) =================
    d/dt(cp_tdm1) <- q_tdm1 / vc_tdm1 * (ct_tdm1 - cp_tdm1) - cl_tdm1 / vc_tdm1 * cp_tdm1 - cldec / vc_tdm1 * cp_tdm1 + TVs * PSpa / vc_tdm1 * (1 - hct) * (ta_tdm1 - cp_tdm1) + koff_1he * cp_tdm1i1 - kon_1he * cp_tdm1 * cp_inh * vc_1he / vc_tdm1
    d/dt(ct_tdm1) <- q_tdm1 / vp_tdm1 * (cp_tdm1 - ct_tdm1) + koff_1he * ct_tdm1i1 - kon_1he * ct_tdm1 * ct_inh * vp_1he / vp_tdm1
    d/dt(cp_tdm1i1) <- q_tdm1 / vc_tdm1 * (ct_tdm1i1 - cp_tdm1i1) - cl_tdm1 / vc_tdm1 * cp_tdm1i1 - cldec / vc_tdm1 * cp_tdm1i1 + TVs * PSpa / vc_tdm1 * (1 - hct) * (ta_tdm1i1 - cp_tdm1i1) - koff_1he * cp_tdm1i1 + koff_1he * cp_tdm1i2 + kon_1he * cp_tdm1 * cp_inh * vc_1he / vc_tdm1 - kon_1he * cp_tdm1i1 * cp_inh * vc_1he / vc_tdm1
    d/dt(ct_tdm1i1) <- q_tdm1 / vp_tdm1 * (cp_tdm1i1 - ct_tdm1i1) - koff_1he * ct_tdm1i1 + koff_1he * ct_tdm1i2 + kon_1he * ct_tdm1 * ct_inh * vp_1he / vp_tdm1 - kon_1he * ct_tdm1i1 * ct_inh * vp_1he / vp_tdm1
    d/dt(cp_tdm1i2) <- q_tdm1 / vc_tdm1 * (ct_tdm1i2 - cp_tdm1i2) - cl_tdm1 / vc_tdm1 * cp_tdm1i2 - cldec / vc_tdm1 * cp_tdm1i2 + TVs * PSpa / vc_tdm1 * (1 - hct) * (ta_tdm1i2 - cp_tdm1i2) - koff_1he * cp_tdm1i2 + kon_1he * cp_tdm1i1 * cp_inh * vc_1he / vc_tdm1
    d/dt(ct_tdm1i2) <- q_tdm1 / vp_tdm1 * (cp_tdm1i2 - ct_tdm1i2) - koff_1he * ct_tdm1i2 + kon_1he * ct_tdm1i1 * ct_inh * vp_1he / vp_tdm1
    d/dt(cp_inh) <- cld2d / vc_1he * (ct_inh - cp_inh) - cl_1he / vc_1he * cp_inh + TVs * PSpa2 / vc_1he * (1 - hct) * (ta_inh - cp_inh) + koff_1he * cp_tdm1i1 * vc_tdm1 / vc_1he + koff_1he * cp_tdm1i2 * vc_tdm1 / vc_1he - kon_1he * cp_tdm1 * cp_inh * vc_tdm1 / vc_1he - kon_1he * cp_tdm1i1 * cp_inh * vc_tdm1 / vc_1he
    d/dt(ct_inh) <- cld2d / vp_1he * (cp_inh - ct_inh) + koff_1he * ct_tdm1i1 * vp_tdm1 / vp_1he + koff_1he * ct_tdm1i2 * vp_tdm1 / vp_1he - kon_1he * ct_tdm1 * ct_inh * vp_tdm1 / vp_1he - kon_1he * ct_tdm1i1 * ct_inh * vp_tdm1 / vp_1he
    d/dt(cp_tras) <- q_tdm1 / vc_tdm1 * (ct_tras - cp_tras) - cl_tdm1 / vc_tdm1 * cp_tras + cldec / vc_tdm1 * cp_tdm1 + cldec / vc_tdm1 * cp_tdm1i1 + cldec / vc_tdm1 * cp_tdm1i2 + TVs * PSpa / vc_tdm1 * (1 - hct) * (ta_tras - cp_tras)
    d/dt(ct_tras) <- q_tdm1 / vp_tdm1 * (cp_tras - ct_tras)

    # ================= Tumor layer A (perivascular; CTA1-CTA14) =================
    d/dt(ta_tdm1) <- koff_1he * ta_tdm1i1 - kon_1he * ta_tdm1 * ta_inh - kon_trastuzumab * ta_tdm1 * ta_her2 + koff_trastuzumab * ta_tdm1her2 - cldAB / vaVF * (ta_tdm1 - tb_tdm1) + PSpa / vaVF * (1 - hct) * (cp_tdm1 - ta_tdm1)
    d/dt(ta_tdm1i1) <- -koff_1he * ta_tdm1i1 + koff_1he * ta_tdm1i2 + kon_1he * ta_tdm1 * ta_inh - kon_1he * ta_tdm1i1 * ta_inh - kon_trastuzumab * ta_tdm1i1 * ta_her2 + koff_trastuzumab * ta_tdm1inhher2 - cldAB / vaVF * (ta_tdm1i1 - tb_tdm1i1) + PSpa / vaVF * (1 - hct) * (cp_tdm1i1 - ta_tdm1i1)
    d/dt(ta_tdm1i2) <- -koff_1he * ta_tdm1i2 + kon_1he * ta_tdm1i1 * ta_inh - cldAB / vaVF * (ta_tdm1i2 - tb_tdm1i2) + PSpa / vaVF * (1 - hct) * (cp_tdm1i2 - ta_tdm1i2)
    d/dt(ta_inh) <- koff_1he * ta_tdm1i1 + koff_1he * ta_tdm1i2 + koff_1he * ta_tdm1inhher2 - kon_1he * ta_tdm1 * ta_inh - kon_1he * ta_tdm1i1 * ta_inh - kon_1he * ta_tdm1her2 * ta_inh - cld2AB / vaVF * (ta_inh - tb_inh) + PSpa2 / vaVF * (1 - hct) * (cp_inh - ta_inh)
    d/dt(ta_tras) <- -kon_trastuzumab * ta_tras * ta_her2 + koff_trastuzumab * ta_trasher2 - cldAB / vaVF * (ta_tras - tb_tras) + PSpa / vaVF * (1 - hct) * (cp_tras - ta_tras)
    d/dt(ta_her2) <- ksyn - kint * ta_her2 - kon_trastuzumab * ta_her2 * ta_tdm1 - kon_trastuzumab * ta_her2 * ta_tdm1i1 - kon_trastuzumab * ta_her2 * ta_tras - kon_trastuzumab * ta_tdm1her2 * ta_her2 - kon_trastuzumab * ta_trasher2 * ta_her2 + koff_trastuzumab * ta_tdm1her2 + koff_trastuzumab * ta_tdm1her2b + koff_trastuzumab * ta_tdm1inhher2 + koff_trastuzumab * ta_trasher2 + koff_trastuzumab * ta_trasher2b
    d/dt(ta_tdm1her2) <- -kint * ta_tdm1her2 + kon_trastuzumab * ta_her2 * ta_tdm1 - kon_trastuzumab * ta_her2 * ta_tdm1her2 - kon_1he * ta_tdm1her2 * ta_inh - koff_trastuzumab * ta_tdm1her2 + koff_trastuzumab * ta_tdm1her2b + koff_1he * ta_tdm1inhher2
    d/dt(ta_tdm1her2b) <- -kint * ta_tdm1her2b + kon_trastuzumab * ta_her2 * ta_tdm1her2 - koff_trastuzumab * ta_tdm1her2b
    d/dt(ta_tdm1inhher2) <- -kint * ta_tdm1inhher2 + kon_trastuzumab * ta_her2 * ta_tdm1i1 + kon_1he * ta_tdm1her2 * ta_inh - koff_trastuzumab * ta_tdm1inhher2 - koff_1he * ta_tdm1inhher2
    d/dt(ta_trasher2) <- -kint * ta_trasher2 + kon_trastuzumab * ta_her2 * ta_tras - kon_trastuzumab * ta_trasher2 * ta_her2 - koff_trastuzumab * ta_trasher2 + koff_trastuzumab * ta_trasher2b
    d/dt(ta_trasher2b) <- -kint * ta_trasher2b + kon_trastuzumab * ta_her2 * ta_trasher2 - koff_trastuzumab * ta_trasher2b
    d/dt(ta_tdm1ic) <- kint * (fvol_tumor_void / (1 - fvol_tumor_void)) * (ta_tdm1her2 + ta_tdm1her2b + ta_tdm1inhher2) - k_efflux_dm1 * ta_tdm1ic
    d/dt(ta_dm1ic) <- k_efflux_dm1 * ta_tdm1ic * mdar - k_efflux_dm1 * ta_dm1ic - kon_tubulin * ta_dm1ic * (tubulin_total - ta_dm1tub) + koff_tubulin * ta_dm1tub
    d/dt(ta_dm1tub) <- kon_tubulin * ta_dm1ic * (tubulin_total - ta_dm1tub) - koff_tubulin * ta_dm1tub

    # ================= Tumor layer B =================
    d/dt(tb_tdm1) <- koff_1he * tb_tdm1i1 - kon_1he * tb_tdm1 * tb_inh - kon_trastuzumab * tb_tdm1 * tb_her2 + koff_trastuzumab * tb_tdm1her2 + cldAB / vbVF * (ta_tdm1 - tb_tdm1) - cldBC / vbVF * (tb_tdm1 - tc_tdm1)
    d/dt(tb_tdm1i1) <- -koff_1he * tb_tdm1i1 + koff_1he * tb_tdm1i2 + kon_1he * tb_tdm1 * tb_inh - kon_1he * tb_tdm1i1 * tb_inh - kon_trastuzumab * tb_tdm1i1 * tb_her2 + koff_trastuzumab * tb_tdm1inhher2 + cldAB / vbVF * (ta_tdm1i1 - tb_tdm1i1) - cldBC / vbVF * (tb_tdm1i1 - tc_tdm1i1)
    d/dt(tb_tdm1i2) <- -koff_1he * tb_tdm1i2 + kon_1he * tb_tdm1i1 * tb_inh + cldAB / vbVF * (ta_tdm1i2 - tb_tdm1i2) - cldBC / vbVF * (tb_tdm1i2 - tc_tdm1i2)
    d/dt(tb_inh) <- koff_1he * tb_tdm1i1 + koff_1he * tb_tdm1i2 + koff_1he * tb_tdm1inhher2 - kon_1he * tb_tdm1 * tb_inh - kon_1he * tb_tdm1i1 * tb_inh - kon_1he * tb_tdm1her2 * tb_inh + cld2AB / vbVF * (ta_inh - tb_inh) - cld2BC / vbVF * (tb_inh - tc_inh)
    d/dt(tb_tras) <- -kon_trastuzumab * tb_tras * tb_her2 + koff_trastuzumab * tb_trasher2 + cldAB / vbVF * (ta_tras - tb_tras) - cldBC / vbVF * (tb_tras - tc_tras)
    d/dt(tb_her2) <- ksyn - kint * tb_her2 - kon_trastuzumab * tb_her2 * tb_tdm1 - kon_trastuzumab * tb_her2 * tb_tdm1i1 - kon_trastuzumab * tb_her2 * tb_tras - kon_trastuzumab * tb_tdm1her2 * tb_her2 - kon_trastuzumab * tb_trasher2 * tb_her2 + koff_trastuzumab * tb_tdm1her2 + koff_trastuzumab * tb_tdm1her2b + koff_trastuzumab * tb_tdm1inhher2 + koff_trastuzumab * tb_trasher2 + koff_trastuzumab * tb_trasher2b
    d/dt(tb_tdm1her2) <- -kint * tb_tdm1her2 + kon_trastuzumab * tb_her2 * tb_tdm1 - kon_trastuzumab * tb_her2 * tb_tdm1her2 - kon_1he * tb_tdm1her2 * tb_inh - koff_trastuzumab * tb_tdm1her2 + koff_trastuzumab * tb_tdm1her2b + koff_1he * tb_tdm1inhher2
    d/dt(tb_tdm1her2b) <- -kint * tb_tdm1her2b + kon_trastuzumab * tb_her2 * tb_tdm1her2 - koff_trastuzumab * tb_tdm1her2b
    d/dt(tb_tdm1inhher2) <- -kint * tb_tdm1inhher2 + kon_trastuzumab * tb_her2 * tb_tdm1i1 + kon_1he * tb_tdm1her2 * tb_inh - koff_trastuzumab * tb_tdm1inhher2 - koff_1he * tb_tdm1inhher2
    d/dt(tb_trasher2) <- -kint * tb_trasher2 + kon_trastuzumab * tb_her2 * tb_tras - kon_trastuzumab * tb_trasher2 * tb_her2 - koff_trastuzumab * tb_trasher2 + koff_trastuzumab * tb_trasher2b
    d/dt(tb_trasher2b) <- -kint * tb_trasher2b + kon_trastuzumab * tb_her2 * tb_trasher2 - koff_trastuzumab * tb_trasher2b
    d/dt(tb_tdm1ic) <- kint * (fvol_tumor_void / (1 - fvol_tumor_void)) * (tb_tdm1her2 + tb_tdm1her2b + tb_tdm1inhher2) - k_efflux_dm1 * tb_tdm1ic
    d/dt(tb_dm1ic) <- k_efflux_dm1 * tb_tdm1ic * mdar - k_efflux_dm1 * tb_dm1ic - kon_tubulin * tb_dm1ic * (tubulin_total - tb_dm1tub) + koff_tubulin * tb_dm1tub
    d/dt(tb_dm1tub) <- kon_tubulin * tb_dm1ic * (tubulin_total - tb_dm1tub) - koff_tubulin * tb_dm1tub

    # ================= Tumor layer C =================
    d/dt(tc_tdm1) <- koff_1he * tc_tdm1i1 - kon_1he * tc_tdm1 * tc_inh - kon_trastuzumab * tc_tdm1 * tc_her2 + koff_trastuzumab * tc_tdm1her2 + cldBC / vcVF * (tb_tdm1 - tc_tdm1) - cldCD / vcVF * (tc_tdm1 - td_tdm1)
    d/dt(tc_tdm1i1) <- -koff_1he * tc_tdm1i1 + koff_1he * tc_tdm1i2 + kon_1he * tc_tdm1 * tc_inh - kon_1he * tc_tdm1i1 * tc_inh - kon_trastuzumab * tc_tdm1i1 * tc_her2 + koff_trastuzumab * tc_tdm1inhher2 + cldBC / vcVF * (tb_tdm1i1 - tc_tdm1i1) - cldCD / vcVF * (tc_tdm1i1 - td_tdm1i1)
    d/dt(tc_tdm1i2) <- -koff_1he * tc_tdm1i2 + kon_1he * tc_tdm1i1 * tc_inh + cldBC / vcVF * (tb_tdm1i2 - tc_tdm1i2) - cldCD / vcVF * (tc_tdm1i2 - td_tdm1i2)
    d/dt(tc_inh) <- koff_1he * tc_tdm1i1 + koff_1he * tc_tdm1i2 + koff_1he * tc_tdm1inhher2 - kon_1he * tc_tdm1 * tc_inh - kon_1he * tc_tdm1i1 * tc_inh - kon_1he * tc_tdm1her2 * tc_inh + cld2BC / vcVF * (tb_inh - tc_inh) - cld2CD / vcVF * (tc_inh - td_inh)
    d/dt(tc_tras) <- -kon_trastuzumab * tc_tras * tc_her2 + koff_trastuzumab * tc_trasher2 + cldBC / vcVF * (tb_tras - tc_tras) - cldCD / vcVF * (tc_tras - td_tras)
    d/dt(tc_her2) <- ksyn - kint * tc_her2 - kon_trastuzumab * tc_her2 * tc_tdm1 - kon_trastuzumab * tc_her2 * tc_tdm1i1 - kon_trastuzumab * tc_her2 * tc_tras - kon_trastuzumab * tc_tdm1her2 * tc_her2 - kon_trastuzumab * tc_trasher2 * tc_her2 + koff_trastuzumab * tc_tdm1her2 + koff_trastuzumab * tc_tdm1her2b + koff_trastuzumab * tc_tdm1inhher2 + koff_trastuzumab * tc_trasher2 + koff_trastuzumab * tc_trasher2b
    d/dt(tc_tdm1her2) <- -kint * tc_tdm1her2 + kon_trastuzumab * tc_her2 * tc_tdm1 - kon_trastuzumab * tc_her2 * tc_tdm1her2 - kon_1he * tc_tdm1her2 * tc_inh - koff_trastuzumab * tc_tdm1her2 + koff_trastuzumab * tc_tdm1her2b + koff_1he * tc_tdm1inhher2
    d/dt(tc_tdm1her2b) <- -kint * tc_tdm1her2b + kon_trastuzumab * tc_her2 * tc_tdm1her2 - koff_trastuzumab * tc_tdm1her2b
    d/dt(tc_tdm1inhher2) <- -kint * tc_tdm1inhher2 + kon_trastuzumab * tc_her2 * tc_tdm1i1 + kon_1he * tc_tdm1her2 * tc_inh - koff_trastuzumab * tc_tdm1inhher2 - koff_1he * tc_tdm1inhher2
    d/dt(tc_trasher2) <- -kint * tc_trasher2 + kon_trastuzumab * tc_her2 * tc_tras - kon_trastuzumab * tc_trasher2 * tc_her2 - koff_trastuzumab * tc_trasher2 + koff_trastuzumab * tc_trasher2b
    d/dt(tc_trasher2b) <- -kint * tc_trasher2b + kon_trastuzumab * tc_her2 * tc_trasher2 - koff_trastuzumab * tc_trasher2b
    d/dt(tc_tdm1ic) <- kint * (fvol_tumor_void / (1 - fvol_tumor_void)) * (tc_tdm1her2 + tc_tdm1her2b + tc_tdm1inhher2) - k_efflux_dm1 * tc_tdm1ic
    d/dt(tc_dm1ic) <- k_efflux_dm1 * tc_tdm1ic * mdar - k_efflux_dm1 * tc_dm1ic - kon_tubulin * tc_dm1ic * (tubulin_total - tc_dm1tub) + koff_tubulin * tc_dm1tub
    d/dt(tc_dm1tub) <- kon_tubulin * tc_dm1ic * (tubulin_total - tc_dm1tub) - koff_tubulin * tc_dm1tub

    # ================= Tumor layer D =================
    d/dt(td_tdm1) <- koff_1he * td_tdm1i1 - kon_1he * td_tdm1 * td_inh - kon_trastuzumab * td_tdm1 * td_her2 + koff_trastuzumab * td_tdm1her2 + cldCD / vdVF * (tc_tdm1 - td_tdm1) - cldDE / vdVF * (td_tdm1 - te_tdm1)
    d/dt(td_tdm1i1) <- -koff_1he * td_tdm1i1 + koff_1he * td_tdm1i2 + kon_1he * td_tdm1 * td_inh - kon_1he * td_tdm1i1 * td_inh - kon_trastuzumab * td_tdm1i1 * td_her2 + koff_trastuzumab * td_tdm1inhher2 + cldCD / vdVF * (tc_tdm1i1 - td_tdm1i1) - cldDE / vdVF * (td_tdm1i1 - te_tdm1i1)
    d/dt(td_tdm1i2) <- -koff_1he * td_tdm1i2 + kon_1he * td_tdm1i1 * td_inh + cldCD / vdVF * (tc_tdm1i2 - td_tdm1i2) - cldDE / vdVF * (td_tdm1i2 - te_tdm1i2)
    d/dt(td_inh) <- koff_1he * td_tdm1i1 + koff_1he * td_tdm1i2 + koff_1he * td_tdm1inhher2 - kon_1he * td_tdm1 * td_inh - kon_1he * td_tdm1i1 * td_inh - kon_1he * td_tdm1her2 * td_inh + cld2CD / vdVF * (tc_inh - td_inh) - cld2DE / vdVF * (td_inh - te_inh)
    d/dt(td_tras) <- -kon_trastuzumab * td_tras * td_her2 + koff_trastuzumab * td_trasher2 + cldCD / vdVF * (tc_tras - td_tras) - cldDE / vdVF * (td_tras - te_tras)
    d/dt(td_her2) <- ksyn - kint * td_her2 - kon_trastuzumab * td_her2 * td_tdm1 - kon_trastuzumab * td_her2 * td_tdm1i1 - kon_trastuzumab * td_her2 * td_tras - kon_trastuzumab * td_tdm1her2 * td_her2 - kon_trastuzumab * td_trasher2 * td_her2 + koff_trastuzumab * td_tdm1her2 + koff_trastuzumab * td_tdm1her2b + koff_trastuzumab * td_tdm1inhher2 + koff_trastuzumab * td_trasher2 + koff_trastuzumab * td_trasher2b
    d/dt(td_tdm1her2) <- -kint * td_tdm1her2 + kon_trastuzumab * td_her2 * td_tdm1 - kon_trastuzumab * td_her2 * td_tdm1her2 - kon_1he * td_tdm1her2 * td_inh - koff_trastuzumab * td_tdm1her2 + koff_trastuzumab * td_tdm1her2b + koff_1he * td_tdm1inhher2
    d/dt(td_tdm1her2b) <- -kint * td_tdm1her2b + kon_trastuzumab * td_her2 * td_tdm1her2 - koff_trastuzumab * td_tdm1her2b
    d/dt(td_tdm1inhher2) <- -kint * td_tdm1inhher2 + kon_trastuzumab * td_her2 * td_tdm1i1 + kon_1he * td_tdm1her2 * td_inh - koff_trastuzumab * td_tdm1inhher2 - koff_1he * td_tdm1inhher2
    d/dt(td_trasher2) <- -kint * td_trasher2 + kon_trastuzumab * td_her2 * td_tras - kon_trastuzumab * td_trasher2 * td_her2 - koff_trastuzumab * td_trasher2 + koff_trastuzumab * td_trasher2b
    d/dt(td_trasher2b) <- -kint * td_trasher2b + kon_trastuzumab * td_her2 * td_trasher2 - koff_trastuzumab * td_trasher2b
    d/dt(td_tdm1ic) <- kint * (fvol_tumor_void / (1 - fvol_tumor_void)) * (td_tdm1her2 + td_tdm1her2b + td_tdm1inhher2) - k_efflux_dm1 * td_tdm1ic
    d/dt(td_dm1ic) <- k_efflux_dm1 * td_tdm1ic * mdar - k_efflux_dm1 * td_dm1ic - kon_tubulin * td_dm1ic * (tubulin_total - td_dm1tub) + koff_tubulin * td_dm1tub
    d/dt(td_dm1tub) <- kon_tubulin * td_dm1ic * (tubulin_total - td_dm1tub) - koff_tubulin * td_dm1tub

    # ================= Tumor layer E (outermost; no outward diffusion) =================
    d/dt(te_tdm1) <- koff_1he * te_tdm1i1 - kon_1he * te_tdm1 * te_inh - kon_trastuzumab * te_tdm1 * te_her2 + koff_trastuzumab * te_tdm1her2 + cldDE / veVF * (td_tdm1 - te_tdm1)
    d/dt(te_tdm1i1) <- -koff_1he * te_tdm1i1 + koff_1he * te_tdm1i2 + kon_1he * te_tdm1 * te_inh - kon_1he * te_tdm1i1 * te_inh - kon_trastuzumab * te_tdm1i1 * te_her2 + koff_trastuzumab * te_tdm1inhher2 + cldDE / veVF * (td_tdm1i1 - te_tdm1i1)
    d/dt(te_tdm1i2) <- -koff_1he * te_tdm1i2 + kon_1he * te_tdm1i1 * te_inh + cldDE / veVF * (td_tdm1i2 - te_tdm1i2)
    d/dt(te_inh) <- koff_1he * te_tdm1i1 + koff_1he * te_tdm1i2 + koff_1he * te_tdm1inhher2 - kon_1he * te_tdm1 * te_inh - kon_1he * te_tdm1i1 * te_inh - kon_1he * te_tdm1her2 * te_inh + cld2DE / veVF * (td_inh - te_inh)
    d/dt(te_tras) <- -kon_trastuzumab * te_tras * te_her2 + koff_trastuzumab * te_trasher2 + cldDE / veVF * (td_tras - te_tras)
    d/dt(te_her2) <- ksyn - kint * te_her2 - kon_trastuzumab * te_her2 * te_tdm1 - kon_trastuzumab * te_her2 * te_tdm1i1 - kon_trastuzumab * te_her2 * te_tras - kon_trastuzumab * te_tdm1her2 * te_her2 - kon_trastuzumab * te_trasher2 * te_her2 + koff_trastuzumab * te_tdm1her2 + koff_trastuzumab * te_tdm1her2b + koff_trastuzumab * te_tdm1inhher2 + koff_trastuzumab * te_trasher2 + koff_trastuzumab * te_trasher2b
    d/dt(te_tdm1her2) <- -kint * te_tdm1her2 + kon_trastuzumab * te_her2 * te_tdm1 - kon_trastuzumab * te_her2 * te_tdm1her2 - kon_1he * te_tdm1her2 * te_inh - koff_trastuzumab * te_tdm1her2 + koff_trastuzumab * te_tdm1her2b + koff_1he * te_tdm1inhher2
    d/dt(te_tdm1her2b) <- -kint * te_tdm1her2b + kon_trastuzumab * te_her2 * te_tdm1her2 - koff_trastuzumab * te_tdm1her2b
    d/dt(te_tdm1inhher2) <- -kint * te_tdm1inhher2 + kon_trastuzumab * te_her2 * te_tdm1i1 + kon_1he * te_tdm1her2 * te_inh - koff_trastuzumab * te_tdm1inhher2 - koff_1he * te_tdm1inhher2
    d/dt(te_trasher2) <- -kint * te_trasher2 + kon_trastuzumab * te_her2 * te_tras - kon_trastuzumab * te_trasher2 * te_her2 - koff_trastuzumab * te_trasher2 + koff_trastuzumab * te_trasher2b
    d/dt(te_trasher2b) <- -kint * te_trasher2b + kon_trastuzumab * te_her2 * te_trasher2 - koff_trastuzumab * te_trasher2b
    d/dt(te_tdm1ic) <- kint * (fvol_tumor_void / (1 - fvol_tumor_void)) * (te_tdm1her2 + te_tdm1her2b + te_tdm1inhher2) - k_efflux_dm1 * te_tdm1ic
    d/dt(te_dm1ic) <- k_efflux_dm1 * te_tdm1ic * mdar - k_efflux_dm1 * te_dm1ic - kon_tubulin * te_dm1ic * (tubulin_total - te_dm1tub) + koff_tubulin * te_dm1tub
    d/dt(te_dm1tub) <- kon_tubulin * te_dm1ic * (tubulin_total - te_dm1tub) - koff_tubulin * te_dm1tub

    # ================= Tumor growth / killing (A1 and layers B-E) =================
    d/dt(vtum_a) <- kgrow_tumor * vtum_a - vtum_a * kkill_a * ta_dm1tub / (km + ta_dm1tub)
    d/dt(vtum_b) <- kgrow_tumor * vtum_b - vtum_b * kkill_b * tb_dm1tub / (km + tb_dm1tub)
    d/dt(vtum_c) <- kgrow_tumor * vtum_c - vtum_c * kkill_c * tc_dm1tub / (km + tc_dm1tub)
    d/dt(vtum_d) <- kgrow_tumor * vtum_d - vtum_d * kkill_d * td_dm1tub / (km + td_dm1tub)
    d/dt(vtum_e) <- kgrow_tumor * vtum_e - vtum_e * kkill_e * te_dm1tub / (km + te_dm1tub)

    # Initial conditions: baseline free HER2 in every layer (CTA6(0) = Ag0); growth-model
    # layer volumes start at the Table 1 sphere volume scaled by TVs (A1(0) = Va * TVs).
    ta_her2(0) <- rbase_target
    tb_her2(0) <- rbase_target
    tc_her2(0) <- rbase_target
    td_her2(0) <- rbase_target
    te_her2(0) <- rbase_target
    vtum_a(0) <- v_tumor_layer_a * tv0_mm3 * 1e-6 / vsphere
    vtum_b(0) <- v_tumor_layer_b * tv0_mm3 * 1e-6 / vsphere
    vtum_c(0) <- v_tumor_layer_c * tv0_mm3 * 1e-6 / vsphere
    vtum_d(0) <- v_tumor_layer_d * tv0_mm3 * 1e-6 / vsphere
    vtum_e(0) <- v_tumor_layer_e * tv0_mm3 * 1e-6 / vsphere

    # ---- Observables ----
    # Central free T-DM1 plasma concentration (canonical central observation)
    Cc <- cp_tdm1
    # Whole-tumor volume (mm^3), the sum of the five growth-model layer volumes
    tumvol_mm3 <- (vtum_a + vtum_b + vtum_c + vtum_d + vtum_e) * 1e6
    # Per-layer T-DM1 bound to HER2 (Figure 4): T-DM1:HER2 + T-DM1:(HER2)2 + T-DM1:1HE-HER2
    tdm1_a_bound <- ta_tdm1her2 + ta_tdm1her2b + ta_tdm1inhher2
    tdm1_b_bound <- tb_tdm1her2 + tb_tdm1her2b + tb_tdm1inhher2
    tdm1_c_bound <- tc_tdm1her2 + tc_tdm1her2b + tc_tdm1inhher2
    tdm1_d_bound <- td_tdm1her2 + td_tdm1her2b + td_tdm1inhher2
    tdm1_e_bound <- te_tdm1her2 + te_tdm1her2b + te_tdm1inhher2
  })
}
