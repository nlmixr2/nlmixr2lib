Li_2021_corticosterone_rodent_qsp <- function() {
  description <- paste(
    "QSP. Preclinical (nocturnal rodent). Li 2021 light-entrained",
    "suprachiasmatic nucleus (SCN) to hypothalamic-pituitary-adrenal (HPA)",
    "axis model of the corticosterone circadian rhythm. Light drives Per/Cry",
    "transcription in the SCN core clock (7-state Becker-Weimann/Geier",
    "interlocked feedback loop); the core releases vasoactive intestinal",
    "polypeptide (VIP), which entrains an identical but faster SCN shell",
    "clock; the shell releases arginine vasopressin (AVP), which raises",
    "CRH degradation in a Goodwin-type CRH -> ACTH -> corticosterone",
    "oscillator with glucocorticoid-receptor (GR mRNA, GR, cytosolic and",
    "nuclear CORT-GR) negative feedback. Three coupling strengths (light",
    "sensitivity vl, VIP coupling vc2, AVP coupling vcoe) define the",
    "virtual individuals. 23 ODEs, time in hours, concentrations in",
    "arbitrary normalised units; the light schedule is the time-varying",
    "covariate LIGHT. Deterministic: no IIV and no residual error.",
    sep = " "
  )
  reference <- paste(
    "Li Y, Androulakis IP (2021). Light entrainment of the SCN circadian",
    "clock and implications for personalized alterations of corticosterone",
    "rhythms in shift work and jet lag. Sci Rep 11:17929.",
    "doi:10.1038/s41598-021-97019-7. PMID: 34504149. PMCID: PMC8429702.",
    "Equations 1-24 and Table 1; parameter values, initial conditions and",
    "light schedules cross-checked against the authors' MATLAB code",
    "(github.com/IPAndroulakis/Light-SCN-HPA, commit b539ebe4, nominal.m,",
    "PRC_test.m and properties_calculation.m), which is followed where it",
    "differs from Table 1 (see the vignette).",
    sep = " "
  )
  vignette <- "Li_2021_corticosterone_rodent_qsp"

  # Every state is a species of the published gene-regulatory / endocrine
  # network; none maps onto a canonical PK compartment role. Names are
  # snake_case forms of the Eq. 2-24 species, with a _core / _shell suffix
  # for the two SCN clocks (Eqs. 2-8 and 10-16).
  paper_specific_compartments <- c(
    "per_cry_mrna_core",
    "per_cry_core",
    "nuc_per_cry_core",
    "bmal1_mrna_core",
    "bmal1_core",
    "nuc_bmal1_core",
    "clock_bmal1_core",
    "vip",
    "per_cry_mrna_shell",
    "per_cry_shell",
    "nuc_per_cry_shell",
    "bmal1_mrna_shell",
    "bmal1_shell",
    "nuc_bmal1_shell",
    "clock_bmal1_shell",
    "avp",
    "crh",
    "acth",
    "cort",
    "gr_mrna",
    "gr",
    "cort_gr",
    "cort_gr_nuc"
  )
  paper_specific_parameters <- c(
    "ce",
    "cm",
    "k1be",
    "k1bm",
    "k1de",
    "k1dm",
    "k1ie",
    "k1im",
    "k2be",
    "k2bm",
    "k2de",
    "k2dm",
    "k2te",
    "k2tm",
    "k3de",
    "k3dm",
    "k3te",
    "k3tm",
    "k4be",
    "k4bm",
    "k4de",
    "k4dm",
    "k5be",
    "k5bm",
    "k5de",
    "k5dm",
    "k5te",
    "k5tm",
    "k6de",
    "k6dm",
    "k6pe",
    "k6pm",
    "k6te",
    "k6tm",
    "k7de",
    "k7dm",
    "k7pe",
    "k7pm",
    "kdv1",
    "kdv2",
    "kinh_acth",
    "kinh_crh",
    "kl",
    "kvs1",
    "kvs2",
    "light_sensitivity",
    "n_subunits_core",
    "n_subunits_shell",
    "hill_inhibition_shell_per_cry",
    "hill_inhibition_core_per_cry",
    "re",
    "rm",
    "sc1",
    "sc2",
    "sc3",
    "sc4",
    "sc5",
    "sc6",
    "sc7",
    "v1be",
    "v1bm",
    "v4be",
    "v4bm",
    "vc1",
    "vc2",
    "vcoe"
  )

  units <- list(
    time = "h",
    dosing = "not applicable (no doses; the model is driven by the LIGHT covariate)",
    concentration = paste(
      "arbitrary normalised units (Table 1 labels the SCN clock constants",
      "nM and the HPA constants uM, but every state starts at 1 and the",
      "outputs are compared on a relative scale)"
    )
  )

  covariateData <- list(
    LIGHT = list(
      description = paste(
        "Light intensity relative to the standard daytime level of the L12/D12",
        "calibration schedule: 1 = lights on, 0 = dark, >1 = brighter light."
      ),
      units = "(ratio)",
      type = "continuous",
      reference_category = NULL,
      source_name = "light",
      notes = paste(
        "Eq. 1: light = 1 for 0 <= ZT < 12 and 0 for 12 <= ZT < 24 under",
        "the standard L12/D12 schedule. Time-varying; supply a record at",
        "every lights-on / lights-off switch (locf). The phase-response-curve",
        "pulse ('nearly 12 times higher than the rhythmic light intensity')",
        "is LIGHT = 12.5 (authors' code: sti = 0.5 against lis = 0.04).",
        "Constant darkness is LIGHT = 0."
      )
    )
  )

  compartmentData <- list(
    per_cry_mrna_core = list(
      analyte = "Per/Cry mRNA, SCN core",
      units = "(unitless)",
      specimen = "tissue",
      verified = TRUE
    ),
    per_cry_core = list(
      analyte = "cytoplasmic PER/CRY protein, SCN core",
      units = "(unitless)",
      specimen = "tissue",
      verified = TRUE
    ),
    nuc_per_cry_core = list(
      analyte = "nuclear PER/CRY protein, SCN core",
      units = "(unitless)",
      specimen = "tissue",
      verified = TRUE
    ),
    bmal1_mrna_core = list(
      analyte = "Bmal1 mRNA, SCN core",
      units = "(unitless)",
      specimen = "tissue",
      verified = TRUE
    ),
    bmal1_core = list(
      analyte = "cytoplasmic BMAL1 protein, SCN core",
      units = "(unitless)",
      specimen = "tissue",
      verified = TRUE
    ),
    nuc_bmal1_core = list(
      analyte = "nuclear BMAL1 protein, SCN core",
      units = "(unitless)",
      specimen = "tissue",
      verified = TRUE
    ),
    clock_bmal1_core = list(
      analyte = "active CLOCK/BMAL1 heterodimer, SCN core",
      units = "(unitless)",
      specimen = "tissue",
      verified = TRUE
    ),
    vip = list(
      analyte = "vasoactive intestinal polypeptide released by the SCN core",
      units = "(unitless)",
      specimen = "tissue",
      verified = TRUE
    ),
    per_cry_mrna_shell = list(
      analyte = "Per/Cry mRNA, SCN shell",
      units = "(unitless)",
      specimen = "tissue",
      verified = TRUE
    ),
    per_cry_shell = list(
      analyte = "cytoplasmic PER/CRY protein, SCN shell",
      units = "(unitless)",
      specimen = "tissue",
      verified = TRUE
    ),
    nuc_per_cry_shell = list(
      analyte = "nuclear PER/CRY protein, SCN shell",
      units = "(unitless)",
      specimen = "tissue",
      verified = TRUE
    ),
    bmal1_mrna_shell = list(
      analyte = "Bmal1 mRNA, SCN shell",
      units = "(unitless)",
      specimen = "tissue",
      verified = TRUE
    ),
    bmal1_shell = list(
      analyte = "cytoplasmic BMAL1 protein, SCN shell",
      units = "(unitless)",
      specimen = "tissue",
      verified = TRUE
    ),
    nuc_bmal1_shell = list(
      analyte = "nuclear BMAL1 protein, SCN shell",
      units = "(unitless)",
      specimen = "tissue",
      verified = TRUE
    ),
    clock_bmal1_shell = list(
      analyte = "active CLOCK/BMAL1 heterodimer, SCN shell",
      units = "(unitless)",
      specimen = "tissue",
      verified = TRUE
    ),
    avp = list(
      analyte = "arginine vasopressin released by the SCN shell",
      units = "(unitless)",
      specimen = "tissue",
      verified = TRUE
    ),
    crh = list(analyte = "corticotropin-releasing hormone", units = "(unitless)", specimen = "tissue", verified = TRUE),
    acth = list(analyte = "adrenocorticotropic hormone", units = "(unitless)", specimen = "plasma", verified = TRUE),
    cort = list(analyte = "corticosterone", units = "(unitless)", specimen = "plasma", verified = TRUE),
    gr_mrna = list(
      analyte = "glucocorticoid receptor mRNA",
      units = "(unitless)",
      specimen = "tissue",
      verified = TRUE
    ),
    gr = list(
      analyte = "free cytosolic glucocorticoid receptor",
      units = "(unitless)",
      specimen = "tissue",
      verified = TRUE
    ),
    cort_gr = list(
      analyte = "cytosolic corticosterone-GR complex (DR)",
      units = "(unitless)",
      specimen = "tissue",
      verified = TRUE
    ),
    cort_gr_nuc = list(
      analyte = "nuclear corticosterone-GR complex (DR(N))",
      units = "(unitless)",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "rodent (nocturnal; no strain stated)",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = paste(
      "Healthy nocturnal rodent physiology under regular (L12/D12) and",
      "perturbed light schedules. No animals were studied; the model is",
      "calibrated to literature phase relations and periods."
    ),
    dose_range = "No drug. Light schedules: L12/D12, constant darkness, 3-h light pulses at 12.5x daytime intensity, 6-h and 12-h jet lag, 8-day transient inversion, 5-day normal / 2-day inverted alternating shift work.",
    notes = paste(
      "A semi-mechanistic systems model. Clock constants come from",
      "Becker-Weimann 2004 (scaled by 1.02 in the core and 1.036 x a",
      "per-equation factor in the shell); HPA constants from Rao and",
      "Androulakis 2019; twelve new light/VIP/AVP constants were",
      "hand-calibrated to four criteria (synchronised periods in constant",
      "darkness, 24 h entrainment under L12/D12, intrinsic shell period",
      "shorter than the core, published phase order). The paper's virtual",
      "population is a Sobol sample of (vl, vc2, vcoe) kept when",
      "corticosterone stays within +/-20% of the nominal profile; it is",
      "reproduced by overriding those three parameters, not by IIV."
    )
  )

  ini({
    # =====================================================================
    # Every value is a fixed constant: Li 2021 took the clock and HPA
    # constants from earlier models and hand-calibrated the twelve new ones
    # (marked '*' in Table 1); no estimation uncertainty is reported. Values
    # are those of the authors' MATLAB code nominal.m (pin3, k, k2, h
    # vectors), which Table 1 prints rounded to two decimals. Time in hours.
    # =====================================================================

    # --- Light input and VIP coupling into the SCN core (Eq. 2, 9).
    light_sensitivity <- fixed(0.25) ; label("Light sensitivity of the SCN core, coupling strength (unitless)")  # Table 1 #8 vl(*) = 0.25; code link(1) = 0.25
    kl <- fixed(50) ; label("Michaelis constant of the light input, relative to daytime LIGHT = 1 (unitless)")  # Table 1 #9 Kl(*) = 50; code K_l = 2 with lis = 0.04 is the same saturation (0.04/2.04 = 1/51)
    vc1 <- fixed(0.1) ; label("VIP coupling strength in the core (unitless)")  # Table 1 #4 vc1(*) = 0.1; code pin3(4)
    cm <- fixed(1) ; label("Hill coefficient of the VIP activation in the core (unitless)")  # Table 1 #5 cm(*) = 1; code pin3(5)
    kvs1 <- fixed(1.5) ; label("VIP synthesis rate (1/h)")  # Table 1 #28 kvs1(*) = 1.5; code pin3(6)
    kdv1 <- fixed(1.5) ; label("VIP degradation rate (1/h)")  # Table 1 #29 kdv1(*) = 1.5; code pin3(7)

    # --- SCN core clock (Eqs. 2-8). Code: Becker-Weimann 2004 constant x f,
    #     f = 1.02; Table 1 prints the product rounded.
    v1bm <- fixed(9.18) ; label("Core maximal rate of Per/Cry transcription (nM/h)")  # Table 1 #1 v1bm = 9.18; code 9 x 1.02
    k1bm <- fixed(1.02) ; label("Core Michaelis constant of Per/Cry transcription (nM)")  # Table 1 #2 k1bm = 1.02; code 1 x 1.02
    k1im <- fixed(0.5712) ; label("Core inhibition constant of Per/Cry transcription (nM)")  # Table 1 #3 k1im = 0.57; code 0.56 x 1.02 = 0.5712
    hill_inhibition_core_per_cry <- fixed(8) ; label("Core Hill coefficient of Per/Cry transcription inhibition (unitless)")  # Table 1 #6 pm = 8; code po = 8
    k1dm <- fixed(0.1224) ; label("Core Per/Cry mRNA degradation rate (1/h)")  # Table 1 #7 k1dm = 0.12; code 0.12 x 1.02 = 0.1224
    k2bm <- fixed(0.306) ; label("Core PER/CRY complex formation rate (1/(nM*h))")  # Table 1 #10 k2bm = 0.31; code 0.3 x 1.02 = 0.306
    n_subunits_core <- fixed(2) ; label("Core number of PER/CRY complex-forming subunits (unitless)")  # Table 1 #11 qm = 2; code qo = 2
    k2dm <- fixed(0.051) ; label("Core cytoplasmic PER/CRY degradation rate (1/h)")  # Table 1 #12 k2dm = 0.05; code 0.05 x 1.02 = 0.051
    k2tm <- fixed(0.2448) ; label("Core PER/CRY nuclear import rate (1/h)")  # Table 1 #13 k2tm = 0.24; code 0.24 x 1.02 = 0.2448
    k3tm <- fixed(0.0204) ; label("Core PER/CRY nuclear export rate (1/h)")  # Table 1 #14 k3tm = 0.02; code 0.02 x 1.02 = 0.0204
    k3dm <- fixed(0.1224) ; label("Core nuclear PER/CRY degradation rate (1/h)")  # Table 1 #15 k3dm = 0.12; code 0.12 x 1.02 = 0.1224
    v4bm <- fixed(3.672) ; label("Core maximal rate of Bmal1 transcription (nM/h)")  # Table 1 #16 v4bm = 3.67; code 3.6 x 1.02 = 3.672
    k4bm <- fixed(2.2032) ; label("Core Michaelis constant of Bmal1 transcription (nM^3)")  # Table 1 #17 k4bm = 2.2; code 2.16 x 1.02 = 2.2032
    rm <- fixed(3) ; label("Core Hill coefficient of Bmal1 transcription activation (unitless)")  # Table 1 #18 rm = 3; code ro = 3
    k4dm <- fixed(0.765) ; label("Core Bmal1 mRNA degradation rate (1/h)")  # Table 1 #19 k4dm = 0.77; code 0.75 x 1.02 = 0.765
    k5bm <- fixed(0.2448) ; label("Core BMAL1 translation rate (1/h)")  # Table 1 #20 k5bm = 0.24; code 0.24 x 1.02 = 0.2448
    k5dm <- fixed(0.0612) ; label("Core cytoplasmic BMAL1 degradation rate (1/h)")  # Table 1 #21 k5dm = 0.06; code 0.06 x 1.02 = 0.0612
    k5tm <- fixed(0.459) ; label("Core BMAL1 nuclear import rate (1/h)")  # Table 1 #22 k5tm = 0.46; code 0.45 x 1.02 = 0.459
    k6tm <- fixed(0.0612) ; label("Core BMAL1 nuclear export rate (1/h)")  # Table 1 #23 k6tm = 0.06; code 0.06 x 1.02 = 0.0612
    k6dm <- fixed(0.1224) ; label("Core nuclear BMAL1 degradation rate (1/h)")  # Table 1 #24 k6dm = 0.12; code 0.12 x 1.02 = 0.1224
    k6pm <- fixed(0.0918) ; label("Core CLOCK/BMAL1 activation rate (1/h)")  # Table 1 #25 k6pm = 0.09; code 0.09 x 1.02 = 0.0918
    k7pm <- fixed(0.00306) ; label("Core CLOCK/BMAL1 deactivation rate (1/h)")  # Table 1 #26 k7pm = 0.003; code 0.003 x 1.02 = 0.00306
    k7dm <- fixed(0.00918) ; label("Core CLOCK/BMAL1 degradation rate (1/h)")  # Table 1 #27 k7dm = 0.01; code 0.009 x 1.02 = 0.00918

    # --- VIP coupling into the SCN shell (Eq. 10).
    vc2 <- fixed(1.0126) ; label("VIP coupling strength in the shell (1/nM^2)")  # Table 1 #33 vc2(*) = 1.01; code link(2) = 1.0126
    ce <- fixed(3.0919) ; label("Hill coefficient of the VIP activation in the shell (unitless)")  # Table 1 #34 ce(*) = 3; code pin3(9) = 3.0919

    # --- SCN shell clock (Eqs. 10-16). Code: Becker-Weimann 2004 constant x
    #     g, g = 1.036, and each right-hand side multiplied by its own time
    #     scale sc1..sc7. Table 1 prints constant x g x sc (about x1.14)
    #     rounded; that fold cannot represent the code because k2te and
    #     k3te appear in Eqs. 11 and 12 with different factors and k1be,
    #     k1ie, k4be sit inside saturable terms. The code form is used.
    v1be <- fixed(9.324) ; label("Shell maximal rate of Per/Cry transcription, before the time scale sc1 (nM/h)")  # code 9 x 1.036 = 9.324; Table 1 #30 v1be = 10.26 = 9.324 x sc1 1.1
    k1be <- fixed(1.036) ; label("Shell Michaelis constant of Per/Cry transcription (nM)")  # code 1 x 1.036; Table 1 #31 k1be = 1.14 (x 1.1 folded)
    k1ie <- fixed(0.58016) ; label("Shell inhibition constant of Per/Cry transcription (nM)")  # code 0.56 x 1.036 = 0.58016; Table 1 #32 k1ie = 0.64 (x 1.1 folded)
    hill_inhibition_shell_per_cry <- fixed(8) ; label("Shell Hill coefficient of Per/Cry transcription inhibition (unitless)")  # code pe = po = 8; Table 1 #35 prints pe = 9 (see vignette)
    k1de <- fixed(0.12432) ; label("Shell Per/Cry mRNA degradation rate, before the time scale sc1 (1/h)")  # code 0.12 x 1.036; Table 1 #36 k1de = 0.14 (x sc1)
    k2be <- fixed(0.3108) ; label("Shell PER/CRY complex formation rate, before the time scale sc2 (1/(nM*h))")  # code 0.3 x 1.036; Table 1 #37 k2be = 0.34 (x sc2)
    n_subunits_shell <- fixed(2) ; label("Shell number of PER/CRY complex-forming subunits (unitless)")  # Table 1 #38 qe = 2; code qo = 2
    k2de <- fixed(0.0518) ; label("Shell cytoplasmic PER/CRY degradation rate, before the time scale sc2 (1/h)")  # code 0.05 x 1.036; Table 1 #39 k2de = 0.06 (x sc2)
    k2te <- fixed(0.24864) ; label("Shell PER/CRY nuclear import rate, before the time scale sc2/sc3 (1/h)")  # code 0.24 x 1.036; Table 1 #40 k2te = 0.27 (x sc2)
    k3te <- fixed(0.02072) ; label("Shell PER/CRY nuclear export rate, before the time scale sc2/sc3 (1/h)")  # code 0.02 x 1.036; Table 1 #41 k3te = 0.02
    k3de <- fixed(0.12432) ; label("Shell nuclear PER/CRY degradation rate, before the time scale sc3 (1/h)")  # code 0.12 x 1.036; Table 1 #42 k3de = 0.13 (x sc3 1.05)
    v4be <- fixed(3.7296) ; label("Shell maximal rate of Bmal1 transcription, before the time scale sc4 (nM/h)")  # code 3.6 x 1.036; Table 1 #43 v4be = 4.1 (x sc4)
    k4be <- fixed(2.23776) ; label("Shell Michaelis constant of Bmal1 transcription (nM^3)")  # code 2.16 x 1.036; Table 1 #44 k4be = 2.46 (x 1.1 folded)
    re <- fixed(3) ; label("Shell Hill coefficient of Bmal1 transcription activation (unitless)")  # Table 1 #45 re = 3; code ro = 3
    k4de <- fixed(0.777) ; label("Shell Bmal1 mRNA degradation rate, before the time scale sc4 (1/h)")  # code 0.75 x 1.036; Table 1 #46 k4de = 0.85 (x sc4)
    k5be <- fixed(0.24864) ; label("Shell BMAL1 translation rate, before the time scale sc5 (1/h)")  # code 0.24 x 1.036; Table 1 #47 k5be = 0.27 (x sc5)
    k5de <- fixed(0.06216) ; label("Shell cytoplasmic BMAL1 degradation rate, before the time scale sc5 (1/h)")  # code 0.06 x 1.036; Table 1 #48 k5de = 0.07 (x sc5)
    k5te <- fixed(0.4662) ; label("Shell BMAL1 nuclear import rate, before the time scale sc5/sc6 (1/h)")  # code 0.45 x 1.036; Table 1 #49 k5te = 0.51 (x sc5)
    k6te <- fixed(0.06216) ; label("Shell BMAL1 nuclear export rate, before the time scale sc5/sc6 (1/h)")  # code 0.06 x 1.036; Table 1 #50 k6te = 0.07 (x sc5)
    k6de <- fixed(0.12432) ; label("Shell nuclear BMAL1 degradation rate, before the time scale sc6 (1/h)")  # code 0.12 x 1.036; Table 1 #51 k6de = 0.14 (x sc6)
    k6pe <- fixed(0.09324) ; label("Shell CLOCK/BMAL1 activation rate, before the time scale sc6/sc7 (1/h)")  # code 0.09 x 1.036; Table 1 #52 k6pe = 0.1 (x sc6)
    k7pe <- fixed(0.003108) ; label("Shell CLOCK/BMAL1 deactivation rate, before the time scale sc6/sc7 (1/h)")  # code 0.003 x 1.036; Table 1 #53 k7pe = 0.003
    k7de <- fixed(0.009324) ; label("Shell CLOCK/BMAL1 degradation rate, before the time scale sc7 (1/h)")  # code 0.009 x 1.036; Table 1 #54 k7de = 0.01 (x sc7)
    sc1 <- fixed(1.1) ; label("Time scale of the shell Per/Cry mRNA equation (unitless)")  # code pin3(10) = 1.1 (not printed in the paper)
    sc2 <- fixed(1.1) ; label("Time scale of the shell PER/CRY equation (unitless)")  # code pin3(11) = 1.1 (not printed in the paper)
    sc3 <- fixed(1.05) ; label("Time scale of the shell nuclear PER/CRY equation (unitless)")  # code pin3(12) = 1.05 (not printed in the paper)
    sc4 <- fixed(1.1) ; label("Time scale of the shell Bmal1 mRNA equation (unitless)")  # code pin3(13) = 1.1 (not printed in the paper)
    sc5 <- fixed(1.1) ; label("Time scale of the shell BMAL1 equation (unitless)")  # code pin3(14) = 1.1 (not printed in the paper)
    sc6 <- fixed(1.1) ; label("Time scale of the shell nuclear BMAL1 equation (unitless)")  # code pin3(15) = 1.1 (not printed in the paper)
    sc7 <- fixed(1.1) ; label("Time scale of the shell CLOCK/BMAL1 equation (unitless)")  # code pin3(16) = 1.1 (not printed in the paper)

    # --- AVP release by the shell and its coupling into the HPA axis
    #     (Eqs. 17-18).
    kvs2 <- fixed(1) ; label("AVP synthesis rate (1/h)")  # Table 1 #55 kvs2(*) = 1; code 'z(10) - AVP'
    kdv2 <- fixed(1) ; label("AVP degradation rate (1/h)")  # Table 1 #56 kdv2(*) = 1; code 'z(10) - AVP'
    vcoe <- fixed(0.85) ; label("AVP coupling strength of the HPA axis (unitless)")  # Table 1 #61 vcoe(*) = 0.85; code link(3) = 0.85
    hill_avp <- fixed(3) ; label("Hill coefficient of the AVP activation of CRH degradation (unitless)")  # Table 1 #62 s(*) = 3; code AVP.^3

    # --- HPA axis (Eqs. 18-20), Rao and Androulakis 2019 constants.
    ksyn_crh <- fixed(0.381925841634067) ; label("Zero-order CRH synthesis rate (uM/h)")  # Table 1 #57 kp1 = 0.38; code k(1)
    kinh_crh <- fixed(6.53671910362268) ; label("Hypothalamic negative-feedback constant of nuclear CORT-GR on CRH synthesis (uM)")  # Table 1 #58 Kp1 = 6.54; code k2(1)
    vmax_crh <- fixed(0.349160115657042) ; label("Maximal CRH degradation rate (uM/h)")  # Table 1 #59 Vd1 = 0.35; code k(3)
    km_crh <- fixed(4.3875119800207) ; label("Michaelis-Menten constant of CRH degradation (uM)")  # Table 1 #60 Kd1 = 4.39; code k(4)
    ksyn_acth <- fixed(0.456119328338128) ; label("First-order ACTH synthesis rate from CRH (1/h)")  # Table 1 #63 kp2 = 0.46; code k(5)
    kinh_acth <- fixed(1.62794580266537) ; label("Pituitary negative-feedback constant of nuclear CORT-GR on ACTH synthesis (uM)")  # Table 1 #64 Kp2 = 1.63; code k2(2)
    vmax_acth <- fixed(1.00149445116453) ; label("Maximal ACTH degradation rate (uM/h)")  # Table 1 #65 Vd2 = 1; code k(6)
    km_acth <- fixed(0.848751479345601) ; label("Michaelis-Menten constant of ACTH degradation (uM)")  # Table 1 #66 Kd2 = 0.85; code k(7)
    ksyn_cort <- fixed(0.72812286397091) ; label("Feed-forward adrenal sensitivity: CORT synthesis per ACTH (1/h)")  # Table 1 #67 kp3 = 0.73; code k2(3)
    vmax_cort <- fixed(0.724499581144526) ; label("Maximal CORT degradation rate (uM/h)")  # Table 1 #68 Vd3 = 0.72; code k(9)
    km_cort <- fixed(0.180743285128964) ; label("Michaelis-Menten constant of CORT degradation (uM)")  # Table 1 #69 Kd3 = 0.18; code k(10)

    # --- Glucocorticoid-receptor dynamics (Eqs. 21-24; Ramakrishnan 2002
    #     fifth-generation receptor model).
    ksyn_grm <- fixed(2.9) ; label("Zero-order GR mRNA synthesis rate (fmol/g/h)")  # Table 1 #70 ksyn,GRm = 2.9; code h(11)
    ic50_grm <- fixed(26.2) ; label("Nuclear CORT-GR concentration halving GR mRNA synthesis (not stated)")  # not in Table 1; code h(12) = 26.2
    kdeg_grm <- fixed(0.112403101) ; label("GR mRNA degradation rate (1/h)")  # Table 1 #76 kdeg,GRm = 0.11; code h(13)
    ksyn_gr <- fixed(1.19876124) ; label("GR protein synthesis rate per GR mRNA (1/h)")  # Table 1 #71 ksyn,GR = 1.2; code h(14)
    f_receptor_recycled <- fixed(0.49) ; label("Fraction of nuclear CORT-GR recycled to free cytosolic GR (unitless)")  # Table 1 #72 rf = 0.49; code h(15)
    k_nuclear_recycling <- fixed(0.57) ; label("Nuclear CORT-GR turnover (recycling) rate (1/h)")  # Table 1 #73 kre = 0.57; code h(16)
    kon <- fixed(0.00329) ; label("Second-order CORT-GR binding rate constant (L/nmol/h)")  # code h(17) = 0.00329; Table 1 #74 prints 0.03 (see vignette)
    kdeg_gr <- fixed(0.0572) ; label("Free GR degradation rate (1/h)")  # Table 1 #75 kdeg,GR = 0.06; code h(18)
    k_nuclear_translocation <- fixed(0.63) ; label("CORT-GR nuclear translocation rate (1/h)")  # Table 1 #77 kT = 0.63; code h(19)
  })

  model({
    # Light input (Eq. 1 and the saturable photoreceptor term of Eq. 2).
    light_drive <- light_sensitivity * LIGHT / (LIGHT + kl)

    # SCN core clock (Eqs. 2-8) and VIP release (Eq. 9).
    d/dt(per_cry_mrna_core) <- v1bm * (clock_bmal1_core + vc1 * vip^cm) /
      (k1bm * (1 + (nuc_per_cry_core / k1im)^hill_inhibition_core_per_cry) + clock_bmal1_core + vc1 * vip^cm) -
      k1dm * per_cry_mrna_core + light_drive
    d/dt(per_cry_core) <- k2bm * per_cry_mrna_core^n_subunits_core - k2dm * per_cry_core -
      k2tm * per_cry_core + k3tm * nuc_per_cry_core
    d/dt(nuc_per_cry_core) <- k2tm * per_cry_core - k3tm * nuc_per_cry_core - k3dm * nuc_per_cry_core
    d/dt(bmal1_mrna_core) <- v4bm * nuc_per_cry_core^rm / (k4bm + nuc_per_cry_core^rm) - k4dm * bmal1_mrna_core
    d/dt(bmal1_core) <- k5bm * bmal1_mrna_core - k5dm * bmal1_core - k5tm * bmal1_core + k6tm * nuc_bmal1_core
    d/dt(nuc_bmal1_core) <- k5tm * bmal1_core - k6tm * nuc_bmal1_core - k6dm * nuc_bmal1_core +
      k7pm * clock_bmal1_core - k6pm * nuc_bmal1_core
    d/dt(clock_bmal1_core) <- k6pm * nuc_bmal1_core - k7pm * clock_bmal1_core - k7dm * clock_bmal1_core
    d/dt(vip) <- kvs1 * per_cry_core - kdv1 * vip

    # SCN shell clock (Eqs. 10-16, each right-hand side times its code time
    # scale sc1..sc7) and AVP release (Eq. 17).
    d/dt(per_cry_mrna_shell) <- sc1 * (v1be * (clock_bmal1_shell + vc2 * vip^ce) /
      (k1be * (1 + (nuc_per_cry_shell / k1ie)^hill_inhibition_shell_per_cry) + clock_bmal1_shell + vc2 * vip^ce) -
      k1de * per_cry_mrna_shell)
    d/dt(per_cry_shell) <- sc2 * (k2be * per_cry_mrna_shell^n_subunits_shell - k2de * per_cry_shell -
      k2te * per_cry_shell + k3te * nuc_per_cry_shell)
    d/dt(nuc_per_cry_shell) <- sc3 * (k2te * per_cry_shell - k3te * nuc_per_cry_shell - k3de * nuc_per_cry_shell)
    d/dt(bmal1_mrna_shell) <- sc4 * (v4be * nuc_per_cry_shell^re / (k4be + nuc_per_cry_shell^re) -
      k4de * bmal1_mrna_shell)
    d/dt(bmal1_shell) <- sc5 * (k5be * bmal1_mrna_shell - k5de * bmal1_shell - k5te * bmal1_shell +
      k6te * nuc_bmal1_shell)
    d/dt(nuc_bmal1_shell) <- sc6 * (k5te * bmal1_shell - k6te * nuc_bmal1_shell - k6de * nuc_bmal1_shell +
      k7pe * clock_bmal1_shell - k6pe * nuc_bmal1_shell)
    d/dt(clock_bmal1_shell) <- sc7 * (k6pe * nuc_bmal1_shell - k7pe * clock_bmal1_shell - k7de * clock_bmal1_shell)
    d/dt(avp) <- kvs2 * per_cry_shell - kdv2 * avp

    # HPA axis (Eqs. 18-20): AVP raises CRH degradation; nuclear CORT-GR
    # inhibits CRH and ACTH synthesis.
    avp_effect <- 1 + vcoe * avp^hill_avp / (1 + avp^hill_avp)
    d/dt(crh) <- ksyn_crh * kinh_crh / (kinh_crh + cort_gr_nuc) -
      vmax_crh * crh / (km_crh + crh) * avp_effect
    d/dt(acth) <- ksyn_acth * kinh_acth * crh / (kinh_acth + cort_gr_nuc) - vmax_acth * acth / (km_acth + acth)
    d/dt(cort) <- ksyn_cort * acth - vmax_cort * cort / (km_cort + cort)

    # Glucocorticoid receptor (Eqs. 21-24). Nuclear CORT-GR is lost at kre,
    # of which the fraction rf returns to free GR (authors' code; Eq. 24
    # prints the loss as rf * kre, see the vignette).
    d/dt(gr_mrna) <- ksyn_grm * (1 - cort_gr_nuc / (ic50_grm + cort_gr_nuc)) - kdeg_grm * gr_mrna
    d/dt(gr) <- ksyn_gr * gr_mrna + f_receptor_recycled * k_nuclear_recycling * cort_gr_nuc - kon * cort * gr - kdeg_gr * gr
    d/dt(cort_gr) <- kon * cort * gr - k_nuclear_translocation * cort_gr
    d/dt(cort_gr_nuc) <- k_nuclear_translocation * cort_gr - k_nuclear_recycling * cort_gr_nuc

    # Initial conditions: every state starts at 1 (code B = ones(1, 23)).
    # This is an arbitrary start, not the limit cycle; the published
    # simulations discard the first 1200-2400 h.
    per_cry_mrna_core(0) <- 1
    per_cry_core(0) <- 1
    nuc_per_cry_core(0) <- 1
    bmal1_mrna_core(0) <- 1
    bmal1_core(0) <- 1
    nuc_bmal1_core(0) <- 1
    clock_bmal1_core(0) <- 1
    vip(0) <- 1
    per_cry_mrna_shell(0) <- 1
    per_cry_shell(0) <- 1
    nuc_per_cry_shell(0) <- 1
    bmal1_mrna_shell(0) <- 1
    bmal1_shell(0) <- 1
    nuc_bmal1_shell(0) <- 1
    clock_bmal1_shell(0) <- 1
    avp(0) <- 1
    crh(0) <- 1
    acth(0) <- 1
    cort(0) <- 1
    gr_mrna(0) <- 1
    gr(0) <- 1
    cort_gr(0) <- 1
    cort_gr_nuc(0) <- 1
  })
}
