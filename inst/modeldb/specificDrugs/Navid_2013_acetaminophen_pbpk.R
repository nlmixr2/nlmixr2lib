Navid_2013_acetaminophen_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, 16-ODE, QSP hepatotoxicity).",
    "Acetaminophen (APAP, paracetamol) disposition and glutathione",
    "(GSH)/NAPQI hepatotoxicity in the adult human. A 14-compartment",
    "perfusion-limited whole-body PBPK (12 tissues plus arterial and venous",
    "blood; gut and spleen drain into the liver; lung sits between venous and",
    "arterial blood) carries APAP. The liver clears APAP by three parallel",
    "Michaelis-Menten routes (glucuronidation, sulfation, and CYP oxidation to",
    "the reactive intermediate NAPQI); the kidney clears it by first-order",
    "extraction. NAPQI stays in the liver and is detoxified by a bimolecular",
    "reaction with hepatic GSH, which regenerates toward its normal pool.",
    "Deterministic: the paper reports no between-subject variability and no",
    "residual error. Lifestyle/physiology scenarios (chronic APAP use, alcohol,",
    "fasting) are applied through metabolic- and GSH-multiplier parameters that",
    "default to 1 (a healthy, well-fed subject). The normal hepatic GSH",
    "concentration is not reported by the paper and is back-solved from the",
    "stated calibration that a single 15 g dose depletes GSH by ~70%; see the",
    "vignette Errata and the author query.",
    sep = " "
  )
  reference <- paste(
    "Navid A, Ng DM, Stewart BJ, Wong SE, Lightstone FC. Quantitative In Silico",
    "analysis of transient metabolism of acetaminophen and associated causes of",
    "hepatotoxicity in humans. In Silico Pharmacol. 2013 Oct 15;1:14.",
    "doi:10.1186/2193-9616-1-14. PMCID: PMC4750864.",
    "Physiological parameters Table 1; kinetic parameters Table 2; model",
    "equations Eq1-Eq10.",
    sep = " "
  )
  vignette <- "Navid_2013_acetaminophen_pbpk"
  paper_specific_parameters <- c(
    "cov_kidney",
    "f_oral",
    "kconjugation_napqi_gsh",
    "f_gsh",
    "c_gsh0",
    "sf_vmax_glucuronidation",
    "sf_vmax_sulfation",
    "co_ox",
    "fgsh_scale",
    "gsh_baseline_scale"
  )

  units <- list(
    time = "min",
    dosing = "mmol (oral dose into gut with F = 0.79; iv dose into venous blood)",
    concentration = "mmol/L"
  )

  # APAP enters as dose events. Oral (ingestion) goes into the `gut`
  # compartment with bioavailability 0.79 (Ameer 1983); intravenous goes into
  # `venous` blood. Both are instantaneous inputs (Eq2 Dirac delta).
  dosing <- c(
    "gut", # oral ingestion (Fig 3, Figs 4-7), F = f_oral
    "venous" # intravenous bolus (Fig 2)
  )

  # What each ODE state holds. The 14 PBPK states hold the AMOUNT of APAP
  # (mmol) in each tissue or blood pool; `napqi` and `gsh` hold the amount
  # (mmol) of the reactive metabolite and of reduced glutathione in the liver.
  compartmentData <- list(
    adipose = list(analyte = "Acetaminophen", units = "mmol", specimen = "tissue", verified = TRUE),
    bone = list(analyte = "Acetaminophen", units = "mmol", specimen = "tissue", verified = TRUE),
    brain = list(analyte = "Acetaminophen", units = "mmol", specimen = "tissue", verified = TRUE),
    gut = list(analyte = "Acetaminophen", units = "mmol", specimen = "tissue", verified = TRUE),
    heart = list(analyte = "Acetaminophen", units = "mmol", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "Acetaminophen", units = "mmol", specimen = "tissue", verified = TRUE),
    liver = list(analyte = "Acetaminophen", units = "mmol", specimen = "tissue", verified = TRUE),
    lung = list(analyte = "Acetaminophen", units = "mmol", specimen = "tissue", verified = TRUE),
    muscle = list(analyte = "Acetaminophen", units = "mmol", specimen = "tissue", verified = TRUE),
    other = list(analyte = "Acetaminophen", units = "mmol", specimen = "tissue", verified = TRUE),
    skin = list(analyte = "Acetaminophen", units = "mmol", specimen = "tissue", verified = TRUE),
    spleen = list(analyte = "Acetaminophen", units = "mmol", specimen = "tissue", verified = TRUE),
    arterial = list(analyte = "Acetaminophen", units = "mmol", specimen = "whole blood", verified = TRUE),
    venous = list(analyte = "Acetaminophen", units = "mmol", specimen = "whole blood", verified = TRUE),
    napqi = list(
      analyte = "N-acetyl-p-benzoquinone imine (NAPQI), reactive oxidation product",
      units = "mmol",
      specimen = "tissue",
      verified = TRUE
    ),
    gsh = list(analyte = "Reduced glutathione (GSH), hepatic", units = "mmol", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    age_range = "adult",
    weight_median = "70 kg (reference adult)",
    disease_state = "healthy adult; in silico scenarios for chronic APAP use, alcohol consumption, and fasting/malnutrition",
    notes = paste(
      "NOT a population fit -- a deterministic whole-body PBPK/QSP. System",
      "parameters (tissue volumes, blood flows) are the reference adult values",
      "of Luttringer et al. 2003 (Table 1); tissue:plasma partition",
      "coefficients were computed with the Poulin and Theil method and the",
      "blood:plasma ratio was set to 1. Metabolic kinetics are from Reith et",
      "al. 2009 (glucuronidation, sulfation) and Mitchell et al. 1973",
      "(oxidation Vmax). Validation is against published clinical plasma-APAP",
      "data (Fig 2 single 1 g iv; Fig 3 chronic 1 g/6 h oral) and GSH-depletion",
      "simulations (Figs 4-7). The normal hepatic GSH concentration (c_gsh0) is",
      "the one required value the paper does not report and is back-solved from",
      "its calibration target (single 15 g dose -> ~70% GSH depletion, Fig 4);",
      "see Errata.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Reference adult physiology -- Table 1 (Luttringer et al. 2003).
    # Volumes (ml) and blood flows (ml/min) as printed; converted to L and
    # L/min in model(). Partition coefficients are tissue:plasma for APAP
    # (Poulin and Theil method); the blood:plasma ratio bp = 1.
    # =====================================================================
    bw <- fixed(70)
    label("Body weight (kg)") # Normal APAP metabolism: 'The average person was assumed to weigh 70 kg'
    bpr <- fixed(1)
    label("Blood:plasma ratio for APAP (unitless)") # Normal APAP metabolism: 'The BP value for APAP was set to one (Poulin and Theil, 2002a)'

    v_adipose <- fixed(8372)
    label("Adipose volume (mL)") # Table 1, Adipose
    v_bone <- fixed(5992)
    label("Bone volume (mL)") # Table 1, Bone
    v_brain <- fixed(1400)
    label("Brain volume (mL)") # Table 1, Brain
    v_gut <- fixed(1197)
    label("Gut volume (mL)") # Table 1, Gut
    v_heart <- fixed(329)
    label("Heart volume (mL)") # Table 1, Heart
    v_kidney <- fixed(308)
    label("Kidney volume (mL)") # Table 1, Kidney
    v_liver <- fixed(1799)
    label("Liver volume (mL)") # Table 1, Liver
    v_lung <- fixed(532)
    label("Lung volume (mL)") # Table 1, Lung
    v_muscle <- fixed(28000)
    label("Muscle volume (mL)") # Table 1, Muscle
    v_other <- fixed(13895)
    label("Rest-of-body volume (mL)") # Table 1, Rest of body
    v_skin <- fixed(2597)
    label("Skin volume (mL)") # Table 1, Skin
    v_spleen <- fixed(182)
    label("Spleen volume (mL)") # Table 1, Spleen
    v_art <- fixed(1799)
    label("Arterial blood volume (mL)") # Table 1, Blood -Arterial
    v_ven <- fixed(3598)
    label("Venous blood volume (mL)") # Table 1, Blood -Venous

    q_adipose <- fixed(325)
    label("Adipose blood flow (mL/min)") # Table 1, Adipose
    q_bone <- fixed(325)
    label("Bone blood flow (mL/min)") # Table 1, Bone
    q_brain <- fixed(780)
    label("Brain blood flow (mL/min)") # Table 1, Brain
    q_gut <- fixed(1105)
    label("Gut blood flow (mL/min)") # Table 1, Gut
    q_heart <- fixed(260)
    label("Heart blood flow (mL/min)") # Table 1, Heart
    q_kidney <- fixed(1235)
    label("Kidney blood flow (mL/min)") # Table 1, Kidney
    q_liver <- fixed(1625)
    label("Total liver blood flow, hepatic artery plus gut plus spleen inflow (mL/min)") # Table 1, Liver (total hepatic outflow; hepatic-artery inflow = q_liver - q_gut - q_spleen = 390)
    q_cardiac_output <- fixed(6500)
    label("Cardiac output / lung blood flow (mL/min)") # Table 1, Lung (= sum of arterial outflows = sum of venous inflows)
    q_muscle <- fixed(1105)
    label("Muscle blood flow (mL/min)") # Table 1, Muscle
    q_other <- fixed(520)
    label("Rest-of-body blood flow (mL/min)") # Table 1, Rest of body
    q_skin <- fixed(325)
    label("Skin blood flow (mL/min)") # Table 1, Skin
    q_spleen <- fixed(130)
    label("Spleen blood flow (mL/min)") # Table 1, Spleen

    kp_adipose <- fixed(0.312)
    label("Adipose:plasma partition coefficient (unitless)") # Table 1, Adipose
    kp_bone <- fixed(0.682)
    label("Bone:plasma partition coefficient (unitless)") # Table 1, Bone
    kp_brain <- fixed(1.05)
    label("Brain:plasma partition coefficient (unitless)") # Table 1, Brain
    kp_gut <- fixed(0.92)
    label("Gut:plasma partition coefficient (unitless)") # Table 1, Gut
    kp_heart <- fixed(0.852)
    label("Heart:plasma partition coefficient (unitless)") # Table 1, Heart
    kp_kidney <- fixed(0.906)
    label("Kidney:plasma partition coefficient (unitless)") # Table 1, Kidney
    kp_liver <- fixed(0.93)
    label("Liver:plasma partition coefficient (unitless)") # Table 1, Liver
    kp_lung <- fixed(0.87)
    label("Lung:plasma partition coefficient (unitless)") # Table 1, Lung
    kp_muscle <- fixed(0.88)
    label("Muscle:plasma partition coefficient (unitless)") # Table 1, Muscle
    kp_other <- fixed(1)
    label("Rest-of-body:plasma partition coefficient (unitless)") # Table 1, Rest of body
    kp_skin <- fixed(0.853)
    label("Skin:plasma partition coefficient (unitless)") # Table 1, Skin
    kp_spleen <- fixed(0.915)
    label("Spleen:plasma partition coefficient (unitless)") # Table 1, Spleen

    # =====================================================================
    # Metabolic and elimination kinetics -- Table 2.
    # Vmax reported per kg body weight per hour; converted to mmol/min in
    # model(). Km in mmol/L. Three parallel hepatic Michaelis-Menten routes.
    # =====================================================================
    vmax_glu_hrkg <- fixed(0.97)
    label("Glucuronidation Vmax (mmol/h/kg)") # Table 2, Vmax glucuronidation (Reith et al. 2009)
    km_glu <- fixed(6.89)
    label("Glucuronidation Km (mmol/L)") # Table 2, Km glucuronidation (Reith et al. 2009)
    vmax_sulf_hrkg <- fixed(0.011)
    label("Sulfation Vmax (mmol/h/kg)") # Table 2, Vmax sulfation (Reith et al. 2009)
    km_sulf <- fixed(0.097)
    label("Sulfation Km (mmol/L)") # Table 2, Km sulfation (Reith et al. 2009)
    vmax_ox_hrkg <- fixed(0.035)
    label("CYP oxidation (NAPQI formation) Vmax (mmol/h/kg)") # Table 2, Vmax CYP (Mitchell et al. 1973)
    km_ox <- fixed(0.28)
    label("CYP oxidation (NAPQI formation) Km (mmol/L)") # Table 2, Km CYP (Reith et al. 2009)
    cov_kidney <- fixed(0.02)
    label("Renal extraction fraction of APAP (unitless)") # Table 2, E_APAP^kidney (Larson 2007); Eq4 non-enzymatic export
    f_oral <- fixed(0.79)
    label("Oral bioavailability of APAP (unitless)") # Normal APAP metabolism: 'bioavailability of APAP after consuming pills is about 79% (Ameer et al., 1983)'

    # =====================================================================
    # NAPQI / GSH hepatotoxicity -- Eq6, Table 2.
    # =====================================================================
    kconjugation_napqi_gsh <- fixed(1.92e6)
    label("NAPQI-GSH bimolecular rate constant (mL/mmol/min)") # Table 2, kII (Coles et al. 1988); converted to L/(mmol min) in model()
    f_gsh <- fixed(0.0026)
    label("Hepatic GSH regeneration rate constant (1/min)") # Table 2, F_GSH^liver (Rumack 2002); Eq6 regeneration toward normal pool
    # Normal hepatic GSH concentration. NOT reported by Navid 2013 (every GSH
    # figure is Normalized[GSH]); back-solved by the maintainers from the
    # paper's stated calibration -- with f_gsh fixed at 0.0026/min, a single
    # 15 g oral dose depletes GSH by ~70% (Fig 4 blue curve bottoms at
    # normalized 0.30). Operator decision 2026-12-25 (back-solve from the
    # printed calibration, do not borrow an external value); see Errata and
    # author_queries/Navid_2013_acetaminophen_pbpk.yaml.
    c_gsh0 <- fixed(5.04)
    label("Normal hepatic GSH concentration (mmol/L)") # back-solved from the Fig 4 15 g -> 70% depletion calibration (not reported; see Errata): with f_gsh fixed, a single 15 g oral dose gives a normalized GSH nadir of 0.30

    # =====================================================================
    # Scenario multipliers. Default 1 = healthy, well-fed subject (normal
    # metabolism). Set per simulation (or supply as time-varying covariate
    # columns to reproduce the published linear ramps, Eq7-Eq10) to model
    # chronic APAP use, alcohol consumption, or fasting. See Errata for the
    # scenario values and the ramp forms.
    # =====================================================================
    sf_vmax_glucuronidation <- fixed(1)
    label("Glucuronidation Vmax multiplier (unitless)") # Eq7 Cog: chronic use 1.5 (1 g/6 h) or 2.25 (2 g/6 h); fasting 0.6; default 1
    sf_vmax_sulfation <- fixed(1)
    label("Sulfation Vmax multiplier (unitless)") # Eq8 Cos: chronic use 0.5 (1 g/6 h) or 0.3 (2 g/6 h); fasting 0.7; default 1
    co_ox <- fixed(1)
    label("CYP oxidation Vmax multiplier (unitless)") # Eq9 Co_EtOH-CYP: alcohol 2.14; fasting 1.5; default 1
    fgsh_scale <- fixed(1)
    label("Hepatic GSH regeneration-rate multiplier (unitless)") # Eq10 Co_EtOH-GSH: alcohol 0.5; fasting 0.75; default 1
    gsh_baseline_scale <- fixed(1)
    label("Hepatic GSH baseline/initial-pool multiplier (unitless)") # alcohol 0.5 (baseline halved); fasting 0.75 (reduced 25%); default 1
  })

  model({
    # =====================================================================
    # Scaling. Volumes ml -> L, flows ml/min -> L/min; hepatic-artery flow is
    # the balance of total liver flow after the portal (gut + spleen) inflow.
    # =====================================================================
    vl_adipose <- v_adipose / 1000
    vl_bone <- v_bone / 1000
    vl_brain <- v_brain / 1000
    vl_gut <- v_gut / 1000
    vl_heart <- v_heart / 1000
    vl_kidney <- v_kidney / 1000
    vl_liver <- v_liver / 1000
    vl_lung <- v_lung / 1000
    vl_muscle <- v_muscle / 1000
    vl_other <- v_other / 1000
    vl_skin <- v_skin / 1000
    vl_spleen <- v_spleen / 1000
    vl_art <- v_art / 1000
    vl_ven <- v_ven / 1000

    ql_adipose <- q_adipose / 1000
    ql_bone <- q_bone / 1000
    ql_brain <- q_brain / 1000
    ql_gut <- q_gut / 1000
    ql_heart <- q_heart / 1000
    ql_kidney <- q_kidney / 1000
    ql_liver <- q_liver / 1000
    ql_co <- q_cardiac_output / 1000
    ql_muscle <- q_muscle / 1000
    ql_other <- q_other / 1000
    ql_skin <- q_skin / 1000
    ql_spleen <- q_spleen / 1000
    ql_ha <- ql_liver - ql_gut - ql_spleen

    # Metabolic capacities: mmol/(hr kg) * kg / 60 -> mmol/min, with scenario
    # multipliers. kII: ml/(mmol min) -> L/(mmol min).
    vmax_glu <- vmax_glu_hrkg * bw / 60 * sf_vmax_glucuronidation
    vmax_sulf <- vmax_sulf_hrkg * bw / 60 * sf_vmax_sulfation
    vmax_ox <- vmax_ox_hrkg * bw / 60 * co_ox
    kii_l <- kconjugation_napqi_gsh / 1000

    # =====================================================================
    # Concentrations (mmol/L). Tissue venous-outflow concentration is the
    # tissue concentration divided by (Kp / BP) (Eq1 well-stirred outflow).
    # =====================================================================
    c_art <- arterial / vl_art
    c_ven <- venous / vl_ven
    c_liver <- liver / vl_liver

    co_adipose <- adipose / vl_adipose / (kp_adipose / bpr)
    co_bone <- bone / vl_bone / (kp_bone / bpr)
    co_brain <- brain / vl_brain / (kp_brain / bpr)
    co_gut <- gut / vl_gut / (kp_gut / bpr)
    co_heart <- heart / vl_heart / (kp_heart / bpr)
    co_kidney <- kidney / vl_kidney / (kp_kidney / bpr)
    co_liver <- liver / vl_liver / (kp_liver / bpr)
    co_lung <- lung / vl_lung / (kp_lung / bpr)
    co_muscle <- muscle / vl_muscle / (kp_muscle / bpr)
    co_other <- other / vl_other / (kp_other / bpr)
    co_skin <- skin / vl_skin / (kp_skin / bpr)
    co_spleen <- spleen / vl_spleen / (kp_spleen / bpr)

    # =====================================================================
    # Hepatic metabolic fluxes (mmol/min), Eq5. Oxidation forms NAPQI.
    # =====================================================================
    flux_glu <- vmax_glu * c_liver / (km_glu + c_liver)
    flux_sulf <- vmax_sulf * c_liver / (km_sulf + c_liver)
    flux_ox <- vmax_ox * c_liver / (km_ox + c_liver)

    # =====================================================================
    # Whole-body PBPK ODEs (amounts, mmol), Eq1.
    # Non-eliminating tissues fed by arterial blood, draining to venous.
    # =====================================================================
    d/dt(adipose) <- ql_adipose * (c_art - co_adipose)
    d/dt(bone) <- ql_bone * (c_art - co_bone)
    d/dt(brain) <- ql_brain * (c_art - co_brain)
    d/dt(heart) <- ql_heart * (c_art - co_heart)
    d/dt(muscle) <- ql_muscle * (c_art - co_muscle)
    d/dt(other) <- ql_other * (c_art - co_other)
    d/dt(skin) <- ql_skin * (c_art - co_skin)
    # Kidney: arterial-fed, draining to venous, with first-order renal
    # extraction of a fraction cov_kidney of the arterial inflow (Eq4).
    d/dt(kidney) <- ql_kidney * c_art * (1 - cov_kidney) - ql_kidney * co_kidney
    # Gut and spleen are arterial-fed but drain into the liver (portal).
    d/dt(gut) <- ql_gut * (c_art - co_gut)
    d/dt(spleen) <- ql_spleen * (c_art - co_spleen)
    # Liver: hepatic artery + portal (gut, spleen) inflow, venous outflow, and
    # the three metabolic routes.
    d/dt(liver) <- ql_ha * c_art + ql_gut * co_gut + ql_spleen * co_spleen -
      ql_liver * co_liver - flux_glu - flux_sulf - flux_ox
    # Lung: fed by the whole venous return, draining to arterial.
    d/dt(lung) <- ql_co * c_ven - ql_co * co_lung
    # Arterial blood: filled by lung outflow, distributed at cardiac output.
    d/dt(arterial) <- ql_co * co_lung - ql_co * c_art
    # Venous blood: collects every venous-draining tissue, drains to lung.
    d/dt(venous) <- ql_adipose * co_adipose + ql_bone * co_bone +
      ql_brain * co_brain + ql_heart * co_heart + ql_kidney * co_kidney +
      ql_muscle * co_muscle + ql_other * co_other + ql_skin * co_skin +
      ql_liver * co_liver - ql_co * c_ven

    # =====================================================================
    # Hepatic NAPQI and GSH (amounts, mmol), Eq6. NAPQI is produced by
    # oxidation, does not leave the liver, and is consumed 1:1 by GSH; GSH
    # regenerates toward its (scenario-scaled) normal pool.
    # =====================================================================
    napqi_consumption <- kii_l * gsh * napqi / vl_liver
    d/dt(napqi) <- flux_ox - napqi_consumption
    d/dt(gsh) <- f_gsh * fgsh_scale * (c_gsh0 * vl_liver * gsh_baseline_scale - gsh) -
      napqi_consumption
    gsh(0) <- c_gsh0 * v_liver / 1000 * gsh_baseline_scale

    # =====================================================================
    # Bioavailability: oral doses into `gut` carry F = f_oral.
    # =====================================================================
    f(gut) <- f_oral

    # =====================================================================
    # Observations. Plasma APAP is the venous blood concentration (BP = 1).
    # GSH is reported normalized to the NORMAL (unscaled) hepatic pool, the
    # quantity plotted in Figs 4-7.
    # =====================================================================
    Cc <- c_ven
    Cc_mg_l <- c_ven * 151.163
    c_liver_apap <- c_liver
    c_napqi <- napqi / vl_liver
    gsh_norm <- gsh / (c_gsh0 * vl_liver)
    # Deterministic mechanistic model: Navid 2013 reports no IIV and no
    # residual-error model.
  })
}
