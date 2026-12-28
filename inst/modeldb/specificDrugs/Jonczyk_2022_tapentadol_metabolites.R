Jonczyk_2022_tapentadol_metabolites <- function() {
  description <- "Joint parent-metabolite population PK model for tapentadol, tapentadol-O-glucuronide, and tapentadol-O-sulfate after oral solution or intravenous administration in 158 children from birth (including preterm neonates) to <18 years with acute pain (Jonczyk 2022, Supplement Table S2, Run 52). Four-compartment structure: oral depot with lag time and first-order absorption, one-compartment systemic tapentadol central compartment, and one-compartment central compartments for tapentadol-O-glucuronide (FMG fixed at 0.55) and tapentadol-O-sulfate (FMS fixed at 0.15). Both first-pass extraction of oral doses (1 - F) and systemic tapentadol clearance form the two conjugates with 1:1 molar stoichiometry (converted to ng/mL using molecular weights 221.34, 397.46, and 301.40 g/mol). Theoretical allometric exponents fixed at 0.75 (CL, CLG, CLS) and 1 (V, VG, VS) at 70 kg; hyperbolic PMA maturation on parent CL (Hill fixed at 1), sigmoidal PMA maturation on metabolite clearances (PMA50M, HillM), and exponential PNA decay on oral bioavailability (KAGE-F fixed to 0.117 /week from the parent-only model). Correlated log-normal IIV on tapentadol CL and V, plus IIV on Ka, CLG, and CLS; separate proportional residual errors per analyte. Companion Jonczyk_2022_tapentadol provides the parent-only updated model (Table S1)."
  reference <- paste(
    "Jonczyk R, Beuter C, Bulawa B, Buller S, Eibl C, Elling C, Gautrois M,",
    "Rengelshausen J, Schmidt C, Thommes G, Khalil F.",
    "Multiple Dose Pharmacokinetics of Tapentadol Oral Solution for the Treatment",
    "of Moderate to Severe Acute Pain in Children Aged 2 to <7 Years.",
    "J Pain Res. 2022;15:3103-3114.",
    "doi:10.2147/JPR.S364902.",
    "Metabolic fractions from Terlinden et al. (2010) Methods Find Exp Clin Pharmacol",
    "32(1):31-38; parent PK structure updated from Khalil et al. (2020) J Pain Res",
    "13:3107-3123; see modellib('Jonczyk_2022_tapentadol').",
    sep = " "
  )
  vignette <- "Jonczyk_2022_tapentadol"

  paper_specific_parameters <- c(
    "ltm50_cl",
    "ltm50_cl_metab"
  )

  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL"
  )
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(analyte = "tapentadol", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tapentadol", units = "mg", specimen = "serum", verified = TRUE),
    central_gluc = list(analyte = "tapentadol-O-glucuronide", units = "mg", specimen = "serum", verified = TRUE),
    central_sulf = list(analyte = "tapentadol-O-sulfate", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric size scaling (WT/70)^0.75 on CL, CLG, and CLS and (WT/70)^1 on V, VG, and VS,",
        "reference weight 70 kg (Jonczyk 2022 Results and Supplement Table S2)."
      ),
      source_name = "WT (Supplement Table S2)"
    ),
    PAGE = list(
      description = "Postmenstrual age (gestational age at birth plus postnatal age)",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "WEEKS, not the register-default months: drives both tapentadol CL maturation",
        "PMA / (PMA + PMA50) and shared metabolite CL maturation",
        "PMA^HillM / (PMA^HillM + PMA50M^HillM) with PMA, PMA50, and PMA50M in weeks",
        "(Supplement Table S2 'PMA50 (wks)', 'PMA50M'). GA = 40 weeks for term children;",
        "PAGE = 40 + PNA_months * 30.4375 / 7."
      ),
      source_name = "PMA (Supplement Table S2)"
    ),
    PNA = list(
      description = "Postnatal age (chronological time since birth)",
      units = "months",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives exponential decay of oral bioavailability F = Fadult * (1 + exp(-KAGE-F * PNA))",
        "with KAGE-F fixed to 0.117 /week from Table S1 (Supplement Table S2; Khalil 2020 eq 3).",
        "Canonical PNA is in months and converted in model() with PNA_weeks = PNA * 30.4375 / 7.",
        "Only affects oral doses (depot)."
      ),
      source_name = "PNA (Khalil 2020 eq 3, cited as ref 15)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 158L,
    n_studies = 5L,
    n_observations = "Pooled pediatric serum samples of tapentadol, tapentadol-O-glucuronide, and tapentadol-O-sulfate across 5 trials (44 usable blood samples from 10 children in Jonczyk 2022 plus 4 prior pediatric trials)",
    age_range = "Birth (including preterm neonates, GA >=24 weeks) to <18 years in pooled dataset; multiple-dose trial enrolled 10 children aged 2 to <7 years (mean 3.8 +/- 1.8 years; Jonczyk 2022 Table 1)",
    weight_range = "1.6-80 kg in pooled dataset; multiple-dose trial mean 16.6 +/- 5.9 kg (Jonczyk 2022 Table 1)",
    sex_female_pct = 43.7,
    disease_state = "Moderate to severe acute pain (postsurgical or procedural) requiring a strong opioid analgesic",
    dose_range = "Single-dose PO 0.5-1.0 mg/kg and IV 0.3-0.4 mg/kg across 4 prior trials plus multiple-dose oral solution 1.25 mg/kg every 4 h for up to 72 h (Jonczyk 2022 Methods and Results)",
    regions = "Multinational (four prior trials) plus Poland (multiple-dose trial, EudraCT 2019-000205-77)",
    notes = paste(
      "Joint parent-metabolite extension of the updated tapentadol popPK model (Supplement Table S2,",
      "Run 52; Figure S2 shows four compartments CMT 1-4 fitted on a molar nM scale). Pooled",
      "5-trial pediatric cohort (n=158; 69/158 = 43.7% female). NONMEM 7.4 FOCE-I with PsN 3.6.2.",
      "Outputs are reported in ng/mL (matching main text Tables 2-3 and Figure 2) via exact molar",
      "stoichiometry (MW tapentadol 221.34, O-glucuronide 397.46, O-sulfate 301.40 g/mol)."
    )
  )

  ini({
    # ========================================================================
    # Parent tapentadol structural parameters (Supplement Table S2, Run 52).
    # Re-estimated jointly with metabolite data; CL and V are systemic at
    # 70 kg and full maturation.
    # ========================================================================
    lcl <- log(115); label("Tapentadol clearance CL at 70 kg, full maturation (L/h)") # Supplement Table S2: CL = 115 L/h (RSE 7.8%; bootstrap 93.14-139.35)
    lvc <- log(456); label("Tapentadol volume of distribution V at 70 kg (L)") # Supplement Table S2: V = 456 L (RSE 6.8%; bootstrap 378.86-529.21)
    lka <- log(1.61); label("Tapentadol oral absorption rate constant Ka (1/h)") # Supplement Table S2: Ka = 1.61 h-1 (RSE 17.6%; bootstrap 1.23-2.18)
    lfdepot <- log(0.409); label("Tapentadol oral bioavailability at full maturation, Fadult (fraction)") # Supplement Table S2: F = 0.409 (RSE 6.3%; bootstrap 0.34-0.47)
    ltlag <- log(0.246); label("Tapentadol absorption lag time TLAG (h)") # Supplement Table S2: TLAG = 0.246 h (RSE 0.8%; bootstrap 0.24-0.28)

    # ---- Parent maturation and bioavailability decay ------------------------
    ltm50_cl <- log(62.9); label("Postmenstrual age at 50% tapentadol CL maturation, PMA50 (week)") # Supplement Table S2: PMA50 = 62.9 wks (RSE 21.6%; bootstrap 40.59-93.81)
    hill_mat <- fixed(1); label("Hill exponent of tapentadol CL maturation function (unitless)") # Supplement Table S2: HILL exponent = 1 FIXED
    cov_pna_fdepot <- fixed(0.117); label("Rate constant of postnatal-age decay of oral bioavailability, KAGE-F, taken from parent model (1/week)") # Supplement Table S2: KAGE-F = 0.117 wks^-1 FIXED (from Table S1)

    # ---- Shared allometric exponents (fixed to theoretical values) ----------
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on parent and metabolite clearances (unitless)") # Supplement Table S2: Exponent WT on CL = 0.75 FIXED
    cov_wt_vc <- fixed(1); label("Allometric exponent of body weight on parent and metabolite volumes (unitless)") # Supplement Table S2: Exponent WT on V = 1 FIXED

    # ========================================================================
    # Tapentadol-O-glucuronide parameters (Supplement Table S2, Run 52).
    # ========================================================================
    fm_gluc <- fixed(0.55); label("Fraction of tapentadol metabolized to O-glucuronide, FMG, literature value (fraction)") # Supplement Table S2: FMG = 0.55 FIXED; main text cites Terlinden 2010 (ref 7)
    lcl_gluc <- log(10.5); label("Tapentadol-O-glucuronide clearance CLG at 70 kg, full maturation (L/h)") # Supplement Table S2: CLG = 10.5 L/h (RSE 2.5%; bootstrap 9.97-10.88)
    lvc_gluc <- log(28.1); label("Tapentadol-O-glucuronide volume of distribution VG at 70 kg (L)") # Supplement Table S2: VG = 28.1 L (RSE 5.9%; bootstrap 24.34-31.75)

    # ========================================================================
    # Tapentadol-O-sulfate parameters (Supplement Table S2, Run 52).
    # ========================================================================
    fm_sulf <- fixed(0.15); label("Fraction of tapentadol metabolized to O-sulfate, FMS, literature value (fraction)") # Supplement Table S2: FMS = 0.15 FIXED; main text cites Terlinden 2010 (ref 7)
    lcl_sulf <- log(30.9); label("Tapentadol-O-sulfate clearance CLS at 70 kg, full maturation (L/h)") # Supplement Table S2: CLS = 30.9 L/h (RSE 9.7%; bootstrap 26.07-37.53)
    lvc_sulf <- log(16.8); label("Tapentadol-O-sulfate volume of distribution VS at 70 kg (L)") # Supplement Table S2: VS = 16.8 L (RSE 27.7%; bootstrap 8.14-24.56)

    # ---- Shared metabolite clearance maturation -----------------------------
    ltm50_cl_metab <- log(41.4); label("Postmenstrual age at 50% metabolite CL maturation, PMA50M (week)") # Supplement Table S2: PMA50M = 41.4 wks (RSE 4.2%; bootstrap 37.22-44.36)
    hill_mat_metab <- 5.43; label("Hill exponent of metabolite CL maturation function, HillM (unitless)") # Supplement Table S2: HillM = 5.43 (RSE 21.9%; bootstrap 3.36-9.09)

    # ========================================================================
    # IIV (Supplement Table S2): variances (omega^2) and CL-V covariance.
    # CL-V correlation = 0.109 / sqrt(0.0984 * 0.165) = 0.855.
    # ========================================================================
    etalcl + etalvc ~ c(
      0.0984, # Supplement Table S2: IIV CL (omega^2) = 0.0984 (RSE 24.9%, shrinkage 13.6%)
      0.109, 0.165 # Supplement Table S2: Cov CL-V = 0.109 (RSE 27.2%); IIV V (omega^2) = 0.165 (RSE 24.2%, shrinkage 14.5%)
    )
    etalka ~ 1.55 # Supplement Table S2: IIV Ka (omega^2) = 1.55 (RSE 20.4%, shrinkage 22.1%)
    etalcl_gluc ~ 0.0192 # Supplement Table S2: IIV CLG (omega^2) = 0.0192 (RSE 34.7%, shrinkage 39%)
    etalcl_sulf ~ 0.155 # Supplement Table S2: IIV CLS (omega^2) = 0.155 (RSE 33%, shrinkage 44.4%)

    # ========================================================================
    # Residual error (Supplement Table S2): proportional only for each analyte.
    # Reported as % CV (34.9%, 38.4%, 36.3%); scale-invariant between nM and ng/mL.
    # ========================================================================
    propSd <- 0.349; label("Proportional residual error SD for tapentadol (fraction)") # Supplement Table S2: Proportional error - tapentadol (sigma) = 34.9 %CV (RSE 14.6%, shrinkage 14.8%)
    propSd_gluc <- 0.384; label("Proportional residual error SD for tapentadol-O-glucuronide (fraction)") # Supplement Table S2: Proportional error - tapentadol-O-glucuronide (sigma) = 38.4 %CV (RSE 9.5%, shrinkage 8.3%)
    propSd_sulf <- 0.363; label("Proportional residual error SD for tapentadol-O-sulfate (fraction)") # Supplement Table S2: Proportional error - tapentadol-O-sulfate (sigma) = 36.3 %CV (RSE 26.7%, shrinkage 16%)
  })

  model({
    # 1. Derived covariate terms and molecular weights (g/mol, IUPAC/PubChem)
    pna_wk <- PNA * 30.4375 / 7
    mw_tap <- 221.34
    mw_gluc <- 397.46
    mw_sulf <- 301.40

    tm50_cl <- exp(ltm50_cl)
    mat_cl <- PAGE^hill_mat / (PAGE^hill_mat + tm50_cl^hill_mat)

    tm50_cl_metab <- exp(ltm50_cl_metab)
    mat_cl_metab <- PAGE^hill_mat_metab / (PAGE^hill_mat_metab + tm50_cl_metab^hill_mat_metab)

    # 2. Individual PK parameters
    cl <- exp(lcl + etalcl) * mat_cl * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag)
    # Oral bioavailability decays exponentially from 2 * Fadult at birth (bounded < 1; 2*0.409 = 0.818)
    fdepot <- exp(lfdepot) * (1 + exp(-cov_pna_fdepot * pna_wk))

    cl_gluc <- exp(lcl_gluc + etalcl_gluc) * mat_cl_metab * (WT / 70)^cov_wt_cl
    vc_gluc <- exp(lvc_gluc) * (WT / 70)^cov_wt_vc

    cl_sulf <- exp(lcl_sulf + etalcl_sulf) * mat_cl_metab * (WT / 70)^cov_wt_cl
    vc_sulf <- exp(lvc_sulf) * (WT / 70)^cov_wt_vc

    # 3. Micro-constants
    kel <- cl / vc
    kel_gluc <- cl_gluc / vc_gluc
    kel_sulf <- cl_sulf / vc_sulf

    # 4. ODE system (four compartments matching Supplement Figure S2 CMT 1-4;
    #    states hold mg of each analyte with 1:1 molar formation stoichiometry).
    #    Oral dose leaves depot at rate ka*depot: fraction fdepot reaches
    #    systemic tapentadol (central), while first-pass extraction (1 - fdepot)
    #    forms O-glucuronide (fm_gluc) and O-sulfate (fm_sulf). Systemic
    #    elimination of tapentadol (IV or oral) likewise forms O-glucuronide
    #    (fm_gluc) and O-sulfate (fm_sulf); remaining 1 - fm_gluc - fm_sulf = 0.30
    #    is other clearance pathways.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- fdepot * ka * depot - kel * central
    d/dt(central_gluc) <- ((1 - fdepot) * fm_gluc * ka * depot + fm_gluc * kel * central) *
      (mw_gluc / mw_tap) - kel_gluc * central_gluc
    d/dt(central_sulf) <- ((1 - fdepot) * fm_sulf * ka * depot + fm_sulf * kel * central) *
      (mw_sulf / mw_tap) - kel_sulf * central_sulf

    # 5. Absorption lag time (oral depot only; fdepot split is explicit in ODEs)
    alag(depot) <- tlag

    # 6. Observations (mg/L * 1000 = ng/mL) and residual error
    Cc <- central / vc * 1000
    Cc_gluc <- central_gluc / vc_gluc * 1000
    Cc_sulf <- central_sulf / vc_sulf * 1000

    Cc ~ prop(propSd)
    Cc_gluc ~ prop(propSd_gluc)
    Cc_sulf ~ prop(propSd_sulf)
  })
}
