Mukashyaka_2021_rc1001_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). Semi-mechanistic PK/PD model of the cell-penetrating",
    "peptide-conjugated phosphorodiamidate morpholino oligomer (PPMO) RC-1001",
    "in wild-type (C57BL/6J) and mdx (C57BL/10ScSn-Dmd^mdx/J) mice. Plasma PK:",
    "linear two-compartment IV bolus model (fitted to WT mice at 10, 40 and",
    "80 mg/kg) linked via a one-way first-order plasma-to-muscle distribution",
    "rate constant (kpt, without mass loss from central) to a two-compartment",
    "skeletal muscle tissue PK model (quadriceps central Ct and peripheral",
    "biophase C1). Muscle PD (biceps): C1 stimulates synthesis of exon-23",
    "skipped DMD mRNA via a sigmoidal Hill indirect-response (IDR-3) model,",
    "and skipped mRNA elevation above baseline linearly stimulates dystrophin",
    "protein synthesis via a second IDR-3 model. Sequential naive-pooled",
    "Monolix SAEM fit (plasma PK fixed during muscle PK/PD estimation); no IIV",
    "estimated and residual-error magnitudes were not reported (all residual",
    "SDs fixed to 0). Per-mouse volumes (Vc, Vt in mL) take doses in mg per",
    "mouse (a 20 g mouse, amt = dose_mg_kg * 0.020, reproduces the Fig. 4a",
    "muscle Ct curves); C1 is encoded as muscle_periph / vt (see vignette)."
  )
  reference <- paste(
    "Mukashyaka MC, Wu CL, Ha K, Zhang J, Wood J, Foley S, Mastis B, Jungels N,",
    "Sun H, Shadid M, Harriman S, Hadcock JR. Pharmacokinetic/Pharmacodynamic",
    "Modeling of a Cell-Penetrating Peptide Phosphorodiamidate Morpholino",
    "Oligomer in mdx Mice. Pharm Res. 2021;38(10):1731-1745.",
    "doi:10.1007/s11095-021-03118-5."
  )
  vignette <- "Mukashyaka_2021_rc1001_mouse"
  paper_specific_parameters <- c("lk_muscle_muscle_periph", "lk_muscle_periph_muscle", "lsstim_dystrophin")

  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "ng/mL (Cc); ng/g (Ct); copies/30 ng RNA (sk_mrna); %WT (dystrophin)"
  )

  covariateData <- list()

  # Paper-mechanistic states for the skeletal muscle peripheral (nuclear)
  # biophase compartment (A1 in Eq. 6), exon-23 skipped DMD mRNA transcript
  # (sk.mRNA in Eq. 8), and skeletal muscle dystrophin protein (Dys in Eq. 11).
  paper_specific_compartments <- c(
    "muscle_periph",
    "sk_mrna",
    "dystrophin"
  )

  # Residual-error SD names for the paper-specific multi-token output `sk_mrna`
  # and tissue-concentration output `Ct`.
  paper_specific_residual_sds <- c(
    "propSd_Ct",
    "addSd_sk_mrna",
    "propSd_sk_mrna",
    "propSd_dystrophin"
  )

  compartmentData <- list(
    central = list(
      analyte = "RC-1001",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "RC-1001",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    muscle = list(
      analyte = "RC-1001",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    muscle_periph = list(
      analyte = "RC-1001",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    sk_mrna = list(
      analyte = "exon-23 skipped DMD mRNA transcript",
      units = "copies/30 ng RNA",
      specimen = "tissue",
      verified = TRUE
    ),
    dystrophin = list(
      analyte = "dystrophin protein",
      units = "%WT",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (male C57BL/6J WT and C57BL/10ScSn-Dmd^mdx/J mdx)",
    n_subjects = NA_integer_,
    n_studies = 3,
    age_range = "6-8 weeks at randomization",
    weight_range = "Not reported in source (20 g back-solved from Fig. 4a muscle Ct predictions)",
    sex_female_pct = 0,
    disease_state = "Duchenne muscular dystrophy model (mdx mice) for longitudinal tissue PK/PD; wild-type (C57BL/6J) mice for single-dose plasma PK and dystrophin positive controls",
    dose_range = "Plasma PK: 10, 40, 80 mg/kg single IV bolus (WT). Muscle PK/PD: 0, 40, 80 mg/kg single IV bolus or repeated IV bolus every 4 weeks for 6 doses over 20 weeks (mdx)",
    regions = "United States (Sarepta Therapeutics, Inc.)",
    notes = paste(
      "Destructive terminal sampling (one datapoint per animal); total mouse",
      "count is not printed directly. Implied by design (Materials and Methods):",
      "plasma PK single-dose study = 3 doses x 7 timepoints (5 min, 30 min, 2, 4,",
      "8, 12, 24 h) x n = 3 WT mice = 63 mice; single-dose longitudinal PK/PD",
      "study = 7 timepoints (1, 2, 5, 7, 10, 14, 28 days) x (2 RC-1001 doses x",
      "n = 6 mdx + n = 3 vehicle mdx + n = 3 vehicle WT) = 126 mice; repeated-dose",
      "longitudinal PK/PD study = 6 timepoints (28, 56, 84, 112, 140, 168 days)",
      "x (2 RC-1001 doses x n = 6 mdx + n = 3 saline mdx + n = 3 saline WT) =",
      "108 mice (297 mice total; 219 RC-1001-treated). Muscle drug concentration",
      "was assayed in quadriceps (LLOQ 60-100 ng/g; BQL cutoff 60 ng/g in",
      "Monolix); skipped mRNA and dystrophin were assayed in biceps."
    )
  )

  ini({
    # -------------------------------------------------------------------------
    # Plasma PK -- Table 2 (Plasma PK section), Eqs. 1-3.
    # Estimated on WT mouse single-dose IV data (10, 40, 80 mg/kg) and held
    # fixed during sequential muscle PK/PD estimation (Table 2 footnote a:
    # rate constants converted from 1/h to 1/day).
    # -------------------------------------------------------------------------
    lvc  <- log(5.8)    ; label("Central plasma volume of distribution Vc (mL)")                                    # Table 2, Vc = 5.8 mL (RSE 62.8%)
    lkel <- log(102.72) ; label("Plasma central elimination rate constant kel (1/day)")                             # Table 2, kel = 102.72 1/day (RSE 23%, footnote a)
    lk12 <- log(21.53)  ; label("Central-to-peripheral plasma distribution rate constant k12 (1/day)")              # Table 2, k12 = 21.53 1/day (RSE 39.1%, footnote a)
    lk21 <- log(30.24)  ; label("Peripheral-to-central plasma distribution rate constant k21 (1/day)")              # Table 2, k21 = 30.24 1/day (RSE 22.4%, footnote a)

    # -------------------------------------------------------------------------
    # Muscle PK -- Table 2 (Muscle PK/PD section), Eqs. 4-7.
    # Tissue density assumed 1 g/mL so mg/mL * 1e6 = ng/g.
    # -------------------------------------------------------------------------
    lk_central_muscle        <- log(0.023) ; label("One-way plasma-to-muscle central distribution rate constant kpt (1/day)")    # Table 2, kpt = 0.023 1/day (RSE 11.7%)
    lk_muscle_muscle_periph        <- log(0.37)  ; label("Muscle central-to-peripheral distribution rate constant kt1 (1/day)")        # Table 2, kt1 = 0.37 1/day (RSE 3.91%)
    lk_muscle_periph_muscle        <- log(0.26)  ; label("Muscle peripheral-to-central distribution rate constant kt2 (1/day)")        # Table 2, kt2 = 0.26 1/day (RSE 3.95%)
    lkel_muscle <- log(0.13)  ; label("First-order elimination rate constant from muscle central k (1/day)")        # Table 2, k = 0.13 1/day (RSE 6.79%)
    lv_muscle_central         <- log(0.21)  ; label("Muscle central apparent volume of distribution Vt (mL)")                     # Table 2, Vt = 0.21 mL (RSE 16.2%)

    # -------------------------------------------------------------------------
    # Muscle PD: exon-23 skipped DMD mRNA -- Table 2, Eqs. 8-10.
    # Note: Table 2 prints SC50 units as '(ng)' and Dys0 units as '(%WT/day)';
    # text, Fig. 4a/c, and Fig. 4S confirm concentration units are ng/g and
    # dystrophin units are %WT.
    # -------------------------------------------------------------------------
    lec50         <- log(795.28)     ; label("Muscle peripheral RC-1001 concentration for 50% of Smax SC50 (ng/g)") # Table 2, SC50 = 795.28 (RSE 10.6%; Table 2 prints ng, tissue units are ng/g)
    lsmax         <- log(1.41e4)     ; label("Maximum stimulation of skipped mRNA synthesis Smax (unitless)")       # Table 2, Smax = 1.41E+04 (RSE 16.7%)
    lkout_sk_mrna <- log(3.17)       ; label("First-order degradation rate constant of skipped mRNA kout_S (1/day)") # Table 2, kout,S = 3.17 1/day (RSE 3.21%)
    lrbase_sk_mrna <- fixed(log(1.3)) ; label("Baseline skipped mRNA per 30 ng total RNA sk.mRNA0 (copies)")        # Table 2, sk.mRNA0 = 1.3 copy#/30 ng RNA (Fix; mean of vehicle-treated mdx mice)
    hill          <- 1.16            ; label("Hill coefficient for skipped mRNA stimulation gamma_S (unitless)")    # Table 2, gamma_S = 1.16 (RSE 1.58%)

    # -------------------------------------------------------------------------
    # Muscle PD: dystrophin protein -- Table 2, Eqs. 11-13.
    # -------------------------------------------------------------------------
    lrbase_dystrophin <- fixed(log(0.10)) ; label("Baseline dystrophin protein relative to wild-type Dys0 (%)")     # Table 2, Dys0 = 0.10 %WT (Fix; estimated in early development, fixed in final model)
    lsstim_dystrophin <- log(0.093)       ; label("Linear slope of skipped mRNA stimulation of dystrophin per 30 ng RNA SDys (1/copy)") # Table 2, SDys = 0.093 (RSE 7.79%)
    lkout_dystrophin  <- log(0.044)       ; label("First-order degradation rate constant of dystrophin kout_Dys (1/day)") # Table 2, kout,Dys = 0.044 1/day (RSE 11.8%)

    # -------------------------------------------------------------------------
    # Residual error -- Data Analysis section specifies proportional error on
    # plasma PK, muscle PK, and dystrophin, and combined constant + proportional
    # error on skipped mRNA, but no numerical error estimates are reported.
    # All residual SDs are held at zero; naive-pooled analysis estimated no IIV.
    # -------------------------------------------------------------------------
    propSd            <- fixed(0) ; label("Proportional residual error on plasma RC-1001; not reported (fraction)")          # Data Analysis: proportional error; magnitude not reported
    propSd_Ct         <- fixed(0) ; label("Proportional residual error on muscle RC-1001; not reported (fraction)")          # Data Analysis: proportional error; magnitude not reported
    addSd_sk_mrna     <- fixed(0) ; label("Additive residual error on skipped mRNA per 30 ng RNA; not reported (copies)")    # Data Analysis: combined constant + proportional; magnitude not reported
    propSd_sk_mrna    <- fixed(0) ; label("Proportional residual error on skipped mRNA; not reported (fraction)")            # Data Analysis: combined constant + proportional; magnitude not reported
    propSd_dystrophin <- fixed(0) ; label("Proportional residual error on dystrophin; not reported (fraction)")              # Data Analysis: proportional error; magnitude not reported
  })

  model({
    # 1. Structural parameters (no IIV in naive-pooled analysis)
    vc  <- exp(lvc)
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)

    k_central_muscle        <- exp(lk_central_muscle)
    k_muscle_muscle_periph        <- exp(lk_muscle_muscle_periph)
    k_muscle_periph_muscle        <- exp(lk_muscle_periph_muscle)
    kel_muscle <- exp(lkel_muscle)
    vt         <- exp(lv_muscle_central)

    ec50         <- exp(lec50)
    smax         <- exp(lsmax)
    kout_sk_mrna <- exp(lkout_sk_mrna)
    rbase_sk_mrna <- exp(lrbase_sk_mrna)

    rbase_dystrophin <- exp(lrbase_dystrophin)
    sstim_dystrophin <- exp(lsstim_dystrophin)
    kout_dystrophin  <- exp(lkout_dystrophin)

    # 2. Zero-order synthesis rates at baseline steady state (Eqs. 10 and 13)
    kin_sk_mrna    <- rbase_sk_mrna * kout_sk_mrna
    kin_dystrophin <- rbase_dystrophin * kout_dystrophin

    # 3. Concentrations (amounts in mg, volumes in mL; * 1e6 converts mg/mL -> ng/mL or ng/g)
    # Note on C1: Eq. 7 prints C1 = A1 * kt1 / (kt2 * Vt), which over-predicts
    # the authors' fitted Fig. 4b/c PD lines by up to 40%. Encoding C1 = A1 / Vt
    # (peripheral tissue volume equal to Vt) reproduces Fig. 4b/c within ~10%
    # (see vignette Assumptions and deviations).
    Cc <- central / vc * 1e6
    Ct <- muscle / vt * 1e6
    C1 <- muscle_periph / vt * 1e6
    c1_pos <- max(C1, 0)

    # 4. ODE system (Eqs. 1, 3, 4, 6, 8, 11)
    # Plasma two-compartment PK (Eqs. 1, 3; no kpt mass loss in Eq. 1)
    d/dt(central)     <- k21 * peripheral1 - (kel + k12) * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Skeletal muscle two-compartment PK (Eqs. 4, 6)
    d/dt(muscle)        <- k_central_muscle * central + k_muscle_periph_muscle * muscle_periph - (k_muscle_muscle_periph + kel_muscle) * muscle
    d/dt(muscle_periph) <- k_muscle_muscle_periph * muscle - k_muscle_periph_muscle * muscle_periph

    # Exon-23 skipped DMD mRNA IDR-3 (Eq. 8)
    d/dt(sk_mrna) <- kin_sk_mrna * (1 + smax * c1_pos^hill / (ec50^hill + c1_pos^hill)) -
      kout_sk_mrna * sk_mrna

    # Dystrophin protein linear IDR-3 (Eq. 11)
    d/dt(dystrophin) <- kin_dystrophin * (1 + sstim_dystrophin * (sk_mrna - rbase_sk_mrna)) -
      kout_dystrophin * dystrophin

    # 5. Initial conditions (Eqs. 9 and 12; PK states default to 0)
    sk_mrna(0)    <- rbase_sk_mrna
    dystrophin(0) <- rbase_dystrophin

    # 6. Observations and residual error
    Cc         ~ prop(propSd)
    Ct         ~ prop(propSd_Ct)
    sk_mrna    ~ add(addSd_sk_mrna) + prop(propSd_sk_mrna)
    dystrophin ~ prop(propSd_dystrophin)
  })
}
