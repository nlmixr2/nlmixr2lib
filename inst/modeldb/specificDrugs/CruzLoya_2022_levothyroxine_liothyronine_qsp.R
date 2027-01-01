CruzLoya_2022_levothyroxine_liothyronine_qsp <- function() {
  description <- paste(
    "QSP. Personalized mechanistic model of human thyroid hormone regulation",
    "dynamics (p-THYROSIM) for levothyroxine (LT4) monotherapy and LT4 +",
    "liothyronine (LT3) combination replacement therapy in hypothyroid adults",
    "across sex and BMI (Cruz-Loya 2022). Nineteen ODEs track T4 and T3 in",
    "plasma, fast-exchanging (liver/kidney), and slow-exchanging (muscle/skin)",
    "compartments, plasma TSH, lumped brain/pituitary T3 and its lag state,",
    "six-stage TSH thyroidal secretion delay states, and oral pill and gut",
    "absorption compartments for LT4 and LT3. Extends THYROSIM with",
    "height-, weight-, and sex-dependent plasma and TSH distribution volumes,",
    "sex-stratified allometric scaling of fast-tissue T3 clearance, and",
    "saturating Hill functions for TSH secretion and circadian amplitude.",
    "Residual thyroid function (RTF) is controlled via dial_t4_sec and",
    "dial_t3_sec (1 = euthyroid, 0 = athyreotic/thyroidectomized). Oral",
    "doses (ug) enter t4_pill or t3_pill; IV doses/infusions (ug) enter",
    "t4_plasma or t3_plasma (use dur rather than rate for IV infusions so",
    "bioavailability scaling converts ug to umol). Deterministic QSP model:",
    "no IIV and no residual error (Table 1 %CVs are inverse-Hessian parameter",
    "estimation uncertainties). Time in h; outputs T4 (ug/L), T3 (ug/L),",
    "and TSH (mU/L).",
    sep = " "
  )
  reference <- paste(
    "Cruz-Loya M, Chu BB, Jonklaas J, Schneider DF, DiStefano J III (2022).",
    "Optimized Replacement T4 and T4+T3 Dosing in Male and Female Hypothyroid",
    "Patients With Different BMIs Using a Personalized Mechanistic Model of",
    "Thyroid Hormone Regulation Dynamics. Front Endocrinol (Lausanne)",
    "13:888429. doi:10.3389/fendo.2022.888429. PMID 35909562, PMCID",
    "PMC9330449. Full 19-ODE p-THYROSIM equations and inherited THYROSIM",
    "constants from the authors' open-source Julia implementation Thyrosim.jl",
    "(https://github.com/biona001/Thyrosim.jl, src/thyrosim_odes.jl).",
    sep = " "
  )
  vignette <- "CruzLoya_2022_levothyroxine_liothyronine_qsp"

  paper_specific_parameters <- c(
    "k_secretion_t4",
    "k_t3_fast_elim",
    "k3_brain",
    "k_circ",
    "k_sr_tsh",
    "bmi_m_ref",
    "bmi_f_ref",
    "coef_blood_volume",
    "pow_blood_volume",
    "dial_t4_sec",
    "dial_t4_exc",
    "dial_t3_sec",
    "dial_t3_exc",
    "k_t4_fast_pl",
    "k_t4_slow_pl",
    "k_t4_pl_slow",
    "k_t4_pl_fast",
    "t4_bind_a",
    "t4_bind_b",
    "t4_bind_c",
    "t4_bind_d",
    "k_t4_absorb",
    "k_t4_fast_elim",
    "k_secretion_t3",
    "k_t3_fast_pl",
    "k_t3_slow_pl",
    "k_t3_pl_slow",
    "k_t3_pl_fast",
    "t3_bind_a",
    "t3_bind_b",
    "t3_bind_c",
    "t3_bind_d",
    "k_t3_absorb",
    "phase_circadian_tsh",
    "k_deg_tsh_hypo",
    "k50_tsh",
    "t4p_eu",
    "t3p_eu",
    "k_deg_t3_brain",
    "k_lag_hypo",
    "k_t4_dissolve",
    "k_t4_excrete",
    "k_t3_dissolve",
    "k_t3_excrete",
    "ic_t4_plasma",
    "ic_t4_fast",
    "ic_t4_slow",
    "ic_t3_plasma",
    "ic_t3_fast",
    "ic_t3_slow",
    "ic_tsh_plasma",
    "ic_t3_brain",
    "ic_t3_brain_lag",
    "ic_tsh_delay1",
    "ic_tsh_delay2",
    "ic_tsh_delay3",
    "ic_tsh_delay4",
    "ic_tsh_delay5",
    "ic_tsh_delay6"
  )

  units <- list(
    time = "h",
    dosing = "ug",
    concentration = "ug/L"
  )

  paper_specific_compartments <- c(
    "t4_plasma",
    "t4_fast",
    "t4_slow",
    "t3_plasma",
    "t3_fast",
    "t3_slow",
    "tsh_plasma",
    "t3_brain",
    "t3_brain_lag",
    "t4_pill",
    "t4_gut",
    "t3_pill",
    "t3_gut",
    "tsh_delay1",
    "tsh_delay2",
    "tsh_delay3",
    "tsh_delay4",
    "tsh_delay5",
    "tsh_delay6"
  )

  dosing <- c("t4_pill", "t3_pill", "t4_plasma", "t3_plasma")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Used in the blood/plasma volume submodel (Equations 1-5) and in",
        "sex-stratified allometric scaling of fast-tissue T3 clearance k05",
        "(Equation 7, exponent 0.75) relative to sex-specific reference weights",
        "BW_M,ref = bmi_m_ref * h_m_ref^2 (67.68 kg) and BW_F,ref = bmi_f_ref",
        "* h_f_ref^2 (64.09 kg).",
        sep = " "
      ),
      source_name = "BW"
    ),
    HT = list(
      description = "Body height at baseline",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Converted internally to meters via h_m <- HT / 100 to match",
        "Cruz-Loya 2022 Equations 3-5, which take height H in meters for the",
        "sex-specific ideal body weight polynomial (Equation 4).",
        sep = " "
      ),
      source_name = "H"
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Paper encodes sex as M/F (and Thyrosim.jl uses sex = true for male,",
        "false for female). Inside model(), sex_male <- 1 - SEXF selects male",
        "hematocrit (0.45 vs 0.40 female), male ideal weight polynomial",
        "(Equation 4), male reference BMI/height, and male T3 clearance",
        "multiplier c_m (Equation 7), preserving all published parameter",
        "values verbatim without sign inversion.",
        sep = " "
      ),
      source_name = "sex"
    )
  )

  compartmentData <- list(
    t4_plasma = list(
      analyte = "levothyroxine (T4)",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    ),
    t4_fast = list(
      analyte = "levothyroxine (T4)",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    t4_slow = list(
      analyte = "levothyroxine (T4)",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    t3_plasma = list(
      analyte = "liothyronine (T3)",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    ),
    t3_fast = list(
      analyte = "liothyronine (T3)",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    t3_slow = list(
      analyte = "liothyronine (T3)",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    tsh_plasma = list(
      analyte = "thyroid-stimulating hormone (TSH)",
      units = "mU/5.6 (internal THYROSIM TSH units)",
      specimen = "plasma",
      verified = TRUE
    ),
    t3_brain = list(
      analyte = "liothyronine (T3)",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    t3_brain_lag = list(
      analyte = "liothyronine (T3)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    t4_pill = list(
      analyte = "levothyroxine (T4)",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    t4_gut = list(
      analyte = "levothyroxine (T4)",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    t3_pill = list(
      analyte = "liothyronine (T3)",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    t3_gut = list(
      analyte = "liothyronine (T3)",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    tsh_delay1 = list(
      analyte = "thyroid-stimulating hormone (TSH)",
      units = "mU/5.6 (internal THYROSIM TSH units)",
      specimen = "not applicable",
      verified = TRUE
    ),
    tsh_delay2 = list(
      analyte = "thyroid-stimulating hormone (TSH)",
      units = "mU/5.6 (internal THYROSIM TSH units)",
      specimen = "not applicable",
      verified = TRUE
    ),
    tsh_delay3 = list(
      analyte = "thyroid-stimulating hormone (TSH)",
      units = "mU/5.6 (internal THYROSIM TSH units)",
      specimen = "not applicable",
      verified = TRUE
    ),
    tsh_delay4 = list(
      analyte = "thyroid-stimulating hormone (TSH)",
      units = "mU/5.6 (internal THYROSIM TSH units)",
      specimen = "not applicable",
      verified = TRUE
    ),
    tsh_delay5 = list(
      analyte = "thyroid-stimulating hormone (TSH)",
      units = "mU/5.6 (internal THYROSIM TSH units)",
      specimen = "not applicable",
      verified = TRUE
    ),
    tsh_delay6 = list(
      analyte = "thyroid-stimulating hormone (TSH)",
      units = "mU/5.6 (internal THYROSIM TSH units)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 655,
    n_studies = 5,
    age_range = "18-65 years (Jonklaas 2008 thyroidectomy cohort)",
    disease_state = paste(
      "Healthy euthyroid volunteers and hypothyroid / thyroidectomized adult",
      "patients spanning underweight, normal-weight, overweight, and obese",
      "BMIs (male and female).",
      sep = " "
    ),
    dose_range = paste(
      "Single oral LT4 400-600 ug (euthyroid volunteers); daily oral LT4",
      "62.5-325 ug monotherapy; daily oral LT3 30-45 ug; simulated",
      "combination therapy LT4 62.5-125 ug + LT3 5-7.5 ug daily.",
      sep = " "
    ),
    notes = paste(
      "Quantified and validated across five published clinical datasets",
      "(Methods 'Four Experimental Datasets'): (1) Feldschuh & Enson 1977",
      "(n = 160; 80 M, 80 F; blood volume submodel, Eq. 2); (2) Blakesley",
      "2004 (n = 36; 18 M, 18 F euthyroid volunteers; 5-day T4/T3/TSH after",
      "400/450/600 ug LT4); (3) Jonklaas 2008 (n = 50 thyroidectomized",
      "adults aged 18-65 on LT4 replacement); (4) Jonklaas & Burman 2016",
      "(n = 15 hypothyroid patients, 13 F / 2 M after 3 outliers excluded,",
      "on LT3 therapy; used for brain-pituitary submodel form); and",
      "(5) Zaborek 2019 (n = 554 thyroidectomized patients on LT4 replacement,",
      "held out for independent external validation of dose predictions,",
      "Table 2). Total n_subjects = 36 + 50 + 15 + 554 = 655 across the four",
      "thyroid-hormone clinical cohorts (plus 160 blood-volume subjects).",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Estimated p-THYROSIM parameters (16 estimated in Cruz-Loya 2022
    # Table 1 via Nelder-Mead MLE in Thyrosim.jl). Full-precision values
    # are taken from the authors' companion code src/thyrosim_odes.jl
    # (matching figures.ipynb Cell 16 train_minimizer); Table 1 prints the
    # same values rounded to 3 significant digits.
    # =====================================================================

    # Re-estimated THYROSIM structural parameters (Table 1 rows 1-4, 6)
    k_secretion_t4             <- 0.0027785399344  ; label("Thyroidal T4 secretion rate constant S4 (umol/(mU*h))")                 # Table 1 S4 = 0.00278 (7.90% CV); thyrosim_odes.jl p[1]
    vmax_d1_fast   <- 0.012101809339   ; label("Fast-tissue D1 deiodinase Vmax for T4 to T3 (umol/h)")                   # Table 1 VmaxD1,fast = 0.0121 (1.51% CV); thyrosim_odes.jl p[13]
    k_t3_fast_elim <- 0.184972339613   ; label("Reference female fast-tissue irreversible T3 clearance rate k05 (1/h)")  # Table 1 k05 = 0.185 (10.7% CV); thyrosim_odes.jl p[29]
    amp_circadian_tsh             <- 219.7085301388   ; label("Maximum circadian oscillation amplitude of TSH secretion A0 (mU/h)")     # Table 1 A0 = 220 (0.456% CV); thyrosim_odes.jl p[31]
    k3_brain       <- 0.058786935033   ; label("Brain/pituitary T3 transport and basal T4 conversion factor k3 (1/h)")   # Table 1 k3 = 0.0589 (10.3% CV); thyrosim_odes.jl p[37] = 0.058787

    # New p-THYROSIM brain-pituitary Hill-function parameters (Table 1 rows 7-12; Eqs 8-10)
    k_circ         <- 3.001011022378   ; label("Midpoint brain T3 lag for circadian TSH oscillation Kcirc (umol)")       # Table 1 Kcirc = 3 (45.5% CV); thyrosim_odes.jl p[49]
    k_sr_tsh       <- 3.094711690204   ; label("Midpoint brain T3 lag for TSH secretion suppression K_SR_TSH (umol)")    # Table 1 K_SR_TSH = 3.1 (25.6% CV); thyrosim_odes.jl p[50]
    hill_circ      <- 5.674773816316   ; label("Hill exponent for circadian TSH oscillation amplitude n (unitless)")     # Table 1 n = 5.68 (10.1% CV); thyrosim_odes.jl p[51] = 5.6748
    hill_sr_tsh    <- 6.290803221796   ; label("Hill exponent for TSH secretion suppression m (unitless)")               # Table 1 m = 6.29 (40.3% CV); thyrosim_odes.jl p[52]
    ic50_t3_t4_conversion_brain           <- 8.498343729591   ; label("Midpoint brain T3 for brain T4-to-T3 conversion f4 K_f4 (umol)")         # Table 1 K_f4 = 8.5 (53.3% CV); thyrosim_odes.jl p[53]
    hill_f4        <- 14.36664496926   ; label("Hill exponent for brain T4-to-T3 conversion f4 l (unitless)")            # Table 1 l = 14.4 (7.07% CV); thyrosim_odes.jl p[54]

    # New p-THYROSIM anthropometric reference and male clearance parameters (Table 1 rows 13-17; Eqs 5, 7)
    bmi_m_ref      <- 21.82854404275587 ; label("Reference male BMI for plasma volume and clearance scaling (kg/m^2)")   # Table 1 BMIMref = 21.8 (4.58% CV); thyrosim_odes.jl p[65]
    bmi_f_ref      <- 22.99050845201536 ; label("Reference female BMI for plasma volume and clearance scaling (kg/m^2)") # Table 1 BMIFref = 23 (4.35% CV); thyrosim_odes.jl p[66]
    h_m_ref        <- 1.7608716659237555; label("Reference male height for plasma volume and clearance scaling (m)")     # Table 1 HMref = 1.76 (8.42% CV); thyrosim_odes.jl p[78]
    h_f_ref        <- 1.6696106891941103; label("Reference female height for plasma volume and clearance scaling (m)")   # Table 1 HFref = 1.67 (4.19% CV); thyrosim_odes.jl p[79]
    cov_male_k_t3_fast_elim            <- 1.0499391485135692; label("Male-to-female multiplier on T3 fractional clearance rate CM (unitless)") # Table 1 CM = 1.05 (3.03% CV); thyrosim_odes.jl p[80]

    # =====================================================================
    # Parameters held constant in Cruz-Loya 2022 (Table 1 B0, Methods Eq 2,
    # Eq 7, and inherited THYROSIM structural constants in thyrosim_odes.jl)
    # =====================================================================

    # TSH secretion mean and updated TSH Vmax (Table 1, Methods)
    ksyn_tsh_max             <- fixed(450)        ; label("Maximum mean TSH secretion rate B0; yields max TSH ~1000 mU/L (mU/h)")  # Table 1 B0 = 450 (NA %CV, held constant); thyrosim_odes.jl p[30]
    vmax_tsh       <- fixed(0.226)      ; label("TSH saturable degradation Vmax; corrected from Ref 31 Eq 4 (mU/h)")     # Methods 'Parameter Estimation Criterion' VmaxTSH = 0.226; thyrosim_odes.jl p[35]

    # Blood volume submodel constants fitted to Feldschuh & Enson 1977 (Methods Eq 2)
    coef_blood_volume           <- fixed(1269.75706) ; label("Blood volume power-law prefactor a; Eq 2 prints 1.27 L/kg (mL/kg)")     # Methods Eq 2 a = 1.27 (L); thyrosim_odes.jl L385 a = 1.26975706e3 (mL/kg)
    pow_blood_volume           <- fixed(0.372981228); label("Blood volume power-law exponent n (unitless)")                          # Methods Eq 2 n = 0.373; thyrosim_odes.jl L385 n = 3.72981228e-1
    cov_wt_k05       <- fixed(0.75)       ; label("Allometric body-weight exponent on T3 clearance k05 (unitless)")        # Methods Eq 7 exponent 3/4; thyrosim_odes.jl p[76]=p[77]=0.75

    # Residual thyroid function and gut excretion dials (thyrosim_odes.jl p[57:60])
    dial_t4_sec    <- fixed(1)          ; label("Thyroidal T4 secretion fraction / RTF; 1 = euthyroid, 0 = athyreotic (fraction)") # thyrosim_odes.jl p[57] = dial[1]
    dial_t4_exc    <- fixed(0.88)       ; label("Gut T4 fecal excretion dial multiplier (unitless)")                     # thyrosim_odes.jl p[58] = dial[2] = 0.88
    dial_t3_sec    <- fixed(1)          ; label("Thyroidal T3 secretion fraction / RTF; 1 = euthyroid, 0 = athyreotic (fraction)") # thyrosim_odes.jl p[59] = dial[3]
    dial_t3_exc    <- fixed(0.88)       ; label("Gut T3 fecal excretion dial multiplier (unitless)")                     # thyrosim_odes.jl p[60] = dial[4] = 0.88

    # Inherited THYROSIM T4 distribution, protein binding, and conversion constants (thyrosim_odes.jl p[2:18])
    tdelay_tsh_secretion      <- fixed(8)          ; label("Total TSH-to-thyroidal-secretion delay time constant tau (h)")          # thyrosim_odes.jl p[2] = 8; kdelay = 5/8
    k_t4_fast_pl   <- fixed(0.868)      ; label("Fast-tissue to plasma T4 transfer rate k12 (1/h)")                      # thyrosim_odes.jl p[3]
    k_t4_slow_pl   <- fixed(0.108)      ; label("Slow-tissue to plasma T4 transfer rate k13 (1/h)")                      # thyrosim_odes.jl p[4]
    k_t4_pl_slow   <- fixed(584)        ; label("Plasma free T4 to slow-tissue transfer rate k31free (1/h)")             # thyrosim_odes.jl p[5]
    k_t4_pl_fast   <- fixed(1503)       ; label("Plasma free T4 to fast-tissue transfer rate k21free (1/h)")             # thyrosim_odes.jl p[6]
    t4_bind_a      <- fixed(0.000289)   ; label("Plasma T4 free-fraction polynomial constant term A (unitless)")         # thyrosim_odes.jl p[7]
    t4_bind_b      <- fixed(0.000214)   ; label("Plasma T4 free-fraction polynomial linear term B (1/umol)")             # thyrosim_odes.jl p[8]
    t4_bind_c      <- fixed(0.000128)   ; label("Plasma T4 free-fraction polynomial quadratic term C (1/umol^2)")        # thyrosim_odes.jl p[9]
    t4_bind_d      <- fixed(-8.83e-6)   ; label("Plasma T4 free-fraction polynomial cubic term D (1/umol^3)")            # thyrosim_odes.jl p[10]
    k_t4_absorb    <- fixed(0.88)       ; label("Gut-to-plasma oral T4 absorption rate k4absorb (1/h)")                  # thyrosim_odes.jl p[11]
    k_t4_fast_elim <- fixed(0.0189)     ; label("Fast-tissue irreversible T4 elimination rate k02 (1/h)")                # thyrosim_odes.jl p[12]
    km_d1_fast     <- fixed(2.85)       ; label("Fast-tissue D1 deiodinase Km for T4 (umol)")                            # thyrosim_odes.jl p[14]
    vmax_d1_slow   <- fixed(6.63e-4)    ; label("Slow-tissue D1 deiodinase Vmax for T4 to T3 (umol/h)")                  # thyrosim_odes.jl p[15]
    km_d1_slow     <- fixed(95)         ; label("Slow-tissue D1 deiodinase Km for T4 (umol)")                            # thyrosim_odes.jl p[16]
    vmax_d2_slow   <- fixed(0.00074619) ; label("Slow-tissue D2 deiodinase Vmax for T4 to T3 (umol/h)")                  # thyrosim_odes.jl p[17]
    km_d2_slow     <- fixed(0.075)      ; label("Slow-tissue D2 deiodinase Km for T4 (umol)")                            # thyrosim_odes.jl p[18]

    # Inherited THYROSIM T3 secretion, distribution, and protein binding constants (thyrosim_odes.jl p[19:28])
    k_secretion_t3             <- fixed(3.3572e-4)  ; label("Thyroidal T3 secretion rate constant S3 (umol/(mU*h))")                 # thyrosim_odes.jl p[19]
    k_t3_fast_pl   <- fixed(5.37)       ; label("Fast-tissue to plasma T3 transfer rate k45 (1/h)")                      # thyrosim_odes.jl p[20]
    k_t3_slow_pl   <- fixed(0.0689)     ; label("Slow-tissue to plasma T3 transfer rate k46 (1/h)")                      # thyrosim_odes.jl p[21]
    k_t3_pl_slow   <- fixed(127)        ; label("Plasma free T3 to slow-tissue transfer rate k64free (1/h)")             # thyrosim_odes.jl p[22]
    k_t3_pl_fast   <- fixed(2043)       ; label("Plasma free T3 to fast-tissue transfer rate k54free (1/h)")             # thyrosim_odes.jl p[23]
    t3_bind_a      <- fixed(0.00395)    ; label("Plasma T3 free-fraction polynomial constant term a (unitless)")         # thyrosim_odes.jl p[24]
    t3_bind_b      <- fixed(0.00185)    ; label("Plasma T3 free-fraction polynomial linear term b (1/umol)")             # thyrosim_odes.jl p[25]
    t3_bind_c      <- fixed(0.00061)    ; label("Plasma T3 free-fraction polynomial quadratic term c (1/umol^2)")        # thyrosim_odes.jl p[26]
    t3_bind_d      <- fixed(-0.000505)  ; label("Plasma T3 free-fraction polynomial cubic term d (1/umol^3)")            # thyrosim_odes.jl p[27]
    k_t3_absorb    <- fixed(0.88)       ; label("Gut-to-plasma oral T3 absorption rate k3absorb (1/h)")                  # thyrosim_odes.jl p[28]

    # Inherited THYROSIM TSH degradation, brain T3, and oral dissolution/excretion constants (thyrosim_odes.jl p[33:46])
    phase_circadian_tsh       <- fixed(-3.71)      ; label("Circadian TSH secretion phase shift phi in radians (unitless)")                         # thyrosim_odes.jl p[33]
    k_deg_tsh_hypo <- fixed(0.53)       ; label("Basal hypothyroid TSH degradation rate kdegTSH-HYPO (1/h)")             # thyrosim_odes.jl p[34]
    k50_tsh        <- fixed(23)         ; label("Half-saturation constant for TSH saturable degradation K50TSH (mU)")    # thyrosim_odes.jl p[36]
    t4p_eu         <- fixed(0.29)       ; label("Reference euthyroid plasma T4 scaling factor T4P-EU (unitless)")        # thyrosim_odes.jl p[38]
    t3p_eu         <- fixed(0.006)      ; label("Reference euthyroid plasma T3 scaling factor T3P-EU (unitless)")        # thyrosim_odes.jl p[39]
    k_deg_t3_brain <- fixed(0.037)      ; label("Brain T3 degradation rate constant KdegT3B (1/h)")                      # thyrosim_odes.jl p[40]
    k_lag_hypo     <- fixed(0.0034)     ; label("Basal hypothyroid brain T3 lag rate constant KLAG-HYPO (1/h)")          # thyrosim_odes.jl p[41]
    km_lag_brain_t3          <- fixed(5)          ; label("Half-saturation brain T3 for lag rate Hill function KLAG (umol)")       # thyrosim_odes.jl p[42]
    k_t4_dissolve  <- fixed(1.3)        ; label("Oral LT4 tablet dissolution rate constant k4dissolve (1/h)")            # thyrosim_odes.jl p[43]
    k_t4_excrete   <- fixed(0.12)       ; label("Unabsorbed gut T4 fecal excretion rate constant k4excrete (1/h)")       # thyrosim_odes.jl p[44]
    k_t3_dissolve  <- fixed(1.78)       ; label("Oral LT3 tablet dissolution rate constant k3dissolve (1/h)")            # thyrosim_odes.jl p[45]
    k_t3_excrete   <- fixed(0.12)       ; label("Unabsorbed gut T3 fecal excretion rate constant k3excrete (1/h)")       # thyrosim_odes.jl p[46]

    # Reference euthyroid initial conditions (thyrosim_odes.jl lines 115-133)
    ic_t4_plasma   <- fixed(0.322114215761171)   ; label("Reference initial plasma T4 amount at 3.2 L Vp (umol)")        # thyrosim_odes.jl ic[1]
    ic_t4_fast     <- fixed(0.201296960359917)   ; label("Reference initial fast-tissue T4 amount (umol)")               # thyrosim_odes.jl ic[2]
    ic_t4_slow     <- fixed(0.638967411907560)   ; label("Reference initial slow-tissue T4 amount (umol)")               # thyrosim_odes.jl ic[3]
    ic_t3_plasma   <- fixed(0.00663104034826483) ; label("Reference initial plasma T3 amount at 3.2 L Vp (umol)")        # thyrosim_odes.jl ic[4]
    ic_t3_fast     <- fixed(0.0112595761822961)  ; label("Reference initial fast-tissue T3 amount (umol)")               # thyrosim_odes.jl ic[5]
    ic_t3_slow     <- fixed(0.0652960640300348)  ; label("Reference initial slow-tissue T3 amount (umol)")               # thyrosim_odes.jl ic[6]
    ic_tsh_plasma  <- fixed(1.78829584764370)    ; label("Reference initial plasma TSH amount at 3.2 L Vp (mU)")         # thyrosim_odes.jl ic[7]
    ic_t3_brain    <- fixed(7.05727560072869)    ; label("Reference initial brain T3 amount (umol)")                     # thyrosim_odes.jl ic[8]
    ic_t3_brain_lag <- fixed(7.05714474742141)   ; label("Reference initial lagged brain T3 amount (umol)")              # thyrosim_odes.jl ic[9]
    ic_tsh_delay1  <- fixed(3.34289716182018)    ; label("Reference initial TSH delay state 1 (mU)")                     # thyrosim_odes.jl ic[14]
    ic_tsh_delay2  <- fixed(3.69277248068433)    ; label("Reference initial TSH delay state 2 (mU)")                     # thyrosim_odes.jl ic[15]
    ic_tsh_delay3  <- fixed(3.87942133769244)    ; label("Reference initial TSH delay state 3 (mU)")                     # thyrosim_odes.jl ic[16]
    ic_tsh_delay4  <- fixed(3.90061903207543)    ; label("Reference initial TSH delay state 4 (mU)")                     # thyrosim_odes.jl ic[17]
    ic_tsh_delay5  <- fixed(3.77875734283571)    ; label("Reference initial TSH delay state 5 (mU)")                     # thyrosim_odes.jl ic[18]
    ic_tsh_delay6  <- fixed(3.55364471589659)    ; label("Reference initial TSH delay state 6 (mU)")                     # thyrosim_odes.jl ic[19]
  })

  model({
    # ===================================================================
    # 1. Anthropometric plasma volume, TSH volume, and T3 clearance
    #    Cruz-Loya 2022 Equations 1-7; thyrosim_odes.jl lines 253-391.
    # ===================================================================
    h_m      <- HT / 100
    sex_male <- 1 - SEXF
    hem      <- 0.45 - 0.05 * SEXF

    # Ideal body weight (Eq. 4) and blood/plasma volume (Eqs. 1-3)
    ibw <- SEXF * (145.8 - 182.7 * h_m + 79.55 * h_m^2) +
      sex_male * (176.3 - 220.6 * h_m + 93.5 * h_m^2)
    diw       <- (WT - ibw) / ibw * 100
    vb_per_kg <- coef_blood_volume * (100 + diw)^(pow_blood_volume - 1)
    vb        <- vb_per_kg * WT / 1000
    vp_pred   <- vb * (1 - hem)

    # Reference plasma volume following thyrosim_odes.jl lines 253-256, 334,
    # 351-361 (uses sex-specific ref_bmi for both M and F terms in the
    # average; differs by ~1% from Eq. 5 prose -- documented in vignette).
    ref_bmi    <- SEXF * bmi_f_ref + sex_male * bmi_m_ref
    iw_m_ref   <- 176.3 - 220.6 * h_m_ref + 93.5 * h_m_ref^2
    w_m_ref_vp <- ref_bmi * h_m_ref^2
    diw_m_ref  <- (w_m_ref_vp - iw_m_ref) / iw_m_ref * 100
    vp_m_ref   <- (coef_blood_volume * (100 + diw_m_ref)^(pow_blood_volume - 1) * w_m_ref_vp / 1000) * (1 - 0.45)

    iw_f_ref   <- 145.8 - 182.7 * h_f_ref + 79.55 * h_f_ref^2
    w_f_ref_vp <- ref_bmi * h_f_ref^2
    diw_f_ref  <- (w_f_ref_vp - iw_f_ref) / iw_f_ref * 100
    vp_f_ref   <- (coef_blood_volume * (100 + diw_f_ref)^(pow_blood_volume - 1) * w_f_ref_vp / 1000) * (1 - 0.40)

    vp_ref              <- (vp_m_ref + vp_f_ref) / 2
    plasma_volume_ratio <- vp_pred / vp_ref
    vp_new              <- 3.2 * plasma_volume_ratio
    vtsh_new            <- 5.2 + (vp_new - 3.2)

    # Sex-stratified allometric T3 clearance rate (Eq. 7)
    bw_m_ref           <- bmi_m_ref * h_m_ref^2
    bw_f_ref           <- bmi_f_ref * h_f_ref^2
    ref_weight         <- SEXF * bw_f_ref + sex_male * bw_m_ref
    k_t3_fast_elim_eff <- k_t3_fast_elim * (WT / ref_weight)^cov_wt_k05 * (SEXF + sex_male * cov_male_k_t3_fast_elim)

    # ===================================================================
    # 2. Volume-normalized states and auxiliary nonlinear rate laws
    #    thyrosim_odes.jl lines 464-490; Cruz-Loya 2022 Equations 8-10.
    # ===================================================================
    q1 <- t4_plasma / plasma_volume_ratio
    q2 <- t4_fast
    q3 <- t4_slow
    q4 <- t3_plasma / plasma_volume_ratio
    q5 <- t3_fast
    q6 <- t3_slow
    q7 <- tsh_plasma / plasma_volume_ratio

    q4f <- (t3_bind_a + t3_bind_b * q1 + t3_bind_c * q1^2 + t3_bind_d * q1^3) * q4
    q1f <- (t4_bind_a + t4_bind_b * q1 + t4_bind_c * q1^2 + t4_bind_d * q1^3) * q1
    sr3 <- k_secretion_t3 * dial_t3_sec * tsh_delay6
    sr4 <- k_secretion_t4 * dial_t4_sec * tsh_delay6

    # Non-negativity guard on brain T3 states for fractional Hill powers
    # (mirrors Thyrosim.jl commit f654a3d16f / issue #1)
    t3b_lag_pos <- max(t3_brain_lag, 0)
    t3b_pos     <- max(t3_brain, 0)

    f_circ    <- t3b_lag_pos^hill_circ / (t3b_lag_pos^hill_circ + k_circ^hill_circ)
    sr_tsh    <- (ksyn_tsh_max + amp_circadian_tsh * f_circ * sin(pi / 12 * time - phase_circadian_tsh)) *
      (k_sr_tsh^hill_sr_tsh / (k_sr_tsh^hill_sr_tsh + t3b_lag_pos^hill_sr_tsh))
    f_deg_tsh <- k_deg_tsh_hypo + vmax_tsh / (k50_tsh + q7)
    f_lag     <- k_lag_hypo + 2 * t3b_pos^11 / (km_lag_brain_t3^11 + t3b_pos^11)
    f4_brain  <- k3_brain * (1 + 5 * ic50_t3_t4_conversion_brain^hill_f4 / (ic50_t3_t4_conversion_brain^hill_f4 + t3b_pos^hill_f4))
    nl_d1_fast <- vmax_d1_fast / (km_d1_fast + q2)
    k_delay    <- 5 / tdelay_tsh_secretion

    # ===================================================================
    # 3. 19-ODE p-THYROSIM system (thyrosim_odes.jl lines 493-513)
    # ===================================================================
    d/dt(t4_plasma) <- (sr4 + k_t4_fast_pl * q2 + k_t4_slow_pl * q3 -
      (k_t4_pl_slow + k_t4_pl_fast) * q1f) * plasma_volume_ratio + k_t4_absorb * t4_gut
    d/dt(t4_fast)   <- k_t4_pl_fast * q1f - (k_t4_fast_pl + k_t4_fast_elim + nl_d1_fast) * q2
    d/dt(t4_slow)   <- k_t4_pl_slow * q1f -
      (k_t4_slow_pl + vmax_d1_slow / (km_d1_slow + q3) + vmax_d2_slow / (km_d2_slow + q3)) * q3
    d/dt(t3_plasma) <- (sr3 + k_t3_fast_pl * q5 + k_t3_slow_pl * q6 -
      (k_t3_pl_slow + k_t3_pl_fast) * q4f) * plasma_volume_ratio + k_t3_absorb * t3_gut
    d/dt(t3_fast)   <- k_t3_pl_fast * q4f + nl_d1_fast * q2 - (k_t3_fast_pl + k_t3_fast_elim_eff) * q5
    d/dt(t3_slow)   <- k_t3_pl_slow * q4f +
      vmax_d1_slow * q3 / (km_d1_slow + q3) +
      vmax_d2_slow * q3 / (km_d2_slow + q3) - k_t3_slow_pl * q6
    d/dt(tsh_plasma)   <- (sr_tsh - f_deg_tsh * q7) * plasma_volume_ratio
    d/dt(t3_brain)     <- f4_brain / t4p_eu * q1 + k3_brain / t3p_eu * q4 - k_deg_t3_brain * t3_brain
    d/dt(t3_brain_lag) <- f_lag * (t3_brain - t3_brain_lag)
    d/dt(t4_pill)      <- -k_t4_dissolve * t4_pill
    d/dt(t4_gut)       <- k_t4_dissolve * t4_pill - (k_t4_excrete * dial_t4_exc + k_t4_absorb) * t4_gut
    d/dt(t3_pill)      <- -k_t3_dissolve * t3_pill
    d/dt(t3_gut)       <- k_t3_dissolve * t3_pill - (k_t3_excrete * dial_t3_exc + k_t3_absorb) * t3_gut
    d/dt(tsh_delay1)   <- k_delay * (q7 - tsh_delay1)
    d/dt(tsh_delay2)   <- k_delay * (tsh_delay1 - tsh_delay2)
    d/dt(tsh_delay3)   <- k_delay * (tsh_delay2 - tsh_delay3)
    d/dt(tsh_delay4)   <- k_delay * (tsh_delay3 - tsh_delay4)
    d/dt(tsh_delay5)   <- k_delay * (tsh_delay4 - tsh_delay5)
    d/dt(tsh_delay6)   <- k_delay * (tsh_delay5 - tsh_delay6)

    # ===================================================================
    # 4. Initial conditions (euthyroid reference scaled by plasma volume)
    # ===================================================================
    t4_plasma(0)    <- ic_t4_plasma * plasma_volume_ratio
    t4_fast(0)      <- ic_t4_fast
    t4_slow(0)      <- ic_t4_slow
    t3_plasma(0)    <- ic_t3_plasma * plasma_volume_ratio
    t3_fast(0)      <- ic_t3_fast
    t3_slow(0)      <- ic_t3_slow
    tsh_plasma(0)   <- ic_tsh_plasma * plasma_volume_ratio
    t3_brain(0)     <- ic_t3_brain
    t3_brain_lag(0) <- ic_t3_brain_lag
    tsh_delay1(0)   <- ic_tsh_delay1
    tsh_delay2(0)   <- ic_tsh_delay2
    tsh_delay3(0)   <- ic_tsh_delay3
    tsh_delay4(0)   <- ic_tsh_delay4
    tsh_delay5(0)   <- ic_tsh_delay5
    tsh_delay6(0)   <- ic_tsh_delay6

    # ===================================================================
    # 5. Dosing unit conversions (clinical ug -> internal umol)
    #    MW(T4) = 777 g/mol, MW(T3) = 651 g/mol (utilities.jl L398-399)
    # ===================================================================
    f(t4_pill)   <- 1 / 777
    f(t3_pill)   <- 1 / 651
    f(t4_plasma) <- 1 / 777
    f(t3_plasma) <- 1 / 651

    # ===================================================================
    # 6. Plasma hormone concentration outputs (thyrosim_odes.jl L516-520)
    # ===================================================================
    T4  <- 777 * t4_plasma / vp_new
    T3  <- 651 * t3_plasma / vp_new
    TSH <- 5.6 * tsh_plasma / vtsh_new
  })
}
