Iulini_2024_pfhxs_pbpk <- function() {
  description <- paste(
    "PBK (whole-body, flow-limited, lifetime) for perfluorohexane sulfonate",
    "(PFHxS) in humans from birth to 75 years. This is the EFSA CONTAM 2020",
    "PFAS model (adapted from the monkey model of Loccisano et al. 2011/2013),",
    "applied unchanged by Iulini et al. 2024. Nine states connected through a",
    "free-fraction plasma pool: gut (portal drainage to liver), liver, fat,",
    "skin, rest of body, kidney, a renal filtrate compartment with saturable",
    "tubular reabsorption (transporter maximum Tm and affinity Kt) back into",
    "the kidney, a urinary storage compartment and cumulative urine. Only the",
    "free fraction in plasma partitions into tissues (flow-limited). Body",
    "weight follows a lifetime growth curve (French cohort, Movva et al.); the",
    "model is seeded at birth with the body burden transferred across the",
    "placenta and is then driven by breast-milk intake through the first year",
    "and chronic dietary oral intake thereafter. The default oral exposure",
    "(0.187 ng/kg/day) is EFSA scenario 1 (French diet). Deterministic: the",
    "source reports no between-subject variability and no residual error. The",
    "observation CA is the total (free + bound) PFHxS concentration in plasma,",
    "used as the surrogate immune-system exposure feeding the UISS-TOX",
    "agent-based model (not reproduced here).",
    sep = " "
  )
  reference <- paste(
    "Iulini M, Fragki S, Corsini E, Pappalardo F, Paini A, Russo G,",
    "Crispino E. Advancing PFAS risk assessment: Integrative approaches using",
    "agent-based modelling and physiologically-based kinetic for environmental",
    "and health safety. Comput Struct Biotechnol J. 2024;23:2763-2778.",
    "doi:10.1016/j.csbj.2024.06.036. PMCID: PMC11267999. PFHxS parameters are",
    "Table 3; the complete Berkeley Madonna PBK code (model structure, ODEs,",
    "physiological and birth/lactation parameters) is 'Supplementary Model",
    "code for PFHxS'. The model is the EFSA CONTAM Panel 2020 opinion model",
    "(EFSA J 2020;18(9):6223), itself derived from Loccisano et al.",
    "(Regul Toxicol Pharmacol 2011;59:157 and 2013;66:184).",
    sep = " "
  )
  vignette <- "Iulini_2024_pfas"
  units <- list(
    time = "h",
    dosing = paste(
      "none as events -- oral intake enters the gut compartment as a",
      "time-varying zero-order rate built from the exposure scenario",
      "(breast-milk intake in year 1, then chronic diet); the body burden at",
      "birth is set as the compartment initial conditions"
    ),
    concentration = "ug/L (= ng/mL)"
  )

  # Every ODE state holds an amount in ug. CA (total plasma concentration) is
  # the observation. The filtrate/storage/urine states are the renal
  # elimination path (filtrate -> saturable reabsorption to kidney, otherwise
  # to the storage compartment, then first-order to cumulative urine); urine
  # is a cumulative accounting state. Skin is retained from the published
  # structure but is inert unless dermal exposure is enabled (Dermconc > 0).
  compartmentData <- list(
    plasma = list(
      analyte = "PFHxS, free (unbound) amount in plasma",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    ),
    gut = list(
      analyte = "PFHxS in gut tissue (portal drainage to liver)",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    liver = list(
      analyte = "PFHxS in liver tissue",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    fat = list(
      analyte = "PFHxS in fat tissue",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    skin = list(
      analyte = "PFHxS in skin tissue (inert unless dermal exposure enabled)",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    rest = list(
      analyte = "PFHxS in the rest of the body",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney = list(
      analyte = "PFHxS in kidney tissue",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    filtrate = list(
      analyte = "PFHxS in the renal filtrate compartment",
      units = "ug",
      specimen = "not applicable",
      verified = TRUE
    ),
    storage = list(
      analyte = "PFHxS in the urinary storage compartment",
      units = "ug",
      specimen = "not applicable",
      verified = TRUE
    ),
    urine = list(
      analyte = "PFHxS, cumulative amount excreted in urine",
      units = "ug",
      specimen = "urine",
      verified = TRUE
    ),
    cumdose = list(
      analyte = "PFHxS, cumulative amount entering the gut from oral exposure",
      units = "ug",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    age_range = "birth to 75 years",
    disease_state = "general population (environmental exposure)",
    weight_median = paste(
      "lifetime body-weight growth curve BW = 3.68 + 4.47*age - 0.093*age^2 +",
      "0.00061*age^3 (kg, age in years), from a French cohort (Movva et al.)"
    ),
    dose_range = paste(
      "EFSA scenario exposures: 0.187 ng/kg/day (scenario 1, French diet;",
      "default here), 0.628 ng/kg/day (scenario 2, from the EFSA group TWI of",
      "4.4 ng/kg/week), 4.18 ng/kg/day (scenario 3, worst-case diet). Birth",
      "transfer uses a maternal serum concentration of 2 ug/L at delivery",
      "(placental transfer 0.74) and breast-milk intake (milk/serum ratio",
      "0.03, 7.7%/month decline) over the first year."
    ),
    notes = paste(
      "NOT a population fit -- a deterministic PBK model. This is the EFSA",
      "CONTAM 2020 PFAS model applied by Iulini et al. 2024 (no model",
      "development was done in that paper). Physiological parameters are Brown",
      "et al. 1997 reference values; chemical-specific parameters (partition",
      "coefficients, free fraction, transporter maximum/affinity, urinary",
      "elimination) are Table 3 (Fragki et al. 2023); PFHxS extends the PFOS model with liver and kidney partition coefficients from rodent data and a re-calibrated transporter maximum. The tissue:plasma partition coefficients are",
      "from rodent data (Kudo et al. 2007); the free fraction and transporter",
      "affinity are from monkey (Loccisano et al. 2011); the transporter",
      "maximum was fitted to give a human elimination half-life of 8.2 years.",
      "The maternal serum concentration at delivery (2 ug/L) is the EFSA code",
      "default placeholder; set it per scenario. The birth body burden is",
      "seeded as tissue:plasma partition equilibrium with the birth plasma",
      "concentration (see the vignette Assumptions and deviations)."
    )
  )

  paper_specific_compartments <- c(
    "plasma",
    "gut",
    "liver",
    "fat",
    "skin",
    "rest",
    "kidney",
    "filtrate",
    "storage",
    "urine",
    "cumdose"
  )
  paper_specific_parameters <- c(
    "bwbirth",
    "decline",
    "dermconc",
    "drinkconc",
    "milkconsumption",
    "oralexpo",
    "pfasmaternal",
    "ratio_cord_maternal_serum",
    "skinarea",
    "skinthickness"
  )

  ini({
    # =====================================================================
    # Physiological parameters (Brown et al. 1997); supplement code block
    # 'Physiological parameters'. Same for every PFAS.
    # =====================================================================
    qcc <- fixed(12.5)
    label("Cardiac output (L/h/kg^0.75)") # supplement, QCC
    fq_fat <- fixed(0.052)
    label("Fraction of cardiac output to fat (unitless)") # supplement, QFC
    fq_liver <- fixed(0.069)
    label("Fraction of cardiac output to liver, hepatic artery (unitless)") # supplement, QLC
    fq_kidney <- fixed(0.175)
    label("Fraction of cardiac output to kidney (unitless)") # supplement, QKC
    fq_skin <- fixed(0.058)
    label("Fraction of cardiac output to skin (unitless)") # supplement, QSkC
    fq_gut <- fixed(0.181)
    label("Fraction of cardiac output to gut, portal (unitless)") # supplement, QGC
    fvol_liver <- fixed(0.026)
    label("Liver volume as fraction of body weight (unitless)") # supplement, VLC
    fvol_fat <- fixed(0.214)
    label("Fat volume as fraction of body weight (unitless)") # supplement, VFC
    fvol_kidney <- fixed(0.004)
    label("Kidney volume as fraction of body weight (unitless)") # supplement, VKC
    fvol_filtrate <- fixed(0.0004)
    label("Filtrate compartment volume as fraction of body weight (unitless)") # supplement, VfilC (10% of kidney volume)
    fvol_gut <- fixed(0.0171)
    label("Gut volume as fraction of body weight (unitless)") # supplement, VGC
    fvol_plasma <- fixed(0.0428)
    label("Plasma volume as fraction of body weight (unitless)") # supplement, VPlasC (58% of blood)
    hct <- fixed(0.44)
    label("Hematocrit (unitless)") # supplement, Htc
    skinarea <- fixed(972)
    label("Exposed skin area for dermal route (cm^2)") # supplement, Skinarea
    skinthickness <- fixed(0.1)
    label("Skin thickness (cm)") # supplement, Skinthickness

    # =====================================================================
    # Chemical-specific parameters for PFHxS -- Table 3 (Fragki et al. 2023).
    # NOTE: the supplement 'Supplementary Model code for PFHxS' block
    # mis-copies the PFNA chemical-specific values; the PFHxS values below are
    # taken from Table 3. The PFOS model was extended to PFHxS: liver and
    # kidney partition coefficients are from rodent data (Fragki et al. 2023)
    # and the transporter maximum re-calibrated to an 8.2-year half-life; the
    # other partition coefficients, free fraction and urinary rate are PFOS.
    # =====================================================================
    vmax_renal_reabsorption <- fixed(7000)
    label("Maximum renal resorption rate, Tmc (ug/h/kg^0.75)") # Table 3, PFHxS Tmc; calibrated to an 8.2-year half-life (Fragki et al. 2023)
    km_renal_reabsorption <- fixed(23)
    label("Renal resorption affinity, Kt (ug/L)") # Table 3, PFHxS Kt (based on PFOS)
    fu <- fixed(0.025)
    label("Free fraction of PFHxS in plasma (unitless)") # Table 3, PFHxS Free (based on PFOS)
    kp_liver <- fixed(0.85)
    label("Liver/plasma partition coefficient (unitless)") # Table 3, PFHxS PL (Fragki et al. 2023)
    kp_fat <- fixed(0.14)
    label("Fat/plasma partition coefficient (unitless)") # Table 3, PFHxS PF (based on PFOS)
    kp_kidney <- fixed(0.3)
    label("Kidney/plasma partition coefficient (unitless)") # Table 3, PFHxS PK (Fragki et al. 2023)
    kp_skin <- fixed(0.29)
    label("Skin/plasma partition coefficient (unitless)") # Table 3, PFHxS PSk (based on PFOS)
    kp_rest <- fixed(0.2)
    label("Rest of body/plasma partition coefficient (unitless)") # Table 3, PFHxS PR (based on PFOS)
    kp_gut <- fixed(0.57)
    label("Gut/plasma partition coefficient (unitless)") # Table 3, PFHxS PG (based on PFOS)
    kurine_scaled <- fixed(0.001)
    label("Urinary elimination rate constant (1/h/kg^-0.25)") # Table 3, PFHxS kurinec (based on PFOS)

    # =====================================================================
    # Birth / lactation transfer -- supplement 'PBK model representation of
    # birth and breastfeeding'. ratio and DECLINE are PFOA values.
    # =====================================================================
    pfasmaternal <- fixed(2.0)
    label("Maternal serum PFHxS concentration at delivery (ug/L)") # supplement, maternal serum at delivery (EFSA code default placeholder)
    ratio_cord_maternal_serum <- fixed(0.74)
    label("Placental transfer ratio, cord/maternal serum (unitless)") # supplement, PT
    kp_milk <- fixed(0.015)
    label("Breast-milk / maternal-serum concentration ratio (unitless)") # text, 0.015 for PFOS and PFHxS
    decline <- fixed(0.031)
    label("Monthly fractional decline of PFHxS in milk (1/month)") # text, 3.1%/month for PFOS and PFHxS
    milkconsumption <- fixed(0.8)
    label("Breast-milk consumption (L/day)") # supplement, Milkconsumption
    bwbirth <- fixed(3.68)
    label("Body weight at birth (kg)") # supplement, BWbirth

    # =====================================================================
    # Exposure scenario inputs. Defaults give EFSA scenario 1 (French diet).
    # =====================================================================
    oralexpo <- fixed(0.44e-3)
    label("Chronic dietary oral exposure after year 1 (ug/kg/day)") # text, PFHxS scenario 1 = 0.44 ng/kg/day
    drinkconc <- fixed(0)
    label("Drinking-water concentration; off by default (ug/L)") # supplement, Drinkconc (0 in the opinion)
    water_intake <- fixed(13)
    label("Drinking-water intake rate (mL/kg/day)") # supplement, Drinkrate
    dermconc <- fixed(0)
    label("Dermal exposure concentration; off by default (mg/mL)") # supplement, Dermconc (0 in the opinion)
    dur_intake <- fixed(24)
    label("Duration over which the daily oral dose is delivered (h)") # supplement, Tinput (continuous dietary exposure)
    t_exposure_end <- fixed(657000)
    label("Time at which oral exposure stops (h)") # supplement, tchng (657000 h = 75 years; set lower for a washout)
  })

  model({
    # ---- lifetime body weight (French growth curve) and age --------------
    year <- t / (24 * 365)
    BW <- 3.68 + 4.47 * year - 0.093 * year^2 + 0.00061 * year^3 # supplement, French curve (Bwc = 0)

    # ---- scaled tissue volumes (L) --------------------------------------
    VL <- fvol_liver * BW
    VF <- fvol_fat * BW
    VK <- fvol_kidney * BW
    Vfil <- fvol_filtrate * BW
    VG <- fvol_gut * BW
    VPlas <- fvol_plasma * BW
    VSk <- (skinarea * skinthickness) / 1000 # supplement, VSk from exposed area x thickness (constant)
    VR <- 0.84 * BW - VL - VF - VK - Vfil - VG - VPlas - VSk # supplement, rest-of-body volume

    # ---- scaled blood (plasma) flows (L/h) ------------------------------
    QC <- qcc * BW^0.75
    QCP <- QC * (1 - hct) # plasma flow
    QL <- fq_liver * QCP
    QF <- fq_fat * QCP
    QK <- fq_kidney * QCP
    Qfil <- 0.2 * QK # supplement, filtrate flow = 20% of kidney plasma flow
    QG <- fq_gut * QCP
    if (dermconc > 0) {
      SkinTarea <- 9.1 * ((BW * 1000)^0.666)
      QSk <- fq_skin * QCP * (skinarea / SkinTarea)
    } else {
      QSk <- 0
    }
    QR <- QCP - QL - QF - QK - QG - QSk

    # ---- renal transporter capacity and urinary rate constant -----------
    Tm <- vmax_renal_reabsorption * BW^0.75
    kurine <- kurine_scaled * BW^(-0.25)

    # ---- free fractions in tissues (Free / partition) -------------------
    fu_liver <- fu / kp_liver
    fu_fat <- fu / kp_fat
    fu_kidney <- fu / kp_kidney
    fu_skin <- fu / kp_skin
    fu_rest <- fu / kp_rest
    fu_gut <- fu / kp_gut

    # ---- time-varying oral intake rate into the gut (ug/h) --------------
    # Year 1: breast milk, with the milk concentration declining each month.
    # After year 1: chronic dietary oral exposure (oralexpo).
    milkConc0 <- pfasmaternal * kp_milk # initial milk concentration at birth (ug/L)
    monthIndex <- floor(year * 12)
    intakeMilk <- milkConc0 * milkconsumption * (1 - decline)^monthIndex # ug/day
    if (year < 1) {
      Oralconc <- intakeMilk / BW # ug/kg/day from breastfeeding
    } else {
      Oralconc <- oralexpo
    }
    Oraldose <- Oralconc * BW # ug/day
    Drinkdose <- (drinkconc * water_intake / 1000) * BW # ug/day
    if (t < t_exposure_end) {
      doseOn <- 1
    } else {
      doseOn <- 0
    }
    oralInput <- Oraldose / dur_intake * doseOn # ug/h (continuous, Tinput = 24 h)
    drinkInput <- Drinkdose / dur_intake * doseOn # ug/h

    # ---- concentrations (ug/L) ------------------------------------------
    CA_unbound <- plasma / VPlas # free plasma concentration
    CA <- CA_unbound / fu # total plasma concentration (observation)
    CG <- gut / VG
    CL <- liver / VL
    CF <- fat / VF
    CK <- kidney / VK
    Cfil <- filtrate / Vfil
    CSk <- skin / VSk
    CR <- rest / VR

    # ---- model equations (supplement 'Model equations') -----------------
    # Only the free fraction partitions; tissues return free venous flux
    # Qx * Cx * Freex to plasma. Gut drains to liver via the portal flow.
    d/dt(plasma) <- QF * CF * fu_fat + (QL + QG) * CL * fu_liver +
      QR * CR * fu_rest + QSk * CSk * fu_skin + QK * CK * fu_kidney -
      QCP * CA_unbound - Qfil * CA_unbound
    d/dt(gut) <- QG * (CA_unbound - CG * fu_gut) + oralInput + drinkInput
    d/dt(liver) <- QL * CA_unbound + QG * CG * fu_gut - (QL + QG) * CL * fu_liver
    d/dt(fat) <- QF * (CA_unbound - CF * fu_fat)
    d/dt(kidney) <- QK * (CA_unbound - CK * fu_kidney) + (Tm * Cfil) / (km_renal_reabsorption + Cfil)
    d/dt(filtrate) <- Qfil * (CA_unbound - Cfil) - (Tm * Cfil) / (km_renal_reabsorption + Cfil)
    d/dt(storage) <- Qfil * Cfil - kurine * storage
    d/dt(urine) <- kurine * storage
    d/dt(skin) <- QSk * (CA_unbound - CSk * fu_skin)
    d/dt(rest) <- QR * (CA_unbound - CR * fu_rest)

    # ---- birth body burden (tissue:plasma partition equilibrium with the
    # birth plasma concentration CONCbirth = maternal * placental transfer).
    # Flow-limited equilibrium: amount_x = CONCbirth * Px * Vx_birth. The
    # supplement hard-codes these multipliers for PFOA/PFNA only; the
    # equilibrium form reproduces them and generalises to every PFAS.
    CONCbirth <- pfasmaternal * ratio_cord_maternal_serum
    VRbirth <- bwbirth * (0.84 - fvol_liver - fvol_fat - fvol_kidney - fvol_filtrate - fvol_gut - fvol_plasma) -
      (skinarea * skinthickness) / 1000
    plasma(0) <- CONCbirth * fu * fvol_plasma * bwbirth
    gut(0) <- CONCbirth * kp_gut * fvol_gut * bwbirth
    liver(0) <- CONCbirth * kp_liver * fvol_liver * bwbirth
    fat(0) <- CONCbirth * kp_fat * fvol_fat * bwbirth
    kidney(0) <- CONCbirth * kp_kidney * fvol_kidney * bwbirth
    rest(0) <- CONCbirth * kp_rest * VRbirth

    # ---- cumulative oral intake (mass-balance accounting) ---------------
    d/dt(cumdose) <- oralInput + drinkInput

    # ---- observation: total PFHxS concentration in plasma ----------------
    Cc <- CA
    # No residual-error or IIV model: the source is a deterministic PBK model.
  })
}
