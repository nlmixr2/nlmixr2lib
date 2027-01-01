Levitt_2004_ethanol_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, PKQuest). Human 14-compartment perfusion-limited",
    "whole-body and antecubital-vein ('arm') physiologically based",
    "pharmacokinetic model for intravenous ethanol (Levitt 2004 BMC Clin",
    "Pharmacol), fitted to simultaneous radial artery and antecubital vein",
    "whole-blood concentrations from 13 healthy men (Jones et al. 1997; 0.4",
    "g/kg constant 30-min IV infusion). Thirteen whole-body states (venous",
    "and arterial blood plus 11 well-stirred flow-limited tissues: liver,",
    "intestine [paper's 'portal'], muscle, kidney, brain, heart, lung, skin,",
    "tendon, other connective tissue, and adipose; inert bone with zero flow",
    "and zero water omitted) use the PKQuest standardhuman2 physiology",
    "(Levitt 2003 BMC Clin Pharmacol 3:3 Table 6: 70 kg, 20% body lipid =",
    "17.5 kg adipose at 80% lipid, 52.5 kg lean mass, total body water",
    "41.84 L, cardiac output 5.6184 L/min) and free-water mass-balance ODEs",
    "(Levitt 2002 BMC Clin Pharmacol 2:5 Appendix I). Ethanol distributes in",
    "total body water like D2O with an adipose fat/water partition",
    "coefficient Kfwat = 0.051 and saturable Michaelis-Menten hepatic",
    "elimination (Vmax = 2.45331 mmol/min at 70 kg, Km = 0.09569 mmol/L in",
    "free liver water). A 14th paper-specific 'shunt' compartment models",
    "high-flow skin arteriovenous anastomoses (1 L/min/kg = 1 mL/min/g, skin",
    "water fraction 0.70); antecubital vein whole-blood concentration Carm",
    "is the flow-weighted sum of skin (0.25), muscle (0.05), adipose",
    "(0.075), other (0.10), and shunt (0.525) effluent blood (Eqs 1-4).",
    "Dual observations: arterial (Cc) and antecubital vein (Carm) whole",
    "blood (mmol/L). Deterministic mean-data fit with no IIV; placeholder",
    "10% proportional residual SDs are fixed."
  )
  reference <- paste(
    "Levitt DG (2004). Physiologically based pharmacokinetic modeling of",
    "arterial - antecubital vein concentration difference. BMC Clin",
    "Pharmacol 4:2. doi:10.1186/1472-6904-4-2.",
    "PKQuest whole-body ODEs from Levitt DG (2002) BMC Clin Pharmacol 2:5,",
    "doi:10.1186/1472-6904-2-5 (Appendix I); standardhuman2 physiology from",
    "Levitt DG (2003) BMC Clin Pharmacol 3:3, doi:10.1186/1472-6904-3-3",
    "(Table 6). Ethanol data from Jones AW, Norberg A, Hahn RG (1997).",
    "Concentration-time profiles of ethanol in arterial and venous blood and",
    "end-expired breath during and after intravenous infusion. J Forensic",
    "Sci 42:1088-1094.",
    sep = " "
  )
  vignette <- "Levitt_2004_arterial_antecubital_pbpk"
  paper_specific_parameters <- c(
    "lkfwat",
    "f_antecubital_muscle",
    "f_antecubital_skin",
    "f_antecubital_adipose",
    "f_antecubital_other"
  )

  units <- list(time = "min", dosing = "mmol", concentration = "mmol/L")
  dosing <- c("venous")
  paper_specific_compartments <- c("shunt")

  compartmentData <- list(
    muscle = list(analyte = "ethanol", units = "mmol", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "ethanol", units = "mmol", specimen = "tissue", verified = TRUE),
    brain = list(analyte = "ethanol", units = "mmol", specimen = "tissue", verified = TRUE),
    heart = list(analyte = "ethanol", units = "mmol", specimen = "tissue", verified = TRUE),
    skin = list(analyte = "ethanol", units = "mmol", specimen = "tissue", verified = TRUE),
    tendon = list(analyte = "ethanol", units = "mmol", specimen = "tissue", verified = TRUE),
    other = list(analyte = "ethanol", units = "mmol", specimen = "tissue", verified = TRUE),
    adipose = list(analyte = "ethanol", units = "mmol", specimen = "tissue", verified = TRUE),
    intestine = list(analyte = "ethanol", units = "mmol", specimen = "tissue", verified = TRUE),
    liver = list(analyte = "ethanol", units = "mmol", specimen = "tissue", verified = TRUE),
    lung = list(analyte = "ethanol", units = "mmol", specimen = "tissue", verified = TRUE),
    arterial = list(analyte = "ethanol", units = "mmol", specimen = "whole blood", verified = TRUE),
    venous = list(analyte = "ethanol", units = "mmol", specimen = "whole blood", verified = TRUE),
    shunt = list(analyte = "ethanol", units = "mmol", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Total body weight (PKQuest Wtot). Levitt 2004 Fig 2 and Supplement 1",
        "set Wtot = 70 kg (arbitrary because ethanol dose 0.4 g/kg = 608 mmol",
        "per 70 kg is weight-normalized; Jones et al. 1997 cohort mean weight",
        "was 77 kg). Adipose weight is WT * (BODYFAT_PCT / 100) / 0.80 and",
        "non-adipose lean organ weights, lean blood flows, and hepatic Vmax",
        "scale proportionally by (WT - v_adipose) / 52.5 kg."
      ),
      source_name = "Wtot"
    ),
    BODYFAT_PCT = list(
      description = "Percent total body lipid (whole-body fat fraction)",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Total body lipid percentage (PKQuest Fat * 100). Levitt 2003 Table 6",
        "(PMC194216) defines the 70 kg standard human at 20% total body lipid",
        "(14 kg lipid = 17.5 kg adipose tissue at 80% lipid content, plus 52.5",
        "kg non-adipose mass). Levitt 2004 Fig 2 and Supplement 1 set Fat =",
        "0.2 (BODYFAT_PCT = 20%) for healthy men. Units: percent, 0-100."
      ),
      source_name = "Fat"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 13L,
    n_studies = 1L,
    age_range = "mean 31 years",
    weight_range = "mean 77 kg (modeled at reference 70 kg for weight-normalized dose)",
    sex_female_pct = 0,
    disease_state = paste(
      "Healthy adult men (control arm without hand heating or cooling from",
      "Jones et al. 1997). Simultaneous radial artery and large cubital vein",
      "blood samples."
    ),
    dose_range = "0.4 g/kg (608 mmol per 70 kg) constant 30-min IV infusion",
    regions = "Sweden (Jones et al. 1997)",
    notes = paste(
      "Mean arterial and antecubital vein concentration-time profiles",
      "digitized from Jones et al. 1997 and modeled as one average subject.",
      "Whole-body physiology is inherited from PKQuest standardhuman2 (Levitt",
      "2003 Table 6); standard-arm flow fractions are from Levitt 2004 Fig 1."
    )
  )

  ini({
    # ---- Ethanol-specific parameters (Levitt 2004 Methods, Fig 2, Supp 1) --
    lvmax <- log(2.45331); label("Maximum hepatic ethanol elimination rate Vmax at 70 kg reference (mmol/min)") # Levitt 2004 Methods (2.45 mmol/min/70 kg), Fig 2 and Supp 1 (Vm[liver] := 2.45331; fitted)
    lkm <- log(0.09569); label("Michaelis-Menten constant Km for hepatic ethanol metabolism in free liver water (mmol/L)") # Levitt 2004 Methods (0.096 mmol/L), Fig 2 and Supp 1 (Km[liver] := 0.09569; fitted)
    lkfwat <- fixed(log(0.051)); label("Ethanol fat-to-water partition coefficient Kfwat (unitless)") # Levitt 2004 Methods and Fig 2 (Kfwat := 0.051 from ref [19]; Supp 1 draft lists 0.074)

    # ---- Standard-arm antecubital vein parameters (Levitt 2004 Fig 1, Results) --
    f_antecubital_muscle <- fixed(0.05); label("Fraction of antecubital vein blood flow draining skeletal muscle (fraction)") # Levitt 2004 Fig 1 and Results ('standard arm' frmuscle = 0.05)
    f_antecubital_skin <- fixed(0.25); label("Fraction of antecubital vein blood flow draining skin (fraction)") # Levitt 2004 Fig 1 and Results ('standard arm' frskin = 0.25)
    f_antecubital_adipose <- fixed(0.075); label("Fraction of antecubital vein blood flow draining adipose tissue (fraction)") # Levitt 2004 Fig 1 and Results ('standard arm' fradipose = 0.075)
    f_antecubital_other <- fixed(0.10); label("Fraction of antecubital vein blood flow draining other connective tissue (fraction)") # Levitt 2004 Fig 1 and Results ('standard arm' frother = 0.1)
    lq_shunt_per_kg <- fixed(log(1.0)); label("Arteriovenous shunt blood flow per unit shunt tissue mass, 1/vshunt (L/min/kg)") # Levitt 2004 Results ('vshunt = 1 ml/min/gm' = 1 L/min/kg)

    # ---- Residual error placeholders (deterministic mean-data fit) ---------
    propSd <- fixed(0.10); label("Proportional residual error for arterial whole blood; not published, assumed placeholder (fraction)") # Not reported in Levitt 2004; assumed placeholder
    propSd_Carm <- fixed(0.10); label("Proportional residual error for antecubital vein whole blood; not published, assumed placeholder (fraction)") # Not reported in Levitt 2004; assumed placeholder
  })

  model({
    # ---- 1. PKQuest standardhuman2 physiology (Levitt 2003 Table 6) --------
    # Reference 70 kg human at 20% body lipid (14 kg lipid = 17.5 kg adipose
    # at 80% lipid fraction; 52.5 kg non-adipose lean mass; TBW = 41.84 L).
    # Bone (4 kg, Q = 0, water = 0) is inert and omitted as an ODE state.
    rho_b <- 1.05          # blood density (kg/L)
    wfract_b <- 0.82       # blood water fraction (L/kg), Levitt 2003 Table 6
    bf <- rho_b * wfract_b # L blood water per L whole blood

    v_adipose <- WT * BODYFAT_PCT * 0.01 / 0.80
    lean_scale <- (WT - v_adipose) / 52.5

    # Organ wet weights (kg) scaled to individual lean/adipose mass
    v_arterial <- 1.1 * lean_scale
    v_venous <- 4.4 * lean_scale
    v_liver <- 1.8 * lean_scale
    v_intestine <- 1.5 * lean_scale
    v_muscle <- 26.0 * lean_scale
    v_kidney <- 0.31 * lean_scale
    v_brain <- 1.4 * lean_scale
    v_heart <- 0.33 * lean_scale
    v_lung <- 0.536 * lean_scale
    v_skin <- 2.6 * lean_scale
    v_tendon <- 3.0 * lean_scale
    v_other <- 5.524 * lean_scale

    # Unpack ethanol-specific parameters
    vmax <- exp(lvmax) * lean_scale
    km <- exp(lkm)
    kfwat <- exp(lkfwat)
    q_shunt_per_kg <- exp(lq_shunt_per_kg)

    # Effective water distribution volumes V_i * (wfract_i / fw_i) (L)
    # Ethanol distributes in water (fw = 1) except adipose where lipid = 0.80
    # adds 0.80 * Kfwat to the 0.20 water fraction.
    vw_arterial <- v_arterial * wfract_b
    vw_venous <- v_venous * wfract_b
    vw_liver <- v_liver * 0.70
    vw_intestine <- v_intestine * 0.78
    vw_muscle <- v_muscle * 0.78
    vw_kidney <- v_kidney * 0.80
    vw_brain <- v_brain * 0.80
    vw_heart <- v_heart * 0.80
    vw_lung <- v_lung * 0.80
    vw_skin <- v_skin * 0.70
    vw_tendon <- v_tendon * 0.85
    vw_other <- v_other * 0.85
    vw_adipose <- v_adipose * (0.20 + 0.80 * kfwat)

    # Reference 1 kg shunt tissue with skin water fraction (0.70 L/kg);
    # scaling cancels in c_shunt = shunt / vw_shunt (Levitt 2004 Eq 2).
    vw_shunt <- 1.0 * 0.70

    # Blood water convective flows rho_b * F_i * wfract_b (L water/min)
    qw_liver <- 0.45 * lean_scale * bf
    qw_intestine <- 1.125 * lean_scale * bf
    qw_muscle <- 0.585 * lean_scale * bf
    qw_kidney <- 1.24 * lean_scale * bf
    qw_brain <- 0.784 * lean_scale * bf
    qw_heart <- 0.264 * lean_scale * bf
    qw_skin <- 0.26 * lean_scale * bf
    qw_tendon <- 0.03 * lean_scale * bf
    qw_other <- 0.1104 * lean_scale * bf
    qw_adipose <- 0.044 * v_adipose * bf
    qw_lung <- qw_liver + qw_intestine + qw_muscle + qw_kidney + qw_brain +
      qw_heart + qw_skin + qw_tendon + qw_other + qw_adipose
    qw_shunt <- q_shunt_per_kg * 1.0 * bf

    # ---- 2. Free water concentrations (mmol/L water) -----------------------
    c_arterial <- arterial / vw_arterial
    c_venous <- venous / vw_venous
    c_liver <- liver / vw_liver
    c_intestine <- intestine / vw_intestine
    c_muscle <- muscle / vw_muscle
    c_kidney <- kidney / vw_kidney
    c_brain <- brain / vw_brain
    c_heart <- heart / vw_heart
    c_lung <- lung / vw_lung
    c_skin <- skin / vw_skin
    c_tendon <- tendon / vw_tendon
    c_other <- other / vw_other
    c_adipose <- adipose / vw_adipose
    c_shunt <- shunt / vw_shunt

    # ---- 3. Flow-limited well-stirred ODEs (Levitt 2002 App I, 2004 Eq 2) --
    d/dt(muscle) <- qw_muscle * (c_arterial - c_muscle)
    d/dt(kidney) <- qw_kidney * (c_arterial - c_kidney)
    d/dt(brain) <- qw_brain * (c_arterial - c_brain)
    d/dt(heart) <- qw_heart * (c_arterial - c_heart)
    d/dt(skin) <- qw_skin * (c_arterial - c_skin)
    d/dt(tendon) <- qw_tendon * (c_arterial - c_tendon)
    d/dt(other) <- qw_other * (c_arterial - c_other)
    d/dt(adipose) <- qw_adipose * (c_arterial - c_adipose)
    d/dt(intestine) <- qw_intestine * (c_arterial - c_intestine)
    d/dt(liver) <- qw_liver * c_arterial + qw_intestine * c_intestine -
      (qw_liver + qw_intestine) * c_liver - vmax * c_liver / (km + c_liver)
    d/dt(lung) <- qw_lung * (c_venous - c_lung)
    d/dt(arterial) <- qw_lung * (c_lung - c_arterial)
    d/dt(venous) <- qw_muscle * c_muscle + qw_kidney * c_kidney +
      qw_brain * c_brain + qw_heart * c_heart + qw_skin * c_skin +
      qw_tendon * c_tendon + qw_other * c_other + qw_adipose * c_adipose +
      (qw_liver + qw_intestine) * c_liver - qw_lung * c_venous
    d/dt(shunt) <- qw_shunt * (c_arterial - c_shunt)

    # ---- 4. Observations: arterial (Cc) & antecubital vein (Carm) whole blood --
    # Flow-weighted arm effluent (Levitt 2004 Eq 4); fr_shunt completes sum = 1.
    fr_shunt <- 1 - f_antecubital_muscle - f_antecubital_skin - f_antecubital_adipose - f_antecubital_other
    c_arm <- f_antecubital_skin * c_skin + f_antecubital_muscle * c_muscle + f_antecubital_other * c_other +
      f_antecubital_adipose * c_adipose + fr_shunt * c_shunt

    # Convert free water concentration to whole-blood concentration (concunit = 2)
    Cc <- bf * c_arterial
    Carm <- bf * c_arm

    Cc ~ prop(propSd)
    Carm ~ prop(propSd_Carm)
  })
}
