Levitt_2002_propranolol_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, PKQuest, perfusion-rate-limited). Human",
    "physiologically based pharmacokinetic model for propranolol",
    "(Levitt 2002 BMC Clin Pharmacol), the worked example introducing",
    "the PKQuest Maple program. Eleven flow-limited well-stirred tissues",
    "(liver, intestine [paper's 'portal' splanchnic bed], kidney, muscle,",
    "brain, heart, lung, skin, adipose [paper's 'fat'/'lipid'], a lumped",
    "'other', and bone) are strung between venous and arterial blood",
    "pools; the intestine (portal) drains into the liver through the",
    "portal vein and the liver is entered additionally by the hepatic",
    "artery, so the whole splanchnic bed leaves through the hepatic vein.",
    "Elimination is linear hepatic metabolism set by the paper's",
    "intrinsic liver clearance Tclr = 52 L/min (acting on the free-water",
    "liver concentration). Tissue distribution is driven by the",
    "measured tissue/plasma partition coefficients (ktiss: 9.67 for most",
    "tissues, 29 for lung, 3.62 for muscle, 2.42 for adipose), the plasma",
    "free fraction freepl = 0.08 and blood/plasma ratio rblpl = 0.85, all",
    "from the paper's prop_iv_fagen procedure; physiology is the PKQuest",
    "standard-human Table 1 (organ weights and blood flows for a 70-kg,",
    "20%-fat reference). The baseline IV parameter set (Fagan et al.",
    "1 min-to-8 h data, Fig 2) is encoded. No IIV or residual-error model",
    "was reported (deterministic fit to mean data); all parameters are",
    "FIXED at the paper's values.",
    sep = " "
  )
  reference <- paste(
    "Levitt DG. PKQuest: a general physiologically based pharmacokinetic",
    "model. Introduction and application to propranolol. BMC Clin",
    "Pharmacol. 2002;2:5. doi:10.1186/1472-6904-2-5. PMID 12182760.",
    "PMCID PMC126244. Structural equations from the Appendix (eqs 3, 4,",
    "11, 14); propranolol-specific parameters from the prop_iv_fagen",
    "procedure (paper Results); standard-human physiology from Table 1.",
    "IV baseline fitted to the propranolol data of Fagan TC et al. 1985",
    "(cited as ref 24).",
    sep = " "
  )
  vignette <- "Levitt_2002_propranolol_pbpk"
  units <- list(time = "min", dosing = "mg", concentration = "mg/L")

  # Propranolol enters the venous blood for an IV dose; the liver is a
  # second dosable compartment for the paper's oral route (PO absorption
  # goes directly into the portal vein / liver, Appendix section II).
  # Both are outside the auto-detected depot/central set, so they are
  # declared explicitly.
  dosing <- c("venous", "liver")

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte from the drug; units from the units block;
  # venous/arterial hold whole blood (the PKQuest vascular compartments),
  # the observable being venous plasma = c_venous / rblpl. verified = FALSE
  # means the matrix label is inferred from the model structure, not an
  # explicit per-state annotation in the source.
  paper_specific_parameters <- c(
    "fperkg_adipose",
    "fperkg_bone",
    "fperkg_brain",
    "fperkg_heart",
    "fperkg_intestine",
    "fperkg_kidney",
    "fperkg_liver",
    "fperkg_muscle",
    "fperkg_other",
    "fperkg_skin",
    "lclint_liver",
    "v_adipose_ref",
    "v_bone_ref",
    "v_heart_ref",
    "v_intestine_ref",
    "v_kidney_ref",
    "v_lung_ref",
    "v_muscle_ref",
    "v_skin_ref"
  )

  compartmentData <- list(
    liver = list(analyte = "propranolol", units = "mg", specimen = "tissue", verified = FALSE),
    intestine = list(analyte = "propranolol", units = "mg", specimen = "tissue", verified = FALSE),
    kidney = list(analyte = "propranolol", units = "mg", specimen = "tissue", verified = FALSE),
    muscle = list(analyte = "propranolol", units = "mg", specimen = "tissue", verified = FALSE),
    brain = list(analyte = "propranolol", units = "mg", specimen = "tissue", verified = FALSE),
    heart = list(analyte = "propranolol", units = "mg", specimen = "tissue", verified = FALSE),
    lung = list(analyte = "propranolol", units = "mg", specimen = "tissue", verified = FALSE),
    skin = list(analyte = "propranolol", units = "mg", specimen = "tissue", verified = FALSE),
    adipose = list(analyte = "propranolol", units = "mg", specimen = "tissue", verified = FALSE),
    other = list(analyte = "propranolol", units = "mg", specimen = "tissue", verified = FALSE),
    bone = list(analyte = "propranolol", units = "mg", specimen = "tissue", verified = FALSE),
    venous = list(analyte = "propranolol", units = "mg", specimen = "whole blood", verified = FALSE),
    arterial = list(analyte = "propranolol", units = "mg", specimen = "whole blood", verified = FALSE)
  )

  # No covariates: a single standard-human reference (70 kg, 20% fat).
  # Body weight is carried as the system constant `bw`; the paper's dose
  # is weight-scaled (mg/kg) and the structural model is linear, so the
  # venous-plasma profile for a mg/kg dose is approximately weight
  # invariant. See vignette for the Fagan dosing.
  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "young normal adult males",
    weight_range = "60-90 kg (Fagan et al. IV data; the fit uses the mean plasma profile)",
    sex_female_pct = 0,
    disease_state = paste(
      "Healthy young adult males. The IV baseline parameter set is fit to",
      "the mean plasma propranolol concentrations (1 minute to 8 hours)",
      "after a 0.05 mg/kg dose infused at 1 mg/min in 6 subjects (Fagan",
      "et al., paper ref 24). The paper also analyses simultaneous IV/PO",
      "data (Olanoff et al., ref 5) and a slow-release form (Takahashi et",
      "al., ref 25); those use the same structural model with adjusted",
      "portal flow / liver clearance (see vignette)."
    ),
    dose_range = paste(
      "IV: 0.05 mg/kg infused at 1 mg/min (Fagan baseline). Oral",
      "scenarios: 60-80 mg (Olanoff, Takahashi). The baseline model",
      "encoded here is the IV standard-human set."
    ),
    regions = "USA",
    notes = paste(
      "PKQuest standard-human physiology (Table 1: organ weights and",
      "blood flows for a 70-kg, 20%-fat reference). The model is",
      "perfusion-rate-limited (propranolol is flow limited: fclear = 1",
      "for every tissue, so the blood leaving each tissue is in",
      "equilibrium with the tissue). Linear plasma and tissue binding",
      "(propranolol binding does not saturate below ~200 mg/day). Linear",
      "liver metabolism (intrinsic clearance Tclr). No pulmonary",
      "exchange (propranolol is non-volatile). The plasma water fraction",
      "(watfrpl), needed only to convert Levitt's free-water intrinsic",
      "clearance to a clearance on the free effluent-plasma",
      "concentration, is set to the standard physiological value 0.93",
      "(not printed in the paper; see vignette Assumptions and",
      "deviations). All parameters are FIXED at the paper's values."
    )
  )

  ini({
    # ================= Standard-human physiology (Table 1) =================
    # Body weight of the standard human (Table 1 totals to 70 kg).
    bw <- fixed(70); label("Body weight of the standard human (kg)") # Table 1 standard human (70 kg)

    # Reference organ weights (kg) - Table 1 column "Weight (Kg)".
    v_liver_ref     <- fixed(1.8);  label("Liver weight (kg)")                      # Table 1 'Liver' 1.8
    v_intestine_ref <- fixed(1.5);  label("Intestine (portal splanchnic bed) weight (kg)") # Table 1 'Portal' 1.5
    v_kidney_ref    <- fixed(0.31); label("Kidney weight (kg)")                     # Table 1 'Kidney' 0.31
    v_muscle_ref    <- fixed(33.0); label("Muscle weight (kg)")                     # Table 1 'muscle' 33.0
    v_brain_ref     <- fixed(1.4);  label("Brain weight (kg)")                      # Table 1 'brain' 1.4
    v_heart_ref     <- fixed(0.33); label("Heart weight (kg)")                      # Table 1 'heart' 0.33
    v_lung_ref      <- fixed(0.536); label("Lung weight (kg)")                      # Table 1 'lung' 0.536
    v_skin_ref      <- fixed(2.6);  label("Skin weight (kg)")                       # Table 1 'skin' 2.6
    v_adipose_ref   <- fixed(14.0); label("Adipose (fat) weight (kg)")              # Table 1 'fat' 14
    v_other_ref     <- fixed(4.12); label("Lumped 'other' tissue weight (kg)")      # Table 1 'other' 4.12
    v_bone_ref      <- fixed(4.9);  label("Bone weight (kg)")                       # Table 1 'bone' 4.90 (flow 0 -> inert)
    v_venous_ref    <- fixed(4.4);  label("Venous blood weight (kg)")               # Table 1 'Vein' 4.4
    v_arterial_ref  <- fixed(1.1);  label("Arterial blood weight (kg)")             # Table 1 'Artery' 1.1

    # Reference organ blood flows per kg of organ (L/min/kg) - Table 1
    # column "Blood Flow (lit/min/Kg)". For the liver the entry is the
    # hepatic-artery perfusion; for the intestine it is the portal-vein
    # perfusion that enters the liver.
    fperkg_liver     <- fixed(0.25);   label("Hepatic-artery perfusion per kg liver (L/min/kg)")     # Table 1 'Liver' 0.25 (hepatic artery)
    fperkg_intestine <- fixed(0.75);   label("Portal-vein perfusion per kg intestine (L/min/kg)")    # Table 1 'Portal' 0.75 (portal vein)
    fperkg_kidney    <- fixed(4.0);    label("Kidney perfusion per kg (L/min/kg)")                    # Table 1 'Kidney' 4.0
    fperkg_muscle    <- fixed(0.0266); label("Muscle perfusion per kg (L/min/kg)")                    # Table 1 'muscle' 0.0266
    fperkg_brain     <- fixed(0.56);   label("Brain perfusion per kg (L/min/kg)")                     # Table 1 'brain' 0.56
    fperkg_heart     <- fixed(0.8);    label("Heart perfusion per kg (L/min/kg)")                     # Table 1 'heart' 0.8
    fperkg_skin      <- fixed(0.12);   label("Skin perfusion per kg (L/min/kg)")                      # Table 1 'skin' 0.12
    fperkg_adipose   <- fixed(0.056);  label("Adipose perfusion per kg (L/min/kg)")                   # Table 1 'fat' 0.056
    fperkg_other     <- fixed(0.054);  label("Lumped 'other' perfusion per kg (L/min/kg)")            # Table 1 'other' 0.054
    fperkg_bone      <- fixed(0.0);    label("Bone perfusion per kg (L/min/kg)")                       # Table 1 'bone' 0.0

    # ================= Compound-specific parameters =================
    # Tissue/plasma partition coefficients (ktiss); the equilibrium ratio
    # of tissue to plasma concentration. The paper sets ktiss = 9.67 for
    # all tissues, then overrides lung, muscle and adipose (prop_iv_fagen
    # lines 9-14). kp_rest covers liver, intestine, kidney, brain, heart,
    # skin, other and bone.
    lkp_rest    <- fixed(log(9.67)); label("Tissue/plasma partition coefficient, generic tissues (unitless)") # prop_iv_fagen ktiss[i] = 9.67 (all organs)
    lkp_lung    <- fixed(log(29.0)); label("Tissue/plasma partition coefficient, lung (unitless)")             # prop_iv_fagen ktiss[lung] = 29.0
    lkp_muscle  <- fixed(log(3.62)); label("Tissue/plasma partition coefficient, muscle (unitless)")           # prop_iv_fagen ktiss[muscle] = 3.62
    lkp_adipose <- fixed(log(2.42)); label("Tissue/plasma partition coefficient, adipose (unitless)")          # prop_iv_fagen ktiss[lipid] = 2.42

    lfup <- fixed(log(0.08)); label("Fraction unbound in plasma (fraction)")   # prop_iv_fagen freepl = 0.08
    lbp  <- fixed(log(0.85)); label("Blood-to-plasma concentration ratio (unitless)") # prop_iv_fagen rblpl = 0.85

    # Intrinsic liver clearance (Tclr), relating the rate of metabolism to
    # the free-water liver concentration (Q_liver = Tclr * c_free_water).
    lclint_liver <- fixed(log(52.0)); label("Intrinsic liver clearance on free-water concentration (L/min)") # prop_iv_fagen Tclr[liver] = 52

    # Residual error - the paper reports no residual-error model
    # (deterministic fit to mean plasma data). propSd is a placeholder so
    # downstream stochastic simulations have a residual term; it is NOT a
    # paper value. See vignette Assumptions and deviations.
    propSd <- fixed(0.1); label("Proportional residual error placeholder; not reported by the paper (fraction)") # placeholder (no RUV reported)
  })

  model({
    # ================= Derived physiology =================
    # Organ weights (kg). Carried as bw * (reference weight / 70) so a
    # user may rescale the standard human by setting bw; at bw = 70 these
    # equal the Table 1 weights exactly.
    v_liver     <- bw * v_liver_ref / 70
    v_intestine <- bw * v_intestine_ref / 70
    v_kidney    <- bw * v_kidney_ref / 70
    v_muscle    <- bw * v_muscle_ref / 70
    v_brain     <- bw * v_brain_ref / 70
    v_heart     <- bw * v_heart_ref / 70
    v_lung      <- bw * v_lung_ref / 70
    v_skin      <- bw * v_skin_ref / 70
    v_adipose   <- bw * v_adipose_ref / 70
    v_other     <- bw * v_other_ref / 70
    v_bone      <- bw * v_bone_ref / 70
    v_venous    <- bw * v_venous_ref / 70
    v_arterial  <- bw * v_arterial_ref / 70

    # Organ blood flows (L/min) = organ weight * perfusion per kg
    # (Table 1). q_ha is the hepatic-artery flow entering the liver;
    # q_intestine is the portal-vein flow draining the splanchnic bed
    # into the liver.
    q_ha        <- v_liver     * fperkg_liver
    q_intestine <- v_intestine * fperkg_intestine
    q_kidney    <- v_kidney    * fperkg_kidney
    q_muscle    <- v_muscle    * fperkg_muscle
    q_brain     <- v_brain     * fperkg_brain
    q_heart     <- v_heart     * fperkg_heart
    q_skin      <- v_skin      * fperkg_skin
    q_adipose   <- v_adipose   * fperkg_adipose
    q_other     <- v_other     * fperkg_other
    q_bone      <- v_bone      * fperkg_bone

    # Total hepatic outflow (hepatic vein) = hepatic artery + portal vein.
    q_hepatic <- q_ha + q_intestine

    # Cardiac output = sum of the arterial-side tissue flows; the lung
    # receives the full venous return. (Table 1's nominal lung perfusion
    # is not used: the series-connected lung carries the cardiac output.)
    q_lung <-
      q_ha + q_intestine + q_kidney + q_muscle + q_brain +
      q_heart + q_skin + q_adipose + q_other + q_bone

    # ================= Compound parameters =================
    kp_rest    <- exp(lkp_rest)
    kp_lung    <- exp(lkp_lung)
    kp_muscle  <- exp(lkp_muscle)
    kp_adipose <- exp(lkp_adipose)
    fup        <- exp(lfup)
    bp         <- exp(lbp)
    clint_liver       <- exp(lclint_liver)

    # Plasma water fraction (liters water per liter plasma). Physiological
    # constant used only to convert Levitt's intrinsic clearance (defined
    # on the free-WATER concentration) to a clearance on the free
    # effluent-PLASMA concentration. Not printed in Levitt 2002; set to
    # the standard value. See vignette Assumptions and deviations.
    watfrpl <- 0.93

    # Metabolic clearance acting on the free effluent-plasma concentration
    # leaving the liver: Levitt's metabolism rate is Tclr * c_free_water,
    # and c_free_water = (free effluent-plasma conc) / watfrpl, so the
    # clearance on the free effluent-plasma concentration is Tclr/watfrpl.
    cl_liver_free <- clint_liver / watfrpl

    # ================= Concentrations (mg/L) =================
    # Tissue total concentrations and blood concentrations (amount /
    # volume). The blood concentration in equilibrium with tissue i (the
    # effluent leaving the tissue) is c_i / kp_i * bp.
    c_liver     <- liver     / v_liver
    c_intestine <- intestine / v_intestine
    c_kidney    <- kidney    / v_kidney
    c_muscle    <- muscle    / v_muscle
    c_brain     <- brain     / v_brain
    c_heart     <- heart     / v_heart
    c_lung      <- lung      / v_lung
    c_skin      <- skin      / v_skin
    c_adipose   <- adipose   / v_adipose
    c_other     <- other     / v_other
    c_bone      <- bone      / v_bone
    c_venous    <- venous    / v_venous
    c_arterial  <- arterial  / v_arterial

    # Observable: venous plasma concentration = venous blood / blood:plasma.
    c_venous_plasma <- c_venous / bp

    # Free effluent-plasma concentration leaving the liver (drives the
    # metabolic clearance): (liver effluent plasma conc) * fup.
    cu_liver <- (c_liver / kp_rest) * fup

    # ================= Flow-limited mass balance (mg/min) =================
    # Non-eliminating tissues (paper eq 4 with fclear = 1): the tissue
    # gains arterial blood at c_arterial and loses blood at the effluent
    # concentration c_i / kp_i * bp.
    d/dt(kidney)  <- q_kidney  * (c_arterial - c_kidney  / kp_rest    * bp)
    d/dt(muscle)  <- q_muscle  * (c_arterial - c_muscle  / kp_muscle  * bp)
    d/dt(brain)   <- q_brain   * (c_arterial - c_brain   / kp_rest    * bp)
    d/dt(heart)   <- q_heart   * (c_arterial - c_heart   / kp_rest    * bp)
    d/dt(skin)    <- q_skin    * (c_arterial - c_skin    / kp_rest    * bp)
    d/dt(adipose) <- q_adipose * (c_arterial - c_adipose / kp_adipose * bp)
    d/dt(other)   <- q_other   * (c_arterial - c_other   / kp_rest    * bp)
    d/dt(bone)    <- q_bone    * (c_arterial - c_bone    / kp_rest    * bp) # q_bone = 0 -> inert

    # Intestine (paper's 'portal') receives arterial blood and drains via
    # the portal vein into the liver (its effluent is c_intestine/kp*bp).
    d/dt(intestine) <- q_intestine * (c_arterial - c_intestine / kp_rest * bp)

    # Liver: hepatic artery inflow (q_ha at c_arterial) + portal-vein
    # inflow (q_intestine at the intestine effluent) - hepatic-vein
    # outflow (q_hepatic at the liver effluent) - linear metabolism.
    d/dt(liver) <-
      q_ha        * c_arterial +
      q_intestine * (c_intestine / kp_rest * bp) -
      q_hepatic   * (c_liver / kp_rest * bp) -
      cl_liver_free * cu_liver

    # Lung receives the full venous return (q_lung at c_venous) and
    # returns to the arterial pool.
    d/dt(lung) <- q_lung * (c_venous - c_lung / kp_lung * bp)

    # Arterial blood: pulmonary-vein inflow minus delivery to the tissues.
    d/dt(arterial) <- q_lung * (c_lung / kp_lung * bp) - q_lung * c_arterial

    # Venous blood: sum of the tissue effluents returning to the vein
    # (the liver returns the whole splanchnic bed at q_hepatic; the
    # intestine does not return directly) minus the pulmonary inflow.
    d/dt(venous) <-
      q_kidney  * (c_kidney  / kp_rest    * bp) +
      q_muscle  * (c_muscle  / kp_muscle  * bp) +
      q_brain   * (c_brain   / kp_rest    * bp) +
      q_heart   * (c_heart   / kp_rest    * bp) +
      q_skin    * (c_skin    / kp_rest    * bp) +
      q_adipose * (c_adipose / kp_adipose * bp) +
      q_other   * (c_other   / kp_rest    * bp) +
      q_bone    * (c_bone    / kp_rest    * bp) +
      q_hepatic * (c_liver   / kp_rest    * bp) -
      q_lung    * c_venous

    # ================= Observation =================
    Cc <- c_venous_plasma
    Cc ~ prop(propSd)
  })
}
