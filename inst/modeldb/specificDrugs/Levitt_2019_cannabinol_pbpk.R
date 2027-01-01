Levitt_2019_cannabinol_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body). Human physiologically based pharmacokinetic model",
    "for the highly lipid soluble (HLS) solute cannabinol, as presented in",
    "the PKQuest review of Levitt (2019 ADMET DMPK). Thirteen well-stirred,",
    "flow-limited tissue compartments (liver, intestine [paper's 'portal'],",
    "kidney, brain, heart, muscle, skin, other [paper's 'other' + 'tendon'",
    "connective tissue lumped], two parallel adipose compartments of equal",
    "weight but different perfusion [paper's 'adipose' and 'adipose 2'],",
    "lung, plus venous and arterial blood) use the PKQuest standard-human",
    "physiology (organ weights, blood flows, and fraction lipid from",
    "Table 1 for a 70-kg reference). Tissue/blood partition coefficients",
    "are computed at run time from Eq. (3) using each organ's lipid",
    "fraction (Table 1), the cannabinol oil/water partition",
    "P_L/W = 200000, and the fitted blood fat fraction fLB = 0.0075.",
    "Hepatic elimination is a single well-stirred apparent clearance",
    "CL = 0.651 * (hepatic-artery + portal-vein flow), reproducing the",
    "paper's fitted fractional liver clearance of 0.651. Only two",
    "solute-specific parameters were adjusted in the paper (the fractional",
    "liver clearance and the blood fat fraction); every other parameter is",
    "the PKQuest default. No IIV or residual-error variance was reported",
    "(a single deterministic fit to the plasma data of Johansson et al.).",
    "All parameters are FIXED at the paper's values."
  )
  reference <- paste(
    "Levitt DG (2019). PKQuest: PBPK modeling of highly lipid soluble and",
    "extracellular solutes. ADMET & DMPK 7(1):56-76.",
    "doi:10.5599/admet.579.",
    "Cannabinol parameters (P_L/W, fractional liver clearance, blood fat",
    "fraction) and the standard-human physiology are from the text and",
    "Table 1; the model is fitted to the cannabinol plasma data of",
    "Johansson E, Agurell S, Hollister LE, Halldin MM (1988). Prolonged",
    "apparent half-life of delta-1-tetrahydrocannabinol in plasma of",
    "chronic marijuana users. J Pharm Pharmacol 40:374-375.",
    sep = " "
  )
  vignette <- "Levitt_2019_PKQuest_HLS_ECS"
  paper_specific_parameters <- c("lf_lipid_blood")

  units <- list(time = "min", dosing = "mg", concentration = "mg/L")
  dosing <- c("venous")

  paper_specific_compartments <- c("adipose_slow")

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed from the model description;
  # units derived from the units block. verified = FALSE means NOT checked
  # against the source paper.
  compartmentData <- list(
    liver = list(analyte = "cannabinol", units = "mg", specimen = "tissue", verified = FALSE),
    intestine = list(analyte = "cannabinol", units = "mg", specimen = "tissue", verified = FALSE),
    kidney = list(analyte = "cannabinol", units = "mg", specimen = "tissue", verified = FALSE),
    brain = list(analyte = "cannabinol", units = "mg", specimen = "tissue", verified = FALSE),
    heart = list(analyte = "cannabinol", units = "mg", specimen = "tissue", verified = FALSE),
    muscle = list(analyte = "cannabinol", units = "mg", specimen = "tissue", verified = FALSE),
    skin = list(analyte = "cannabinol", units = "mg", specimen = "tissue", verified = FALSE),
    other = list(analyte = "cannabinol", units = "mg", specimen = "tissue", verified = FALSE),
    adipose = list(analyte = "cannabinol", units = "mg", specimen = "tissue", verified = FALSE),
    adipose_slow = list(analyte = "cannabinol", units = "mg", specimen = "tissue", verified = FALSE),
    lung = list(analyte = "cannabinol", units = "mg", specimen = "tissue", verified = FALSE),
    arterial = list(analyte = "cannabinol", units = "mg", specimen = "whole blood", verified = FALSE),
    venous = list(analyte = "cannabinol", units = "mg", specimen = "whole blood", verified = FALSE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = "adults",
    disease_state = paste(
      "Standard 70-kg human (PKQuest reference physiology, Table 1). The",
      "cannabinol fit reproduces the plasma concentration-time data of",
      "Johansson et al. 1988 following intravenous cannabinol; the PKQuest",
      "review (Levitt 2019) reports a single deterministic PBPK fit, not a",
      "population analysis."
    ),
    dose_range = paste(
      "Intravenous cannabinol (Johansson et al. 1988). Dose and infusion",
      "duration are set by the user via the event table; the model is",
      "linear so the absolute dose only scales concentrations."
    ),
    notes = paste(
      "Highly lipid soluble (HLS) solute: with P_L/W = 200000 the",
      "adipose/blood partition is near its maximum fLAdipose/fLBlood",
      "(Eq. 5), so the adipose tissue dominates distribution and the",
      "whole-body washout is governed by the adipose perfusion",
      "heterogeneity (two adipose compartments, Table 1) and the liver",
      "clearance. Table 1 lists a 20 percent-fat standard human in its",
      "caption but the tabulated adipose weights (8.758 kg each) give a",
      "25 percent fat fraction; the tabulated weights are used."
    )
  )

  ini({
    # ---- Solute-specific parameters (FIXED at the paper's values) ----

    # Oil/water (lipid/water) partition coefficient P_L/W for cannabinol.
    # Levitt 2019 text: cannabinol has "a very high oil/water partition of
    # about 200,000" (entered in the PKQuest "Kfwat" box, Fig. 5). Enters
    # the HLS partition Eq. (3).
    lkp_lipid_water <- fixed(log(200000))
    label("Cannabinol lipid/water partition coefficient P_L/W (unitless)")

    # Blood (plasma) fat fraction fLB. One of only two adjustable
    # parameters in the paper; Levitt 2019 text: cannabinol fit used a
    # "blood fat fraction (0.0075)". Overrides the Table 1 default of
    # 0.015. Enters the denominator of Eq. (3).
    lf_lipid_blood <- fixed(log(0.0075))
    label("Blood fat fraction fLB (unitless)")

    # Fractional liver clearance: fraction of total liver inflow (hepatic
    # artery + portal vein) extracted per pass. Levitt 2019 text: the only
    # other adjustable parameter for cannabinol was "the fractional liver
    # clearance (0.651)".
    lfrac_liver_clearance <- fixed(log(0.651))
    label("Fractional liver clearance; fraction of liver + portal inflow extracted per pass (unitless)")

    # No residual-error variance is reported (a single deterministic PBPK
    # fit). propSd is fixed at 0 so the packaged model is purely
    # deterministic; see the vignette Assumptions and deviations section.
    propSd <- fixed(0)
    label("Proportional residual error; not reported (fraction)")
  })

  model({
    # ---- PKQuest standard-human physiology (70-kg reference, Table 1) ----
    # Organ weights (kg), Table 1 column "Weight (kg)". The paper's
    # "tendon" (3.0 kg) is lumped into "other" (5.522 kg) because both
    # share the same lipid fraction (0.0136); likewise their blood flows
    # are summed. Bone (Table 1, perfusion 0) is inert and omitted.
    v_liver <- 1.8
    v_intestine <- 1.5 # paper's "portal"
    v_kidney <- 0.31
    v_brain <- 1.4
    v_heart <- 0.33
    v_muscle <- 26.0
    v_skin <- 2.6
    v_other <- 5.522 + 3.0 # "other" + "tendon" lumped
    v_adipose <- 8.758 # Table 1 "adipose"
    v_adipose_slow <- 8.758 # Table 1 "adipose 2"
    v_lung <- 0.536
    v_venous <- 4.29
    v_arterial <- 1.21

    # Organ blood flows (L/min) = Table 1 perfusion (L/min/kg) * weight.
    # Hepatic artery = liver perfusion; portal vein = intestine perfusion.
    q_liver <- 0.25 * 1.8 # 0.45 hepatic artery
    q_intestine <- 0.75 * 1.5 # 1.125 portal vein
    q_kidney <- 4.0 * 0.31 # 1.24
    q_brain <- 0.56 * 1.4 # 0.784
    q_heart <- 0.8 * 0.33 # 0.264
    q_muscle <- 0.0225 * 26.0 # 0.585
    q_skin <- 0.1 * 2.6 # 0.26
    q_other <- 0.02 * 5.522 + 0.01 * 3.0 # 0.110 + 0.03 ("other" + "tendon")
    q_adipose <- 0.074 * 8.758 # 0.648
    q_adipose_slow <- 0.01408 * 8.758 # 0.1233

    # Lung receives the full cardiac output (Table 1 lists perfusion -1 as
    # a flag); cardiac output is the sum of the parallel arterial-side
    # tissue flows (the portal flow reaches the liver and returns venously,
    # so it is counted once, via q_intestine).
    co <- q_liver + q_intestine + q_kidney + q_brain + q_heart +
      q_muscle + q_skin + q_other + q_adipose + q_adipose_slow
    q_lung <- co

    # ---- HLS tissue/blood partition coefficients, Eq. (3) ----
    # K_i = (1 - fL_i + PLW * fL_i) / (1 - fLB + PLW * fLB), with fL_i the
    # Table 1 lipid fraction of organ i and fLB the blood fat fraction.
    plw <- exp(lkp_lipid_water)
    flb <- exp(lf_lipid_blood)
    kden <- 1 - flb + plw * flb
    kp_liver <- (1 - 0.02 + plw * 0.02) / kden
    kp_intestine <- (1 - 0.016 + plw * 0.016) / kden
    kp_kidney <- (1 - 0.0136 + plw * 0.0136) / kden
    kp_brain <- (1 - 0.0176 + plw * 0.0176) / kden
    kp_heart <- (1 - 0.0136 + plw * 0.0136) / kden
    kp_muscle <- (1 - 0.0136 + plw * 0.0136) / kden
    kp_skin <- (1 - 0.0136 + plw * 0.0136) / kden
    kp_other <- (1 - 0.0136 + plw * 0.0136) / kden
    kp_adipose <- (1 - 0.8 + plw * 0.8) / kden
    kp_lung <- (1 - 0.0136 + plw * 0.0136) / kden

    # ---- Apparent hepatic clearance ----
    # CL = fractional liver clearance * total liver inflow (hepatic artery
    # + portal vein); well-stirred well-mixed single-tank liver.
    frac_liver_clearance <- exp(lfrac_liver_clearance)
    cl_apparent <- frac_liver_clearance * (q_liver + q_intestine)

    # ---- Blood-side concentrations (mg/L) ----
    c_venous <- venous / v_venous
    c_arterial <- arterial / v_arterial
    c_liver <- liver / v_liver
    c_intestine <- intestine / v_intestine
    c_kidney <- kidney / v_kidney
    c_brain <- brain / v_brain
    c_heart <- heart / v_heart
    c_muscle <- muscle / v_muscle
    c_skin <- skin / v_skin
    c_other <- other / v_other
    c_adipose <- adipose / v_adipose
    c_adipose_slow <- adipose_slow / v_adipose_slow
    c_lung <- lung / v_lung

    # ---- Flow-limited well-mixed tissue ODEs (Eq. 1 with Eq. 2 volume) ----
    # dA_i/dt = Q_i * (c_arterial - c_tissue_i / Kp_i); the effluent blood
    # concentration leaving organ i is c_tissue_i / Kp_i.
    d/dt(kidney) <- q_kidney * (c_arterial - c_kidney / kp_kidney)
    d/dt(brain) <- q_brain * (c_arterial - c_brain / kp_brain)
    d/dt(heart) <- q_heart * (c_arterial - c_heart / kp_heart)
    d/dt(muscle) <- q_muscle * (c_arterial - c_muscle / kp_muscle)
    d/dt(skin) <- q_skin * (c_arterial - c_skin / kp_skin)
    d/dt(other) <- q_other * (c_arterial - c_other / kp_other)
    d/dt(adipose) <- q_adipose * (c_arterial - c_adipose / kp_adipose)
    d/dt(adipose_slow) <-
      q_adipose_slow * (c_arterial - c_adipose_slow / kp_adipose)

    # Intestine (paper's "portal") drains via the portal vein into the
    # liver; its effluent blood concentration is c_intestine / kp_intestine.
    d/dt(intestine) <- q_intestine * (c_arterial - c_intestine / kp_intestine)

    # Liver receives hepatic-artery inflow (q_liver at c_arterial) and
    # portal-vein inflow (q_intestine at the intestine effluent); outflow
    # and elimination act on the liver effluent c_liver / kp_liver.
    d/dt(liver) <-
      q_liver * c_arterial +
      q_intestine * (c_intestine / kp_intestine) -
      (q_liver + q_intestine) * (c_liver / kp_liver) -
      cl_apparent * (c_liver / kp_liver)

    # Lung receives the full venous return (q_lung at c_venous) and returns
    # to the arterial pool.
    d/dt(lung) <- q_lung * (c_venous - c_lung / kp_lung)

    # Arterial pool: pulmonary-vein inflow minus arterial outflow.
    d/dt(arterial) <-
      q_lung * (c_lung / kp_lung) -
      q_lung * c_arterial

    # Venous pool: sum of tissue effluent returns minus lung inflow. The
    # liver returns (q_liver + q_intestine) at c_liver / kp_liver.
    d/dt(venous) <-
      q_kidney * (c_kidney / kp_kidney) +
      q_brain * (c_brain / kp_brain) +
      q_heart * (c_heart / kp_heart) +
      q_muscle * (c_muscle / kp_muscle) +
      q_skin * (c_skin / kp_skin) +
      q_other * (c_other / kp_other) +
      q_adipose * (c_adipose / kp_adipose) +
      q_adipose_slow * (c_adipose_slow / kp_adipose) +
      (q_liver + q_intestine) * (c_liver / kp_liver) -
      q_lung * c_venous

    # ---- Observation: arterial plasma cannabinol concentration ----
    Cc <- c_arterial
    Cc ~ prop(propSd)
  })
}
