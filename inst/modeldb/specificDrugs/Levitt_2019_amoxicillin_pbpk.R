Levitt_2019_amoxicillin_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body). Human physiologically based pharmacokinetic model",
    "for the extracellular (ECS) solute amoxicillin, as presented in the",
    "PKQuest review of Levitt (2019 ADMET DMPK). Extracellular solutes do",
    "not enter cells, so each organ's distribution volume is the plasma",
    "plus interstitial space only. Eleven flow-limited tissue compartments",
    "(liver, intestine [paper's 'portal'], kidney, heart, muscle, skin,",
    "other [paper's 'other' + 'tendon' lumped], two parallel adipose",
    "compartments [paper's 'adipose' and 'adipose 2'], lung, plus venous",
    "and arterial plasma) use the PKQuest standard-human physiology",
    "(Table 1); brain is omitted because its extracellular fraction is 0.",
    "The interstitial/plasma ECS partition K_EC is computed at run time",
    "from Eq. (9) using each organ's interstitial/plasma albumin ratio",
    "KAlb (Table 1) and the fitted free plasma fraction fp = 0.8; the",
    "interstitial volume of each organ is its extracellular fraction times",
    "its non-lipid weight (Table 1). Plasma flows are the Table 1 blood",
    "flows times the plasma fraction (0.595). The only adjustable",
    "parameter is the renal clearance, set to 0.353 of the renal plasma",
    "flow (Fig. 10). Infinite capillary permeability is assumed (Cap perm",
    "= 1.0 for amoxicillin). No IIV or residual-error variance was reported",
    "(a single deterministic fit to the data of Arancibia et al.). All",
    "parameters are FIXED at the paper's values."
  )
  reference <- paste(
    "Levitt DG (2019). PKQuest: PBPK modeling of highly lipid soluble and",
    "extracellular solutes. ADMET & DMPK 7(1):56-76.",
    "doi:10.5599/admet.579.",
    "Amoxicillin parameters (free plasma fraction fp = 0.8, renal clearance",
    "fraction 0.353, infinite capillary permeability) and the",
    "standard-human physiology are from the text, Fig. 10, and Table 1;",
    "the model is fitted to the amoxicillin data of Arancibia A, Guttmann J,",
    "Gonzalez G, Gonzalez C (1980). Absorption and disposition kinetics of",
    "amoxicillin in normal human subjects. Antimicrob Agents Chemother",
    "17:199-202.",
    sep = " "
  )
  vignette <- "Levitt_2019_PKQuest_HLS_ECS"
  units <- list(time = "min", dosing = "mg", concentration = "mg/L")
  dosing <- c("venous")

  paper_specific_compartments <- c("adipose_slow")

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed from the model description;
  # units derived from the units block. verified = FALSE means NOT checked
  # against the source paper.
  compartmentData <- list(
    liver = list(analyte = "amoxicillin", units = "mg", specimen = "tissue", verified = FALSE),
    intestine = list(analyte = "amoxicillin", units = "mg", specimen = "tissue", verified = FALSE),
    kidney = list(analyte = "amoxicillin", units = "mg", specimen = "tissue", verified = FALSE),
    heart = list(analyte = "amoxicillin", units = "mg", specimen = "tissue", verified = FALSE),
    muscle = list(analyte = "amoxicillin", units = "mg", specimen = "tissue", verified = FALSE),
    skin = list(analyte = "amoxicillin", units = "mg", specimen = "tissue", verified = FALSE),
    other = list(analyte = "amoxicillin", units = "mg", specimen = "tissue", verified = FALSE),
    adipose = list(analyte = "amoxicillin", units = "mg", specimen = "tissue", verified = FALSE),
    adipose_slow = list(analyte = "amoxicillin", units = "mg", specimen = "tissue", verified = FALSE),
    lung = list(analyte = "amoxicillin", units = "mg", specimen = "tissue", verified = FALSE),
    arterial = list(analyte = "amoxicillin", units = "mg", specimen = "plasma", verified = FALSE),
    venous = list(analyte = "amoxicillin", units = "mg", specimen = "plasma", verified = FALSE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = "adults",
    disease_state = paste(
      "Standard 70-kg human (PKQuest reference physiology, Table 1). The",
      "amoxicillin fit reproduces the plasma concentration-time data of",
      "Arancibia et al. 1980 following an intravenous bolus; the PKQuest",
      "review (Levitt 2019) reports a single deterministic PBPK fit, not a",
      "population analysis."
    ),
    dose_range = paste(
      "Intravenous amoxicillin (Arancibia et al. 1980). Dose and infusion",
      "duration are set by the user via the event table; the model is",
      "linear so the absolute dose only scales concentrations."
    ),
    notes = paste(
      "Extracellular solute (ECS): distribution is confined to plasma and",
      "interstitial space. Each organ's distribution volume is",
      "V_EC = V_plasma + K_EC * V_interstitial with K_EC from Eq. (9).",
      "Brain is omitted (Table 1 extracellular fraction 0). Plasma flows",
      "are Table 1 blood flows times the plasma fraction 0.595 (equal to",
      "the Table 1 extracellular fraction of blood). Organ vascular plasma",
      "volume is small and is neglected relative to the central (venous +",
      "arterial) plasma pool. Capillary permeability is infinite for",
      "amoxicillin (fp = 0.8 > 0.3), so no permeability limitation (Eq. 11)",
      "is applied."
    )
  )

  ini({
    # ---- Solute-specific parameters (FIXED at the paper's values) ----

    # Free plasma fraction fp (PKQuest "freepl", Fig. 10). Characterizes
    # both plasma and interstitial albumin binding; enters the ECS
    # partition Eq. (9). Levitt 2019 text: amoxicillin fp = 0.8.
    lfu_plasma <- fixed(log(0.8))
    label("Free (unbound) plasma fraction fp (unitless)")

    # Renal clearance as a fraction of the renal plasma flow (PKQuest
    # "Renal Clr", Fig. 10). The only adjustable parameter for amoxicillin.
    # Levitt 2019 text: "the only adjustable parameter is the Renal Clr
    # which is set to 0.353 (the fraction of renal plasma cleared)".
    lfrac_renal_clearance <- fixed(log(0.353))
    label("Renal clearance as a fraction of renal plasma flow (unitless)")

    # No residual-error variance is reported (a single deterministic PBPK
    # fit). propSd is fixed at 0 so the packaged model is purely
    # deterministic; see the vignette Assumptions and deviations section.
    propSd <- fixed(0)
    label("Proportional residual error; not reported (fraction)")
  })

  model({
    # ---- PKQuest standard-human physiology (70-kg reference, Table 1) ----
    # Plasma fraction of blood (= Table 1 extracellular fraction of the
    # vein/artery, 0.595); converts Table 1 blood flows and blood volumes
    # to plasma flows and plasma volumes for the extracellular solute.
    pf <- 0.595

    # Organ blood flows (L/min) = Table 1 perfusion (L/min/kg) * weight.
    q_liver <- 0.25 * 1.8 # 0.45 hepatic artery
    q_intestine <- 0.75 * 1.5 # 1.125 portal vein
    q_kidney <- 4.0 * 0.31 # 1.24
    q_heart <- 0.8 * 0.33 # 0.264
    q_muscle <- 0.0225 * 26.0 # 0.585
    q_skin <- 0.1 * 2.6 # 0.26
    q_other <- 0.02 * 5.522 + 0.01 * 3.0 # 0.110 + 0.03 ("other" + "tendon")
    q_adipose <- 0.074 * 8.758 # 0.648
    q_adipose_slow <- 0.01408 * 8.758 # 0.1233
    # brain (Table 1 perfusion 0.56) has no ODE state: its extracellular
    # fraction is 0, so an ECS cannot distribute into brain interstitium.
    # Brain blood flow is retained in the cardiac output and modelled as a
    # pass-through shunt (arterial -> venous carrying the arterial plasma
    # concentration), which conserves both flow and mass.
    q_brain <- 0.56 * 1.4 # 0.784
    co <- q_liver + q_intestine + q_kidney + q_brain + q_heart + q_muscle +
      q_skin + q_other + q_adipose + q_adipose_slow
    q_lung <- co # lung receives the full cardiac output

    # Plasma flows (L/min).
    fp_liver <- pf * q_liver
    fp_intestine <- pf * q_intestine
    fp_kidney <- pf * q_kidney
    fp_brain <- pf * q_brain # brain pass-through shunt
    fp_heart <- pf * q_heart
    fp_muscle <- pf * q_muscle
    fp_skin <- pf * q_skin
    fp_other <- pf * q_other
    fp_adipose <- pf * q_adipose
    fp_adipose_slow <- pf * q_adipose_slow
    fp_lung <- pf * q_lung

    # ---- ECS interstitial/plasma partition K_EC, Eq. (9) ----
    # K_EC_i = (1 - KAlb_i) * fp + KAlb_i, with KAlb_i the Table 1
    # interstitial/plasma albumin ratio of organ i.
    fu_plasma <- exp(lfu_plasma)
    kec_liver <- (1 - 0.5) * fu_plasma + 0.5
    kec_intestine <- (1 - 0.35) * fu_plasma + 0.35
    kec_kidney <- (1 - 0.35) * fu_plasma + 0.35
    kec_heart <- (1 - 0.5) * fu_plasma + 0.5
    kec_muscle <- (1 - 0.5) * fu_plasma + 0.5
    kec_skin <- (1 - 0.25) * fu_plasma + 0.25
    kec_other <- (1 - 0.25) * fu_plasma + 0.25 # tendon shares KAlb 0.25
    kec_adipose <- (1 - 0.35) * fu_plasma + 0.35
    kec_lung <- (1 - 0.35) * fu_plasma + 0.35

    # ---- Interstitial volumes (L): ECF fraction * non-lipid weight ----
    # V_ECT_i = ECF_i * weight_i * (1 - lipid_i) (Table 1 caption). The
    # paper's "tendon" (ECF 1, weight 3) is lumped into "other".
    vect_liver <- 0.23 * 1.8 * (1 - 0.02)
    vect_intestine <- 0.3 * 1.5 * (1 - 0.016)
    vect_kidney <- 0.165 * 0.31 * (1 - 0.0136)
    vect_heart <- 0.264 * 0.33 * (1 - 0.0136)
    vect_muscle <- 0.15 * 26.0 * (1 - 0.0136)
    vect_skin <- 0.6 * 2.6 * (1 - 0.0136)
    vect_other <- 0.2 * 5.522 * (1 - 0.0136) + 1.0 * 3.0 * (1 - 0.0136)
    vect_adipose <- 1.0 * 8.758 * (1 - 0.8)
    vect_lung <- 0.2 * 0.536 * (1 - 0.0136)

    # ---- ECS distribution volumes V_EC = K_EC * V_interstitial (L) ----
    # Organ vascular plasma volume is neglected (not tabulated); the
    # central plasma pool is the venous + arterial compartments.
    v_liver <- kec_liver * vect_liver
    v_intestine <- kec_intestine * vect_intestine
    v_kidney <- kec_kidney * vect_kidney
    v_heart <- kec_heart * vect_heart
    v_muscle <- kec_muscle * vect_muscle
    v_skin <- kec_skin * vect_skin
    v_other <- kec_other * vect_other
    v_adipose <- kec_adipose * vect_adipose
    v_adipose_slow <- kec_adipose * vect_adipose
    v_lung <- kec_lung * vect_lung

    # Central plasma volumes (L) = Table 1 blood weight * plasma fraction.
    v_venous <- 4.29 * pf
    v_arterial <- 1.21 * pf

    # ---- Renal clearance ----
    # CL_renal = (renal clearance fraction) * renal plasma flow; acts on
    # the kidney effluent plasma concentration.
    cl_renal <- exp(lfrac_renal_clearance) * fp_kidney

    # ---- Plasma concentrations (mg/L) ----
    c_venous <- venous / v_venous
    c_arterial <- arterial / v_arterial
    c_liver <- liver / v_liver
    c_intestine <- intestine / v_intestine
    c_kidney <- kidney / v_kidney
    c_heart <- heart / v_heart
    c_muscle <- muscle / v_muscle
    c_skin <- skin / v_skin
    c_other <- other / v_other
    c_adipose <- adipose / v_adipose
    c_adipose_slow <- adipose_slow / v_adipose_slow
    c_lung <- lung / v_lung

    # ---- Flow-limited well-mixed ECS tissue ODEs (Eq. 8) ----
    # V_EC_i dC_P_i/dt = F_P_i (C_PA - C_P_i); the effluent plasma
    # concentration leaving organ i is c_tissue_i (= A_i / V_EC_i).
    d/dt(kidney) <-
      fp_kidney * (c_arterial - c_kidney) - cl_renal * c_kidney
    d/dt(heart) <- fp_heart * (c_arterial - c_heart)
    d/dt(muscle) <- fp_muscle * (c_arterial - c_muscle)
    d/dt(skin) <- fp_skin * (c_arterial - c_skin)
    d/dt(other) <- fp_other * (c_arterial - c_other)
    d/dt(adipose) <- fp_adipose * (c_arterial - c_adipose)
    d/dt(adipose_slow) <- fp_adipose_slow * (c_arterial - c_adipose_slow)

    # Intestine (paper's "portal") drains via the portal vein into the
    # liver; its effluent plasma concentration is c_intestine.
    d/dt(intestine) <- fp_intestine * (c_arterial - c_intestine)

    # Liver receives hepatic-artery plasma (fp_liver at c_arterial) and
    # portal-vein plasma (fp_intestine at c_intestine); outflow acts on the
    # liver effluent c_liver. No hepatic elimination for amoxicillin.
    d/dt(liver) <-
      fp_liver * c_arterial +
      fp_intestine * c_intestine -
      (fp_liver + fp_intestine) * c_liver

    # Lung receives the full venous return (fp_lung at c_venous) and
    # returns to the arterial pool.
    d/dt(lung) <- fp_lung * (c_venous - c_lung)

    # Arterial pool: pulmonary-vein inflow minus arterial outflow.
    d/dt(arterial) <- fp_lung * c_lung - fp_lung * c_arterial

    # Venous pool: sum of tissue effluent returns plus the brain shunt
    # (fp_brain at c_arterial, carrying blood that did not distribute),
    # minus lung inflow. The liver returns (fp_liver + fp_intestine) at
    # c_liver.
    d/dt(venous) <-
      fp_kidney * c_kidney +
      fp_brain * c_arterial +
      fp_heart * c_heart +
      fp_muscle * c_muscle +
      fp_skin * c_skin +
      fp_other * c_other +
      fp_adipose * c_adipose +
      fp_adipose_slow * c_adipose_slow +
      (fp_liver + fp_intestine) * c_liver -
      fp_lung * c_venous

    # ---- Observation: arterial plasma amoxicillin concentration ----
    # The paper reports the antecubital (arm venous) concentration via a
    # PKQuest sampling-site feature that is not reproduced here; the
    # arterial plasma concentration is observed instead.
    Cc <- c_arterial
    Cc ~ prop(propSd)
  })
}
