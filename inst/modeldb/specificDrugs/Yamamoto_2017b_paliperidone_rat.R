Yamamoto_2017b_paliperidone_rat <- function() {
  description <- paste(
    "Preclinical (rat, male Wistar). Semi-physiological multi-compartmental",
    "brain distribution model for paliperidone: an empirical one-compartment",
    "plasma model linked to a brain extracellular-fluid compartment, a brain",
    "intracellular-fluid compartment, and four cerebrospinal-fluid",
    "compartments (lateral ventricle, third + fourth ventricle, cisterna",
    "magna, subarachnoid space) of fixed rat physiological volume. Drug enters",
    "brain ECF from plasma by a one-way clearance, exchanges with brain ICF,",
    "and is carried through ECF and the CSF compartments in series, and back",
    "to plasma, by a single estimated drug-dispersion flow. P-glycoprotein",
    "inhibition with tariquidar raises the plasma-to-ECF clearance. Plasma,",
    "brain and CSF concentrations are unbound. Naive-pooled fit: no",
    "between-animal variability."
  )
  reference <- paste(
    "Yamamoto Y, Valitalo PA, van den Berg DJ, Hartman R, van den Brink W,",
    "Wong YC, Huntjens DR, Proost JH, Vermeulen A, Krauwinkel W, Bakshi S,",
    "Aranzana-Climent V, Marchand S, Dahyot-Fizelier C, Couet W, Danhof M,",
    "van Hasselt JGC, de Lange ECM. A Generic Multi-Compartmental CNS",
    "Distribution Model Structure for 9 Drugs Allows Prediction of Human Brain",
    "Target Site Concentrations. Pharm Res. 2017;34(2):333-351.",
    "doi:10.1007/s11095-016-2065-3."
  )
  vignette <- "Yamamoto_2017b_cns_distribution"

  units <- list(time = "min", dosing = "ng", concentration = "ng/mL")

  covariateData <- list(
    CONMED_TARIQUIDAR = list(
      description = "Tariquidar co-administration indicator (1 = P-gp inhibitor pre-treatment, 0 = paliperidone alone)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = no tariquidar",
      notes = paste(
        "Table I: tariquidar 15 mg/kg intravenously over 10 min, given before",
        "the paliperidone infusion. Acts by Eq. 3, P = P_PAT * (1 + theta_cov *",
        "Cov), on the plasma-to-ECF clearance (theta 0.434, a 43.4 percent",
        "increase). Time-fixed per animal."
      ),
      source_name = "tariquidar"
    )
  )

  compartmentData <- list(
    central = list(analyte = "paliperidone", units = "ng", specimen = "plasma", verified = TRUE),
    brain_ecf = list(analyte = "paliperidone", units = "ng", specimen = "brain ISF", verified = TRUE),
    brain_icf = list(analyte = "paliperidone", units = "ng", specimen = "tissue", verified = TRUE),
    brain_csf_lv = list(analyte = "paliperidone", units = "ng", specimen = "CSF", verified = TRUE),
    brain_csf_tfv = list(analyte = "paliperidone", units = "ng", specimen = "CSF", verified = TRUE),
    brain_csf_cm = list(analyte = "paliperidone", units = "ng", specimen = "CSF", verified = TRUE),
    brain_csf_sas = list(analyte = "paliperidone", units = "ng", specimen = "CSF", verified = TRUE)
  )

  population <- list(
    species = "rat (male Wistar)",
    n_subjects = 21,
    n_studies = 1,
    weight_range = "225-275 g",
    disease_state = "healthy",
    dose_range = "0.5 mg/kg intravenous infusion over 20 min, with or without tariquidar 15 mg/kg",
    regions = "Netherlands (Leiden University)",
    co_medication = "tariquidar 15 mg/kg IV over 10 min in part of the animals",
    notes = paste(
      "Table I: 21 rats, 0.5 mg/kg over 20 min (newly produced data), plasma",
      "sampled 0-360 min and microdialysate (brain ECF, CSF cisterna magna)",
      "0-240 min. Unbound plasma fraction 8 percent (Table SII)."
    )
  )

  ini({
    # ---- Plasma (Table III, paliperidone column; no peripheral compartment) ----
    lcl <- log(192); label("Plasma clearance CL_PL (mL/min)") # Table III CLPL 192 (RSE 7.80%)
    lvc <- log(28400); label("Central volume V_PL (mL)") # Table III VPL 28400 (RSE 8.00%)

    # ---- Brain distribution (Table III) ----
    lcl_plasma_brain_ecf <- log(0.0123); label("One-way clearance from plasma to brain ECF Q_PL_ECF (mL/min)") # Table III QPL_ECF 0.0123 (RSE 12.8%)
    lq_brain_ecf_brain_icf <- log(0.0126); label("Intercompartmental clearance between brain ECF and brain ICF Q_ECF_ICF (mL/min)") # Table III QECF_ICF 0.0126 (RSE 21.0%)
    lq_diff <- log(0.0248); label("Drug dispersion flow through brain ECF and CSF Q_DIFF (mL/min)") # Table III QDIFF 0.0248 (RSE 10.7%)

    # P-gp inhibition, Eq. 3: P = P_PAT * (1 + theta * CONMED_TARIQUIDAR)
    cov_conmed_tariquidar_cl_plasma_brain_ecf <- 0.434; label("Fractional increase in Q_PL_ECF with tariquidar (fraction)") # Table III impact on QPL_ECF 0.434 (RSE 11.4%), footnote b GF120918 or tariquidar

    # Rat physiological volumes, fixed (Table III footnote e)
    v_brain_ecf <- fixed(0.29); label("Brain ECF volume V_ECF (mL)") # Table III VECF 0.29 FIX
    v_brain_icf <- fixed(1.44); label("Brain ICF volume V_ICF (mL)") # Table III VICF 1.44 FIX
    v_lateral_ventricle <- fixed(0.05); label("Lateral-ventricle CSF volume V_LV (mL)") # Table III VLV 0.05 FIX
    v_third_fourth_ventricle <- fixed(0.05); label("Third + fourth ventricle CSF volume V_TFV (mL)") # Table III VTFV 0.05 FIX
    v_cisterna_magna <- fixed(0.017); label("Cisterna-magna CSF volume V_CM (mL)") # Table III VCM 0.017 FIX
    v_subarachnoid_space <- fixed(0.18); label("Subarachnoid-space CSF volume V_SAS (mL)") # Table III VSAS 0.18 FIX

    # ---- Residual error (Table III; proportional, Eq. 7) ----
    propSd <- 0.631; label("Proportional residual SD, plasma (fraction)") # Table III sigma_plasma 0.631 (RSE 12.1%)
    propSd_Cbrain_ecf <- 0.946; label("Proportional residual SD, brain ECF (fraction)") # Table III sigma_brainECF 0.946 (RSE 6.80%)
    propSd_Cbrain_csf_cm <- 0.770; label("Proportional residual SD, CSF cisterna magna (fraction)") # Table III sigma_CSFCM 0.770 (RSE 7.60%)
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    cl_plasma_brain_ecf <- exp(lcl_plasma_brain_ecf) * (1 + cov_conmed_tariquidar_cl_plasma_brain_ecf * CONMED_TARIQUIDAR)
    q_ecf_icf <- exp(lq_brain_ecf_brain_icf)
    q_diff <- exp(lq_diff)

    C_PL <- central / vc
    C_ECF <- brain_ecf / v_brain_ecf
    C_ICF <- brain_icf / v_brain_icf
    C_LV <- brain_csf_lv / v_lateral_ventricle
    C_TFV <- brain_csf_tfv / v_third_fourth_ventricle
    C_CM <- brain_csf_cm / v_cisterna_magna
    C_SAS <- brain_csf_sas / v_subarachnoid_space

    d/dt(central) <- -cl * C_PL - cl_plasma_brain_ecf * C_PL + q_diff * C_SAS

    # Brain ECF (exchanging with ICF) and CSF compartments in series (Fig. 2)
    d/dt(brain_ecf) <- cl_plasma_brain_ecf * C_PL - q_diff * C_ECF -
      q_ecf_icf * C_ECF + q_ecf_icf * C_ICF
    d/dt(brain_icf) <- q_ecf_icf * C_ECF - q_ecf_icf * C_ICF
    d/dt(brain_csf_lv) <- q_diff * C_ECF - q_diff * C_LV
    d/dt(brain_csf_tfv) <- q_diff * C_LV - q_diff * C_TFV
    d/dt(brain_csf_cm) <- q_diff * C_TFV - q_diff * C_CM
    d/dt(brain_csf_sas) <- q_diff * C_CM - q_diff * C_SAS

    Cc <- C_PL
    Cbrain_ecf <- C_ECF
    Cbrain_icf <- C_ICF
    Cbrain_csf_lv <- C_LV
    Cbrain_csf_tfv <- C_TFV
    Cbrain_csf_cm <- C_CM
    Cbrain_csf_sas <- C_SAS

    Cc ~ prop(propSd)
    Cbrain_ecf ~ prop(propSd_Cbrain_ecf)
    Cbrain_csf_cm ~ prop(propSd_Cbrain_csf_cm)
  })
}
