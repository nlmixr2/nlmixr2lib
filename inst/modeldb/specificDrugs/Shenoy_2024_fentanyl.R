Shenoy_2024_fentanyl <- function() {
  description <- paste(
    "Illustrative simulation model, not fitted to data. Two-compartment IV-bolus",
    "model for fentanyl in a hypothetical 50 kg adult (Shenoy 2024), encoded from",
    "the authors' MATLAB script (Annexure 2): first-order renal and non-renal loss",
    "from the central (blood) compartment, one-way transfer to a peripheral (tissue)",
    "compartment, and first-order elimination from the peripheral compartment. All",
    "rate constants and volumes are author-chosen constants; the morphine and",
    "fentanyl versions differ only through molecular weight."
  )
  reference <- paste(
    "Shenoy P, Rao M, Chokkadi S, Bhatnagar S, Salins N. Developing mathematical",
    "models to compare and analyse the pharmacokinetics of morphine and fentanyl.",
    "Indian J Anaesth. 2024;68(1):111-117. doi:10.4103/ija.ija_1036_23.",
    "Erratum: Indian J Anaesth. 2026;70(9):1081. doi:10.4103/ija.ija_1368_26",
    "(wording only: 'non-linear' ordinary differential equations read as 'linear';",
    "no value changed)."
  )
  vignette <- "Shenoy_2024_morphine_fentanyl"
  units <- list(time = "min", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The Annexure 2 script sets kg_patient = 50 and scales both compartment",
        "volumes (V_1 = V_2 = V_per_kg * kg_patient) and the renal rate constant",
        "(ke = kg_patient * renal_clearance / V_per_kg) linearly with it. The paper",
        "simulates only the 50 kg case."
      ),
      source_name = "kg_patient"
    )
  )

  compartmentData <- list(
    central = list(analyte = "fentanyl", units = "mg", specimen = "whole blood", verified = TRUE),
    peripheral1 = list(analyte = "fentanyl", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human (hypothetical 50 kg adult; no subjects)",
    n_subjects = 0L,
    n_studies = 0L,
    weight_median = "50 kg (single simulated adult)",
    disease_state = "Not applicable (simulation study of an adult with a normal physiological state; Methods state no human or animal participants).",
    dose_range = "0.14 mg IV bolus as run (Annexure 2 mg_bolus = 0.14 and Figure 3 caption); the Methods text states 0.1 mg (2 ug/kg).",
    regions = "Not applicable",
    notes = paste(
      "Methods: 'This study does not involve any animal or human participants.'",
      "All parameter values are constants written into the authors' MATLAB 2023a",
      "script (Annexure 2, supplementary image 11); none is an estimate."
    )
  )

  ini({
    # Annexure 2 (MATLAB script): V_per_kg = 6000 and V_1 = V_per_kg * kg_patient
    # with kg_patient = 50, giving 300000 (mL, as the script divides mmol by V to
    # obtain mmol/mL) = 300 L at 50 kg.
    lvc <- fixed(log(300)); label("Central (blood) volume at 50 kg (L)") # Annexure 2: V_1 = V_per_kg*kg_patient = 6000*50 mL
    lvp <- fixed(log(300)); label("Peripheral (tissue) volume at 50 kg (L)") # Annexure 2: V_2 = V_per_kg*kg_patient = 6000*50 mL
    # Annexure 2: ke = kg_patient*renal_clearance/V_per_kg = 50*2/6000 per min.
    lkel_renal <- fixed(log(50 * 2 / 6000)); label("Renal elimination rate constant from central at 50 kg (1/min)") # Annexure 2: renal_clearance = 2, ke = kg_patient*renal_clearance/V_per_kg
    # Annexure 2: kl = 1E-6 * mw_fenta, mw_fenta = 336.471 (Methods: molecular weight of fentanyl = 336.471 g/mol).
    lkel_nonrenal <- fixed(log(1e-6 * 336.471)); label("Additional first-order loss rate constant from central, script symbol kl (1/min)") # Annexure 2: kl = 1E-6*mw_fenta
    # Annexure 2: kt = to_peripheral/V_per_kg = 40/6000 per min.
    lk12 <- fixed(log(40 / 6000)); label("Central-to-peripheral transfer rate constant, script symbol kt (1/min)") # Annexure 2: to_peripheral = 40, kt = to_peripheral/V_per_kg
    # Annexure 2: kd = 3E-6 * mw_fenta.
    lkel_peripheral1 <- fixed(log(3e-6 * 336.471)); label("Elimination rate constant from the peripheral compartment, script symbol kd (1/min)") # Annexure 2: kd = 3E-6*mw_fenta
  })

  model({
    # Linear weight scaling of both volumes and of the renal rate constant, as in
    # the script (V_1, V_2 and ke all multiply kg_patient); reference 50 kg.
    vc <- exp(lvc) * (WT / 50)
    vp <- exp(lvp) * (WT / 50)
    kel_renal <- exp(lkel_renal) * (WT / 50)
    kel_nonrenal <- exp(lkel_nonrenal)
    k12 <- exp(lk12)
    kel_peripheral1 <- exp(lkel_peripheral1)

    # The script's closed forms, C1 = C1i*exp(-(kl+kt+ke)*t) and
    # C2 = (kt*mmol_bolus/V_2)*(exp(-(kl+kt+ke)*t) - exp(-kd*t))/(kd-kl-kt-ke),
    # solve exactly these two ODEs; there is no return flow from tissue to blood.
    d/dt(central) <- -(kel_nonrenal + k12 + kel_renal) * central
    d/dt(peripheral1) <- k12 * central - kel_peripheral1 * peripheral1

    # mg/L = ug/mL; x 1000 gives ng/mL.
    Cc <- 1000 * central / vc
    Cp <- 1000 * peripheral1 / vp
  })
}
