Lewis_2018_vancomycin <- function() {
  description <- paste(
    "One-compartment Monte Carlo simulation model for intravenous vancomycin in",
    "anuric critically ill adults receiving prolonged intermittent renal",
    "replacement therapy (PIRRT; hybrid hemodialysis or hemofiltration)",
    "(Lewis 2018). The body volume scales linearly with weight; elimination is",
    "a non-renal clearance plus, while a PIRRT session runs, a transmembrane",
    "clearance computed from the circuit flows: SC x Quf x Qplasma /",
    "(Qplasma + Qreplacement) for pre-dilution hemofiltration and SA x Qd for",
    "hemodialysis. The volume per kg, the non-renal clearance and the",
    "sieving/saturation coefficient are log-normal with the literature-derived",
    "means and SDs of the paper's Table 1; no model was fitted to patient data."
  )
  reference <- paste(
    "Lewis SJ, Mueller BA. Development of a vancomycin dosing approach for",
    "critically ill patients receiving hybrid hemodialysis using Monte Carlo",
    "simulation. SAGE Open Med. 2018;6:2050312118773257.",
    "doi:10.1177/2050312118773257. Input distributions from Table 1; equations",
    "from Methods ('Pharmacokinetic model development', 'Monte Carlo",
    "simulations'); validation targets in Tables 2 and 3."
  )
  vignette <- "Lewis_2018_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  dosing <- "central"

  compartmentData <- list(
    central = list(
      analyte = "vancomycin",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Multiplies the per-kg volume of distribution, Vd(L) = WT(kg) x Vd(L/kg)",
        "(Methods equation 3). The paper's virtual cohort drew WT log-normally",
        "with mean 86.6 +/- 29.2 kg, truncated to 40-170 kg (Table 1), and",
        "correlated it with the per-kg volume (r^2 = 0.15) and the non-renal",
        "clearance (r^2 = 0.36); those correlations belong to the cohort, not",
        "to this model, and are reproduced in the vignette."
      ),
      source_name = "WT"
    ),
    RRT_CRRT_ACTIVE = list(
      description = "PIRRT session currently running (1 = running, 0 = off)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (off PIRRT; elimination by non-renal clearance only)",
      notes = paste(
        "Time-varying gate between the paper's Kel_off = CLNR / Vd and",
        "Kel_on = (CLNR + CLHF or CLHD) / Vd (Methods equations 4-6). The paper",
        "simulated one 8-h or 10-h session per day, starting either with the",
        "first vancomycin infusion ('early PIRRT') or 14 h (10-h session) or",
        "16 h (8-h session) after it ('late PIRRT'; Figure 1). Patients were",
        "assumed anuric, so there is no renal clearance arm."
      ),
      source_name = "PIRRT on / off"
    ),
    RRT_CRRT_EFFLUENT_FLOW = list(
      description = "Total PIRRT effluent flow rate (dialysate plus ultrafiltrate)",
      units = "mL/h",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Effluent minus dialysate flow is the convective ultrafiltrate flow Quf",
        "of the hemofiltration equation, with replacement flow equal to Quf",
        "(zero net fluid removal, Methods). Pure pre-dilution hemofiltration:",
        "set this to the ultrafiltrate flow and DFR = 0. Pure hemodialysis:",
        "set this equal to the dialysate flow (DFR x 60), so Quf = 0. The paper",
        "used 83.3 mL/min (5000 mL/h) for 8-h and 66.7 mL/min (4000 mL/h) for",
        "10-h sessions (Table 1). Must be >= DFR x 60. Only read while",
        "RRT_CRRT_ACTIVE = 1."
      ),
      source_name = "Quf (ultrafiltrate flow rate) / Qd (dialysate flow rate)"
    ),
    DFR = list(
      description = "Dialysate flow rate during a PIRRT session",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters CLHD = SA x Qd (Methods equation 2). 83.3 mL/min for 8-h and",
        "66.7 mL/min for 10-h hemodialysis sessions; 0 for hemofiltration",
        "(Table 1). Only read while RRT_CRRT_ACTIVE = 1."
      ),
      source_name = "Qd"
    ),
    BFR = list(
      description = "Blood flow rate through the PIRRT circuit",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Gives the plasma flow Qplasma = Qblood x (1 - hematocrit) in the",
        "pre-dilution hemofiltration equation (Methods). Fixed at 300 mL/min in",
        "every PIRRT setting (Table 1). Not used by the hemodialysis arm."
      ),
      source_name = "Qblood"
    ),
    HCT = list(
      description = "Hematocrit",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Gives Qplasma = Qblood x (1 - HCT / 100). The paper fixed hematocrit",
        "at 30% for every virtual patient (Methods, citing its reference 26)."
      ),
      source_name = "hematocrit"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 5000L,
    age_range = "adults (not otherwise specified)",
    weight_range = "86.6 +/- 29.2 kg, truncated to 40-170 kg (virtual cohort, Table 1)",
    disease_state = paste(
      "Virtual anuric critically ill adults with acute kidney injury receiving",
      "daily prolonged intermittent renal replacement therapy (8-h or 10-h",
      "hemofiltration or hemodialysis) and vancomycin for Staphylococcus aureus",
      "infection (MIC 1 mg/L)."
    ),
    renal_function = "Anuric; elimination by non-renal clearance and PIRRT only",
    dose_range = paste(
      "Nine regimens: 1 g, 15, 20 or 25 mg/kg q24h; 1 g, 10 or 15 mg/kg q12h;",
      "15 or 20 mg/kg loading then 15 mg/kg after each PIRRT session. 1-h",
      "infusion for doses <= 1 g, 2-h for > 1 g."
    ),
    rrt_settings = paste(
      "Blood flow 300 mL/min; effluent (ultrafiltrate or dialysate) flow",
      "83.3 mL/min for 8 h or 66.7 mL/min for 10 h once daily; pre-dilution",
      "replacement fluid for hemofiltration; hematocrit 30%."
    ),
    notes = paste(
      "No patients were studied. The input distributions were assembled from",
      "published data: body weight from one PIRRT study (reference 17) and the",
      "volume of distribution, non-renal clearance and sieving/saturation",
      "coefficient from six vancomycin pharmacokinetic studies in critically",
      "ill patients on renal replacement therapy (references 19-24). The",
      "authors simulated 5000 virtual patients per regimen in Oracle Crystal",
      "Ball (Methods, 'Monte Carlo simulations')."
    )
  )

  ini({
    # Table 1 reports arithmetic mean +/- SD of log-normal distributions
    # ('These demographic and pharmacokinetic parameters were assumed to have
    # log-Gaussian distribution'), the parameterisation Crystal Ball uses for a
    # log-normal assumption. The typical (median) value is therefore
    # mean / sqrt(1 + CV^2) and the log-scale variance is log(1 + CV^2).
    lvc <- log(0.5471529); label("Median volume of distribution per kg of body weight (L/kg)") # Table 1 'Volume of distribution (L/kg)' 0.6 +/- 0.27 (0.27-1.4); median = 0.6 / sqrt(1 + 0.45^2)
    lcl_nonrenal <- log(14.48337); label("Median non-renal clearance (mL/min)") # Table 1 'Non-renal clearance (mL/min)' 17.9 +/- 13 (0-61); median = 17.9 / sqrt(1 + 0.7263^2)
    lsieving_crrt <- log(0.7354355); label("Median sieving (hemofiltration) or saturation (hemodialysis) coefficient (unitless)") # Table 1 'Saturation/sieving coefficient' 0.75 +/- 0.15 (0-1); median = 0.75 / sqrt(1 + 0.2^2)

    etalvc ~ 0.1844027 # Table 1 Vd 0.6 +/- 0.27 L/kg, CV 45%; log(1 + 0.45^2)
    etalcl_nonrenal ~ 0.4235992 # Table 1 CLNR 17.9 +/- 13 mL/min, CV 72.6%; log(1 + 0.7263^2)
    etalsieving_crrt ~ 0.03922071 # Table 1 SC/SA 0.75 +/- 0.15, CV 20%; log(1 + 0.2^2)

    # The simulated 'virtual assay' was taken to be exact (Methods, Part 2), so
    # the source has no residual error.
    propSd <- fixed(0); label("Proportional residual SD; none in the source (fraction)")
  })

  model({
    # Circuit flows, all in mL/min. Effluent = dialysate + ultrafiltrate, and
    # the replacement flow equals the ultrafiltrate flow (pre-dilution, no net
    # fluid removal), so the convective flow is effluent minus dialysate.
    q_dialysate <- DFR
    q_uf <- RRT_CRRT_EFFLUENT_FLOW / 60 - q_dialysate
    q_plasma <- BFR * (1 - HCT / 100)
    f_predilution <- 1
    if (q_plasma + q_uf > 0) {
      f_predilution <- q_plasma / (q_plasma + q_uf)
    }

    # Transmembrane clearance (mL/min): Methods equations 1 and 2. The paper
    # uses one sieving/saturation coefficient distribution for both modalities.
    sieving_crrt <- exp(lsieving_crrt + etalsieving_crrt)
    cl_crrt <- sieving_crrt * (q_uf * f_predilution + q_dialysate)

    cl_nonrenal <- exp(lcl_nonrenal + etalcl_nonrenal)

    # Total clearance in L/h, the PIRRT arm gated by the session indicator
    # (Methods equations 4-6: Kel_on vs Kel_off).
    cl <- (cl_nonrenal + RRT_CRRT_ACTIVE * cl_crrt) * 60 / 1000
    vc <- exp(lvc + etalvc) * WT

    kel <- cl / vc
    d/dt(central) <- -kel * central

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
