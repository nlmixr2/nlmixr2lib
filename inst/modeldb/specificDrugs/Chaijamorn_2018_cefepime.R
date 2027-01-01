Chaijamorn_2018_cefepime <- function() {
  description <- paste(
    "One-compartment Monte Carlo simulation model for intravenous cefepime in",
    "anuric critically ill adults with acute kidney injury receiving continuous",
    "renal replacement therapy (CRRT; pre-dilution continuous venovenous",
    "hemofiltration, CVVH, or continuous venovenous hemodialysis, CVVHD)",
    "(Chaijamorn 2018). Volume of distribution scales linearly with body",
    "weight; total clearance is the sum of non-renal clearance and a",
    "transmembrane clearance computed from the circuit flows: SC * Quf *",
    "Qplasma / (Qplasma + Qreplacement) for pre-dilution CVVH and SA * Qd for",
    "CVVHD, gated on RRT_CRRT_ACTIVE. Volume per kg, non-renal clearance,",
    "unbound plasma fraction (fu), hemofiltration sieving coefficient (SC) and",
    "hemodialysis saturation coefficient (SA) are log-normal with the",
    "literature-assembled means and SDs of Table 1; no model was fitted to",
    "patient data. Outputs are total plasma concentration (Cc) and unbound",
    "plasma concentration (Cfree = fu * Cc), used for 70% fT>4MIC target",
    "attainment and 48-h trough neurotoxicity evaluation."
  )
  reference <- paste(
    "Chaijamorn W, Charoensareerat T, Srisawat N, Pattharachayakul S,",
    "Boonpeng A. Cefepime dosing regimens in critically ill patients receiving",
    "continuous renal replacement therapy: a Monte Carlo simulation study.",
    "J Intensive Care. 2018;6:61. doi:10.1186/s40560-018-0330-8.",
    "PMID 30221005. PMCID PMC6134777.",
    "Input distributions from Table 1 (virtual cohort summary in Table 2);",
    "clearance and elimination equations from Methods ('Mathematical",
    "pharmacokinetic models'); validation targets in Tables 3-5 and Figure 1."
  )
  vignette <- "Chaijamorn_2018_cefepime"
  paper_specific_parameters <- c(
    "lsa_crrt"
  )

  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  dosing <- "central"

  compartmentData <- list(
    central = list(
      analyte = "cefepime",
      units = "mg",
      specimen = "plasma",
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
        "Multiplies the per-kg volume of distribution, Vd (L) = WT (kg) * Vd",
        "(L/kg). The paper's virtual cohort drew WT from the Southeast Asia AKI",
        "(SEA-AKI, N = 6644) distribution with mean 60.72 +/- 14.5 kg,",
        "truncated to 40-230 kg (Table 1; simulated 61.88 +/- 13.77 kg,",
        "Table 2). Effluent rates were prescribed per kg (10, 15, 20, 25 or",
        "35 mL/kg/h), so WT also scales RRT_CRRT_EFFLUENT_FLOW on ingestion."
      ),
      source_name = "Weight"
    ),
    RRT_CRRT_ACTIVE = list(
      description = "CRRT circuit currently running (1 = running, 0 = off)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (off CRRT; elimination by non-renal clearance only)",
      notes = paste(
        "Gates the transmembrane clearance arm, k = (CLNR + CLHF or CLHD) / Vd",
        "(Methods). The paper simulated uninterrupted CRRT over the initial 48 h",
        "(RRT_CRRT_ACTIVE = 1 throughout). Virtual patients were assumed anuric",
        "(renal clearance = 0 mL/min)."
      ),
      source_name = "CRRT"
    ),
    RRT_CRRT_EFFLUENT_FLOW = list(
      description = "Total CRRT effluent flow rate (dialysate plus ultrafiltrate)",
      units = "mL/h",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The paper prescribed 10, 15, 20, 25 or 35 mL/kg/h, so multiply the",
        "weight-normalized effluent rate by WT (kg) on ingestion. Convective",
        "ultrafiltrate flow is Quf = RRT_CRRT_EFFLUENT_FLOW / 60 - DFR (mL/min),",
        "with pre-dilution replacement flow Qreplacement = Quf (Methods). For",
        "pure pre-dilution CVVH set DFR = 0; for pure CVVHD set DFR =",
        "RRT_CRRT_EFFLUENT_FLOW / 60 so Quf = 0. Only active when",
        "RRT_CRRT_ACTIVE = 1."
      ),
      source_name = "Effluent rate (mL/kg/h); Quf; Qd"
    ),
    DFR = list(
      description = "Dialysate flow rate through the CRRT circuit",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters CLHD = SA * Qd (Methods). Set DFR = RRT_CRRT_EFFLUENT_FLOW / 60",
        "for CVVHD and DFR = 0 for CVVH. Clamped above at",
        "RRT_CRRT_EFFLUENT_FLOW / 60 inside model() so Quf remains non-negative.",
        "Only active when RRT_CRRT_ACTIVE = 1."
      ),
      source_name = "Qd"
    ),
    BFR = list(
      description = "Blood flow rate through the CRRT circuit",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Computes plasma flow Qplasma = Qblood * (1 - hematocrit) for the",
        "pre-dilution hemofiltration dilution factor Qplasma / (Qplasma +",
        "Qreplacement). Prescribed as 200 mL/min for all settings (Methods).",
        "Not used by the hemodialysis arm."
      ),
      source_name = "Qblood"
    ),
    HCT = list(
      description = "Hematocrit",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Computes Qplasma = BFR * (1 - HCT / 100). Fixed at 30% for all",
        "virtual patients (Methods)."
      ),
      source_name = "hematocrit"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 5000L,
    n_studies = 6L,
    age_range = "adults (not otherwise specified; body weight truncated at >= 40 kg)",
    weight_range = "60.72 +/- 14.5 kg, truncated to 40-230 kg (SEA-AKI cohort, N = 6644; Table 1)",
    disease_state = paste(
      "Virtual anuric critically ill adults with acute kidney injury receiving",
      "CVVH or CVVHD and intravenous cefepime for Gram-negative (Pseudomonas",
      "aeruginosa) infection over the first 48 h; two-thirds of patients in the",
      "pooled source PK studies had sepsis or septic shock."
    ),
    renal_function = "Anuric (renal clearance 0 mL/min); elimination by non-renal clearance and CRRT only",
    dose_range = paste(
      "13 regimens over 48 h (Table 3): 250 mg, 750 mg, 1 g, 1.75 g or 2 g",
      "q8h; 750 mg or 1 g q12h; 750 mg or 1 g LD then 500 mg q12h; 1 g LD",
      "then 750 mg q8h; 1.75 g or 2 g LD then 1.5 g q8h; 2 g LD then 1.75 g",
      "q8h."
    ),
    regions = paste(
      "Body weights from SEA-AKI multicenter ICU cohort in Thailand, Laos and",
      "the Philippines (N = 6644, ref 21); pooled CRRT PK parameters from 6",
      "published studies (N = 37, refs 8, 9, 16-19)."
    ),
    rrt_settings = paste(
      "Effluent rates 10, 15, 20, 25 or 35 mL/kg/h as pre-dilution CVVH or",
      "CVVHD; blood flow 200 mL/min; hematocrit 30%."
    ),
    notes = paste(
      "No patients were prospectively enrolled. Input distributions were",
      "assembled from six published cefepime CRRT pharmacokinetic studies",
      "(N = 37; refs 8, 9, 16-19, though the Table 1 caption misprints the",
      "reference range as [14-18]) and the SEA-AKI body-weight database",
      "(N = 6644; ref 21). The authors simulated 5000 virtual patients per",
      "regimen in Oracle Crystal Ball (Methods)."
    )
  )

  ini({
    # Table 1 reports arithmetic mean +/- SD with truncation limits for an
    # Oracle Crystal Ball Monte Carlo simulation. Truncated log-normal draws
    # reproduce every Table 2 simulated mean and SD to within 0.00-0.15 units
    # and match Tables 3 and 4 closely (see vignette), so Crystal Ball's
    # log-normal parameterization applies: median = mean / sqrt(1 + CV^2) and
    # omega^2 = log(1 + CV^2).
    lvc <- log(0.4542452); label("Median volume of distribution per kg of body weight (L/kg)") # Table 1 'Vd (L/kg)' 0.5 +/- 0.23 (0.21-1.11); median = 0.5 / sqrt(1 + (0.23/0.5)^2)
    lcl_nonrenal <- log(22.08347); label("Median non-renal clearance (mL/min)") # Table 1 'CLNR (mL/min)' 24.33 +/- 11.25 (13-44); median = 24.33 / sqrt(1 + (11.25/24.33)^2)
    lfu <- log(0.7849228); label("Median unbound fraction in plasma (fraction)") # Table 1 'Free fraction' 0.79 +/- 0.09 (0.72-0.85); median = 0.79 / sqrt(1 + (0.09/0.79)^2)
    lsieving_crrt <- log(0.7761333); label("Median hemofiltration sieving coefficient SC (unitless)") # Table 1 'SC or SA' HF 0.79 +/- 0.15 (0.47-0.92); median = 0.79 / sqrt(1 + (0.15/0.79)^2)
    lsa_crrt <- log(0.7647935); label("Median hemodialysis saturation coefficient SA (unitless)") # Table 1 'SC or SA' HD 0.77 +/- 0.09 (0.65-0.97); median = 0.77 / sqrt(1 + (0.09/0.77)^2)

    etalvc ~ 0.1919418 # Table 1 'Vd (L/kg)' 0.5 +/- 0.23, CV 46.0%; log(1 + (0.23/0.5)^2)
    etalcl_nonrenal ~ 0.1937613 # Table 1 'CLNR (mL/min)' 24.33 +/- 11.25, CV 46.2%; log(1 + (11.25/24.33)^2)
    etalfu ~ 0.01289519 # Table 1 'Free fraction' 0.79 +/- 0.09, CV 11.4%; log(1 + (0.09/0.79)^2)
    etalsieving_crrt ~ 0.03541725 # Table 1 'SC or SA' HF 0.79 +/- 0.15, CV 19.0%; log(1 + (0.15/0.79)^2)
    etalsa_crrt ~ 0.01356918 # Table 1 'SC or SA' HD 0.77 +/- 0.09, CV 11.7%; log(1 + (0.09/0.77)^2)

    # Simulation-only Monte Carlo model; the source reports no residual error.
    propSd <- fixed(0); label("Proportional residual SD; not reported in simulation-only source (fraction)") # Methods: Monte Carlo simulation of predicted concentrations only
  })

  model({
    # Circuit flows, all in mL/min. Effluent = dialysate + ultrafiltrate, and
    # pre-dilution replacement flow equals ultrafiltrate flow (Methods).
    # Clamping q_dialysate at q_eff keeps convective flow non-negative for any
    # covariate combination.
    q_eff <- RRT_CRRT_EFFLUENT_FLOW / 60
    q_dialysate <- min(DFR, q_eff)
    q_uf <- max(0, q_eff - q_dialysate)
    q_plasma <- BFR * (1 - HCT / 100)
    f_predilution <- 1
    if (q_plasma + q_uf > 0) {
      f_predilution <- q_plasma / (q_plasma + q_uf)
    }

    # Transmembrane clearance (mL/min):
    #   CLHF(pre) = SC * Quf * [Qplasma / (Qplasma + Qreplacement)]
    #   CLHD      = SA * Qd
    # Pure CVVH (DFR = 0) reduces to CLHF(pre); pure CVVHD (DFR = q_eff)
    # reduces to CLHD.
    sieving_crrt <- exp(lsieving_crrt + etalsieving_crrt)
    sa_crrt <- exp(lsa_crrt + etalsa_crrt)
    cl_crrt <- sieving_crrt * q_uf * f_predilution + sa_crrt * q_dialysate

    cl_nonren <- exp(lcl_nonrenal + etalcl_nonrenal)

    # Total clearance in L/h; k = (CLNR + CLHF or CLHD) / Vd (Methods).
    cl <- (cl_nonren + RRT_CRRT_ACTIVE * cl_crrt) * 60 / 1000
    vc <- exp(lvc + etalvc) * WT
    fu <- exp(lfu + etalfu)

    kel <- cl / vc
    d/dt(central) <- -kel * central

    # Total (Cc) and unbound (Cfree) plasma cefepime concentrations (mg/L).
    Cc <- central / vc
    Cc_unbound <- fu * Cc
    Cc ~ prop(propSd)
  })
}
