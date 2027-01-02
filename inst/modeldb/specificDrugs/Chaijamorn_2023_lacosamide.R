Chaijamorn_2023_lacosamide <- function() {
  description <- paste(
    "One-compartment Monte Carlo simulation model for intravenous lacosamide in",
    "anuric critically ill adults receiving continuous renal replacement",
    "therapy (CRRT; continuous venovenous hemofiltration, CVVH, or",
    "hemodialysis, CVVHD) (Chaijamorn 2023). The volume scales linearly with",
    "body weight; elimination is a non-renal clearance plus a transmembrane",
    "clearance computed from the circuit flows: SC x Quf x Qplasma /",
    "(Qplasma + Qreplacement) for pre-dilution CVVH and SA x Qd for CVVHD.",
    "The volume per kg, the non-renal clearance and the sieving/saturation",
    "coefficient are log-normal with the literature-derived means and SDs of",
    "the paper's Table 1; no model was fitted to patient data."
  )
  reference <- paste(
    "Chaijamorn W, Phunpon S, Sathienluckana T, Charoensareerat T,",
    "Pattharachayakul S, Rungkitwattanakul D, Srisawat N. Lacosamide dosing in",
    "patients receiving continuous renal replacement therapy. J Intensive",
    "Care. 2023;11:50. doi:10.1186/s40560-023-00700-4. Input distributions",
    "from Table 1; equations from Methods ('Mathematic pharmacokinetic model",
    "development'); validation targets in Tables 2 and 3."
  )
  vignette <- "Chaijamorn_2023_lacosamide"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  dosing <- "central"

  compartmentData <- list(
    central = list(
      analyte = "lacosamide",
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
        "Multiplies the per-kg volume of distribution, Vd(L) = WT(kg) x Vd(L/kg).",
        "The paper's virtual cohort drew WT with mean 75.40 +/- 18.40 kg,",
        "truncated below at 40 kg (Table 1). The paper also prescribed the",
        "CRRT effluent per kg (20, 25 or 35 mL/kg/h), so weight enters the",
        "transmembrane clearance through RRT_CRRT_EFFLUENT_FLOW as well."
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
        "(Methods). The paper simulated uninterrupted CRRT for 72 h, so the",
        "value is 1 throughout its simulations. Patients were assumed anuric",
        "(Discussion: renal clearance 0 mL/min), so there is no renal arm."
      ),
      source_name = "CRRT"
    ),
    RRT_CRRT_EFFLUENT_FLOW = list(
      description = "Total CRRT effluent flow rate (dialysate plus ultrafiltrate)",
      units = "mL/h",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The paper prescribed 20, 25 or 35 mL/kg/h, so multiply by body weight",
        "on ingestion. Effluent minus dialysate flow is the convective",
        "ultrafiltrate flow Quf, with replacement flow equal to Quf",
        "(pre-dilution, Methods). CVVH: set DFR = 0, so the whole effluent is",
        "ultrafiltrate. CVVHD: set DFR = effluent / 60, so Quf = 0. Must be",
        ">= DFR x 60. Only read while RRT_CRRT_ACTIVE = 1."
      ),
      source_name = "Effluent rate (mL/kg/h); Quf; Qd"
    ),
    DFR = list(
      description = "Dialysate flow rate through the CRRT circuit",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters CLHD = SA x Qd (Methods). For CVVHD the paper set the dialysate",
        "flow to the whole effluent flow; 0 for CVVH. Only read while",
        "RRT_CRRT_ACTIVE = 1."
      ),
      source_name = "Qd"
    ),
    BFR = list(
      description = "Blood flow rate through the CRRT circuit",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Gives the plasma flow Qplasma = Qblood x (1 - hematocrit) in the",
        "pre-dilution hemofiltration equation. Prescribed as 200 mL/min in every",
        "setting (Methods). Not used by the hemodialysis arm."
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
        "at 30% for every virtual patient (Methods)."
      ),
      source_name = "hematocrit"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 10000L,
    age_range = "adults (not otherwise specified)",
    weight_range = "75.40 +/- 18.40 kg, truncated below at 40 kg (virtual cohort, Table 1)",
    disease_state = paste(
      "Virtual anuric critically ill adults with acute kidney injury receiving",
      "CVVH or CVVHD and intravenous lacosamide for seizure management over the",
      "first 72 h."
    ),
    renal_function = "Anuric; elimination by non-renal clearance and CRRT only",
    dose_range = paste(
      "100-600 mg/day: 100, 150, 200 or 250 mg q8h; 200, 250 or 300 mg q12h;",
      "200, 250, 300 or 350 mg loading doses followed by 150 or 200 mg q8h or",
      "250 mg q12h (Tables 2 and 3)."
    ),
    rrt_settings = paste(
      "Effluent 20, 25 or 35 mL/kg/h as CVVH (pre-dilution replacement) or",
      "CVVHD (dialysate); blood flow 200 mL/min; hematocrit 30%."
    ),
    notes = paste(
      "No patients were studied. The input distributions were assembled from",
      "three published lacosamide pharmacokinetic reports in critically ill",
      "adults on CRRT (references 12-14: two case reports and the 7-patient",
      "PADRE-02 CVVH study). The authors simulated 10,000 virtual patients per",
      "regimen in Oracle Crystal Ball (Methods, 'Monte Carlo simulation and",
      "probability of target attainment')."
    )
  )

  ini({
    # Table 1 reports arithmetic mean +/- SD with truncation limits for a
    # Crystal Ball simulation. The paper does not name the distribution;
    # log-normal reproduces Tables 2 and 3 better than normal (see the
    # vignette), so the typical (median) value is mean / sqrt(1 + CV^2) and
    # the log-scale variance is log(1 + CV^2).
    lvc <- log(0.5985286); label("Median volume of distribution per kg of body weight (L/kg)") # Table 1 'Vd (L/kg)' 0.61 +/- 0.12 [0.40-1.00]; median = 0.61 / sqrt(1 + (0.12/0.61)^2)
    lcl_nonrenal <- log(15.58434); label("Median non-renal clearance (mL/min)") # Table 1 'CLNR (mL/min)' 16.60 +/- 6.09 [3.33-26.67]; median = 16.60 / sqrt(1 + (6.09/16.60)^2)
    lsieving_crrt <- log(0.7759295); label("Median sieving (CVVH) or saturation (CVVHD) coefficient (unitless)") # Table 1 'SC/SA' 0.78 +/- 0.08 [0-1]; median = 0.78 / sqrt(1 + (0.08/0.78)^2)

    etalvc ~ 0.03796923 # Table 1 Vd 0.61 +/- 0.12 L/kg, CV 19.7%; log(1 + (0.12/0.61)^2)
    etalcl_nonrenal ~ 0.1262729 # Table 1 CLNR 16.60 +/- 6.09 mL/min, CV 36.7%; log(1 + (6.09/16.60)^2)
    etalsieving_crrt ~ 0.01046445 # Table 1 SC/SA 0.78 +/- 0.08, CV 10.3%; log(1 + (0.08/0.78)^2)

    # A Monte Carlo of predicted concentrations; the source has no residual
    # error.
    propSd <- fixed(0); label("Proportional residual SD; none in the source (fraction)")
  })

  model({
    # Circuit flows, all in mL/min. Effluent = dialysate + ultrafiltrate, and
    # the replacement flow equals the ultrafiltrate flow (pre-dilution), so
    # the convective flow is effluent minus dialysate.
    q_dialysate <- DFR
    q_uf <- RRT_CRRT_EFFLUENT_FLOW / 60 - q_dialysate
    q_plasma <- BFR * (1 - HCT / 100)
    f_predilution <- 1
    if (q_plasma + q_uf > 0) {
      f_predilution <- q_plasma / (q_plasma + q_uf)
    }

    # Transmembrane clearance (mL/min): CLHF(pre) = SC x Quf x Qplasma /
    # (Qplasma + Qreplacement) and CLHD = SA x Qd (Methods). The paper applies
    # the sieving-coefficient distribution to both modalities.
    sieving_crrt <- exp(lsieving_crrt + etalsieving_crrt)
    cl_crrt <- sieving_crrt * (q_uf * f_predilution + q_dialysate)

    cl_nonrenal <- exp(lcl_nonrenal + etalcl_nonrenal)

    # Total clearance in L/h; k = (CLNR + CLHF or CLHD) / Vd (Methods).
    cl <- (cl_nonrenal + RRT_CRRT_ACTIVE * cl_crrt) * 60 / 1000
    vc <- exp(lvc + etalvc) * WT

    kel <- cl / vc
    d/dt(central) <- -kel * central

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
