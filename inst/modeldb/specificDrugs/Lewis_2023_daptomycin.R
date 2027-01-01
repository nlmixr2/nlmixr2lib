Lewis_2023_daptomycin <- function() {
  description <- paste(
    "One-compartment Monte Carlo simulation model for intravenous daptomycin in",
    "anuric adults with end-stage kidney disease receiving home hemodialysis",
    "(HHD) (Lewis 2023). The volume scales linearly with body weight;",
    "elimination is a non-renal clearance plus, while an HHD session runs, a",
    "transmembrane clearance SA x Qd. The saturation coefficient SA falls with",
    "the dialysate flow Qd as a power law through the paper's printed",
    "endpoints (0.12 at 4.3 L/h, 0.07 at 16.7 L/h). Volume per kg, non-renal",
    "clearance and SA are log-normal with the literature-derived means and SDs",
    "of the paper's Table 1; no model was fitted to patient data."
  )
  reference <- paste(
    "Lewis SJ, Jang SM, Mueller BA. Vancomycin and daptomycin dosing",
    "recommendations in patients receiving home hemodialysis using Monte Carlo",
    "simulation. BMC Nephrol. 2023;24:270. doi:10.1186/s12882-023-03314-y.",
    "Input distributions from Table 1; equations from Methods ('Development of",
    "pharmacokinetic models'); HHD schedules from Figure 1; validation targets",
    "in Supplementary Tables 1 and 2 and Figure 2."
  )
  vignette <- "Lewis_2023_vancomycin_daptomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  dosing <- "central"

  compartmentData <- list(
    central = list(
      analyte = "daptomycin",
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
        "Multiplies the per-kg volume of distribution, Vd(L) = WT(kg) x Vd(L/kg)",
        "(Table 1 gives Vd in L/kg). The paper's virtual cohort drew WT",
        "log-normally with mean 93.5 +/- 30 kg from a Fresenius HHD population,",
        "truncated below 40 kg (Table 1; Methods). Doses were weight-based."
      ),
      source_name = "Body weight"
    ),
    RRT_HEMODIAL_ACTIVE = list(
      description = "Home hemodialysis session currently running (1 = running, 0 = off)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (between sessions; elimination by non-renal clearance only)",
      notes = paste(
        "Time-varying gate between Ke_off = CLNR / Vd and",
        "Ke_on = (CLNR + CLHHD) / Vd (Methods equations 2 and 3). The paper's",
        "four weekly schedules (Figure 1) run 3-h or 7-h sessions that END at",
        "each post-HHD dose time: 3 h Mon-Fri, 3 h Mon-Tue-Thu-Fri, 7 h",
        "Mon-Fri, or 7 h every other day. Patients were anuric, so there is no",
        "renal clearance arm."
      ),
      source_name = "intra-HHD / inter-HHD period"
    ),
    DFR = list(
      description = "Dialysate flow rate during an HHD session",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Qd of CLHHD = SA x Qd (Methods equation 1); also sets the typical",
        "saturation coefficient through the power law. The paper simulated",
        "Qd = 4.3, 6.7, 7.1, 8.6, 10, 13.3 and 16.7 L/h (total dialysate",
        "volume / session length; Tables 2 and 3), i.e. DFR = Qd x 1000 / 60.",
        "The power law is anchored on that 4.3-16.7 L/h span and is an",
        "extrapolation outside it. Only read while RRT_HEMODIAL_ACTIVE = 1."
      ),
      source_name = "Qd"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 5000L,
    age_range = "adults (not otherwise specified)",
    weight_range = "93.5 +/- 30 kg, truncated below 40 kg (virtual cohort, Table 1)",
    disease_state = paste(
      "Virtual anuric adults with end-stage kidney disease receiving home",
      "hemodialysis and daptomycin for Staphylococcus aureus infection."
    ),
    renal_function = "Anuric; elimination by non-renal clearance and HHD only",
    dose_range = paste(
      "4, 6 or 8 mg/kg after each HHD session for one week, with or without a",
      "6 or 8 mg/kg Friday dose or a 2 mg/kg supplemental dose on the third day",
      "of the 3-day interdialytic period (Supplementary Tables 1 and 2);",
      "0.5-h infusion; doses capped at 1.5 g."
    ),
    rrt_settings = paste(
      "Ten HHD settings: 3-h sessions 5x/week (Qd 6.7 or 10 L/h) or",
      "4x/week (Qd 10, 13.3 or 16.7 L/h); 7-h sessions 5x/week (Qd 4.3 or",
      "8.6 L/h) or every other day (Qd 4.3, 7.1 or 8.6 L/h) (Figure 1)."
    ),
    notes = paste(
      "No patients were studied. Body weight came from internal Fresenius HHD",
      "data; volume, non-renal clearance and the saturation coefficient from",
      "published daptomycin studies in ESKD patients on high-flux dialysis",
      "(references 9, 17-19, 31-33). The authors simulated 5000 virtual patients",
      "per regimen and setting in Oracle Crystal Ball."
    )
  )

  ini({
    # Table 1 reports arithmetic mean +/- SD of log-normal inputs ('All input
    # parameters were assumed to display log-Gaussian distribution'), the
    # parameterisation Crystal Ball uses for a log-normal assumption. The
    # typical (median) value is mean / sqrt(1 + CV^2) and the log-scale
    # variance log(1 + CV^2).
    lvc <- log(0.1552228); label("Median volume of distribution per kg of body weight (L/kg)") # Table 1 'Vd (L/kg)' daptomycin 0.16 +/- 0.04; median = 0.16 / sqrt(1 + 0.25^2)
    lcl_nonrenal <- log(3.1757762); label("Median non-renal clearance (mL/min)") # Table 1 'Non-renal CL (mL/min)' daptomycin 3.4 +/- 1.3; median = 3.4 / sqrt(1 + (1.3 / 3.4)^2)
    lsieving_hemodialysis <- log(0.11766968); label("Median saturation coefficient at Qd = 4.3 L/h (unitless)") # Table 1 'Saturation coefficient' daptomycin 0.07-0.12 +/- 20%; upper end 0.12 at the lowest simulated Qd (4.3 L/h); median = 0.12 / sqrt(1 + 0.2^2)
    cov_dfr_sieving_hemodialysis <- fixed(-0.39725752); label("Power exponent of the dialysate flow on the saturation coefficient (unitless)") # Table 1 range endpoints: log(0.07 / 0.12) / log(16.7 / 4.3); the paper's regression form is not printed (power law assumed)

    etalvc ~ 0.060624622 # Table 1 Vd 0.16 +/- 0.04 L/kg, CV 25%; log(1 + 0.25^2)
    etalcl_nonrenal ~ 0.13644669 # Table 1 CLNR 3.4 +/- 1.3 mL/min, CV 38.2%; log(1 + (1.3 / 3.4)^2)
    etalsieving_hemodialysis ~ 0.039220713 # Table 1 SA '+/- 20%' (SD 20% of the mean); log(1 + 0.2^2)

    # The model output is the noise-free predicted concentration; the Monte
    # Carlo simulation has no residual error.
    propSd <- fixed(0); label("Proportional residual SD; none in the source (fraction)")
  })

  model({
    # Saturation coefficient: power law in the dialysate flow, anchored at
    # Qd = 4.3 L/h (71.667 mL/min). DFR is only meaningful during a session;
    # the guard keeps 0^negative out of the off-session records.
    dfr_ratio <- 1
    if (DFR > 0) {
      dfr_ratio <- DFR / (4.3 * 1000 / 60)
    }
    sieving_hemodialysis <- exp(lsieving_hemodialysis + etalsieving_hemodialysis) * dfr_ratio^cov_dfr_sieving_hemodialysis

    # Transmembrane clearance CLHHD = SA x Qd (Methods equation 1), mL/min.
    cl_hemodialysis <- sieving_hemodialysis * DFR
    cl_nonrenal <- exp(lcl_nonrenal + etalcl_nonrenal)

    # Total clearance in L/h, the HHD arm gated by the session indicator
    # (Methods equations 2 and 3: Ke_on vs Ke_off).
    cl <- (cl_nonrenal + RRT_HEMODIAL_ACTIVE * cl_hemodialysis) * 60 / 1000
    vc <- exp(lvc + etalvc) * WT

    kel <- cl / vc
    d/dt(central) <- -kel * central

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
