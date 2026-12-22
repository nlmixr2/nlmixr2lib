Dean_2025_pfhxs_human <- function() {
  description <- paste(
    "Three-compartment (+ gut absorption) toxicokinetic model with saturable",
    "Michaelis-Menten renal tubular reabsorption for perfluorohexanesulfonate",
    "(PFHxS) in adult humans aged >=20 years (Dean et al. 2025, Toxicol Sci;",
    "adapted from Wambaugh et al. 2013 and Andersen et al. 2006). Scaled",
    "from the cynomolgus monkey model (Dean_2025_pfhxs_cyno) using human",
    "body weight (70 kg) and cardiac output (12.5 L/h/kg^0.74), with Tmc",
    "optimized to match the human PFHxS half-life of 5.3 years (Li et al.",
    "2018). Low-dose clearance is approximately 0.06 mL/kg/day for a 70 kg",
    "adult (compared against US EPA 2025 candidate toxicity values).",
    "Deterministic typical-value model (no IIV or residual error reported)."
  )
  reference <- paste(
    "Dean KJ, Pouillot R, Van Doren JM, Santillana Farakos SM. Adapting",
    "existing toxicokinetic models to relate perfluoroalkyl and",
    "polyfluoroalkyl intake to biomarkers in humans. Toxicol Sci.",
    "2025;207(1):139-147. doi:10.1093/toxsci/kfaf087. PMID:40570094.",
    "PMCID:PMC12448206. Parameters from Table 3 (human, PFHxS); ODE",
    "structure from Supplementary Section S1 (R/mrgsolve code) and Figure 1."
  )
  vignette <- "Dean_2025_pfas"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  paper_specific_compartments <- "filtrate"

  compartmentData <- list(
    depot       = list(analyte = "PFHxS", units = "mg", specimen = "administration site", verified = TRUE),
    central     = list(analyte = "PFHxS", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "PFHxS", units = "mg", specimen = "tissue", verified = TRUE),
    filtrate    = list(analyte = "PFHxS", units = "mg", specimen = "urine", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Human adult body weight (kg). Table 3 uses a reference human body",
        "weight of 70 kg (Loccisano et al. 2011). Scales central volume",
        "(Vc = VCC * WT), filtrate volume (Vfil = VfilC * WT), maximum",
        "reabsorption rate (Tm = Tmc * WT), and filtrate flow",
        "(Qfil = QfilC * QCC * WT^0.74)."
      ),
      source_name        = "BW"
    )
  )

  population <- list(
    species       = "human",
    n_subjects    = 0L,
    n_studies     = 0L,
    age_range     = "adult (model excludes gestation and lactation)",
    weight_median = "70 kg (Table 3 reference adult)",
    disease_state = "general adult human population (forward and reverse dosimetry)",
    dose_range    = "sub-saturation dietary/water intake (<1000 mg/kg/day); reported low-dose clearance approximately 0.06 mL/kg/day (Results, Application to PFHxS)",
    notes         = paste(
      "No individual human kinetic profiles were fitted directly. Physiological",
      "scaling (BW = 70 kg, QCC = 12.5 L/h/kg^0.74) was applied to the",
      "cynomolgus monkey fit (Dean_2025_pfhxs_cyno) and Tmc was optimized to",
      "match the 5.3-year human elimination half-life (Li et al. 2018).",
      "Resulting low-dose clearance (~0.06 mL/kg/day) falls between US EPA",
      "(2025) values for males/non-reproductive females (0.041 mL/kg/day) and",
      "reproductive-age females (0.072 mL/kg/day)."
    )
  )

  ini({
    # Human-calibrated chemical-specific parameter (Table 3 PFHxS human)
    lvmax_reab <- log(0.47) ; label("Maximum renal tubular reabsorption rate per kg body weight (mg/h/kg)") # Table 3, PFHxS human 'Tmc' = 0.47 (optimized to T1/2 = 5.3 years, Li et al. 2018)

    # Chemical-specific parameters carried from cynomolgus monkey fit / assumed (Table 3 PFHxS)
    lvc      <- fixed(log(0.17))  ; label("Central volume of distribution per kg body weight, from nonhuman primate fit (L/kg)")  # Table 3, PFHxS carried from nonhuman primate 'VCC' = 0.17
    lkm_reab <- fixed(log(0.004)) ; label("Renal tubular reabsorption Michaelis constant, assumed from PFOS (mg/L)")              # Table 3, PFHxS 'Kt' = 0.004 (Assumed, PFOS)
    lfdepot  <- fixed(log(0.9))   ; label("Oral bioavailability from gut, assumed from PFOS (fraction)")                          # Table 3, PFHxS 'bioAv' = 0.9 (Assumed, PFOS)
    lka      <- fixed(log(132))   ; label("Absorption rate constant from gut to central compartment (1/h)")                       # Table 3, PFHxS 'ka' = 132 (Wambaugh et al. 2013)
    lk12     <- fixed(log(3.3))   ; label("Transfer rate constant from central to deep compartment (1/h)")                        # Table 3, PFHxS 'k12' = 3.3 (Andersen et al. 2006)
    lk21     <- fixed(log(3.4))   ; label("Transfer rate constant from deep to central compartment (1/h)")                        # Table 3, PFHxS 'k21' = 3.4 (Andersen et al. 2006)
    fu       <- fixed(0.0009)     ; label("Free fraction of PFHxS in serum (unitless)")                                           # Table 3, PFHxS 'Free' = 0.0009 (Smeltz et al. 2023)

    # Human physiological parameter (Table 3 PFHxS human)
    qc       <- fixed(12.5)       ; label("Cardiac blood output per kg^0.74 (L/h/kg^0.74)")                                       # Table 3, PFHxS human 'QCC' = 12.5 (Loccisano et al. 2011)
  })

  model({
    # 1. Fixed physiological fractions (Table 3 and Section S1)
    qfilc <- 0.15    # Table 3, 'QfilC' = 0.15 (Wambaugh et al. 2013)
    vfilc <- 4.0e-4  # Table 3, 'VfilC' = 4.00E-04 L/kg (Loccisano et al. 2011)

    # 2. Individual parameters scaled by body weight (Section S1 $MAIN)
    ka        <- exp(lka)
    k12       <- exp(lk12)
    k21       <- exp(lk21)
    vc        <- exp(lvc) * WT                  # L
    vt        <- (k12 / k21) * vc               # L
    qd        <- k12 * vc                       # L/h
    vfil      <- vfilc * WT                     # L
    vmax_reab <- exp(lvmax_reab) * WT           # mg/h
    km_reab   <- exp(lkm_reab)                  # mg/L
    qfil      <- qfilc * qc * WT^0.74           # L/h

    # 3. Amount-based ODE system (exact algebraic equivalent of Section S1 $ODE
    #    where central = vc * CPrim, peripheral1 = vt * CDeep, filtrate = vfil * Cfil)
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <- ka * depot -
                         qd * fu * (central / vc) -
                         qfil * fu * (central / vc) +
                         vmax_reab * (filtrate / vfil) / (km_reab + filtrate / vfil) +
                         qd * (peripheral1 / vt)
    d/dt(peripheral1) <- qd * fu * (central / vc) - qd * (peripheral1 / vt)
    d/dt(filtrate)    <- qfil * fu * (central / vc) -
                         vmax_reab * (filtrate / vfil) / (km_reab + filtrate / vfil) -
                         qfil * (filtrate / vfil)

    # 4. Bioavailability (Section S1 $MAIN: F_AGut = bioAv)
    f(depot) <- exp(lfdepot)

    # 5. Observations (mg/L; Section S1 $TABLE)
    Cc        <- central / vc
    Cfiltrate <- filtrate / vfil
  })
}
