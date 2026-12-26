Dean_2025_pfoa_cyno <- function() {
  description <- paste(
    "Preclinical (cynomolgus monkey). Three-compartment (+ gut absorption)",
    "toxicokinetic model with saturable Michaelis-Menten renal tubular",
    "reabsorption for perfluorooctanoic acid (PFOA) in cynomolgus monkeys",
    "(Dean et al. 2025, Toxicol Sci; adapted from Wambaugh et al. 2013 and",
    "Andersen et al. 2006). Fitted via MCMC to repeated oral and single IV",
    "monkey datasets (Butenhoff et al. 2004). Bioavailability was identifiable",
    "and estimated (0.32) for this monkey fit. Deterministic typical-value",
    "model (no IIV or residual error reported; parameter uncertainty reported",
    "as MCMC 95% credible intervals)."
  )
  reference <- paste(
    "Dean KJ, Pouillot R, Van Doren JM, Santillana Farakos SM. Adapting",
    "existing toxicokinetic models to relate perfluoroalkyl and",
    "polyfluoroalkyl intake to biomarkers in humans. Toxicol Sci.",
    "2025;207(1):139-147. doi:10.1093/toxsci/kfaf087. PMID:40570094.",
    "PMCID:PMC12448206. Parameters from Table 1 (nonhuman primate, PFOA);",
    "ODE structure from Supplementary Section S1 (R/mrgsolve code) and",
    "Figure 1."
  )
  vignette <- "Dean_2025_pfas"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("depot", "central")

  paper_specific_compartments <- "filtrate"

  compartmentData <- list(
    depot       = list(analyte = "PFOA", units = "mg", specimen = "administration site", verified = TRUE),
    central     = list(analyte = "PFOA", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "PFOA", units = "mg", specimen = "tissue", verified = TRUE),
    filtrate    = list(analyte = "PFOA", units = "mg", specimen = "urine", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Animal body weight (kg). Table 1 reports an average BW of 4.1 kg",
        "across the cynomolgus monkey PFOA dataset (footnote a notes the",
        "authors' fitting code used individual or group mean weights from",
        "Butenhoff et al. 2004). Scales central volume (Vc = VCC * WT),",
        "filtrate volume (Vfil = VfilC * WT), maximum reabsorption rate",
        "(Tm = Tmc * WT), and filtrate flow (Qfil = QfilC * QCC * WT^0.74)."
      ),
      source_name        = "BW"
    )
  )

  population <- list(
    species       = "cynomolgus monkey (Macaca fascicularis)",
    n_subjects    = NA_integer_,
    n_studies     = 1L,
    weight_median = "4.1 kg (average across specimens, Table 1)",
    disease_state = "healthy cynomolgus monkeys",
    dose_range    = "3, 10, and 20 mg/kg/day daily oral for 6 months (15 monkeys in Figure S3); 10 mg/kg single IV bolus (6 monkeys in Figure S4); Butenhoff et al. (2004)",
    notes         = paste(
      "Fitted to PFOA oral and IV cynomolgus monkey data from Butenhoff et",
      "al. (2004). Total animal count is not tabulated in Dean et al. (2025);",
      "Figures S3 and S4 show 15 oral and 6 IV individual monkey panels.",
      "Model achieved MSLE = 0.58 with 71% of predictions within a factor of",
      "2 of observed serum levels (Results, Animal models; Figure 2b)."
    )
  )

  ini({
    # Estimated chemical-specific parameters (MCMC mean, Table 1 PFOA nonhuman primate)
    lfdepot    <- log(0.32)  ; label("Oral bioavailability from gut (fraction)")                             # Table 1, PFOA nonhuman primate 'bioAv' = 0.32 (95% CI 0.20, 0.46)
    lvc        <- log(0.23)  ; label("Central volume of distribution per kg body weight (L/kg)")             # Table 1, PFOA nonhuman primate 'VCC' = 0.23 (95% CI 0.18, 0.29)
    lvmax_reab <- log(0.28)  ; label("Maximum renal tubular reabsorption rate per kg body weight (mg/h/kg)") # Table 1, PFOA nonhuman primate 'Tmc' = 0.28 (95% CI 0.17, 0.53)
    lkm_reab   <- log(0.017) ; label("Renal tubular reabsorption Michaelis constant (mg/L)")                 # Table 1, PFOA nonhuman primate 'Kt' = 0.017 (95% CI 0.010, 0.041)

    # Literature-sourced chemical-specific parameters (Table 1 PFOA nonhuman primate)
    lka  <- fixed(log(230)) ; label("Absorption rate constant from gut to central compartment (1/h)")        # Table 1, PFOA nonhuman primate 'ka' = 230 (Wambaugh et al. 2013)
    lk12 <- fixed(log(3.3)) ; label("Transfer rate constant from central to deep compartment (1/h)")         # Table 1, PFOA nonhuman primate 'k12' = 3.3 (Andersen et al. 2006)
    lk21 <- fixed(log(3.4)) ; label("Transfer rate constant from deep to central compartment (1/h)")         # Table 1, PFOA nonhuman primate 'k21' = 3.4 (Andersen et al. 2006)
    fu   <- fixed(0.0012)   ; label("Free fraction of PFOA in serum (unitless)")                             # Table 1, PFOA nonhuman primate 'Free' = 1.20E-3 (Smeltz et al. 2023)

    # Physiological parameter (Table 1 PFOA nonhuman primate)
    qc   <- fixed(19.8)     ; label("Cardiac blood output per kg^0.74 (L/h/kg^0.74)")                        # Table 1, PFOA nonhuman primate 'QCC' = 19.8 (Wambaugh et al. 2013)
  })

  model({
    # 1. Fixed physiological fractions (Table 1 and Section S1)
    qfilc <- 0.15    # Table 1, 'QfilC' = 0.15 (Wambaugh et al. 2013)
    vfilc <- 4.0e-4  # Table 1, 'VfilC' = 4.00E-04 L/kg (Loccisano et al. 2011)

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
