Dean_2025_pfhxs_cyno <- function() {
  description <- paste(
    "Preclinical (cynomolgus monkey). Three-compartment (+ gut absorption)",
    "toxicokinetic model with saturable Michaelis-Menten renal tubular",
    "reabsorption for perfluorohexanesulfonate (PFHxS) in cynomolgus monkeys",
    "(Dean et al. 2025, Toxicol Sci; adapted from Wambaugh et al. 2013 and",
    "Andersen et al. 2006). Fitted via MCMC to single-dose IV monkey data",
    "(Chang 2020d; Sundstrom et al. 2012) with VCC and Tmc estimated and Kt,",
    "bioAv, and ka assumed from PFOS. Deterministic typical-value model (no",
    "IIV or residual error reported; parameter uncertainty reported as MCMC",
    "95% credible intervals)."
  )
  reference <- paste(
    "Dean KJ, Pouillot R, Van Doren JM, Santillana Farakos SM. Adapting",
    "existing toxicokinetic models to relate perfluoroalkyl and",
    "polyfluoroalkyl intake to biomarkers in humans. Toxicol Sci.",
    "2025;207(1):139-147. doi:10.1093/toxsci/kfaf087. PMID:40570094.",
    "PMCID:PMC12448206. Parameters from Table 3 (nonhuman primate, PFHxS);",
    "ODE structure from Supplementary Section S1 (R/mrgsolve code) and",
    "Figure 1."
  )
  vignette <- "Dean_2025_pfas"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("depot", "central")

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
        "Animal body weight (kg). Table 3 reports BW = 5 kg for cynomolgus",
        "monkeys (Chang 2020d). Scales central volume (Vc = VCC * WT),",
        "filtrate volume (Vfil = VfilC * WT), maximum reabsorption rate",
        "(Tm = Tmc * WT), and filtrate flow (Qfil = QfilC * QCC * WT^0.74)."
      ),
      source_name        = "BW"
    )
  )

  population <- list(
    species       = "cynomolgus monkey (Macaca fascicularis)",
    n_subjects    = 6L,
    n_studies     = 1L,
    weight_median = "5 kg (Table 3)",
    disease_state = "healthy cynomolgus monkeys",
    dose_range    = "10 mg/kg single IV bolus (Figure S9; Chang 2020d; Sundstrom et al. 2012)",
    notes         = paste(
      "Fitted to IV PFHxS cynomolgus monkey data (Chang 2020d; Sundstrom et",
      "al. 2012; 6 individual monkeys in Figure S9). Only IV data were",
      "available, so bioAv, ka, and Kt were assumed equal to the PFOS values",
      "(Table 3). Model achieved MSLE = 0.17 with 86% of predictions within a",
      "factor of 2 of observed serum levels (Results, Application to PFHxS;",
      "Figures S9 and S10)."
    )
  )

  ini({
    # Estimated chemical-specific parameters (MCMC mean, Table 3 PFHxS nonhuman primate)
    lvc        <- log(0.17) ; label("Central volume of distribution per kg body weight (L/kg)")             # Table 3, PFHxS nonhuman primate 'VCC' = 0.17 (95% CI 0.16, 0.20)
    lvmax_reab <- log(0.21) ; label("Maximum renal tubular reabsorption rate per kg body weight (mg/h/kg)") # Table 3, PFHxS nonhuman primate 'Tmc' = 0.21 (95% CI 0.18, 0.25)

    # Assumed / literature-sourced chemical-specific parameters (Table 3 PFHxS nonhuman primate)
    lkm_reab <- fixed(log(0.004)) ; label("Renal tubular reabsorption Michaelis constant, assumed from PFOS (mg/L)") # Table 3, PFHxS nonhuman primate 'Kt' = 0.004 (Assumed, PFOS)
    lfdepot  <- fixed(log(0.9))   ; label("Oral bioavailability from gut, assumed from PFOS (fraction)")             # Table 3, PFHxS nonhuman primate 'bioAv' = 0.9 (Assumed, PFOS)
    lka      <- fixed(log(132))   ; label("Absorption rate constant from gut to central compartment (1/h)")          # Table 3, PFHxS nonhuman primate 'ka' = 132 (Wambaugh et al. 2013)
    lk12     <- fixed(log(3.3))   ; label("Transfer rate constant from central to deep compartment (1/h)")           # Table 3, PFHxS nonhuman primate 'k12' = 3.3 (Andersen et al. 2006)
    lk21     <- fixed(log(3.4))   ; label("Transfer rate constant from deep to central compartment (1/h)")           # Table 3, PFHxS nonhuman primate 'k21' = 3.4 (Andersen et al. 2006)
    fu       <- fixed(0.0009)     ; label("Free fraction of PFHxS in serum (unitless)")                              # Table 3, PFHxS nonhuman primate 'Free' = 0.0009 (Smeltz et al. 2023)

    # Physiological parameter (Table 3 PFHxS nonhuman primate)
    qc       <- fixed(19.8)       ; label("Cardiac blood output per kg^0.74 (L/h/kg^0.74)")                          # Table 3, PFHxS nonhuman primate 'QCC' = 19.8 (Wambaugh et al. 2013)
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
