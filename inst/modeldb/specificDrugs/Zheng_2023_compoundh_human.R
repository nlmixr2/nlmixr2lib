Zheng_2023_compoundh_human <- function() {
  description <- paste(
    "Human projection of the Compound H (CpdH, HSA-GDF15) PK/PD model from",
    "obese cynomolgus monkeys to a 90 kg obese human. PK is the monkey",
    "one-compartment model with CL/F scaled allometrically from 9 to 90 kg",
    "(exponent 0.75) and Vd/F per kg unchanged (exponent 1); ka and SC",
    "bioavailability are assumed equal to the monkey's. Drug-effect and",
    "energy-balance parameters are the monkey Compound H estimates, applied",
    "unchanged. All parameters are fixed; there is no residual error. Used",
    "by the authors to predict human energy-intake and body-weight change",
    "with 0.15 mg/kg once weekly (Zheng 2023, Figure 6d)."
  )
  reference <- paste(
    "Zheng S, Polidori D, Wang Y, Geist B, Lin-Schmidt X, Furman JL,",
    "Nelson S, Nawrocki AR, Hinke SA. A long-acting GDF15 analog causes",
    "robust, sustained weight loss and reduction of food intake in an",
    "obese nonhuman primate model. Clin Transl Sci. 2023;16(8):1431-1444.",
    "doi:10.1111/cts.13543. PMID 37154518. PMCID PMC10432867.",
    "Monkey parameters: modellib('Zheng_2023_compoundh_cyno').",
    sep = " "
  )
  vignette <- "Zheng_2023_gdf15_obesity"

  # Per-kg parameters and per-kg doses, as in the monkey model; central / vc
  # is mg/mL and the factor 1000 gives ug/mL.
  units <- list(time = "day", dosing = "mg/kg", concentration = "ug/mL")
  dosing <- "depot"

  compartmentData <- list(
    depot = list(
      analyte = "Compound H",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "Compound H",
      units = "mg/kg",
      specimen = "serum",
      verified = TRUE
    ),
    effect = list(
      analyte = "delayed drug effect on energy intake (%)",
      units = "%",
      specimen = "not applicable",
      verified = TRUE
    ),
    bw_pctcfb = list(
      analyte = "body weight, percent change from baseline",
      units = "%",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 0,
    weight_mean = "90 kg (allometric reference body weight)",
    disease_state = "Obesity (hypothetical representative obese adult)",
    dose_range = "0.15 mg/kg SC once weekly for 52 weeks (Figure 6d)",
    notes = paste(
      "Projection, not a fit: no human Compound H data were available.",
      "Allometric scaling used 90 kg (human) and 9 kg (monkey) body",
      "weights (Methods, Equation 8). The monkey source population is",
      "described in modellib('Zheng_2023_compoundh_cyno')."
    )
  )

  ini({
    # PK: monkey values (Table 1) scaled by Equation 8 with BW 90 kg (human)
    # and 9 kg (monkey).
    lka <- fixed(log(0.265)); label("First-order SC absorption rate constant ka (1/day)") # Methods: ka '(approx. 0.265 day-1)' assumed equal in monkeys and humans; Table 1 0.265
    lcl <- fixed(log(2.474)); label("Apparent clearance CL/F per kg body weight (mL/day/kg)") # Equation 8: 4.4 mL/day/kg (Table 1) x (90/9)^(0.75-1) = 2.474; Methods prints the rounded 'calculated value for humans = 2.5 mL/day/kg'
    lvc <- fixed(log(16.7)); label("Apparent volume Vd/F per kg body weight (mL/kg)") # Equation 8 with exponent 1: Methods 'calculated value for humans = 16.7 mL/kg'

    # Drug effect and energy balance: monkey Compound H estimates (Table 1),
    # applied unchanged (Results, Figure 6d: 'the CpdH PD parameters
    # estimated from overweight cyno').
    emax <- fixed(-100); label("Maximal drug effect on energy intake Emax (%)") # Table 1 'E max (%)' -100 (fixed)
    lec50 <- fixed(log(5.9)); label("CpdH concentration giving half-maximal effect EC50 (ug/mL)") # Table 1 'EC50 (ug/mL)' 5.9
    hill <- fixed(1); label("Hill coefficient gamma (unitless)") # Table 1 'gamma' 1 (fixed)
    lmtt <- fixed(log(1.7)); label("Time constant tau of the first-order delay between concentration and effect (day)") # Table 1 'tau (day)' 1.7
    ltime_constant_bw <- fixed(log(97)); label("Energy-balance time constant rho linking energy imbalance to body-weight change (day)") # Table 1 'rho (day)' 97
    lslope_ee_bw <- fixed(log(3.1)); label("Percent change in energy expenditure per percent change in body weight epsilon (unitless)") # Table 1 'epsilon (unitless)' 3.1
    lkcomp_ei <- fixed(log(2.8)); label("Compensatory percent change in energy intake per percent body-weight loss kcomp (unitless)") # Table 1 'k comp (unitless)' 2.8
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    ec50 <- exp(lec50)
    mtt <- exp(lmtt)
    time_constant_bw <- exp(ltime_constant_bw)
    slope_ee_bw <- exp(lslope_ee_bw)
    kcomp_ei <- exp(lkcomp_ei)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    # mg/mL -> ug/mL
    Cc <- central / vc * 1000

    e_target <- emax * Cc^hill / (Cc^hill + ec50^hill)
    d/dt(effect) <- (e_target - effect) / mtt

    eecfb <- slope_ee_bw * bw_pctcfb
    energyintakecfb <- effect - kcomp_ei * bw_pctcfb
    d/dt(bw_pctcfb) <- (energyintakecfb - eecfb) / time_constant_bw
  })
}
