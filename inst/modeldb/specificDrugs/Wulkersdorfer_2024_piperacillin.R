Wulkersdorfer_2024_piperacillin <- function() {
  description <- "Two-compartment population PK model for intravenous piperacillin (given as piperacillin/tazobactam 4 g/0.5 g) in critically ill adults with severe burn injury before and after supplementation with 200 mL of 20% human albumin (Wulkersdorfer 2024). Total plasma concentration is central / Vc. Unbound concentrations are a constant fraction of the total: one fraction for in vitro ultrafiltrate and one for recovery-corrected intravascular microdialysate. Clearance, both unbound fractions and their interindividual variability were estimated separately before and after albumin supplementation, selected by the time-varying CONMED_ALBUMIN indicator; Vc, Q and Vp are shared."
  reference <- paste(
    "Wulkersdorfer B, Bergmann F, Amann L, Fochtmann-Frana A, Al Jalali V,",
    "Kurdina E, Lackner E, Wicha SG, Dorn C, Schaefer B, Ihra G, Rath T,",
    "Radtke C, Zeitlinger M. Effect of albumin substitution on",
    "pharmacokinetics of piperacillin/tazobactam in patients with severe",
    "burn injury admitted to the ICU. J Antimicrob Chemother.",
    "2024;79(2):262-270. doi:10.1093/jac/dkad368."
  )
  vignette <- "Wulkersdorfer_2024_piperacillin_tazobactam"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(
      analyte = "piperacillin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE,
      notes = "Total (bound + unbound) piperacillin amount in the central compartment; central / vc is the total arterial plasma concentration Cc."
    ),
    peripheral1 = list(
      analyte = "piperacillin",
      units = "mg",
      specimen = "tissue",
      verified = TRUE,
      notes = "Peripheral distribution compartment of the two-compartment model (Supplementary data 'Pharmacometric data analysis'); not sampled."
    )
  )

  covariateData <- list(
    CONMED_ALBUMIN = list(
      description = "Time-varying indicator that the albumin supplementation (200 mL of 20% human albumin over 30 min) has been given",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "0 on Study Day 1 (before albumin supplementation), 1 on Study Day 2 (the piperacillin/tazobactam dose that followed the albumin infusion and everything after it). Selects the pre- or post-albumin typical value and random effect of clearance, of the ultrafiltration unbound fraction and of the microdialysis unbound fraction (Supplementary Table S2). It is a switch between two separately estimated parameter sets, not a function of the serum albumin concentration (mean 24.9 g/L on Day 1 and 29.5 g/L on Day 2, Table 1).",
      source_name = "before / after albumin supplementation (pre-alb / alb)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 7L,
    n_studies = 1L,
    age_range = "mean 52.4 years (SD 19.9); adults >= 18 years",
    weight_range = "Not reported; BMI mean 29.6 kg/m^2 (SD 3.8)",
    sex_female_pct = 28.6,
    disease_state = "Severe burn injury (second- to third-degree burns over 20-60% of total body surface area, mean 32.4%), admitted to a burn ICU, sedated and mechanically ventilated, receiving piperacillin/tazobactam and albumin substitution as part of routine care; no renal replacement therapy or ECMO.",
    renal_function = "GFR mean 110.76 mL/min (SD 43.12); all above 40 mL/min (Methods 'Study medication and equipment').",
    albumin = "Serum albumin mean 24.9 g/L (SD 3.6) on Study Day 1 and 29.5 g/L (SD 2.3) on Study Day 2 (Table 1).",
    dose_range = "Piperacillin 4 g / tazobactam 0.5 g as a 30-min IV infusion every 8 h at steady state (at least three prior doses); 200 mL of 20% human albumin over 30 min before the Study Day 2 dose.",
    regions = "Austria (single burn ICU, June 2018 to December 2019).",
    notes = "Seven patients on Study Day 1; six received albumin, and the Study Day 2 microdialysis data of two of them were removed for defective catheters (Results 'Study population and study outcome'). 209 samples per drug: 77 arterial plasma, 22 ultrafiltrate, 110 intravascular microdialysate. Fitted in NONMEM 7.5.0 with PsN 5.0.0; uncertainty by LLP-SIR."
  )

  ini({
    # Structural parameters (Supplementary Table S2). Clearance was estimated
    # separately before (suffix _before) and after (suffix _after) albumin
    # supplementation; the distribution parameters are shared.
    lcl_before <- log(11.5); label("Clearance before albumin supplementation (L/h)") # Table S2 CL pre-alb = 11.5 L/h (95% CI 8.06-16.0)
    lcl_after <- log(9.30); label("Clearance after albumin supplementation (L/h)") # Table S2 CL alb = 9.30 L/h (95% CI 5.93-13.8)
    lvc <- log(13.1); label("Central volume of distribution (L)") # Table S2 Vc = 13.1 L (95% CI 10.4-16.5)
    lq <- log(15.5); label("Intercompartmental clearance (L/h)") # Table S2 Q = 15.5 L/h (95% CI 10.6-20.9)
    lvp <- log(11.8); label("Peripheral volume of distribution (L)") # Table S2 Vp = 11.8 L (95% CI 9.11-15.7)

    # Linear protein binding: unbound = fraction * total (Supplementary data
    # 'Pharmacometric data analysis'; Table S2).
    lfu_ultrafiltrate_before <- log(0.94); label("Fraction unbound in in vitro ultrafiltrate, before albumin supplementation (fraction)") # Table S2 FU UF-pre-alb = 0.94 (95% CI 0.93-0.95)
    lfu_ultrafiltrate_after <- log(0.90); label("Fraction unbound in in vitro ultrafiltrate, after albumin supplementation (fraction)") # Table S2 FU UF-alb = 0.90 (95% CI 0.89-0.91)
    lfu_microdialysis_before <- log(1.11); label("Fraction unbound in recovery-corrected microdialysate, before albumin supplementation (fraction)") # Table S2 FU MD-pre-alb = 1.11 (95% CI 0.96-1.27)
    lfu_microdialysis_after <- log(0.93); label("Fraction unbound in recovery-corrected microdialysate, after albumin supplementation (fraction)") # Table S2 FU MD-alb = 0.93 (95% CI 0.83-1.06)

    # Interindividual variability, log-normal (Methods 'Pharmacometric data
    # analysis'); Table S2 %CV converted with omega^2 = log(1 + CV^2).
    etalcl_before ~ log(1 + 0.491^2) # Table S2 IIV CL pre-alb = 49.1% CV
    etalcl_after ~ log(1 + 0.590^2) # Table S2 IIV CL alb = 59.0% CV
    etalvc ~ log(1 + 0.292^2) # Table S2 IIV Vc = 29.2% CV
    etalvp ~ log(1 + 0.333^2) # Table S2 IIV Vp = 33.3% CV
    etalfu_microdialysis_before ~ log(1 + 0.180^2) # Table S2 IIV FU MD-pre-alb = 18.0% CV
    etalfu_microdialysis_after ~ log(1 + 0.100^2) # Table S2 IIV FU MD-alb = 10.0% CV

    # Residual error, combined proportional + additive, separate per matrix
    # (Table S2). Table S2 prints no additive term for ultrafiltrate.
    propSd <- 0.108; label("Proportional residual error, total plasma (fraction)") # Table S2 RUV plasma = 10.8% CV
    addSd <- 0.41; label("Additive residual error, total plasma (mg/L)") # Table S2 RUV plasma = 0.41 mg/L
    propSd_Cc_microdialysis_unbound <- 0.233; label("Proportional residual error, microdialysate (fraction)") # Table S2 RUV MD = 23.3% CV
    addSd_Cc_microdialysis_unbound <- 1.9; label("Additive residual error, microdialysate (mg/L)") # Table S2 row printed 'RUV UF [mg/L]' but described as 'Residual additive variability for concentrations obtained from microdialysis' = 1.9 mg/L
    propSd_Cc_ultrafiltrate_unbound <- 0.0276; label("Proportional residual error, ultrafiltrate (fraction)") # Table S2 RUV UF = 2.76% CV
  })

  model({
    # Pre- and post-albumin parameter sets (Supplementary Table S2), switched
    # by CONMED_ALBUMIN; each period has its own random effect.
    cl_before <- exp(lcl_before + etalcl_before)
    cl_after <- exp(lcl_after + etalcl_after)
    cl <- cl_before * (1 - CONMED_ALBUMIN) + cl_after * CONMED_ALBUMIN
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp + etalvp)
    fu_ultrafiltrate_before <- exp(lfu_ultrafiltrate_before)
    fu_ultrafiltrate_after <- exp(lfu_ultrafiltrate_after)
    fu_ultrafiltrate <- fu_ultrafiltrate_before * (1 - CONMED_ALBUMIN) + fu_ultrafiltrate_after * CONMED_ALBUMIN
    fu_microdialysis_before <- exp(lfu_microdialysis_before + etalfu_microdialysis_before)
    fu_microdialysis_after <- exp(lfu_microdialysis_after + etalfu_microdialysis_after)
    fu_microdialysis <- fu_microdialysis_before * (1 - CONMED_ALBUMIN) + fu_microdialysis_after * CONMED_ALBUMIN

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Total plasma, ultrafiltrate and microdialysate concentrations. The
    # source fitted microdialysate as the mean over each collection interval
    # (Tunblad approach); here it is the instantaneous value.
    Cc <- central / vc
    Cc_ultrafiltrate_unbound <- fu_ultrafiltrate * Cc
    Cc_microdialysis_unbound <- fu_microdialysis * Cc

    Cc ~ add(addSd) + prop(propSd)
    Cc_ultrafiltrate_unbound ~ prop(propSd_Cc_ultrafiltrate_unbound)
    Cc_microdialysis_unbound ~ add(addSd_Cc_microdialysis_unbound) + prop(propSd_Cc_microdialysis_unbound)
  })
}
