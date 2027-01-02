Benson_2021_damoctocogAlfaPegol <- function() {
  description <- paste(
    "PD-PK decision model of bleeding under intravenous prophylaxis with the",
    "extended half-life FVIII damoctocog alfa pegol (Jivi, BAY 94-9027) in",
    "adolescents and adults with severe haemophilia A (Benson 2021). FVIII",
    "activity follows a one-compartment model with typical clearance and",
    "steady-state volume per kg body weight taken from the product SmPC (no",
    "between-subject variability; doses in IU/kg, activity in IU/mL, 1 IU/mL =",
    "100% of normal). The expected bleed rate is a step function of FVIII",
    "activity: the annualised bleeding rates (ABR) for all, spontaneous and",
    "traumatic bleeds in five activity categories (<=1%, >1-5%, >5-20%,",
    ">20-50%, >50%), estimated by negative binomial regression of pathfinder 2",
    "bleeds on hourly predicted FVIII activity. Three cumulative-intensity",
    "states integrate the rates, so their increments are the expected bleed",
    "counts. Sister models with the same bleed-rate layer and product-specific",
    "PK: Benson_2021_turoctocogAlfaPegol, Benson_2021_rurioctocogAlfaPegol and",
    "Benson_2021_efmoroctocogAlfa. The bleed-rate layer was fitted to turoctocog alfa",
    "pegol data; the authors assume it holds for damoctocog alfa pegol.",
    sep = " "
  )
  reference <- paste(
    "Benson G, Morton T, Thomas H, Lee XY. Long-Term Outcomes of Previously",
    "Treated Adult and Adolescent Patients with Severe Hemophilia A Receiving",
    "Prophylaxis with Extended Half-Life FVIII Treatments: An Economic",
    "Analysis from a United Kingdom Perspective. Clinicoecon Outcomes Res.",
    "2021;13:39-51. doi:10.2147/CEOR.S280574.",
    "Clearance, Vss and the base-case regimen from Table 1 (SmPC values,",
    "weighted across patients aged 12-17 and >=18 years); the steady-state",
    "profile from Equation 2; the category ABRs from Supplementary Table S1.",
    sep = " "
  )
  vignette <- "Benson_2021_extendedHalfLifeFviii"
  paper_specific_parameters <- c(
    "labr_bleed_le1",
    "labr_bleed_1to5",
    "labr_bleed_5to20",
    "labr_bleed_20to50",
    "labr_bleed_gt50",
    "labr_spont_le1",
    "labr_spont_1to5",
    "labr_spont_5to20",
    "labr_spont_20to50",
    "labr_spont_gt50",
    "labr_trauma_le1",
    "labr_trauma_1to5",
    "labr_trauma_5to20",
    "labr_trauma_20to50",
    "labr_trauma_gt50"
  )

  units <- list(
    time = "h",
    dosing = "IU/kg",
    concentration = "IU/mL",
    bleed_rate = "events/year",
    cumulative_bleeds = "expected number of bleeds"
  )
  dosing <- "central"

  # Amounts are per kilogram of body weight: Table 1 gives clearance in
  # mL/h/kg and Vss in mL/kg and the doses are in IU/kg, so amount / volume
  # is FVIII activity in IU/mL.
  compartmentData <- list(
    central = list(
      analyte = "damoctocog alfa pegol",
      units = "IU/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    cumhaz_bleed = list(
      analyte = "expected cumulative count of all treated bleeds",
      units = "bleeds",
      specimen = "not applicable",
      verified = TRUE
    ),
    cumhaz_bleed_spont = list(
      analyte = "expected cumulative count of spontaneous treated bleeds",
      units = "bleeds",
      specimen = "not applicable",
      verified = TRUE
    ),
    cumhaz_bleed_trauma = list(
      analyte = "expected cumulative count of traumatic treated bleeds",
      units = "bleeds",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 186L,
    n_studies = 1L,
    age_range = ">=12 years (adolescents and adults)",
    sex_female_pct = 0,
    disease_state = "severe haemophilia A (FVIII < 1%), previously treated patients without inhibitors",
    dose_range = paste(
      "Base case 35 IU/kg every 84 h (twice weekly), the midpoint of the",
      "SmPC dosing (Table 1); the cost model also gives 52.5 IU/kg every 120 h",
      "and 60 IU/kg every 168 h. Table 6 scenarios: low 30 IU/kg every 84 h, high 60 IU/kg every 120 h."
    ),
    regions = "multinational (pathfinder 2); economic model from a UK NHS perspective",
    notes = paste(
      "Two populations contribute. The bleed-rate layer was fitted to the 186",
      "adolescents and adults of the pathfinder 2 phase III trial of",
      "turoctocog alfa pegol, main phase and first extension (Supplementary",
      "Table S1; NCT01480180), with FVIII activity predicted hourly from",
      "dosing diaries and individual or weight-scaled pathfinder 1 PK",
      "parameters. The PK layer is not a fit to individual data: clearance and",
      "Vss are the SmPC values weighted across patients aged 12-17 and >=18",
      "years (Table 1 footnote). The decision model enters males at age 12 and",
      "follows them for 70 years; demographics of pathfinder 2 are not",
      "tabulated in the paper. The pathfinder 2 FVIII-bleed relationship is",
      "assumed to hold for damoctocog alfa pegol (Methods, Bleeding Episodes)."
    )
  )

  paper_specific_compartments <- c("cumhaz_bleed", "cumhaz_bleed_spont", "cumhaz_bleed_trauma")

  ini({
    # PK layer: product SmPC values used as fixed inputs to the decision
    # model (Benson 2021 Table 1), not estimated in this paper.
    lcl <- fixed(log(1.50)); label("Clearance per kg body weight (mL/h/kg)") # Table 1 'Clearance (mL/h/kg)' = 1.50, damoctocog alfa pegol (SmPC)
    lvc <- fixed(log(37.60)); label("Steady-state volume of distribution per kg body weight (mL/kg)") # Table 1 'Vss (mL/kg)' = 37.60, damoctocog alfa pegol (SmPC)

    # Bleed-rate layer: negative binomial regression ABRs per FVIII activity
    # category, pathfinder 2 adolescents/adults (n = 186), Supplementary
    # Table S1. Three separate regressions (all, spontaneous, traumatic).
    labr_bleed_le1 <- log(13.21); label("ABR of all bleeds at FVIII activity <=1% (events/year)") # Table S1 'All bleeds' <=1% = 13.21 (95% CI 8.78, 19.86)
    labr_bleed_1to5 <- log(5.43); label("ABR of all bleeds at FVIII activity >1-5% (events/year)") # Table S1 'All bleeds' >1-5% = 5.43 (3.76, 7.83)
    labr_bleed_5to20 <- log(4.05); label("ABR of all bleeds at FVIII activity >5-20% (events/year)") # Table S1 'All bleeds' >5-20% = 4.05 (3.08, 5.32)
    labr_bleed_20to50 <- log(2.48); label("ABR of all bleeds at FVIII activity >20-50% (events/year)") # Table S1 'All bleeds' >20-50% = 2.48 (1.75, 3.51)
    labr_bleed_gt50 <- log(1.19); label("ABR of all bleeds at FVIII activity >50% (events/year)") # Table S1 'All bleeds' >50% = 1.19 (0.88, 1.61)

    labr_spont_le1 <- log(9.71); label("ABR of spontaneous bleeds at FVIII activity <=1% (events/year)") # Table S1 'Spontaneous bleeds' <=1% = 9.71 (6.19, 15.23)
    labr_spont_1to5 <- log(3.87); label("ABR of spontaneous bleeds at FVIII activity >1-5% (events/year)") # Table S1 'Spontaneous bleeds' >1-5% = 3.87 (2.48, 6.05)
    labr_spont_5to20 <- log(2.41); label("ABR of spontaneous bleeds at FVIII activity >5-20% (events/year)") # Table S1 'Spontaneous bleeds' >5-20% = 2.41 (1.74, 3.34)
    labr_spont_20to50 <- log(1.38); label("ABR of spontaneous bleeds at FVIII activity >20-50% (events/year)") # Table S1 'Spontaneous bleeds' >20-50% = 1.38 (0.92, 2.07)
    labr_spont_gt50 <- log(0.63); label("ABR of spontaneous bleeds at FVIII activity >50% (events/year)") # Table S1 'Spontaneous bleeds' >50% = 0.63 (0.43, 0.93)

    labr_trauma_le1 <- log(4.36); label("ABR of traumatic bleeds at FVIII activity <=1% (events/year)") # Table S1 'Traumatic bleeds' <=1% = 4.36 (2.84, 6.71)
    labr_trauma_1to5 <- log(1.60); label("ABR of traumatic bleeds at FVIII activity >1-5% (events/year)") # Table S1 'Traumatic bleeds' >1-5% = 1.60 (1.05, 2.43)
    labr_trauma_5to20 <- log(1.64); label("ABR of traumatic bleeds at FVIII activity >5-20% (events/year)") # Table S1 'Traumatic bleeds' >5-20% = 1.64 (1.18, 2.27)
    labr_trauma_20to50 <- log(1.11); label("ABR of traumatic bleeds at FVIII activity >20-50% (events/year)") # Table S1 'Traumatic bleeds' >20-50% = 1.11 (0.72, 1.72)
    labr_trauma_gt50 <- log(0.54); label("ABR of traumatic bleeds at FVIII activity >50% (events/year)") # Table S1 'Traumatic bleeds' >50% = 0.54 (0.36, 0.81)
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    kel <- cl / vc

    # One-compartment intravenous bolus model; at steady state this is
    # Equation 2, C(t) = D * IR * exp(-t/MRT) / (1 - exp(-tau/MRT)) with
    # IR = 1/Vss and MRT = Vss/CL. No endogenous FVIII baseline.
    d/dt(central) <- -kel * central

    # FVIII activity (IU/mL; 0.01 IU/mL = 1%).
    Cc <- central / vc

    # Category boundaries (Methods, 'PD Modeling'): <=1%, >1-5%, >5-20%,
    # >20-50% and >50%, i.e. 0.01, 0.05, 0.20 and 0.50 IU/mL.
    if (Cc <= 0.01) {
      abr_bleed <- exp(labr_bleed_le1)
      abr_spont <- exp(labr_spont_le1)
      abr_trauma <- exp(labr_trauma_le1)
    } else if (Cc <= 0.05) {
      abr_bleed <- exp(labr_bleed_1to5)
      abr_spont <- exp(labr_spont_1to5)
      abr_trauma <- exp(labr_trauma_1to5)
    } else if (Cc <= 0.20) {
      abr_bleed <- exp(labr_bleed_5to20)
      abr_spont <- exp(labr_spont_5to20)
      abr_trauma <- exp(labr_trauma_5to20)
    } else if (Cc <= 0.50) {
      abr_bleed <- exp(labr_bleed_20to50)
      abr_spont <- exp(labr_spont_20to50)
      abr_trauma <- exp(labr_trauma_20to50)
    } else {
      abr_bleed <- exp(labr_bleed_gt50)
      abr_spont <- exp(labr_spont_gt50)
      abr_trauma <- exp(labr_trauma_gt50)
    }

    # Expected bleed counts: ABRs are per year of 365.25 days of 24 h.
    d/dt(cumhaz_bleed) <- abr_bleed / (365.25 * 24)
    d/dt(cumhaz_bleed_spont) <- abr_spont / (365.25 * 24)
    d/dt(cumhaz_bleed_trauma) <- abr_trauma / (365.25 * 24)
  })
}
