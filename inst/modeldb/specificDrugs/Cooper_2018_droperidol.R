Cooper_2018_droperidol <- function() {
  description <- paste(
    "Two-compartment linear population PK model with a first-order",
    "lag-compartment absorption chain (depot -> transit1 -> central)",
    "for intranasal and intravenous droperidol in 7 healthy adult male",
    "volunteers (Cooper 2018). Intranasal bioavailability follows a",
    "logistic-normal IIV distribution (typical F = 17.4%, P5-P95",
    "11.6-25.3%); disposition and absorption rate constants carry",
    "log-normal IIV. The authors fitted a partial variance-covariance",
    "matrix on CL, V1, V2, and CLd in S-ADAPT, but Table 3 reports",
    "only diagonal IIV terms, so off-diagonal covariances are omitted",
    "here. No covariates were included. Residual unexplained",
    "variability is combined proportional plus additive. Dose into",
    "depot for intranasal administration or into central for",
    "intravenous administration."
  )
  reference <- paste(
    "Cooper I, Landersdorfer CB, St John AG, Graudins A.",
    "The pharmacokinetics of intranasal droperidol in volunteers",
    "characterised via population modelling.",
    "SAGE Open Med. 2018;6:2050312118813283.",
    "doi:10.1177/2050312118813283. PMID: 30574300; PMCID: PMC6295742."
  )
  vignette <- "Cooper_2018_droperidol"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ug/L"
  )
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot       = list(analyte = "droperidol", units = "mg", specimen = "administration site", verified = TRUE),
    transit1    = list(analyte = "droperidol", units = "mg", specimen = "administration site", verified = TRUE),
    central     = list(analyte = "droperidol", units = "mg", specimen = "whole blood",         verified = TRUE),
    peripheral1 = list(analyte = "droperidol", units = "mg", specimen = "tissue",              verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species        = "human",
    n_subjects     = 7L,
    n_studies      = 1L,
    age_range      = "20-43 years",
    age_median     = "23 years",
    weight_range   = "65-98 kg",
    weight_median  = "73 kg",
    height_range   = "170-195 cm",
    height_median  = "180 cm",
    sex_female_pct = 0,
    disease_state  = "Healthy adult male volunteers (BMI < 28 kg/m^2, screening QTc <= 480 ms)",
    dose_range     = paste(
      "Single 0.02 mg/kg intranasal dose in 12.5-kg weight bands",
      "(1.0-2.0 mg via LMA Mucosal Atomiser Device; mean 1.63 mg,",
      "95% CI 1.4-1.8 mg), followed after a 1-week washout by a",
      "single 0.02 mg/kg slow 10-min IV injection (mean 1.53 mg,",
      "95% CI 1.3-1.7 mg)."
    ),
    regions        = "Australia (Emergency Department, Dandenong Hospital, Monash Health, Victoria)",
    notes          = paste(
      "Open-label crossover trial (ACTRN12614000514606; Methods 'Study",
      "design', 'Study treatment', Results paragraph 1). Blood samples",
      "drawn pre-dose and at 15, 30, 45, 60, 120 min and 4, 6, 8, 10 h",
      "post-administration (post-end of the 10-min injection for IV",
      "dosing). Assayed from frozen EDTA whole-blood extracts by",
      "UHPLC-MS/MS (LLOQ 0.1 ng/mL = 0.1 ug/L; QCs spiked in blood),",
      "though the Abstract, PK analysis section, and Table 3 (CVcp,",
      "SDcp) refer to plasma concentrations and the Discussion refers",
      "to serum concentrations. Co-modelled in S-ADAPT v1.57 (MC-PEM,",
      "pmethod = 4) with S-ADAPT-TRAN. Table 3 footnote a notes IV CL",
      "and F were likely underestimated because the first IV sample",
      "was 15 min after the end of the 10-min infusion; apparent IN",
      "parameters (CL/F = 87.9 L/h) closely match IN-only modelling",
      "(84.6 L/h) and NCA (82.7 L/h)."
    )
  )

  ini({
    # =====================================================================
    # Structural PK parameters -- Cooper 2018 Table 3 (final model
    # incorporating both IN and IV data).
    # =====================================================================
    lcl         <- log(15.3);  label("Total body clearance CL (L/h)")                         # Table 3: CL = 15.3 L/h (SE 13.9%)
    lvc         <- log(3.16);  label("Central volume of distribution V1 (L)")                 # Table 3: V1 = 3.16 L (SE 34.3%)
    lvp         <- log(16.9);  label("Peripheral volume of distribution V2 (L)")              # Table 3: V2 = 16.9 L (SE 23.1%)
    lq          <- log(9.66);  label("Distribution clearance CLd (L/h)")                      # Table 3: CLd = 9.66 L/h (SE 30.0%)
    lka         <- log(0.517); label("Intranasal absorption rate constant ka (1/h)")          # Table 3: ka = 0.517 h^-1 (SE 11.5%)
    lktr        <- log(5.18);  label("Lag-compartment transfer rate constant klag (1/h)")     # Table 3: klag = 5.18 h^-1 (SE 27.6%)
    logitfdepot <- log(0.174 / (1 - 0.174)); label("Intranasal bioavailability F (fraction)") # Table 3: F = 17.4% (SE 15.0%); logistic transformation per Methods 'PK analysis'

    # =====================================================================
    # Inter-individual variability -- Cooper 2018 Table 3.
    # Log-normal IIV converted via omega^2 = log(1 + CV^2).
    # Bioavailability F uses a logistic transformation (Methods 'PK
    # analysis'); Table 3 reports P5-P95 = 11.6-25.3%, giving
    # omega_logitF = (logit(0.253) - logit(0.116)) / (2 * qnorm(0.95))
    # = ( -1.08268 - (-2.03087) ) / 3.28971 = 0.28823, omega^2 = 0.08308.
    # Results notes a partial variance-covariance matrix on CL, V1, V2,
    # and CLd was included in S-ADAPT, but off-diagonal covariances were
    # not reported in Table 3; diagonal-only IIV is encoded here.
    # =====================================================================
    etalcl         ~ log(1 + 0.296^2)  # Table 3: CL IIV = 29.6% CV; omega^2 = log(1 + 0.296^2) = 0.0840
    etalvc         ~ log(1 + 0.855^2)  # Table 3: V1 IIV = 85.5% CV; omega^2 = log(1 + 0.855^2) = 0.5487
    etalvp         ~ log(1 + 0.436^2)  # Table 3: V2 IIV = 43.6% CV; omega^2 = log(1 + 0.436^2) = 0.1740
    etalq          ~ log(1 + 0.57^2)   # Table 3: CLd IIV = 57% CV; omega^2 = log(1 + 0.57^2) = 0.2813
    etalka         ~ log(1 + 0.131^2)  # Table 3: ka IIV = 13.1% CV; omega^2 = log(1 + 0.131^2) = 0.0170
    etalktr        ~ log(1 + 0.477^2)  # Table 3: klag IIV = 47.7% CV; omega^2 = log(1 + 0.477^2) = 0.2050
    etalogitfdepot ~ 0.08308           # Table 3: F P5-P95 = 11.6-25.3% (logistic IIV); omega = 0.28823, omega^2 = 0.08308

    # =====================================================================
    # Residual unexplained variability -- Cooper 2018 Table 3.
    # Combined proportional plus additive error model (Methods 'PK analysis').
    # =====================================================================
    propSd <- 0.132; label("Proportional residual error CVcp (fraction)") # Table 3: CVcp = 13.2%
    addSd  <- 0.040; label("Additive residual error SDcp (ug/L)")         # Table 3: SDcp = 0.040 ug/L
  })

  model({
    # 1. Individual PK parameters (no covariates)
    cl     <- exp(lcl  + etalcl)
    vc     <- exp(lvc  + etalvc)
    vp     <- exp(lvp  + etalvp)
    q      <- exp(lq   + etalq)
    ka     <- exp(lka  + etalka)
    ktr    <- exp(lktr + etalktr)
    fdepot <- expit(logitfdepot + etalogitfdepot)

    # 2. Micro-constants
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    # 3. ODE system: IN lag-compartment chain (depot -> transit1 -> central)
    #    and two-compartment linear disposition (central <-> peripheral1).
    #    Amounts in mg; volumes in L; time in h.
    d/dt(depot)       <- -ktr * depot
    d/dt(transit1)    <-  ktr * depot - ka * transit1
    d/dt(central)     <-  ka * transit1 - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 4. Intranasal bioavailability applied to depot (IV doses enter central directly)
    f(depot) <- fdepot

    # 5. Observation and combined residual error.
    #    central (mg) / vc (L) = mg/L; * 1000 converts to ug/L (= ng/mL).
    Cc <- central / vc * 1000
    Cc ~ prop(propSd) + add(addSd)
  })
}
