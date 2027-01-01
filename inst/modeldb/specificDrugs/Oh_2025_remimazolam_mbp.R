Oh_2025_remimazolam_mbp <- function() {
  description <- paste(
    "Pharmacodynamic model of the dose-dependent reduction in mean blood",
    "pressure (MBP) during anesthetic induction with remimazolam in elderly",
    "patients (>= 65 years) undergoing elective gastrectomy (Oh 2025). The",
    "output map_pct is the mean blood pressure as a percent of the",
    "pre-induction baseline (100% = baseline; the paper's 'Fractional MBP'),",
    "a modified four-parameter logistic function of the cumulative remimazolam",
    "dose ('amount', mg) delivered by zero-order infusion at 6 mg/kg/h:",
    "map_pct = 100 - phi1 / (1 + exp((phi2 - amount) / phi3)), i.e. an",
    "e0 + emax logistic sigmoid with e0 = 100, a signed emax = -phi1 (the",
    "overall MBP-reduction range), an ed50 = phi2 (the amount at the",
    "inflection point) and a steepness slope = 1/phi3. Body weight (centered",
    "and scaled, WTc = (WT - 40)/60) is a covariate on both phi1 and phi2:",
    "lower-weight patients reach a larger reduction at a given cumulative",
    "dose. Between-subject variability is additive on phi1 and phi2 (none on",
    "phi3); residual error is additive. There is no PK layer: the only state",
    "accumulates the infused dose so the solved 'amount' is the cumulative",
    "remimazolam dose."
  )
  reference <- paste(
    "Oh AR, Park J, Lee JH, Choi BM. Blood Pressure Reduction During",
    "Anesthetic Induction with Remimazolam versus Propofol in Elderly",
    "Patients: Pharmacodynamic Modeling of Remimazolam. Drug Des Devel Ther.",
    "2025;19:9571-9583. doi:10.2147/DDDT.S553809."
  )
  vignette <- "Oh_2025_remimazolam_mbp"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = paste(
      "map_pct is the mean blood pressure as a percent of the pre-induction",
      "baseline (100% = baseline), the paper's 'Fractional MBP'; the driver",
      "'amount' is the cumulative remimazolam dose in mg"
    )
  )

  # The single state only accumulates the infused remimazolam dose (no
  # elimination), so the solved amount is the cumulative dose that drives the
  # logistic PD. It is not a PK disposition compartment.
  paper_specific_compartments <- c("cumdose", "map_pct")
  dosing <- "cumdose"

  compartmentData <- list(
    cumdose = list(
      analyte = "remimazolam",
      units = "mg",
      specimen = "administration site",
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
        "Entered as the centered and scaled WTc = (WT - 40)/60 (approximately",
        "0-1 over the studied range) on both phi1 and phi2 (Oh 2025 Results;",
        "Table 3 note 'WTc = (weight - 40)/60'). Also sets the zero-order",
        "infusion rate, 6 mg/kg/h = 6 * WT mg/h (Methods, Administration of",
        "Anesthetic Agents)."
      ),
      source_name = "weight"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 209L,
    n_studies = 1L,
    age_range = ">= 65 years; median 74.0 (IQR 70.0-78.0) (Table 1, remimazolam group)",
    weight_range = "mean 62.9 (SD 10.1) kg (Table 1, remimazolam group)",
    sex_female_pct = 35.4,
    disease_state = paste(
      "Elderly patients undergoing elective gastrectomy under general",
      "anesthesia; ASA physical status I-III (Table 1). Hypertension in",
      "56.0% and diabetes mellitus in 32.1% of the remimazolam group."
    ),
    dose_range = paste(
      "Remimazolam continuous zero-order infusion at 6 mg/kg/h from the start",
      "of anesthetic administration until endotracheal intubation; median",
      "cumulative dose to intubation 35.4 mg (IQR 30.6-40.6) over a median",
      "6.2 min (Table 2)."
    ),
    regions = "Single center, Asan Medical Center, Seoul, Korea",
    notes = paste(
      "Retrospective pharmacodynamic analysis of the remimazolam arm of a",
      "randomized controlled trial comparing remimazolam with propofol (KCT",
      "0006877); 209 of 432 randomized patients were analyzed per arm after",
      "excluding missing or mis-timed blood-pressure / dosing records. Blood",
      "pressure was measured at 1-minute intervals and expressed as fractional",
      "MBP (MBP / baseline MBP x 100%), using data up to immediately before",
      "intubation. Model fitted by the NLMIXED procedure in SAS 9.4; AIC-based",
      "selection. Age, sex, and histories of hypertension and diabetes were",
      "screened as covariates but only body weight was retained. The paired",
      "propofol arm (target-controlled infusion, Schnider model) was not",
      "modeled."
    )
  )

  ini({
    # Oh 2025 Table 3 (final model) and the structural equation in the Table 3
    # note:
    #   map_pct = 100 - (phi10 + phi11*WTc) /
    #               (1 + exp(((phi20 + phi21*WTc) - amount) / phi3))
    # Encoded in the canonical four-parameter logistic form
    #   map_pct = e0 + emax / (1 + exp(-slope * (amount - ed50)))
    # (Watson_2019_fexinidazole family): e0 = 100, emax = -phi1 (signed; the
    # MBP falls, so emax is negative), ed50 = phi2 (the amount at the
    # inflection point), slope = 1/phi3. Covariate and IIV are additive on the
    # natural scale of phi1 and phi2 (Oh 2025 Eqs 1-2), so emax and ed50 are
    # bare, not log-transformed.

    # e0: baseline fractional MBP, structurally 100% by the fractional-MBP
    # definition (baseline = 100%); not an estimated parameter.
    e0 <- fixed(100)
    label("Baseline fractional MBP, the low-cumulative-dose asymptote (%)") # structural: baseline MBP defined as 100% (Methods, Development of a Prediction Model)

    # emax = -phi1 = -(phi10 + cov_wt_emax*WTc). phi1 is the overall range of MBP
    # reduction, so the signed increment to the high-dose asymptote is -phi1.
    emax <- -41.23
    label("Signed maximal change in fractional MBP at the reference weight 40 kg, = -phi10 (%)") # Table 3 phi10 = 41.23 (SE 2.63, RSE 6.38%); emax = -phi10
    cov_wt_emax <- 20.03
    label("Additive WTc effect on emax, = -phi11; WTc is unitless (%)") # Table 3 phi11 = -20.03 (SE 5.62); cov_wt_emax = -phi11, so emax = -(41.23 - 20.03*WTc)

    # ed50 = phi2 = ed500 + cov_wt_ed50*WTc: cumulative dose at the logistic
    # inflection point (half-maximal MBP reduction).
    ed50 <- 18.60
    label("Cumulative remimazolam dose at the inflection point at the reference weight 40 kg, phi20 (mg)") # Table 3 phi20 = 18.60 (SE 1.38, RSE 7.42%)
    cov_wt_ed50 <- 14.55
    label("Additive WTc effect on ed50, phi21; WTc is unitless (mg)") # Table 3 phi21 = 14.55 (SE 3.34, RSE 22.96%)

    # slope = 1/phi3: logistic steepness per mg of cumulative dose. phi3 was a
    # fixed effect (no IIV), but estimated (not held constant).
    lslope <- -log(5.92)
    label("Logistic steepness of the dose-response curve, slope = 1/phi3 (1/mg)") # Table 3 phi3 = 5.92 (SE 0.25, RSE 4.22%); lslope = log(1/phi3)

    # Additive between-subject variability (Oh 2025 Eq. 2: phi_ki = phi_k +
    # eta_ki). Variances w_k^2 from Table 3; IIV on phi3 fixed to 0 and not
    # estimated.
    etaemax ~ 102.08 # Table 3 w1^2 = 102.08 (SE 14.93, RSE 14.63%); additive IIV variance on phi1
    etaed50 ~ 31.85 # Table 3 w2^2 = 31.85 (SE 5.41, RSE 16.96%); additive IIV variance on phi2

    # Additive residual error (Methods: additive intraindividual error).
    addSd_map_pct <- sqrt(18.8)
    label("Additive residual SD on map_pct (%)") # Table 3 sigma^2 = 18.8 (SE 0.96, RSE 5.11%); SD = sqrt(18.8)
  })

  model({
    # Centered and scaled body weight (Table 3 note).
    WTc <- (WT - 40) / 60

    # Individual logistic parameters: covariate and IIV additive on the natural
    # scale (Oh 2025 Eqs 1-2).
    emaxi <- emax + cov_wt_emax * WTc + etaemax
    ed50i <- ed50 + cov_wt_ed50 * WTc + etaed50
    slope <- exp(lslope)

    # Single accumulation state: the zero-order remimazolam infusion is dosed
    # into cumdose, which has no loss, so cumdose(t) is the cumulative dose
    # ('amount') delivered so far.
    d/dt(cumdose) <- 0
    amount <- cumdose

    # Modified four-parameter logistic (Oh 2025 structural equation):
    #   map_pct = 100 - phi1 / (1 + exp((phi2 - amount)/phi3))
    #          = e0 + emax / (1 + exp(-slope*(amount - ed50)))
    map_pct <- e0 + emaxi / (1 + exp(-slope * (amount - ed50i)))

    map_pct ~ add(addSd_map_pct)
  })
}
