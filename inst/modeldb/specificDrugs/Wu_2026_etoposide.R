Wu_2026_etoposide <- function() {
  description <- paste(
    "Two-compartment intravenous population PK model for etoposide in",
    "pediatric oncology patients including neonates and infants (Wu 2026,",
    "PAGE 34 abstract 12148). Clearance (CL) and intercompartmental",
    "clearance (Q) scale allometrically with body weight normalized to",
    "70 kg using a shared exponent of 0.75, while central (Vc) and",
    "peripheral (Vp) volumes scale linearly with body weight (exponent",
    "1.00). Central volume additionally carries a postnatal-age maturation",
    "function in which Vc at birth is 2.66-fold the mature adult value",
    "(fractional excess 1.66) and the excess decays with a half-life of",
    "0.386 years. Inter-individual variability and residual unexplained",
    "variability are not reported in the conference abstract and are held",
    "at zero for typical-value simulation.",
    sep = " "
  )
  reference <- paste(
    "Wu JH, Bernsen E, Sirvent F, Brandon A, Barnett S, Veal G, Zwaan M,",
    "Huitema A. Population pharmacokinetic analysis of etoposide and",
    "model-based dosing evaluation in pediatric oncology. PAGE 34 (2026)",
    "Abstr 12148 [www.page-meeting.org/?abstract=12148].",
    sep = " "
  )
  vignette <- "Wu_2026_etoposide"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(
      analyte = "etoposide",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "etoposide",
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
        "Used for allometric scaling normalized to 70 kg with fixed",
        "exponents of 0.75 on CL and Q and 1.00 on Vc and Vp (Wu 2026",
        "PAGE 34 abstract 12148, Results).",
        sep = " "
      ),
      source_name = "body weight"
    ),
    PNA = list(
      description = "Postnatal age (chronological time since birth)",
      units = "months",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Canonical PNA is supplied in months; model() converts to years",
        "via PNA / 12 to match the published postnatal excess-volume",
        "decay half-life of 0.386 years (Wu 2026 PAGE 34 abstract 12148,",
        "Results). PNA = 0 represents a neonate at birth.",
        sep = " "
      ),
      source_name = "postnatal age"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 243L,
    n_studies = 3L,
    n_observations = 1041L,
    age_range = "neonates (<28 days, n = 6) and infants (1 month to <=1 year, n = 65) through pediatric oncology patients (simulations evaluated 0-20 years)",
    weight_range = "not reported in abstract",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in abstract",
    disease_state = "Pediatric oncology patients receiving etoposide as part of multi-drug combination chemotherapy",
    dose_range = "3.3-5 mg/kg or 100-275 mg/m^2 IV over multiple days as 30-min, 1-h, 2-h, or 24-h infusions",
    regions = "The Netherlands (Princess Maxima Center PINOCCHIO study, protocol ID NL63037.078.18) and United Kingdom (20-center study and multi-center TDM program led by Newcastle University)",
    notes = paste(
      "Source is a PAGE 34 (2026) conference abstract (Abstr 12148). Total",
      "1041 etoposide PK samples from 243 pediatric patients, including 6",
      "neonates (<28 days) and 65 infants (>=1 month to <=1 year).",
      "Generally 4-8 PK samples per patient at pre-dose and 0-1, 1-3, 3-5,",
      "6-8, and 20-24 h post-infusion (UK patients also sampled during",
      "infusion and across multiple administrations; PINOCCHIO sampled",
      "over a single administration). Kidney and liver function on CL were",
      "evaluated as pre-specified covariates (Methods) and not reported as",
      "retained in the final model. Parameter estimation was performed in",
      "NONMEM 7.5.0.",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters for a 70 kg mature adult (Wu 2026 PAGE 34
    # abstract 12148, Results).
    lcl <- log(2.45); label("Clearance CL for a 70 kg adult (L/h)") # Results: CL 2.45 L/h (RSE 2.30%)
    lvc <- log(7.72); label("Mature central volume of distribution Vc for a 70 kg adult (L)") # Results: Vc 7.72 L (RSE 6.90%)
    lq  <- log(1.39); label("Intercompartmental clearance Q for a 70 kg adult (L/h)") # Results: Q 1.39 L/h (RSE 22.8%)
    lvp <- log(4.84); label("Peripheral volume of distribution V2 for a 70 kg adult (L)") # Results: V2 4.84 L (RSE 7.50%)

    # Fixed theory-based allometric exponents normalized to 70 kg (Results).
    cov_wt_cl_q  <- fixed(0.75); label("Allometric body-weight exponent shared across CL and Q (unitless)") # Results: fixed allometric exponent 0.75 for clearances
    cov_wt_vc_vp <- fixed(1);    label("Allometric body-weight exponent shared across Vc and Vp (unitless)") # Results: fixed allometric exponent 1.00 for volumes

    # Postnatal maturation function on Vc inferred from Results prose:
    # Vc is 2.66-fold higher (RSE 30.4%) in neonates at birth compared with
    # adults (fractional excess 2.66 - 1 = 1.66), and this excess volume
    # decays by 50% every 0.386 years (RSE 34.2%), giving first-order decay
    # rate log(2) / 0.386 per year of postnatal age.
    vc_pna_famp  <- 2.66 - 1;             label("Fractional excess of central volume over the mature value at birth (fraction)") # Results: '2.66-fold higher (30.4%) ... in neonates at birth compared with adults' -> excess = 2.66 - 1
    lvc_pna_kdes <- log(log(2) / 0.386);  label("Postnatal-age decay rate constant of excess central volume; half-life 0.386 years (1/year)") # Results: 'excess volume decays by 50% every 0.386 years (34.2%)' -> rate = log(2)/0.386

    # Inter-individual variability: NOT REPORTED in the PAGE 34 abstract.
    # Held at zero per abstract-only provenance policy; no class-typical
    # placeholders invented. See vignette Assumptions and deviations.
    etalcl ~ fixed(0) # Results: IIV on CL not reported in PAGE 34 abstract 12148
    etalvc ~ fixed(0) # Results: IIV on Vc not reported in PAGE 34 abstract 12148
    etalq  ~ fixed(0) # Results: IIV on Q not reported in PAGE 34 abstract 12148
    etalvp ~ fixed(0) # Results: IIV on V2 not reported in PAGE 34 abstract 12148

    # Residual unexplained variability: NOT REPORTED in the PAGE 34 abstract.
    # Held at zero per abstract-only provenance policy; see vignette Errata.
    propSd <- fixed(0); label("Proportional residual error SD; not reported in source abstract (fraction)") # Results: residual error not reported in PAGE 34 abstract 12148
  })

  model({
    # 1. Postnatal maturation on central volume (PNA converted from canonical
    # months to years to match the 0.386-year excess-volume half-life).
    pna_years     <- PNA / 12
    vc_pna_kdes   <- exp(lvc_pna_kdes)
    maturation_vc <- 1 + vc_pna_famp * exp(-vc_pna_kdes * pna_years)

    # 2. Individual PK parameters with fixed allometric scaling to 70 kg.
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl_q
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc_vp * maturation_vc
    q  <- exp(lq  + etalq)  * (WT / 70)^cov_wt_cl_q
    vp <- exp(lvp + etalvp) * (WT / 70)^cov_wt_vc_vp

    # 3. Micro-rate constants.
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    # 4. Two-compartment IV infusion ODE system (dosing into central).
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 5. Plasma concentration: central (mg) / vc (L) = mg/L.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
