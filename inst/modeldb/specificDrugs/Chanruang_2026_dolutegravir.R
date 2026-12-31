Chanruang_2026_dolutegravir <- function() {
  description <- "One-compartment population PK model for oral dolutegravir at steady state in Thai people living with HIV, with lagged first-order absorption, allometric weight scaling on CL/F and V/F (reference 61 kg), and a 25.1% lower CL/F in subjects who are both UGT1A1 poor metabolizers and NR1I2 63396 (rs2472677) TT homozygotes"
  reference <- paste(
    "Chanruang A, Birnbaum AK, Illamola SM, Sirilun S, Chupradit S, Ubolyam S,",
    "Hiranburana N, Cho YS, Shin JG, Avihingsanon A, Punyawudho B. Impact of",
    "Body Weight and",
    "Combined UGT1A1 and NR1I2 Polymorphisms on Dolutegravir Pharmacokinetics",
    "Among Thai People Living with HIV: A Population Pharmacokinetic Analysis.",
    "Pharmaceutics. 2026;18(10):1245. doi:10.3390/pharmaceutics18101245.",
    sep = " "
  )
  vignette <- "Chanruang_2026_dolutegravir"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling of CL/F and V/F with exponents fixed at 0.75 and 1 (Chanruang 2026 Methods; Table 2 rows 'CL-WT' = 0.75 FIX and 'V-WT' = 1 FIX). The reference weight of 61 kg is the one printed in Equation (1), CL/F = 0.835 x (WT/61)^0.75 x (1 + thetaG3 x G3), and is the cohort median (Table 1, 61.0 kg, range 36.8-115.1). The paper prints only the CL/F equation; the same 61 kg reference is used for V/F, which the vignette confirms by reproducing the quartiles of the paper's simulated troughs (Figure 3).",
      source_name = "WT"
    ),
    UGT1A1_PM = list(
      description = "UGT1A1 poor-metabolizer phenotype indicator (1 = poor metabolizer, 0 = extensive or intermediate)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "CPIC phenotype assignment from the UGT1A1 promoter (TA)n repeat and *6 (211G>A, rs4148323) genotypes (Chanruang 2026 Methods 2.3): poor metabolizer = *28/*28, *28/*37, *37/*37 or *6/*6. 26 of 221 participants (11.76%) were poor metabolizers (Table 1). The single-gene UGT1A1 phenotype was screened and NOT retained on its own; it enters the model only through its product with SNP_NR1I2_RS2472677_HOM (the paper's 'Group 3 variant genotypes').",
      source_name = "UGT1A1 phenotype (poor metabolizer)"
    ),
    SNP_NR1I2_RS2472677_HOM = list(
      description = "NR1I2 (PXR) 63396C>T (rs2472677) homozygous-variant (TT) indicator",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "1 = TT, 0 = CC or CT (Chanruang 2026 Methods 2.3, TaqMan genotyping). 80 of 221 participants (36.2%) were TT (Table 1). The single-SNP effect was screened and NOT retained on its own; it enters the model only through its product with UGT1A1_PM. The paper's covariate G3 ('Group 3 variant genotypes: UGT1A1 poor metabolizer + NR1I2 63396 TT', 1 if present, 0 if absent; 11 of 221 participants, 5.0%) is therefore UGT1A1_PM * SNP_NR1I2_RS2472677_HOM.",
      source_name = "NR1I2 63396 TT (component of G3)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened in the stepwise covariate search (Chanruang 2026 Methods 2.4) and not retained."
    ),
    SEXF = list(
      description = "Biological sex, 1 = female",
      units = "(binary)",
      type = "binary",
      notes = "Screened in the stepwise covariate search (Chanruang 2026 Methods 2.4) and not retained."
    ),
    SNP_ABCG2_RS2231142_HOM = list(
      description = "ABCG2 421C>A (rs2231142) homozygous-variant (AA) indicator",
      units = "(binary)",
      type = "binary",
      notes = "ABCG2 421C>A genotype and the combined groups containing ABCG2 421 AA (Groups 1, 2 and 4) were screened and not retained (Chanruang 2026 Methods 2.4 and Results 3.1)."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "dolutegravir", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "dolutegravir", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 221L,
    n_studies = 2L,
    n_observations = 1122L,
    age_range = "18-83 years (median 46)",
    weight_range = "36.8-115.1 kg (median 61.0)",
    sex_female_pct = 46.2,
    race_ethnicity = "Thai",
    disease_state = "HIV-1 infection on long-term dolutegravir-based antiretroviral therapy (virologically suppressed or stable on therapy for at least 12 months)",
    dose_range = "dolutegravir 50 mg once daily at steady state, with TAF or TDF plus FTC or 3TC",
    regions = "Thailand (HIV-NAT, Thai Red Cross AIDS and Infectious Diseases Research Centre, Bangkok)",
    notes = "Pooled from NCT03785106 (52 participants, week-0 intensive profiles before latent-TB preventive therapy started, so no rifapentine) and NCT03727152 (52 intensive profiles at weeks 24 and 48 after a switch to TAF/FTC/DTG, plus 117 participants with two sparse samples per visit). 1124 concentrations, two below the 0.1 mg/L LLOQ excluded (Chanruang 2026 Methods 2.1-2.2 and Results). Serum creatinine median 0.88 mg/dL, ALT median 29 U/L (Table 1). UGT1A1 poor / intermediate / extensive metabolizers 11.8 / 37.1 / 51.1%; NR1I2 63396 TT 36.2%; Group 3 (UGT1A1 poor metabolizer and NR1I2 63396 TT) 5.0% (11 participants)."
  )

  ini({
    # =========================================================================
    # Structural parameters: apparent (oral) values for a typical 61 kg
    # subject who does not carry the Group 3 genotype combination, Chanruang
    # 2026 Table 2 column 'NONMEM Point Estimate'. NONMEM 7.5, FOCE-I.
    # =========================================================================
    lcl <- log(0.835)
    label("Apparent oral clearance CL/F (L/h)")
    # Chanruang 2026 Equation (1) and Results 3.1: 'the estimated CL/F for
    # Thai PLWH weighing 61 kg and not carrying Group 3 variant genotypes was
    # 0.835 L/h'. Table 2 row 'CL/F (L/h)' prints the same estimate rounded,
    # 0.84 (%RSE 2.50%, 95% CI 0.79-0.88; bootstrap median 0.83).

    lvc <- log(16.0)
    label("Apparent volume of distribution V/F (L)")
    # Chanruang 2026 Table 2 row 'V/F (L)' = 16.00, %RSE 2.90%, 95% CI
    # 15.10-16.90 (bootstrap median 16.00).

    lka <- log(3.28)
    label("First-order absorption rate constant ka (1/h)")
    # Chanruang 2026 Table 2 row 'Ka (h-1)' = 3.28, %RSE 15.50%, 95% CI
    # 2.29-4.29 (bootstrap median 3.21).

    ltlag <- log(0.29)
    label("Absorption lag time (h)")
    # Chanruang 2026 Table 2 row 'ALAG (h)' = 0.29, %RSE 9.90%, 95% CI
    # 0.24-0.35 (bootstrap median 0.29). No IIV: Results 3.1, 'the IIV for
    # lag time could not be accurately estimated and was therefore omitted'.

    lfdepot <- fixed(log(1))
    label("Relative bioavailability F (unitless)")
    # Chanruang 2026 Table 2 row 'F' = 1 FIX; Results 3.1, 'The
    # bioavailability (F) was fixed to 1'. IIV is nevertheless estimated on F.

    # =========================================================================
    # Covariate effects.
    # =========================================================================
    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of body weight on CL/F (unitless)")
    # Chanruang 2026 Table 2 row 'CL-WT' = 0.75 FIX; Methods 2.4, 'exponents
    # fixed at 0.75 for CL/F and 1 for apparent volume of distribution (V/F)'.
    # Self-check: (71/61)^0.75 = 1.1207, the Results 'a 10 kg increase in BW
    # was associated with a 12.06% increase in CL/F'.

    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on V/F (unitless)")
    # Chanruang 2026 Table 2 row 'V-WT' = 1 FIX; Methods 2.4.

    cov_ugt1a1pm_nr1i2tt_cl <- -0.251
    label("Fractional change in CL/F for UGT1A1 poor metabolizers who are also NR1I2 63396 TT (unitless)")
    # Chanruang 2026 Equation (1) term (1 + thetaG3 x G3) and Results 3.1,
    # 'The DTG CL/F was 25.1% lower in PLWH carrying the Group 3 variant
    # genotypes'. Table 2 row 'CL-G3' prints it rounded, -0.25 (%RSE 30.30%,
    # 95% CI -0.40 to -0.10; bootstrap median -0.25). dOFV = -8.28.

    # =========================================================================
    # Between-subject variability, Chanruang 2026 Table 2 section
    # 'Inter-individual variability (%CV)'. Exponential (log-normal) random
    # effects (Methods 2.4). The paper does not print the formula behind its
    # %CV column; omega^2 = log(1 + CV^2) is used, the convention of the same
    # group's Punyawudho_2025_dolutegravir.R. At these magnitudes the
    # alternative omega = CV reading changes each variance by under 4% and
    # the vignette's reproduction of Table 3 cannot tell the two apart.
    # =========================================================================
    etalcl ~ 0.05783
    # Table 2 row 'IIV-CL' = 24.40 %CV, %RSE 11.30%, 95% CI 17.95-28.91;
    # omega^2 = log(1 + 0.244^2) = 0.05783.
    etalvc ~ 0.02167
    # Table 2 row 'IIV-V' = 14.80 %CV, %RSE 29.40%, 95% CI 5.74-21.56;
    # omega^2 = log(1 + 0.148^2) = 0.02167.
    etalfdepot ~ 0.05199
    # Table 2 row 'IIV-F1' = 23.10 %CV, %RSE 15.30%, 95% CI 14.40-28.82;
    # omega^2 = log(1 + 0.231^2) = 0.05199.

    # =========================================================================
    # Residual error: combined proportional and additive (Results 3.1, 'A
    # combined proportional and additive error model was selected').
    # =========================================================================
    propSd <- 0.1591
    label("Proportional residual error (fraction)")
    # Table 2 row 'RUV prop' = 15.91 %CV, %RSE 7.40%, 95% CI 13.40-18.01.
    addSd <- 0.02
    label("Additive residual error (mg/L)")
    # Table 2 row 'RUV Add (mg/L)' = 0.02, %RSE 38.10%, 95% CI 0.01-0.04.
    # Printed to two decimals only.
  })

  model({
    # 1. Combined genotype indicator: the paper's G3 ('Group 3 variant
    #    genotypes', UGT1A1 poor metabolizer + NR1I2 63396 TT; 1 if present,
    #    0 if absent) is the product of the two component indicators.
    g3 <- UGT1A1_PM * SNP_NR1I2_RS2472677_HOM

    # 2. Individual parameters. Chanruang 2026 Equation (1):
    #      CL/F = 0.835 x (WT/61)^0.75 x (1 + thetaG3 x G3)
    #    with V/F scaled on the same 61 kg reference at exponent 1 (Methods).
    cl <- exp(lcl + etalcl) * (WT / 61)^cov_wt_cl * (1 + cov_ugt1a1pm_nr1i2tt_cl * g3)
    vc <- exp(lvc + etalvc) * (WT / 61)^cov_wt_vc
    ka <- exp(lka)
    tlag <- exp(ltlag)
    fdepot <- exp(lfdepot + etalfdepot)

    # 3. Micro-constant.
    kel <- cl / vc

    # 4. One-compartment disposition with lagged first-order absorption
    #    (Results 3.1; a two-compartment model and transit compartments were
    #    tested and not retained).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    f(depot) <- fdepot
    alag(depot) <- tlag

    # 5. Observation. Dose in mg and vc in L give Cc in mg/L, the unit of the
    #    paper's concentrations, LLOQ (0.1 mg/L) and targets.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
