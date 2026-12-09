Eichler_2023_cannabidiol_horse <- function() {
  description <- "Preclinical/clinical veterinary (horse). Three-compartment population PK model for cannabidiol (CBD) in serum of Haflinger x Warmblood horses after oral administration of a 55% CBD paste, parameterised per kg body weight and apparent (divided by the unknown oral bioavailability F). Absorption is a zero-order input of duration Tk0 = 1.02 h straight into the central compartment; elimination is first-order from central. Body weight was screened and not retained (Eichler 2023)"
  reference <- paste(
    "Eichler F, Pozniak B, Machnik M, Schenk I, Wingender A, Baudisch N,",
    "Thevis M, Baeumer W, Lischer C, Ehrle A. Pharmacokinetic",
    "modelling of orally administered cannabidiol and implications for",
    "medication control in horses. Front Vet Sci. 2023;10:1234551.",
    "doi:10.3389/fvets.2023.1234551.",
    sep = " "
  )
  vignette <- "Eichler_2023_cannabidiol_horse"
  # Every structural parameter is published per kg body weight (Cl/F and Q in
  # L/h/kg, volumes in L/kg; Table 4), so doses are given in mg/kg and the
  # compartment amounts are carried in mg/kg. central/vc is then mg/L; the
  # x1000 in Cc reports ng/mL, the unit of the GC/MS/MS assay (Table 1) and of
  # the additive residual SD.
  units <- list(time = "h", dosing = "mg/kg", concentration = "ng/mL")

  compartmentData <- list(
    central = list(analyte = "cannabidiol", units = "mg/kg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "cannabidiol", units = "mg/kg", specimen = "serum", verified = TRUE),
    peripheral2 = list(analyte = "cannabidiol", units = "mg/kg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list()

  # Methods 'Addition of covariates' and Results 'Population pharmacokinetic
  # analysis': 'Bodyweight as an added covariate did not show any effect on
  # the pharmacokinetic parameters and was excluded from the final model.' No
  # estimate is published.
  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened as a continuous covariate (Pearson correlation, Wald test and",
        "ANOVA, p < 0.05) and not retained; no point estimate published. The",
        "per-kg parameterisation (doses in mg/kg) already scales every clearance",
        "and volume linearly with body weight. Cohort weight 488 +/- 55 kg.",
        sep = " "
      ),
      source_name = "bodyweight"
    )
  )

  population <- list(
    species = "horse (Haflinger x Warmblood cross)",
    n_subjects = 6L,
    n_profiles = 17L,
    n_studies = 4L,
    age_range = "3-16 years",
    age_median = "11 years",
    weight_range = "488 +/- 55 kg (mean +/- SD)",
    sex_female_pct = 50,
    disease_state = "Healthy research horses (three mares, three stallions)",
    dose_range = paste(
      "Single oral doses of 0.2 mg/kg (n = 3), 1 mg/kg (n = 3) and 3 mg/kg",
      "(n = 5) in a dose-escalation study with >= 7-day washouts, then 3 mg/kg",
      "orally every 12 h for 15 days (29 doses, n = 6) after a 25-day washout.",
      "CBD given as a 55% CBD paste (TAMACAN XL 55%) inserted into a treat.",
      sep = " "
    ),
    regions = "Germany (Brandenburg)",
    notes = paste(
      "Methods 'Animals' and Results 'Horses'. The same six horses took part",
      "in all four trials; one horse was excluded from the 3 mg/kg single dose",
      "trial for jugular thrombophlebitis. Inter-occasion variability was not",
      "estimable, so each trial profile was treated as a separate individual",
      "(Results 'Population pharmacokinetic analysis'), giving 17 profiles.",
      "Serum CBD only; metabolite (7-COOH-CBD, 7-OH-CBD) data were not",
      "modelled. Fitted by SAEM in Monolix 2021R2.",
      sep = " "
    )
  )

  ini({
    # ---- Structural parameters (Table 4, 'Population value') ----------------
    # The data are oral only, so Cl, V and Q are all apparent (divided by the
    # unknown oral bioavailability F; Methods 'Population pharmacokinetic
    # analysis via a nonlinear mixed-effects model').
    ld1 <- log(1.02)
    label("Duration of the zero-order absorption input Tk0 (h)")
    # Table 4, row 'Tk0 (h)' = 1.02 (RSE 10.5%).

    lcl <- log(10.75)
    label("Apparent clearance Cl/F (L/h/kg)")
    # Table 4, row 'Cl/F (L/h/kg)' = 10.75 (RSE 6.53%).

    lvc <- log(77.13)
    label("Apparent central volume of distribution V1/F (L/kg)")
    # Table 4, row 'V1/F (L/kg)' = 77.13 (RSE 26.1%).

    lq <- log(1.35)
    label("Apparent intercompartmental clearance to the first peripheral compartment Q2 (L/h/kg)")
    # Table 4, row 'Q2 (L/h/kg)' = 1.35 (RSE 10.2%).

    lvp <- log(313.17)
    label("Apparent first peripheral volume of distribution V2/F (L/kg)")
    # Table 4, row 'V2/F (L/kg)' = 313.17 (RSE 16.2%).

    lq2 <- log(38.23)
    label("Apparent intercompartmental clearance to the second peripheral compartment Q3 (L/h/kg)")
    # Table 4, row 'Q3 (L/h/kg)' = 38.23 (RSE 41.1%).

    lvp2 <- log(241.98)
    label("Apparent second peripheral volume of distribution V3/F (L/kg)")
    # Table 4, row 'V3/F (L/kg)' = 241.98 (RSE 28.0%).

    # ---- Inter-individual variability ---------------------------------------
    # Table 4 'Omega' column is the Monolix omega, the SD of the log-normal
    # random effect; entries below are variances omega^2. Random effects were
    # estimated for Cl/F, V1/F, Q3 and V3/F only; Tk0, Q2 and V2/F carry none
    # (Results 'Population pharmacokinetic analysis').
    etalcl ~ 0.0225 # Table 4 omega(Cl/F) = 0.15; 0.15^2
    etalvc ~ 0.6889 # Table 4 omega(V1/F) = 0.83; 0.83^2

    # Results: 'Correlating V3/F and Q3 further improved the fit of the model
    # (Figure 6)'. The correlation coefficient is not printed in the text or in
    # Table 4. It was digitised by the maintainers from the two etaQ3-vs-etaV3
    # panels of Figure 6 (Pearson r of the plotted posterior samples, 0.887
    # and 0.891), rounded to r = 0.89. Covariance = 0.89 * 1.48 * 0.85 =
    # 1.11962; variances 1.48^2 = 2.1904 (Q3) and 0.85^2 = 0.7225 (V3/F).
    etalq2 + etalvp2 ~ c(
      2.1904,
      1.11962, 0.7225
    )

    # ---- Residual error (Table 4, 'Residual error') -------------------------
    # Results: 'Residual error was described through a combined 1 error model,
    # containing a constant and proportional term', i.e. Monolix combined1,
    # y = f + (a + b * f) * eps with a and b as standard deviations.
    addSd <- 0.07
    label("Additive residual SD a (ng/mL)")
    # Table 4, row 'a' = 0.07 (RSE 29.8%).

    propSd <- 0.33
    label("Proportional residual SD b (fraction)")
    # Table 4, row 'b' = 0.33 (RSE 5.04%).
  })
  model({
    # ---- Individual parameters ---------------------------------------------
    d1 <- exp(ld1)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)
    q2 <- exp(lq2 + etalq2)
    vp2 <- exp(lvp2 + etalvp2)

    # ---- Micro-constants ----------------------------------------------------
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # ---- ODE system ---------------------------------------------------------
    # Three-compartment mammillary disposition with first-order elimination
    # from central (Methods 'Population pharmacokinetic analysis'). The oral
    # dose enters central as a zero-order input of duration Tk0; dose records
    # go to cmt = "central" with rate = -2 so dur(central) is applied.
    d/dt(central) <- k21 * peripheral1 + k31 * peripheral2 - (kel + k12 + k13) * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2
    dur(central) <- d1

    # ---- Observation --------------------------------------------------------
    # central in mg/kg and vc in L/kg give mg/L; x1000 reports ng/mL.
    Cc <- central / vc * 1000
    Cc ~ add(addSd) + prop(propSd) + combined1()
  })
}
