Camargo_2025_linalool_oral <- function() {
  description <- paste(
    "Preclinical (rat).",
    "Two-compartment population PK model for orally administered",
    "(-)-linalool (LIN) with first-order absorption and linear",
    "elimination, fitted in Monolix 2019R1 to the pooled oral dataset",
    "(free LIN and the LIN/beta-cyclodextrin complex, in healthy Wistar",
    "and spontaneously hypertensive rats). Parameterised in micro-constant",
    "form exactly as the authors report it: absorption rate ka, central",
    "volume V (L/kg), first-order elimination ke, and inter-compartmental",
    "rate constants k12 and k21. The ini() values are the final-model",
    "typical (reference-category) estimates of Table 5, which correspond",
    "to free LIN given orally. The paper found complexation (and",
    "complexation in SHR) significant on V and k12 but reported no",
    "coefficients, so the complexation covariate FORM_LINALOOL_BCD is kept",
    "with fixed(0) placeholder effects on V and k12 and the model reduces",
    "to the free-LIN reference (see vignette Errata). The very low free",
    "oral exposure is captured by the extreme disposition micro-constants",
    "(k12 >> k21, a deep slowly-returning peripheral compartment) rather",
    "than by an explicit bioavailability term, which the popPK did not",
    "estimate. The model is coded per kilogram (dose mg/kg, V L/kg) so",
    "central/vc lands in ug/mL. The Monolix fit used log-normal random",
    "effects, but the omega estimates were not reported, so all IIV is held",
    "at fixed(0). This is the oral arm; see Camargo_2025_linalool_iv for",
    "the separately fitted intravenous arm.",
    sep = " "
  )
  reference <- paste(
    "Camargo S, Medeiros C, Silva L, Jesus RL, Araujo F, Brito D, Alves Q,",
    "Moraes R, Santos V, Azeredo F, Araujo A, Quintans-Junior L, Silva D.",
    "Complexed Linalool with Beta-Cyclodextrin Improve Antihypertensive",
    "Activity: Pharmacokinetic and Pharmacodynamic Insights.",
    "Pharmaceuticals (Basel). 2025;19(1):37.",
    "doi:10.3390/ph19010037.",
    "Oral final-model popPK parameters from Table 5; study design from",
    "Methods 4.3 ('Pharmacokinetics Analysis').",
    sep = " "
  )
  vignette <- "Camargo_2025_linalool"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ug/mL"
  )

  # Per-kg normalisation: V in L/kg, dose in mg/kg, so state amounts are
  # mg/kg and central/vc is mg/L == ug/mL.
  compartmentData <- list(
    depot = list(analyte = "linalool", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "linalool", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "linalool", units = "mg", specimen = "plasma", verified = TRUE)
  )

  # The paper's final oral model added categorical covariates for
  # complexation on V and k12. The published structure is kept with the
  # covariate in covariateData and fixed(0) placeholder effects (operator
  # ruling 2026-12-24, sidecar-001 option D; same pattern as Song 2022
  # danofloxacin). The coefficient magnitudes are an author-closable gap;
  # see vignette Errata and author_queries/Camargo_2025_linalool.yaml.
  covariateData <- list(
    FORM_LINALOOL_BCD = list(
      description = "Beta-cyclodextrin complexation of linalool (1 = LIN/beta-CD inclusion complex, 0 = free LIN)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (free LIN)",
      notes = paste(
        "Significant on V and the microconstant k12 in the final oral model",
        "(Section 2.1; Table 4 adding the complexation covariates gave -2LL",
        "-192.04 and AIC -174.04, Pearson p <= 0.05). The paper estimated the",
        "effect separately for complex in healthy Wistar and complex in SHR",
        "animals (four coefficients: complex and complex-in-SHR on V and k12),",
        "but none of the magnitudes are reported in Table 5, the text, any",
        "figure or the supplement, so the effect cannot be quantified. The",
        "coefficients are held at fixed(0) placeholders on V and k12; this",
        "covariate (1 for both complex groups) carries the main complexation",
        "effect, and the unreported strain-specific (SHR) split is documented",
        "in the vignette Errata rather than parameterised with a second",
        "placeholder column. Reference category (free LIN) is the Table 5",
        "typical model packaged here.",
        "Member of the auto-approved FORM_<drug>_<formulation> covariate family."
      ),
      source_name = "complexed linalool"
    )
  )

  population <- list(
    species = "rat (Wistar and spontaneously hypertensive, SHR)",
    n_subjects = 18L,
    n_studies = 1L,
    sex_female_pct = NA_real_,
    disease_state = paste(
      "Pooled oral dataset: free LIN in healthy Wistar, LIN/beta-CD in",
      "healthy Wistar, and LIN/beta-CD in spontaneously hypertensive rats",
      "(SHR, a model of essential hypertension)."
    ),
    dose_range = paste(
      "Single oral gavage: free LIN 100 mg/kg and LIN/beta-CD 100 mg/kg in",
      "Wistar; LIN/beta-CD 50 mg/kg in SHR. Reference model reproduces free",
      "LIN 100 mg/kg."
    ),
    regions = "Brazil (Federal University of Bahia, Salvador)",
    notes = paste(
      "Six animals per group. Serial sampling at 0.083-8 h; LIN by HPLC-UV",
      "at 210 nm. Population PK by Monolix 2019R1; a two-compartment model",
      "with first-order absorption, linear elimination and combined",
      "residual error was selected, then refined by adding the complexation",
      "covariates on V and k12. See Camargo 2025 Methods 4.3 and Tables 4-5."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Structural parameters -- Camargo 2025 Table 5, final oral model,
    # reference-category (free LIN) typical values. Monolix micro-constant
    # parameterisation (ka, V, ke, k12, k21). The paper's ke is kel.
    # ------------------------------------------------------------------
    lka <- log(0.226)
    label("Absorption rate constant ka (1/h)")
    # Table 5: ka = 0.226 /h (RSE 24.9%)
    lvc <- log(15.28)
    label("Central volume of distribution V (L/kg)")
    # Table 5: V = 15.28 L (per kg; RSE 29.3%)
    lkel <- log(0.163)
    label("Elimination rate constant from central ke (1/h)")
    # Table 5: ke = 0.163 /h (RSE 53.4%)
    lk12 <- log(33.7)
    label("Rate constant central -> peripheral1 k12 (1/h)")
    # Table 5 prints k12 = '3.37 x 10^2' (= 337), but its own SE (6.670)
    # and RSE (19.8%) are mutually consistent only with 33.7 = SE / RSE =
    # 6.670 / 0.198; 337 would require SE = 66.7 or RSE = 1.98%. 33.7 also
    # reproduces the observed free-oral profile (Supplementary Figure S3B),
    # whereas 337 under-predicts it ~10-fold. The printed exponent is read
    # as a misprint for '3.37 x 10^1'. See vignette Errata.
    lk21 <- log(0.0711)
    label("Rate constant peripheral1 -> central k21 (1/h)")
    # Table 5: k21 = 0.0711 /h (RSE 52.0%)

    # ------------------------------------------------------------------
    # Complexation covariate effects on V and k12 -- the final oral model
    # retained these (Section 2.1, Table 4), but Table 5 prints no
    # coefficient, so they are held at fixed(0) placeholders. The published
    # structure (complexation shifts V and k12) is preserved; the model
    # reduces to the free-LIN reference when FORM_LINALOOL_BCD = 0. See the
    # covariateData notes, the vignette Errata, and the author-query file.
    # ------------------------------------------------------------------
    cov_FORM_LINALOOL_BCD_vc <- fixed(0)
    label("Effect of beta-cyclodextrin complexation on V; unreported, placeholder (unitless)")
    # Section 2.1 / Table 4: significant on V, magnitude not reported
    cov_FORM_LINALOOL_BCD_k12 <- fixed(0)
    label("Effect of beta-cyclodextrin complexation on k12; unreported, placeholder (unitless)")
    # Section 2.1 / Table 4: significant on k12, magnitude not reported

    # ------------------------------------------------------------------
    # Between-subject variability -- Methods 4.3 states log-normal random
    # effects were used, but Table 5 reports no omega. Held at fixed(0)
    # placeholders per the standing policy for unreported IIV (operator
    # ruling 2026-12-24, sidecar-001 option D). Author-closable gap; see
    # vignette Errata and author_queries/Camargo_2025_linalool.yaml.
    # ------------------------------------------------------------------
    etalka ~ fixed(0) # Table 5: IIV on ka not reported
    etalvc ~ fixed(0) # Table 5: IIV on V not reported
    etalkel ~ fixed(0) # Table 5: IIV on ke not reported
    etalk12 ~ fixed(0) # Table 5: IIV on k12 not reported
    etalk21 ~ fixed(0) # Table 5: IIV on k21 not reported

    # ------------------------------------------------------------------
    # Residual error -- Monolix combined error model (combined1:
    # SD = a + b*Cc). Table 5 reports a (additive) and b (proportional).
    # As on the intravenous arm, b is large; transcribed as reported and
    # discussed in the vignette Errata. It does not affect the
    # typical-value reproduction.
    # ------------------------------------------------------------------
    addSd <- 0.121
    label("Additive residual error a (ug/mL)")
    # Table 5, Residual variability: a = 0.121 (RSE 5.78%)
    propSd <- 2.93
    label("Proportional residual error b (fraction)")
    # Table 5, Residual variability: b = 2.93 (RSE 3.41%)
  })

  model({
    # 1. Individual parameters (log-normal IIV, Methods 4.3; etas at
    #    fixed(0) because no omega is reported). The complexation covariate
    #    shifts V and k12 via fixed(0) placeholder effects, so the model
    #    reduces to the free-LIN reference when FORM_LINALOOL_BCD = 0.
    ka <- exp(lka + etalka)
    vc <- exp(lvc + cov_FORM_LINALOOL_BCD_vc * FORM_LINALOOL_BCD + etalvc)
    kel <- exp(lkel + etalkel)
    k12 <- exp(lk12 + cov_FORM_LINALOOL_BCD_k12 * FORM_LINALOOL_BCD + etalk12)
    k21 <- exp(lk21 + etalk21)

    # 2. First-order absorption from a depot into a two-compartment
    #    disposition with first-order elimination from central (Results
    #    2.1). No bioavailability term is estimated; the low free-oral
    #    systemic exposure is represented by the disposition micro-constants
    #    (k12 >> k21). States carry amount (mg/kg).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot + k21 * peripheral1 - k12 * central - kel * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 3. Observation. Amount in mg/kg over volume in L/kg gives mg/L == ug/mL.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd) + combined1()
  })
}
