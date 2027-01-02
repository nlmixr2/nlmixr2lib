Ngo_2020_duloxetine_rat <- function() {
  description <- "Preclinical (rat). Joint one-compartment parent-plus-metabolite population PK model for duloxetine (DLX) and its major metabolite 4-hydroxy duloxetine (4-HD) in rats, with a propolis (PPL) drug-drug-interaction covariate (Ngo 2020, NONMEM fit to 18 Sprague-Dawley rats). DLX is absorbed first-order (Ka) from a single depot that splits by a pre-systemic first-pass conversion fraction Fpm: a fraction 1 - Fpm reaches the DLX central compartment and the complementary fraction Fpm is converted pre-systemically to 4-HD. In the systemic circulation DLX is cleared by a non-metabolic clearance CLp (the only parameter carrying inter-individual variability) and by a metabolic-formation clearance CLpm that converts it to 4-HD; 4-HD is eliminated with apparent clearance CLm/Fm and apparent volume Vm/Fm (the parent-to-metabolite conversion is treated as mass-based 1:1, with no molecular-weight correction). Propolis, a CYP1A2 inhibitor, reduces both conversion routes through Michaelis-Menten / Imax terms in the co-administered PPL dose (mg/kg): it inhibits the systemic formation clearance CLpm completely at high dose (Imax = 1.00, ID50 = 276 mg/kg) and the pre-systemic fraction Fpm partially (Imax = 0.147, ID50 = 538 mg/kg), so co-administered propolis raises DLX exposure and lowers 4-HD exposure. Disposition parameters are reported per kilogram of body weight, so the model multiplies them by the WT covariate. The sibling model Ngo_2020_duloxetine_human carries the interspecies extrapolation of this fit to a 70 kg human."
  reference <- "Ngo TL, Lee C-H, Han N, Back H-M, Rhee S-J, Noh K, Yun H-Y, Kang W, Chae J-W. Application of an Inter-Species Extrapolation Method for the Prediction of Drug Interactions between Propolis and Duloxetine in Humans. Int J Mol Sci. 2020;21(5):1862. doi:10.3390/ijms21051862 (Table 2, Figures 1-4, Equations 1-2, 6-9 and Sections 2.2, 4.3). Rat fit in NONMEM 7.3.0 by FOCE with interaction."
  vignette <- "Ngo_2020_duloxetine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed. Ngo 2020 Table 2 reports every rat disposition parameter in per-kilogram units (CLp, CLpm/Fp, CLm/Fm in L/h/kg; Vp/Fp, Vm/Fm in L/kg), so multiplying by WT is the unit conversion those units denote rather than an estimated allometric relationship -- the exponent is exactly 1. Rats were dosed on a mg/kg basis (40 mg/kg DLX; Ngo 2020 Section 4.2), so the simulated DLX amount is 40 * WT mg and the resulting concentration is WT-invariant. Rat body weights are not reported in the paper; a value near 0.25 kg is the natural default for a Sprague-Dawley rat.",
      source_name = "Body weight (implicit in the L/h/kg and L/kg parameter units)"
    ),
    DOSE_PROPOLIS_MGKG = list(
      description = "Co-administered propolis (PPL) dose on the current dose record, expressed as the equivalent amount of natural propolis normalised to body weight (mg/kg). The three rat groups received 0, 500 or 1500 mg/kg.",
      units = "mg/kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed over the single-dose PK window. Drives the two Michaelis-Menten / Imax inhibition terms (Ngo 2020 Equations 1-2): on the systemic formation clearance CLpm (imax_cl_met = 1.00, ed50_cl_met = 276 mg/kg) and on the pre-systemic conversion fraction Fpm (imax_fm = 0.147, ed50_fm = 538 mg/kg). PPL doses are the equivalent amounts of natural propolis (Ngo 2020 Section 4.2). In the sibling human model the clinical daily propolis regimen (0, 5000 or 15,000 mg/day) is supplied in these same mg/kg units after dividing by the 70 kg reference body weight (0, 71.43 or 214.29 mg/kg).",
      source_name = "Dose PPL (the equivalent amount of natural propolis, mg/kg)"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "duloxetine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "duloxetine", units = "mg", specimen = "plasma", verified = TRUE),
    central_4oh = list(analyte = "4-hydroxy duloxetine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "rat (Sprague-Dawley)",
    n_subjects = 18L,
    n_studies = 1L,
    weight_median = "Not reported; Sprague-Dawley rats (a value near 0.25 kg is a reasonable default for simulation)",
    disease_state = "Healthy rats, randomised into three groups of six (G1, G2, G3; n = 6/group)",
    dose_range = "Single oral DLX 40 mg/kg in every rat; co-administered with propolis at 0 mg/kg (G1), 500 mg/kg (G2) or 1500 mg/kg (G3). Propolis doses are the equivalent amounts of natural propolis.",
    regions = "Republic of Korea (Chungnam National University, Daejeon)",
    notes = "Plasma DLX and 4-HD sampled at pre-dose and 0.25, 0.5, 1, 2, 4, 8, 12 and 24 h post-dose, assayed by HPLC-MS/MS over 5-1000 ng/mL (Ngo 2020 Section 4.2). Animal study approved by the Animal Ethics Committee of Chungnam National University (No. CNU-00721). Fitted in NONMEM 7.3.0 by FOCE with interaction (Ngo 2020 Section 4.3). Only the non-metabolic DLX clearance CLp carries inter-individual variability (7.90% CV); 4-HD disposition and the propolis effects have no IIV. The propolis extract composition is given in Ngo 2020 Table 5 (chrysin, galangin and other flavonoids)."
  )

  ini({
    # ====================================================================
    # Structural PK parameters -- Ngo 2020 Table 2 (final model). All
    # clearances and volumes are reported per kilogram of body weight and
    # are multiplied by WT in model(). CLpm/Fp, CLp/Fp and Vp/Fp are
    # apparent DLX parameters (divided by the post-first-pass
    # bioavailability Fp); CLm/Fm and Vm/Fm are apparent 4-HD parameters
    # (divided by the 4-HD bioavailability Fm).
    # ====================================================================
    lka <- log(1.35)
    label("First-order absorption rate constant Ka of DLX (1/h)")  # Ngo 2020 Table 2: Ka = 1.35 1/h, RSE 8.10%
    lcl_nonmet <- log(1.97)
    label("Apparent non-metabolic DLX clearance CLp per kg (all routes except conversion to 4-HD) (L/h/kg)")  # Ngo 2020 Table 2: CLp = 1.97 L/h/kg, RSE 22.6%
    lcl_met <- log(1.26)
    label("Apparent systemic metabolic-formation clearance CLpm/Fp per kg (DLX converted to 4-HD) without propolis (L/h/kg)")  # Ngo 2020 Table 2: CLpm/Fp = 1.26 L/h/kg, RSE 30.7%
    lvc <- log(14.6)
    label("Apparent DLX central volume of distribution Vp/Fp per kg (L/kg)")  # Ngo 2020 Table 2: Vp/Fp = 14.6 L/kg, RSE 26.4%
    lcl_4oh <- log(12.3)
    label("Apparent 4-HD clearance CLm/Fm per kg (L/h/kg)")  # Ngo 2020 Table 2: CLm/Fm = 12.3 L/h/kg, RSE 13.6%
    lvc_4oh <- log(84.2)
    label("Apparent 4-HD volume of distribution Vm/Fm per kg (L/kg)")  # Ngo 2020 Table 2: Vm/Fm = 84.2 L/kg, RSE 21.6%
    lfm <- log(0.589)
    label("Pre-systemic first-pass conversion fraction Fpm of DLX to 4-HD at the depot, without propolis (unitless)")  # Ngo 2020 Table 2: Fpm = 0.589, RSE 15.9%

    # ====================================================================
    # Propolis drug-drug-interaction parameters. Ngo 2020 models the
    # CYP1A2 inhibition by propolis with Michaelis-Menten / Imax terms in
    # the co-administered PPL dose (mg/kg), Equations 1-2:
    #   CLpm = TVCLpm * (1 - imax_cl_met * Dose / (Dose + ed50_cl_met))
    #   Fpm  = TVFpm  * (1 - imax_fm     * Dose / (Dose + ed50_fm))
    # imax_cl_met was held at 1.00 (complete inhibition of systemic
    # conversion at high propolis dose): Table 2 prints a blank RSE and a
    # degenerate bootstrap 95% CI [1.00, 1.00] across 1000 replicates.
    # ====================================================================
    imax_cl_met <- fixed(1.00)
    label("Maximum fractional inhibition by propolis of the systemic formation clearance CLpm (unitless)")  # Ngo 2020 Table 2: Emax_CLpm = 1.00; blank RSE and bootstrap 95% CI [1.00, 1.00] indicate it was held constant
    led50_cl_met <- log(276)
    label("Propolis dose giving half-maximal inhibition of CLpm (mg/kg)")  # Ngo 2020 Table 2: IC50_CLpm = 276 mg/kg, RSE 77.2%
    imax_fm <- 0.147
    label("Maximum fractional inhibition by propolis of the pre-systemic conversion fraction Fpm (unitless)")  # Ngo 2020 Table 2: Emax_Fpm = 0.147, RSE 85.7%
    led50_fm <- log(538)
    label("Propolis dose giving half-maximal inhibition of Fpm (mg/kg)")  # Ngo 2020 Table 2: IC50_Fpm = 538 mg/kg, RSE 358%

    # ====================================================================
    # Inter-individual variability. Ngo 2020 retains IIV only on the
    # non-metabolic DLX clearance CLp, reported as 7.90% CV, converted to
    # the log-scale variance by the lognormal identity omega^2 =
    # log(CV^2 + 1).
    # ====================================================================
    etalcl_nonmet ~ log(0.0790^2 + 1)  # Ngo 2020 Table 2: IIV CLp = 7.90% CV (RSE 70.0%, shrinkage 14.0%) -> omega^2 = 0.006222

    # ====================================================================
    # Residual unexplained variability -- proportional on each analyte's
    # ng/mL plasma concentration (Ngo 2020 Equation 7).
    # ====================================================================
    propSd <- 0.199
    label("Proportional residual error on plasma DLX concentration (fraction)")  # Ngo 2020 Table 2: Prop_p (DLX) = 19.9%, RSE 13.4%
    propSd_4oh <- 0.240
    label("Proportional residual error on plasma 4-HD concentration (fraction)")  # Ngo 2020 Table 2: Prop_m (4-HD) = 24.0%, RSE 10.3%
  })

  model({
    # ====================================================================
    # Individual PK parameters. Clearances and volumes are per-kilogram
    # quantities, so each is multiplied by body weight to give the
    # absolute L/h and L the ODEs require. Only CLp carries IIV.
    # ====================================================================
    cl_nonmet <- exp(lcl_nonmet + etalcl_nonmet) * WT
    cl_met0 <- exp(lcl_met) * WT
    vc <- exp(lvc) * WT
    cl_4oh <- exp(lcl_4oh) * WT
    vc_4oh <- exp(lvc_4oh) * WT
    ka <- exp(lka)
    fm0 <- exp(lfm)
    ed50_cl_met <- exp(led50_cl_met)
    ed50_fm <- exp(led50_fm)

    # Propolis Michaelis-Menten / Imax inhibition of both conversion
    # routes (Ngo 2020 Equations 1-2); DOSE_PROPOLIS_MGKG is the
    # co-administered propolis dose in mg/kg.
    cl_met <- cl_met0 *
      (1 - imax_cl_met * DOSE_PROPOLIS_MGKG / (DOSE_PROPOLIS_MGKG + ed50_cl_met))
    fm <- fm0 *
      (1 - imax_fm * DOSE_PROPOLIS_MGKG / (DOSE_PROPOLIS_MGKG + ed50_fm))

    # ====================================================================
    # Joint one-compartment DLX + 4-HD disposition (Ngo 2020 Figure 1).
    # The oral DLX dose enters the depot and is absorbed first-order. At
    # absorption the depot flux splits: the fraction 1 - Fpm reaches the
    # DLX central compartment and the fraction Fpm is converted
    # pre-systemically to 4-HD (first-pass metabolism, Equation 8). In the
    # systemic circulation DLX is cleared non-metabolically (CLp) and by
    # conversion to 4-HD (CLpm); the conversion flux feeds the 4-HD
    # compartment, which is eliminated with clearance CLm. The parent and
    # metabolite volumes and clearances are apparent, so the conversion
    # term cl_met / vc is the true systemic conversion rate constant (the
    # apparent-parameter scale factors cancel) and Cc / Cc_4oh are the
    # correctly scaled plasma concentrations.
    # ====================================================================
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot * (1 - fm) - (cl_nonmet + cl_met) / vc * central
    d/dt(central_4oh) <- ka * depot * fm + cl_met / vc * central -
      cl_4oh / vc_4oh * central_4oh

    # Doses are in mg and volumes in L, so central / vc is mg/L = ug/mL;
    # the factor 1000 converts to the ng/mL units of the observed
    # concentrations.
    Cc <- central / vc * 1000
    Cc_4oh <- central_4oh / vc_4oh * 1000

    Cc ~ prop(propSd)
    Cc_4oh ~ prop(propSd_4oh)
  })
}
