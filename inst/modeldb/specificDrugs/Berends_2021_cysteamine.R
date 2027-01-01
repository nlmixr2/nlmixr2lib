Berends_2021_cysteamine <- function() {
  description <- "Two-compartment population PK model of oral cysteamine in healthy adult men given single 600 mg (cysteamine base) doses of three cysteamine bitartrate formulations in a three-way cross-over: immediate-release Cystagon (first-order absorption, reference bioavailability), the sustained-release PO-001 capsule (absorption lag, zero-order release into the depot over D1, then first-order absorption, relative bioavailability 0.66) and delayed-release Procysbi (a chain of nine compartments emptying at a common transit rate Ktr, relative bioavailability 0.87). Disposition is shared across formulations, with allometric weight scaling (fixed exponents 0.75 on CL/F and Q/F, 1 on V1/F and V2/F, reference 70 kg). Formulation is selected per dose with the FORM_CYSTEAMINE_SUSTAINED_RELEASE and FORM_CYSTEAMINE_DELAYED_RELEASE indicators (both 0 = Cystagon); every formulation is dosed into depot, and PO-001 doses need rate = -2 so the modelled zero-order duration applies."
  reference <- "Berends CL, Pagan L, van Esdonk MJ, Klarenbeek NB, Bergmann KR, Moerland M, de Visser SJ, Burggraaf J, Kamerling IMC. A novel sustained-release cysteamine bitartrate formulation for the treatment of cystinosis: Pharmacokinetics and safety in healthy male volunteers. Pharmacol Res Perspect. 2021;9(2):e00739. doi:10.1002/prp2.739"
  vignette <- "Berends_2021_cysteamine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling of CL/F and Q/F (exponent 0.75, fixed) and of V1/F and V2/F (exponent 1, fixed), normalised to 70 kg (Data S1 Methods; Table S1 footnote). Observed range 58.1-89.2 kg (Table 1).",
      source_name = "body weight"
    ),
    FORM_CYSTEAMINE_SUSTAINED_RELEASE = list(
      description = "1 = sustained-release cysteamine bitartrate capsule PO-001 (Eudragit RS-coated pellets), 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (immediate-release Cystagon when FORM_CYSTEAMINE_DELAYED_RELEASE is also 0)",
      notes = "Per-dose property in the cross-over. Switches on the PO-001 absorption lag, zero-order release duration, absorption rate constant and relative bioavailability (Table S1). Mutually exclusive with FORM_CYSTEAMINE_DELAYED_RELEASE.",
      source_name = "PO-001"
    ),
    FORM_CYSTEAMINE_DELAYED_RELEASE = list(
      description = "1 = delayed-release (enteric-coated) cysteamine bitartrate Procysbi, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (immediate-release Cystagon when FORM_CYSTEAMINE_SUSTAINED_RELEASE is also 0)",
      notes = "Per-dose property in the cross-over. Routes the dose through the nine-compartment transit chain with rate Ktr and applies the Procysbi relative bioavailability (Table S1). Mutually exclusive with FORM_CYSTEAMINE_SUSTAINED_RELEASE.",
      source_name = "Procysbi"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "cysteamine", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "cysteamine", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "cysteamine", units = "mg", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "cysteamine", units = "mg", specimen = "administration site", verified = TRUE),
    transit4 = list(analyte = "cysteamine", units = "mg", specimen = "administration site", verified = TRUE),
    transit5 = list(analyte = "cysteamine", units = "mg", specimen = "administration site", verified = TRUE),
    transit6 = list(analyte = "cysteamine", units = "mg", specimen = "administration site", verified = TRUE),
    transit7 = list(analyte = "cysteamine", units = "mg", specimen = "administration site", verified = TRUE),
    transit8 = list(analyte = "cysteamine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "cysteamine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "cysteamine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 11L,
    n_studies = 1L,
    age_range = "20-25 years",
    age_mean = "23 years",
    weight_range = "58.1-89.2 kg",
    weight_mean = "75.3 kg",
    bmi_range = "19.5-24.8 kg/m^2",
    sex_female_pct = 0,
    race_ethnicity = c(White = 81.8, `Asian/White` = 9.1, `Black or African American` = 9.1),
    disease_state = "Healthy male volunteers",
    dose_range = "Single oral 600 mg cysteamine base of each of Cystagon (4 x 150 mg capsules), PO-001 (150 mg capsules) and Procysbi (75 mg capsules), at least 7 days apart, fasted",
    regions = "Netherlands (single centre: Centre for Human Drug Research, Leiden)",
    notes = "Randomised, investigator-blinded, three-way cross-over (NL67638.056.18). Eleven men enrolled (Table 1); nine completed all three periods and two withdrew after period 1 (one after PO-001, one after Cystagon), so 10, 10 and 9 profiles contributed for Cystagon, PO-001 and Procysbi (Table 2). Plasma sampled predose and 0.5-24 h; cysteamine measured by LC-MS/MS (range 20-20000 ng/mL). Population model fitted in NONMEM 7.3 with FOCEI (Data S1)."
  )

  ini({
    # Disposition, typical 70 kg subject (Table S1)
    lcl <- log(96.38); label("Apparent clearance CL/F (L/h)") # Table S1 TVCL/F = 96.38 L/h (RSE 4.40%)
    lvc <- log(135.88); label("Apparent central volume V1/F (L)") # Table S1 TVV1/F = 135.88 L (RSE 5.46%)
    lq <- log(26.11); label("Apparent intercompartmental clearance Q/F (L/h)") # Table S1 TVQ/F = 26.11 L/h (RSE 5.81%)
    lvp <- log(186.64); label("Apparent peripheral volume V2/F (L)") # Table S1 TVV2/F = 186.64 L (RSE 8.89%)

    # Allometric exponents, fixed (Data S1 Methods; Table S1 footnote)
    cov_wt_cl_q <- fixed(0.75); label("Allometric exponent on CL/F and Q/F (unitless)") # Table S1 footnote: (body weight/70 kg)^0.75
    cov_wt_vc_vp <- fixed(1); label("Allometric exponent on V1/F and V2/F (unitless)") # Table S1 footnote: (body weight/70 kg)^1

    # Cystagon (immediate release): first-order absorption
    lka_ir <- log(2.84); label("Absorption rate constant, Cystagon (1/h)") # Table S1 Ka_Cystagon = 2.84 1/h (RSE 18.77%)

    # PO-001 (sustained release): lag, zero-order release into depot, first-order absorption
    lka_sr <- log(0.33); label("Absorption rate constant, PO-001 (1/h)") # Table S1 Ka_PO-001 = 0.33 1/h (RSE 14.59%)
    ld1_sr <- log(1.50); label("Duration of zero-order release into the depot, PO-001 (h)") # Table S1 D1_PO-001 = 1.50 h (RSE 8.91%)
    ltlag_sr <- log(1.64); label("Absorption lag time, PO-001 (h)") # Table S1 ALAG1_PO-001 = 1.64 h (RSE 1.64%)
    lfdepot_sr <- log(0.66); label("Bioavailability of PO-001 relative to Cystagon (fraction)") # Table S1 F1_PO-001 = 0.66 (RSE 3.73%)

    # Procysbi (delayed release): transit chain
    lktr_dr <- log(5.79); label("Transit rate constant, Procysbi (1/h)") # Table S1 Ktr_Procysbi = 5.79 1/h (RSE 14.74%)
    lfdepot_dr <- log(0.87); label("Bioavailability of Procysbi relative to Cystagon (fraction)") # Table S1 F1_Procysbi = 0.87 (RSE 3.34%)

    # IIV (exponential; Table S1 omega^2)
    etalcl ~ 0.0129 # Table S1 'IIV for CL/F' omega^2 = 0.0129 (RSE 52.26%)
    etalka ~ 0.1971 # Table S1 'IIV for Ka_Cystagon and Ka_PO-001' omega^2 = 0.1971 (RSE 45.91%); one eta shared by both formulations
    etalktr_dr ~ 0.1943 # Table S1 'IIV for Ktr_Procysbi' omega^2 = 0.1943 (RSE 47.42%)

    # Residual error
    propSd <- 0.24576; label("Proportional residual error (fraction)") # Table S1 proportional sigma^2 = 0.0604 (RSE 8.17%); SD = sqrt(0.0604)
  })

  model({
    sr <- FORM_CYSTEAMINE_SUSTAINED_RELEASE
    dr <- FORM_CYSTEAMINE_DELAYED_RELEASE

    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl_q
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc_vp
    q <- exp(lq) * (WT / 70)^cov_wt_cl_q
    vp <- exp(lvp) * (WT / 70)^cov_wt_vc_vp

    # Cystagon and PO-001 share one eta on ka (Data S1 Results)
    ka <- exp(lka_ir * (1 - sr) + lka_sr * sr + etalka)
    ktr <- exp(lktr_dr + etalktr_dr)
    d1 <- exp(ld1_sr)
    tlag <- exp(ltlag_sr)
    fdepot <- exp(lfdepot_sr * sr + lfdepot_dr * dr)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # For Procysbi the depot is the first of nine compartments that each empty
    # at ktr; for Cystagon and PO-001 the depot empties into central at ka.
    kdepot <- ka * (1 - dr) + ktr * dr

    d/dt(depot) <- -kdepot * depot
    d/dt(transit1) <- dr * kdepot * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(transit4) <- ktr * transit3 - ktr * transit4
    d/dt(transit5) <- ktr * transit4 - ktr * transit5
    d/dt(transit6) <- ktr * transit5 - ktr * transit6
    d/dt(transit7) <- ktr * transit6 - ktr * transit7
    d/dt(transit8) <- ktr * transit7 - ktr * transit8
    d/dt(central) <- (1 - dr) * kdepot * depot + ktr * transit8 - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- fdepot
    alag(depot) <- tlag * sr
    # Applies only to dose records with rate = -2 (the PO-001 doses)
    dur(depot) <- d1

    # central in mg, vc in L -> mg/L = ug/mL; x 1000 -> ng/mL
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
