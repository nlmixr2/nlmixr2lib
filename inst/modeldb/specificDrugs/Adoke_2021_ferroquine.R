Adoke_2021_ferroquine <- function() {
  description <- paste0(
    "Joint population PK model for oral ferroquine and its active ",
    "N-desmethyl metabolite SSR97213 in whole blood (dried blood spot) of ",
    "patients with uncomplicated Plasmodium falciparum malaria: a ",
    "three-compartment parent model with first-order absorption, an ",
    "absorption lag time and allometric body-weight scaling (reference 65 ",
    "kg; exponents 0.75 on clearances, 1 on volumes) feeding a ",
    "two-compartment metabolite model through a formation clearance. The ",
    "model is the historical Sanofi population PK model of ferroquine ",
    "(Boulu 2016, an internal report built on 541 subjects from eight ",
    "phase I and II studies) whose patient parameter values were first ",
    "printed in Adoke 2021 Additional file 3 (Table 1). Adoke 2021 applied ",
    "it with every structural and between-subject variability value fixed ",
    "and re-estimated only the two proportional residual errors on the ",
    "phase 2b ferroquine + artefenomel study, to derive individual Cmax, ",
    "day 7 concentrations and AUC(0-day 28) by Bayesian estimation. Those ",
    "day 7 concentrations drive the companion exposure-response model ",
    "modellib('Adoke_2021_ferroquine_artefenomel_acpr28')."
  )
  reference <- paste(
    "Adoke Y, Zoleko-Manego R, Ouoba S, Tiono AB, Kaguthi G, Bonzela JE,",
    "Duong TT, Nahum A, Bouyou-Akotet M, Ogutu B, et al.",
    "A randomized, double-blind, phase 2b study to investigate the efficacy,",
    "safety, tolerability and pharmacokinetics of a single-dose regimen of",
    "ferroquine with artefenomel in adults and children with uncomplicated",
    "Plasmodium falciparum malaria.",
    "Malar J. 2021;20:222. doi:10.1186/s12936-021-03749-4.",
    "Parameter values: Additional file 3 (S3 Pharmacokinetic Analysis",
    "Details), Table 1 and the 'Estimation of PK parameters' paragraph.",
    "Original model: Boulu L. POH0456. Population PK analysis of",
    "ferroquine (SSR97193) and its metabolite SSR97213 from a pool of",
    "phase I and II studies. Sanofi internal report, 2016 (unpublished).",
    sep = " "
  )
  vignette <- "Adoke_2021_ferroquine_artefenomel"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Allometric scaling with a 65 kg reference: exponent 0.75 on CL/F, ",
        "Q/F and Q2/F, exponent 1 on V1/F and V2/F (Adoke 2021 Additional ",
        "file 3 Table 1). V3/F and every SSR97213 parameter are printed ",
        "without a body-weight term and are not scaled. Doses for patients ",
        "under 35 kg were adjusted by weight band (Additional file 1 Table ",
        "S1); the dose column of a simulation carries the actual band ",
        "dose."
      ),
      source_name = "BW"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "ferroquine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "ferroquine", units = "mg", specimen = "whole blood", verified = TRUE),
    peripheral1 = list(analyte = "ferroquine", units = "mg", specimen = "not applicable", verified = TRUE),
    peripheral2 = list(analyte = "ferroquine", units = "mg", specimen = "not applicable", verified = TRUE),
    central_ssr97213 = list(analyte = "SSR97213", units = "mg", specimen = "whole blood", verified = TRUE),
    peripheral1_ssr97213 = list(analyte = "SSR97213", units = "mg", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 541L,
    n_studies = 8L,
    disease_state = paste0(
      "Historical model: healthy volunteers, asymptomatic adult subjects ",
      "and symptomatic adult and paediatric (> 2 years) malaria patients. ",
      "Parameter values are those for symptomatic patients. Application ",
      "cohort (Adoke 2021): uncomplicated Plasmodium falciparum malaria."
    ),
    age_range = "historical model: adults and children over 2 years; application cohort: > 6 months to < 70 years",
    weight_range = "application cohort: 7.7-89 kg (Adoke 2021 Table 2)",
    dose_range = paste0(
      "application cohort: single oral ferroquine 400, 600, 900 or 1200 mg ",
      "(adult-equivalent) with artefenomel 800 mg; patients under 35 kg ",
      "received weight-band doses scaled by 0.75, 0.5, 0.37 or 0.25 ",
      "(Additional file 1 Table S1)"
    ),
    regions = "application cohort: Benin, Burkina Faso, Gabon, Kenya, Mozambique, Uganda and Vietnam",
    application_cohort = paste0(
      "367 of 373 treated patients of the phase 2b study (PK Set), 2345 ",
      "ferroquine and 2348 SSR97213 dried-blood-spot samples (Adoke 2021 ",
      "Additional file 3, Results 'Data'); 289 African patients <= 5 ",
      "years, 64 African patients > 5 years and 20 Asian patients were ",
      "treated (Adoke 2021 Results)."
    ),
    notes = paste0(
      "Boulu 2016 pooled studies TDU5419, TDU5967, TDR5969, INT6856, ",
      "ACT10420, DRI10382, TDU12511 and DRI12805; DRI12805 contributed ",
      "African adults over 35 kg dosed with ferroquine plus artefenomel, ",
      "and no effect of artefenomel on ferroquine or SSR97213 PK was ",
      "found. Disease status (healthy volunteers and asymptomatic ",
      "subjects versus symptomatic patients) was a covariate of the ",
      "historical model, but Adoke 2021 prints only the patient values ",
      "and not which parameters it acted on or by how much, so the ",
      "packaged model is the patient model and does not reproduce ",
      "healthy-volunteer exposures. Ferroquine and SSR97213 were measured by LC-MS/MS in dried ",
      "blood spots, LLOQ 5 ng/mL (Adoke 2021 Additional file 3)."
    )
  )

  ini({
    # All structural and between-subject variability values below are the
    # historical patient parameters of Adoke 2021 Additional file 3,
    # Table 1 ('Parameter estimates ferroquine historical population PK
    # model in Patients [Boulu 2016]'). Adoke 2021 held every one of them
    # fixed ('with all model parameter values fixed except for the
    # residual proportional error'), so they are wrapped in fixed().

    # Ferroquine: absorption
    lfdepot <- fixed(log(1))
    label("Relative oral bioavailability of ferroquine (fraction)") # Add. file 3 Table 1, F = 1 (reference)
    ltlag <- fixed(log(0.45))
    label("Absorption lag time of ferroquine (h)") # Add. file 3 Table 1, tlag 0.45 h (RSE 1%)
    lka <- fixed(log(0.71))
    label("First-order absorption rate constant of ferroquine (1/h)") # Add. file 3 Table 1, ka 0.71 1/h (RSE 8%)

    # Ferroquine: disposition, typical values for a 65 kg patient
    lcl <- fixed(log(13.5))
    label("Apparent clearance of ferroquine at 65 kg (L/h)") # Add. file 3 Table 1, Cl/F = 13.5 * (BW/65)^0.75 L/h (RSE 6%)
    lvc <- fixed(log(2590))
    label("Apparent central volume of ferroquine at 65 kg (L)") # Add. file 3 Table 1, V1/F = 2590 * (BW/65)^1 L (RSE 4%)
    lq <- fixed(log(141))
    label("Apparent first inter-compartmental clearance of ferroquine at 65 kg (L/h)") # Add. file 3 Table 1, Q/F = 141 * (BW/65)^0.75 L/h (RSE 7%)
    lvp <- fixed(log(3540))
    label("Apparent first peripheral volume of ferroquine at 65 kg (L)") # Add. file 3 Table 1, V2/F = 3540 * (BW/65)^1 L (RSE 4%)
    lq2 <- fixed(log(19.5))
    label("Apparent second inter-compartmental clearance of ferroquine at 65 kg (L/h)") # Add. file 3 Table 1, Q2/F = 19.5 * (BW/65)^0.75 L/h (RSE 8%)
    lvp2 <- fixed(log(12400))
    label("Apparent second peripheral volume of ferroquine, not weight-scaled (L)") # Add. file 3 Table 1, V3/F = 12400 L (RSE 5%), printed without a BW term

    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of body weight on ferroquine CL/F, Q/F and Q2/F (unitless)") # Add. file 3 Table 1, (BW/65)^0.75 on Cl/F, Q/F, Q2/F
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on ferroquine V1/F and V2/F (unitless)") # Add. file 3 Table 1, (BW/65)^1 on V1/F, V2/F

    # SSR97213 (metabolite): formation and disposition, no weight scaling
    lcl_form_ssr97213 <- fixed(log(0.25))
    label("Apparent formation clearance of SSR97213 from ferroquine (L/h)") # Add. file 3 Table 1, Clpm 'Transformation FQ to SSR' 0.25 L/h (RSE 4%)
    lcl_ssr97213 <- fixed(log(0.20))
    label("Apparent clearance of SSR97213 (L/h)") # Add. file 3 Table 1, SSR97213 CL/F 0.20 L/h (RSE 4%)
    lvc_ssr97213 <- fixed(log(1))
    label("Apparent central volume of SSR97213 (L)") # Add. file 3 Table 1, SSR97213 V1/F = 1 L, printed without RSE (identifiability constraint)
    lq_ssr97213 <- fixed(log(0.72))
    label("Apparent inter-compartmental clearance of SSR97213 (L/h)") # Add. file 3 Table 1, SSR97213 Q/F 0.72 L/h (RSE 6%)
    lvp_ssr97213 <- fixed(log(43))
    label("Apparent peripheral volume of SSR97213 (L)") # Add. file 3 Table 1, SSR97213 V2/F 43 L (RSE 5%)

    # Between-subject variability. Table 1 prints 'BSV (%)' with no
    # definition; converted with the exact log-normal relation
    # omega^2 = log(1 + CV^2) (see vignette Assumptions).
    etalka ~ fixed(log(1 + 1.10^2)) # Add. file 3 Table 1, ka BSV 110% (RSE 12%)
    etalcl ~ fixed(log(1 + 0.46^2)) # Add. file 3 Table 1, Cl/F BSV 46% (RSE 10%)
    etalvc ~ fixed(log(1 + 0.56^2)) # Add. file 3 Table 1, V1/F BSV 56% (RSE 10%)
    etalq ~ fixed(log(1 + 0.90^2)) # Add. file 3 Table 1, Q/F BSV 90% (RSE 13%)
    etalvp ~ fixed(log(1 + 0.37^2)) # Add. file 3 Table 1, V2/F BSV 37% (RSE 16%)
    etalq2 ~ fixed(log(1 + 0.98^2)) # Add. file 3 Table 1, Q2/F BSV 98% (RSE 11%)
    etalcl_form_ssr97213 ~ fixed(log(1 + 0.19^2)) # Add. file 3 Table 1, Clpm BSV 19% (RSE 18%)
    etalcl_ssr97213 ~ fixed(log(1 + 0.16^2)) # Add. file 3 Table 1, SSR97213 CL/F BSV 16% (RSE 26%)
    etalq_ssr97213 ~ fixed(log(1 + 0.42^2)) # Add. file 3 Table 1, SSR97213 Q/F BSV 42% (RSE 12%)
    etalvp_ssr97213 ~ fixed(log(1 + 0.47^2)) # Add. file 3 Table 1, SSR97213 V2/F BSV 47% (RSE 18%)

    # Residual error: the only parameters Adoke 2021 re-estimated. The
    # historical values were 0.22 (ferroquine) and 0.26 (SSR97213).
    propSd <- 0.30
    label("Proportional residual error of ferroquine blood concentrations (fraction)") # Add. file 3 'Estimation of PK parameters': re-estimated 0.30 (historical 0.22, Table 1)
    propSd_ssr97213 <- 0.31
    label("Proportional residual error of SSR97213 blood concentrations (fraction)") # Add. file 3 'Estimation of PK parameters': re-estimated 0.31 (historical 0.26, Table 1)
  })

  model({
    # Individual parameters; allometric scaling to a 65 kg reference
    wt_ratio <- WT / 65

    ka <- exp(lka + etalka)
    tlag <- exp(ltlag)
    cl <- exp(lcl + etalcl) * wt_ratio^cov_wt_cl
    vc <- exp(lvc + etalvc) * wt_ratio^cov_wt_vc
    q <- exp(lq + etalq) * wt_ratio^cov_wt_cl
    vp <- exp(lvp + etalvp) * wt_ratio^cov_wt_vc
    q2 <- exp(lq2 + etalq2) * wt_ratio^cov_wt_cl
    vp2 <- exp(lvp2)

    cl_form_ssr97213 <- exp(lcl_form_ssr97213 + etalcl_form_ssr97213)
    cl_ssr97213 <- exp(lcl_ssr97213 + etalcl_ssr97213)
    vc_ssr97213 <- exp(lvc_ssr97213)
    q_ssr97213 <- exp(lq_ssr97213 + etalq_ssr97213)
    vp_ssr97213 <- exp(lvp_ssr97213 + etalvp_ssr97213)

    # Ferroquine: the formation flux to SSR97213 ('Transformation FQ to
    # SSR') leaves the parent in addition to its own clearance.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot -
      (cl + cl_form_ssr97213) / vc * central -
      q / vc * central + q / vp * peripheral1 -
      q2 / vc * central + q2 / vp2 * peripheral2
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1
    d/dt(peripheral2) <- q2 / vc * central - q2 / vp2 * peripheral2

    # SSR97213, in the same mass units as the parent (no molecular-weight
    # conversion is described in the source)
    d/dt(central_ssr97213) <- cl_form_ssr97213 / vc * central -
      cl_ssr97213 / vc_ssr97213 * central_ssr97213 -
      q_ssr97213 / vc_ssr97213 * central_ssr97213 +
      q_ssr97213 / vp_ssr97213 * peripheral1_ssr97213
    d/dt(peripheral1_ssr97213) <- q_ssr97213 / vc_ssr97213 * central_ssr97213 -
      q_ssr97213 / vp_ssr97213 * peripheral1_ssr97213

    f(depot) <- exp(lfdepot)
    alag(depot) <- tlag

    # mg/L -> ng/mL
    Cc <- central / vc * 1000
    Cc_ssr97213 <- central_ssr97213 / vc_ssr97213 * 1000

    Cc ~ prop(propSd)
    Cc_ssr97213 ~ prop(propSd_ssr97213)
  })
}
