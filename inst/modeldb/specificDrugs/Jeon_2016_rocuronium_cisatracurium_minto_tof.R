Jeon_2016_rocuronium_cisatracurium_minto_tof <- function() {
  description <- paste(
    "Minto response-surface pharmacodynamic interaction model for the",
    "neuromuscular-blocking synergy between rocuronium and cisatracurium,",
    "fitted to the train-of-four (TOF) ratio endpoint (T4/T1 on the x100",
    "scale) in 99 female surgical patients (Jeon 2016, naive-pooled NONMEM",
    "7.2). The model is a static response surface: its independent variables",
    "are the model-predicted effect-site concentrations of rocuronium and",
    "cisatracurium (ng/mL, supplied as covariates), and it has no PK",
    "compartment of its own. Each drug concentration is normalised by its",
    "Ce50; theta is the rocuronium share of the summed normalised",
    "concentrations, the ray potency is U50(theta) = 1 - beta*theta +",
    "beta*theta^2, and the combined normalised concentration U = (Uroc + Ucis)",
    "/ U50(theta) enters an inhibitory full sigmoid Emax (Emax fixed to 0). A",
    "U50(theta) < 1 for 0 < theta < 1 (beta > 0) denotes synergy. The upstream",
    "effect-site concentrations come from referred PK/ke0 models (rocuronium:",
    "Kleijn 2011; cisatracurium: Tran 1998 with ke0 re-fitted to 0.0613/min",
    "for TOF); only the response surface is estimated here.",
    sep = " "
  )
  reference <- paste(
    "Jeon YT, Oh AY, Park SH, Hwang JW, Park HP, Jun K, Choi JW.",
    "Synergism between rocuronium and cisatracurium: comparison of the Minto",
    "and Greco interaction models. Korean J Anesthesiol. 2016;69(4):341-346.",
    "doi:10.4097/kjae.2016.69.4.341. PMID 27482310. PMCID: PMC4967628.",
    "Interaction model: Minto CF, Schnider TW, Short TG, et al. Response",
    "surface model for anesthetic drug interactions. Anesthesiology.",
    "2000;92:1603-1616. doi:10.1097/00000542-200006000-00017.",
    "Effect-site concentrations predicted from referred models:",
    "rocuronium PK/ke0 Kleijn et al. (2011) Br J Clin Pharmacol 72(3):415-433",
    "(doi:10.1111/j.1365-2125.2011.04000.x; see",
    "modellib('Kleijn_2011_sugammadex_rocuronium'));",
    "cisatracurium PK Tran et al. (1998) Anesthesiology 89:489 (ke0 re-fitted",
    "to 0.0613/min for the TOF endpoint, Jeon 2016 Results).",
    sep = " "
  )
  vignette <- "Jeon_2016_rocuronium_cisatracurium"
  units <- list(
    time = "(none -- static effect-site-concentration response surface; no time evolution)",
    dosing = "(none -- effect-site concentrations are supplied as covariates, not dosed)",
    concentration = "TOF ratio (T4/T1) on the x100 scale (unitless) observation; driving effect-site concentrations in ng/mL"
  )

  covariateData <- list(
    CONC_ROCURONIUM_EFFECTSITE_NGML = list(
      description = "Model-predicted rocuronium effect-site (biophase) concentration (ng/mL).",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Independent axis of the response surface, normalised as",
        "Uroc = CONC_ROCURONIUM_EFFECTSITE_NGML / Ce50,r. A model-PREDICTED",
        "biophase concentration, never an assay measurement: for this (TOF)",
        "endpoint it is computed from the Kleijn 2011 rocuronium PK model and",
        "its effect-compartment ke0 (0.134/min). Range studied: single",
        "rocuronium doses 0.4-0.8 mg/kg and combinations (Jeon 2016 Fig. 1)."
      ),
      source_name = "Cer"
    ),
    CONC_CISATRACURIUM_EFFECTSITE_NGML = list(
      description = "Model-predicted cisatracurium effect-site (biophase) concentration (ng/mL).",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Independent axis of the response surface, normalised as",
        "Ucis = CONC_CISATRACURIUM_EFFECTSITE_NGML / Ce50,c. A model-PREDICTED",
        "biophase concentration, never an assay measurement: computed from the",
        "Tran 1998 cisatracurium PK model with ke0 = 0.0613/min re-fitted for",
        "the TOF endpoint. Range studied: single cisatracurium doses 0.1-0.2",
        "mg/kg and combinations (Jeon 2016 Fig. 1)."
      ),
      source_name = "Cec"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 99L,
    n_studies = 1L,
    age_range = "30-60 years (mean 48.1, SD 8.8)",
    weight_range = "43-85 kg (mean 59.2, SD 9.2)",
    height_range = "145-172 cm (mean 158, SD 4.9)",
    sex_female_pct = 100,
    disease_state = paste(
      "ASA physical status I-II women scheduled for elective thyroidectomy or",
      "mastoidectomy; no renal, hepatic or neuromuscular disease and no drugs",
      "interfering with neuromuscular block. Anaesthesia by propofol +",
      "remifentanil target-controlled infusion."
    ),
    dose_range = paste(
      "Radial combination design (Jeon 2016 Fig. 1): cisatracurium 0.1/0.15/0.2",
      "mg/kg or rocuronium 0.4/0.6/0.8 mg/kg alone, plus 75:25, 50:50 and 25:75",
      "single-dose-fraction combinations; 8 patients per cell."
    ),
    regions = "South Korea (Seoul National University Bundang Hospital)",
    notes = paste(
      "120 enrolled, 99 analysed (21 dropped for dosing error, early surgery",
      "end, data-collection error or interrupted finger movement). Mean serum",
      "creatinine 0.66 mg/dL (Jeon 2016 Results). Parameters are the naive-pooled",
      "NONMEM 7.2 typical values of Table 2 (Minto model, TOF column); no",
      "between-subject or residual variability was reported."
    )
  )

  ini({
    # Minto response surface for the TOF ratio, Jeon 2016 Table 2 (Minto, TOF column).
    lec50_rocuronium <- log(976)
    label("Rocuronium effect-site concentration for 50% of maximal effect, Ce50,r (ng/mL)") # Table 2 Minto TOF: Ce50,r = 976 ng/mL (RSE 4%)
    lec50_cisatracurium <- log(420)
    label("Cisatracurium effect-site concentration for 50% of maximal effect, Ce50,c (ng/mL)") # Table 2 Minto TOF: Ce50,c = 420 ng/mL (RSE 5.1%)
    le0 <- log(95.9)
    label("Baseline TOF ratio with no drug, U0 on the T4/T1 x100 scale (unitless)") # Table 2 Minto TOF: U0 = 95.9 (RSE 0.7%)
    interaction_rocuronium_cisatracurium <- 0.715
    label("Minto interaction coefficient beta on normalised potency U50; > 0 denotes synergy (unitless)") # Table 2 Minto TOF: beta = 0.715 (RSE 23.4%), 95% CI (0.387, 1.04)
    hill <- 5.76
    label("Steepness delta of the concentration-effect relationship (unitless)") # Table 2 Minto TOF: delta = 5.76 (RSE 6.4%)
    emax <- fixed(0)
    label("Maximal combined drug effect Umax (unitless)") # Table 2 Minto: Umax fixed = 0

    # Residual error: Jeon 2016 fitted the typical response surface by naive
    # pooling and reports no residual-error structure; held at 0 (see Errata).
    addSd_NMB <- fixed(0)
    label("Additive residual SD on the TOF ratio; not reported in source (unitless)") # Jeon 2016: no residual-error model reported
  })

  model({
    ce50_rocuronium <- exp(lec50_rocuronium)
    ce50_cisatracurium <- exp(lec50_cisatracurium)
    e0 <- exp(le0)

    # Normalised effect-site concentrations (Jeon 2016 eq 4).
    u_rocuronium <- CONC_ROCURONIUM_EFFECTSITE_NGML / ce50_rocuronium
    u_cisatracurium <- CONC_CISATRACURIUM_EFFECTSITE_NGML / ce50_cisatracurium

    # theta = rocuronium share of the summed normalised concentrations
    # (Jeon 2016 eq 5); 0 when no drug is present.
    theta <- 0
    if (u_rocuronium + u_cisatracurium > 0) {
      theta <- u_rocuronium / (u_rocuronium + u_cisatracurium)
    }

    # Ray potency U50(theta) and combined normalised concentration U
    # (Jeon 2016 eqs 6, 8).
    u50 <- 1 - interaction_rocuronium_cisatracurium * theta + interaction_rocuronium_cisatracurium * theta^2
    u_combined <- (u_rocuronium + u_cisatracurium) / u50

    # Inhibitory full sigmoid Emax with Emax fixed to 0 (Jeon 2016 eq 7):
    # NMB = e0 + (0 - e0) * U^delta / (1 + U^delta) = e0 / (1 + U^delta).
    NMB <- e0 + (emax - e0) * u_combined^hill / (1 + u_combined^hill)
    NMB ~ add(addSd_NMB)
  })
}
