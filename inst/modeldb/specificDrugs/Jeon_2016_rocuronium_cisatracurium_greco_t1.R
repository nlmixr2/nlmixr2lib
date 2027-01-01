Jeon_2016_rocuronium_cisatracurium_greco_t1 <- function() {
  description <- paste(
    "Greco response-surface pharmacodynamic interaction model for the",
    "neuromuscular-blocking synergy between rocuronium and cisatracurium,",
    "fitted to the first-twitch depression endpoint T1% (first twitch of the",
    "train-of-four as a percentage of the pre-blocker control twitch) in 99",
    "female surgical patients (Jeon 2016, naive-pooled NONMEM 7.2). The model",
    "is a static response surface: its independent variables are the",
    "model-predicted effect-site concentrations of rocuronium and cisatracurium",
    "(ng/mL, supplied as covariates), and it has no PK compartment of its own.",
    "The Greco normalised combined concentration",
    "NCC = Cer/Ce50,r + Cec/Ce50,c + alpha * (Cer/Ce50,r) * (Cec/Ce50,c) enters",
    "an inhibitory full sigmoid Emax (Emax fixed to 0), so T1% falls from the",
    "baseline E0 toward 0 as combined blockade increases; the interaction term",
    "alpha > 0 denotes synergy. The upstream effect-site concentrations come",
    "from referred PK/ke0 models (rocuronium: Fernandez-Candil 2008;",
    "cisatracurium: Tran 1998); only the response surface is estimated here.",
    sep = " "
  )
  reference <- paste(
    "Jeon YT, Oh AY, Park SH, Hwang JW, Park HP, Jun K, Choi JW.",
    "Synergism between rocuronium and cisatracurium: comparison of the Minto",
    "and Greco interaction models. Korean J Anesthesiol. 2016;69(4):341-346.",
    "doi:10.4097/kjae.2016.69.4.341. PMID 27482310. PMCID: PMC4967628.",
    "Effect-site concentrations predicted from referred models:",
    "rocuronium PK Fernandez-Candil et al. (2008) Eur J Clin Pharmacol",
    "64(11):1065-1073 (doi:10.1007/s00228-008-0485-7);",
    "cisatracurium PK/ke0 Tran et al. (1998) Anesthesiology 89:489.",
    sep = " "
  )
  vignette <- "Jeon_2016_rocuronium_cisatracurium"
  units <- list(
    time = "(none -- static effect-site-concentration response surface; no time evolution)",
    dosing = "(none -- effect-site concentrations are supplied as covariates, not dosed)",
    concentration = "T1% first-twitch percent on the x100 scale (unitless) observation; driving effect-site concentrations in ng/mL"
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
        "biophase concentration, never an assay measurement: for this (T1%)",
        "endpoint it is computed from the Fernandez-Candil 2008 rocuronium PK",
        "model and its effect-compartment ke0. Range studied: single rocuronium",
        "doses 0.4-0.8 mg/kg and combinations (Jeon 2016 Fig. 1)."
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
        "Tran 1998 cisatracurium PK model with ke0 = 0.054/min for the T1%",
        "endpoint. Range studied: single cisatracurium doses 0.1-0.2 mg/kg and",
        "combinations (Jeon 2016 Fig. 1)."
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
      "NONMEM 7.2 typical values of Table 2 (Greco model, T1% column); no",
      "between-subject or residual variability was reported."
    )
  )

  paper_specific_compartments <- c("t1pct")

  ini({
    # Greco response surface for T1%, Jeon 2016 Table 2 (Greco, T1% column).
    lec50_rocuronium <- log(1180)
    label("Rocuronium effect-site concentration for 50% of maximal effect, Ce50,r (ng/mL)") # Table 2 Greco T1%: Ce50,r = 1180 ng/mL (RSE 4.5%)
    lec50_cisatracurium <- log(464)
    label("Cisatracurium effect-site concentration for 50% of maximal effect, Ce50,c (ng/mL)") # Table 2 Greco T1%: Ce50,c = 464 ng/mL (RSE 5.3%)
    le0 <- log(95.6)
    label("Baseline T1% with no drug, E0 on the x100 percent scale (unitless)") # Table 2 Greco T1%: E0 = 95.6 (RSE 1.4%)
    greco_int <- 1.12
    label("Greco interaction coefficient alpha; > 0 denotes synergy (unitless)") # Table 2 Greco T1%: alpha = 1.12 (RSE 32.1%), 95% CI (0.41, 1.83)
    hill <- 5.36
    label("Steepness gamma of the concentration-effect relationship (unitless)") # Table 2 Greco T1%: gamma = 5.36 (RSE 8.3%)
    emax <- fixed(0)
    label("Maximal combined drug effect Emax (unitless)") # Table 2 Greco: Emax fixed = 0

    # Residual error: Jeon 2016 fitted the typical response surface by naive
    # pooling and reports no residual-error structure; held at 0 (see Errata).
    addSd_t1pct <- fixed(0)
    label("Additive residual SD on T1%; not reported in source (unitless)") # Jeon 2016: no residual-error model reported
  })

  model({
    ce50_rocuronium <- exp(lec50_rocuronium)
    ce50_cisatracurium <- exp(lec50_cisatracurium)
    e0 <- exp(le0)

    # Normalised effect-site concentrations (Jeon 2016 eqs 2, 4).
    u_rocuronium <- CONC_ROCURONIUM_EFFECTSITE_NGML / ce50_rocuronium
    u_cisatracurium <- CONC_CISATRACURIUM_EFFECTSITE_NGML / ce50_cisatracurium

    # Greco normalised combined concentration (Jeon 2016 eq 2).
    ncc <- u_rocuronium + u_cisatracurium +
      greco_int * u_rocuronium * u_cisatracurium

    # Inhibitory full sigmoid Emax with Emax fixed to 0 (Jeon 2016 eq 3):
    # t1pct = e0 + (0 - e0) * NCC^gamma / (1 + NCC^gamma) = e0 / (1 + NCC^gamma).
    t1pct <- e0 + (emax - e0) * ncc^hill / (1 + ncc^hill)
    t1pct ~ add(addSd_t1pct)
  })
}
