Italia_2026_lu177psma617_qsp <- function() {
  description <- paste(
    "QSP. Mechanistic coupled pharmacokinetic-pharmacodynamic model of",
    "[177Lu]Lu-PSMA-617 radiopharmaceutical therapy (RPT) for metastatic",
    "castration-resistant prostate cancer (mCRPC), extending Zaid et al.",
    "2021. Three tumor-mass states carry proliferating (tumorProlif),",
    "sublethally damaged (tumorSublethal) and lethally damaged (tumorLethal)",
    "cell mass (g); total tumor mass is their sum and a lethal threshold of",
    "1000 g defines the overall-survival endpoint. Proliferating cells grow",
    "exponentially at kg and are driven into sublethal and lethal damage at",
    "activity-dependent linear-quadratic rates (kp = 2*p*Dtumor,",
    "kalpha = alpha*Dtumor, kpp = (p+alpha)*eps*Dtumor, p = sqrt(beta/eps));",
    "sublethal cells repair back to proliferating at muTumor or progress to",
    "lethal, and lethal cells clear at kc. Six activity states hold the",
    "[177Lu]Lu radioactivity (MBq) of tumor, kidneys, parotid glands,",
    "lacrimal glands, red marrow and the remaining body, each clearing",
    "mono-exponentially at the physical decay constant plus an organ-specific",
    "biological clearance rate. Each intravenous activity injection is an",
    "instantaneous bolus partitioned across the compartments by SUVmean-",
    "weighted mass fractions that depend on the live tumor mass (nonlinear",
    "feedback); this is encoded as a state-dependent bioavailability on a",
    "shared per-injection activity dose. Absorbed-dose accumulators integrate",
    "the tumor dose rate (Dtumor = Ee*MT^-0.99*actTumor) and the organ dose",
    "rates (S-value Ee/Morgan times organ activity, plus a whole-body gamma",
    "self-dose term for red marrow). Deterministic (no IIV, no residual",
    "error): population heterogeneity is generated in the validation vignette",
    "by uniform sampling of the Table 2 parameter ranges; the values here are",
    "the representative median virtual patient (midpoint of each Table 2",
    "range). Time in hours, activity in MBq, mass in g, absorbed dose in Gy."
  )
  reference <- paste(
    "Italia M, Bordel-Vozmediano S, Garcia Otero J, Calvo GF,",
    "Perez-Garcia VM. Radiopharmaceutical therapy for metastatic prostate",
    "cancer: Insights from mechanistic modeling and in silico trials.",
    "PLoS Comput Biol. 2026;22. doi:10.1371/journal.pcbi.1013847",
    sep = " "
  )
  vignette <- "Italia_2026_lu177psma617_qsp"

  paper_specific_compartments <- c(
    "tumorProlif",
    "tumorSublethal",
    "tumorLethal",
    "actTumor",
    "actKidney",
    "actParotid",
    "actLacrimal",
    "actMarrow",
    "actRestBody",
    "adTumor",
    "adKidney",
    "adParotid",
    "adLacrimal",
    "adMarrow"
  )
  paper_specific_parameters <- c(
    "bcr_kidney",
    "bcr_lacrimal",
    "bcr_marrow",
    "bcr_parotid",
    "bcr_rest_body",
    "bcr_tumor",
    "eelu177",
    "prob_lesion_interaction",
    "k_removal_tumor_lethal",
    "mass_kidney",
    "m_lacrimal",
    "m_marrow",
    "m_parotid",
    "m_whole_body",
    "krepair_tumor",
    "sgamma_wb",
    "suv_kidney",
    "suv_lacrimal",
    "suv_marrow",
    "suv_parotid",
    "suv_tumor",
    "suv_whole_body"
  )

  # Six activity states receive the injected [177Lu]Lu-PSMA-617 activity; the
  # per-injection activity is given as the same bolus amount to all six and
  # split by the state-dependent bioavailability f(actX) computed in model()
  # (Eqs. 4 and 6).
  dosing <- c(
    "actTumor",
    "actKidney",
    "actParotid",
    "actLacrimal",
    "actMarrow",
    "actRestBody"
  )

  units <- list(time = "h", dosing = "MBq", concentration = "g")

  # Each ODE state and its amount units (Issue #482). tumor* states hold cell
  # mass (g); act* states hold [177Lu]Lu radioactivity (MBq); ad* states hold
  # the cumulative absorbed dose (Gy). verified = TRUE where the paper names
  # the state explicitly (Fig 1, Eqs. 5, Table 4).
  compartmentData <- list(
    tumorProlif = list(analyte = "proliferating tumor cell mass", units = "g", specimen = "tumor", verified = TRUE),
    tumorSublethal = list(
      analyte = "sublethally damaged tumor cell mass",
      units = "g",
      specimen = "tumor",
      verified = TRUE
    ),
    tumorLethal = list(analyte = "lethally damaged tumor cell mass", units = "g", specimen = "tumor", verified = TRUE),
    actTumor = list(analyte = "[177Lu]Lu-PSMA-617 radioactivity", units = "MBq", specimen = "tumor", verified = TRUE),
    actKidney = list(analyte = "[177Lu]Lu-PSMA-617 radioactivity", units = "MBq", specimen = "tissue", verified = TRUE),
    actParotid = list(
      analyte = "[177Lu]Lu-PSMA-617 radioactivity",
      units = "MBq",
      specimen = "tissue",
      verified = TRUE
    ),
    actLacrimal = list(
      analyte = "[177Lu]Lu-PSMA-617 radioactivity",
      units = "MBq",
      specimen = "tissue",
      verified = TRUE
    ),
    actMarrow = list(analyte = "[177Lu]Lu-PSMA-617 radioactivity", units = "MBq", specimen = "tissue", verified = TRUE),
    actRestBody = list(
      analyte = "[177Lu]Lu-PSMA-617 radioactivity",
      units = "MBq",
      specimen = "tissue",
      verified = TRUE
    ),
    adTumor = list(analyte = "cumulative absorbed dose", units = "Gy", specimen = "tumor", verified = TRUE),
    adKidney = list(analyte = "cumulative absorbed dose", units = "Gy", specimen = "tissue", verified = TRUE),
    adParotid = list(analyte = "cumulative absorbed dose", units = "Gy", specimen = "tissue", verified = TRUE),
    adLacrimal = list(analyte = "cumulative absorbed dose", units = "Gy", specimen = "tissue", verified = TRUE),
    adMarrow = list(analyte = "cumulative absorbed dose", units = "Gy", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = "Metastatic castration-resistant prostate cancer (mCRPC), PSMA-avid",
    dose_range = paste(
      "Intravenous [177Lu]Lu-PSMA-617. Standard of care is 6 cycles of",
      "7.4 GBq (7400 MBq) every 6 weeks (44.4 GBq total); the paper also",
      "simulates fractionation (1-16 injections) and cycle lengths",
      "(0.125-16 weeks) at fixed 44.4 GBq total, and reproduces the Violet",
      "(4 x 7.8 GBq q6w), Scarpa (2-3 x ~6 GBq), TheraP (up to 6 cycles,",
      "8.5 GBq de-escalating to 6.0 GBq q6w) and LuPSMA (4 x ~6 GBq q6w)",
      "trial protocols.",
      sep = " "
    ),
    notes = paste(
      "Mechanistic in silico model, not fitted to an individual cohort.",
      "Parameters were taken from the literature as ranges (Table 2,",
      "stochastic), fixed constants (Table 3) or analytical formulae",
      "(Table 4). The values in this file are the representative median",
      "virtual patient (midpoint of each Table 2 range), used in the paper",
      "for the individual-level dynamics of Section 3.2. Virtual patient",
      "cohorts are generated by independent uniform sampling of the Table 2",
      "ranges; the authors found N = 500 virtual patients gave stable",
      "population-level survival estimates. The source MATLAB code is",
      "deposited at github.com/matteo-italia94/",
      "radiopharmaecutical-therapy-for-metastatic-prostate-cancer."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Representative median virtual patient: midpoint of each Table 2 range
    # (Section 3.2). Everything is fixed() -- this is a deterministic
    # mechanistic model with no estimated parameters, no IIV and no residual
    # error. Stochastic parameters are varied only in the validation vignette.
    # ------------------------------------------------------------------

    # Initial proliferating tumor mass; sets tumorProlif(0). Table 2 MT(0)
    # range (0, 100) g -> midpoint 50.
    rbase_tumor_mass <- fixed(50)
    label("Initial tumor mass MT(0) (g)") # Table 2, range (0,100), midpoint

    # Organ masses (g), Table 2 midpoints.
    mass_kidney <- fixed(367)
    label("Kidney mass MK (g)") # Table 2, range (231,503), midpoint
    m_parotid <- fixed(45)
    label("Parotid gland mass MPG (g)") # Table 2, range (30,60), midpoint
    m_lacrimal <- fixed(1.28)
    label("Lacrimal gland mass MLG (g)") # Table 2, range (1,1.56), midpoint
    m_marrow <- fixed(2175)
    label("Red marrow mass MRM (g)") # Table 2, range (1413,2937), midpoint
    m_whole_body <- fixed(80000)
    label("Whole-body mass MWB (g)") # Table 2, range (6e4,1e5), midpoint

    # Linear-quadratic radiosensitivity, Table 2 midpoints.
    radiosensitivity_linear <- fixed(0.08)
    label("Linear LQ coefficient alpha (1/Gy)") # Table 2, range (0.01,0.15), midpoint
    radiosensitivity_quadratic <- fixed(0.0305)
    label("Quadratic LQ coefficient beta (1/Gy^2)") # Table 2, range (0.003,0.058), midpoint
    prob_lesion_interaction <- fixed(0.5)
    label("Sublethal-lesion interaction probability epsilon (unitless)") # Table 2, range (0,1), midpoint

    # Tumor-cell turnover rates (1/h), Table 2 midpoints.
    k_removal_tumor_lethal <- fixed(0.00055)
    label("Lethally damaged tumor-cell clearance rate kc (1/h)") # Table 2, range (1e-4,1e-3), midpoint
    kgrow <- fixed(0.001)
    label("Tumor growth rate kg (1/h)") # Table 2, range (1e-4,1.9e-3), midpoint

    # Biological clearance rates of activity (1/h), Table 2 midpoints (except
    # lacrimal, a Table 3 fixed constant).
    bcr_tumor <- fixed(0.0225)
    label("Biological clearance rate, tumor lambda_r,T (1/h)") # Table 2, range (1e-5,0.045), midpoint
    bcr_kidney <- fixed(0.018)
    label("Biological clearance rate, kidneys lambda_r,K (1/h)") # Table 2, range (0.004,0.032), midpoint
    bcr_parotid <- fixed(0.021)
    label("Biological clearance rate, parotid lambda_r,PG (1/h)") # Table 2, range (0.0117,0.0303), midpoint
    bcr_lacrimal <- fixed(0.0204)
    label("Biological clearance rate, lacrimal lambda_r,LG (1/h)") # Table 3 fixed constant
    bcr_marrow <- fixed(0.0415)
    label("Biological clearance rate, red marrow lambda_r,RM (1/h)") # Table 2, range (0.006,0.077), midpoint
    bcr_rest_body <- fixed(0.0159)
    label("Biological clearance rate, remaining body lambda_r,RB (1/h)") # Table 2, range (0.0032,0.0286), midpoint

    # Mean standardized uptake values (dimensionless), Table 2 midpoints
    # (and the Table 3 fixed whole-body value).
    suv_tumor <- fixed(41.5)
    label("Mean SUV, tumor (unitless)") # Table 2, range (3,80), midpoint
    suv_parotid <- fixed(10.5)
    label("Mean SUV, parotid gland (unitless)") # Table 2, range (5,16), midpoint
    suv_lacrimal <- fixed(6.6)
    label("Mean SUV, lacrimal gland (unitless)") # Table 2, range (4.8,8.4), midpoint
    suv_kidney <- fixed(17)
    label("Mean SUV, kidneys (unitless)") # Table 2, range (4,30), midpoint
    suv_marrow <- fixed(0.8)
    label("Mean SUV, red marrow (unitless)") # Table 2, range (0.3,1.3), midpoint
    suv_whole_body <- fixed(1)
    label("Mean SUV, whole body (unitless)") # Table 3 fixed constant

    # Fixed physical / radiobiological constants (Table 3).
    eelu177 <- fixed(0.0849)
    label("Energy emitted per beta decay of 177Lu, Ee (mJ/MBq/h)") # Table 3
    kdecay_physical <- fixed(0.0044)
    label("Physical decay constant of 177Lu lambda_phy (1/h)") # Table 3
    krepair_tumor <- fixed(0.365)
    label("Sublethal-damage repair rate in tumor muT (1/h)") # Table 3
    sgamma_wb <- fixed(1.85e-6)
    label("Whole-body gamma self-dose S-value S_gamma,WB (Gy*kg^0.667/MBq/h)") # Table 3
  })

  model({
    # Yield of sublethal lesions per unit absorbed dose. The as-run code and
    # the S1 File spreadsheet both define p = sqrt(beta/eps); printed Table 4
    # gives 'beta/eps', a typo (see vignette Errata).
    p <- sqrt(radiosensitivity_quadratic / prob_lesion_interaction)

    # Remaining-body mass and its SUV, derived once from the whole-body
    # balance using the initial tumor mass (Eqs. 2-3; matches the deposited
    # code, which fixes both per patient from MT(0)).
    mRestBody <- m_whole_body - m_marrow - mass_kidney - m_parotid - m_lacrimal - rbase_tumor_mass
    suvRestBody <- (suv_whole_body * m_whole_body -
      (suv_tumor * rbase_tumor_mass + suv_kidney * mass_kidney + suv_parotid * m_parotid +
        suv_lacrimal * m_lacrimal + suv_marrow * m_marrow)) / mRestBody

    # Live total tumor mass (Eq. 5d) and SUVmean-weighted injection fractions
    # (Eq. 4); the tumor term uses the live mass, giving the nonlinear uptake
    # feedback. Applied as state-dependent bioavailability on the shared
    # per-injection activity (Eq. 6).
    MT <- tumorProlif + tumorSublethal + tumorLethal
    denomSUV <- suv_tumor * MT + suv_kidney * mass_kidney + suv_parotid * m_parotid +
      suv_lacrimal * m_lacrimal + suv_marrow * m_marrow + suvRestBody * mRestBody
    f(actTumor) <- suv_tumor * MT / denomSUV
    f(actKidney) <- suv_kidney * mass_kidney / denomSUV
    f(actParotid) <- suv_parotid * m_parotid / denomSUV
    f(actLacrimal) <- suv_lacrimal * m_lacrimal / denomSUV
    f(actMarrow) <- suv_marrow * m_marrow / denomSUV
    f(actRestBody) <- suvRestBody * mRestBody / denomSUV

    # Tumor absorbed dose rate (Table 4: Dtumor = ST*AT, ST = Ee*MT^-0.99) and
    # the activity-dependent linear-quadratic transition rates (Table 4).
    Dtumor <- eelu177 * MT^(-0.99) * actTumor
    kalpha <- radiosensitivity_linear * Dtumor
    kp <- 2 * p * Dtumor
    kpp <- (p + radiosensitivity_linear) * prob_lesion_interaction * Dtumor

    # Tumor-mass dynamics (Eqs. 5a-5c).
    d/dt(tumorProlif) <- kgrow * tumorProlif - (kp + kalpha) * tumorProlif +
      krepair_tumor * tumorSublethal
    d/dt(tumorSublethal) <- kp * tumorProlif - (krepair_tumor + kpp) * tumorSublethal
    d/dt(tumorLethal) <- kalpha * tumorProlif + kpp * tumorSublethal -
      k_removal_tumor_lethal * tumorLethal

    # Mono-exponential activity clearance (Eqs. 5e-5j): physical decay plus
    # organ-specific biological clearance.
    d/dt(actTumor) <- -(kdecay_physical + bcr_tumor) * actTumor
    d/dt(actKidney) <- -(kdecay_physical + bcr_kidney) * actKidney
    d/dt(actParotid) <- -(kdecay_physical + bcr_parotid) * actParotid
    d/dt(actLacrimal) <- -(kdecay_physical + bcr_lacrimal) * actLacrimal
    d/dt(actMarrow) <- -(kdecay_physical + bcr_marrow) * actMarrow
    d/dt(actRestBody) <- -(kdecay_physical + bcr_rest_body) * actRestBody

    # Cumulative absorbed dose (Table 4: DX = SX * cumulated activity,
    # SX = Ee/MX; red marrow adds the whole-body gamma self-dose term).
    d/dt(adTumor) <- Dtumor
    d/dt(adKidney) <- eelu177 / mass_kidney * actKidney
    d/dt(adParotid) <- eelu177 / m_parotid * actParotid
    d/dt(adLacrimal) <- eelu177 / m_lacrimal * actLacrimal
    d/dt(adMarrow) <- eelu177 / m_marrow * actMarrow +
      sgamma_wb / ((m_whole_body * 1e-3)^(2 / 3)) *
        (actTumor + actKidney + actParotid + actLacrimal + actMarrow + actRestBody)

    # Initial condition: before the first injection the tumor is entirely
    # proliferating, activities and doses are zero (Section 2.8).
    tumorProlif(0) <- rbase_tumor_mass

    # Primary readout: total tumor mass (g); a lethal threshold of 1000 g
    # defines overall survival. Absorbed doses adTumor/adKidney/... (Gy) are
    # returned as states for the toxicity (BED) analyses.
    tumorMass <- MT
  })
}
