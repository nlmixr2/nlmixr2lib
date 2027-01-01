Kovanda_2017b_isavuconazole <- function() {
  description <- paste(
    "Linked population pharmacokinetic-pharmacodynamic model of isavuconazole",
    "(dosed as the prodrug isavuconazonium sulfate, doses expressed as",
    "isavuconazole) and the serum galactomannan index in adults with invasive",
    "aspergillosis or other invasive mold disease from the phase 3 SECURE trial",
    "(Kovanda 2017, Clin Infect Dis). A one-compartment PK model with",
    "first-order oral absorption and i.v. infusion into the central compartment",
    "drives a galactomannan-index state that grows logistically to a carrying",
    "capacity and is suppressed by a sigmoid Emax function of the plasma",
    "isavuconazole concentration. Fitted non-parametrically in Pmetrics (78",
    "isavuconazole-treated patients); the Supplemental Table 2 means are encoded",
    "as lognormal medians and the tabulated SDs as independent lognormal",
    "marginal variances.",
    sep = " "
  )
  reference <- paste(
    "Kovanda LL, Kolamunnage-Dona R, Neely M, Maertens J, Lee M, Hope WW.",
    "Pharmacodynamics of Isavuconazole for Invasive Mold Disease: Role of",
    "Galactomannan for Real-Time Monitoring of Therapeutic Response. Clinical",
    "Infectious Diseases. 2017;64(11):1557-1563. doi:10.1093/cid/cix198.",
    "PMCID PMC5434340. Equations: Supplemental Methods, Eqs. 1-3; parameter",
    "values: Supplemental Table 2. Erratum: Clin Infect Dis.",
    "2017;65(8):1431-1433, doi:10.1093/cid/cix563 (a typesetting fault in",
    "parenthetical text; no model value is affected).",
    sep = " "
  )
  vignette <- "Kovanda_2017b_isavuconazole"
  dosing <- c("depot", "central")
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(
      analyte = "isavuconazole",
      units = "mg",
      specimen = "administration site",
      verified = TRUE,
      notes = "Supplemental Methods: compartment 1, 'theoretical absorptive compartment for oral administration' (Eq. 1). Intravenous doses go directly into central."
    ),
    central = list(
      analyte = "isavuconazole",
      units = "mg",
      specimen = "plasma",
      verified = TRUE,
      notes = "Supplemental Methods: compartment 2, receiving RATEIV(1) and the absorbed oral dose (Eq. 2). Plasma isavuconazole (BAL4815) measured by validated LC-MS/MS (Methods, 'Pharmacokinetics')."
    ),
    galactomannan = list(
      analyte = "galactomannan (Aspergillus cell-wall antigen)",
      units = "galactomannan index (optical-density index, unitless)",
      specimen = "serum",
      verified = TRUE,
      notes = "Supplemental Methods: X(3), Eq. 3. Platelia Aspergillus enzyme immunoassay (Bio-Rad), central laboratory (Methods, 'GM Measurements')."
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 78L,
    n_studies = 1L,
    age_range = "mean 52.4 years (SD 16.1), isavuconazole arm of the 158-patient galactomannan analysis set (Table 1)",
    weight_range = "mean 68.4 kg (SD 14.6), isavuconazole arm (Table 1)",
    sex_female_pct = 54.4,
    race_ethnicity = c(White = 84.8, Asian = 13.9, Other = 1.3),
    disease_state = paste(
      "Adults with proven or probable invasive mold disease (Aspergillus spp.",
      "or other filamentous fungi; modified intent-to-treat population) and a",
      "positive baseline serum galactomannan index (optical density >= 0.5)",
      "with at least one post-baseline (> day 7) value. In the isavuconazole",
      "arm 97% had a hematological malignancy, 34% an allogeneic HSCT and 78%",
      "baseline neutropenia; median baseline galactomannan index 0.8 (range",
      "0.1-6.2)."
    ),
    dose_range = paste(
      "Isavuconazonium sulfate 372 mg (200 mg isavuconazole) i.v. every 8 h on",
      "days 1-2, then 372 mg (200 mg isavuconazole) once daily i.v. or orally,",
      "for up to 84 days (mean duration 50.2 days)."
    ),
    regions = "Multinational (SECURE trial, NCT00412893)",
    notes = paste(
      "Of 79 isavuconazole-treated patients in the galactomannan analysis set,",
      "78 had plasma concentrations and formed the PK/PD subset; Table 1",
      "demographics are for the 79. Percentages are recomputed from the Table",
      "1 counts (43/79 female; 67/79 White, 11/79 Asian, 1/79 other) because",
      "the archived article text carries the typesetting fault described in the",
      "erratum. PK trough samples on days 7, 14, 42 and at end of therapy;",
      "full 24-h profiles in 8 patients. Fitting was stepwise in Pmetrics: PK",
      "first, then the PD with each patient's Bayesian posterior PK parameters",
      "fixed."
    )
  )

  ini({
    # --- Pharmacokinetics: Supplemental Table 2 (linked population PK-PD
    # model). Pmetrics NPAG reports the mean and SD of each parameter's
    # nonparametric marginal; the MEANS are the typical values (the same
    # group's sibling Pmetrics models, Hope_2019_fluconazole and
    # Le_2019_amphotericinB_deoxycholate, do the same). Table 2 labels the
    # clearance and volume 'Cl/F' and 'V/F', but the model has no
    # bioavailability parameter and i.v. doses enter the central compartment
    # with the same Cl and V (Eq. 2), so they act as CL and V for both routes.
    lka <- log(4.85)
    label("First-order absorption rate constant from the gut (1/h)") # Supplemental Table 2, 'Ka (h-1)' mean = 4.85 (SD 3.77)
    lcl <- log(2.08)
    label("Clearance from the central compartment (L/h)") # Supplemental Table 2, 'Cl/F (L/h)' mean = 2.08 (SD 0.93)
    lvc <- log(274.74)
    label("Volume of the central compartment (L)") # Supplemental Table 2, 'V/F (L)' mean = 274.74 (SD 233.35)

    # --- Pharmacodynamics of the serum galactomannan index (GMI):
    # Supplemental Table 2. Kpmax and Ksmax are printed in 'GMI/h' but
    # multiply the GMI state in Eq. 3, so they are first-order rate constants
    # (1/h).
    lkgrow <- log(0.01)
    label("Maximum first-order rate of galactomannan production Kpmax (1/h)") # Supplemental Table 2, 'Kpmax (GMI/h)' mean = 0.01 (SD 0.03)
    lpopmax <- log(5.24)
    label("Theoretical maximum galactomannan index, logistic carrying capacity popmax, in galactomannan-index units (unitless)") # Supplemental Table 2, 'Popmax (GMI)' mean = 5.24 (SD 2.34)
    lkkill <- log(0.01)
    label("Maximum first-order rate of galactomannan suppression Ksmax (1/h)") # Supplemental Table 2, 'Ksmax (GMI/h)' mean = 0.01 (SD 0.04)
    lec50 <- log(0.90)
    label("Plasma isavuconazole concentration giving half-maximal suppression EC50 (mg/L)") # Supplemental Table 2, 'EC50 (mg/L)' mean = 0.90 (SD 1.46)
    lhill <- log(14.80)
    label("Hill coefficient of the suppression function Hs (unitless)") # Supplemental Table 2, 'Hs' mean = 14.80 (SD 5.35)
    lrbase <- log(1.27)
    label("Galactomannan index before drug exposure, initial condition IC, in galactomannan-index units (unitless)") # Supplemental Table 2, 'IC (GMI)' mean = 1.27 (SD 1.55)

    # --- Inter-individual variability. Pmetrics NPAG estimates a discrete
    # joint distribution over support points; Kovanda 2017 reports only each
    # marginal's mean and SD, so each marginal is approximated by an
    # independent log-normal with the same coefficient of variation,
    # omega^2 = log(1 + (SD / mean)^2), carrying the mean as the log-normal
    # median. No correlations are published.
    etalka ~ 0.472641 # Supplemental Table 2, Ka: log(1 + (3.77/4.85)^2)
    etalcl ~ 0.182248 # Supplemental Table 2, Cl/F: log(1 + (0.93/2.08)^2)
    etalvc ~ 0.543134 # Supplemental Table 2, V/F: log(1 + (233.35/274.74)^2)
    etalkgrow ~ 2.302590 # Supplemental Table 2, Kpmax: log(1 + (0.03/0.01)^2)
    etalpopmax ~ 0.181838 # Supplemental Table 2, Popmax: log(1 + (2.34/5.24)^2)
    etalkkill ~ 2.833210 # Supplemental Table 2, Ksmax: log(1 + (0.04/0.01)^2)
    etalec50 ~ 1.289670 # Supplemental Table 2, EC50: log(1 + (1.46/0.90)^2)
    etalhill ~ 0.122813 # Supplemental Table 2, Hs: log(1 + (5.35/14.80)^2)
    etalrbase ~ 0.912103 # Supplemental Table 2, IC: log(1 + (1.55/1.27)^2)

    # --- Residual error. Pmetrics weights observations by an assay-error
    # polynomial and an extra error term; Kovanda 2017 publishes neither for
    # the PK nor for the galactomannan index, so both are fixed at zero.
    propSd <- fixed(0)
    label("Proportional residual SD for plasma isavuconazole; value not published (fraction)") # not reported in the article or supplement
    addSd_galactomannan <- fixed(0)
    label("Additive residual SD for the serum galactomannan index; value not published, in galactomannan-index units (unitless)") # not reported in the article or supplement
  })

  model({
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    kel <- cl / vc

    kgrow <- exp(lkgrow + etalkgrow)
    popmax <- exp(lpopmax + etalpopmax)
    kkill <- exp(lkkill + etalkkill)
    ec50 <- exp(lec50 + etalec50)
    hill <- exp(lhill + etalhill)
    rbase <- exp(lrbase + etalrbase)

    # Eqs. 1-2: oral doses into depot, i.v. infusion RATEIV(1) into central.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    Cc <- central / vc

    # Eq. 3: logistic galactomannan production capped at popmax, minus a
    # sigmoid Emax suppression driven by the plasma concentration X(2)/V.
    # max(Cc, 0) keeps the non-integer Hill power defined if integration
    # noise takes the concentration slightly below zero.
    cc_pos <- max(Cc, 0)
    supp <- cc_pos^hill / (ec50^hill + cc_pos^hill)
    d/dt(galactomannan) <- kgrow * (1 - galactomannan / popmax) * galactomannan -
      kkill * supp * galactomannan
    galactomannan(0) <- rbase

    Cc ~ prop(propSd)
    galactomannan ~ add(addSd_galactomannan)
  })
}
