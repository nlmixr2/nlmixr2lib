Kent_2014_famotidine <- function() {
  description <- paste(
    "One-compartment PK model with lagged first-order absorption and",
    "first-order elimination for famotidine after a single 40 mg oral dose",
    "of famotidine alone (Pepcid), linked to a direct-response sigmoid Emax",
    "model of intragastric pH (Kent 2014). The PK parameters were fitted by",
    "non-linear least squares in WinNonlin to the MEAN plasma",
    "concentration-time profile of a 30-subject bioequivalence study, so the",
    "model is typical-value only: no inter-individual variability and no",
    "residual error were estimated. Disposition is parameterised by the",
    "apparent volume V/F and the elimination rate constant ke, as the paper",
    "fitted them. The PD layer was fitted separately to plasma famotidine",
    "concentration versus intragastric pH data after a 0.1 mg/kg",
    "intravenous infusion published by Echizen 1988, and is shared with",
    "Kent_2014_famotidine_ibuprofen, the companion PK fit for the",
    "ibuprofen 800 mg / famotidine 26.6 mg fixed-dose combination. In the",
    "PD equation Emax is the maximal intragastric pH itself, not an",
    "increment above baseline: pH = E0 + (Emax - E0) * C^gamma /",
    "(C^gamma + EC50^gamma).",
    sep = " "
  )
  reference <- paste(
    "Kent JD, Holt RJ, Jung D, Tidmarsh GF, Grahn AY, Ball J, Peura DA.",
    "Pharmacodynamic evaluation of intragastric pH and implications for",
    "famotidine dosing in the prophylaxis of non-steroidal",
    "anti-inflammatory drug induced gastropathy - a proof of concept",
    "analysis. J Drug Assess. 2014;3(1):20-27.",
    "doi:10.3109/21556660.2014.895371.",
    "The pharmacodynamic sub-model was fitted to data from Echizen H, Shoda",
    "R, Umeda N, et al. Plasma famotidine concentration versus intragastric",
    "pH in patients with upper gastrointestinal bleeding and in healthy",
    "subjects. Clin Pharmacol Ther. 1988;44:690-698.",
    "doi:10.1038/clpt.1988.213.",
    sep = " "
  )
  vignette <- "Kent_2014_famotidine"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL"
  )

  compartmentData <- list(
    depot = list(analyte = "famotidine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "famotidine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 30L,
    n_studies = 1L,
    disease_state = "Healthy volunteers (PK); the PD data came from a patient with upper gastrointestinal bleeding (Echizen 1988)",
    dose_range = "Single oral 40 mg famotidine (Pepcid tablet)",
    notes = paste(
      "PK: the mean plasma famotidine concentration-time data of the",
      "famotidine 40 mg (Pepcid) reference arm of a bioequivalence study",
      "(Teva Pharmaceuticals, ANDA 75311; n = 30, Figure 3 caption) were",
      "fitted by non-linear least squares in WinNonlin 5.3. No demographics",
      "of that study are given. PD: the sigmoid Emax parameters were fitted",
      "to plasma famotidine concentration versus intragastric pH data after",
      "a 0.1 mg/kg intravenous infusion over 5 min reported by Echizen 1988;",
      "Figure 5 of Kent 2014 is titled 'Patient', i.e. the patient panel",
      "(upper gastrointestinal bleeding) of that paper. The cross-over",
      "intragastric pH study in the same article (13 healthy volunteers,",
      "9 male / 4 female, mean age 27.2 years, range 21-41 years; Uppsala,",
      "Sweden) was analysed descriptively and was NOT used to fit this model.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------
    # PK -- Kent 2014 Table 2, 'Famotidine' column (footnote a: 40 mg
    # famotidine p.o.). Results 'Steady-state PK/PD model': one-compartment
    # model with first-order absorption/elimination and a lag time, fitted
    # by non-linear least squares to the mean data. The paper fits ke and
    # V/F (not CL/F), so the canonical rate-constant form lkel + lvc is
    # kept. Cross-check: 2 * Dose / (V/F * ke) = 80 / (240 * 0.267) mg.h/L
    # = 1248 ng.h/mL, against the steady-state 24 h AUC of 1249 ng.h/mL
    # the Results report for 40 mg BID.
    # ------------------------------------------------------------------
    lka <- log(0.795); label("First-order absorption rate constant ka (1/h)") # Table 2, Famotidine: ka = 0.795 1/h
    ltlag <- log(0.344); label("Absorption lag time tlag (h)") # Table 2, Famotidine: tlag = 0.344 h
    lvc <- log(240); label("Apparent volume of distribution V/F (L)") # Table 2, Famotidine: V/F = 240 L
    lkel <- log(0.267); label("First-order elimination rate constant ke (1/h)") # Table 2, Famotidine: ke = 0.267 1/h

    # ------------------------------------------------------------------
    # PD -- Kent 2014 Table 3, from the fit to the Echizen 1988 IV-infusion
    # concentration-pH data. Methods equation (equation image):
    #   E = E0 + (Emax - E0) * C^gamma / (C^gamma + EC50^gamma)
    # 'Emax is the maximal intragastric pH', so it is a plateau LEVEL and
    # takes the canonical lrmax_gastric_ph, not lemax (an increment).
    # Cross-check: the Results thresholds 26.2, 27.7 and 29.1 ng/mL for
    # pH 3, 3.5 and 4 are reproduced only by this (Emax - E0) form.
    # ------------------------------------------------------------------
    le0 <- log(2.13); label("Baseline intragastric pH without famotidine E0 (unitless)") # Table 3: E0 = 2.13
    lrmax_gastric_ph <- log(7.11); label("Maximal intragastric pH under famotidine Emax (unitless)") # Table 3: Emax = 7.11
    lec50 <- log(30.60); label("Plasma famotidine concentration at half-maximal pH rise EC50 (ng/mL)") # Table 3: EC50 = 30.60 ng/mL
    lhill <- log(9.88); label("Sigmoidicity (Hill) exponent gamma (unitless)") # Table 3: gamma = 9.88

    # ------------------------------------------------------------------
    # Residual error -- none reported: both layers were fitted to mean
    # (PK) or single-profile (PD) data by least squares, and no error
    # model or variance is printed. Carried as fixed(0).
    # ------------------------------------------------------------------
    addSd <- fixed(0); label("Additive residual SD on famotidine Cc (ng/mL)") # not reported in Kent 2014
    addSd_gastric_ph <- fixed(0); label("Additive residual SD on intragastric pH (unitless)") # not reported in Kent 2014
  })

  model({
    # 1. PK parameters (typical values; the paper estimated no IIV).
    ka <- exp(lka)
    tlag <- exp(ltlag)
    vc <- exp(lvc)
    kel <- exp(lkel)

    # 2. One-compartment ODEs with lagged first-order absorption. The dose
    # enters the depot in full; bioavailability is absorbed into V/F.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    alag(depot) <- tlag

    # 3. Concentration: mg / L * 1000 = ng/mL, the units of EC50.
    Cc <- central / vc * 1000

    # 4. Direct-response sigmoid Emax on intragastric pH (Table 3 and the
    # Methods equation). max(Cc, 0) keeps the non-integer power defined if
    # integration noise takes Cc slightly negative.
    e0 <- exp(le0)
    rmax_gastric_ph <- exp(lrmax_gastric_ph)
    ec50 <- exp(lec50)
    hill <- exp(lhill)
    cc_pos <- max(Cc, 0)
    gastric_ph <- e0 + (rmax_gastric_ph - e0) * cc_pos^hill / (cc_pos^hill + ec50^hill)

    Cc ~ add(addSd)
    gastric_ph ~ add(addSd_gastric_ph)
  })
}
