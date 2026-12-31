Huth_2022_remibrutinib <- function() {
  description <- paste(
    "Two-compartment oral population pharmacokinetic reduction of the",
    "Simcyp (V18) minimal-PBPK model for the covalent Bruton's tyrosine",
    "kinase inhibitor remibrutinib in healthy adults, carrying the",
    "CYP3A4 perpetrator drug-drug-interaction layer (Huth 2022).",
    "The Simcyp distribution model is a minimal PBPK with a single",
    "adjusting compartment, so every disposition input is printed in",
    "Supplementary Table S5: ka 0.803 1/h, f_a 0.897, the SAC rate",
    "constants kin 0.70 and kout 0.37 1/h, Vsac 0.49 L/kg and the",
    "observed intravenous blood clearance of 70.1 L/h, split into a",
    "39.5 L/h additional systemic clearance, a 1.224 L/h renal clearance",
    "and a hepatic CYP3A4-dominated remainder. Gut and hepatic first-pass",
    "availabilities are the model's own printed values (Table 2: Fg",
    "0.554, Fh 0.623). With these inputs and nothing fitted, the",
    "reduction reproduces the paper's own predicted 100 mg once-daily",
    "steady-state AUCtau (441.6 vs 432 ng*h/mL) and Cmax (201.6 vs 188",
    "ng/mL), and the predicted 20 mg intravenous AUC (285.4 vs 286).",
    "Each coadministered CYP3A4 perpetrator enters as one relative",
    "CYP3A4 activity, back-solved from that arm's single printed",
    "steady-state AUC ratio and applied to gut-wall and hepatic CYP3A4",
    "together; the five held-out steady-state Cmax ratios are",
    "reproduced within 5.3 pct and the held-out rifampicin intravenous",
    "AUC ratio within 1.1 pct.",
    "Scope: the model represents the target-saturated state reached",
    "after the first dose. The Simcyp model also carries a",
    "target-mediated disposition surrogate (a CYP2J2 clearance",
    "auto-inactivated by remibrutinib) whose in-vivo scaling is a",
    "platform database output, so it is not encoded; first single doses",
    "are therefore over-predicted (100 mg single dose: AUCinf +34 pct and",
    "Cmax +48 pct against the paper's predictions with TMDD).",
    "Concentrations are whole-blood. This is a typical-value simulation",
    "model: no inter-individual variance components and no residual",
    "error are published, so there are no etas and propSd is fixed at",
    "zero.",
    sep = " "
  )
  reference <- paste(
    "Huth F, Schiller H, Jin Y, Poller B, Schuhler C, Weis W, Woessner R,",
    "Drollmann A, End P. (2022). Novel Bruton's Tyrosine Kinase inhibitor",
    "remibrutinib: Drug-drug interaction potential as a victim of CYP3A4",
    "inhibitors based on clinical data and PBPK modeling. Clin Transl Sci",
    "15(1):118-129. doi:10.1111/cts.13126.",
    sep = " "
  )
  vignette <- "Huth_2022_remibrutinib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(
      analyte = "remibrutinib",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "remibrutinib",
      units = "mg",
      specimen = "whole blood",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "remibrutinib",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    CONMED_KETOCONAZOLE = list(
      description = "Concomitant ketoconazole (strong CYP3A4 inhibitor)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = no CYP3A4 modulator coadministered",
      notes = paste(
        "Huth 2022 Table 3 / Table S1: ketoconazole 200 mg twice daily",
        "on days 1-8, simulated only (Simcyp library compound file).",
        "Only the CYP3A4 component is represented; the paper attributes",
        "no P-gp component to the interaction because intestinal P-gp",
        "efflux of remibrutinib is saturated at clinical doses."
      ),
      source_name = "ketoconazole"
    ),
    CONMED_RTV = list(
      description = "Concomitant ritonavir (strong CYP3A4 inhibitor)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = no CYP3A4 modulator coadministered",
      notes = paste(
        "Huth 2022 Table 3: ritonavir 100 mg twice daily, the clinical",
        "DDI study design (NCT03918980) reproduced in Simcyp. The",
        "relative CYP3A4 activity is calibrated on the predicted",
        "intravenous remibrutinib AUC ratio (1.51), the arm in the",
        "target-saturated state."
      ),
      source_name = "ritonavir"
    ),
    CONMED_ERYTHROMYCIN = list(
      description = "Concomitant erythromycin (moderate CYP3A4 inhibitor)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = no CYP3A4 modulator coadministered",
      notes = "Huth 2022 Table 3 / Table S1: erythromycin 500 mg twice daily on days 1-7, simulated only.",
      source_name = "erythromycin"
    ),
    CONMED_FLUVOXAMINE = list(
      description = "Concomitant fluvoxamine (weak CYP3A4 inhibitor)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = no CYP3A4 modulator coadministered",
      notes = paste(
        "Huth 2022 Table 3 / Table S1: fluvoxamine 50 mg once daily on",
        "days 1-7, simulated only (the Methods text says 100 mg once",
        "daily; Table 3 and Table S1 both say 50 mg). Only the CYP3A4",
        "component is represented: remibrutinib's CYP2C9 contribution is",
        "nil (Table S2), so fluvoxamine's CYP2C9 inhibition is inert here."
      ),
      source_name = "fluvoxamine"
    ),
    CONMED_RIFAMPICIN = list(
      description = "Concomitant rifampicin (strong CYP3A4 inducer)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = no CYP3A4 modulator coadministered",
      notes = "Huth 2022 Table 3 / Table S1: rifampicin 600 mg once daily on days 1-14, simulated only.",
      source_name = "rifampicin"
    ),
    CONMED_EFV = list(
      description = "Concomitant efavirenz (moderate CYP3A4 inducer)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = no CYP3A4 modulator coadministered",
      notes = paste(
        "Huth 2022 Table 3 / Table S1: efavirenz 600 mg once daily on",
        "days 1-14, simulated only. The reference category is 'no",
        "efavirenz', not the alternative-antiretroviral reference used",
        "by the antiretroviral popPK models that share this column."
      ),
      source_name = "efavirenz"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = paste(
        "Body weight. Huth 2022 Table S5 expresses Vsac and Vss in L/kg,",
        "so the Simcyp model scales distribution volume with each",
        "virtual subject's weight. This reduction fixes the 77.8 kg mean",
        "weight of the clinical DDI study (Table S3), the weight the",
        "paper itself uses to convert the observed Vss of 63.1 L to",
        "0.81 L/kg (Table 2 footnote f). Clearance is not",
        "weight-scaled in the source."
      ),
      units = "kg",
      type = "continuous",
      notes = "Simcyp Sim-Healthy Volunteers population; weight scaling of volumes not reproduced."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 17L,
    n_studies = 1L,
    age_range = "23-54 years (clinical DDI study, Table S3); Simcyp virtual population 20-50 years",
    age_median = "36 years (clinical DDI study)",
    weight_range = "60.9-91.4 kg (clinical DDI study)",
    weight_median = "76.9 kg (mean 77.8 kg, clinical DDI study)",
    sex_female_pct = 11.8,
    race_ethnicity = c(
      "Black or African American" = 58.8,
      White = 35.3,
      "Native Hawaiian or Pacific Islander" = 5.9
    ),
    disease_state = "Healthy adult participants.",
    dose_range = paste(
      "Clinical DDI study: 50 mg and 20 mg oral remibrutinib with a",
      "100 ug intravenous stable-isotope-labelled microtracer. Simulated",
      "DDI arms: 100 mg oral single dose or once daily, 20 mg oral and",
      "intravenous in the ritonavir design, 100 mg intravenous with",
      "rifampicin. The Simcyp model was developed against single and",
      "multiple ascending doses of 1.5-600 mg (Table S6)."
    ),
    regions = "Simcyp Sim-Healthy Volunteers (Caucasian) virtual population, 10 trials x 10 subjects, 50 pct female, fasted.",
    studies = paste(
      "NCT03918980, a single-centre, open-label, three-period,",
      "single-sequence crossover study of remibrutinib alone, with",
      "grapefruit juice and with ritonavir, each oral dose followed 2 h",
      "later by an intravenous microtracer (n = 17). Single and multiple",
      "ascending dose data (Table S6) informed the absorption, renal",
      "clearance and TMDD layers."
    ),
    notes = paste(
      "n_subjects counts the clinical DDI study whose intravenous",
      "clearance and Vss anchor the model. This is a PBPK analysis, not",
      "a population-PK fit: there is no pooled analysis dataset and no",
      "estimated variance component. The 30 pct CVs in Table S5 (ka,",
      "Vss, Q(gut), lag time) are Simcyp virtual-population inputs and",
      "are not encoded as omegas. Observed clinical first-pass",
      "quantities (Table 2): F 0.338, Fg 0.789, Fh 0.493, Fa 0.869,",
      "fm CYP3A4 0.40; the model's own values (Fg 0.554, Fh 0.623,",
      "Fa 0.889, F 0.306, fm CYP3A4 0.43) are the ones encoded.",
      "Grapefruit juice (clinical period 2, observed oral AUC0-24h ratio",
      "1.29) was used only to compute the clinical Fg; the Simcyp model",
      "was never run with grapefruit juice, so no grapefruit arm is",
      "encoded."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Every parameter is fixed: this is a typical-value simulation model
    # reduced from the Simcyp minimal-PBPK compound layer. Sources:
    #   Table S5 = Huth 2022 Supplementary Table S5 (remibrutinib PBPK
    #              input parameters)
    #   Table 2  = Huth 2022 main-text Table 2 (observed and simulated
    #              remibrutinib parameters)
    #   Table 3  = Huth 2022 main-text Table 3 (predicted DDI Cmax / AUC)
    # Concentrations are whole-blood throughout; Table S5 B:P is 0.955,
    # and the observed CL and Vss that anchor the model are blood values.
    # ------------------------------------------------------------------

    # -- Absorption ----------------------------------------------------
    lka <- fixed(log(0.803))
    label("First-order absorption rate constant ka (1/h)")
    # Table S5 row 'k a' = 0.803 1/h, predicted by Simcyp from the Caco-2
    # passive permeability (main text: 0.8 1/h, matched to Tmax).

    fa <- fixed(0.897)
    label("Fraction of the oral dose absorbed (unitless)")
    # Table S5 row 'f a' = 0.897, predicted from the Caco-2 passive Papp.

    egut <- fixed(0.446)
    label("Baseline gut-wall extraction ratio (unitless)")
    # 1 - 0.554, where 0.554 is the simulated mean Fg in Table 2 (column
    # 'Simulated mean value', row 'Fg (%)' = 55.4). Gut-wall first pass
    # is entirely CYP3A4: main text Methods, 'only the oxidative
    # metabolism, which is almost exclusively driven by CYP3A4,
    # contributes to first-pass metabolism'.

    eh <- fixed(0.377)
    label("Baseline hepatic extraction ratio (unitless)")
    # 1 - 0.623, where 0.623 is the simulated mean Fh in Table 2 (row
    # 'Fh (%)' = 62.3). Together with the hepatic clearance below this
    # implies a hepatic blood flow of 29.376 / 0.377 = 77.9 L/h; the
    # Discussion quotes 87 L/h as a literature value.

    # -- Distribution (minimal PBPK with a single adjusting compartment) --
    lvc <- fixed(log(20.1502))
    label("Systemic (central) volume of distribution Vc (L)")
    # Derived: Vsac * kout / kin * BW = 0.49 L/kg * 0.37 / 0.70 * 77.8 kg
    # = 20.150 L. In the Simcyp SAC parameterisation kin = Q / Vsys and
    # kout = Q / Vsac, so Vsys = Vsac * kout / kin. Vsac 0.49 L/kg, kin
    # 0.70 1/h and kout 0.37 1/h are Table S5 rows 'V sac', 'k in',
    # 'k out'; 77.8 kg is the mean weight of the clinical DDI study
    # (Table S3), the weight Table 2 footnote f uses for Vss.

    lk12 <- fixed(log(0.70))
    label("Central-to-SAC transfer rate constant k12 (1/h)")
    # Table S5 row 'k in' (Rate into SAC) = 0.7 1/h.

    lk21 <- fixed(log(0.37))
    label("SAC-to-central transfer rate constant k21 (1/h)")
    # Table S5 row 'k out' (Rate out of SAC) = 0.37 1/h.

    # -- Elimination -----------------------------------------------------
    lcl <- fixed(log(70.1))
    label("Total systemic blood clearance CL without a perpetrator (L/h)")
    # Table S5 row 'CL iv' = 70.1 L/h (clinical DDI study data); equals
    # the observed mean CL in Table 2 (70.1 +/- 12.8 L/h).

    lcl_hepatic_cyp3a4 <- fixed(log(28.72973))
    label("Hepatic CYP3A4-mediated clearance arm (L/h)")
    # 0.978 * (70.1 - 39.5 - 1.224) = 0.978 * 29.376 L/h. 39.5 L/h is
    # Table S5 row 'Additional CL' (additional systemic clearance) and
    # 1.224 L/h is row 'CL r' (renal clearance); neither is CYP3A4-
    # mediated nor subject to hepatic first pass. The remaining hepatic
    # clearance 29.376 L/h (fm 0.419 of total, against the observed 0.40
    # and simulated 0.43 in Table 2) is 97.8 pct CYP3A4 per Table S2
    # (f m,CYP row CYP3A4).

    fm_cyp3a4 <- fixed(0.978)
    label("Fraction of hepatic oxidative clearance mediated by CYP3A4 (unitless)")
    # Table S2 row CYP3A4, column 'f m,CYP' = 97.8 pct; the remaining
    # 2.2 pct is CYP2C19 + CYP3A5 + CYP2B6 and is untouched by the
    # perpetrators here.

    # -- Perpetrator relative CYP3A4 activity -----------------------------
    # Each coefficient is the log of the relative CYP3A4 activity for that
    # perpetrator. It is back-solved from ONE printed predicted AUC ratio
    # per arm and applied to the gut-wall CYP3A4, hepatic CYP3A4 and
    # (through the hepatic arm) systemic clearance together. The arms
    # used are the once-daily steady-state rows of Table 3, which share
    # the target-saturated state of this reduction; for ritonavir, which
    # has no once-daily row, the intravenous AUC ratio 1.51 is used.
    # Held out (not used to solve): every Cmax ratio, the single-dose
    # ratios, the ritonavir oral AUC ratio 4.27 and the rifampicin
    # intravenous AUC ratio 0.72. The activities ladder monotonically
    # with the potency classes the paper assigns:
    #   ketoconazole 0.059 < ritonavir 0.111 (strong) < erythromycin 0.342
    #   (moderate) < fluvoxamine 0.889 (weak) < 1 < efavirenz 2.253
    #   (moderate inducer) < rifampicin 4.802 (strong inducer).
    cov_conmed_ketoconazole_cyp3a4 <- fixed(log(0.05948467))
    label("log relative CYP3A4 activity with ketoconazole (unitless)")
    # Back-solved from Table 3 'Ketoconazole, 200 mg b.i.d.', 100 mg q.d.
    # p.o. AUC ratio 4.17.
    cov_conmed_rtv_cyp3a4 <- fixed(log(0.1108602))
    label("log relative CYP3A4 activity with ritonavir (unitless)")
    # Back-solved from Table 3 'Ritonavir, 100 mg b.i.d.', 20 mg s.d. i.v.
    # AUC ratio 1.51.
    cov_conmed_erythromycin_cyp3a4 <- fixed(log(0.3423519))
    label("log relative CYP3A4 activity with erythromycin (unitless)")
    # Back-solved from Table 3 'Erythromycin, 500 mg b.i.d.', 100 mg q.d.
    # p.o. AUC ratio 2.40.
    cov_conmed_fluvoxamine_cyp3a4 <- fixed(log(0.8892981))
    label("log relative CYP3A4 activity with fluvoxamine (unitless)")
    # Back-solved from Table 3 'Fluvoxamine, 50 mg q.d.', 100 mg q.d. p.o.
    # AUC ratio 1.13.
    cov_conmed_rifampicin_cyp3a4 <- fixed(log(4.801831))
    label("log relative CYP3A4 activity with rifampicin (unitless)")
    # Back-solved from Table 3 'Rifampicin, 600 mg q.d.', 100 mg q.d. p.o.
    # AUC ratio 0.11.
    cov_conmed_efv_cyp3a4 <- fixed(log(2.253033))
    label("log relative CYP3A4 activity with efavirenz (unitless)")
    # Back-solved from Table 3 'Efavirenz, 600 mg q.d.', 100 mg q.d. p.o.
    # AUC ratio 0.36.

    propSd <- fixed(0)
    label("Proportional residual error; none reported by the source (fraction)")
  })

  model({
    # ------------------------------------------------------------------
    # 1. Typical-value structural parameters. No random effects.
    # ------------------------------------------------------------------
    ka <- exp(lka)
    vc <- exp(lvc)
    k12 <- exp(lk12)
    k21 <- exp(lk21)

    # ------------------------------------------------------------------
    # 2. Relative CYP3A4 activity contributed by a coadministered
    # perpetrator. All indicators zero (remibrutinib alone) gives 1; the
    # terms are additive on the log scale.
    # ------------------------------------------------------------------
    a3a4 <- exp(
      cov_conmed_ketoconazole_cyp3a4 * CONMED_KETOCONAZOLE +
        cov_conmed_rtv_cyp3a4 * CONMED_RTV +
        cov_conmed_erythromycin_cyp3a4 * CONMED_ERYTHROMYCIN +
        cov_conmed_fluvoxamine_cyp3a4 * CONMED_FLUVOXAMINE +
        cov_conmed_rifampicin_cyp3a4 * CONMED_RIFAMPICIN +
        cov_conmed_efv_cyp3a4 * CONMED_EFV
    )

    # ------------------------------------------------------------------
    # 3. Clearance. Well-stirred liver: multiplying the hepatic intrinsic
    # clearance by ah takes the extraction ratio E to E*ah/(1 - E + E*ah),
    # so hepatic clearance becomes cl_hep * ah / hfac. The additional
    # systemic and renal clearances (cl_ref - cl_hep) are not CYP3A4-
    # mediated and are left unchanged.
    # ------------------------------------------------------------------
    cl_ref <- exp(lcl)
    cl_hep <- exp(lcl_hepatic_cyp3a4) / fm_cyp3a4
    ah <- 1 - fm_cyp3a4 + fm_cyp3a4 * a3a4
    hfac <- 1 - eh + eh * ah
    cl <- (cl_ref - cl_hep) + cl_hep * ah / hfac

    # ------------------------------------------------------------------
    # 4. Oral bioavailability F = fa * Fg * Fh, each availability
    # rescaled by the same well-stirred relation.
    # ------------------------------------------------------------------
    gfac <- 1 - egut + egut * a3a4
    fdepot <- fa * ((1 - egut) / gfac) * ((1 - eh) / hfac)

    # ------------------------------------------------------------------
    # 5. ODE system: systemic compartment plus the single adjusting
    # compartment (peripheral1).
    # ------------------------------------------------------------------
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central +
      k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- fdepot

    # ------------------------------------------------------------------
    # 6. Observation. Doses in mg and vc in L give mg/L; x 1000 = ng/mL
    # whole-blood concentration, the unit of Huth 2022 Tables 1 and 3.
    # ------------------------------------------------------------------
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
