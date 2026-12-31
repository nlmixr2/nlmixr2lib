Kolanczyk_2024_phenol_laketrout <- function() {
  description <- paste(
    "Preclinical / in vitro (lake trout, Salvelinus namaycush, hepatic liver",
    "microsomes). Michaelis-Menten enzyme-kinetic model of the Phase I and",
    "Phase II hepatic microsomal biotransformation of phenol, describing the",
    "parallel formation of the two Phase I ring-hydroxylation metabolites",
    "hydroquinone (HQ) and catechol (CAT) and the Phase II glucuronidation",
    "metabolite phenylglucuronide (PG). Each route is a two-parameter",
    "Michaelis-Menten velocity, v = Vmax * S / (Km + S), with Vmax expressed",
    "per mg of microsomal protein, fitted to the average formation rate across",
    "six fish at 11 C. Because the microsomal protein concentration of the",
    "incubations IS reported (0.75 mg/mL), this file carries the full",
    "substrate-depletion ODE for the unified metabolic scheme of Figure 4 in",
    "addition to the fitted velocities. Two sibling files carry the same scheme",
    "fitted to rainbow trout (Kolanczyk_2024_phenol_rainbowtrout) and brook",
    "trout (Kolanczyk_2024_phenol_brooktrout) microsomes. The authors measured",
    "these rate and capacity constants to parameterize a fish physiologically",
    "based toxicokinetic (PB-TK) model for a reactive, readily biotransformed",
    "chemical; that whole-body model is not part of this paper and is not",
    "extracted. See the validation vignette for the full accounting.",
    sep = " "
  )

  reference <- paste(
    "Kolanczyk RC, Solem LE, Schmieder PK, McKim JM 3rd.",
    "A Comparative Study of Phase I and II Hepatic Microsomal Biotransformation",
    "of Phenol in Three Species of Salmonidae: Hydroquinone, Catechol, and",
    "Phenylglucuronide Formation.",
    "Fishes. 2024;9(7):284. doi:10.3390/fishes9070284.",
    "PMID: 39380839. PMCID: PMC11457070.",
    "The shipped Km and Vmax are the 'Km and Vmax fitted to avg rate' rows of",
    "Table 2 (hydroquinone), Table 3 (catechol) and Table 4 (phenylglucuronide)",
    "for lake trout -- the constants that generate the fitted curves of",
    "Figures 1C, 2C and 3C. Incubation design (0.5 mL, 0.75 mg/mL microsomal",
    "protein, 11 C, 0.1 M Trizma-HCl pH 8.0; Phase I 15 min with MgCl2 20 mM,",
    "glucose-6-phosphate 10 mM, NADP 13.5 mM, G-6-P dehydrogenase 10 units;",
    "Phase II 20 min with MgCl2 20 mM and UDPGA 8 mM): Methods, 'Phase I",
    "Microsomal Incubations' and 'Phase II Microsomal Incubations'.",
    sep = " "
  )

  vignette <- "Kolanczyk_2024_phenol"

  units <- list(
    time = "min",
    dosing = "mM (incubation concentration)",
    concentration = "mM"
  )

  # The "dose" of this in vitro system is the phenol concentration spiked into
  # the microsomal incubation at time zero, so the dosing target is the
  # substrate state itself. Same convention as Zhou_2015_bms911543_hlm.R.
  dosing <- c("phenol")

  # A microsomal incubation has no body compartments, so each chemical species
  # in the incubation is a state named after the species itself. HQ, CAT and PG
  # are not registered metabolite suffixes, so the parent + metabolite
  # <canonical>_<metab> scheme in data-raw/registers/compartments/ does not apply.
  paper_specific_compartments <- c(
    "phenol",
    "hydroquinone",
    "catechol",
    "phenylglucuronide"
  )

  compartmentData <- list(
    phenol = list(
      analyte = "phenol (the substrate spiked into the microsomal incubation)",
      units = "mM",
      specimen = "administration site",
      verified = TRUE
    ),
    hydroquinone = list(
      analyte = "hydroquinone (HQ), the major Phase I ring-hydroxylation metabolite",
      units = "mM",
      specimen = "not applicable",
      verified = TRUE
    ),
    catechol = list(
      analyte = "catechol (CAT), the minor Phase I ring-hydroxylation metabolite",
      units = "mM",
      specimen = "not applicable",
      verified = TRUE
    ),
    phenylglucuronide = list(
      analyte = "phenylglucuronide (PG), the Phase II O-glucuronidation metabolite",
      units = "mM",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (lake trout, Salvelinus namaycush, hepatic liver microsomes)",
    n_subjects = 6L,
    n_studies = 1L,
    system = paste(
      "Hepatic liver microsomes from six pre-spawn adult lake trout",
      "(500-1000 g), prepared individually, at 0.75 mg/mL microsomal protein in",
      "0.1 M Trizma-HCl buffer pH 8.0"
    ),
    temperature = "11 C",
    kinetic_incubation = paste(
      "Phase I (HQ, CAT): 15 min with MgCl2 20 mM, glucose-6-phosphate 10 mM,",
      "NADP 13.5 mM and G-6-P dehydrogenase 10 units. Phase II (PG): 20 min",
      "with MgCl2 20 mM and UDPGA 8 mM. Phase I and Phase II were separate",
      "incubations; the reaction was stopped with Ba(OH)2 and ZnSO4 and the",
      "supernatant analysed by HPLC"
    ),
    concentration_range = paste(
      "Phase I nominal phenol 1-250 mM (measured 0.73-182.5 mM); Phase II",
      "phenol 1-60 mM"
    ),
    replication = paste(
      "Triplicate determinations over six individual fish microsomal",
      "preparations; Km and Vmax fitted by nonlinear least squares (EZ-Fit",
      "5.03) to the average rate at each concentration"
    ),
    disease_state = "not applicable (in vitro)",
    notes = paste(
      "Rank order of apparent enzyme affinity (Km) for the Phase I routes is",
      "RBT > BKT = LKT; Vmax for HQ and CAT is conserved across the three",
      "species. For PG, Km is similar across species but Vmax is lower in lake",
      "trout than in rainbow and brook trout, which may saturate lake trout",
      "conjugation at lower phenol concentrations.",
      "A marked decline in the measured formation rate of all three metabolites",
      "at the highest phenol concentrations (substrate inhibition or enzyme",
      "denaturation) is noted by the authors and is NOT part of the fitted",
      "Michaelis-Menten model; the fits use the sub-saturating and plateau",
      "points only."
    )
  )

  ini({
    # =====================================================================
    # Phase I ring-hydroxylation to hydroquinone (HQ).
    # Table 2, lake trout, 'Km and Vmax fitted to avg rate' row.
    # Michaelis-Menten constants are reported as point values from an external
    # nonlinear least-squares fit, so they are carried untransformed (not
    # log-scale, not fixed): they are the model's estimated structural
    # parameters. The +/- values in the table are nonlinear-regression
    # standard errors, not between-fish variability, and are not encoded.
    # =====================================================================
    km_hq <- 43
    label("Michaelis constant for hydroquinone formation (mM)") # Table 2, LKT, fitted to avg rate: Km = 43 +/- 22 mM

    vmax_hq <- 653
    label("Maximum velocity of hydroquinone formation; per mg microsomal protein (pmol/min/mg)") # Table 2, LKT, fitted to avg rate: Vmax = 653 +/- 102

    # =====================================================================
    # Phase I ring-hydroxylation to catechol (CAT).
    # Table 3, lake trout, 'Km and Vmax fitted to avg rate' row.
    # =====================================================================
    km_cat <- 20
    label("Michaelis constant for catechol formation (mM)") # Table 3, LKT, fitted to avg rate: Km = 20 +/- 12 mM

    vmax_cat <- 124
    label("Maximum velocity of catechol formation; per mg microsomal protein (pmol/min/mg)") # Table 3, LKT, fitted to avg rate: Vmax = 124 +/- 19

    # =====================================================================
    # Phase II O-glucuronidation to phenylglucuronide (PG).
    # Table 4, lake trout, 'Km and Vmax fitted to avg rate' row.
    # =====================================================================
    km_pg <- 7
    label("Michaelis constant for phenylglucuronide formation (mM)") # Table 4, LKT, fitted to avg rate: Km = 7 +/- 7 mM

    vmax_pg <- 708
    label("Maximum velocity of phenylglucuronide formation; per mg microsomal protein (pmol/min/mg)") # Table 4, LKT, fitted to avg rate: Vmax = 708 +/- 152

    # =====================================================================
    # Declared property of the incubations (both phases used 0.75 mg/mL).
    # =====================================================================
    prot_inc <- fixed(0.75)
    label("Microsomal protein concentration of the kinetic incubations (mg/mL)") # Methods: microsomes 0.75 mg/mL protein

    # =====================================================================
    # Residual error is NOT reported. The source fitted each concentration-
    # velocity curve by nonlinear least squares and reports point estimates
    # only; there is no residual-error model and no mixed-effects variance.
    # Per the standing policy on unreported residual error each term is fixed
    # at zero so the model returns the deterministic published curves. Flagged
    # in the vignette Errata.
    # =====================================================================
    addSd_vHQ <- fixed(0)
    label("Additive residual SD of the hydroquinone formation velocity, ZERO because the source reports no residual-error model (pmol/min/mg)")

    addSd_vCAT <- fixed(0)
    label("Additive residual SD of the catechol formation velocity, ZERO because the source reports no residual-error model (pmol/min/mg)")

    addSd_vPG <- fixed(0)
    label("Additive residual SD of the phenylglucuronide formation velocity, ZERO because the source reports no residual-error model (pmol/min/mg)")
  })

  model({
    # ===================================================================
    # 1. Published Michaelis-Menten velocities. These are the quantities
    #    plotted against substrate concentration in Figures 1C (HQ), 2C
    #    (CAT) and 3C (PG), in pmol metabolite formed per min per mg of
    #    microsomal protein. Under the initial-rate conditions of the assay
    #    the substrate is essentially undepleted, so the velocity at t = 0
    #    reproduces the figure; the vignette asserts that depletion over the
    #    reported incubations stays inside initial-rate conditions.
    # ===================================================================
    vHQ <- vmax_hq * phenol / (km_hq + phenol)
    vCAT <- vmax_cat * phenol / (km_cat + phenol)
    vPG <- vmax_pg * phenol / (km_pg + phenol)

    # ===================================================================
    # 2. Low-substrate intrinsic clearances (Vmax/Km). With Vmax in
    #    pmol/min/mg and Km in mM (= pmol/nL) this is a clearance in
    #    nL/min/mg microsomal protein. Derived, auditable quantities; the
    #    authors do not compute them on the Figure numbers.
    # ===================================================================
    clint_hq <- vmax_hq / km_hq
    clint_cat <- vmax_cat / km_cat
    clint_pg <- vmax_pg / km_pg

    # ===================================================================
    # 3. Volumetric rates and the incubation ODE. vmax * prot_inc has units
    #    pmol/(mL*min); 1 pmol/mL = 1 nM = 1e-6 mM, hence the 1e-6 factor
    #    carrying the metabolite-formation rate into the substrate's mM/min.
    #    Getting this bridge wrong misstates the depletion by 1e6 and nothing
    #    else in the model catches it. Phase I (HQ, CAT) and Phase II (PG)
    #    were measured in SEPARATE incubations; combining the three routes on
    #    one substrate pool here mirrors the unified scheme of Figure 4 and is
    #    harmless because turnover is sub-1% (shown in the vignette).
    # ===================================================================
    rate_hq <- vHQ * prot_inc * 1e-6
    rate_cat <- vCAT * prot_inc * 1e-6
    rate_pg <- vPG * prot_inc * 1e-6

    d/dt(phenol) <- -(rate_hq + rate_cat + rate_pg)
    d/dt(hydroquinone) <- rate_hq
    d/dt(catechol) <- rate_cat
    d/dt(phenylglucuronide) <- rate_pg

    # ===================================================================
    # 4. Observations. The fitted endpoints are the three formation
    #    velocities of Figures 1-3. Substrate and metabolite concentrations
    #    are returned as derived quantities without a residual-error model,
    #    because the source publishes no in-vitro concentration-time data.
    # ===================================================================
    Cphenol <- phenol

    vHQ ~ add(addSd_vHQ)
    vCAT ~ add(addSd_vCAT)
    vPG ~ add(addSd_vPG)
  })
}
