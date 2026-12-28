Yamazaki_2010_midazolam_rcyp3a5 <- function() {
  description <- paste(
    "In vitro (recombinant human CYP3A5 expressed in Escherichia coli membranes).",
    "Michaelis-Menten enzyme-kinetic model with competitive inhibition by three",
    "triazole antifungals (itraconazole, fluconazole, and voriconazole) on",
    "midazolam 1'-hydroxylation (Yamazaki 2010, Table 3). Substrate and inhibitor",
    "concentrations sit in static initial-rate incubation states (umol/L),",
    "1'-hydroxymidazolam accumulates per nmol P450 3A, and the canonical",
    "observable Cc carries the instantaneous formation rate v",
    "(nmol/min/nmol P450 3A). Recombinant CYP3A5 catalyzes midazolam",
    "1'-hydroxylation more efficiently than recombinant CYP3A4 (Vmax/Km = 5.0 vs",
    "4.0 mL/min/nmol) and exhibits higher Ki (weaker inhibition) for all three",
    "triazoles. Deterministic: Table 3 reports nonlinear-regression parameter",
    "estimates and standard errors with no IIV or residual-error SD. Sibling",
    "models from the same paper: Yamazaki_2010_midazolam_rcyp3a4 (recombinant",
    "CYP3A4), Yamazaki_2010_midazolam_hlm_cyp3a5_33 (CYP3A5*3/*3 human liver",
    "microsomes), and Yamazaki_2010_midazolam_hlm_cyp3a5_13 (CYP3A5*1/*3 human",
    "liver microsomes).",
    sep = " "
  )
  reference <- paste(
    "Yamazaki H, Nakamoto M, Shimizu M, Murayama N, Niwa T.",
    "Potential impact of cytochrome P450 3A5 in human liver on drug interactions",
    "with triazoles. Br J Clin Pharmacol. 2010;69(6):593-597.",
    "doi:10.1111/j.1365-2125.2010.03656.x.",
    "Kinetic parameters (Vmax, Km, competitive Ki for itraconazole, fluconazole,",
    "and voriconazole): Table 3, row 'Recombinant P450 3A5' (p. 595).",
    "Competitive inhibition specification: Table 3 footnote ('Kinetic parameters",
    "are mean and SE by nonlinear regression analysis. Ki values were determined",
    "in a competitive manner.'). Static DDI ratio equations 1 + [I]/Ki and",
    "1 + [I]unbound/Ki: Methods (p. 594) and Table 5 (p. 596).",
    sep = " "
  )
  vignette <- "Yamazaki_2010_midazolam_triazoles_cyp3a5"

  units <- list(
    time = "min",
    dosing = "umol/L (incubation substrate and inhibitor concentrations)",
    concentration = "nmol/min/nmol (midazolam 1'-hydroxylation rate per nmol P450 3A)"
  )

  dosing <- c("midazolam", "itraconazole", "fluconazole", "voriconazole")

  paper_specific_compartments <- c(
    "midazolam",
    "oh_midazolam",
    "itraconazole",
    "fluconazole",
    "voriconazole"
  )
  paper_specific_parameters <- c(
    "lki_fluconazole",
    "lki_itraconazole",
    "lki_voriconazole"
  )

  compartmentData <- list(
    midazolam = list(
      analyte = "midazolam",
      units = "umol/L",
      specimen = "administration site",
      verified = TRUE
    ),
    itraconazole = list(
      analyte = "itraconazole",
      units = "umol/L",
      specimen = "administration site",
      verified = TRUE
    ),
    fluconazole = list(
      analyte = "fluconazole",
      units = "umol/L",
      specimen = "administration site",
      verified = TRUE
    ),
    voriconazole = list(
      analyte = "voriconazole",
      units = "umol/L",
      specimen = "administration site",
      verified = TRUE
    ),
    oh_midazolam = list(
      analyte = "1'-hydroxymidazolam",
      units = "nmol/nmol",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (recombinant human CYP3A5 expressed in Escherichia coli membranes)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    system = "Recombinant human P450 3A5 expressed in Escherichia coli membranes, assayed under identical conditions alongside recombinant P450 3A4 (Methods, p. 594; Results, p. 594)",
    probe_reaction = "Midazolam 1'-hydroxylation",
    inhibitors = "Itraconazole, fluconazole, and voriconazole (assayed individually in a competitive manner)",
    disease_state = "not applicable (in vitro)",
    notes = paste(
      "Table 3 reports mean +/- SE from nonlinear regression analysis; SEs are",
      "estimation uncertainty rather than inter-individual variability, so no",
      "etas are encoded.",
      "Assay conditions cite Okada et al. (Drug Metab Dispos 2009;37:18-23, ref. 14);",
      "incubation duration, enzyme concentration, and substrate/inhibitor grids",
      "are not reprinted in Yamazaki 2010.",
      "Recombinant P450 3A5 catalyzed midazolam 1'-hydroxylation more efficiently",
      "than recombinant P450 3A4 (Vmax/Km = 5.0 vs 4.0 mL/min/nmol) and was",
      "inhibited more weakly by itraconazole (31-fold higher Ki), fluconazole",
      "(11-fold higher Ki), and voriconazole (1.3-fold higher Ki).",
      "Table 4 separately reports single-concentration inhibition of cyclosporin A",
      "(10 uM) oxidation by 0.20 uM voriconazole (0.40 vs 0.27 nmol/min/nmol",
      "P450 3A5, 68% of control); no kinetic model was fitted to Table 4.",
      sep = " "
    )
  )

  ini({
    # ---- Table 3, row 'Recombinant P450 3A5' (p. 595) ---------------------
    lvmax <- log(15); label("Log maximum velocity of midazolam 1'-hydroxylation; per nmol P450 3A (nmol/min/nmol)") # Table 3, Recombinant P450 3A5: Vmax = 15 +/- 1 nmol min-1 nmol-1 P450 3A
    lkm <- log(3); label("Log Michaelis constant for midazolam 1'-hydroxylation (umol/L)") # Table 3, Recombinant P450 3A5: Km = 3 +/- 1 uM
    lki_itraconazole <- log(0.94); label("Log competitive inhibition constant Ki of itraconazole on midazolam 1'-hydroxylation (umol/L)") # Table 3, Recombinant P450 3A5: Ki itraconazole = 0.94 +/- 0.16 uM
    lki_fluconazole <- log(21); label("Log competitive inhibition constant Ki of fluconazole on midazolam 1'-hydroxylation (umol/L)") # Table 3, Recombinant P450 3A5: Ki fluconazole = 21 +/- 10 uM
    lki_voriconazole <- log(0.20); label("Log competitive inhibition constant Ki of voriconazole on midazolam 1'-hydroxylation (umol/L)") # Table 3, Recombinant P450 3A5: Ki voriconazole = 0.20 +/- 0.09 uM

    # ---- Residual error ---------------------------------------------------
    addSd <- fixed(0); label("Additive residual SD on midazolam 1'-hydroxylation rate; not published, per nmol P450 3A (nmol/min/nmol)") # Not reported in source (Table 3 gives parameter mean and SE only)
  })

  model({
    # 1. Back-transform positive kinetic constants
    vmax <- exp(lvmax)
    km <- exp(lkm)
    ki_itraconazole <- exp(lki_itraconazole)
    ki_fluconazole <- exp(lki_fluconazole)
    ki_voriconazole <- exp(lki_voriconazole)

    # 2. Competitive inhibition factor on apparent Km (Table 3 footnote)
    inh_factor <- 1 +
      itraconazole / ki_itraconazole +
      fluconazole / ki_fluconazole +
      voriconazole / ki_voriconazole

    # 3. Competitive Michaelis-Menten rate law (nmol/min/nmol P450 3A)
    v <- vmax * midazolam / (km * inh_factor + midazolam)

    # 4. Derived intrinsic clearances in the linear regime (mL/min/nmol P450 3A)
    clint0 <- vmax / km
    clint_inh <- clint0 / inh_factor

    # 5. Static initial-rate incubation
    d/dt(midazolam) <- 0
    d/dt(itraconazole) <- 0
    d/dt(fluconazole) <- 0
    d/dt(voriconazole) <- 0
    d/dt(oh_midazolam) <- v

    # 6. Observation: instantaneous formation rate v
    Cc <- v
    Cc ~ add(addSd)
  })
}
