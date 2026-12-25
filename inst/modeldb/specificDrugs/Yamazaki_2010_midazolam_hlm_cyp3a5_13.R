Yamazaki_2010_midazolam_hlm_cyp3a5_13 <- function() {
  description <- paste(
    "In vitro (genotyped human liver microsomes, CYP3A5*1/*3 P450 3A5",
    "expressers). Apparent Michaelis-Menten enzyme-kinetic model with",
    "competitive inhibition by three triazole antifungals (itraconazole,",
    "fluconazole, and voriconazole) on midazolam 1'-hydroxylation (Yamazaki",
    "2010, Table 3). Substrate and inhibitor concentrations sit in static",
    "initial-rate incubation states (umol/L), 1'-hydroxymidazolam accumulates",
    "per mg microsomal protein, and the canonical observable Cc carries the",
    "instantaneous formation rate v (nmol/min/mg protein). The competitive",
    "inhibition multiplier inh_factor = 1 + [I]/Ki directly reproduces the",
    "Table 5 static in vivo AUC fold-increase estimates for CYP3A5*1/*3 subjects",
    "under both US FDA (total Cmax) and Japanese MHLW (unbound Cmax) guidance.",
    "Deterministic: Table 3 reports nonlinear-regression parameter estimates and",
    "standard errors with no IIV or residual-error SD. Sibling models from the",
    "same paper: Yamazaki_2010_midazolam_hlm_cyp3a5_33 (CYP3A5*3/*3 HLM),",
    "Yamazaki_2010_midazolam_rcyp3a4 (recombinant CYP3A4), and",
    "Yamazaki_2010_midazolam_rcyp3a5 (recombinant CYP3A5).",
    sep = " "
  )
  reference <- paste(
    "Yamazaki H, Nakamoto M, Shimizu M, Murayama N, Niwa T.",
    "Potential impact of cytochrome P450 3A5 in human liver on drug interactions",
    "with triazoles. Br J Clin Pharmacol. 2010;69(6):593-597.",
    "doi:10.1111/j.1365-2125.2010.03656.x.",
    "Kinetic parameters (Vmax, Km, competitive Ki for itraconazole, fluconazole,",
    "and voriconazole): Table 3, row 'Liver microsomes 3A5*1/*3' (p. 595).",
    "CYP3A4 and CYP3A5 protein content (17 and 24 pmol/mg protein): Table 3",
    "footnote citing Yamaori et al. 2004, 2005 (refs. 5, 6). Static DDI ratio",
    "predictions using these Ki values: Table 5 (p. 596).",
    sep = " "
  )
  vignette <- "Yamazaki_2010_midazolam_triazoles_cyp3a5"

  units <- list(
    time = "min",
    dosing = "umol/L (incubation substrate and inhibitor concentrations)",
    concentration = "nmol/min/mg (midazolam 1'-hydroxylation rate per mg microsomal protein)"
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
      units = "nmol/mg",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (human liver microsomes genotyped as CYP3A5*1/*3)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    genotype = "CYP3A5*1/*3 (P450 3A5 expressers)",
    cyp3a_content = "17 pmol P450 3A4 and 24 pmol P450 3A5 per mg microsomal protein (Table 3 footnote, refs. 5, 6)",
    probe_reaction = "Midazolam 1'-hydroxylation",
    inhibitors = "Itraconazole, fluconazole, and voriconazole (assayed individually in a competitive manner)",
    disease_state = "not applicable (in vitro)",
    notes = paste(
      "Apparent kinetic parameters reflect combined liver microsomal P450 3A4",
      "and P450 3A5 activity (Results, p. 594).",
      "Table 3 reports mean +/- SE from nonlinear regression analysis; no IIV or",
      "residual-error SD is reported.",
      "Higher CYP3A5 expression raises the apparent triazole Ki values roughly",
      "twofold relative to CYP3A5*3/*3 HLM, lowering predicted AUC increases in",
      "Table 5 (itraconazole 200 mg: 2.2-fold total / 1.0-fold unbound;",
      "fluconazole 400 mg: 4.5 / 4.1-fold; voriconazole 400 mg: 19 / 8.7-fold).",
      "Table 4 separately reports single-concentration inhibition of cyclosporin A",
      "(10 uM) oxidation by 0.20 uM voriconazole (0.25 vs 0.22 nmol/min/mg",
      "protein, 88% of control); no kinetic model was fitted to Table 4.",
      sep = " "
    )
  )

  ini({
    # ---- Table 3, row 'Liver microsomes 3A5*1/*3' (p. 595) ----------------
    lvmax <- log(1.5); label("Log apparent maximum velocity of midazolam 1'-hydroxylation; per mg protein (nmol/min/mg)") # Table 3, Liver microsomes 3A5*1/*3: Vmax = 1.5 +/- 0.1 nmol min-1 mg-1 protein
    lkm <- log(2); label("Log apparent Michaelis constant for midazolam 1'-hydroxylation (umol/L)") # Table 3, Liver microsomes 3A5*1/*3: Km = 2 +/- 1 uM
    lki_itraconazole <- log(0.26); label("Log apparent competitive inhibition constant Ki of itraconazole on midazolam 1'-hydroxylation (umol/L)") # Table 3, Liver microsomes 3A5*1/*3: Ki itraconazole = 0.26 +/- 0.032 uM
    lki_fluconazole <- log(7.4); label("Log apparent competitive inhibition constant Ki of fluconazole on midazolam 1'-hydroxylation (umol/L)") # Table 3, Liver microsomes 3A5*1/*3: Ki fluconazole = 7.4 +/- 4.2 uM
    lki_voriconazole <- log(0.45); label("Log apparent competitive inhibition constant Ki of voriconazole on midazolam 1'-hydroxylation (umol/L)") # Table 3, Liver microsomes 3A5*1/*3: Ki voriconazole = 0.45 +/- 0.12 uM

    # ---- Residual error ---------------------------------------------------
    addSd <- fixed(0); label("Additive residual SD on midazolam 1'-hydroxylation rate; not published, per mg protein (nmol/min/mg)") # Not reported in source (Table 3 gives parameter mean and SE only)
  })

  model({
    # 1. Back-transform positive kinetic constants
    vmax <- exp(lvmax)
    km <- exp(lkm)
    ki_itraconazole <- exp(lki_itraconazole)
    ki_fluconazole <- exp(lki_fluconazole)
    ki_voriconazole <- exp(lki_voriconazole)

    # 2. Competitive inhibition factor on apparent Km (Table 3 footnote);
    #    equals 1 + [I]/Ki (Table 5 FDA/MHLW static DDI ratio) for a single azole.
    inh_factor <- 1 +
      itraconazole / ki_itraconazole +
      fluconazole / ki_fluconazole +
      voriconazole / ki_voriconazole

    # 3. Competitive Michaelis-Menten rate law (nmol/min/mg protein)
    v <- vmax * midazolam / (km * inh_factor + midazolam)

    # 4. Derived intrinsic clearances in the linear regime (mL/min/mg protein)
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
