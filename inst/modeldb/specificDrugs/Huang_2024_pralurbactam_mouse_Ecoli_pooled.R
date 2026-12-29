Huang_2024_pralurbactam_mouse_Ecoli_pooled <- function() {
  description <- paste(
    "Preclinical (mouse, neutropenic female SPF; thigh infection with",
    "Escherichia coli). Coupled one-compartment intraperitoneal PK and",
    "inhibitory sigmoid Emax PK/PD-index model of Huang 2024 for",
    "pralurbactam (FL058) combined with meropenem 50 mg/kg q2h across",
    "the two evaluable NDM-producing E. coli strains pooled (Table 2,",
    "Escherichia coli 'All' row; Supplementary Figure 1 right,",
    "R^2 = 0.893). The plasma PK layer of",
    "Huang_2024_pralurbactam_mouse (ka = 50.2 1/h, kel = 2.55 1/h,",
    "V/F = 0.72 L/kg, fu = 1) integrates the time during the first",
    "24 h of treatment that unbound pralurbactam exceeds 1 mg/L",
    "(t_above_ct), expressed as a percentage of 24 h (pct_ft_ct).",
    "Equation 1 then gives the 24 h change in thigh bacterial burden",
    "(dlog10cfu, log10 CFU per thigh; positive = net growth, negative =",
    "net kill). Reproduces the Table 3 targets of 1.8% for",
    "bacteriostasis and 40.1% for 1-log10 kill. dlog10cfu is the",
    "paper's 24 h endpoint and is meant to be read at t = 24 h after",
    "the first dose. No between-animal variability or residual SD was",
    "reported, so no etas are declared and propSd and addSd_dlog10cfu",
    "are held at 0."
  )
  reference <- paste(
    "Huang Z, Li W, Zhang R, Li Y, Li X, Bian X, Zheng S, Wang X,",
    "Zhang N, Gao C, Guo B, Wang Z, Zhang J, Wu X. (2024).",
    "Pharmacokinetic/pharma-codynamic study of pralurbactam (FL058)",
    "combined with meropenem in a neutropenic murine thigh infection",
    "model. Front Microbiol 15:1516979.",
    "doi:10.3389/fmicb.2024.1516979. PMID: 39741587.",
    "PMCID: PMC11685127.",
    "PK parameters from Table 1 (Mean row); PD equation from Section",
    "2.7 Equation 1; PD estimates from Table 2 (Escherichia coli,",
    "'All' row; Supplementary Figure 1).",
    sep = " "
  )
  vignette <- "Huang_2024_pralurbactam_mouse"
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "mg/L (plasma pralurbactam, Cc); log10 CFU/thigh (dlog10cfu)"
  )

  paper_specific_compartments <- c("t_above_ct")

  compartmentData <- list(
    depot = list(
      analyte = "pralurbactam",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "pralurbactam",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    t_above_ct = list(
      analyte = "pralurbactam",
      units = "h",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (SPF grade, female, neutropenic thigh infection model)",
    n_subjects = 50L,
    n_studies = 1L,
    age_range = "6-7 weeks",
    weight_range = "25-30 g",
    sex_female_pct = 100,
    organism = paste(
      "Two evaluable NDM-producing Escherichia coli strains pooled:",
      "18-W32-020 (NDM-5) and 18-W39-088 (NDM-1); meropenem MICs 32",
      "and >64 mg/L alone, pralurbactam MICs 2 and 4 mg/L, meropenem",
      "with 4 mg/L pralurbactam <=0.06 and 0.5 mg/L (Supplementary",
      "Table 1). Two additional strains (18-W40-096, ATCC BAA-2452)",
      "were excluded because meropenem 50 mg/kg q2h alone inhibited",
      "growth (Section 3.2)."
    ),
    disease_state = paste(
      "Neutropenic murine thigh infection (cyclophosphamide 150 mg/kg",
      "IP on days -4 and -1; 50 uL of 1 x 10^8 CFU/mL inoculated into",
      "both thighs 2 h before treatment; thighs harvested at t = 0 and",
      "t = 24 h)."
    ),
    dose_range = paste(
      "Pralurbactam 0, 5, 10, 25 and 50 mg/kg IP q2h (Figure 2C;",
      "Supplementary Table 2 lists 100 mg/kg as top dose) with",
      "meropenem 50 mg/kg IP q2h for 24 h; 5 mice per regimen."
    ),
    regions = "China (Huashan Hospital, Fudan University, Shanghai; West China Hospital, Sichuan University, Chengdu)",
    notes = paste(
      "Table 2 Escherichia coli 'All' row (R^2 = 0.893); Table 3",
      "published targets: 1.8% (bacteriostasis) and 40.1% (1-log10",
      "kill). Fitted in Phoenix WinNonlin 8.1."
    )
  )

  ini({
    # One-compartment IP PK of pralurbactam (Table 1, Mean row).
    lka <- log(50.2)
    label("First-order absorption rate constant from the intraperitoneal depot (1/h)") # Table 1, Mean row, 'Ka' = 50.2 h^-1
    lkel <- log(2.55)
    label("First-order elimination rate constant (1/h)") # Table 1, Mean row, 'Ke' = 2.55 h^-1
    lvc <- log(0.72)
    label("Apparent central volume of distribution V/F (L/kg)") # Table 1, Mean row, 'V/F' = 0.72 (printed unit 'L', physical unit L/kg)

    # Free fraction in mouse plasma (Section 2.5) and threshold concentration
    # CT = 1 mg/L (Section 3.3, Table 2).
    fu <- fixed(1)
    label("Fraction of pralurbactam unbound in mouse plasma (fraction)") # Section 2.5: free fraction 100% in vitro mouse plasma
    lcthres <- fixed(log(1))
    label("Free pralurbactam threshold concentration CT for %fT > CT (mg/L)") # Section 3.3 and Table 2: CT = 1 mg/L

    # Inhibitory sigmoid Emax model (Section 2.7 Equation 1):
    # Table 2, Escherichia coli, 'All' row (R^2 = 0.893, Supp Fig 1).
    e0 <- 0.211
    label("24 h change in thigh bacterial burden without pralurbactam, E0 (log10 CFU)") # Table 2, E. coli 'All' row, 'E0' = 0.211
    lemax <- log(3.48)
    label("Maximum pralurbactam-induced reduction from E0 over 24 h, Emax (log10 CFU)") # Table 2, E. coli 'All' row, 'Emax' = 3.48
    lec50 <- log(101)
    label("Percent of 24 h above 1 mg/L giving half-maximal effect, EC50 (%)") # Table 2, E. coli 'All' row, 'EC50' = 101
    hill <- 0.680
    label("Hill slope gamma of the %fT > 1 mg/L effect curve (unitless)") # Table 2, E. coli 'All' row, 'gamma' = 0.680 (estimated on natural scale in WinNonlin 8.1)

    # Residual errors not reported in source.
    propSd <- fixed(0)
    label("Proportional residual error on plasma concentration; not published (fraction)") # not reported in Huang 2024
    addSd_dlog10cfu <- fixed(0)
    label("Additive residual SD on dlog10cfu; not published (log10 CFU)") # not reported in Huang 2024 (Table 2 gives R^2 only)
  })

  model({
    ka <- exp(lka)
    kel <- exp(lkel)
    vc <- exp(lvc)
    cthres <- exp(lcthres)

    emax <- exp(lemax)
    ec50 <- exp(lec50)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    Cc <- central / vc
    Cc_unbound <- fu * Cc

    d/dt(t_above_ct) <- (Cc_unbound > cthres) * (t < 24)
    pct_ft_ct <- max(100 * t_above_ct / 24, 0)

    dlog10cfu <- e0 - emax * pct_ft_ct^hill / (ec50^hill + pct_ft_ct^hill)

    Cc ~ prop(propSd)
    dlog10cfu ~ add(addSd_dlog10cfu)
  })
}
