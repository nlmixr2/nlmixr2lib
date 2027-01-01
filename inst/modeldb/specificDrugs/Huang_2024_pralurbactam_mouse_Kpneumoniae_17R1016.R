Huang_2024_pralurbactam_mouse_Kpneumoniae_17R1016 <- function() {
  description <- paste(
    "Preclinical (mouse, neutropenic female SPF; thigh infection with",
    "Klebsiella pneumoniae 17-R1-016, KPC-2 and CTX-M-14). Coupled",
    "one-compartment intraperitoneal PK and inhibitory sigmoid Emax",
    "PK/PD-index model of Huang 2024 for pralurbactam (FL058) combined",
    "with meropenem 100 mg/kg q2h (Table 2, 17-R1-016 row; Figure 2A,",
    "Supplementary Figure 2, R^2 = 0.809). This strain was used for",
    "the dose-fractionation study (q2h, q4h and q8h pralurbactam over",
    "0-2400 mg/kg/day). The plasma PK layer of",
    "Huang_2024_pralurbactam_mouse (ka = 50.2 1/h, kel = 2.55 1/h,",
    "V/F = 0.72 L/kg, fu = 1) integrates the time during the first",
    "24 h of treatment that unbound pralurbactam exceeds 1 mg/L",
    "(t_above_ct), expressed as a percentage of 24 h (pct_ft_ct).",
    "Equation 1 then gives the 24 h change in thigh bacterial burden",
    "(dlog10cfu, log10 CFU per thigh; positive = net growth, negative =",
    "net kill). Reproduces the Table 3 targets of 35.8% for",
    "bacteriostasis and 56.1% for 1-log10 kill. dlog10cfu is the",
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
    "2.7 Equation 1; PD estimates from Table 2 (Klebsiella pneumoniae,",
    "'17-R1-016' row; Supplementary Figure 2).",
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
    n_subjects = 65L,
    n_studies = 1L,
    age_range = "6-7 weeks",
    weight_range = "25-30 g",
    sex_female_pct = 100,
    organism = paste(
      "Klebsiella pneumoniae 17-R1-016 (also written 17-R1-16 in text",
      "and Supplementary Table 1; KPC-2, CTX-M-14); MICs: meropenem",
      ">64 mg/L, pralurbactam >64 mg/L, meropenem with 4 mg/L",
      "pralurbactam 0.25 mg/L (Supplementary Table 1)."
    ),
    disease_state = paste(
      "Neutropenic murine thigh infection (cyclophosphamide 150 mg/kg",
      "IP on days -4 and -1; 50 uL of 1 x 10^8 CFU/mL inoculated into",
      "both thighs 2 h before treatment; thighs harvested at t = 0 and",
      "t = 24 h)."
    ),
    dose_range = paste(
      "Dose fractionation: pralurbactam q2h (5, 25, 100, 200 mg/kg),",
      "q4h (50, 100, 200, 400 mg/kg), q8h (100, 200, 400, 800 mg/kg)",
      "or none, all with meropenem 100 mg/kg IP q2h for 24 h; 5 mice",
      "per regimen (13 regimens, Supplementary Table 2)."
    ),
    regions = "China (Huashan Hospital, Fudan University, Shanghai; West China Hospital, Sichuan University, Chengdu)",
    notes = paste(
      "Table 2 Klebsiella pneumoniae 17-R1-016 row (R^2 = 0.809);",
      "Table 3 published targets: 35.8% (bacteriostasis) and 56.1%",
      "(1-log10 kill). Fitted in Phoenix WinNonlin 8.1."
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
    # Table 2, Klebsiella pneumoniae, '17-R1-016' row (R^2 = 0.809).
    e0 <- 2.44
    label("24 h change in thigh bacterial burden without pralurbactam, E0 (log10 CFU)") # Table 2, K. pneumoniae '17-R1-016' row, 'E0' = 2.44
    lemax <- log(4.23)
    label("Maximum pralurbactam-induced reduction from E0 over 24 h, Emax (log10 CFU)") # Table 2, K. pneumoniae '17-R1-016' row, 'Emax' = 4.23
    lec50 <- log(31.8)
    label("Percent of 24 h above 1 mg/L giving half-maximal effect, EC50 (%)") # Table 2, K. pneumoniae '17-R1-016' row, 'EC50' = 31.8
    hill <- 2.59
    label("Hill slope gamma of the %fT > 1 mg/L effect curve (unitless)") # Table 2, K. pneumoniae '17-R1-016' row, 'gamma' = 2.59 (estimated on natural scale in WinNonlin 8.1)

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
