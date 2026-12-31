Hansen_2017_LY3015014_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, human-PCSK9 transgenic). Mechanistic target-mediated",
    "drug disposition (TMDD) PK/PD model for LY3015014, a proteolysis-permitting",
    "anti-PCSK9 IgG4 monoclonal antibody, in transgenic mice expressing",
    "wild-type (furin-cleavable) human PCSK9 (Hansen 2017). Two-compartment IV",
    "disposition with competitive rapid-binding equilibrium (Wang 1995 exact",
    "cubic solution) between antibody binding sites, full-length intact PCSK9",
    "(FL), and the 7.7-kDa N-terminal furin-cleavage fragment (NF), plus the",
    "52-kDa C-terminal fragment (N218). Parameters are body-weight normalised",
    "(mL/kg, mL/h/kg): dose IV in mg/kg into central (2 binding sites per",
    "150 kDa IgG). Table 1 prints V2 in L/kg, a unit typo for mL/kg verified",
    "against Figures 2-3. Deterministic: no IIV or residual error reported.",
    "Non-cleavable PCSK9 mice, AMG, and control IgG can be simulated by",
    "overriding kcl, f_clc, lkd_fl, and lkd_nf.",
    sep = " "
  )
  reference <- paste(
    "Hansen RJ, Berna MJ, Sperry AE, Beyer TP, Wroblewski VJ, Schroeder KM,",
    "Eacho PI. Quantitative characterization of the mechanism of action and",
    "impact of a 'proteolysis-permitting' anti-PCSK9 antibody.",
    "mAbs. 2017;9(2):285-296. doi:10.1080/19420862.2016.1270490.",
    "PMCID: PMC5297531.",
    sep = " "
  )
  vignette <- "Hansen_2017_LY3015014"

  # Paper-mechanistic PCSK9 species states (Equations 4-6, Figure 1):
  # total full-length intact PCSK9 (FLt), total 7.7-kDa N-terminal cleavage
  # fragment (NFt), and total 52-kDa C-terminal cleavage fragment (N218t).
  paper_specific_compartments <- c("pcsk9_fl", "pcsk9_nf", "pcsk9_n218")

  # Time in hours; doses entered in mg/kg IV into central and converted to
  # nmol of antibody binding sites per kg via f(central) (2 binding sites per
  # 150 kDa IgG). Antibody and PCSK9 concentrations are molar (nM).
  paper_specific_parameters <- c("f_clc", "k_cleavage_pcsk9", "ratio_kn218", "ratio_knf")
  units <- list(time = "h", dosing = "mg/kg", concentration = "nM")

  compartmentData <- list(
    central = list(
      analyte = "total LY3015014 binding sites (free + PCSK9-bound)",
      units = "nmol/kg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "LY3015014 binding sites",
      units = "nmol/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    pcsk9_fl = list(
      analyte = "total full-length intact human PCSK9 (free + antibody-bound)",
      units = "nM",
      specimen = "serum",
      verified = TRUE
    ),
    pcsk9_nf = list(
      analyte = "total 7.7-kDa N-terminal PCSK9 furin-cleavage fragment (free + antibody-bound)",
      units = "nM",
      specimen = "serum",
      verified = TRUE
    ),
    pcsk9_n218 = list(
      analyte = "52-kDa C-terminal PCSK9 furin-cleavage fragment (N218)",
      units = "nM",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "mouse (human-PCSK9 transgenic, wild-type and R215A/R218A non-cleavable)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "Transgenic mice expressing wild-type (furin-cleavable) or R215A/R218A non-cleavable human PCSK9 (Schroeder et al. 2015, ref 11).",
    dose_range = "Single 10 mg/kg IV dose of LY3015014, AMG (anti-PCSK9 IgG4 blocking proteolysis), or control hIgG4; serum sampled up to 2 weeks (336 h) post-dose.",
    notes = paste(
      "Methods 'Mouse PK/PD study': n = 12-16 mice per group across 6 arms",
      "(3 antibodies x 2 PCSK9 genotypes; 72-96 mice total, exact pooled N not",
      "printed). All 6 arms were fitted simultaneously in NONMEM VII to obtain",
      "shared PK and PCSK9 turnover parameters (Table 1). Default parameter",
      "values encode LY3015014 in wild-type human-PCSK9 mice; AMG, control",
      "IgG, and non-cleavable PCSK9 mice differ only in kCL, kCLC, KD,FL, and",
      "KD,NF (Table 1). Companion cynomolgus monkey PK/PD/LDL-C model is in",
      "Hansen_2017_LY3015014_cyno.",
      sep = " "
    )
  )

  ini({
    # ================= Antibody PK parameters (Table 1) =================
    # Body-weight-normalised clearances (mL/h/kg) and volumes (mL/kg).
    lcl <- log(0.0786)
    label("Linear antibody clearance CLAb (mL/h/kg)") # Table 1: CLAb = 0.0786 (SE 0.0219) mL/h/kg
    lvc <- log(47.5)
    label("Central volume of distribution V1 (mL/kg)") # Table 1: V1 = 47.5 (SE 3.13) mL/kg
    lq <- log(0.845)
    label("Intercompartmental distribution clearance CLD (mL/h/kg)") # Table 1: CLD = 0.845 (SE 0.166) mL/h/kg
    lvp <- log(44.1)
    label("Peripheral volume of distribution V2; Table 1 prints L/kg typo for mL/kg (mL/kg)") # Table 1: V2 = 44.1 (SE 5.31), printed as L/kg, unit typo for mL/kg verified against Figures 2-3

    # ================= PCSK9 turnover, cleavage, and TMDD (Table 1) =====
    lkin <- log(62.4)
    label("Zero-order full-length PCSK9 production rate Kin (nM/h)") # Table 1: Kin = 62.4 (SE 4.67) nM/h
    lkel_pcsk9_full_length <- log(0.198)
    label("First-order elimination rate constant of free full-length PCSK9 kFL (1/h)") # Table 1: kFL = 0.198 (SE 0.0150) 1/h
    # Natural scale so kcl = 0 cleanly simulates non-cleavable (R215A/R218A) PCSK9 mice.
    k_cleavage_pcsk9 <- 0.357
    label("First-order furin cleavage rate constant of free full-length PCSK9 kCL (1/h)") # Table 1: kCL = 0.357 (SE 0.0314) 1/h in WT mice; 0 in NC-PCSK9 mice
    f_clc <- fixed(1)
    label("Ratio of antibody-bound to free PCSK9 cleavage rate kCLC/kCL (unitless)") # Table 1 & Methods: kCLC = kCL = 0.357 (SE 0.0314) 1/h for LY in WT mice; 0 for AMG/IgG or NC mice
    lkint <- log(0.0447)
    label("First-order elimination rate constant of Ab-FL PCSK9 complex kAbFL (1/h)") # Table 1: kAbFL = 0.0447 (SE 0.00424) 1/h

    # Derived cleavage-fragment elimination ratios (Table 1 footnote b)
    ratio_knf <- fixed(10)
    label("Ratio kNF/kCL setting baseline PCSK9 NF at 10% of FL PCSK9 (unitless)") # Table 1 footnote b: kNF = 10 * kCL = 3.57 1/h
    ratio_kn218 <- fixed(2.5)
    label("Ratio kN218/kCL setting baseline N218 at ~30% of total PCSK9 (unitless)") # Table 1 footnote b: kN218 = 2.5 * kCL = 0.893 1/h

    # Equilibrium binding dissociation constants (Table 1 footnote a, LY column)
    lkd_fl <- fixed(log(2.00))
    label("Equilibrium dissociation constant for LY binding to FL PCSK9 KD,FL (nM)") # Table 1 footnote a: KD,FL = 2.00 nM for LY (in vitro value, ref 11)
    lkd_nf <- fixed(log(2.00))
    label("Equilibrium dissociation constant for LY binding to PCSK9 NF KD,NF (nM)") # Table 1 footnote a: KD,NF = 2.00 nM for LY (in vitro value, ref 11)
  })

  model({
    # Physical constant: 150 kDa IgG4 molecular weight with 2 binding sites per
    # antibody (implied by Results weekly-dose derivation: 6.1 nmol/kg/week
    # PCSK9 -> 0.46 mg/kg/week optimal bivalent antibody, and verified against
    # Figure 2 t = 0 concentration of 2807 nM at 10 mg/kg IV).
    mw_ab <- 150000 # g/mol

    # 1. Structural PK and PCSK9 parameters
    cl <- exp(lcl) # mL/h/kg
    vc <- exp(lvc) # mL/kg
    q <- exp(lq) # mL/h/kg
    vp <- exp(lvp) # mL/kg
    vc_L <- vc / 1000 # L/kg

    kin <- exp(lkin) # nM/h
    kel_pcsk9_full_length <- exp(lkel_pcsk9_full_length) # 1/h
    kclc <- f_clc * k_cleavage_pcsk9 # 1/h
    kabfl <- exp(lkint) # 1/h
    kd_fl <- exp(lkd_fl) # nM
    kd_nf <- exp(lkd_nf) # nM

    # Micro-constants and derived rate constants (Table 1 footnote b, Methods)
    kel <- cl / vc # kAb = CLAb / V1 (1/h)
    kabnf <- kel # kAbNF = kAb (1/h)
    k12 <- q / vc # CLD / V1 (1/h)
    k21 <- q / vp # CLD / V2 (1/h)
    knf <- ratio_knf * k_cleavage_pcsk9 # kNF = 10 * kCL (1/h)
    kn218 <- ratio_kn218 * k_cleavage_pcsk9 # kN218 = 2.5 * kCL (1/h)

    # 2. Baseline initial conditions for PCSK9 species (Equations 16-18)
    fl0 <- kin / (k_cleavage_pcsk9 + kel_pcsk9_full_length)
    if (k_cleavage_pcsk9 > 0) {
      nf0 <- (k_cleavage_pcsk9 / knf) * fl0
      n218_0 <- (k_cleavage_pcsk9 / kn218) * fl0
    } else {
      nf0 <- 0
      n218_0 <- 0
    }

    # 3. Wang (1995) exact competitive-equilibrium binding solution (Equations 7-15)
    # central is in nmol binding sites / kg; dividing by vc_L (L/kg) gives Abt in nM.
    # Three unrolled Newton steps on the exact mass-balance equation
    #   Ab_f + FLt*Ab_f/(KD_FL + Ab_f) + NFt*Ab_f/(KD_NF + Ab_f) = Abt
    # eliminate floating-point cancellation when KD_FL and KD_NF differ by
    # many orders of magnitude (e.g. non-binding KD = 1e5-1e6 nM).
    abt <- max(central / vc_L, 0)
    flt <- max(pcsk9_fl, 0)
    nft <- max(pcsk9_nf, 0)

    if (abt > 0) {
      wang_a <- kd_fl + kd_nf + flt + nft - abt
      wang_b <- kd_nf * (flt - abt) + kd_fl * (nft - abt) + kd_fl * kd_nf
      wang_c <- -kd_fl * kd_nf * abt
      wang_disc <- max(wang_a * wang_a - 3 * wang_b, 1e-30)
      wang_cos_arg <- (-2 * wang_a^3 + 9 * wang_a * wang_b - 27 * wang_c) /
        (2 * wang_disc^(1.5))
      wang_cos_arg <- min(max(wang_cos_arg, -1), 1)
      wang_theta <- acos(wang_cos_arg)
      wang_root <- max(2 * sqrt(wang_disc) * cos(wang_theta / 3) - wang_a, 0)

      ab_unbound <- min(max(wang_root / 3, 0), abt)
      nr_g <- ab_unbound +
        flt * ab_unbound / (kd_fl + ab_unbound) +
        nft * ab_unbound / (kd_nf + ab_unbound) -
        abt
      nr_dg <- 1 +
        flt * kd_fl / ((kd_fl + ab_unbound)^2) +
        nft * kd_nf / ((kd_nf + ab_unbound)^2)
      ab_unbound <- min(max(ab_unbound - nr_g / nr_dg, 0), abt)
      nr_g <- ab_unbound +
        flt * ab_unbound / (kd_fl + ab_unbound) +
        nft * ab_unbound / (kd_nf + ab_unbound) -
        abt
      nr_dg <- 1 +
        flt * kd_fl / ((kd_fl + ab_unbound)^2) +
        nft * kd_nf / ((kd_nf + ab_unbound)^2)
      ab_unbound <- min(max(ab_unbound - nr_g / nr_dg, 0), abt)
      nr_g <- ab_unbound +
        flt * ab_unbound / (kd_fl + ab_unbound) +
        nft * ab_unbound / (kd_nf + ab_unbound) -
        abt
      nr_dg <- 1 +
        flt * kd_fl / ((kd_fl + ab_unbound)^2) +
        nft * kd_nf / ((kd_nf + ab_unbound)^2)
      ab_unbound <- min(max(ab_unbound - nr_g / nr_dg, 0), abt)

      ab_fl <- flt * ab_unbound / (kd_fl + ab_unbound)
      ab_nf <- nft * ab_unbound / (kd_nf + ab_unbound)
    } else {
      ab_unbound <- 0
      ab_fl <- 0
      ab_nf <- 0
    }

    fl_unbound <- max(flt - ab_fl, 0)
    nf_unbound <- max(nft - ab_nf, 0)

    # 4. ODE system (Equations 2-6, scaled to nmol/kg for central and peripheral1)
    d/dt(central) <- -kel * ab_unbound * vc_L -
      k12 * ab_unbound * vc_L -
      kabfl * ab_fl * vc_L -
      kabnf * ab_nf * vc_L +
      k21 * peripheral1
    d/dt(peripheral1) <- k12 * ab_unbound * vc_L - k21 * peripheral1
    d/dt(pcsk9_fl) <- kin -
      kel_pcsk9_full_length * fl_unbound -
      k_cleavage_pcsk9 * fl_unbound -
      kabfl * ab_fl -
      kclc * ab_fl
    d/dt(pcsk9_nf) <- k_cleavage_pcsk9 * fl_unbound +
      kclc * ab_fl -
      knf * nf_unbound -
      kabnf * ab_nf
    d/dt(pcsk9_n218) <- k_cleavage_pcsk9 * fl_unbound +
      kclc * ab_fl -
      kn218 * pcsk9_n218

    # Initial conditions (Equations 16-18)
    pcsk9_fl(0) <- fl0
    pcsk9_nf(0) <- nf0
    pcsk9_n218(0) <- n218_0

    # 5. IV dose unit conversion: mg/kg -> nmol binding sites / kg (2 sites per IgG)
    f(central) <- 2 * 1e6 / mw_ab

    # 6. Observations (nM). Deterministic model: Table 1 reports no IIV or
    # residual-error parameters.
    Cc <- abt
    Cc_unbound <- ab_unbound
    pcsk9_total <- pcsk9_fl + pcsk9_n218
    fl_pcsk9_unbound <- fl_unbound
    nf_pcsk9_unbound <- nf_unbound
    complex_fl <- ab_fl
    complex_nf <- ab_nf
  })
}
