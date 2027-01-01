Hansen_2017_LY3015014_cyno <- function() {
  description <- paste(
    "Preclinical (cynomolgus monkey). Mechanistic target-mediated drug",
    "disposition (TMDD) PK/PD and indirect-response LDL-C model for LY3015014,",
    "a proteolysis-permitting anti-PCSK9 IgG4 monoclonal antibody, in",
    "cynomolgus monkeys (Hansen 2017). Two-compartment IV/SC disposition with",
    "competitive rapid-binding equilibrium (Wang 1995 exact cubic solution)",
    "between antibody binding sites, full-length intact PCSK9 (FL), and the",
    "7.7-kDa N-terminal furin-cleavage fragment (NF), plus the 52-kDa",
    "C-terminal fragment (N218), linked to a Type-II indirect-response model",
    "in which free FL PCSK9 inhibits LDL-C elimination. Parameters are",
    "body-weight normalised (mL/kg, mL/h/kg): dose in mg/kg into central (IV)",
    "or depot (SC), with 2 binding sites per 150 kDa IgG. Table 2 prints V2",
    "in L/kg, a unit typo for mL/kg verified against Figures 4-8. Carries",
    "inter-animal variability on Kin,LDL (Table 2); no residual error reported.",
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
  # `depot`, `central`, `peripheral1`, and `ldl` are canonical compartments.
  paper_specific_compartments <- c("pcsk9_fl", "pcsk9_nf", "pcsk9_n218")

  # Time in hours; doses entered in mg/kg (IV into central or SC into depot)
  # and converted to nmol of antibody binding sites per kg (2 binding sites
  # per 150 kDa IgG). Antibody and PCSK9 concentrations are molar (nM);
  # LDL-C is in mg/dL.
  paper_specific_parameters <- c("f_clc", "k_cleavage_pcsk9", "ratio_kn218", "ratio_knf")
  units <- list(time = "h", dosing = "mg/kg", concentration = "nM")

  compartmentData <- list(
    depot = list(
      analyte = "LY3015014 binding sites",
      units = "nmol/kg",
      specimen = "administration site",
      verified = TRUE
    ),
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
      analyte = "total full-length intact PCSK9 (free + antibody-bound)",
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
    ),
    ldl = list(
      analyte = "low-density lipoprotein cholesterol (LDL-C)",
      units = "mg/dL",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "cynomolgus monkey",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "Normal chow-fed cynomolgus monkeys randomized by baseline LDL-C levels.",
    dose_range = "Single IV dose of 1, 5, or 15 mg/kg LY3015014; single SC dose of 5 mg/kg LY3015014; or single IV dose of 5 mg/kg control hIgG4 (n = 3-4 animals per group; sampled up to 56 days post-dose).",
    notes = paste(
      "Methods 'Monkey PK/PD study' & Figures 4, 6 captions: n = 3-4 monkeys",
      "per group across 5 groups (15-20 animals total; exact pooled N not",
      "printed). PK, total PCSK9, and LDL-C data were fitted simultaneously in",
      "NONMEM VII (Table 2). Companion human-PCSK9 transgenic mouse model is",
      "in Hansen_2017_LY3015014_mouse.",
      sep = " "
    )
  )

  ini({
    # ================= Antibody PK parameters (Table 2) =================
    # Body-weight-normalised clearances (mL/h/kg) and volumes (mL/kg).
    lka <- log(0.0434)
    label("First-order SC absorption rate constant ka (1/h)") # Table 2: ka = 0.0434 (SE 0.00708) 1/h
    lfdepot <- log(0.697)
    label("Subcutaneous bioavailability F (fraction)") # Table 2: F = 69.7 (SE 7.65) %
    lcl <- log(0.283)
    label("Linear antibody clearance CLAb (mL/h/kg)") # Table 2: CLAb = 0.283 (SE 0.0288) mL/h/kg
    lvc <- log(71.0)
    label("Central volume of distribution V1 (mL/kg)") # Table 2: V1 = 71.0 (SE 3.33) mL/kg
    lq <- log(0.279)
    label("Intercompartmental distribution clearance CLD (mL/h/kg)") # Table 2: CLD = 0.279 (SE 0.0534) mL/h/kg
    lvp <- log(55.8)
    label("Peripheral volume of distribution V2; Table 2 prints L/kg typo for mL/kg (mL/kg)") # Table 2: V2 = 55.8 (SE 7.34), printed as L/kg, unit typo for mL/kg verified against Figures 4-8

    # ================= PCSK9 turnover, cleavage, and TMDD (Table 2) =====
    lkin <- log(0.511)
    label("Zero-order full-length PCSK9 production rate Kin (nM/h)") # Table 2: Kin = 0.511 (SE 0.120) nM/h
    lkel_pcsk9_full_length <- log(0.0472)
    label("First-order elimination rate constant of free full-length PCSK9 kFL (1/h)") # Table 2: kFL = 0.0472 (SE 0.0362) 1/h
    k_cleavage_pcsk9 <- 0.164
    label("First-order furin cleavage rate constant of free full-length PCSK9 kCL (1/h)") # Table 2: kCL = 0.164 (SE 0.0532) 1/h
    f_clc <- fixed(1)
    label("Ratio of antibody-bound to free PCSK9 cleavage rate kCLC/kCL (unitless)") # Table 2 & Methods: kCLC = kCL = 0.164 (SE 0.0532) 1/h for LY; 0 for proteolysis-blocking antibodies
    lkint <- log(0.0432)
    label("First-order elimination rate constant of Ab-FL PCSK9 complex kAbFL (1/h)") # Table 2: kAbFL = 0.0432 (SE 0.00696) 1/h

    # Derived cleavage-fragment elimination ratios (Table 2 footnote b)
    ratio_knf <- fixed(10)
    label("Ratio kNF/kCL setting baseline PCSK9 NF at 10% of FL PCSK9 (unitless)") # Table 2 footnote b: kNF = 10 * kCL = 1.64 1/h
    ratio_kn218 <- fixed(2.5)
    label("Ratio kN218/kCL setting baseline N218 at ~30% of total PCSK9 (unitless)") # Table 2 footnote b: kN218 = 2.5 * kCL = 0.41 1/h

    # Equilibrium binding dissociation constants (Table 2 footnote a)
    lkd_fl <- fixed(log(2.00))
    label("Equilibrium dissociation constant for LY binding to FL PCSK9 KD,FL (nM)") # Table 2 footnote a: KD,FL = 2.00 nM (in vitro value, ref 11)
    lkd_nf <- fixed(log(2.00))
    label("Equilibrium dissociation constant for LY binding to PCSK9 NF KD,NF (nM)") # Table 2 footnote a: KD,NF = 2.00 nM (in vitro value, ref 11)

    # ================= LDL-C indirect response (Table 2) ================
    lkin_ldl <- log(2.64)
    label("Zero-order LDL-C production rate Kin,LDL (mg/dL/h)") # Table 2: Kin,LDL = 2.64 (SE 0.518) mg/dL/h
    lkout_ldl <- log(0.0872)
    label("First-order LDL-C elimination rate constant kout,LDL (1/h)") # Table 2: kout,LDL = 0.0872 (SE 0.0172) 1/h
    limax <- log(0.390)
    label("Maximal fractional inhibition of kout,LDL by free FL PCSK9 Imax (fraction)") # Table 2: Imax = 0.390 (SE 0.0330)
    lic50 <- log(0.0510)
    label("Free FL PCSK9 concentration for half-maximal inhibition of kout,LDL IC50 (nM)") # Table 2: IC50 = 0.0510 (SE 0.0246) nM

    # ================= Inter-animal variability (Table 2) ===============
    etalkin_ldl ~ 0.0281 # Table 2: 'eta_Kin,LDL' = 0.0281 (SE 0.0101), inter-animal variability variance on Kin,LDL
  })

  model({
    # Physical constant: 150 kDa IgG4 molecular weight with 2 binding sites per
    # antibody (implied by Results weekly-dose derivation: 6.1 nmol/kg/week
    # PCSK9 -> 0.46 mg/kg/week optimal bivalent antibody, and verified against
    # Figures 4, 7, and 8 t = 0 concentration of 939 nM at 5 mg/kg IV).
    mw_ab <- 150000 # g/mol

    # 1. Structural PK, PCSK9, and LDL-C parameters
    ka <- exp(lka) # 1/h
    fdepot <- exp(lfdepot) # fraction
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

    kin_ldl <- exp(lkin_ldl + etalkin_ldl) # mg/dL/h
    kout_ldl <- exp(lkout_ldl) # 1/h
    imax <- exp(limax) # fraction
    ic50 <- exp(lic50) # nM

    # Micro-constants and derived rate constants (Table 2 footnote b, Methods)
    kel <- cl / vc # kAb = CLAb / V1 (1/h)
    kabnf <- kel # kAbNF = kAb (1/h)
    k12 <- q / vc # CLD / V1 (1/h)
    k21 <- q / vp # CLD / V2 (1/h)
    knf <- ratio_knf * k_cleavage_pcsk9 # kNF = 10 * kCL (1/h)
    kn218 <- ratio_kn218 * k_cleavage_pcsk9 # kN218 = 2.5 * kCL (1/h)

    # 2. Baseline initial conditions (Equations 16-18 and steady state of Equation 19)
    fl0 <- kin / (k_cleavage_pcsk9 + kel_pcsk9_full_length)
    if (k_cleavage_pcsk9 > 0) {
      nf0 <- (k_cleavage_pcsk9 / knf) * fl0
      n218_0 <- (k_cleavage_pcsk9 / kn218) * fl0
    } else {
      nf0 <- 0
      n218_0 <- 0
    }
    ldl0 <- kin_ldl / (kout_ldl * (1 - imax * fl0 / (ic50 + fl0)))

    # 3. Wang (1995) exact competitive-equilibrium binding solution (Equations 7-15)
    # central is in nmol binding sites / kg; dividing by vc_L (L/kg) gives Abt in nM.
    # Three unrolled Newton steps on the exact mass-balance equation
    #   Ab_f + FLt*Ab_f/(KD_FL + Ab_f) + NFt*Ab_f/(KD_NF + Ab_f) = Abt
    # eliminate floating-point cancellation when KD_FL and KD_NF differ by
    # many orders of magnitude (e.g. non-binding KD = 1e6 nM in Table 3).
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

    # 4. ODE system (Equations 1-6 and 19, scaled to nmol/kg for Ab compartments)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot -
      kel * ab_unbound * vc_L -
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
    d/dt(ldl) <- kin_ldl - kout_ldl * (1 - imax * fl_unbound / (ic50 + fl_unbound)) * ldl

    # Initial conditions
    pcsk9_fl(0) <- fl0
    pcsk9_nf(0) <- nf0
    pcsk9_n218(0) <- n218_0
    ldl(0) <- ldl0

    # 5. Dose unit conversions: mg/kg -> nmol binding sites / kg (2 sites per IgG)
    nmol_sites_per_mg <- 2 * 1e6 / mw_ab
    f(central) <- nmol_sites_per_mg
    f(depot) <- fdepot * nmol_sites_per_mg

    # 6. Observations (nM for antibody/PCSK9; mg/dL for ldl state).
    # Table 2 reports no residual-error parameters.
    Cc <- abt
    Cc_unbound <- ab_unbound
    pcsk9_total <- pcsk9_fl + pcsk9_n218
    fl_pcsk9_unbound <- fl_unbound
    nf_pcsk9_unbound <- nf_unbound
    complex_fl <- ab_fl
    complex_nf <- ab_nf
  })
}
