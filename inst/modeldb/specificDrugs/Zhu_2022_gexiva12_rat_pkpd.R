Zhu_2022_gexiva12_rat_pkpd <- function() {
  description <- paste(
    "Preclinical (rat). Sequential deterministic PK-PD model for intramuscular",
    "alphaO-conotoxin GeXIVA[1,2] analgesia in Sprague-Dawley rats with",
    "oxaliplatin-induced neuropathic pain (Zhu 2022). A body-weight-normalized",
    "one-compartment first-order-absorption PK model (fitted to mean 0.44 mg/kg",
    "IM rat plasma concentrations) drives an effect compartment (Ke0) linked to",
    "an inhibitory-loss indirect response model for hind paw withdrawal threshold",
    "(PWT, in g). Fitted by naive pooling of mean profiles in Phoenix with no",
    "reported IIV or residual error magnitude; residual SDs are fixed at zero.",
    "Note: Imax was estimated unconstrained at 2.16 (> 1), which allows transient",
    "net positive amplification of PWT when effect-site concentration exceeds",
    "0.138 ng/mL and reproduces Table S2 predictions within 0.5%.",
    sep = " "
  )
  reference <- paste(
    "Zhu X, Yuan M, Wang H, Zhangsun D, Yu G, Che J, Luo S.",
    "Novel alphaO-conotoxin GeXIVA[1,2] Nonaddictive Analgesic with",
    "Pharmacokinetic Modelling-Based Mechanistic Assessment.",
    "Pharmaceutics. 2022;14(9):1789.",
    "doi:10.3390/pharmaceutics14091789.",
    "Companion multi-species PopPK model: modellib('Zhu_2022_gexiva12_poppk').",
    sep = " "
  )
  vignette <- "Zhu_2022_gexiva12"
  units <- list(time = "h", dosing = "ug/kg", concentration = "ng/mL", pwt = "g")

  # Hind paw withdrawal threshold (PWT, g) is a paper-specific von Frey
  # behavioural pain endpoint modelled as an indirect-response ODE state while
  # the canonical `effect` compartment holds the effect-site concentration Ce.
  paper_specific_compartments <- c("pwt")

  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "GeXIVA[1,2]",
      units = "ug/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "GeXIVA[1,2]",
      units = "ug/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    effect = list(
      analyte = "GeXIVA[1,2]",
      units = "ng/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    pwt = list(
      analyte = "hind paw withdrawal threshold (PWT)",
      units = "g",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "rat (Sprague-Dawley)",
    n_subjects = NA_integer_,
    n_studies = 2L,
    weight_range = "0.24-0.26 kg (PK cohort, Table 1)",
    sex_female_pct = 50,
    disease_state = "healthy Sprague-Dawley rats (PK cohort); oxaliplatin-induced neuropathic pain Sprague-Dawley rats evaluated by manual von Frey mechanical allodynia assay (PD cohort)",
    dose_range = "PK: 0.44 mg/kg single IM for fitting, validated at 0.22 and 0.88 mg/kg IM; PD: 0.44 mg/kg single IM for fitting, validated at 0.11 and 0.22 mg/kg IM",
    regions = "China (Beijing Institute of Pharmacology and Toxicology)",
    notes = paste(
      "PK cohort (Zhu 2022 Section 2.3.1 & Table 1): n = 6 healthy SD rats (3 M + 3 F)",
      "per IM dose group (0.22, 0.44, 0.88 mg/kg; 18 IM rats total; 0.44 mg/kg mean",
      "profile used to fit the 1-compartment PK layer). PD cohort (Section 2.6.2 &",
      "Tables S1-S2, sourced from the authors' earlier oxaliplatin neuropathy study):",
      "mean PWT profiles at 0, 1, 2, 4, and 6 h after 0.11, 0.22, and 0.44 mg/kg IM",
      "(reported as n = 12 or 13 per group in Section 2.6.2 and n = 13 or 14 in Table S2).",
      "Because PK and PD came from separate rat cohorts with slightly different stated",
      "PD group sizes, n_subjects is recorded as NA. Sequential naive-pooled mean fit in Phoenix."
    )
  )

  ini({
    # Step 1 rat IM PK parameters (Zhu 2022 Section 3.3.2; fitted to mean 0.44 mg/kg
    # rat profile and held fixed during Step 3-4 PD estimation; no SEs reported)
    lka <- log(68.19); label("First-order intramuscular absorption rate constant Ka (1/h)") # Section 3.3.2, 'Ka, 68.19 h-1'
    lvc <- log(12.83); label("Apparent central volume of distribution V/F (L/kg)") # Section 3.3.2, 'V, 12.83 L*kg-1'
    lcl <- log(86.22); label("Apparent clearance CL/F (L/h/kg)") # Section 3.3.2, 'CL, 86.22 L*h-1*kg-1'

    # Step 3-4 effect-compartment and inhibitory-loss IDR PD parameters (Zhu 2022 Section 3.3.2)
    lke0 <- log(1.12); label("Effect-compartment equilibration rate constant Ke0 (1/h)") # Section 3.3.2, 'Ke0, 1.12 h-1'
    lkin <- log(1.21); label("Zero-order PWT response formation rate Kin (g/h)") # Section 3.3.2, 'Kin, 1.21 h-1' (dimensional analysis with PWT in g and E0 = Kin/Kout = 2.28 g in Table S2 gives g/h)
    lkout <- log(0.53); label("First-order PWT response loss rate constant Kout (1/h)") # Section 3.3.2, 'Kout, 0.53' (units are 1/h by dimensional analysis)
    limax <- log(2.16); label("Maximal inhibition parameter Imax on PWT loss (unitless)") # Section 3.3.2, 'Imax, 2.16' (estimated unconstrained > 1; reproduces Table S2 within 0.5%)
    lic50 <- log(0.16); label("Effect-site concentration at half-maximal inhibition IC50 (ng/mL)") # Section 3.3.2, 'IC50, 0.16 ng*mL-1'

    # Naive-pooled mean fit in Phoenix reports no IIV and no residual error;
    # residual SDs are fixed at zero so typical-value curves are reproduced exactly.
    addSd <- fixed(0); label("Additive residual SD on plasma concentration; not reported (ng/mL)") # not reported in Zhu 2022 Section 3.3.2
    addSd_PWT <- fixed(0); label("Additive residual SD on PWT; not reported (g)") # not reported in Zhu 2022 Section 3.3.2
  })

  model({
    ka <- exp(lka)
    vc <- exp(lvc)
    cl <- exp(lcl)
    ke0 <- exp(lke0)
    kin <- exp(lkin)
    kout <- exp(lkout)
    imax <- exp(limax)
    ic50 <- exp(lic50)

    kel <- cl / vc

    # Step 1: One-compartment IM PK model (Zhu 2022 Section 2.6.2)
    # Dosing in ug/kg and vc in L/kg yield Cc in ug/L = ng/mL
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    Cc <- central / vc

    # Step 4: Effect compartment linking plasma to effect site (Section 2.6.2)
    d/dt(effect) <- ke0 * (Cc - effect)

    # Step 4: Inhibitory-loss indirect response model for PWT (Section 2.6.2)
    # Drug-free steady-state baseline: E(0) = Kin / Kout = 1.21 / 0.53 = 2.283 g (Table S2: 2.28 g)
    d/dt(pwt) <- kin - kout * (1 - imax * effect / (effect + ic50)) * pwt
    pwt(0) <- kin / kout

    PWT <- pwt

    Cc ~ add(addSd)
    PWT ~ add(addSd_PWT)
  })
}
