Johnson_2020_mmp_absorption <- function() {
  description <- paste(
    "Mechanistic GI dissolution and motility PK (Multiple Moving Plug, MMP).",
    "Three-plug spherical Noyes-Whitney dissolution model coupled to smooth",
    "sigmoidal gastric emptying and linear two-compartment systemic",
    "disposition for a hypothetical drug with nifedipine-like parameters",
    "(Johnson 2020). An oral solid dose enters depot and is distributed across",
    "three independent moving fluid plugs (80 mL each; 240 mL total) with",
    "plug-specific dose fractions and gastric-emptying onset times (default",
    "0, 15, and 30 min). Within each plug, spherical particles dissolve at a",
    "shrinking-radius diffusion-layer rate (diffusion-layer thickness capped",
    "at 30 um) into the plug lumen; absorption into central turns on via a",
    "smooth 1-min cosine transition from ka_st = 0 in the stomach to",
    "ka = 0.07 1/min in the small intestine, scaled by presystemic",
    "bioavailability F = 0.5. Defaults reproduce Figure 2 (2.4 mg split",
    "equally as 0.8 mg per plug, 1 um diameter); changing dpart to 10 um",
    "reproduces Figure 3, setting frac_plug1 = 0 and frac_plug2 = frac_plug3",
    "= 0.5 reproduces Figure 4, and setting all three onset times to 0 min",
    "reproduces the single-plug reference in Figure 5. Deterministic",
    "simulation framework: no inter-individual or residual variability."
  )
  reference <- paste(
    "Johnson KC. Mechanistic modeling of gastrointestinal motility with",
    "integrated dissolution for simulating drug absorption. ADMET & DMPK.",
    "2020;8(3):314-324. doi:10.5599/admet.829. PMID 35300303; PMCID",
    "PMC8915602. Equations 1-8 and Tables 1-4 of the article; diffusion-layer",
    "thickness cap (0.003 cm) and exact gastric-emptying transition formula",
    "from the author's Visual Basic code",
    "(https://intellipharm.com/wp-content/uploads/2020/04/mmp.txt).",
    sep = " "
  )
  vignette <- "Johnson_2020_mmp_absorption"
  paper_specific_parameters <- c(
    "ttrans",
    "tonset_plug1",
    "tonset_plug2",
    "tonset_plug3",
    "dpart",
    "vplug"
  )

  units <- list(time = "min", dosing = "mg", concentration = "ug/mL")
  dosing <- c("depot")

  # Per-plug cumulative-dissolved bookkeeping states (diss_plug1..3) and
  # per-plug GI luminal dissolved-drug pools (lumen_plug1..3) are specific to
  # this multiple moving plug dissolution model.
  paper_specific_compartments <- c(
    "diss_plug1",
    "diss_plug2",
    "diss_plug3",
    "lumen_plug1",
    "lumen_plug2",
    "lumen_plug3"
  )

  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "hypothetical drug (nifedipine-like)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE,
      notes = "Total undissolved solid oral drug in the GI tract; receives the oral dose (default 2.4 mg)."
    ),
    diss_plug1 = list(
      analyte = "hypothetical drug (nifedipine-like)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE,
      notes = "Cumulative solid drug mass dissolved in GI fluid plug 1 (bookkeeping state for spherical particle shrinkage)."
    ),
    diss_plug2 = list(
      analyte = "hypothetical drug (nifedipine-like)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE,
      notes = "Cumulative solid drug mass dissolved in GI fluid plug 2 (bookkeeping state for spherical particle shrinkage)."
    ),
    diss_plug3 = list(
      analyte = "hypothetical drug (nifedipine-like)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE,
      notes = "Cumulative solid drug mass dissolved in GI fluid plug 3 (bookkeeping state for spherical particle shrinkage)."
    ),
    lumen_plug1 = list(
      analyte = "hypothetical drug (nifedipine-like)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE,
      notes = "Dissolved drug mass X_d1 in GI fluid plug 1 (Table 1 Eq. 2)."
    ),
    lumen_plug2 = list(
      analyte = "hypothetical drug (nifedipine-like)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE,
      notes = "Dissolved drug mass X_d2 in GI fluid plug 2 (Table 1 Eq. 2)."
    ),
    lumen_plug3 = list(
      analyte = "hypothetical drug (nifedipine-like)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE,
      notes = "Dissolved drug mass X_d3 in GI fluid plug 3 (Table 1 Eq. 2)."
    ),
    central = list(
      analyte = "hypothetical drug (nifedipine-like)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE,
      notes = "Total drug mass Y_1T in the plasma compartment summed across all plugs (Table 1 Eqs. 3 and 6); Cc = central / (vc_kg * bw) * 1000."
    ),
    peripheral1 = list(
      analyte = "hypothetical drug (nifedipine-like)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE,
      notes = "Total drug mass Y_2T in the tissue compartment summed across all plugs (Table 1 Eq. 4)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 0L,
    n_studies = 0L,
    age_range = "Not applicable (deterministic simulation framework)",
    weight_range = "Not applicable (70 kg reference body mass)",
    weight_median = "70 kg",
    sex_female_pct = NA_real_,
    race_ethnicity = "Not applicable",
    disease_state = "Not applicable (healthy adult reference GI physiology; 240 mL fasted water intake)",
    dose_range = "2.4 mg oral single dose split across 3 fluid plugs (0.8/0.8/0.8 mg in Figs. 2-3; 0/1.2/1.2 mg in Fig. 4) or 1 plug (2.4 mg in Fig. 5)",
    regions = "Not applicable",
    notes = paste(
      "No patients or clinical subjects were studied. Deterministic",
      "mechanistic simulation study for a hypothetical drug with",
      "physicochemical and systemic PK parameters similar to nifedipine",
      "(Table 2, p. 315 and 317; Johnson 2003 [Ref. 12])."
    )
  )

  ini({
    # Systemic two-compartment PK and body mass (Table 2, p. 317; mmp.txt)
    lcl     <- fixed(log(4));      label("Weight-normalized systemic clearance (mL/min/kg)") # Table 2: clearance = 4 mL/min/kg; mmp.txt cl = 4
    lvc     <- fixed(log(600));    label("Weight-normalized central volume of distribution (mL/kg)") # Table 2: volume of distribution = 600 mL/kg; mmp.txt vd = 600
    lk12    <- fixed(log(0.03));   label("Central-to-peripheral distribution rate constant (1/min)") # Table 2: k12 = 0.03 min^-1; mmp.txt k12 = 0.03
    lk21    <- fixed(log(0.01));   label("Peripheral-to-central distribution rate constant (1/min)") # Table 2: k21 = 0.01 min^-1; mmp.txt k21 = 0.01
    lfdepot <- fixed(log(0.5));    label("Presystemic bioavailability factor (fraction)") # Table 2: bioavailability factor = 0.5; mmp.txt ba = 0.5
    bw      <- fixed(70);          label("Reference body mass (kg)") # Table 2: body mass = 70 kg; mmp.txt w = 70

    # Absorption rate constant and gastric-emptying transition (p. 316-317, Tables 3-4, mmp.txt)
    lka          <- fixed(log(0.07)); label("Small-intestinal absorption rate constant (1/min)") # p. 317: ka_j transitioned to 0.07 min^-1 in the duodenum; mmp.txt kav = 0.07
    ka_st        <- fixed(0);         label("Gastric absorption rate constant before emptying (1/min)") # p. 316-317, Table 3: k_ajst = 0 in the stomach; mmp.txt kav(j,1) = 0
    ttrans       <- fixed(1);         label("Duration of smooth sigmoidal gastric-emptying transition (min)") # p. 317: transition time assumed to be 1 min; mmp.txt kat(j,3) - kat(j,2) = 1
    tonset_plug1 <- fixed(0);         label("Gastric-emptying onset time for plug 1 (min)") # Table 4: plug 1 onset = 0 min; mmp.txt kat(1,1) = 0
    tonset_plug2 <- fixed(15);        label("Gastric-emptying onset time for plug 2 (min)") # Table 4: plug 2 onset = 15 min; mmp.txt kat(2,2) = 15
    tonset_plug3 <- fixed(30);        label("Gastric-emptying onset time for plug 3 (min)") # Table 4: plug 3 onset = 30 min; mmp.txt kat(3,2) = 30

    # Dissolution physicochemistry and plug-level configuration (Tables 2 and 4, p. 316, mmp.txt)
    csol        <- fixed(0.01);        label("Aqueous drug solubility in GI plug fluid (mg/mL)") # Table 2: drug solubility = 0.01 mg/mL; mmp.txt Cs = 0.01
    density_particle        <- fixed(1.3);         label("Solid drug particle density (g/cm^3)") # Table 2: drug density = 1.3 g/cm^3; mmp.txt p = 1300 mg/cm^3
    ldiffusion_coefficient     <- fixed(log(0.0003)); label("Drug diffusion coefficient (cm^2/min)") # Table 2: diffusion coefficient = 0.0003 cm^2/min; mmp.txt d = 0.0003
    lthickness_diffusion_layer       <- fixed(log(0.003));  label("Maximum diffusion-layer thickness cap (cm)") # mmp.txt: dlt = 0.003 cm (30 um; Hintz and Johnson 1989 [Ref. 7])
    dpart      <- fixed(1);           label("Initial spherical drug particle diameter (um)") # Table 4: Fig. 2 and 4 = 1 um (Fig. 3 = 10 um); mmp.txt dmean = 0.0001 cm
    vplug      <- fixed(80);          label("Fluid volume per moving GI plug (mL)") # p. 316 and Table 2: 240 mL / 3 plugs = 80 mL; mmp.txt V(k) = 240/np
    frac_plug1 <- fixed(1 / 3);       label("Fraction of oral dose in plug 1 (fraction)") # Table 4 Figs. 2-3: 0.8 / 2.4 mg = 1/3 (0 in Fig. 4); mmp.txt 1/np
    frac_plug2 <- fixed(1 / 3);       label("Fraction of oral dose in plug 2 (fraction)") # Table 4 Figs. 2-3: 0.8 / 2.4 mg = 1/3 (0.5 in Fig. 4); mmp.txt 1/np
    frac_plug3 <- fixed(1 / 3);       label("Fraction of oral dose in plug 3 (fraction)") # Table 4 Figs. 2-3: 0.8 / 2.4 mg = 1/3 (0.5 in Fig. 4); mmp.txt 1/np
  })

  model({
    # 1. Derived systemic and physicochemical parameters
    cl_kg <- exp(lcl)
    vc_kg <- exp(lvc)
    k12   <- exp(lk12)
    k21   <- exp(lk21)
    fbio  <- exp(lfdepot)
    ka_si <- exp(lka)
    diffusion_coefficient <- exp(ldiffusion_coefficient)
    thickness_diffusion_layer   <- exp(lthickness_diffusion_layer)

    kel <- cl_kg / vc_kg
    vc  <- vc_kg * bw

    # Convert particle diameter (um) to initial radius (cm) and density
    # from g/cm^3 (Table 2) to mg/cm^3 (Table 1 Eq. 1; mmp.txt p = 1300)
    r0     <- dpart * 1e-4 / 2
    rho_mg <- density_particle * 1000

    # 2. Total oral solid mass dosed so far (mg) and spherical Noyes-Whitney
    # dissolution rate per plug (Table 1 Eq. 1; mmp.txt Sub eq).
    # When instantaneous particle radius rt <= hdl (30 um), h_j = rt and
    # X_o^(1/3) * X_s^(2/3) / (h_j * r0) simplifies to X_o^(2/3) * X_s^(1/3) / r0^2,
    # avoiding 0/0 as X_s -> 0.
    mdose <- depot + diss_plug1 + diss_plug2 + diss_plug3

    x0_1 <- frac_plug1 * mdose
    xs_1 <- x0_1 - diss_plug1
    if (xs_1 < 0) xs_1 <- 0
    cs_diff1 <- csol - lumen_plug1 / vplug
    rdiss1 <- 0
    if (x0_1 > 0 && xs_1 > 1e-12) {
      rt_1 <- r0 * (xs_1 / x0_1)^(1 / 3)
      if (rt_1 <= thickness_diffusion_layer) {
        rdiss1 <- 3 * diffusion_coefficient * x0_1^(2 / 3) * xs_1^(1 / 3) / (rho_mg * r0^2) * cs_diff1
      } else {
        rdiss1 <- 3 * diffusion_coefficient * x0_1^(1 / 3) * xs_1^(2 / 3) / (rho_mg * thickness_diffusion_layer * r0) * cs_diff1
      }
    }

    x0_2 <- frac_plug2 * mdose
    xs_2 <- x0_2 - diss_plug2
    if (xs_2 < 0) xs_2 <- 0
    cs_diff2 <- csol - lumen_plug2 / vplug
    rdiss2 <- 0
    if (x0_2 > 0 && xs_2 > 1e-12) {
      rt_2 <- r0 * (xs_2 / x0_2)^(1 / 3)
      if (rt_2 <= thickness_diffusion_layer) {
        rdiss2 <- 3 * diffusion_coefficient * x0_2^(2 / 3) * xs_2^(1 / 3) / (rho_mg * r0^2) * cs_diff2
      } else {
        rdiss2 <- 3 * diffusion_coefficient * x0_2^(1 / 3) * xs_2^(2 / 3) / (rho_mg * thickness_diffusion_layer * r0) * cs_diff2
      }
    }

    x0_3 <- frac_plug3 * mdose
    xs_3 <- x0_3 - diss_plug3
    if (xs_3 < 0) xs_3 <- 0
    cs_diff3 <- csol - lumen_plug3 / vplug
    rdiss3 <- 0
    if (x0_3 > 0 && xs_3 > 1e-12) {
      rt_3 <- r0 * (xs_3 / x0_3)^(1 / 3)
      if (rt_3 <= thickness_diffusion_layer) {
        rdiss3 <- 3 * diffusion_coefficient * x0_3^(2 / 3) * xs_3^(1 / 3) / (rho_mg * r0^2) * cs_diff3
      } else {
        rdiss3 <- 3 * diffusion_coefficient * x0_3^(1 / 3) * xs_3^(2 / 3) / (rho_mg * thickness_diffusion_layer * r0) * cs_diff3
      }
    }

    # 3. Smooth sigmoidal (cosine) gastric-emptying transition of ka_j from
    # stomach (ka_st) to small intestine (ka_si) over ttrans minutes (Table 3
    # Eq. 8 as implemented in mmp.txt).
    tdose <- tad(depot)
    if (is.na(tdose)) tdose <- -1

    ka1 <- ka_st
    if (tdose >= tonset_plug1 + ttrans) {
      ka1 <- ka_si
    } else if (tdose > tonset_plug1) {
      ka1 <- ka_st + (ka_si - ka_st) / 2 * (1 - cos(pi * (tdose - tonset_plug1) / ttrans))
    }

    ka2 <- ka_st
    if (tdose >= tonset_plug2 + ttrans) {
      ka2 <- ka_si
    } else if (tdose > tonset_plug2) {
      ka2 <- ka_st + (ka_si - ka_st) / 2 * (1 - cos(pi * (tdose - tonset_plug2) / ttrans))
    }

    ka3 <- ka_st
    if (tdose >= tonset_plug3 + ttrans) {
      ka3 <- ka_si
    } else if (tdose > tonset_plug3) {
      ka3 <- ka_st + (ka_si - ka_st) / 2 * (1 - cos(pi * (tdose - tonset_plug3) / ttrans))
    }

    # 4. Coupled ODE system (Table 1 Eqs. 1-4 and 6)
    d/dt(depot)       <- -(rdiss1 + rdiss2 + rdiss3)
    d/dt(diss_plug1)  <- rdiss1
    d/dt(diss_plug2)  <- rdiss2
    d/dt(diss_plug3)  <- rdiss3
    d/dt(lumen_plug1) <- rdiss1 - ka1 * lumen_plug1
    d/dt(lumen_plug2) <- rdiss2 - ka2 * lumen_plug2
    d/dt(lumen_plug3) <- rdiss3 - ka3 * lumen_plug3
    d/dt(central)     <- (ka1 * lumen_plug1 + ka2 * lumen_plug2 + ka3 * lumen_plug3) * fbio -
      (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 5. Plasma concentration (ug/mL): mg / mL * 1000 = ug/mL (Table 1 Eq. 7; mmp.txt; Figs. 2-6)
    Cc <- central / vc * 1000
  })
}
