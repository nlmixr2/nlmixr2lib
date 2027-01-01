Amara_2013_pcna_ubiquitylation <- function() {
  description <- paste(
    "In vitro (yeast, Saccharomyces cerevisiae). QSP / systems biology.",
    "Mechanistic mass-action model of PCNA ubiquitylation in the Post",
    "Replication Repair (PRR) pathway after acute UV-C irradiation (Amara",
    "2013): 25 reactions among 23 nuclear molecular species. UV-induced DNA",
    "lesions stall the replication fork (PCNAon); the Rad18 dimer with",
    "ubiquitin-loaded Rad6 mono-ubiquitylates PCNA; Rad5 with ubiquitin-loaded",
    "Ubc13:Mms2 extends the K63 chain step-wise to di- and tri-ubiquitylated",
    "PCNA; each ubiquitylated isoform is switched off with ubiquitin",
    "recycling. Deterministic (mean-field) form of the authors' stochastic",
    "model, in molecules per nucleus, time in seconds; no IIV or residual",
    "error. Dose the UV-C dose (J/m^2) into `lesion`; f(lesion) converts it",
    "to DNA lesions per genome. Outputs are total (free plus enzyme-bound)",
    "mono-, di- and tri-ubiquitylated PCNA and their sum.",
    sep = " "
  )
  reference <- paste(
    "Amara F, Colombo R, Cazzaniga P, Pescini D, Csikasz-Nagy A,",
    "Falconi MM, Besozzi D, Plevani P.",
    "In vivo and in silico analysis of PCNA ubiquitylation in the activation",
    "of the Post Replication Repair pathway in S. cerevisiae.",
    "BMC Syst Biol. 2013;7:24. doi:10.1186/1752-0509-7-24.",
    "Reaction network and rate laws cross-checked against the authors'",
    "BioModels deposit BIOMD0000000475 (submission MODEL1211260000).",
    sep = " "
  )
  vignette <- "Amara_2013_pcna_ubiquitylation"
  units <- list(
    time = "s",
    dosing = "J/m^2 UV-C dose into `lesion` (f(lesion) converts it to DNA lesions per genome)",
    concentration = "molecules per nucleus"
  )
  dosing <- "lesion"

  # One state per molecular species of Table 3, ordered as BIOMD0000000475
  # (species_1 ... species_23). The paper's colon notation for complexes
  # (Rad18:Rad18:PCNAon) is spelled out with underscores; PCNAon:U, :U:U and
  # :U:U:U are pcna_mono_ub, pcna_di_ub and pcna_tri_ub.
  compartmentData <- local({
    analyte <- c(
      lesion = "UV-induced DNA lesions (CPD + 6-4 PP) not yet engaged by a replication fork (L)",
      pcna = "free PCNA homotrimer (PCNA)",
      pcna_on = "PCNA stalled at a DNA lesion (PCNAon)",
      rad18_dimer = "Rad18 homodimer (Rad18:Rad18)",
      rad18 = "Rad18 monomer (E3)",
      rad6 = "free Rad6 (E2)",
      rad6_ub = "ubiquitin-loaded Rad6 (Rad6:U)",
      ub = "free nuclear ubiquitin (U)",
      rad18_dimer_pcna_on = "Rad18:Rad18:PCNAon",
      rad18_dimer_pcna_on_rad6_ub = "Rad18:Rad18:PCNAon:Rad6:U",
      rad18_dimer_pcna_mono_ub = "Rad18:Rad18:PCNAon:U",
      pcna_mono_ub = "free mono-ubiquitylated PCNA (PCNAon:U)",
      rad5 = "free Rad5 (E3)",
      rad5_pcna_mono_ub = "Rad5:PCNAon:U",
      ubc13_ub_mms2 = "ubiquitin-loaded Ubc13:Mms2 (Ubc13:U:Mms2)",
      ubc13_ub_mms2_rad5_pcna_mono_ub = "Ubc13:U:Mms2:Rad5:PCNAon:U",
      rad5_pcna_di_ub = "Rad5:PCNAon:U:U",
      ubc13_mms2 = "free Ubc13:Mms2 complex (E2 + UEV)",
      pcna_di_ub = "free di-ubiquitylated PCNA (PCNAon:U:U)",
      ubc13_ub_mms2_rad5_pcna_di_ub = "Ubc13:U:Mms2:Rad5:PCNAon:U:U",
      rad5_pcna_tri_ub = "Rad5:PCNAon:U:U:U",
      pcna_tri_ub = "free tri-ubiquitylated PCNA (PCNAon:U:U:U)",
      pcna_off = "PCNA after ubiquitylation-signal switch-off (PCNAoff)"
    )
    Map(
      list,
      analyte = as.list(analyte),
      units = "molecules per nucleus",
      # Nuclear species of cultured yeast cells; no biological matrix.
      specimen = "not applicable",
      verified = TRUE
    )
  })
  paper_specific_compartments <- names(compartmentData)
  paper_specific_parameters <- c(
    "k_pcna_mono_ub_pcna_off",
    "k_pcna_di_ub_pcna_off",
    "k_pcna_tri_ub_pcna_off",
    "lesion_per_uv"
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (yeast, Saccharomyces cerevisiae DF5 background)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = paste(
      "Logarithmically growing S. cerevisiae cells (wild type, HIS6-POL30;",
      "rad14, doa4, ubp10 and ubp15 deletion strains for model-driven",
      "validation) plated on YPD and irradiated with acute UV-C (254 nm);",
      "cycloheximide (10 ug/mL) added after irradiation to stop protein",
      "synthesis and cell-cycle progression. No subjects (Amara 2013",
      "Methods, Table 1)."
    ),
    dose_range = paste(
      "No drug. Acute UV-C doses of 5, 10, 20, 30, 50 and 75 J/m^2,",
      "converted to 1001-15018 DNA lesions per genome by the linear",
      "regression y = 200.248 x (Amara 2013 Tables 4-5).",
      "Western-blot time courses 0-5 h after irradiation."
    ),
    regions = "Italy (University of Milan / Milano-Bicocca).",
    notes = paste(
      "Initial nuclear molecule numbers from yeast proteome databases,",
      "scaled to the 7% nuclear volume for proteins present in both",
      "nucleus and cytoplasm (Table 2). One rate constant (c16, chain",
      "extension kcat 3.0 /min) came from the literature; the others were",
      "manually tuned to the 5 J/m^2 time courses and corroborated at",
      "10 J/m^2. The authors simulated the network stochastically",
      "(tau-leaping, BioSimWare, means of 100 runs) and ran the",
      "deterministic version (LSODA) for the global sensitivity analysis",
      "(Additional file 3); this file is the deterministic version.",
      sep = " "
    )
  )

  ini({
    # Stochastic constants c1-c25 of Table 3 (Amara 2013), identical in
    # BIOMD0000000475. With a unit reaction volume, as in the deposit, each
    # becomes the deterministic constant of a mass-action rate in molecules:
    # a first-order constant is 1/s, a second-order constant
    # cell/(molecules*s). None was estimated with uncertainty, so all are
    # fixed().
    kon_pcna_lesion <- fixed(1.5e-8); label("PCNA + L -> PCNAon, lesion engagement (cell/(molecules*s))") # Table 3 reaction 1
    kon_rad18_dimer <- fixed(1e-2); label("Rad18 + Rad18 -> Rad18:Rad18, dimerisation (cell/(molecules*s))") # Table 3 reaction 2
    koff_rad18_dimer <- fixed(1e3); label("Rad18:Rad18 -> 2 Rad18, dimer dissociation (1/s)") # Table 3 reaction 3
    kon_rad6_ub <- fixed(2.5e-7); label("Rad6 + U -> Rad6:U, ubiquitin loading of Rad6 (cell/(molecules*s))") # Table 3 reaction 4
    kon_rad18_dimer_pcna_on <- fixed(1e5); label("PCNAon + Rad18:Rad18 -> Rad18:Rad18:PCNAon (cell/(molecules*s))") # Table 3 reaction 5
    koff_rad18_dimer_pcna_on <- fixed(1e3); label("Rad18:Rad18:PCNAon -> PCNAon + Rad18:Rad18 (1/s)") # Table 3 reaction 6
    kon_rad18_dimer_pcna_on_rad6_ub <- fixed(3.51e-2); label("Rad6:U + Rad18:Rad18:PCNAon -> Rad18:Rad18:PCNAon:Rad6:U (cell/(molecules*s))") # Table 3 reaction 7
    koff_rad18_dimer_pcna_on_rad6_ub <- fixed(1e-2); label("Rad18:Rad18:PCNAon:Rad6:U -> Rad6:U + Rad18:Rad18:PCNAon (1/s)") # Table 3 reaction 8
    kcat_pcna_mono_ub <- fixed(1e-2); label("Rad18:Rad18:PCNAon:Rad6:U -> Rad6 + Rad18:Rad18:PCNAon:U, mono-ubiquitylation (1/s)") # Table 3 reaction 9
    koff_rad18_dimer_pcna_mono_ub <- fixed(1); label("Rad18:Rad18:PCNAon:U -> Rad18:Rad18 + PCNAon:U (1/s)") # Table 3 reaction 10
    kon_ubc13_ub_mms2 <- fixed(1e5); label("Ubc13:Mms2 + U -> Ubc13:U:Mms2, ubiquitin loading (cell/(molecules*s))") # Table 3 reaction 11
    kon_rad5_pcna_mono_ub <- fixed(5e-6); label("PCNAon:U + Rad5 -> Rad5:PCNAon:U (cell/(molecules*s))") # Table 3 reaction 12
    koff_rad5_pcna_mono_ub <- fixed(5e-3); label("Rad5:PCNAon:U -> PCNAon:U + Rad5 (1/s)") # Table 3 reaction 13
    kon_ubc13_ub_mms2_rad5_pcna_mono_ub <- fixed(7.8e-2); label("Ubc13:U:Mms2 + Rad5:PCNAon:U -> Ubc13:U:Mms2:Rad5:PCNAon:U (cell/(molecules*s))") # Table 3 reaction 14
    koff_ubc13_ub_mms2_rad5_pcna_mono_ub <- fixed(1e-10); label("Ubc13:U:Mms2:Rad5:PCNAon:U -> Rad5:PCNAon:U + Ubc13:U:Mms2 (1/s)") # Table 3 reaction 15
    kcat_pcna_di_ub <- fixed(5e-2); label("Ubc13:U:Mms2:Rad5:PCNAon:U -> Ubc13:Mms2 + Rad5:PCNAon:U:U, di-ubiquitylation (1/s)") # Table 3 reaction 16 (kcat 3.0 /min = 0.05 /s, Methods 'Reaction constants')
    koff_rad5_pcna_di_ub <- fixed(7.5e-6); label("Rad5:PCNAon:U:U -> Rad5 + PCNAon:U:U (1/s)") # Table 3 reaction 17
    kon_rad5_pcna_di_ub <- fixed(5e-6); label("PCNAon:U:U + Rad5 -> Rad5:PCNAon:U:U (cell/(molecules*s))") # Table 3 reaction 18
    kon_ubc13_ub_mms2_rad5_pcna_di_ub <- fixed(7.8e-2); label("Ubc13:U:Mms2 + Rad5:PCNAon:U:U -> Ubc13:U:Mms2:Rad5:PCNAon:U:U (cell/(molecules*s))") # Table 3 reaction 19
    koff_ubc13_ub_mms2_rad5_pcna_di_ub <- fixed(1e-10); label("Ubc13:U:Mms2:Rad5:PCNAon:U:U -> Rad5:PCNAon:U:U + Ubc13:U:Mms2 (1/s)") # Table 3 reaction 20
    kcat_pcna_tri_ub <- fixed(5e-3); label("Ubc13:U:Mms2:Rad5:PCNAon:U:U -> Ubc13:Mms2 + Rad5:PCNAon:U:U:U, tri-ubiquitylation (1/s)") # Table 3 reaction 21
    koff_rad5_pcna_tri_ub <- fixed(5e-3); label("Rad5:PCNAon:U:U:U -> Rad5 + PCNAon:U:U:U (1/s)") # Table 3 reaction 22
    k_pcna_mono_ub_pcna_off <- fixed(3e-8); label("PCNAon:U -> U + PCNAoff, switch-off of mono-ubiquitylated PCNA (1/s)") # Table 3 reaction 23
    k_pcna_di_ub_pcna_off <- fixed(8e-4); label("PCNAon:U:U -> 2 U + PCNAoff, switch-off of di-ubiquitylated PCNA (1/s)") # Table 3 reaction 24
    k_pcna_tri_ub_pcna_off <- fixed(5e-3); label("PCNAon:U:U:U -> 3 U + PCNAoff, switch-off of tri-ubiquitylated PCNA (1/s)") # Table 3 reaction 25

    # UV dose -> number of DNA lesions per genome (Methods 'Number of DNA
    # lesions'): y = 200.248 x, the regression on the Table 4 data of
    # reference 65 retained by the chi-square cross-validation.
    lesion_per_uv <- fixed(200.248); label("DNA lesions per genome per unit UV-C dose (m^2/J)") # Methods 'Number of DNA lesions'; Table 5

    # Initial nuclear molecule numbers (Table 2, 'Nuclear amount' column).
    rbase_pcna <- fixed(7480); label("Initial free PCNA trimers (molecules/cell)") # Table 2 PCNA: 22440 monomers = 7480 trimers
    rbase_rad18 <- fixed(206); label("Initial Rad18 monomers (molecules/cell)") # Table 2 Rad18
    rbase_rad6 <- fixed(194); label("Initial nuclear Rad6 (molecules/cell)") # Table 2 Rad6: 2770 x 7% = 194
    rbase_rad5 <- fixed(1520); label("Initial Rad5 (molecules/cell)") # Table 2 Rad5
    rbase_ubc13_mms2 <- fixed(193); label("Initial nuclear Ubc13:Mms2 complex (molecules/cell)") # Table 2 footnote: min(Ubc13 628, Mms2 193) = 193
    rbase_ub <- fixed(8698); label("Initial free nuclear ubiquitin (molecules/cell)") # Table 2 Ubiquitin: 124260 x 7% = 8698
  })

  model({
    # Initial state (Table 2). Every other species starts at zero; lesions
    # enter as the UV dose through f(lesion).
    pcna(0) <- rbase_pcna
    rad18(0) <- rbase_rad18
    rad6(0) <- rbase_rad6
    rad5(0) <- rbase_rad5
    ubc13_mms2(0) <- rbase_ubc13_mms2
    ub(0) <- rbase_ub

    # Reaction rates (molecules per nucleus per second), mass action as in
    # BIOMD0000000475. The Rad18 dimerisation rate is c2 * rad18^2 with
    # stoichiometry 2, as deposited.
    r1 <- kon_pcna_lesion * pcna * lesion
    r2 <- kon_rad18_dimer * rad18^2
    r3 <- koff_rad18_dimer * rad18_dimer
    r4 <- kon_rad6_ub * rad6 * ub
    r5 <- kon_rad18_dimer_pcna_on * pcna_on * rad18_dimer
    r6 <- koff_rad18_dimer_pcna_on * rad18_dimer_pcna_on
    r7 <- kon_rad18_dimer_pcna_on_rad6_ub * rad6_ub * rad18_dimer_pcna_on
    r8 <- koff_rad18_dimer_pcna_on_rad6_ub * rad18_dimer_pcna_on_rad6_ub
    r9 <- kcat_pcna_mono_ub * rad18_dimer_pcna_on_rad6_ub
    r10 <- koff_rad18_dimer_pcna_mono_ub * rad18_dimer_pcna_mono_ub
    r11 <- kon_ubc13_ub_mms2 * ubc13_mms2 * ub
    r12 <- kon_rad5_pcna_mono_ub * pcna_mono_ub * rad5
    r13 <- koff_rad5_pcna_mono_ub * rad5_pcna_mono_ub
    r14 <- kon_ubc13_ub_mms2_rad5_pcna_mono_ub * ubc13_ub_mms2 * rad5_pcna_mono_ub
    r15 <- koff_ubc13_ub_mms2_rad5_pcna_mono_ub * ubc13_ub_mms2_rad5_pcna_mono_ub
    r16 <- kcat_pcna_di_ub * ubc13_ub_mms2_rad5_pcna_mono_ub
    r17 <- koff_rad5_pcna_di_ub * rad5_pcna_di_ub
    r18 <- kon_rad5_pcna_di_ub * pcna_di_ub * rad5
    r19 <- kon_ubc13_ub_mms2_rad5_pcna_di_ub * ubc13_ub_mms2 * rad5_pcna_di_ub
    r20 <- koff_ubc13_ub_mms2_rad5_pcna_di_ub * ubc13_ub_mms2_rad5_pcna_di_ub
    r21 <- kcat_pcna_tri_ub * ubc13_ub_mms2_rad5_pcna_di_ub
    r22 <- koff_rad5_pcna_tri_ub * rad5_pcna_tri_ub
    r23 <- k_pcna_mono_ub_pcna_off * pcna_mono_ub
    r24 <- k_pcna_di_ub_pcna_off * pcna_di_ub
    r25 <- k_pcna_tri_ub_pcna_off * pcna_tri_ub

    d/dt(lesion) <- -r1
    d/dt(pcna) <- -r1
    d/dt(pcna_on) <- r1 - r5 + r6
    d/dt(rad18_dimer) <- r2 - r3 - r5 + r6 + r10
    d/dt(rad18) <- -2 * r2 + 2 * r3
    d/dt(rad6) <- -r4 + r9
    d/dt(rad6_ub) <- r4 - r7 + r8
    d/dt(ub) <- -r4 - r11 + r23 + 2 * r24 + 3 * r25
    d/dt(rad18_dimer_pcna_on) <- r5 - r6 - r7 + r8
    d/dt(rad18_dimer_pcna_on_rad6_ub) <- r7 - r8 - r9
    d/dt(rad18_dimer_pcna_mono_ub) <- r9 - r10
    d/dt(pcna_mono_ub) <- r10 - r12 + r13 - r23
    d/dt(rad5) <- -r12 + r13 + r17 - r18 + r22
    d/dt(rad5_pcna_mono_ub) <- r12 - r13 - r14 + r15
    d/dt(ubc13_ub_mms2) <- r11 - r14 + r15 - r19 + r20
    d/dt(ubc13_ub_mms2_rad5_pcna_mono_ub) <- r14 - r15 - r16
    d/dt(rad5_pcna_di_ub) <- r16 - r17 + r18 - r19 + r20
    d/dt(ubc13_mms2) <- -r11 + r16 + r21
    d/dt(pcna_di_ub) <- r17 - r18 - r24
    d/dt(ubc13_ub_mms2_rad5_pcna_di_ub) <- r19 - r20 - r21
    d/dt(rad5_pcna_tri_ub) <- r21 - r22
    d/dt(pcna_tri_ub) <- r22 - r25
    d/dt(pcna_off) <- r23 + r24 + r25

    # UV-C dose (J/m^2) -> DNA lesions per genome.
    f(lesion) <- lesion_per_uv

    # Outputs (Additional file 5): each isoform summed over every complex
    # that carries it. pcna_ub_total is the paper's '#PCNA poly' curve
    # (Figure 6 caption: the sum of mono-, di- and tri-ubiquitylated PCNA).
    pcna_mono_total <- pcna_mono_ub + rad18_dimer_pcna_mono_ub +
      rad5_pcna_mono_ub + ubc13_ub_mms2_rad5_pcna_mono_ub
    pcna_di_total <- pcna_di_ub + rad5_pcna_di_ub +
      ubc13_ub_mms2_rad5_pcna_di_ub
    pcna_tri_total <- pcna_tri_ub + rad5_pcna_tri_ub
    pcna_ub_total <- pcna_mono_total + pcna_di_total + pcna_tri_total
  })
}
