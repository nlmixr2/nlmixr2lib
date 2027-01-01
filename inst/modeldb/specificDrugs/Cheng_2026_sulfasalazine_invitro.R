Cheng_2026_sulfasalazine_invitro <- function() {
  description <- paste0(
    "In vitro (pooled human fecal homogenate). Michaelis-Menten enzyme-kinetic ",
    "model of the gut-bacterial azoreductase cleavage of sulfasalazine into its ",
    "two metabolites, sulfapyridine and mesalamine (5-aminosalicylic acid), ",
    "measured by incubating sulfasalazine (5-5000 uM) in 1% w/v pooled human ",
    "fecal homogenate. The paper fits a standard Michaelis-Menten velocity ",
    "v = Vmax * [S] / (Km + [S]) separately to each product's formation rate: ",
    "sulfapyridine Vmax 650.5 pmol/min/mg feces, Km 3648 uM; mesalamine ",
    "Vmax 200.9 pmol/min/mg feces, Km 1605 uM. Azo-bond cleavage is ",
    "stoichiometrically 1:1:1 (one sulfasalazine -> one sulfapyridine + one ",
    "mesalamine), so sulfapyridine formation is the stoichiometric marker of ",
    "cleavage and drives substrate depletion here; the lower apparent mesalamine ",
    "formation rate is carried with its own measured kinetics as a net-of-",
    "instability apparent rate. This is the paper's own bench measurement ",
    "(Figure S1). The whole-body Simcyp PBPK models of sulfasalazine, ",
    "sulfapyridine and mesalamine that consume these in vitro kinetics, and the ",
    "in vitro-to-colon bacterial-count scaling (x0.47) that feeds them, are NOT ",
    "extracted: that layer is the Simcyp ADAM absorption plus full-PBPK platform, ",
    "whose GI transit, regional permeability and organ physiology are not printed ",
    "in the paper (the supplement deposits Simcyp .wksz workspaces, not portable ",
    "equations). See the vignette's Scope section."
  )
  reference <- paste(
    "Cheng L, Chen J, Alluri A, Chen S, Kamath M, Ryu H, Khan B, Shen D,",
    "Nguyen M. Translational Modeling of Gut Microbiome-Mediated Drug",
    "Metabolism: A Case Example of Sulfasalazine. CPT Pharmacometrics Syst",
    "Pharmacol. 2026. doi:10.1002/psp4.70246. PMID: 41948819. PMCID:",
    "PMC13274740. In vitro Michaelis-Menten Vmax and Km for sulfapyridine and",
    "mesalamine formation: Results, 'In Vitro Kinetics of Sulfasalazine",
    "Metabolism', and Figure S1. Incubation design and substrate range:",
    "Materials and methods, 'In Vitro Sulfasalazine Kinetic Evaluation Using",
    "Fresh Feces'. Azo cleavage stoichiometry (equimolar sulfapyridine and",
    "mesalamine): Results and Discussion. The x0.47 colon-to-fecal",
    "bacterial-count scaling to in vivo luminal metabolism: Results, 'Bacteria",
    "Count in Human Colon and Fecal Samples', and Methods, 'Gut",
    "Microbiome-Mediated Drug Metabolism In Vitro In Vivo Extrapolation'.",
    sep = " "
  )
  vignette <- "Cheng_2026_sulfasalazine_invitro"
  units <- list(
    time = "min",
    dosing = "uM (sulfasalazine concentration placed into the incubation at time 0)",
    concentration = "uM"
  )

  # The "dose" of this static in vitro system is the sulfasalazine concentration
  # spiked into the fecal-homogenate incubation at time zero, so the dosing
  # target is the substrate state itself, not `depot` or `central`. Same
  # convention as Hyland_2008_maraviroc_hlm.R and Smith_2022_pah_competitive_metabolism.R.
  dosing <- c("sulfasalazine")

  # A fecal-homogenate incubation has no body compartments. Following the in
  # vitro convention of Hyland_2008_maraviroc_hlm.R, each chemical species in the
  # incubation is a state named after the species itself. `sulfapyridine` and
  # `mesalamine` are the two azoreductase cleavage products; they are the
  # metabolites the paper tracks, not registered PK compartments.
  paper_specific_compartments <- c("sulfasalazine", "sulfapyridine", "mesalamine")

  # Incubation-system constant, specific to this fecal-homogenate assay; not a
  # registered PK parameter stem.
  paper_specific_parameters <- c("feces_conc")

  compartmentData <- list(
    sulfasalazine = list(
      analyte = "sulfasalazine",
      units = "uM",
      specimen = "administration site",
      verified = TRUE
    ),
    sulfapyridine = list(
      analyte = "sulfapyridine (azoreductase cleavage product)",
      units = "uM",
      specimen = "not applicable",
      verified = TRUE
    ),
    mesalamine = list(
      analyte = "mesalamine / 5-aminosalicylic acid (azoreductase cleavage product)",
      units = "uM",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (pooled human fecal homogenate)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    system = paste(
      "Fresh fecal samples from four healthy donors pooled under anaerobic",
      "conditions and suspended in autoclaved YCFA (yeast extract, casein",
      "hydrolysate, fatty acids) growth medium at 1% w/v (10 mg feces/mL)"
    ),
    temperature = "37 C",
    kinetic_incubation = paste(
      "Sulfasalazine serially diluted in DMSO; 2.5 uL added to 97.5 uL fecal",
      "homogenate in triplicate; incubated aerobically on a shaker at 37 C for",
      "20 min before protein crash with ice-cold acetonitrile"
    ),
    concentration_range = "5 to 5000 uM sulfasalazine for the kinetic characterisation",
    assay = "LC-MS/MS with sulfasalazine-d4 and mesalamine-d3 stable-isotope internal standards",
    disease_state = "not applicable (in vitro)",
    notes = paste(
      "Azoreductase cleaves the sulfasalazine azo bond stoichiometrically into",
      "one sulfapyridine and one mesalamine; the paper reports distinct apparent",
      "Michaelis-Menten parameters for the two products' formation, the lower",
      "mesalamine Vmax reflecting concurrent 5-ASA instability / further",
      "microbial metabolism in the fecal matrix.",
      "A separate time-course turnover experiment (Supporting Information:",
      "two donors, 100x-diluted slurry, single 100 uM sulfasalazine, sampled",
      "0-240 min) confirmed turnover was measurable over time but used a",
      "different protein basis, so its rates are not directly comparable to the",
      "kinetic parameters carried here.",
      "To translate the fecal kinetics to the colon lumen in vivo the authors",
      "scaled Vmax by the geometric-mean colon-to-fecal bacterial-count ratio of",
      "0.47 (from nine healthy subjects) and converted units; that scaled colon",
      "Vmax is an input to the Simcyp platform model and is documented in the",
      "vignette rather than encoded here."
    )
  )

  ini({
    # --- Michaelis-Menten characterisation of sulfapyridine formation -------
    # Fit to formation rate versus sulfasalazine concentration (5-5000 uM) in
    # 1% w/v pooled human fecal homogenate; Figure S1 and Results text.
    vmax_sulfapyridine <- fixed(650.5)
    label("Maximum velocity of sulfapyridine formation; per mg feces (pmol/min/mg)") # Results, 'In Vitro Kinetics of Sulfasalazine Metabolism'; Abstract; Figure S1
    km_sulfapyridine <- fixed(3648)
    label("Michaelis constant for sulfapyridine formation (uM)") # Results, 'In Vitro Kinetics of Sulfasalazine Metabolism'; Abstract; Figure S1

    # --- Michaelis-Menten characterisation of mesalamine formation ----------
    vmax_mesalamine <- fixed(200.9)
    label("Maximum velocity of mesalamine formation; per mg feces (pmol/min/mg)") # Results, 'In Vitro Kinetics of Sulfasalazine Metabolism'; Abstract; Figure S1
    km_mesalamine <- fixed(1605)
    label("Michaelis constant for mesalamine formation (uM)") # Results, 'In Vitro Kinetics of Sulfasalazine Metabolism'; Abstract; Figure S1

    # --- In vitro incubation condition --------------------------------------
    # 1% w/v fecal homogenate = 10 mg feces/mL; converts the per-mg-feces
    # velocities to a volumetric concentration rate.
    feces_conc <- fixed(10)
    label("Fecal-homogenate concentration in the incubation, 1% w/v (mg/mL)") # Materials and methods, 'In Vitro Sulfasalazine Kinetic Evaluation Using Fresh Feces'
  })

  model({
    # Per-mg-feces formation velocities (pmol/min/mg feces) -- the quantities
    # plotted against sulfasalazine concentration in Figure S1.
    vsulfapyridine <- vmax_sulfapyridine * sulfasalazine /
      (km_sulfapyridine + sulfasalazine)
    vmesalamine <- vmax_mesalamine * sulfasalazine /
      (km_mesalamine + sulfasalazine)

    # Intrinsic clearances (low-concentration limit Vmax/Km, pmol/min/mg/uM).
    clint_sulfapyridine <- vmax_sulfapyridine / km_sulfapyridine
    clint_mesalamine <- vmax_mesalamine / km_mesalamine

    # Volumetric rates (uM/min). A per-mg-feces velocity (pmol/min/mg) times the
    # fecal concentration (mg/mL) gives pmol/mL/min; 1 pmol/mL is 1 nmol/L is
    # 0.001 uM, which is the entire content of the 0.001 factor.
    rate_sulfapyridine <- vsulfapyridine * feces_conc * 0.001
    rate_mesalamine <- vmesalamine * feces_conc * 0.001

    # Substrate depletion is driven by the azoreductase cleavage, for which
    # sulfapyridine is the 1:1 stoichiometric marker. Mesalamine is carried with
    # its own measured apparent formation rate (lower, net of 5-ASA instability),
    # so it is not subtracted from the substrate a second time. See the
    # vignette's Assumptions and deviations section.
    d/dt(sulfasalazine) <- -rate_sulfapyridine
    d/dt(sulfapyridine) <- rate_sulfapyridine
    d/dt(mesalamine) <- rate_mesalamine
  })
}
