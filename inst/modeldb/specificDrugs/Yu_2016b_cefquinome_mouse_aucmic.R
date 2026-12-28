Yu_2016b_cefquinome_mouse_aucmic <- function() {
  description <- paste(
    "Preclinical (mouse, lactating female CD-1; Staphylococcus aureus",
    "mastitis). Cefquinome mammary-gland-tissue PK/PD model of Yu 2016",
    "(Front Microbiol) driven by gland AUC0-24/MIC. A one-compartment",
    "model with no absorption phase (the WinNonlin 'one-compartment with",
    "non-absorption' model of Yu 2016 Table 1) describes cefquinome in",
    "gland tissue after intramammary infusion of a single gland: the dose",
    "enters the gland compartment directly and leaves it by first-order",
    "transfer to blood. The gland-tissue AUC accumulated over the first",
    "24 h of treatment (auc_0_24) divided by the MIC gives the PK/PD index,",
    "and the inhibitory sigmoid Emax model of Yu 2016 equation 3 (Table 2)",
    "gives the change in gland S. aureus count over the 24 h of treatment",
    "(dlog10cfu, log10 CFU per gland, positive = net growth). log_cfu adds",
    "that change to the mean pre-treatment burden of 7.28 log10 CFU per",
    "gland. Both PD outputs are the paper's 24 h endpoint and are meant to",
    "be read at t = 24 h after the first dose. The paper's own parameter",
    "names are inverted relative to the usual convention (its 'Emax' is",
    "the drug-free growth, its 'E0' the maximal kill); this file maps them",
    "onto the canonical e0 (effect at zero exposure) = +2.03 and emax",
    "(maximal drug effect) = -1.98 log10 CFU per gland without changing",
    "any value. Dosing amounts are ug PER GLAND (each gland is an",
    "independent unit; drug does not cross to the contralateral gland).",
    "The gland-tissue concentration Cc is in ug/g of gland. kel is ln(2)",
    "over the mean one-compartment half-life of Table 1 (12.66 h); the",
    "apparent gland volume, which the paper does not print, is the mean of",
    "dose / Cmax-MG over the four dose groups (Cmax-MG of a model without",
    "absorption is the back-extrapolated C0). MIC 0.5 ug/mL (S. aureus",
    "JP41 and the MIC90 of the bovine isolates). No between-animal",
    "variability or residual error was reported, so the model is",
    "typical-value only and addSd is held at 0. This is a different",
    "analysis from the plasma-driven Yu_2016_cefquinome_mouse_aucmic and",
    "Yu_2016_cefquinome_mouse_tmic (Yu 2016, PLoS One)."
  )
  reference <- paste(
    "Yu Y, Zhou YF, Li X, Chen MR, Qiao GL, Sun J, Liao XP, Liu YH. (2016).",
    "Dose assessment of cefquinome by pharmacokinetic/pharmacodynamic",
    "modeling in mouse model of Staphylococcus aureus mastitis.",
    "Front Microbiol 7:1595. doi:10.3389/fmicb.2016.01595.",
    sep = " "
  )
  vignette <- "Yu_2016b_cefquinome"
  units <- list(
    time = "h",
    dosing = "ug (cefquinome per gland)",
    concentration = "ug/g (gland-tissue cefquinome, Cc); log10 CFU per gland (log_cfu, dlog10cfu)"
  )

  paper_specific_compartments <- c("auc_0_24")

  compartmentData <- list(
    central = list(analyte = "cefquinome", units = "ug", specimen = "tissue", verified = TRUE),
    auc_0_24 = list(analyte = "cefquinome", units = "ug*h/g", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "mouse (CD-1, lactating female)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    weight_range = "35-45 g",
    sex_female_pct = 100,
    organism = paste(
      "Staphylococcus aureus JP41, a bovine mastitis isolate chosen at",
      "random from the 38 isolates of the authors' earlier study, of which",
      "the cefquinome MIC90 was 0.5 ug/mL (range 0.25-0.5 ug/mL); MIC of",
      "JP41 0.5 ug/mL"
    ),
    disease_state = paste(
      "Mouse model of S. aureus mastitis: lactating CD-1 mice, offspring",
      "(10-12 days old) removed 1-2 h before infusion into the L4 and R4",
      "abdominal glands; treatment started about 9 h after inoculation,",
      "at a mean burden of 7.28 log10 CFU per gland. Gland-tissue PK was",
      "measured in healthy lactating mice."
    ),
    dose_range = paste(
      "PK: single intramammary doses of 25, 50, 100 and 200 ug per gland",
      "into both L4 and R4 (5 mice, 10 glands, per dose). PD: 25-800 ug per",
      "gland every 8, 12 or 24 h for 24 h (3 mice, 6 glands, per regimen;",
      "21 regimens stated in Methods, 18 shown in Figure 2)"
    ),
    regions = "China (South China Agricultural University, Guangzhou)",
    notes = paste(
      "Gland tissue homogenised and assayed by HPLC (LOQ 50 ng/mL). PK",
      "fitted to the mean curve of each dose group in WinNonlin 5.2.1 with",
      "both NCA and a one-compartment model without absorption (Table 1).",
      "The PK/PD indices of the regimens were extrapolated by the authors",
      "from the single-dose PK. The sigmoid Emax fit of gland AUC0-24/MIC",
      "had R^2 = 0.7557. Published AUC0-24/MIC targets (h*mL/g): 2557.56",
      "for bacteriostasis, 4714.72 for a 1 log10 and 16571.55 for a 1.5",
      "log10 CFU per gland reduction."
    )
  )

  ini({
    # -----------------------------------------------------------------
    # Gland-tissue PK: one compartment, dose enters directly, first-order
    # elimination (transfer from gland tissue to blood)
    # -----------------------------------------------------------------
    lkel <- log(0.054751)
    label("First-order elimination rate constant from gland tissue kel (1/h)") # Table 1, one-compartment model, 'T1/2-MG (h)' Mean 12.66 +/- 0.69; kel = ln(2)/12.66 = 0.054751
    lvc <- log(0.99740)
    label("Apparent volume of distribution of one mammary gland (g)") # derived: Table 1 one-compartment 'Cmax-MG' 31.37, 63.49, 95.8, 146.92 at 25, 50, 100, 200 ug/gland; dose/C0 = 0.7969, 0.7875, 1.0438, 1.3613 g; mean 0.99740 g

    # Isolate MIC, a measured input to the index.
    mic <- fixed(0.5)
    label("Cefquinome MIC of S. aureus JP41 (ug/mL)") # Methods 'Bacterial strains': isolate JP41 of MIC equal to 0.5 ug/mL; MIC90 of the isolates 0.5 ug/mL

    # -----------------------------------------------------------------
    # Inhibitory sigmoid Emax on gland AUC0-24/MIC (equation 3, Table 2)
    # -----------------------------------------------------------------
    # Printed form: E = Emax - (Emax - E0) * Ce^N / (EC50^N + Ce^N), with
    # the paper's Emax the 24 h change in drug-free glands (+2.03) and its
    # E0 the change at maximal drug effect (-1.98). Canonical roles:
    #   e0   <- paper 'Log Emax' (effect at zero exposure)
    #   emax <- paper 'Log E0'   (maximal drug effect)
    # Both are signed log10 changes and stay on the natural scale.
    e0 <- 2.03
    label("Change in gland S. aureus count over 24 h without drug; per gland (log10 CFU)") # Table 2, 'Log Emax (log10CFU/gland)' = 2.03 +/- 0.23
    emax <- -1.98
    label("Change in gland S. aureus count over 24 h at maximal drug effect; per gland (log10 CFU)") # Table 2, 'Log E0 (log10CFU/gland)' = -1.98 +/- 0.20
    lec50 <- log(2483.88)
    label("Gland AUC0-24/MIC producing half the maximal effect EC50 (h*mL/g)") # Table 2, 'EC50 (h*mL/g)' = 2483.88 +/- 405.55
    lhill <- log(1.05)
    label("Hill coefficient N of the AUC0-24/MIC effect curve (unitless)") # Table 2, 'Slope (N)' = 1.05 +/- 0.17

    # Pre-treatment burden, a design input.
    log10_cfu0 <- fixed(7.28)
    label("Gland S. aureus burden at the start of treatment; per gland (log10 CFU)") # Figure 2 legend: mean initial bacterial load 7.28 log10CFU/gland (n = 6 glands); Discussion repeats 7.28

    addSd <- fixed(0)
    label("Additive residual SD on log_cfu; per gland (log10 CFU)") # not reported (R^2 only, Figure 3)
  })

  model({
    kel <- exp(lkel)
    vc <- exp(lvc)
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    d/dt(central) <- -kel * central
    # Gland-tissue cefquinome (ug/g of gland).
    Cc <- central / vc

    # Gland-tissue AUC over the first 24 h after the first dose; constant
    # after 24 h, so the index holds its 24 h value from then on.
    d/dt(auc_0_24) <- Cc * (t < 24)
    aucmic <- auc_0_24 / mic

    # Signed change in log10 CFU per gland over the 24 h of treatment:
    # e0 at zero exposure, approaching emax at high exposure.
    dlog10cfu <- e0 - (e0 - emax) * aucmic^hill / (aucmic^hill + ec50^hill)
    log_cfu <- log10_cfu0 + dlog10cfu
    log_cfu ~ add(addSd)
  })
}
