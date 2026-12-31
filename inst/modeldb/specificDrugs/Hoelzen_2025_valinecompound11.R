Hoelzen_2025_valinecompound11 <- function() {
  description <- paste(
    "Preclinical (mouse). Combined prodrug-parent population PK model for the",
    "valine-compound #11 prodrug and its cleaved active parent compound #11",
    "(5-chloro-2-hydroxy-N-(4-(trifluoromethyl)phenyl)benzamide, a niclosamide",
    "analog) in male C57BL/6 mice given single IV or oral doses (NONMEM 7.5.0,",
    "FOCE-I). Each analyte is linear two-compartment with first-order oral",
    "absorption; the valine conjugate occupies the unsuffixed canonical",
    "compartments and compound #11 the niclosamide_cmp11-suffixed compartments.",
    "A fraction Fm of the prodrug's central clearance is routed into the",
    "compound #11 central compartment as the metabolite-formation flux",
    "(Kmet = Fm * Kel), the remainder (1 - Fm) is eliminated. Amounts are molar",
    "(umol) so the prodrug-to-parent conversion is 1:1. IIV (log-normal) and the",
    "proportional residual error were used in the fit but their magnitudes are",
    "not reported; they are carried as fixed(0) with no inter-individual",
    "variability."
  )
  reference <- "Hoelzen L, Sondhi AK, Hyatt DC, et al. Valine-Niclosamide for Treatment of Androgen Receptor Splice Variant-Positive Hepatocellular Carcinoma. Cancers (Basel). 2025;17(15):2535. doi:10.3390/cancers17152535"
  vignette <- "Hoelzen_2025_valine_niclosamide"
  units <- list(time = "h", dosing = "umol", concentration = "umol/L")

  compartmentData <- list(
    depot = list(analyte = "valine-compound #11", units = "umol", specimen = "administration site", verified = TRUE),
    central = list(analyte = "valine-compound #11", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "valine-compound #11", units = "umol", specimen = "plasma", verified = TRUE),
    depot_niclosamide_cmp11 = list(
      analyte = "compound #11",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    central_niclosamide_cmp11 = list(analyte = "compound #11", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral1_niclosamide_cmp11 = list(analyte = "compound #11", units = "umol", specimen = "plasma", verified = TRUE)
  )

  # Prodrug dosed IV (central) or orally (depot); parent dosed IV
  # (central_niclosamide_cmp11) or orally (depot_niclosamide_cmp11) in a separate cohort.
  dosing <- c("depot", "central", "depot_niclosamide_cmp11", "central_niclosamide_cmp11")

  population <- list(
    species = "mouse (male C57BL/6)",
    n_subjects = 12L,
    n_studies = 1L,
    disease_state = "Healthy male C57BL/6 mice (preclinical PK)",
    dose_range = "Single IV (valine-compound #11 2.9 mg/kg; compound #11 2 mg/kg) or oral (valine-compound #11 56.18 mg/kg; compound #11 40 mg/kg) at molar-equivalent doses; mouse body weight ~30 g",
    regions = "In-life study and LC/MS bioanalysis at Charles River Laboratories (Wilmington, MA, USA)",
    notes = "Combined model fit jointly to valine-compound #11 (prodrug) plasma data and compound #11 (parent) plasma data, the latter from both in vivo cleavage of the prodrug and a separate parent-dosed cohort. Section 2.12, Figure 7, Figure S11. Fm = 0.393 (39% converted). V2 of the prodrug central compartment is fit at 0.000195 L (0.195 mL), giving very fast prodrug kinetics (Kel = 32.4 1/h); reproduced as published."
  )

  ini({
    # Valine-compound #11 (prodrug), Figure S11B Theta table. Molar (umol) amounts.
    lka <- log(0.19) # Figure S11B Theta 6 KAVCmp11 = 0.19 1/h (RSE 5%)
    label("Valine-compound #11 absorption rate constant Ka (1/h)")
    lcl <- log(0.00632) # Figure S11B Theta 1 CLVCmp11 = 0.00632 L/h (RSE 12%)
    label("Valine-compound #11 clearance CL (L/h)")
    lvc <- log(0.000195) # Figure S11B Theta 2 V2VCmp11 = 0.000195 L (RSE 5%)
    label("Valine-compound #11 central volume V2 (L)")
    lvp <- fixed(log(0.00597)) # Figure S11B Theta 4 V3VCmp11 = 0.00597 L (fixed, no RSE)
    label("Valine-compound #11 peripheral volume V3 (L)")
    lq <- fixed(log(0.00705)) # Figure S11B Theta 5 Q1 = 0.00705 L/h (fixed, no RSE)
    label("Valine-compound #11 intercompartmental clearance Q1 (L/h)")
    lfdepot <- fixed(log(0.00645)) # Figure S11B Theta 12 B1 = 0.00645 (fixed, no RSE)
    label("Valine-compound #11 oral bioavailability B1 (fraction)")
    fm <- 0.393 # Figure S11B Theta 3 FM = 0.393 (RSE 11%); fraction of prodrug converted to compound #11
    label("Fraction of valine-compound #11 metabolized to compound #11 (fraction)")

    # Compound #11 (parent), Figure S11B Theta table.
    lka_niclosamide_cmp11 <- log(1.52) # Figure S11B Theta 11 KACmp11 = 1.52 1/h (RSE 5%)
    label("Compound #11 absorption rate constant Ka (1/h)")
    lcl_niclosamide_cmp11 <- log(0.119) # Figure S11B Theta 7 CLCmp11 = 0.119 L/h (RSE 30%)
    label("Compound #11 clearance CLp (L/h)")
    lvc_niclosamide_cmp11 <- log(0.0172) # Figure S11B Theta 8 V4Cmp11 = 0.0172 L (RSE 20%)
    label("Compound #11 central volume V4 (L)")
    lvp_niclosamide_cmp11 <- fixed(log(0.0165)) # Figure S11B Theta 9 V5Cmp11 = 0.0165 L (fixed, no RSE)
    label("Compound #11 peripheral volume V5 (L)")
    lq_niclosamide_cmp11 <- fixed(log(0.0128)) # Figure S11B Theta 10 Q2 = 0.0128 L/h (fixed, no RSE)
    label("Compound #11 intercompartmental clearance Q2 (L/h)")
    lfdepot_niclosamide_cmp11 <- fixed(log(0.245)) # Figure S11B Theta 13 B2 = 0.245 (fixed, no RSE)
    label("Compound #11 oral bioavailability B2 (fraction)")

    # Residual error: Section 2.12 states a proportional error model; the
    # magnitude (sigma) is not reported. Carried as fixed(0).
    propSd <- fixed(0) # Section 2.12: proportional RUV, magnitude not reported
    label("Proportional residual SD, valine-compound #11; not reported (fraction)")
    propSd_niclosamide_cmp11 <- fixed(0) # Section 2.12: proportional RUV, magnitude not reported
    label("Proportional residual SD, compound #11; not reported (fraction)")
  })

  model({
    # Valine-compound #11 (prodrug) disposition
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)
    # Compound #11 (parent) disposition
    kam <- exp(lka_niclosamide_cmp11)
    clm <- exp(lcl_niclosamide_cmp11)
    vcm <- exp(lvc_niclosamide_cmp11)
    vpm <- exp(lvp_niclosamide_cmp11)
    qm <- exp(lq_niclosamide_cmp11)

    kel <- cl / vc # prodrug total elimination rate constant (Kel = CL/V2)
    k23 <- q / vc
    k32 <- q / vp
    kelm <- clm / vcm
    k45 <- qm / vcm
    k54 <- qm / vpm
    kmet <- fm * kel # metabolite-formation flux fraction (Kmet = Fm * Kel)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k23 * central + k32 * peripheral1
    d/dt(peripheral1) <- k23 * central - k32 * peripheral1
    d/dt(depot_niclosamide_cmp11) <- -kam * depot_niclosamide_cmp11
    d/dt(central_niclosamide_cmp11) <- kam * depot_niclosamide_cmp11 + kmet * central -
      kelm * central_niclosamide_cmp11 - k45 * central_niclosamide_cmp11 + k54 * peripheral1_niclosamide_cmp11
    d/dt(peripheral1_niclosamide_cmp11) <- k45 * central_niclosamide_cmp11 - k54 * peripheral1_niclosamide_cmp11

    f(depot) <- exp(lfdepot)
    f(depot_niclosamide_cmp11) <- exp(lfdepot_niclosamide_cmp11)

    Cc <- central / vc
    Cc_niclosamide_cmp11 <- central_niclosamide_cmp11 / vcm

    Cc ~ prop(propSd)
    Cc_niclosamide_cmp11 ~ prop(propSd_niclosamide_cmp11)
  })
}
