Hoelzen_2025_valinecompound7 <- function() {
  description <- paste(
    "Preclinical (mouse). Combined prodrug-parent population PK model for the",
    "valine-compound #7 prodrug and its cleaved active parent compound #7",
    "(5-chloro-N-(2-chloro-4-(trifluoromethyl)phenyl)-2-hydroxybenzamide, a",
    "niclosamide analog) in male C57BL/6 mice given single IV or oral doses",
    "(NONMEM 7.5.0, FOCE-I). Each analyte is linear two-compartment with",
    "first-order oral absorption; the valine conjugate occupies the unsuffixed",
    "canonical compartments and compound #7 the niclosamide_cmp7-suffixed",
    "compartments. A fraction Fm of the prodrug's central clearance is routed",
    "into the compound #7 central compartment as the metabolite-formation flux",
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
    depot = list(analyte = "valine-compound #7", units = "umol", specimen = "administration site", verified = TRUE),
    central = list(analyte = "valine-compound #7", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "valine-compound #7", units = "umol", specimen = "plasma", verified = TRUE),
    depot_niclosamide_cmp7 = list(
      analyte = "compound #7",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    central_niclosamide_cmp7 = list(analyte = "compound #7", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral1_niclosamide_cmp7 = list(analyte = "compound #7", units = "umol", specimen = "plasma", verified = TRUE)
  )

  # Prodrug dosed IV (central) or orally (depot); parent dosed IV
  # (central_niclosamide_cmp7) or orally (depot_niclosamide_cmp7) in a separate cohort.
  dosing <- c("depot", "central", "depot_niclosamide_cmp7", "central_niclosamide_cmp7")

  population <- list(
    species = "mouse (male C57BL/6)",
    n_subjects = 12L,
    n_studies = 1L,
    disease_state = "Healthy male C57BL/6 mice (preclinical PK)",
    dose_range = "Single IV (valine-compound #7 2.77 mg/kg; compound #7 2 mg/kg) or oral (valine-compound #7 55.49 mg/kg; compound #7 40 mg/kg) at molar-equivalent doses; mouse body weight ~30 g",
    regions = "In-life study and LC/MS bioanalysis at Charles River Laboratories (Wilmington, MA, USA)",
    notes = "Combined model fit jointly to valine-compound #7 (prodrug) plasma data and compound #7 (parent) plasma data, the latter from both in vivo cleavage of the prodrug and a separate parent-dosed cohort. Section 2.12, Figure 7, Figure S10. Fm = 0.25 (25% converted)."
  )

  ini({
    # Valine-compound #7 (prodrug), Figure S10B Theta table. Molar (umol) amounts.
    lka <- log(0.182) # Figure S10B Theta 6 KAVCmp7 = 0.182 1/h (RSE 3%)
    label("Valine-compound #7 absorption rate constant Ka (1/h)")
    lcl <- log(0.0358) # Figure S10B Theta 1 CLVCmp7 = 0.0358 L/h (RSE 35%)
    label("Valine-compound #7 clearance CL (L/h)")
    lvc <- log(0.00678) # Figure S10B Theta 2 V2VCmp7 = 0.00678 L (RSE 9%)
    label("Valine-compound #7 central volume V2 (L)")
    lvp <- log(0.0523) # Figure S10B Theta 4 V3VCmp7 = 0.0523 L (RSE 6%)
    label("Valine-compound #7 peripheral volume V3 (L)")
    lq <- fixed(log(0.0233)) # Figure S10B Theta 5 Q1 = 0.0233 L/h (fixed, no RSE)
    label("Valine-compound #7 intercompartmental clearance Q1 (L/h)")
    lfdepot <- log(0.817) # Figure S10B Theta 12 B1 = 0.817 (RSE 3%)
    label("Valine-compound #7 oral bioavailability B1 (fraction)")
    fm <- 0.25 # Figure S10B Theta 3 FM = 0.25 (RSE 18%); fraction of prodrug converted to compound #7
    label("Fraction of valine-compound #7 metabolized to compound #7 (fraction)")

    # Compound #7 (parent), Figure S10B Theta table.
    lka_niclosamide_cmp7 <- log(0.679) # Figure S10B Theta 11 KACmp7 = 0.679 1/h (RSE 11%)
    label("Compound #7 absorption rate constant Ka (1/h)")
    lcl_niclosamide_cmp7 <- log(0.166) # Figure S10B Theta 7 CLCmp7 = 0.166 L/h (RSE 34%)
    label("Compound #7 clearance CLp (L/h)")
    lvc_niclosamide_cmp7 <- log(0.0139) # Figure S10B Theta 8 V4Cmp7 = 0.0139 L (RSE 8%)
    label("Compound #7 central volume V4 (L)")
    lvp_niclosamide_cmp7 <- log(0.121) # Figure S10B Theta 9 V5Cmp7 = 0.121 L (RSE 17%)
    label("Compound #7 peripheral volume V5 (L)")
    lq_niclosamide_cmp7 <- fixed(log(0.026)) # Figure S10B Theta 10 Q2 = 0.026 L/h (fixed, no RSE)
    label("Compound #7 intercompartmental clearance Q2 (L/h)")
    lfdepot_niclosamide_cmp7 <- log(0.446) # Figure S10B Theta 13 B2 = 0.446 (RSE 11%)
    label("Compound #7 oral bioavailability B2 (fraction)")

    # Residual error: Section 2.12 states a proportional error model; the
    # magnitude (sigma) is not reported. Carried as fixed(0).
    propSd <- fixed(0) # Section 2.12: proportional RUV, magnitude not reported
    label("Proportional residual SD, valine-compound #7; not reported (fraction)")
    propSd_niclosamide_cmp7 <- fixed(0) # Section 2.12: proportional RUV, magnitude not reported
    label("Proportional residual SD, compound #7; not reported (fraction)")
  })

  model({
    # Valine-compound #7 (prodrug) disposition
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)
    # Compound #7 (parent) disposition
    kam <- exp(lka_niclosamide_cmp7)
    clm <- exp(lcl_niclosamide_cmp7)
    vcm <- exp(lvc_niclosamide_cmp7)
    vpm <- exp(lvp_niclosamide_cmp7)
    qm <- exp(lq_niclosamide_cmp7)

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
    d/dt(depot_niclosamide_cmp7) <- -kam * depot_niclosamide_cmp7
    d/dt(central_niclosamide_cmp7) <- kam * depot_niclosamide_cmp7 + kmet * central -
      kelm * central_niclosamide_cmp7 - k45 * central_niclosamide_cmp7 + k54 * peripheral1_niclosamide_cmp7
    d/dt(peripheral1_niclosamide_cmp7) <- k45 * central_niclosamide_cmp7 - k54 * peripheral1_niclosamide_cmp7

    f(depot) <- exp(lfdepot)
    f(depot_niclosamide_cmp7) <- exp(lfdepot_niclosamide_cmp7)

    Cc <- central / vc
    Cc_niclosamide_cmp7 <- central_niclosamide_cmp7 / vcm

    Cc ~ prop(propSd)
    Cc_niclosamide_cmp7 ~ prop(propSd_niclosamide_cmp7)
  })
}
