AlZubi_2020_doxorubicin_implant_qsp <- function() {
  description <- "QSP. In silico (generic 2-cm spherical solid tumour; literature parameters, no fitted data). Spatially resolved PK/PD model of a doxorubicin-loaded dual-release implant placed at the centre of a solid tumour after incomplete radiofrequency (thermal) ablation (Al-Zu'bi 2020). The implant (radius 1.5 mm) releases doxorubicin by a biexponential burst + sustained first-order law into a spherically symmetric tissue made of a thermally ablated core (no vasculature, no viable cells; radius fabl x 10 mm), a viable tumour rim (the 'risk region'; to 10 mm) and a 5-mm normal-tissue shell. In each region, free extracellular doxorubicin diffuses, is carried by the steady-state interstitial fluid flow (Darcy's law with Starling microvascular filtration and normal-tissue lymphatic drainage), binds reversibly to interstitial albumin (bound doxorubicin also diffuses and is convected), is lost through the microvessels (and lymphatics in normal tissue) and is taken up by tumour cells by saturable influx/efflux. The intracellular concentration kills tumour cells (Emax) on top of logistic growth. The authors solved the PDEs in COMSOL (finite elements); here the radial PDE is discretised by the method of lines into 133 spherical shells of graded width (finest, 0.05 mm, at the implant surface and across the 7.5-10.5 mm band holding the ablation and tumour/normal interfaces), states <species>_slab<k> with shell 1 at the implant surface. Shells 1-102 lie inside the tumour (to 10 mm) and carry intracellular drug and tumour-cell density; shells 103-133 are normal tissue. The steady-state interstitial pressure is evaluated in closed form. fabl sets the ablated fraction of the tumour radius (0.9 or 0.8 in the paper, 0 for no ablation; fabl must put the ablation boundary on a shell face, i.e. a multiple of 0.005 between 0.75 and 1, or 0). Dosing: give the loaded amount M0 (mg) as two simultaneous records into depot (burst) and depot2 (sustained); f() splits it. No variability: the model is fully predictive."
  reference <- paste(
    "Al-Zu'bi M, Mohan A. (2020). Modelling of combination therapy using",
    "implantable anticancer drug delivery with thermal ablation in solid tumor.",
    "Sci Rep 10:19366. doi:10.1038/s41598-020-76123-0."
  )
  vignette <- "AlZubi_2020_doxorubicin_implant"
  units <- list(
    time = "h",
    dosing = "mg (doxorubicin loaded in the implant; one record into depot and one into depot2, see description)",
    concentration = "kg/m^3 (= mg/mL) for extracellular free and bound doxorubicin (per tissue volume, as in the paper); ng/10^5 cells for intracellular doxorubicin; 10^5 cells/m^3 for tumour-cell density; Pa for interstitial fluid pressure"
  )
  dosing <- c("depot", "depot2")
  paper_specific_compartments <- c("released")
  paper_specific_parameters <- c("lhydraulic_conductivity_tumor")

  compartmentData <- list(
    depot = list(
      analyte = "doxorubicin (implant, burst-release fraction)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    depot2 = list(
      analyte = "doxorubicin (implant, sustained-release fraction)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    released = list(
      analyte = "doxorubicin, cumulative amount released from the implant",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),

    free_slab1 = list(
      analyte = "free extracellular doxorubicin, radial shell 1 (centre 1.525 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab1 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 1 (centre 1.525 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab1 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 1 (centre 1.525 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab1 = list(
      analyte = "viable tumour-cell density, radial shell 1 (centre 1.525 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab2 = list(
      analyte = "free extracellular doxorubicin, radial shell 2 (centre 1.575 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab2 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 2 (centre 1.575 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab2 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 2 (centre 1.575 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab2 = list(
      analyte = "viable tumour-cell density, radial shell 2 (centre 1.575 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab3 = list(
      analyte = "free extracellular doxorubicin, radial shell 3 (centre 1.625 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab3 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 3 (centre 1.625 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab3 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 3 (centre 1.625 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab3 = list(
      analyte = "viable tumour-cell density, radial shell 3 (centre 1.625 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab4 = list(
      analyte = "free extracellular doxorubicin, radial shell 4 (centre 1.675 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab4 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 4 (centre 1.675 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab4 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 4 (centre 1.675 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab4 = list(
      analyte = "viable tumour-cell density, radial shell 4 (centre 1.675 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab5 = list(
      analyte = "free extracellular doxorubicin, radial shell 5 (centre 1.725 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab5 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 5 (centre 1.725 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab5 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 5 (centre 1.725 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab5 = list(
      analyte = "viable tumour-cell density, radial shell 5 (centre 1.725 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab6 = list(
      analyte = "free extracellular doxorubicin, radial shell 6 (centre 1.775 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab6 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 6 (centre 1.775 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab6 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 6 (centre 1.775 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab6 = list(
      analyte = "viable tumour-cell density, radial shell 6 (centre 1.775 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab7 = list(
      analyte = "free extracellular doxorubicin, radial shell 7 (centre 1.825 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab7 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 7 (centre 1.825 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab7 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 7 (centre 1.825 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab7 = list(
      analyte = "viable tumour-cell density, radial shell 7 (centre 1.825 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab8 = list(
      analyte = "free extracellular doxorubicin, radial shell 8 (centre 1.875 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab8 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 8 (centre 1.875 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab8 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 8 (centre 1.875 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab8 = list(
      analyte = "viable tumour-cell density, radial shell 8 (centre 1.875 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab9 = list(
      analyte = "free extracellular doxorubicin, radial shell 9 (centre 1.925 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab9 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 9 (centre 1.925 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab9 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 9 (centre 1.925 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab9 = list(
      analyte = "viable tumour-cell density, radial shell 9 (centre 1.925 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab10 = list(
      analyte = "free extracellular doxorubicin, radial shell 10 (centre 1.975 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab10 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 10 (centre 1.975 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab10 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 10 (centre 1.975 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab10 = list(
      analyte = "viable tumour-cell density, radial shell 10 (centre 1.975 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab11 = list(
      analyte = "free extracellular doxorubicin, radial shell 11 (centre 2.025 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab11 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 11 (centre 2.025 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab11 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 11 (centre 2.025 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab11 = list(
      analyte = "viable tumour-cell density, radial shell 11 (centre 2.025 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab12 = list(
      analyte = "free extracellular doxorubicin, radial shell 12 (centre 2.075 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab12 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 12 (centre 2.075 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab12 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 12 (centre 2.075 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab12 = list(
      analyte = "viable tumour-cell density, radial shell 12 (centre 2.075 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab13 = list(
      analyte = "free extracellular doxorubicin, radial shell 13 (centre 2.125 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab13 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 13 (centre 2.125 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab13 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 13 (centre 2.125 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab13 = list(
      analyte = "viable tumour-cell density, radial shell 13 (centre 2.125 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab14 = list(
      analyte = "free extracellular doxorubicin, radial shell 14 (centre 2.175 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab14 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 14 (centre 2.175 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab14 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 14 (centre 2.175 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab14 = list(
      analyte = "viable tumour-cell density, radial shell 14 (centre 2.175 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab15 = list(
      analyte = "free extracellular doxorubicin, radial shell 15 (centre 2.225 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab15 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 15 (centre 2.225 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab15 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 15 (centre 2.225 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab15 = list(
      analyte = "viable tumour-cell density, radial shell 15 (centre 2.225 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab16 = list(
      analyte = "free extracellular doxorubicin, radial shell 16 (centre 2.275 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab16 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 16 (centre 2.275 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab16 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 16 (centre 2.275 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab16 = list(
      analyte = "viable tumour-cell density, radial shell 16 (centre 2.275 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab17 = list(
      analyte = "free extracellular doxorubicin, radial shell 17 (centre 2.325 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab17 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 17 (centre 2.325 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab17 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 17 (centre 2.325 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab17 = list(
      analyte = "viable tumour-cell density, radial shell 17 (centre 2.325 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab18 = list(
      analyte = "free extracellular doxorubicin, radial shell 18 (centre 2.375 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab18 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 18 (centre 2.375 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab18 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 18 (centre 2.375 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab18 = list(
      analyte = "viable tumour-cell density, radial shell 18 (centre 2.375 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab19 = list(
      analyte = "free extracellular doxorubicin, radial shell 19 (centre 2.425 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab19 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 19 (centre 2.425 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab19 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 19 (centre 2.425 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab19 = list(
      analyte = "viable tumour-cell density, radial shell 19 (centre 2.425 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab20 = list(
      analyte = "free extracellular doxorubicin, radial shell 20 (centre 2.475 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab20 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 20 (centre 2.475 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab20 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 20 (centre 2.475 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab20 = list(
      analyte = "viable tumour-cell density, radial shell 20 (centre 2.475 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab21 = list(
      analyte = "free extracellular doxorubicin, radial shell 21 (centre 2.55 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab21 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 21 (centre 2.55 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab21 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 21 (centre 2.55 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab21 = list(
      analyte = "viable tumour-cell density, radial shell 21 (centre 2.55 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab22 = list(
      analyte = "free extracellular doxorubicin, radial shell 22 (centre 2.65 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab22 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 22 (centre 2.65 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab22 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 22 (centre 2.65 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab22 = list(
      analyte = "viable tumour-cell density, radial shell 22 (centre 2.65 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab23 = list(
      analyte = "free extracellular doxorubicin, radial shell 23 (centre 2.75 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab23 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 23 (centre 2.75 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab23 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 23 (centre 2.75 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab23 = list(
      analyte = "viable tumour-cell density, radial shell 23 (centre 2.75 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab24 = list(
      analyte = "free extracellular doxorubicin, radial shell 24 (centre 2.85 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab24 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 24 (centre 2.85 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab24 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 24 (centre 2.85 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab24 = list(
      analyte = "viable tumour-cell density, radial shell 24 (centre 2.85 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab25 = list(
      analyte = "free extracellular doxorubicin, radial shell 25 (centre 2.95 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab25 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 25 (centre 2.95 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab25 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 25 (centre 2.95 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab25 = list(
      analyte = "viable tumour-cell density, radial shell 25 (centre 2.95 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab26 = list(
      analyte = "free extracellular doxorubicin, radial shell 26 (centre 3.05 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab26 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 26 (centre 3.05 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab26 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 26 (centre 3.05 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab26 = list(
      analyte = "viable tumour-cell density, radial shell 26 (centre 3.05 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab27 = list(
      analyte = "free extracellular doxorubicin, radial shell 27 (centre 3.15 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab27 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 27 (centre 3.15 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab27 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 27 (centre 3.15 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab27 = list(
      analyte = "viable tumour-cell density, radial shell 27 (centre 3.15 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab28 = list(
      analyte = "free extracellular doxorubicin, radial shell 28 (centre 3.25 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab28 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 28 (centre 3.25 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab28 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 28 (centre 3.25 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab28 = list(
      analyte = "viable tumour-cell density, radial shell 28 (centre 3.25 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab29 = list(
      analyte = "free extracellular doxorubicin, radial shell 29 (centre 3.35 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab29 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 29 (centre 3.35 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab29 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 29 (centre 3.35 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab29 = list(
      analyte = "viable tumour-cell density, radial shell 29 (centre 3.35 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab30 = list(
      analyte = "free extracellular doxorubicin, radial shell 30 (centre 3.45 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab30 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 30 (centre 3.45 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab30 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 30 (centre 3.45 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab30 = list(
      analyte = "viable tumour-cell density, radial shell 30 (centre 3.45 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab31 = list(
      analyte = "free extracellular doxorubicin, radial shell 31 (centre 3.625 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab31 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 31 (centre 3.625 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab31 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 31 (centre 3.625 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab31 = list(
      analyte = "viable tumour-cell density, radial shell 31 (centre 3.625 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab32 = list(
      analyte = "free extracellular doxorubicin, radial shell 32 (centre 3.875 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab32 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 32 (centre 3.875 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab32 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 32 (centre 3.875 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab32 = list(
      analyte = "viable tumour-cell density, radial shell 32 (centre 3.875 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab33 = list(
      analyte = "free extracellular doxorubicin, radial shell 33 (centre 4.125 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab33 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 33 (centre 4.125 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab33 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 33 (centre 4.125 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab33 = list(
      analyte = "viable tumour-cell density, radial shell 33 (centre 4.125 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab34 = list(
      analyte = "free extracellular doxorubicin, radial shell 34 (centre 4.375 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab34 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 34 (centre 4.375 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab34 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 34 (centre 4.375 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab34 = list(
      analyte = "viable tumour-cell density, radial shell 34 (centre 4.375 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab35 = list(
      analyte = "free extracellular doxorubicin, radial shell 35 (centre 4.625 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab35 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 35 (centre 4.625 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab35 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 35 (centre 4.625 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab35 = list(
      analyte = "viable tumour-cell density, radial shell 35 (centre 4.625 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab36 = list(
      analyte = "free extracellular doxorubicin, radial shell 36 (centre 4.875 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab36 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 36 (centre 4.875 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab36 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 36 (centre 4.875 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab36 = list(
      analyte = "viable tumour-cell density, radial shell 36 (centre 4.875 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab37 = list(
      analyte = "free extracellular doxorubicin, radial shell 37 (centre 5.125 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab37 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 37 (centre 5.125 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab37 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 37 (centre 5.125 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab37 = list(
      analyte = "viable tumour-cell density, radial shell 37 (centre 5.125 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab38 = list(
      analyte = "free extracellular doxorubicin, radial shell 38 (centre 5.375 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab38 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 38 (centre 5.375 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab38 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 38 (centre 5.375 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab38 = list(
      analyte = "viable tumour-cell density, radial shell 38 (centre 5.375 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab39 = list(
      analyte = "free extracellular doxorubicin, radial shell 39 (centre 5.625 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab39 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 39 (centre 5.625 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab39 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 39 (centre 5.625 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab39 = list(
      analyte = "viable tumour-cell density, radial shell 39 (centre 5.625 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab40 = list(
      analyte = "free extracellular doxorubicin, radial shell 40 (centre 5.875 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab40 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 40 (centre 5.875 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab40 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 40 (centre 5.875 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab40 = list(
      analyte = "viable tumour-cell density, radial shell 40 (centre 5.875 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab41 = list(
      analyte = "free extracellular doxorubicin, radial shell 41 (centre 6.125 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab41 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 41 (centre 6.125 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab41 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 41 (centre 6.125 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab41 = list(
      analyte = "viable tumour-cell density, radial shell 41 (centre 6.125 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab42 = list(
      analyte = "free extracellular doxorubicin, radial shell 42 (centre 6.375 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab42 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 42 (centre 6.375 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab42 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 42 (centre 6.375 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab42 = list(
      analyte = "viable tumour-cell density, radial shell 42 (centre 6.375 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab43 = list(
      analyte = "free extracellular doxorubicin, radial shell 43 (centre 6.55 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab43 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 43 (centre 6.55 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab43 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 43 (centre 6.55 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab43 = list(
      analyte = "viable tumour-cell density, radial shell 43 (centre 6.55 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab44 = list(
      analyte = "free extracellular doxorubicin, radial shell 44 (centre 6.65 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab44 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 44 (centre 6.65 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab44 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 44 (centre 6.65 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab44 = list(
      analyte = "viable tumour-cell density, radial shell 44 (centre 6.65 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab45 = list(
      analyte = "free extracellular doxorubicin, radial shell 45 (centre 6.75 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab45 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 45 (centre 6.75 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab45 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 45 (centre 6.75 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab45 = list(
      analyte = "viable tumour-cell density, radial shell 45 (centre 6.75 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab46 = list(
      analyte = "free extracellular doxorubicin, radial shell 46 (centre 6.85 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab46 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 46 (centre 6.85 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab46 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 46 (centre 6.85 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab46 = list(
      analyte = "viable tumour-cell density, radial shell 46 (centre 6.85 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab47 = list(
      analyte = "free extracellular doxorubicin, radial shell 47 (centre 6.95 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab47 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 47 (centre 6.95 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab47 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 47 (centre 6.95 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab47 = list(
      analyte = "viable tumour-cell density, radial shell 47 (centre 6.95 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab48 = list(
      analyte = "free extracellular doxorubicin, radial shell 48 (centre 7.05 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab48 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 48 (centre 7.05 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab48 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 48 (centre 7.05 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab48 = list(
      analyte = "viable tumour-cell density, radial shell 48 (centre 7.05 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab49 = list(
      analyte = "free extracellular doxorubicin, radial shell 49 (centre 7.15 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab49 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 49 (centre 7.15 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab49 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 49 (centre 7.15 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab49 = list(
      analyte = "viable tumour-cell density, radial shell 49 (centre 7.15 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab50 = list(
      analyte = "free extracellular doxorubicin, radial shell 50 (centre 7.25 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab50 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 50 (centre 7.25 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab50 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 50 (centre 7.25 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab50 = list(
      analyte = "viable tumour-cell density, radial shell 50 (centre 7.25 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab51 = list(
      analyte = "free extracellular doxorubicin, radial shell 51 (centre 7.35 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab51 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 51 (centre 7.35 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab51 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 51 (centre 7.35 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab51 = list(
      analyte = "viable tumour-cell density, radial shell 51 (centre 7.35 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab52 = list(
      analyte = "free extracellular doxorubicin, radial shell 52 (centre 7.45 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab52 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 52 (centre 7.45 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab52 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 52 (centre 7.45 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab52 = list(
      analyte = "viable tumour-cell density, radial shell 52 (centre 7.45 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab53 = list(
      analyte = "free extracellular doxorubicin, radial shell 53 (centre 7.525 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab53 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 53 (centre 7.525 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab53 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 53 (centre 7.525 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab53 = list(
      analyte = "viable tumour-cell density, radial shell 53 (centre 7.525 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab54 = list(
      analyte = "free extracellular doxorubicin, radial shell 54 (centre 7.575 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab54 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 54 (centre 7.575 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab54 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 54 (centre 7.575 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab54 = list(
      analyte = "viable tumour-cell density, radial shell 54 (centre 7.575 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab55 = list(
      analyte = "free extracellular doxorubicin, radial shell 55 (centre 7.625 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab55 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 55 (centre 7.625 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab55 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 55 (centre 7.625 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab55 = list(
      analyte = "viable tumour-cell density, radial shell 55 (centre 7.625 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab56 = list(
      analyte = "free extracellular doxorubicin, radial shell 56 (centre 7.675 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab56 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 56 (centre 7.675 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab56 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 56 (centre 7.675 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab56 = list(
      analyte = "viable tumour-cell density, radial shell 56 (centre 7.675 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab57 = list(
      analyte = "free extracellular doxorubicin, radial shell 57 (centre 7.725 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab57 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 57 (centre 7.725 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab57 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 57 (centre 7.725 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab57 = list(
      analyte = "viable tumour-cell density, radial shell 57 (centre 7.725 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab58 = list(
      analyte = "free extracellular doxorubicin, radial shell 58 (centre 7.775 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab58 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 58 (centre 7.775 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab58 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 58 (centre 7.775 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab58 = list(
      analyte = "viable tumour-cell density, radial shell 58 (centre 7.775 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab59 = list(
      analyte = "free extracellular doxorubicin, radial shell 59 (centre 7.825 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab59 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 59 (centre 7.825 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab59 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 59 (centre 7.825 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab59 = list(
      analyte = "viable tumour-cell density, radial shell 59 (centre 7.825 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab60 = list(
      analyte = "free extracellular doxorubicin, radial shell 60 (centre 7.875 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab60 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 60 (centre 7.875 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab60 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 60 (centre 7.875 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab60 = list(
      analyte = "viable tumour-cell density, radial shell 60 (centre 7.875 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab61 = list(
      analyte = "free extracellular doxorubicin, radial shell 61 (centre 7.925 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab61 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 61 (centre 7.925 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab61 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 61 (centre 7.925 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab61 = list(
      analyte = "viable tumour-cell density, radial shell 61 (centre 7.925 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab62 = list(
      analyte = "free extracellular doxorubicin, radial shell 62 (centre 7.975 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab62 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 62 (centre 7.975 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab62 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 62 (centre 7.975 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab62 = list(
      analyte = "viable tumour-cell density, radial shell 62 (centre 7.975 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab63 = list(
      analyte = "free extracellular doxorubicin, radial shell 63 (centre 8.025 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab63 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 63 (centre 8.025 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab63 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 63 (centre 8.025 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab63 = list(
      analyte = "viable tumour-cell density, radial shell 63 (centre 8.025 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab64 = list(
      analyte = "free extracellular doxorubicin, radial shell 64 (centre 8.075 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab64 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 64 (centre 8.075 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab64 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 64 (centre 8.075 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab64 = list(
      analyte = "viable tumour-cell density, radial shell 64 (centre 8.075 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab65 = list(
      analyte = "free extracellular doxorubicin, radial shell 65 (centre 8.125 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab65 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 65 (centre 8.125 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab65 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 65 (centre 8.125 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab65 = list(
      analyte = "viable tumour-cell density, radial shell 65 (centre 8.125 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab66 = list(
      analyte = "free extracellular doxorubicin, radial shell 66 (centre 8.175 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab66 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 66 (centre 8.175 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab66 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 66 (centre 8.175 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab66 = list(
      analyte = "viable tumour-cell density, radial shell 66 (centre 8.175 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab67 = list(
      analyte = "free extracellular doxorubicin, radial shell 67 (centre 8.225 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab67 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 67 (centre 8.225 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab67 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 67 (centre 8.225 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab67 = list(
      analyte = "viable tumour-cell density, radial shell 67 (centre 8.225 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab68 = list(
      analyte = "free extracellular doxorubicin, radial shell 68 (centre 8.275 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab68 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 68 (centre 8.275 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab68 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 68 (centre 8.275 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab68 = list(
      analyte = "viable tumour-cell density, radial shell 68 (centre 8.275 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab69 = list(
      analyte = "free extracellular doxorubicin, radial shell 69 (centre 8.325 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab69 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 69 (centre 8.325 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab69 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 69 (centre 8.325 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab69 = list(
      analyte = "viable tumour-cell density, radial shell 69 (centre 8.325 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab70 = list(
      analyte = "free extracellular doxorubicin, radial shell 70 (centre 8.375 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab70 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 70 (centre 8.375 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab70 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 70 (centre 8.375 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab70 = list(
      analyte = "viable tumour-cell density, radial shell 70 (centre 8.375 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab71 = list(
      analyte = "free extracellular doxorubicin, radial shell 71 (centre 8.425 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab71 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 71 (centre 8.425 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab71 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 71 (centre 8.425 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab71 = list(
      analyte = "viable tumour-cell density, radial shell 71 (centre 8.425 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab72 = list(
      analyte = "free extracellular doxorubicin, radial shell 72 (centre 8.475 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab72 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 72 (centre 8.475 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab72 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 72 (centre 8.475 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab72 = list(
      analyte = "viable tumour-cell density, radial shell 72 (centre 8.475 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab73 = list(
      analyte = "free extracellular doxorubicin, radial shell 73 (centre 8.525 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab73 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 73 (centre 8.525 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab73 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 73 (centre 8.525 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab73 = list(
      analyte = "viable tumour-cell density, radial shell 73 (centre 8.525 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab74 = list(
      analyte = "free extracellular doxorubicin, radial shell 74 (centre 8.575 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab74 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 74 (centre 8.575 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab74 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 74 (centre 8.575 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab74 = list(
      analyte = "viable tumour-cell density, radial shell 74 (centre 8.575 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab75 = list(
      analyte = "free extracellular doxorubicin, radial shell 75 (centre 8.625 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab75 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 75 (centre 8.625 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab75 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 75 (centre 8.625 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab75 = list(
      analyte = "viable tumour-cell density, radial shell 75 (centre 8.625 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab76 = list(
      analyte = "free extracellular doxorubicin, radial shell 76 (centre 8.675 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab76 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 76 (centre 8.675 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab76 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 76 (centre 8.675 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab76 = list(
      analyte = "viable tumour-cell density, radial shell 76 (centre 8.675 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab77 = list(
      analyte = "free extracellular doxorubicin, radial shell 77 (centre 8.725 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab77 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 77 (centre 8.725 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab77 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 77 (centre 8.725 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab77 = list(
      analyte = "viable tumour-cell density, radial shell 77 (centre 8.725 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab78 = list(
      analyte = "free extracellular doxorubicin, radial shell 78 (centre 8.775 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab78 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 78 (centre 8.775 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab78 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 78 (centre 8.775 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab78 = list(
      analyte = "viable tumour-cell density, radial shell 78 (centre 8.775 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab79 = list(
      analyte = "free extracellular doxorubicin, radial shell 79 (centre 8.825 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab79 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 79 (centre 8.825 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab79 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 79 (centre 8.825 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab79 = list(
      analyte = "viable tumour-cell density, radial shell 79 (centre 8.825 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab80 = list(
      analyte = "free extracellular doxorubicin, radial shell 80 (centre 8.875 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab80 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 80 (centre 8.875 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab80 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 80 (centre 8.875 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab80 = list(
      analyte = "viable tumour-cell density, radial shell 80 (centre 8.875 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab81 = list(
      analyte = "free extracellular doxorubicin, radial shell 81 (centre 8.925 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab81 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 81 (centre 8.925 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab81 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 81 (centre 8.925 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab81 = list(
      analyte = "viable tumour-cell density, radial shell 81 (centre 8.925 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab82 = list(
      analyte = "free extracellular doxorubicin, radial shell 82 (centre 8.975 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab82 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 82 (centre 8.975 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab82 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 82 (centre 8.975 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab82 = list(
      analyte = "viable tumour-cell density, radial shell 82 (centre 8.975 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab83 = list(
      analyte = "free extracellular doxorubicin, radial shell 83 (centre 9.025 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab83 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 83 (centre 9.025 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab83 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 83 (centre 9.025 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab83 = list(
      analyte = "viable tumour-cell density, radial shell 83 (centre 9.025 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab84 = list(
      analyte = "free extracellular doxorubicin, radial shell 84 (centre 9.075 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab84 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 84 (centre 9.075 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab84 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 84 (centre 9.075 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab84 = list(
      analyte = "viable tumour-cell density, radial shell 84 (centre 9.075 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab85 = list(
      analyte = "free extracellular doxorubicin, radial shell 85 (centre 9.125 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab85 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 85 (centre 9.125 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab85 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 85 (centre 9.125 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab85 = list(
      analyte = "viable tumour-cell density, radial shell 85 (centre 9.125 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab86 = list(
      analyte = "free extracellular doxorubicin, radial shell 86 (centre 9.175 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab86 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 86 (centre 9.175 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab86 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 86 (centre 9.175 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab86 = list(
      analyte = "viable tumour-cell density, radial shell 86 (centre 9.175 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab87 = list(
      analyte = "free extracellular doxorubicin, radial shell 87 (centre 9.225 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab87 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 87 (centre 9.225 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab87 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 87 (centre 9.225 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab87 = list(
      analyte = "viable tumour-cell density, radial shell 87 (centre 9.225 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab88 = list(
      analyte = "free extracellular doxorubicin, radial shell 88 (centre 9.275 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab88 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 88 (centre 9.275 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab88 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 88 (centre 9.275 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab88 = list(
      analyte = "viable tumour-cell density, radial shell 88 (centre 9.275 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab89 = list(
      analyte = "free extracellular doxorubicin, radial shell 89 (centre 9.325 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab89 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 89 (centre 9.325 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab89 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 89 (centre 9.325 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab89 = list(
      analyte = "viable tumour-cell density, radial shell 89 (centre 9.325 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab90 = list(
      analyte = "free extracellular doxorubicin, radial shell 90 (centre 9.375 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab90 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 90 (centre 9.375 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab90 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 90 (centre 9.375 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab90 = list(
      analyte = "viable tumour-cell density, radial shell 90 (centre 9.375 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab91 = list(
      analyte = "free extracellular doxorubicin, radial shell 91 (centre 9.425 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab91 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 91 (centre 9.425 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab91 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 91 (centre 9.425 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab91 = list(
      analyte = "viable tumour-cell density, radial shell 91 (centre 9.425 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab92 = list(
      analyte = "free extracellular doxorubicin, radial shell 92 (centre 9.475 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab92 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 92 (centre 9.475 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab92 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 92 (centre 9.475 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab92 = list(
      analyte = "viable tumour-cell density, radial shell 92 (centre 9.475 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab93 = list(
      analyte = "free extracellular doxorubicin, radial shell 93 (centre 9.525 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab93 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 93 (centre 9.525 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab93 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 93 (centre 9.525 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab93 = list(
      analyte = "viable tumour-cell density, radial shell 93 (centre 9.525 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab94 = list(
      analyte = "free extracellular doxorubicin, radial shell 94 (centre 9.575 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab94 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 94 (centre 9.575 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab94 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 94 (centre 9.575 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab94 = list(
      analyte = "viable tumour-cell density, radial shell 94 (centre 9.575 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab95 = list(
      analyte = "free extracellular doxorubicin, radial shell 95 (centre 9.625 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab95 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 95 (centre 9.625 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab95 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 95 (centre 9.625 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab95 = list(
      analyte = "viable tumour-cell density, radial shell 95 (centre 9.625 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab96 = list(
      analyte = "free extracellular doxorubicin, radial shell 96 (centre 9.675 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab96 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 96 (centre 9.675 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab96 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 96 (centre 9.675 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab96 = list(
      analyte = "viable tumour-cell density, radial shell 96 (centre 9.675 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab97 = list(
      analyte = "free extracellular doxorubicin, radial shell 97 (centre 9.725 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab97 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 97 (centre 9.725 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab97 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 97 (centre 9.725 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab97 = list(
      analyte = "viable tumour-cell density, radial shell 97 (centre 9.725 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab98 = list(
      analyte = "free extracellular doxorubicin, radial shell 98 (centre 9.775 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab98 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 98 (centre 9.775 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab98 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 98 (centre 9.775 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab98 = list(
      analyte = "viable tumour-cell density, radial shell 98 (centre 9.775 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab99 = list(
      analyte = "free extracellular doxorubicin, radial shell 99 (centre 9.825 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab99 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 99 (centre 9.825 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab99 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 99 (centre 9.825 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab99 = list(
      analyte = "viable tumour-cell density, radial shell 99 (centre 9.825 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab100 = list(
      analyte = "free extracellular doxorubicin, radial shell 100 (centre 9.875 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab100 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 100 (centre 9.875 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab100 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 100 (centre 9.875 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab100 = list(
      analyte = "viable tumour-cell density, radial shell 100 (centre 9.875 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab101 = list(
      analyte = "free extracellular doxorubicin, radial shell 101 (centre 9.925 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab101 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 101 (centre 9.925 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab101 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 101 (centre 9.925 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab101 = list(
      analyte = "viable tumour-cell density, radial shell 101 (centre 9.925 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab102 = list(
      analyte = "free extracellular doxorubicin, radial shell 102 (centre 9.975 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    bound_slab102 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 102 (centre 9.975 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    intracell_slab102 = list(
      analyte = "intracellular doxorubicin in tumour cells, radial shell 102 (centre 9.975 mm from the tumour centre)",
      units = "ng/10^5 cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumor_slab102 = list(
      analyte = "viable tumour-cell density, radial shell 102 (centre 9.975 mm from the tumour centre)",
      units = "10^5 cells/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    free_slab103 = list(
      analyte = "free extracellular doxorubicin, radial shell 103 (centre 10.02 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    bound_slab103 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 103 (centre 10.02 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    free_slab104 = list(
      analyte = "free extracellular doxorubicin, radial shell 104 (centre 10.08 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    bound_slab104 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 104 (centre 10.08 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    free_slab105 = list(
      analyte = "free extracellular doxorubicin, radial shell 105 (centre 10.12 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    bound_slab105 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 105 (centre 10.12 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    free_slab106 = list(
      analyte = "free extracellular doxorubicin, radial shell 106 (centre 10.18 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    bound_slab106 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 106 (centre 10.18 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    free_slab107 = list(
      analyte = "free extracellular doxorubicin, radial shell 107 (centre 10.22 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    bound_slab107 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 107 (centre 10.22 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    free_slab108 = list(
      analyte = "free extracellular doxorubicin, radial shell 108 (centre 10.27 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    bound_slab108 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 108 (centre 10.27 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    free_slab109 = list(
      analyte = "free extracellular doxorubicin, radial shell 109 (centre 10.33 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    bound_slab109 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 109 (centre 10.33 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    free_slab110 = list(
      analyte = "free extracellular doxorubicin, radial shell 110 (centre 10.37 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    bound_slab110 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 110 (centre 10.37 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    free_slab111 = list(
      analyte = "free extracellular doxorubicin, radial shell 111 (centre 10.43 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    bound_slab111 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 111 (centre 10.43 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    free_slab112 = list(
      analyte = "free extracellular doxorubicin, radial shell 112 (centre 10.47 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    bound_slab112 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 112 (centre 10.47 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    free_slab113 = list(
      analyte = "free extracellular doxorubicin, radial shell 113 (centre 10.55 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    bound_slab113 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 113 (centre 10.55 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    free_slab114 = list(
      analyte = "free extracellular doxorubicin, radial shell 114 (centre 10.65 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    bound_slab114 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 114 (centre 10.65 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    free_slab115 = list(
      analyte = "free extracellular doxorubicin, radial shell 115 (centre 10.75 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    bound_slab115 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 115 (centre 10.75 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    free_slab116 = list(
      analyte = "free extracellular doxorubicin, radial shell 116 (centre 10.85 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    bound_slab116 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 116 (centre 10.85 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    free_slab117 = list(
      analyte = "free extracellular doxorubicin, radial shell 117 (centre 10.95 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    bound_slab117 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 117 (centre 10.95 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    free_slab118 = list(
      analyte = "free extracellular doxorubicin, radial shell 118 (centre 11.05 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    bound_slab118 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 118 (centre 11.05 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    free_slab119 = list(
      analyte = "free extracellular doxorubicin, radial shell 119 (centre 11.15 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    bound_slab119 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 119 (centre 11.15 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    free_slab120 = list(
      analyte = "free extracellular doxorubicin, radial shell 120 (centre 11.25 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    bound_slab120 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 120 (centre 11.25 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    free_slab121 = list(
      analyte = "free extracellular doxorubicin, radial shell 121 (centre 11.35 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    bound_slab121 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 121 (centre 11.35 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    free_slab122 = list(
      analyte = "free extracellular doxorubicin, radial shell 122 (centre 11.45 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    bound_slab122 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 122 (centre 11.45 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    free_slab123 = list(
      analyte = "free extracellular doxorubicin, radial shell 123 (centre 11.62 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    bound_slab123 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 123 (centre 11.62 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    free_slab124 = list(
      analyte = "free extracellular doxorubicin, radial shell 124 (centre 11.88 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    bound_slab124 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 124 (centre 11.88 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    free_slab125 = list(
      analyte = "free extracellular doxorubicin, radial shell 125 (centre 12.12 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    bound_slab125 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 125 (centre 12.12 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    free_slab126 = list(
      analyte = "free extracellular doxorubicin, radial shell 126 (centre 12.38 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    bound_slab126 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 126 (centre 12.38 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    free_slab127 = list(
      analyte = "free extracellular doxorubicin, radial shell 127 (centre 12.62 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    bound_slab127 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 127 (centre 12.62 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    free_slab128 = list(
      analyte = "free extracellular doxorubicin, radial shell 128 (centre 12.88 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    bound_slab128 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 128 (centre 12.88 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    free_slab129 = list(
      analyte = "free extracellular doxorubicin, radial shell 129 (centre 13.12 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    bound_slab129 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 129 (centre 13.12 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    free_slab130 = list(
      analyte = "free extracellular doxorubicin, radial shell 130 (centre 13.38 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    bound_slab130 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 130 (centre 13.38 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    free_slab131 = list(
      analyte = "free extracellular doxorubicin, radial shell 131 (centre 13.75 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    bound_slab131 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 131 (centre 13.75 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    free_slab132 = list(
      analyte = "free extracellular doxorubicin, radial shell 132 (centre 14.25 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    bound_slab132 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 132 (centre 14.25 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    free_slab133 = list(
      analyte = "free extracellular doxorubicin, radial shell 133 (centre 14.75 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    bound_slab133 = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 133 (centre 14.75 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "not applicable (in silico generic solid tumour; parameters from the literature, mainly rodent and human tumour and tissue data)",
    n_subjects = NA_integer_,
    disease_state = "Generic 2-cm-diameter spherical solid tumour after incomplete radiofrequency ablation (80% or 90% of the tumour radius ablated) or without ablation",
    dose_range = "One implant loaded with 5 mg doxorubicin (10% burst, sustained-release rate constant 1, 5 or 25 x 10^-6 1/s), simulated for 96 h",
    notes = "Simulation model; not fitted to data. Parameter values are taken from the literature (Al-Zu'bi 2020 Tables 2-5). The drug-transport part was checked by the authors against published doxorubicin concentrations around polymer implants in ablated liver tumours using an apparent diffusivity and elimination rate (Figure 4)."
  )

  ini({
    # Implant release (Table 3; Eq. 20-21)
    lfdepot <- fixed(log(1)); label("Total fraction of loaded drug released at steady state W_inf (fraction)") # Table 3 W_inf = 1
    logitfrel <- fixed(logit(0.1)); label("Logit of the burst-release fraction f (unitless)") # Table 3 f = 0.1
    lka_fast <- fixed(log(1.8)); label("Burst-release rate constant k_f (1/h)") # Table 3 k_f = 5 x 10^-4 1/s = 1.8 1/h
    lka_slow <- fixed(log(0.018)); label("Sustained-release rate constant k_s (1/h)") # Table 3 k_s = 1-25 x 10^-6 1/s; Figure 10 / text value 5 x 10^-6 1/s = 0.018 1/h (also simulated: 0.0036 and 0.09 1/h)

    # Geometry (Model geometry section)
    fabl <- fixed(0.9); label("Ablated fraction of the tumour radius (fraction)") # Model geometry: 90% ablated tumour (also 0.8, and 0 = no ablation)

    # Doxorubicin transport (Table 5; m^2/s, 1/s, m/s)
    dfree_abl <- fixed(5.34e-10); label("Diffusivity of free doxorubicin in the ablated tumour D_a (m^2/s)") # Table 5 D_a free = 5.34 x 10^-10 m^2/s
    dfree_tum <- fixed(3.40e-10); label("Diffusivity of free doxorubicin in the non-ablated tumour D_t (m^2/s)") # Table 5 D_t free = 3.40 x 10^-10 m^2/s
    dfree_nor <- fixed(1.58e-10); label("Diffusivity of free doxorubicin in normal tissue D_n (m^2/s)") # Table 5 D_n free = 1.58 x 10^-10 m^2/s
    dbound_abl <- fixed(13.95e-12); label("Diffusivity of albumin-bound doxorubicin in the ablated tumour D_a (m^2/s)") # Table 5 D_a bound = 13.95 x 10^-12 m^2/s
    dbound_tum <- fixed(8.89e-12); label("Diffusivity of albumin-bound doxorubicin in the non-ablated tumour D_t (m^2/s)") # Table 5 D_t bound = 8.89 x 10^-12 m^2/s
    dbound_nor <- fixed(4.17e-12); label("Diffusivity of albumin-bound doxorubicin in normal tissue D_n (m^2/s)") # Table 5 D_n bound = 4.17 x 10^-12 m^2/s
    kbind_alb <- fixed(0.833); label("Doxorubicin-albumin association rate constant k_a (1/s)") # Table 5 k_a = 0.833 1/s
    kunbind_alb <- fixed(0.278); label("Doxorubicin-albumin dissociation rate constant k_d (1/s)") # Table 5 k_d = 0.278 1/s
    pfree_tum <- fixed(1e-6); label("Microvascular permeability to free doxorubicin in tumour P_t (m/s)") # Table 5 P_t free = 1 x 10^-6 m/s
    pfree_nor <- fixed(3.33e-7); label("Microvascular permeability to free doxorubicin in normal tissue P_n (m/s)") # Table 5 P_n free = 3.33 x 10^-7 m/s
    pbound_tum <- fixed(7.8e-9); label("Microvascular permeability to bound doxorubicin in tumour P_t (m/s)") # Table 5 P_t bound = 7.8 x 10^-9 m/s
    pbound_nor <- fixed(2.6e-9); label("Microvascular permeability to bound doxorubicin in normal tissue P_n (m/s)") # Table 5 P_n bound = 2.6 x 10^-9 m/s

    # Interstitial fluid transport (Table 4; SI units)
    sv_tum <- fixed(10000); label("Microvascular surface area per tissue volume in tumour S_v/V (1/m)") # Table 4 S_v/V tumour = 10,000 1/m
    sv_nor <- fixed(7000); label("Microvascular surface area per tissue volume in normal tissue S_v/V (1/m)") # Table 4 S_v/V normal = 7000 1/m
    lhydraulic_conductivity_tumor <- fixed(2.1e-11); label("Hydraulic conductivity of the tumour microvessel wall L_v (m/(Pa*s))") # Table 4 L_v tumour = 2.10 x 10^-11 m/(Pa s)
    lp_nor <- fixed(2.7e-12); label("Hydraulic conductivity of the normal-tissue microvessel wall L_v (m/(Pa*s))") # Table 4 L_v normal = 2.70 x 10^-12 m/(Pa s)
    lsv_nor <- fixed(4.17e-7); label("Lymphatic filtration coefficient of normal tissue L_l S_l/V (1/(Pa*s))") # Table 4 L_l S_l/V normal = 4.17 x 10^-7 1/(Pa s); tumour = 0
    khyd_tum <- fixed(3.1e-14); label("Interstitial hydraulic conductivity of tumour k (m^2/(Pa*s))") # Table 4 k tumour = 3.10 x 10^-14 m^2/(Pa s)
    khyd_nor <- fixed(6.4e-15); label("Interstitial hydraulic conductivity of normal tissue k (m^2/(Pa*s))") # Table 4 k normal = 6.40 x 10^-15 m^2/(Pa s)
    pv <- fixed(2080); label("Microvascular blood pressure P_v (Pa)") # Table 4 P_v = 2080 Pa (tumour and normal)
    pi_vas <- fixed(2666); label("Plasma osmotic pressure pi_v (Pa)") # Table 4 pi_v = 2666 Pa (tumour and normal)
    pi_tum <- fixed(2000); label("Interstitial osmotic pressure in tumour pi_i (Pa)") # Table 4 pi_i tumour = 2000 Pa
    pi_nor <- fixed(1333); label("Interstitial osmotic pressure in normal tissue pi_i (Pa)") # Table 4 pi_i normal = 1333 Pa
    sigma_tum <- fixed(0.82); label("Osmotic reflection coefficient in tumour sigma (fraction)") # Table 4 sigma tumour = 0.82
    sigma_nor <- fixed(0.91); label("Osmotic reflection coefficient in normal tissue sigma (fraction)") # Table 4 sigma normal = 0.91
    plym <- fixed(0); label("Intra-lymphatic hydrostatic pressure P_l (Pa)") # Table 4 P_l = 0 Pa
    pinf <- fixed(0); label("Interstitial fluid pressure at the outer normal-tissue boundary P_inf (Pa)") # Eq. 28; value not printed, set to 0 Pa (= P_l); reproduces the Figure 3 mean pressures

    # Tumour cells (Table 2)
    vmax_cell <- fixed(4.67e-3); label("Maximum transmembrane transport rate V_max (ng/(s*10^5 cells))") # Table 2 V_max = 4.67 x 10^-3 ng/(s 10^5 cells)
    ke_cell <- fixed(2.19e-4); label("Extracellular half-saturation constant of influx k_e (kg/m^3)") # Table 2 k_e = 2.19 x 10^-4 kg/m3
    kc_cell <- fixed(1.37); label("Intracellular half-saturation constant of efflux k_c (ng/10^5 cells)") # Table 2 k_c = 1.37 ng/10^5 cells
    phie <- fixed(0.4); label("Extracellular volume fraction phi_e (fraction)") # Table 2 phi_e = 0.4
    dc0 <- fixed(1e10); label("Initial tumour-cell density D_c0 (10^5 cells/m^3)") # Table 2 D_c0 = 1 x 10^10 10^5 cells/m3
    kgrow <- fixed(5.78e-6); label("Tumour-cell natural growth rate constant k_gr (1/s)") # Table 2 k_gr = 5.78 x 10^-6 1/s
    kdeath <- fixed(2.78e-6); label("Tumour-cell natural death rate constant k_dr (1/s)") # Table 2 k_dr = 2.78 x 10^-6 1/s
    kcrowd <- fixed(3e-16); label("Tumour-cell density saturation constant k_m (m^3/(s*10^5 cells))") # Table 2 k_m = 3 x 10^-16 m3/(s 10^5 cells)
    kkill <- fixed(1.67e-5); label("Maximal doxorubicin cell-kill rate k_max (1/s)") # Table 2 k_max = 1.67 x 10^-5 1/s
    ec50 <- fixed(0.5); label("Intracellular doxorubicin giving half-maximal kill EC50 (ng/10^5 cells)") # Table 2 EC50 = 0.5 ng/10^5 cells
  })
  model({

    # Implant: dual (burst + sustained) first-order release, Eq. 20-21
    ka_fast <- exp(lka_fast)
    ka_slow <- exp(lka_slow)
    frel <- expit(logitfrel)
    fdepot <- exp(lfdepot)
    d/dt(depot) <- -ka_fast * depot
    d/dt(depot2) <- -ka_slow * depot2
    f(depot) <- fdepot * frel
    f(depot2) <- fdepot * (1 - frel)
    release <- ka_fast * depot + ka_slow * depot2
    d/dt(released) <- release

    # Geometry (m): implant radius 1.5 mm, tumour radius 10 mm, normal rim 5 mm
    rtum <-        0.01
    rnor <-       0.015
    rin <- fabl * rtum
    if (rin <      0.0015) rin <-      0.0015

    # Steady-state interstitial fluid pressure (Eq. 1-7, 23-28), closed form
    # of the spherically symmetric problem: u = r (P - Pe) obeys u'' = alpha^2 u.
    pe_tum <- pv - sigma_tum * (pi_vas - pi_tum)
    lvs_tum <- lhydraulic_conductivity_tumor * sv_tum
    lvs_nor <- lp_nor * sv_nor
    pe_nor <- (lvs_nor * (pv - sigma_nor * (pi_vas - pi_nor)) + lsv_nor * plym) / (lvs_nor + lsv_nor)
    alp <- sqrt(lvs_tum / khyd_tum)
    bet <- sqrt((lvs_nor + lsv_nor) / khyd_nor)
    ea <- exp(-alp * (rtum - rin))
    eb <- exp(-bet * (rnor - rtum))
    gg <- ea * (alp * rin - 1) / (alp * rin + 1)
    m1 <- 1 + gg * ea
    m2 <- alp * (1 - gg * ea)
    c0 <- rnor * (pinf - pe_nor)
    n1 <- c0 * eb
    n2 <- 1 - eb^2
    n3 <- bet * c0 * eb
    n4 <- -bet * (1 + eb^2)
    rr <- rtum * (pe_nor - pe_tum) + n1
    qq <- khyd_tum * (m2 * rtum - m1) / m1
    cdd <- (qq * rr - khyd_nor * (n3 * rtum - n1)) / (khyd_nor * (n4 * rtum - n2) - qq * n2)
    caa <- (rr + cdd * n2) / m1
    cbb <- gg * caa
    ccc <- c0 - cdd * eb

    # Region rates (1/s)
    gfree_tum <- pfree_tum * sv_tum
    gbound_tum <- pbound_tum * sv_tum
    gfree_nor <- pfree_nor * sv_nor
    gbound_nor <- pbound_nor * sv_nor
    kecell <- ke_cell * phie

    # Shell region indicators (ablated / viable tumour) and pressures
    abl1 <- 1 - (rin <   0.0015499)
    via1 <- 1 - abl1
    ut1 <- caa * exp(alp * (   0.001525 - rtum)) + cbb * exp(-alp * (   0.001525 - rin))
    ut01 <- caa * exp(alp * (rin - rtum)) + cbb
    prs1 <- pe_tum + via1 * ut1 /    0.001525 + abl1 * ut01 / rin
    df1 <- abl1 * dfree_abl + via1 * dfree_tum
    db1 <- abl1 * dbound_abl + via1 * dbound_tum
    abl2 <- 1 - (rin <   0.0015999)
    via2 <- 1 - abl2
    ut2 <- caa * exp(alp * (   0.001575 - rtum)) + cbb * exp(-alp * (   0.001575 - rin))
    ut02 <- caa * exp(alp * (rin - rtum)) + cbb
    prs2 <- pe_tum + via2 * ut2 /    0.001575 + abl2 * ut02 / rin
    df2 <- abl2 * dfree_abl + via2 * dfree_tum
    db2 <- abl2 * dbound_abl + via2 * dbound_tum
    abl3 <- 1 - (rin <   0.0016499)
    via3 <- 1 - abl3
    ut3 <- caa * exp(alp * (   0.001625 - rtum)) + cbb * exp(-alp * (   0.001625 - rin))
    ut03 <- caa * exp(alp * (rin - rtum)) + cbb
    prs3 <- pe_tum + via3 * ut3 /    0.001625 + abl3 * ut03 / rin
    df3 <- abl3 * dfree_abl + via3 * dfree_tum
    db3 <- abl3 * dbound_abl + via3 * dbound_tum
    abl4 <- 1 - (rin <   0.0016999)
    via4 <- 1 - abl4
    ut4 <- caa * exp(alp * (   0.001675 - rtum)) + cbb * exp(-alp * (   0.001675 - rin))
    ut04 <- caa * exp(alp * (rin - rtum)) + cbb
    prs4 <- pe_tum + via4 * ut4 /    0.001675 + abl4 * ut04 / rin
    df4 <- abl4 * dfree_abl + via4 * dfree_tum
    db4 <- abl4 * dbound_abl + via4 * dbound_tum
    abl5 <- 1 - (rin <   0.0017499)
    via5 <- 1 - abl5
    ut5 <- caa * exp(alp * (   0.001725 - rtum)) + cbb * exp(-alp * (   0.001725 - rin))
    ut05 <- caa * exp(alp * (rin - rtum)) + cbb
    prs5 <- pe_tum + via5 * ut5 /    0.001725 + abl5 * ut05 / rin
    df5 <- abl5 * dfree_abl + via5 * dfree_tum
    db5 <- abl5 * dbound_abl + via5 * dbound_tum
    abl6 <- 1 - (rin <   0.0017999)
    via6 <- 1 - abl6
    ut6 <- caa * exp(alp * (   0.001775 - rtum)) + cbb * exp(-alp * (   0.001775 - rin))
    ut06 <- caa * exp(alp * (rin - rtum)) + cbb
    prs6 <- pe_tum + via6 * ut6 /    0.001775 + abl6 * ut06 / rin
    df6 <- abl6 * dfree_abl + via6 * dfree_tum
    db6 <- abl6 * dbound_abl + via6 * dbound_tum
    abl7 <- 1 - (rin <   0.0018499)
    via7 <- 1 - abl7
    ut7 <- caa * exp(alp * (   0.001825 - rtum)) + cbb * exp(-alp * (   0.001825 - rin))
    ut07 <- caa * exp(alp * (rin - rtum)) + cbb
    prs7 <- pe_tum + via7 * ut7 /    0.001825 + abl7 * ut07 / rin
    df7 <- abl7 * dfree_abl + via7 * dfree_tum
    db7 <- abl7 * dbound_abl + via7 * dbound_tum
    abl8 <- 1 - (rin <   0.0018999)
    via8 <- 1 - abl8
    ut8 <- caa * exp(alp * (   0.001875 - rtum)) + cbb * exp(-alp * (   0.001875 - rin))
    ut08 <- caa * exp(alp * (rin - rtum)) + cbb
    prs8 <- pe_tum + via8 * ut8 /    0.001875 + abl8 * ut08 / rin
    df8 <- abl8 * dfree_abl + via8 * dfree_tum
    db8 <- abl8 * dbound_abl + via8 * dbound_tum
    abl9 <- 1 - (rin <   0.0019499)
    via9 <- 1 - abl9
    ut9 <- caa * exp(alp * (   0.001925 - rtum)) + cbb * exp(-alp * (   0.001925 - rin))
    ut09 <- caa * exp(alp * (rin - rtum)) + cbb
    prs9 <- pe_tum + via9 * ut9 /    0.001925 + abl9 * ut09 / rin
    df9 <- abl9 * dfree_abl + via9 * dfree_tum
    db9 <- abl9 * dbound_abl + via9 * dbound_tum
    abl10 <- 1 - (rin <   0.0019999)
    via10 <- 1 - abl10
    ut10 <- caa * exp(alp * (   0.001975 - rtum)) + cbb * exp(-alp * (   0.001975 - rin))
    ut010 <- caa * exp(alp * (rin - rtum)) + cbb
    prs10 <- pe_tum + via10 * ut10 /    0.001975 + abl10 * ut010 / rin
    df10 <- abl10 * dfree_abl + via10 * dfree_tum
    db10 <- abl10 * dbound_abl + via10 * dbound_tum
    abl11 <- 1 - (rin <   0.0020499)
    via11 <- 1 - abl11
    ut11 <- caa * exp(alp * (   0.002025 - rtum)) + cbb * exp(-alp * (   0.002025 - rin))
    ut011 <- caa * exp(alp * (rin - rtum)) + cbb
    prs11 <- pe_tum + via11 * ut11 /    0.002025 + abl11 * ut011 / rin
    df11 <- abl11 * dfree_abl + via11 * dfree_tum
    db11 <- abl11 * dbound_abl + via11 * dbound_tum
    abl12 <- 1 - (rin <   0.0020999)
    via12 <- 1 - abl12
    ut12 <- caa * exp(alp * (   0.002075 - rtum)) + cbb * exp(-alp * (   0.002075 - rin))
    ut012 <- caa * exp(alp * (rin - rtum)) + cbb
    prs12 <- pe_tum + via12 * ut12 /    0.002075 + abl12 * ut012 / rin
    df12 <- abl12 * dfree_abl + via12 * dfree_tum
    db12 <- abl12 * dbound_abl + via12 * dbound_tum
    abl13 <- 1 - (rin <   0.0021499)
    via13 <- 1 - abl13
    ut13 <- caa * exp(alp * (   0.002125 - rtum)) + cbb * exp(-alp * (   0.002125 - rin))
    ut013 <- caa * exp(alp * (rin - rtum)) + cbb
    prs13 <- pe_tum + via13 * ut13 /    0.002125 + abl13 * ut013 / rin
    df13 <- abl13 * dfree_abl + via13 * dfree_tum
    db13 <- abl13 * dbound_abl + via13 * dbound_tum
    abl14 <- 1 - (rin <   0.0021999)
    via14 <- 1 - abl14
    ut14 <- caa * exp(alp * (   0.002175 - rtum)) + cbb * exp(-alp * (   0.002175 - rin))
    ut014 <- caa * exp(alp * (rin - rtum)) + cbb
    prs14 <- pe_tum + via14 * ut14 /    0.002175 + abl14 * ut014 / rin
    df14 <- abl14 * dfree_abl + via14 * dfree_tum
    db14 <- abl14 * dbound_abl + via14 * dbound_tum
    abl15 <- 1 - (rin <   0.0022499)
    via15 <- 1 - abl15
    ut15 <- caa * exp(alp * (   0.002225 - rtum)) + cbb * exp(-alp * (   0.002225 - rin))
    ut015 <- caa * exp(alp * (rin - rtum)) + cbb
    prs15 <- pe_tum + via15 * ut15 /    0.002225 + abl15 * ut015 / rin
    df15 <- abl15 * dfree_abl + via15 * dfree_tum
    db15 <- abl15 * dbound_abl + via15 * dbound_tum
    abl16 <- 1 - (rin <   0.0022999)
    via16 <- 1 - abl16
    ut16 <- caa * exp(alp * (   0.002275 - rtum)) + cbb * exp(-alp * (   0.002275 - rin))
    ut016 <- caa * exp(alp * (rin - rtum)) + cbb
    prs16 <- pe_tum + via16 * ut16 /    0.002275 + abl16 * ut016 / rin
    df16 <- abl16 * dfree_abl + via16 * dfree_tum
    db16 <- abl16 * dbound_abl + via16 * dbound_tum
    abl17 <- 1 - (rin <   0.0023499)
    via17 <- 1 - abl17
    ut17 <- caa * exp(alp * (   0.002325 - rtum)) + cbb * exp(-alp * (   0.002325 - rin))
    ut017 <- caa * exp(alp * (rin - rtum)) + cbb
    prs17 <- pe_tum + via17 * ut17 /    0.002325 + abl17 * ut017 / rin
    df17 <- abl17 * dfree_abl + via17 * dfree_tum
    db17 <- abl17 * dbound_abl + via17 * dbound_tum
    abl18 <- 1 - (rin <   0.0023999)
    via18 <- 1 - abl18
    ut18 <- caa * exp(alp * (   0.002375 - rtum)) + cbb * exp(-alp * (   0.002375 - rin))
    ut018 <- caa * exp(alp * (rin - rtum)) + cbb
    prs18 <- pe_tum + via18 * ut18 /    0.002375 + abl18 * ut018 / rin
    df18 <- abl18 * dfree_abl + via18 * dfree_tum
    db18 <- abl18 * dbound_abl + via18 * dbound_tum
    abl19 <- 1 - (rin <   0.0024499)
    via19 <- 1 - abl19
    ut19 <- caa * exp(alp * (   0.002425 - rtum)) + cbb * exp(-alp * (   0.002425 - rin))
    ut019 <- caa * exp(alp * (rin - rtum)) + cbb
    prs19 <- pe_tum + via19 * ut19 /    0.002425 + abl19 * ut019 / rin
    df19 <- abl19 * dfree_abl + via19 * dfree_tum
    db19 <- abl19 * dbound_abl + via19 * dbound_tum
    abl20 <- 1 - (rin <   0.0024999)
    via20 <- 1 - abl20
    ut20 <- caa * exp(alp * (   0.002475 - rtum)) + cbb * exp(-alp * (   0.002475 - rin))
    ut020 <- caa * exp(alp * (rin - rtum)) + cbb
    prs20 <- pe_tum + via20 * ut20 /    0.002475 + abl20 * ut020 / rin
    df20 <- abl20 * dfree_abl + via20 * dfree_tum
    db20 <- abl20 * dbound_abl + via20 * dbound_tum
    abl21 <- 1 - (rin <   0.0025999)
    via21 <- 1 - abl21
    ut21 <- caa * exp(alp * (    0.00255 - rtum)) + cbb * exp(-alp * (    0.00255 - rin))
    ut021 <- caa * exp(alp * (rin - rtum)) + cbb
    prs21 <- pe_tum + via21 * ut21 /     0.00255 + abl21 * ut021 / rin
    df21 <- abl21 * dfree_abl + via21 * dfree_tum
    db21 <- abl21 * dbound_abl + via21 * dbound_tum
    abl22 <- 1 - (rin <   0.0026999)
    via22 <- 1 - abl22
    ut22 <- caa * exp(alp * (    0.00265 - rtum)) + cbb * exp(-alp * (    0.00265 - rin))
    ut022 <- caa * exp(alp * (rin - rtum)) + cbb
    prs22 <- pe_tum + via22 * ut22 /     0.00265 + abl22 * ut022 / rin
    df22 <- abl22 * dfree_abl + via22 * dfree_tum
    db22 <- abl22 * dbound_abl + via22 * dbound_tum
    abl23 <- 1 - (rin <   0.0027999)
    via23 <- 1 - abl23
    ut23 <- caa * exp(alp * (    0.00275 - rtum)) + cbb * exp(-alp * (    0.00275 - rin))
    ut023 <- caa * exp(alp * (rin - rtum)) + cbb
    prs23 <- pe_tum + via23 * ut23 /     0.00275 + abl23 * ut023 / rin
    df23 <- abl23 * dfree_abl + via23 * dfree_tum
    db23 <- abl23 * dbound_abl + via23 * dbound_tum
    abl24 <- 1 - (rin <   0.0028999)
    via24 <- 1 - abl24
    ut24 <- caa * exp(alp * (    0.00285 - rtum)) + cbb * exp(-alp * (    0.00285 - rin))
    ut024 <- caa * exp(alp * (rin - rtum)) + cbb
    prs24 <- pe_tum + via24 * ut24 /     0.00285 + abl24 * ut024 / rin
    df24 <- abl24 * dfree_abl + via24 * dfree_tum
    db24 <- abl24 * dbound_abl + via24 * dbound_tum
    abl25 <- 1 - (rin <   0.0029999)
    via25 <- 1 - abl25
    ut25 <- caa * exp(alp * (    0.00295 - rtum)) + cbb * exp(-alp * (    0.00295 - rin))
    ut025 <- caa * exp(alp * (rin - rtum)) + cbb
    prs25 <- pe_tum + via25 * ut25 /     0.00295 + abl25 * ut025 / rin
    df25 <- abl25 * dfree_abl + via25 * dfree_tum
    db25 <- abl25 * dbound_abl + via25 * dbound_tum
    abl26 <- 1 - (rin <   0.0030999)
    via26 <- 1 - abl26
    ut26 <- caa * exp(alp * (    0.00305 - rtum)) + cbb * exp(-alp * (    0.00305 - rin))
    ut026 <- caa * exp(alp * (rin - rtum)) + cbb
    prs26 <- pe_tum + via26 * ut26 /     0.00305 + abl26 * ut026 / rin
    df26 <- abl26 * dfree_abl + via26 * dfree_tum
    db26 <- abl26 * dbound_abl + via26 * dbound_tum
    abl27 <- 1 - (rin <   0.0031999)
    via27 <- 1 - abl27
    ut27 <- caa * exp(alp * (    0.00315 - rtum)) + cbb * exp(-alp * (    0.00315 - rin))
    ut027 <- caa * exp(alp * (rin - rtum)) + cbb
    prs27 <- pe_tum + via27 * ut27 /     0.00315 + abl27 * ut027 / rin
    df27 <- abl27 * dfree_abl + via27 * dfree_tum
    db27 <- abl27 * dbound_abl + via27 * dbound_tum
    abl28 <- 1 - (rin <   0.0032999)
    via28 <- 1 - abl28
    ut28 <- caa * exp(alp * (    0.00325 - rtum)) + cbb * exp(-alp * (    0.00325 - rin))
    ut028 <- caa * exp(alp * (rin - rtum)) + cbb
    prs28 <- pe_tum + via28 * ut28 /     0.00325 + abl28 * ut028 / rin
    df28 <- abl28 * dfree_abl + via28 * dfree_tum
    db28 <- abl28 * dbound_abl + via28 * dbound_tum
    abl29 <- 1 - (rin <   0.0033999)
    via29 <- 1 - abl29
    ut29 <- caa * exp(alp * (    0.00335 - rtum)) + cbb * exp(-alp * (    0.00335 - rin))
    ut029 <- caa * exp(alp * (rin - rtum)) + cbb
    prs29 <- pe_tum + via29 * ut29 /     0.00335 + abl29 * ut029 / rin
    df29 <- abl29 * dfree_abl + via29 * dfree_tum
    db29 <- abl29 * dbound_abl + via29 * dbound_tum
    abl30 <- 1 - (rin <   0.0034999)
    via30 <- 1 - abl30
    ut30 <- caa * exp(alp * (    0.00345 - rtum)) + cbb * exp(-alp * (    0.00345 - rin))
    ut030 <- caa * exp(alp * (rin - rtum)) + cbb
    prs30 <- pe_tum + via30 * ut30 /     0.00345 + abl30 * ut030 / rin
    df30 <- abl30 * dfree_abl + via30 * dfree_tum
    db30 <- abl30 * dbound_abl + via30 * dbound_tum
    abl31 <- 1 - (rin <   0.0037499)
    via31 <- 1 - abl31
    ut31 <- caa * exp(alp * (   0.003625 - rtum)) + cbb * exp(-alp * (   0.003625 - rin))
    ut031 <- caa * exp(alp * (rin - rtum)) + cbb
    prs31 <- pe_tum + via31 * ut31 /    0.003625 + abl31 * ut031 / rin
    df31 <- abl31 * dfree_abl + via31 * dfree_tum
    db31 <- abl31 * dbound_abl + via31 * dbound_tum
    abl32 <- 1 - (rin <   0.0039999)
    via32 <- 1 - abl32
    ut32 <- caa * exp(alp * (   0.003875 - rtum)) + cbb * exp(-alp * (   0.003875 - rin))
    ut032 <- caa * exp(alp * (rin - rtum)) + cbb
    prs32 <- pe_tum + via32 * ut32 /    0.003875 + abl32 * ut032 / rin
    df32 <- abl32 * dfree_abl + via32 * dfree_tum
    db32 <- abl32 * dbound_abl + via32 * dbound_tum
    abl33 <- 1 - (rin <   0.0042499)
    via33 <- 1 - abl33
    ut33 <- caa * exp(alp * (   0.004125 - rtum)) + cbb * exp(-alp * (   0.004125 - rin))
    ut033 <- caa * exp(alp * (rin - rtum)) + cbb
    prs33 <- pe_tum + via33 * ut33 /    0.004125 + abl33 * ut033 / rin
    df33 <- abl33 * dfree_abl + via33 * dfree_tum
    db33 <- abl33 * dbound_abl + via33 * dbound_tum
    abl34 <- 1 - (rin <   0.0044999)
    via34 <- 1 - abl34
    ut34 <- caa * exp(alp * (   0.004375 - rtum)) + cbb * exp(-alp * (   0.004375 - rin))
    ut034 <- caa * exp(alp * (rin - rtum)) + cbb
    prs34 <- pe_tum + via34 * ut34 /    0.004375 + abl34 * ut034 / rin
    df34 <- abl34 * dfree_abl + via34 * dfree_tum
    db34 <- abl34 * dbound_abl + via34 * dbound_tum
    abl35 <- 1 - (rin <   0.0047499)
    via35 <- 1 - abl35
    ut35 <- caa * exp(alp * (   0.004625 - rtum)) + cbb * exp(-alp * (   0.004625 - rin))
    ut035 <- caa * exp(alp * (rin - rtum)) + cbb
    prs35 <- pe_tum + via35 * ut35 /    0.004625 + abl35 * ut035 / rin
    df35 <- abl35 * dfree_abl + via35 * dfree_tum
    db35 <- abl35 * dbound_abl + via35 * dbound_tum
    abl36 <- 1 - (rin <   0.0049999)
    via36 <- 1 - abl36
    ut36 <- caa * exp(alp * (   0.004875 - rtum)) + cbb * exp(-alp * (   0.004875 - rin))
    ut036 <- caa * exp(alp * (rin - rtum)) + cbb
    prs36 <- pe_tum + via36 * ut36 /    0.004875 + abl36 * ut036 / rin
    df36 <- abl36 * dfree_abl + via36 * dfree_tum
    db36 <- abl36 * dbound_abl + via36 * dbound_tum
    abl37 <- 1 - (rin <   0.0052499)
    via37 <- 1 - abl37
    ut37 <- caa * exp(alp * (   0.005125 - rtum)) + cbb * exp(-alp * (   0.005125 - rin))
    ut037 <- caa * exp(alp * (rin - rtum)) + cbb
    prs37 <- pe_tum + via37 * ut37 /    0.005125 + abl37 * ut037 / rin
    df37 <- abl37 * dfree_abl + via37 * dfree_tum
    db37 <- abl37 * dbound_abl + via37 * dbound_tum
    abl38 <- 1 - (rin <   0.0054999)
    via38 <- 1 - abl38
    ut38 <- caa * exp(alp * (   0.005375 - rtum)) + cbb * exp(-alp * (   0.005375 - rin))
    ut038 <- caa * exp(alp * (rin - rtum)) + cbb
    prs38 <- pe_tum + via38 * ut38 /    0.005375 + abl38 * ut038 / rin
    df38 <- abl38 * dfree_abl + via38 * dfree_tum
    db38 <- abl38 * dbound_abl + via38 * dbound_tum
    abl39 <- 1 - (rin <   0.0057499)
    via39 <- 1 - abl39
    ut39 <- caa * exp(alp * (   0.005625 - rtum)) + cbb * exp(-alp * (   0.005625 - rin))
    ut039 <- caa * exp(alp * (rin - rtum)) + cbb
    prs39 <- pe_tum + via39 * ut39 /    0.005625 + abl39 * ut039 / rin
    df39 <- abl39 * dfree_abl + via39 * dfree_tum
    db39 <- abl39 * dbound_abl + via39 * dbound_tum
    abl40 <- 1 - (rin <   0.0059999)
    via40 <- 1 - abl40
    ut40 <- caa * exp(alp * (   0.005875 - rtum)) + cbb * exp(-alp * (   0.005875 - rin))
    ut040 <- caa * exp(alp * (rin - rtum)) + cbb
    prs40 <- pe_tum + via40 * ut40 /    0.005875 + abl40 * ut040 / rin
    df40 <- abl40 * dfree_abl + via40 * dfree_tum
    db40 <- abl40 * dbound_abl + via40 * dbound_tum
    abl41 <- 1 - (rin <   0.0062499)
    via41 <- 1 - abl41
    ut41 <- caa * exp(alp * (   0.006125 - rtum)) + cbb * exp(-alp * (   0.006125 - rin))
    ut041 <- caa * exp(alp * (rin - rtum)) + cbb
    prs41 <- pe_tum + via41 * ut41 /    0.006125 + abl41 * ut041 / rin
    df41 <- abl41 * dfree_abl + via41 * dfree_tum
    db41 <- abl41 * dbound_abl + via41 * dbound_tum
    abl42 <- 1 - (rin <   0.0064999)
    via42 <- 1 - abl42
    ut42 <- caa * exp(alp * (   0.006375 - rtum)) + cbb * exp(-alp * (   0.006375 - rin))
    ut042 <- caa * exp(alp * (rin - rtum)) + cbb
    prs42 <- pe_tum + via42 * ut42 /    0.006375 + abl42 * ut042 / rin
    df42 <- abl42 * dfree_abl + via42 * dfree_tum
    db42 <- abl42 * dbound_abl + via42 * dbound_tum
    abl43 <- 1 - (rin <   0.0065999)
    via43 <- 1 - abl43
    ut43 <- caa * exp(alp * (    0.00655 - rtum)) + cbb * exp(-alp * (    0.00655 - rin))
    ut043 <- caa * exp(alp * (rin - rtum)) + cbb
    prs43 <- pe_tum + via43 * ut43 /     0.00655 + abl43 * ut043 / rin
    df43 <- abl43 * dfree_abl + via43 * dfree_tum
    db43 <- abl43 * dbound_abl + via43 * dbound_tum
    abl44 <- 1 - (rin <   0.0066999)
    via44 <- 1 - abl44
    ut44 <- caa * exp(alp * (    0.00665 - rtum)) + cbb * exp(-alp * (    0.00665 - rin))
    ut044 <- caa * exp(alp * (rin - rtum)) + cbb
    prs44 <- pe_tum + via44 * ut44 /     0.00665 + abl44 * ut044 / rin
    df44 <- abl44 * dfree_abl + via44 * dfree_tum
    db44 <- abl44 * dbound_abl + via44 * dbound_tum
    abl45 <- 1 - (rin <   0.0067999)
    via45 <- 1 - abl45
    ut45 <- caa * exp(alp * (    0.00675 - rtum)) + cbb * exp(-alp * (    0.00675 - rin))
    ut045 <- caa * exp(alp * (rin - rtum)) + cbb
    prs45 <- pe_tum + via45 * ut45 /     0.00675 + abl45 * ut045 / rin
    df45 <- abl45 * dfree_abl + via45 * dfree_tum
    db45 <- abl45 * dbound_abl + via45 * dbound_tum
    abl46 <- 1 - (rin <   0.0068999)
    via46 <- 1 - abl46
    ut46 <- caa * exp(alp * (    0.00685 - rtum)) + cbb * exp(-alp * (    0.00685 - rin))
    ut046 <- caa * exp(alp * (rin - rtum)) + cbb
    prs46 <- pe_tum + via46 * ut46 /     0.00685 + abl46 * ut046 / rin
    df46 <- abl46 * dfree_abl + via46 * dfree_tum
    db46 <- abl46 * dbound_abl + via46 * dbound_tum
    abl47 <- 1 - (rin <   0.0069999)
    via47 <- 1 - abl47
    ut47 <- caa * exp(alp * (    0.00695 - rtum)) + cbb * exp(-alp * (    0.00695 - rin))
    ut047 <- caa * exp(alp * (rin - rtum)) + cbb
    prs47 <- pe_tum + via47 * ut47 /     0.00695 + abl47 * ut047 / rin
    df47 <- abl47 * dfree_abl + via47 * dfree_tum
    db47 <- abl47 * dbound_abl + via47 * dbound_tum
    abl48 <- 1 - (rin <   0.0070999)
    via48 <- 1 - abl48
    ut48 <- caa * exp(alp * (    0.00705 - rtum)) + cbb * exp(-alp * (    0.00705 - rin))
    ut048 <- caa * exp(alp * (rin - rtum)) + cbb
    prs48 <- pe_tum + via48 * ut48 /     0.00705 + abl48 * ut048 / rin
    df48 <- abl48 * dfree_abl + via48 * dfree_tum
    db48 <- abl48 * dbound_abl + via48 * dbound_tum
    abl49 <- 1 - (rin <   0.0071999)
    via49 <- 1 - abl49
    ut49 <- caa * exp(alp * (    0.00715 - rtum)) + cbb * exp(-alp * (    0.00715 - rin))
    ut049 <- caa * exp(alp * (rin - rtum)) + cbb
    prs49 <- pe_tum + via49 * ut49 /     0.00715 + abl49 * ut049 / rin
    df49 <- abl49 * dfree_abl + via49 * dfree_tum
    db49 <- abl49 * dbound_abl + via49 * dbound_tum
    abl50 <- 1 - (rin <   0.0072999)
    via50 <- 1 - abl50
    ut50 <- caa * exp(alp * (    0.00725 - rtum)) + cbb * exp(-alp * (    0.00725 - rin))
    ut050 <- caa * exp(alp * (rin - rtum)) + cbb
    prs50 <- pe_tum + via50 * ut50 /     0.00725 + abl50 * ut050 / rin
    df50 <- abl50 * dfree_abl + via50 * dfree_tum
    db50 <- abl50 * dbound_abl + via50 * dbound_tum
    abl51 <- 1 - (rin <   0.0073999)
    via51 <- 1 - abl51
    ut51 <- caa * exp(alp * (    0.00735 - rtum)) + cbb * exp(-alp * (    0.00735 - rin))
    ut051 <- caa * exp(alp * (rin - rtum)) + cbb
    prs51 <- pe_tum + via51 * ut51 /     0.00735 + abl51 * ut051 / rin
    df51 <- abl51 * dfree_abl + via51 * dfree_tum
    db51 <- abl51 * dbound_abl + via51 * dbound_tum
    abl52 <- 1 - (rin <   0.0074999)
    via52 <- 1 - abl52
    ut52 <- caa * exp(alp * (    0.00745 - rtum)) + cbb * exp(-alp * (    0.00745 - rin))
    ut052 <- caa * exp(alp * (rin - rtum)) + cbb
    prs52 <- pe_tum + via52 * ut52 /     0.00745 + abl52 * ut052 / rin
    df52 <- abl52 * dfree_abl + via52 * dfree_tum
    db52 <- abl52 * dbound_abl + via52 * dbound_tum
    abl53 <- 1 - (rin <   0.0075499)
    via53 <- 1 - abl53
    ut53 <- caa * exp(alp * (   0.007525 - rtum)) + cbb * exp(-alp * (   0.007525 - rin))
    ut053 <- caa * exp(alp * (rin - rtum)) + cbb
    prs53 <- pe_tum + via53 * ut53 /    0.007525 + abl53 * ut053 / rin
    df53 <- abl53 * dfree_abl + via53 * dfree_tum
    db53 <- abl53 * dbound_abl + via53 * dbound_tum
    abl54 <- 1 - (rin <   0.0075999)
    via54 <- 1 - abl54
    ut54 <- caa * exp(alp * (   0.007575 - rtum)) + cbb * exp(-alp * (   0.007575 - rin))
    ut054 <- caa * exp(alp * (rin - rtum)) + cbb
    prs54 <- pe_tum + via54 * ut54 /    0.007575 + abl54 * ut054 / rin
    df54 <- abl54 * dfree_abl + via54 * dfree_tum
    db54 <- abl54 * dbound_abl + via54 * dbound_tum
    abl55 <- 1 - (rin <   0.0076499)
    via55 <- 1 - abl55
    ut55 <- caa * exp(alp * (   0.007625 - rtum)) + cbb * exp(-alp * (   0.007625 - rin))
    ut055 <- caa * exp(alp * (rin - rtum)) + cbb
    prs55 <- pe_tum + via55 * ut55 /    0.007625 + abl55 * ut055 / rin
    df55 <- abl55 * dfree_abl + via55 * dfree_tum
    db55 <- abl55 * dbound_abl + via55 * dbound_tum
    abl56 <- 1 - (rin <   0.0076999)
    via56 <- 1 - abl56
    ut56 <- caa * exp(alp * (   0.007675 - rtum)) + cbb * exp(-alp * (   0.007675 - rin))
    ut056 <- caa * exp(alp * (rin - rtum)) + cbb
    prs56 <- pe_tum + via56 * ut56 /    0.007675 + abl56 * ut056 / rin
    df56 <- abl56 * dfree_abl + via56 * dfree_tum
    db56 <- abl56 * dbound_abl + via56 * dbound_tum
    abl57 <- 1 - (rin <   0.0077499)
    via57 <- 1 - abl57
    ut57 <- caa * exp(alp * (   0.007725 - rtum)) + cbb * exp(-alp * (   0.007725 - rin))
    ut057 <- caa * exp(alp * (rin - rtum)) + cbb
    prs57 <- pe_tum + via57 * ut57 /    0.007725 + abl57 * ut057 / rin
    df57 <- abl57 * dfree_abl + via57 * dfree_tum
    db57 <- abl57 * dbound_abl + via57 * dbound_tum
    abl58 <- 1 - (rin <   0.0077999)
    via58 <- 1 - abl58
    ut58 <- caa * exp(alp * (   0.007775 - rtum)) + cbb * exp(-alp * (   0.007775 - rin))
    ut058 <- caa * exp(alp * (rin - rtum)) + cbb
    prs58 <- pe_tum + via58 * ut58 /    0.007775 + abl58 * ut058 / rin
    df58 <- abl58 * dfree_abl + via58 * dfree_tum
    db58 <- abl58 * dbound_abl + via58 * dbound_tum
    abl59 <- 1 - (rin <   0.0078499)
    via59 <- 1 - abl59
    ut59 <- caa * exp(alp * (   0.007825 - rtum)) + cbb * exp(-alp * (   0.007825 - rin))
    ut059 <- caa * exp(alp * (rin - rtum)) + cbb
    prs59 <- pe_tum + via59 * ut59 /    0.007825 + abl59 * ut059 / rin
    df59 <- abl59 * dfree_abl + via59 * dfree_tum
    db59 <- abl59 * dbound_abl + via59 * dbound_tum
    abl60 <- 1 - (rin <   0.0078999)
    via60 <- 1 - abl60
    ut60 <- caa * exp(alp * (   0.007875 - rtum)) + cbb * exp(-alp * (   0.007875 - rin))
    ut060 <- caa * exp(alp * (rin - rtum)) + cbb
    prs60 <- pe_tum + via60 * ut60 /    0.007875 + abl60 * ut060 / rin
    df60 <- abl60 * dfree_abl + via60 * dfree_tum
    db60 <- abl60 * dbound_abl + via60 * dbound_tum
    abl61 <- 1 - (rin <   0.0079499)
    via61 <- 1 - abl61
    ut61 <- caa * exp(alp * (   0.007925 - rtum)) + cbb * exp(-alp * (   0.007925 - rin))
    ut061 <- caa * exp(alp * (rin - rtum)) + cbb
    prs61 <- pe_tum + via61 * ut61 /    0.007925 + abl61 * ut061 / rin
    df61 <- abl61 * dfree_abl + via61 * dfree_tum
    db61 <- abl61 * dbound_abl + via61 * dbound_tum
    abl62 <- 1 - (rin <   0.0079999)
    via62 <- 1 - abl62
    ut62 <- caa * exp(alp * (   0.007975 - rtum)) + cbb * exp(-alp * (   0.007975 - rin))
    ut062 <- caa * exp(alp * (rin - rtum)) + cbb
    prs62 <- pe_tum + via62 * ut62 /    0.007975 + abl62 * ut062 / rin
    df62 <- abl62 * dfree_abl + via62 * dfree_tum
    db62 <- abl62 * dbound_abl + via62 * dbound_tum
    abl63 <- 1 - (rin <   0.0080499)
    via63 <- 1 - abl63
    ut63 <- caa * exp(alp * (   0.008025 - rtum)) + cbb * exp(-alp * (   0.008025 - rin))
    ut063 <- caa * exp(alp * (rin - rtum)) + cbb
    prs63 <- pe_tum + via63 * ut63 /    0.008025 + abl63 * ut063 / rin
    df63 <- abl63 * dfree_abl + via63 * dfree_tum
    db63 <- abl63 * dbound_abl + via63 * dbound_tum
    abl64 <- 1 - (rin <   0.0080999)
    via64 <- 1 - abl64
    ut64 <- caa * exp(alp * (   0.008075 - rtum)) + cbb * exp(-alp * (   0.008075 - rin))
    ut064 <- caa * exp(alp * (rin - rtum)) + cbb
    prs64 <- pe_tum + via64 * ut64 /    0.008075 + abl64 * ut064 / rin
    df64 <- abl64 * dfree_abl + via64 * dfree_tum
    db64 <- abl64 * dbound_abl + via64 * dbound_tum
    abl65 <- 1 - (rin <   0.0081499)
    via65 <- 1 - abl65
    ut65 <- caa * exp(alp * (   0.008125 - rtum)) + cbb * exp(-alp * (   0.008125 - rin))
    ut065 <- caa * exp(alp * (rin - rtum)) + cbb
    prs65 <- pe_tum + via65 * ut65 /    0.008125 + abl65 * ut065 / rin
    df65 <- abl65 * dfree_abl + via65 * dfree_tum
    db65 <- abl65 * dbound_abl + via65 * dbound_tum
    abl66 <- 1 - (rin <   0.0081999)
    via66 <- 1 - abl66
    ut66 <- caa * exp(alp * (   0.008175 - rtum)) + cbb * exp(-alp * (   0.008175 - rin))
    ut066 <- caa * exp(alp * (rin - rtum)) + cbb
    prs66 <- pe_tum + via66 * ut66 /    0.008175 + abl66 * ut066 / rin
    df66 <- abl66 * dfree_abl + via66 * dfree_tum
    db66 <- abl66 * dbound_abl + via66 * dbound_tum
    abl67 <- 1 - (rin <   0.0082499)
    via67 <- 1 - abl67
    ut67 <- caa * exp(alp * (   0.008225 - rtum)) + cbb * exp(-alp * (   0.008225 - rin))
    ut067 <- caa * exp(alp * (rin - rtum)) + cbb
    prs67 <- pe_tum + via67 * ut67 /    0.008225 + abl67 * ut067 / rin
    df67 <- abl67 * dfree_abl + via67 * dfree_tum
    db67 <- abl67 * dbound_abl + via67 * dbound_tum
    abl68 <- 1 - (rin <   0.0082999)
    via68 <- 1 - abl68
    ut68 <- caa * exp(alp * (   0.008275 - rtum)) + cbb * exp(-alp * (   0.008275 - rin))
    ut068 <- caa * exp(alp * (rin - rtum)) + cbb
    prs68 <- pe_tum + via68 * ut68 /    0.008275 + abl68 * ut068 / rin
    df68 <- abl68 * dfree_abl + via68 * dfree_tum
    db68 <- abl68 * dbound_abl + via68 * dbound_tum
    abl69 <- 1 - (rin <   0.0083499)
    via69 <- 1 - abl69
    ut69 <- caa * exp(alp * (   0.008325 - rtum)) + cbb * exp(-alp * (   0.008325 - rin))
    ut069 <- caa * exp(alp * (rin - rtum)) + cbb
    prs69 <- pe_tum + via69 * ut69 /    0.008325 + abl69 * ut069 / rin
    df69 <- abl69 * dfree_abl + via69 * dfree_tum
    db69 <- abl69 * dbound_abl + via69 * dbound_tum
    abl70 <- 1 - (rin <   0.0083999)
    via70 <- 1 - abl70
    ut70 <- caa * exp(alp * (   0.008375 - rtum)) + cbb * exp(-alp * (   0.008375 - rin))
    ut070 <- caa * exp(alp * (rin - rtum)) + cbb
    prs70 <- pe_tum + via70 * ut70 /    0.008375 + abl70 * ut070 / rin
    df70 <- abl70 * dfree_abl + via70 * dfree_tum
    db70 <- abl70 * dbound_abl + via70 * dbound_tum
    abl71 <- 1 - (rin <   0.0084499)
    via71 <- 1 - abl71
    ut71 <- caa * exp(alp * (   0.008425 - rtum)) + cbb * exp(-alp * (   0.008425 - rin))
    ut071 <- caa * exp(alp * (rin - rtum)) + cbb
    prs71 <- pe_tum + via71 * ut71 /    0.008425 + abl71 * ut071 / rin
    df71 <- abl71 * dfree_abl + via71 * dfree_tum
    db71 <- abl71 * dbound_abl + via71 * dbound_tum
    abl72 <- 1 - (rin <   0.0084999)
    via72 <- 1 - abl72
    ut72 <- caa * exp(alp * (   0.008475 - rtum)) + cbb * exp(-alp * (   0.008475 - rin))
    ut072 <- caa * exp(alp * (rin - rtum)) + cbb
    prs72 <- pe_tum + via72 * ut72 /    0.008475 + abl72 * ut072 / rin
    df72 <- abl72 * dfree_abl + via72 * dfree_tum
    db72 <- abl72 * dbound_abl + via72 * dbound_tum
    abl73 <- 1 - (rin <   0.0085499)
    via73 <- 1 - abl73
    ut73 <- caa * exp(alp * (   0.008525 - rtum)) + cbb * exp(-alp * (   0.008525 - rin))
    ut073 <- caa * exp(alp * (rin - rtum)) + cbb
    prs73 <- pe_tum + via73 * ut73 /    0.008525 + abl73 * ut073 / rin
    df73 <- abl73 * dfree_abl + via73 * dfree_tum
    db73 <- abl73 * dbound_abl + via73 * dbound_tum
    abl74 <- 1 - (rin <   0.0085999)
    via74 <- 1 - abl74
    ut74 <- caa * exp(alp * (   0.008575 - rtum)) + cbb * exp(-alp * (   0.008575 - rin))
    ut074 <- caa * exp(alp * (rin - rtum)) + cbb
    prs74 <- pe_tum + via74 * ut74 /    0.008575 + abl74 * ut074 / rin
    df74 <- abl74 * dfree_abl + via74 * dfree_tum
    db74 <- abl74 * dbound_abl + via74 * dbound_tum
    abl75 <- 1 - (rin <   0.0086499)
    via75 <- 1 - abl75
    ut75 <- caa * exp(alp * (   0.008625 - rtum)) + cbb * exp(-alp * (   0.008625 - rin))
    ut075 <- caa * exp(alp * (rin - rtum)) + cbb
    prs75 <- pe_tum + via75 * ut75 /    0.008625 + abl75 * ut075 / rin
    df75 <- abl75 * dfree_abl + via75 * dfree_tum
    db75 <- abl75 * dbound_abl + via75 * dbound_tum
    abl76 <- 1 - (rin <   0.0086999)
    via76 <- 1 - abl76
    ut76 <- caa * exp(alp * (   0.008675 - rtum)) + cbb * exp(-alp * (   0.008675 - rin))
    ut076 <- caa * exp(alp * (rin - rtum)) + cbb
    prs76 <- pe_tum + via76 * ut76 /    0.008675 + abl76 * ut076 / rin
    df76 <- abl76 * dfree_abl + via76 * dfree_tum
    db76 <- abl76 * dbound_abl + via76 * dbound_tum
    abl77 <- 1 - (rin <   0.0087499)
    via77 <- 1 - abl77
    ut77 <- caa * exp(alp * (   0.008725 - rtum)) + cbb * exp(-alp * (   0.008725 - rin))
    ut077 <- caa * exp(alp * (rin - rtum)) + cbb
    prs77 <- pe_tum + via77 * ut77 /    0.008725 + abl77 * ut077 / rin
    df77 <- abl77 * dfree_abl + via77 * dfree_tum
    db77 <- abl77 * dbound_abl + via77 * dbound_tum
    abl78 <- 1 - (rin <   0.0087999)
    via78 <- 1 - abl78
    ut78 <- caa * exp(alp * (   0.008775 - rtum)) + cbb * exp(-alp * (   0.008775 - rin))
    ut078 <- caa * exp(alp * (rin - rtum)) + cbb
    prs78 <- pe_tum + via78 * ut78 /    0.008775 + abl78 * ut078 / rin
    df78 <- abl78 * dfree_abl + via78 * dfree_tum
    db78 <- abl78 * dbound_abl + via78 * dbound_tum
    abl79 <- 1 - (rin <   0.0088499)
    via79 <- 1 - abl79
    ut79 <- caa * exp(alp * (   0.008825 - rtum)) + cbb * exp(-alp * (   0.008825 - rin))
    ut079 <- caa * exp(alp * (rin - rtum)) + cbb
    prs79 <- pe_tum + via79 * ut79 /    0.008825 + abl79 * ut079 / rin
    df79 <- abl79 * dfree_abl + via79 * dfree_tum
    db79 <- abl79 * dbound_abl + via79 * dbound_tum
    abl80 <- 1 - (rin <   0.0088999)
    via80 <- 1 - abl80
    ut80 <- caa * exp(alp * (   0.008875 - rtum)) + cbb * exp(-alp * (   0.008875 - rin))
    ut080 <- caa * exp(alp * (rin - rtum)) + cbb
    prs80 <- pe_tum + via80 * ut80 /    0.008875 + abl80 * ut080 / rin
    df80 <- abl80 * dfree_abl + via80 * dfree_tum
    db80 <- abl80 * dbound_abl + via80 * dbound_tum
    abl81 <- 1 - (rin <   0.0089499)
    via81 <- 1 - abl81
    ut81 <- caa * exp(alp * (   0.008925 - rtum)) + cbb * exp(-alp * (   0.008925 - rin))
    ut081 <- caa * exp(alp * (rin - rtum)) + cbb
    prs81 <- pe_tum + via81 * ut81 /    0.008925 + abl81 * ut081 / rin
    df81 <- abl81 * dfree_abl + via81 * dfree_tum
    db81 <- abl81 * dbound_abl + via81 * dbound_tum
    abl82 <- 1 - (rin <   0.0089999)
    via82 <- 1 - abl82
    ut82 <- caa * exp(alp * (   0.008975 - rtum)) + cbb * exp(-alp * (   0.008975 - rin))
    ut082 <- caa * exp(alp * (rin - rtum)) + cbb
    prs82 <- pe_tum + via82 * ut82 /    0.008975 + abl82 * ut082 / rin
    df82 <- abl82 * dfree_abl + via82 * dfree_tum
    db82 <- abl82 * dbound_abl + via82 * dbound_tum
    abl83 <- 1 - (rin <   0.0090499)
    via83 <- 1 - abl83
    ut83 <- caa * exp(alp * (   0.009025 - rtum)) + cbb * exp(-alp * (   0.009025 - rin))
    ut083 <- caa * exp(alp * (rin - rtum)) + cbb
    prs83 <- pe_tum + via83 * ut83 /    0.009025 + abl83 * ut083 / rin
    df83 <- abl83 * dfree_abl + via83 * dfree_tum
    db83 <- abl83 * dbound_abl + via83 * dbound_tum
    abl84 <- 1 - (rin <   0.0090999)
    via84 <- 1 - abl84
    ut84 <- caa * exp(alp * (   0.009075 - rtum)) + cbb * exp(-alp * (   0.009075 - rin))
    ut084 <- caa * exp(alp * (rin - rtum)) + cbb
    prs84 <- pe_tum + via84 * ut84 /    0.009075 + abl84 * ut084 / rin
    df84 <- abl84 * dfree_abl + via84 * dfree_tum
    db84 <- abl84 * dbound_abl + via84 * dbound_tum
    abl85 <- 1 - (rin <   0.0091499)
    via85 <- 1 - abl85
    ut85 <- caa * exp(alp * (   0.009125 - rtum)) + cbb * exp(-alp * (   0.009125 - rin))
    ut085 <- caa * exp(alp * (rin - rtum)) + cbb
    prs85 <- pe_tum + via85 * ut85 /    0.009125 + abl85 * ut085 / rin
    df85 <- abl85 * dfree_abl + via85 * dfree_tum
    db85 <- abl85 * dbound_abl + via85 * dbound_tum
    abl86 <- 1 - (rin <   0.0091999)
    via86 <- 1 - abl86
    ut86 <- caa * exp(alp * (   0.009175 - rtum)) + cbb * exp(-alp * (   0.009175 - rin))
    ut086 <- caa * exp(alp * (rin - rtum)) + cbb
    prs86 <- pe_tum + via86 * ut86 /    0.009175 + abl86 * ut086 / rin
    df86 <- abl86 * dfree_abl + via86 * dfree_tum
    db86 <- abl86 * dbound_abl + via86 * dbound_tum
    abl87 <- 1 - (rin <   0.0092499)
    via87 <- 1 - abl87
    ut87 <- caa * exp(alp * (   0.009225 - rtum)) + cbb * exp(-alp * (   0.009225 - rin))
    ut087 <- caa * exp(alp * (rin - rtum)) + cbb
    prs87 <- pe_tum + via87 * ut87 /    0.009225 + abl87 * ut087 / rin
    df87 <- abl87 * dfree_abl + via87 * dfree_tum
    db87 <- abl87 * dbound_abl + via87 * dbound_tum
    abl88 <- 1 - (rin <   0.0092999)
    via88 <- 1 - abl88
    ut88 <- caa * exp(alp * (   0.009275 - rtum)) + cbb * exp(-alp * (   0.009275 - rin))
    ut088 <- caa * exp(alp * (rin - rtum)) + cbb
    prs88 <- pe_tum + via88 * ut88 /    0.009275 + abl88 * ut088 / rin
    df88 <- abl88 * dfree_abl + via88 * dfree_tum
    db88 <- abl88 * dbound_abl + via88 * dbound_tum
    abl89 <- 1 - (rin <   0.0093499)
    via89 <- 1 - abl89
    ut89 <- caa * exp(alp * (   0.009325 - rtum)) + cbb * exp(-alp * (   0.009325 - rin))
    ut089 <- caa * exp(alp * (rin - rtum)) + cbb
    prs89 <- pe_tum + via89 * ut89 /    0.009325 + abl89 * ut089 / rin
    df89 <- abl89 * dfree_abl + via89 * dfree_tum
    db89 <- abl89 * dbound_abl + via89 * dbound_tum
    abl90 <- 1 - (rin <   0.0093999)
    via90 <- 1 - abl90
    ut90 <- caa * exp(alp * (   0.009375 - rtum)) + cbb * exp(-alp * (   0.009375 - rin))
    ut090 <- caa * exp(alp * (rin - rtum)) + cbb
    prs90 <- pe_tum + via90 * ut90 /    0.009375 + abl90 * ut090 / rin
    df90 <- abl90 * dfree_abl + via90 * dfree_tum
    db90 <- abl90 * dbound_abl + via90 * dbound_tum
    abl91 <- 1 - (rin <   0.0094499)
    via91 <- 1 - abl91
    ut91 <- caa * exp(alp * (   0.009425 - rtum)) + cbb * exp(-alp * (   0.009425 - rin))
    ut091 <- caa * exp(alp * (rin - rtum)) + cbb
    prs91 <- pe_tum + via91 * ut91 /    0.009425 + abl91 * ut091 / rin
    df91 <- abl91 * dfree_abl + via91 * dfree_tum
    db91 <- abl91 * dbound_abl + via91 * dbound_tum
    abl92 <- 1 - (rin <   0.0094999)
    via92 <- 1 - abl92
    ut92 <- caa * exp(alp * (   0.009475 - rtum)) + cbb * exp(-alp * (   0.009475 - rin))
    ut092 <- caa * exp(alp * (rin - rtum)) + cbb
    prs92 <- pe_tum + via92 * ut92 /    0.009475 + abl92 * ut092 / rin
    df92 <- abl92 * dfree_abl + via92 * dfree_tum
    db92 <- abl92 * dbound_abl + via92 * dbound_tum
    abl93 <- 1 - (rin <   0.0095499)
    via93 <- 1 - abl93
    ut93 <- caa * exp(alp * (   0.009525 - rtum)) + cbb * exp(-alp * (   0.009525 - rin))
    ut093 <- caa * exp(alp * (rin - rtum)) + cbb
    prs93 <- pe_tum + via93 * ut93 /    0.009525 + abl93 * ut093 / rin
    df93 <- abl93 * dfree_abl + via93 * dfree_tum
    db93 <- abl93 * dbound_abl + via93 * dbound_tum
    abl94 <- 1 - (rin <   0.0095999)
    via94 <- 1 - abl94
    ut94 <- caa * exp(alp * (   0.009575 - rtum)) + cbb * exp(-alp * (   0.009575 - rin))
    ut094 <- caa * exp(alp * (rin - rtum)) + cbb
    prs94 <- pe_tum + via94 * ut94 /    0.009575 + abl94 * ut094 / rin
    df94 <- abl94 * dfree_abl + via94 * dfree_tum
    db94 <- abl94 * dbound_abl + via94 * dbound_tum
    abl95 <- 1 - (rin <   0.0096499)
    via95 <- 1 - abl95
    ut95 <- caa * exp(alp * (   0.009625 - rtum)) + cbb * exp(-alp * (   0.009625 - rin))
    ut095 <- caa * exp(alp * (rin - rtum)) + cbb
    prs95 <- pe_tum + via95 * ut95 /    0.009625 + abl95 * ut095 / rin
    df95 <- abl95 * dfree_abl + via95 * dfree_tum
    db95 <- abl95 * dbound_abl + via95 * dbound_tum
    abl96 <- 1 - (rin <   0.0096999)
    via96 <- 1 - abl96
    ut96 <- caa * exp(alp * (   0.009675 - rtum)) + cbb * exp(-alp * (   0.009675 - rin))
    ut096 <- caa * exp(alp * (rin - rtum)) + cbb
    prs96 <- pe_tum + via96 * ut96 /    0.009675 + abl96 * ut096 / rin
    df96 <- abl96 * dfree_abl + via96 * dfree_tum
    db96 <- abl96 * dbound_abl + via96 * dbound_tum
    abl97 <- 1 - (rin <   0.0097499)
    via97 <- 1 - abl97
    ut97 <- caa * exp(alp * (   0.009725 - rtum)) + cbb * exp(-alp * (   0.009725 - rin))
    ut097 <- caa * exp(alp * (rin - rtum)) + cbb
    prs97 <- pe_tum + via97 * ut97 /    0.009725 + abl97 * ut097 / rin
    df97 <- abl97 * dfree_abl + via97 * dfree_tum
    db97 <- abl97 * dbound_abl + via97 * dbound_tum
    abl98 <- 1 - (rin <   0.0097999)
    via98 <- 1 - abl98
    ut98 <- caa * exp(alp * (   0.009775 - rtum)) + cbb * exp(-alp * (   0.009775 - rin))
    ut098 <- caa * exp(alp * (rin - rtum)) + cbb
    prs98 <- pe_tum + via98 * ut98 /    0.009775 + abl98 * ut098 / rin
    df98 <- abl98 * dfree_abl + via98 * dfree_tum
    db98 <- abl98 * dbound_abl + via98 * dbound_tum
    abl99 <- 1 - (rin <   0.0098499)
    via99 <- 1 - abl99
    ut99 <- caa * exp(alp * (   0.009825 - rtum)) + cbb * exp(-alp * (   0.009825 - rin))
    ut099 <- caa * exp(alp * (rin - rtum)) + cbb
    prs99 <- pe_tum + via99 * ut99 /    0.009825 + abl99 * ut099 / rin
    df99 <- abl99 * dfree_abl + via99 * dfree_tum
    db99 <- abl99 * dbound_abl + via99 * dbound_tum
    abl100 <- 1 - (rin <   0.0098999)
    via100 <- 1 - abl100
    ut100 <- caa * exp(alp * (   0.009875 - rtum)) + cbb * exp(-alp * (   0.009875 - rin))
    ut0100 <- caa * exp(alp * (rin - rtum)) + cbb
    prs100 <- pe_tum + via100 * ut100 /    0.009875 + abl100 * ut0100 / rin
    df100 <- abl100 * dfree_abl + via100 * dfree_tum
    db100 <- abl100 * dbound_abl + via100 * dbound_tum
    abl101 <- 1 - (rin <   0.0099499)
    via101 <- 1 - abl101
    ut101 <- caa * exp(alp * (   0.009925 - rtum)) + cbb * exp(-alp * (   0.009925 - rin))
    ut0101 <- caa * exp(alp * (rin - rtum)) + cbb
    prs101 <- pe_tum + via101 * ut101 /    0.009925 + abl101 * ut0101 / rin
    df101 <- abl101 * dfree_abl + via101 * dfree_tum
    db101 <- abl101 * dbound_abl + via101 * dbound_tum
    abl102 <- 1 - (rin <   0.0099999)
    via102 <- 1 - abl102
    ut102 <- caa * exp(alp * (   0.009975 - rtum)) + cbb * exp(-alp * (   0.009975 - rin))
    ut0102 <- caa * exp(alp * (rin - rtum)) + cbb
    prs102 <- pe_tum + via102 * ut102 /    0.009975 + abl102 * ut0102 / rin
    df102 <- abl102 * dfree_abl + via102 * dfree_tum
    db102 <- abl102 * dbound_abl + via102 * dbound_tum
    prs103 <- pe_nor + (ccc * exp(bet * (   0.010025 - rnor)) + cdd * exp(-bet * (   0.010025 - rtum))) /    0.010025
    prs104 <- pe_nor + (ccc * exp(bet * (   0.010075 - rnor)) + cdd * exp(-bet * (   0.010075 - rtum))) /    0.010075
    prs105 <- pe_nor + (ccc * exp(bet * (   0.010125 - rnor)) + cdd * exp(-bet * (   0.010125 - rtum))) /    0.010125
    prs106 <- pe_nor + (ccc * exp(bet * (   0.010175 - rnor)) + cdd * exp(-bet * (   0.010175 - rtum))) /    0.010175
    prs107 <- pe_nor + (ccc * exp(bet * (   0.010225 - rnor)) + cdd * exp(-bet * (   0.010225 - rtum))) /    0.010225
    prs108 <- pe_nor + (ccc * exp(bet * (   0.010275 - rnor)) + cdd * exp(-bet * (   0.010275 - rtum))) /    0.010275
    prs109 <- pe_nor + (ccc * exp(bet * (   0.010325 - rnor)) + cdd * exp(-bet * (   0.010325 - rtum))) /    0.010325
    prs110 <- pe_nor + (ccc * exp(bet * (   0.010375 - rnor)) + cdd * exp(-bet * (   0.010375 - rtum))) /    0.010375
    prs111 <- pe_nor + (ccc * exp(bet * (   0.010425 - rnor)) + cdd * exp(-bet * (   0.010425 - rtum))) /    0.010425
    prs112 <- pe_nor + (ccc * exp(bet * (   0.010475 - rnor)) + cdd * exp(-bet * (   0.010475 - rtum))) /    0.010475
    prs113 <- pe_nor + (ccc * exp(bet * (    0.01055 - rnor)) + cdd * exp(-bet * (    0.01055 - rtum))) /     0.01055
    prs114 <- pe_nor + (ccc * exp(bet * (    0.01065 - rnor)) + cdd * exp(-bet * (    0.01065 - rtum))) /     0.01065
    prs115 <- pe_nor + (ccc * exp(bet * (    0.01075 - rnor)) + cdd * exp(-bet * (    0.01075 - rtum))) /     0.01075
    prs116 <- pe_nor + (ccc * exp(bet * (    0.01085 - rnor)) + cdd * exp(-bet * (    0.01085 - rtum))) /     0.01085
    prs117 <- pe_nor + (ccc * exp(bet * (    0.01095 - rnor)) + cdd * exp(-bet * (    0.01095 - rtum))) /     0.01095
    prs118 <- pe_nor + (ccc * exp(bet * (    0.01105 - rnor)) + cdd * exp(-bet * (    0.01105 - rtum))) /     0.01105
    prs119 <- pe_nor + (ccc * exp(bet * (    0.01115 - rnor)) + cdd * exp(-bet * (    0.01115 - rtum))) /     0.01115
    prs120 <- pe_nor + (ccc * exp(bet * (    0.01125 - rnor)) + cdd * exp(-bet * (    0.01125 - rtum))) /     0.01125
    prs121 <- pe_nor + (ccc * exp(bet * (    0.01135 - rnor)) + cdd * exp(-bet * (    0.01135 - rtum))) /     0.01135
    prs122 <- pe_nor + (ccc * exp(bet * (    0.01145 - rnor)) + cdd * exp(-bet * (    0.01145 - rtum))) /     0.01145
    prs123 <- pe_nor + (ccc * exp(bet * (   0.011625 - rnor)) + cdd * exp(-bet * (   0.011625 - rtum))) /    0.011625
    prs124 <- pe_nor + (ccc * exp(bet * (   0.011875 - rnor)) + cdd * exp(-bet * (   0.011875 - rtum))) /    0.011875
    prs125 <- pe_nor + (ccc * exp(bet * (   0.012125 - rnor)) + cdd * exp(-bet * (   0.012125 - rtum))) /    0.012125
    prs126 <- pe_nor + (ccc * exp(bet * (   0.012375 - rnor)) + cdd * exp(-bet * (   0.012375 - rtum))) /    0.012375
    prs127 <- pe_nor + (ccc * exp(bet * (   0.012625 - rnor)) + cdd * exp(-bet * (   0.012625 - rtum))) /    0.012625
    prs128 <- pe_nor + (ccc * exp(bet * (   0.012875 - rnor)) + cdd * exp(-bet * (   0.012875 - rtum))) /    0.012875
    prs129 <- pe_nor + (ccc * exp(bet * (   0.013125 - rnor)) + cdd * exp(-bet * (   0.013125 - rtum))) /    0.013125
    prs130 <- pe_nor + (ccc * exp(bet * (   0.013375 - rnor)) + cdd * exp(-bet * (   0.013375 - rtum))) /    0.013375
    prs131 <- pe_nor + (ccc * exp(bet * (    0.01375 - rnor)) + cdd * exp(-bet * (    0.01375 - rtum))) /     0.01375
    prs132 <- pe_nor + (ccc * exp(bet * (    0.01425 - rnor)) + cdd * exp(-bet * (    0.01425 - rtum))) /     0.01425
    prs133 <- pe_nor + (ccc * exp(bet * (    0.01475 - rnor)) + cdd * exp(-bet * (    0.01475 - rtum))) /     0.01475

    # Interstitial velocity (m/s) at interior shell faces, v = -k dP/dr
    eu1 <- caa * exp(alp * (    0.00155 - rtum))
    ed1 <- cbb * exp(-alp * (    0.00155 - rin))
    vel1 <- -(rin <   0.0015499) * khyd_tum * (alp * (eu1 - ed1) /     0.00155 - (eu1 + ed1) /  2.4025e-06)
    eu2 <- caa * exp(alp * (     0.0016 - rtum))
    ed2 <- cbb * exp(-alp * (     0.0016 - rin))
    vel2 <- -(rin <   0.0015999) * khyd_tum * (alp * (eu2 - ed2) /      0.0016 - (eu2 + ed2) /    2.56e-06)
    eu3 <- caa * exp(alp * (    0.00165 - rtum))
    ed3 <- cbb * exp(-alp * (    0.00165 - rin))
    vel3 <- -(rin <   0.0016499) * khyd_tum * (alp * (eu3 - ed3) /     0.00165 - (eu3 + ed3) /  2.7225e-06)
    eu4 <- caa * exp(alp * (     0.0017 - rtum))
    ed4 <- cbb * exp(-alp * (     0.0017 - rin))
    vel4 <- -(rin <   0.0016999) * khyd_tum * (alp * (eu4 - ed4) /      0.0017 - (eu4 + ed4) /    2.89e-06)
    eu5 <- caa * exp(alp * (    0.00175 - rtum))
    ed5 <- cbb * exp(-alp * (    0.00175 - rin))
    vel5 <- -(rin <   0.0017499) * khyd_tum * (alp * (eu5 - ed5) /     0.00175 - (eu5 + ed5) /  3.0625e-06)
    eu6 <- caa * exp(alp * (     0.0018 - rtum))
    ed6 <- cbb * exp(-alp * (     0.0018 - rin))
    vel6 <- -(rin <   0.0017999) * khyd_tum * (alp * (eu6 - ed6) /      0.0018 - (eu6 + ed6) /    3.24e-06)
    eu7 <- caa * exp(alp * (    0.00185 - rtum))
    ed7 <- cbb * exp(-alp * (    0.00185 - rin))
    vel7 <- -(rin <   0.0018499) * khyd_tum * (alp * (eu7 - ed7) /     0.00185 - (eu7 + ed7) /  3.4225e-06)
    eu8 <- caa * exp(alp * (     0.0019 - rtum))
    ed8 <- cbb * exp(-alp * (     0.0019 - rin))
    vel8 <- -(rin <   0.0018999) * khyd_tum * (alp * (eu8 - ed8) /      0.0019 - (eu8 + ed8) /    3.61e-06)
    eu9 <- caa * exp(alp * (    0.00195 - rtum))
    ed9 <- cbb * exp(-alp * (    0.00195 - rin))
    vel9 <- -(rin <   0.0019499) * khyd_tum * (alp * (eu9 - ed9) /     0.00195 - (eu9 + ed9) /  3.8025e-06)
    eu10 <- caa * exp(alp * (      0.002 - rtum))
    ed10 <- cbb * exp(-alp * (      0.002 - rin))
    vel10 <- -(rin <   0.0019999) * khyd_tum * (alp * (eu10 - ed10) /       0.002 - (eu10 + ed10) /       4e-06)
    eu11 <- caa * exp(alp * (    0.00205 - rtum))
    ed11 <- cbb * exp(-alp * (    0.00205 - rin))
    vel11 <- -(rin <   0.0020499) * khyd_tum * (alp * (eu11 - ed11) /     0.00205 - (eu11 + ed11) /  4.2025e-06)
    eu12 <- caa * exp(alp * (     0.0021 - rtum))
    ed12 <- cbb * exp(-alp * (     0.0021 - rin))
    vel12 <- -(rin <   0.0020999) * khyd_tum * (alp * (eu12 - ed12) /      0.0021 - (eu12 + ed12) /    4.41e-06)
    eu13 <- caa * exp(alp * (    0.00215 - rtum))
    ed13 <- cbb * exp(-alp * (    0.00215 - rin))
    vel13 <- -(rin <   0.0021499) * khyd_tum * (alp * (eu13 - ed13) /     0.00215 - (eu13 + ed13) /  4.6225e-06)
    eu14 <- caa * exp(alp * (     0.0022 - rtum))
    ed14 <- cbb * exp(-alp * (     0.0022 - rin))
    vel14 <- -(rin <   0.0021999) * khyd_tum * (alp * (eu14 - ed14) /      0.0022 - (eu14 + ed14) /    4.84e-06)
    eu15 <- caa * exp(alp * (    0.00225 - rtum))
    ed15 <- cbb * exp(-alp * (    0.00225 - rin))
    vel15 <- -(rin <   0.0022499) * khyd_tum * (alp * (eu15 - ed15) /     0.00225 - (eu15 + ed15) /  5.0625e-06)
    eu16 <- caa * exp(alp * (     0.0023 - rtum))
    ed16 <- cbb * exp(-alp * (     0.0023 - rin))
    vel16 <- -(rin <   0.0022999) * khyd_tum * (alp * (eu16 - ed16) /      0.0023 - (eu16 + ed16) /    5.29e-06)
    eu17 <- caa * exp(alp * (    0.00235 - rtum))
    ed17 <- cbb * exp(-alp * (    0.00235 - rin))
    vel17 <- -(rin <   0.0023499) * khyd_tum * (alp * (eu17 - ed17) /     0.00235 - (eu17 + ed17) /  5.5225e-06)
    eu18 <- caa * exp(alp * (     0.0024 - rtum))
    ed18 <- cbb * exp(-alp * (     0.0024 - rin))
    vel18 <- -(rin <   0.0023999) * khyd_tum * (alp * (eu18 - ed18) /      0.0024 - (eu18 + ed18) /    5.76e-06)
    eu19 <- caa * exp(alp * (    0.00245 - rtum))
    ed19 <- cbb * exp(-alp * (    0.00245 - rin))
    vel19 <- -(rin <   0.0024499) * khyd_tum * (alp * (eu19 - ed19) /     0.00245 - (eu19 + ed19) /  6.0025e-06)
    eu20 <- caa * exp(alp * (     0.0025 - rtum))
    ed20 <- cbb * exp(-alp * (     0.0025 - rin))
    vel20 <- -(rin <   0.0024999) * khyd_tum * (alp * (eu20 - ed20) /      0.0025 - (eu20 + ed20) /    6.25e-06)
    eu21 <- caa * exp(alp * (     0.0026 - rtum))
    ed21 <- cbb * exp(-alp * (     0.0026 - rin))
    vel21 <- -(rin <   0.0025999) * khyd_tum * (alp * (eu21 - ed21) /      0.0026 - (eu21 + ed21) /    6.76e-06)
    eu22 <- caa * exp(alp * (     0.0027 - rtum))
    ed22 <- cbb * exp(-alp * (     0.0027 - rin))
    vel22 <- -(rin <   0.0026999) * khyd_tum * (alp * (eu22 - ed22) /      0.0027 - (eu22 + ed22) /    7.29e-06)
    eu23 <- caa * exp(alp * (     0.0028 - rtum))
    ed23 <- cbb * exp(-alp * (     0.0028 - rin))
    vel23 <- -(rin <   0.0027999) * khyd_tum * (alp * (eu23 - ed23) /      0.0028 - (eu23 + ed23) /    7.84e-06)
    eu24 <- caa * exp(alp * (     0.0029 - rtum))
    ed24 <- cbb * exp(-alp * (     0.0029 - rin))
    vel24 <- -(rin <   0.0028999) * khyd_tum * (alp * (eu24 - ed24) /      0.0029 - (eu24 + ed24) /    8.41e-06)
    eu25 <- caa * exp(alp * (      0.003 - rtum))
    ed25 <- cbb * exp(-alp * (      0.003 - rin))
    vel25 <- -(rin <   0.0029999) * khyd_tum * (alp * (eu25 - ed25) /       0.003 - (eu25 + ed25) /       9e-06)
    eu26 <- caa * exp(alp * (     0.0031 - rtum))
    ed26 <- cbb * exp(-alp * (     0.0031 - rin))
    vel26 <- -(rin <   0.0030999) * khyd_tum * (alp * (eu26 - ed26) /      0.0031 - (eu26 + ed26) /    9.61e-06)
    eu27 <- caa * exp(alp * (     0.0032 - rtum))
    ed27 <- cbb * exp(-alp * (     0.0032 - rin))
    vel27 <- -(rin <   0.0031999) * khyd_tum * (alp * (eu27 - ed27) /      0.0032 - (eu27 + ed27) /   1.024e-05)
    eu28 <- caa * exp(alp * (     0.0033 - rtum))
    ed28 <- cbb * exp(-alp * (     0.0033 - rin))
    vel28 <- -(rin <   0.0032999) * khyd_tum * (alp * (eu28 - ed28) /      0.0033 - (eu28 + ed28) /   1.089e-05)
    eu29 <- caa * exp(alp * (     0.0034 - rtum))
    ed29 <- cbb * exp(-alp * (     0.0034 - rin))
    vel29 <- -(rin <   0.0033999) * khyd_tum * (alp * (eu29 - ed29) /      0.0034 - (eu29 + ed29) /   1.156e-05)
    eu30 <- caa * exp(alp * (     0.0035 - rtum))
    ed30 <- cbb * exp(-alp * (     0.0035 - rin))
    vel30 <- -(rin <   0.0034999) * khyd_tum * (alp * (eu30 - ed30) /      0.0035 - (eu30 + ed30) /   1.225e-05)
    eu31 <- caa * exp(alp * (    0.00375 - rtum))
    ed31 <- cbb * exp(-alp * (    0.00375 - rin))
    vel31 <- -(rin <   0.0037499) * khyd_tum * (alp * (eu31 - ed31) /     0.00375 - (eu31 + ed31) / 1.40625e-05)
    eu32 <- caa * exp(alp * (      0.004 - rtum))
    ed32 <- cbb * exp(-alp * (      0.004 - rin))
    vel32 <- -(rin <   0.0039999) * khyd_tum * (alp * (eu32 - ed32) /       0.004 - (eu32 + ed32) /     1.6e-05)
    eu33 <- caa * exp(alp * (    0.00425 - rtum))
    ed33 <- cbb * exp(-alp * (    0.00425 - rin))
    vel33 <- -(rin <   0.0042499) * khyd_tum * (alp * (eu33 - ed33) /     0.00425 - (eu33 + ed33) / 1.80625e-05)
    eu34 <- caa * exp(alp * (     0.0045 - rtum))
    ed34 <- cbb * exp(-alp * (     0.0045 - rin))
    vel34 <- -(rin <   0.0044999) * khyd_tum * (alp * (eu34 - ed34) /      0.0045 - (eu34 + ed34) /   2.025e-05)
    eu35 <- caa * exp(alp * (    0.00475 - rtum))
    ed35 <- cbb * exp(-alp * (    0.00475 - rin))
    vel35 <- -(rin <   0.0047499) * khyd_tum * (alp * (eu35 - ed35) /     0.00475 - (eu35 + ed35) / 2.25625e-05)
    eu36 <- caa * exp(alp * (      0.005 - rtum))
    ed36 <- cbb * exp(-alp * (      0.005 - rin))
    vel36 <- -(rin <   0.0049999) * khyd_tum * (alp * (eu36 - ed36) /       0.005 - (eu36 + ed36) /     2.5e-05)
    eu37 <- caa * exp(alp * (    0.00525 - rtum))
    ed37 <- cbb * exp(-alp * (    0.00525 - rin))
    vel37 <- -(rin <   0.0052499) * khyd_tum * (alp * (eu37 - ed37) /     0.00525 - (eu37 + ed37) / 2.75625e-05)
    eu38 <- caa * exp(alp * (     0.0055 - rtum))
    ed38 <- cbb * exp(-alp * (     0.0055 - rin))
    vel38 <- -(rin <   0.0054999) * khyd_tum * (alp * (eu38 - ed38) /      0.0055 - (eu38 + ed38) /   3.025e-05)
    eu39 <- caa * exp(alp * (    0.00575 - rtum))
    ed39 <- cbb * exp(-alp * (    0.00575 - rin))
    vel39 <- -(rin <   0.0057499) * khyd_tum * (alp * (eu39 - ed39) /     0.00575 - (eu39 + ed39) / 3.30625e-05)
    eu40 <- caa * exp(alp * (      0.006 - rtum))
    ed40 <- cbb * exp(-alp * (      0.006 - rin))
    vel40 <- -(rin <   0.0059999) * khyd_tum * (alp * (eu40 - ed40) /       0.006 - (eu40 + ed40) /     3.6e-05)
    eu41 <- caa * exp(alp * (    0.00625 - rtum))
    ed41 <- cbb * exp(-alp * (    0.00625 - rin))
    vel41 <- -(rin <   0.0062499) * khyd_tum * (alp * (eu41 - ed41) /     0.00625 - (eu41 + ed41) / 3.90625e-05)
    eu42 <- caa * exp(alp * (     0.0065 - rtum))
    ed42 <- cbb * exp(-alp * (     0.0065 - rin))
    vel42 <- -(rin <   0.0064999) * khyd_tum * (alp * (eu42 - ed42) /      0.0065 - (eu42 + ed42) /   4.225e-05)
    eu43 <- caa * exp(alp * (     0.0066 - rtum))
    ed43 <- cbb * exp(-alp * (     0.0066 - rin))
    vel43 <- -(rin <   0.0065999) * khyd_tum * (alp * (eu43 - ed43) /      0.0066 - (eu43 + ed43) /   4.356e-05)
    eu44 <- caa * exp(alp * (     0.0067 - rtum))
    ed44 <- cbb * exp(-alp * (     0.0067 - rin))
    vel44 <- -(rin <   0.0066999) * khyd_tum * (alp * (eu44 - ed44) /      0.0067 - (eu44 + ed44) /   4.489e-05)
    eu45 <- caa * exp(alp * (     0.0068 - rtum))
    ed45 <- cbb * exp(-alp * (     0.0068 - rin))
    vel45 <- -(rin <   0.0067999) * khyd_tum * (alp * (eu45 - ed45) /      0.0068 - (eu45 + ed45) /   4.624e-05)
    eu46 <- caa * exp(alp * (     0.0069 - rtum))
    ed46 <- cbb * exp(-alp * (     0.0069 - rin))
    vel46 <- -(rin <   0.0068999) * khyd_tum * (alp * (eu46 - ed46) /      0.0069 - (eu46 + ed46) /   4.761e-05)
    eu47 <- caa * exp(alp * (      0.007 - rtum))
    ed47 <- cbb * exp(-alp * (      0.007 - rin))
    vel47 <- -(rin <   0.0069999) * khyd_tum * (alp * (eu47 - ed47) /       0.007 - (eu47 + ed47) /     4.9e-05)
    eu48 <- caa * exp(alp * (     0.0071 - rtum))
    ed48 <- cbb * exp(-alp * (     0.0071 - rin))
    vel48 <- -(rin <   0.0070999) * khyd_tum * (alp * (eu48 - ed48) /      0.0071 - (eu48 + ed48) /   5.041e-05)
    eu49 <- caa * exp(alp * (     0.0072 - rtum))
    ed49 <- cbb * exp(-alp * (     0.0072 - rin))
    vel49 <- -(rin <   0.0071999) * khyd_tum * (alp * (eu49 - ed49) /      0.0072 - (eu49 + ed49) /   5.184e-05)
    eu50 <- caa * exp(alp * (     0.0073 - rtum))
    ed50 <- cbb * exp(-alp * (     0.0073 - rin))
    vel50 <- -(rin <   0.0072999) * khyd_tum * (alp * (eu50 - ed50) /      0.0073 - (eu50 + ed50) /   5.329e-05)
    eu51 <- caa * exp(alp * (     0.0074 - rtum))
    ed51 <- cbb * exp(-alp * (     0.0074 - rin))
    vel51 <- -(rin <   0.0073999) * khyd_tum * (alp * (eu51 - ed51) /      0.0074 - (eu51 + ed51) /   5.476e-05)
    eu52 <- caa * exp(alp * (     0.0075 - rtum))
    ed52 <- cbb * exp(-alp * (     0.0075 - rin))
    vel52 <- -(rin <   0.0074999) * khyd_tum * (alp * (eu52 - ed52) /      0.0075 - (eu52 + ed52) /   5.625e-05)
    eu53 <- caa * exp(alp * (    0.00755 - rtum))
    ed53 <- cbb * exp(-alp * (    0.00755 - rin))
    vel53 <- -(rin <   0.0075499) * khyd_tum * (alp * (eu53 - ed53) /     0.00755 - (eu53 + ed53) / 5.70025e-05)
    eu54 <- caa * exp(alp * (     0.0076 - rtum))
    ed54 <- cbb * exp(-alp * (     0.0076 - rin))
    vel54 <- -(rin <   0.0075999) * khyd_tum * (alp * (eu54 - ed54) /      0.0076 - (eu54 + ed54) /   5.776e-05)
    eu55 <- caa * exp(alp * (    0.00765 - rtum))
    ed55 <- cbb * exp(-alp * (    0.00765 - rin))
    vel55 <- -(rin <   0.0076499) * khyd_tum * (alp * (eu55 - ed55) /     0.00765 - (eu55 + ed55) / 5.85225e-05)
    eu56 <- caa * exp(alp * (     0.0077 - rtum))
    ed56 <- cbb * exp(-alp * (     0.0077 - rin))
    vel56 <- -(rin <   0.0076999) * khyd_tum * (alp * (eu56 - ed56) /      0.0077 - (eu56 + ed56) /   5.929e-05)
    eu57 <- caa * exp(alp * (    0.00775 - rtum))
    ed57 <- cbb * exp(-alp * (    0.00775 - rin))
    vel57 <- -(rin <   0.0077499) * khyd_tum * (alp * (eu57 - ed57) /     0.00775 - (eu57 + ed57) / 6.00625e-05)
    eu58 <- caa * exp(alp * (     0.0078 - rtum))
    ed58 <- cbb * exp(-alp * (     0.0078 - rin))
    vel58 <- -(rin <   0.0077999) * khyd_tum * (alp * (eu58 - ed58) /      0.0078 - (eu58 + ed58) /   6.084e-05)
    eu59 <- caa * exp(alp * (    0.00785 - rtum))
    ed59 <- cbb * exp(-alp * (    0.00785 - rin))
    vel59 <- -(rin <   0.0078499) * khyd_tum * (alp * (eu59 - ed59) /     0.00785 - (eu59 + ed59) / 6.16225e-05)
    eu60 <- caa * exp(alp * (     0.0079 - rtum))
    ed60 <- cbb * exp(-alp * (     0.0079 - rin))
    vel60 <- -(rin <   0.0078999) * khyd_tum * (alp * (eu60 - ed60) /      0.0079 - (eu60 + ed60) /   6.241e-05)
    eu61 <- caa * exp(alp * (    0.00795 - rtum))
    ed61 <- cbb * exp(-alp * (    0.00795 - rin))
    vel61 <- -(rin <   0.0079499) * khyd_tum * (alp * (eu61 - ed61) /     0.00795 - (eu61 + ed61) / 6.32025e-05)
    eu62 <- caa * exp(alp * (      0.008 - rtum))
    ed62 <- cbb * exp(-alp * (      0.008 - rin))
    vel62 <- -(rin <   0.0079999) * khyd_tum * (alp * (eu62 - ed62) /       0.008 - (eu62 + ed62) /     6.4e-05)
    eu63 <- caa * exp(alp * (    0.00805 - rtum))
    ed63 <- cbb * exp(-alp * (    0.00805 - rin))
    vel63 <- -(rin <   0.0080499) * khyd_tum * (alp * (eu63 - ed63) /     0.00805 - (eu63 + ed63) / 6.48025e-05)
    eu64 <- caa * exp(alp * (     0.0081 - rtum))
    ed64 <- cbb * exp(-alp * (     0.0081 - rin))
    vel64 <- -(rin <   0.0080999) * khyd_tum * (alp * (eu64 - ed64) /      0.0081 - (eu64 + ed64) /   6.561e-05)
    eu65 <- caa * exp(alp * (    0.00815 - rtum))
    ed65 <- cbb * exp(-alp * (    0.00815 - rin))
    vel65 <- -(rin <   0.0081499) * khyd_tum * (alp * (eu65 - ed65) /     0.00815 - (eu65 + ed65) / 6.64225e-05)
    eu66 <- caa * exp(alp * (     0.0082 - rtum))
    ed66 <- cbb * exp(-alp * (     0.0082 - rin))
    vel66 <- -(rin <   0.0081999) * khyd_tum * (alp * (eu66 - ed66) /      0.0082 - (eu66 + ed66) /   6.724e-05)
    eu67 <- caa * exp(alp * (    0.00825 - rtum))
    ed67 <- cbb * exp(-alp * (    0.00825 - rin))
    vel67 <- -(rin <   0.0082499) * khyd_tum * (alp * (eu67 - ed67) /     0.00825 - (eu67 + ed67) / 6.80625e-05)
    eu68 <- caa * exp(alp * (     0.0083 - rtum))
    ed68 <- cbb * exp(-alp * (     0.0083 - rin))
    vel68 <- -(rin <   0.0082999) * khyd_tum * (alp * (eu68 - ed68) /      0.0083 - (eu68 + ed68) /   6.889e-05)
    eu69 <- caa * exp(alp * (    0.00835 - rtum))
    ed69 <- cbb * exp(-alp * (    0.00835 - rin))
    vel69 <- -(rin <   0.0083499) * khyd_tum * (alp * (eu69 - ed69) /     0.00835 - (eu69 + ed69) / 6.97225e-05)
    eu70 <- caa * exp(alp * (     0.0084 - rtum))
    ed70 <- cbb * exp(-alp * (     0.0084 - rin))
    vel70 <- -(rin <   0.0083999) * khyd_tum * (alp * (eu70 - ed70) /      0.0084 - (eu70 + ed70) /   7.056e-05)
    eu71 <- caa * exp(alp * (    0.00845 - rtum))
    ed71 <- cbb * exp(-alp * (    0.00845 - rin))
    vel71 <- -(rin <   0.0084499) * khyd_tum * (alp * (eu71 - ed71) /     0.00845 - (eu71 + ed71) / 7.14025e-05)
    eu72 <- caa * exp(alp * (     0.0085 - rtum))
    ed72 <- cbb * exp(-alp * (     0.0085 - rin))
    vel72 <- -(rin <   0.0084999) * khyd_tum * (alp * (eu72 - ed72) /      0.0085 - (eu72 + ed72) /   7.225e-05)
    eu73 <- caa * exp(alp * (    0.00855 - rtum))
    ed73 <- cbb * exp(-alp * (    0.00855 - rin))
    vel73 <- -(rin <   0.0085499) * khyd_tum * (alp * (eu73 - ed73) /     0.00855 - (eu73 + ed73) / 7.31025e-05)
    eu74 <- caa * exp(alp * (     0.0086 - rtum))
    ed74 <- cbb * exp(-alp * (     0.0086 - rin))
    vel74 <- -(rin <   0.0085999) * khyd_tum * (alp * (eu74 - ed74) /      0.0086 - (eu74 + ed74) /   7.396e-05)
    eu75 <- caa * exp(alp * (    0.00865 - rtum))
    ed75 <- cbb * exp(-alp * (    0.00865 - rin))
    vel75 <- -(rin <   0.0086499) * khyd_tum * (alp * (eu75 - ed75) /     0.00865 - (eu75 + ed75) / 7.48225e-05)
    eu76 <- caa * exp(alp * (     0.0087 - rtum))
    ed76 <- cbb * exp(-alp * (     0.0087 - rin))
    vel76 <- -(rin <   0.0086999) * khyd_tum * (alp * (eu76 - ed76) /      0.0087 - (eu76 + ed76) /   7.569e-05)
    eu77 <- caa * exp(alp * (    0.00875 - rtum))
    ed77 <- cbb * exp(-alp * (    0.00875 - rin))
    vel77 <- -(rin <   0.0087499) * khyd_tum * (alp * (eu77 - ed77) /     0.00875 - (eu77 + ed77) / 7.65625e-05)
    eu78 <- caa * exp(alp * (     0.0088 - rtum))
    ed78 <- cbb * exp(-alp * (     0.0088 - rin))
    vel78 <- -(rin <   0.0087999) * khyd_tum * (alp * (eu78 - ed78) /      0.0088 - (eu78 + ed78) /   7.744e-05)
    eu79 <- caa * exp(alp * (    0.00885 - rtum))
    ed79 <- cbb * exp(-alp * (    0.00885 - rin))
    vel79 <- -(rin <   0.0088499) * khyd_tum * (alp * (eu79 - ed79) /     0.00885 - (eu79 + ed79) / 7.83225e-05)
    eu80 <- caa * exp(alp * (     0.0089 - rtum))
    ed80 <- cbb * exp(-alp * (     0.0089 - rin))
    vel80 <- -(rin <   0.0088999) * khyd_tum * (alp * (eu80 - ed80) /      0.0089 - (eu80 + ed80) /   7.921e-05)
    eu81 <- caa * exp(alp * (    0.00895 - rtum))
    ed81 <- cbb * exp(-alp * (    0.00895 - rin))
    vel81 <- -(rin <   0.0089499) * khyd_tum * (alp * (eu81 - ed81) /     0.00895 - (eu81 + ed81) / 8.01025e-05)
    eu82 <- caa * exp(alp * (      0.009 - rtum))
    ed82 <- cbb * exp(-alp * (      0.009 - rin))
    vel82 <- -(rin <   0.0089999) * khyd_tum * (alp * (eu82 - ed82) /       0.009 - (eu82 + ed82) /     8.1e-05)
    eu83 <- caa * exp(alp * (    0.00905 - rtum))
    ed83 <- cbb * exp(-alp * (    0.00905 - rin))
    vel83 <- -(rin <   0.0090499) * khyd_tum * (alp * (eu83 - ed83) /     0.00905 - (eu83 + ed83) / 8.19025e-05)
    eu84 <- caa * exp(alp * (     0.0091 - rtum))
    ed84 <- cbb * exp(-alp * (     0.0091 - rin))
    vel84 <- -(rin <   0.0090999) * khyd_tum * (alp * (eu84 - ed84) /      0.0091 - (eu84 + ed84) /   8.281e-05)
    eu85 <- caa * exp(alp * (    0.00915 - rtum))
    ed85 <- cbb * exp(-alp * (    0.00915 - rin))
    vel85 <- -(rin <   0.0091499) * khyd_tum * (alp * (eu85 - ed85) /     0.00915 - (eu85 + ed85) / 8.37225e-05)
    eu86 <- caa * exp(alp * (     0.0092 - rtum))
    ed86 <- cbb * exp(-alp * (     0.0092 - rin))
    vel86 <- -(rin <   0.0091999) * khyd_tum * (alp * (eu86 - ed86) /      0.0092 - (eu86 + ed86) /   8.464e-05)
    eu87 <- caa * exp(alp * (    0.00925 - rtum))
    ed87 <- cbb * exp(-alp * (    0.00925 - rin))
    vel87 <- -(rin <   0.0092499) * khyd_tum * (alp * (eu87 - ed87) /     0.00925 - (eu87 + ed87) / 8.55625e-05)
    eu88 <- caa * exp(alp * (     0.0093 - rtum))
    ed88 <- cbb * exp(-alp * (     0.0093 - rin))
    vel88 <- -(rin <   0.0092999) * khyd_tum * (alp * (eu88 - ed88) /      0.0093 - (eu88 + ed88) /   8.649e-05)
    eu89 <- caa * exp(alp * (    0.00935 - rtum))
    ed89 <- cbb * exp(-alp * (    0.00935 - rin))
    vel89 <- -(rin <   0.0093499) * khyd_tum * (alp * (eu89 - ed89) /     0.00935 - (eu89 + ed89) / 8.74225e-05)
    eu90 <- caa * exp(alp * (     0.0094 - rtum))
    ed90 <- cbb * exp(-alp * (     0.0094 - rin))
    vel90 <- -(rin <   0.0093999) * khyd_tum * (alp * (eu90 - ed90) /      0.0094 - (eu90 + ed90) /   8.836e-05)
    eu91 <- caa * exp(alp * (    0.00945 - rtum))
    ed91 <- cbb * exp(-alp * (    0.00945 - rin))
    vel91 <- -(rin <   0.0094499) * khyd_tum * (alp * (eu91 - ed91) /     0.00945 - (eu91 + ed91) / 8.93025e-05)
    eu92 <- caa * exp(alp * (     0.0095 - rtum))
    ed92 <- cbb * exp(-alp * (     0.0095 - rin))
    vel92 <- -(rin <   0.0094999) * khyd_tum * (alp * (eu92 - ed92) /      0.0095 - (eu92 + ed92) /   9.025e-05)
    eu93 <- caa * exp(alp * (    0.00955 - rtum))
    ed93 <- cbb * exp(-alp * (    0.00955 - rin))
    vel93 <- -(rin <   0.0095499) * khyd_tum * (alp * (eu93 - ed93) /     0.00955 - (eu93 + ed93) / 9.12025e-05)
    eu94 <- caa * exp(alp * (     0.0096 - rtum))
    ed94 <- cbb * exp(-alp * (     0.0096 - rin))
    vel94 <- -(rin <   0.0095999) * khyd_tum * (alp * (eu94 - ed94) /      0.0096 - (eu94 + ed94) /   9.216e-05)
    eu95 <- caa * exp(alp * (    0.00965 - rtum))
    ed95 <- cbb * exp(-alp * (    0.00965 - rin))
    vel95 <- -(rin <   0.0096499) * khyd_tum * (alp * (eu95 - ed95) /     0.00965 - (eu95 + ed95) / 9.31225e-05)
    eu96 <- caa * exp(alp * (     0.0097 - rtum))
    ed96 <- cbb * exp(-alp * (     0.0097 - rin))
    vel96 <- -(rin <   0.0096999) * khyd_tum * (alp * (eu96 - ed96) /      0.0097 - (eu96 + ed96) /   9.409e-05)
    eu97 <- caa * exp(alp * (    0.00975 - rtum))
    ed97 <- cbb * exp(-alp * (    0.00975 - rin))
    vel97 <- -(rin <   0.0097499) * khyd_tum * (alp * (eu97 - ed97) /     0.00975 - (eu97 + ed97) / 9.50625e-05)
    eu98 <- caa * exp(alp * (     0.0098 - rtum))
    ed98 <- cbb * exp(-alp * (     0.0098 - rin))
    vel98 <- -(rin <   0.0097999) * khyd_tum * (alp * (eu98 - ed98) /      0.0098 - (eu98 + ed98) /   9.604e-05)
    eu99 <- caa * exp(alp * (    0.00985 - rtum))
    ed99 <- cbb * exp(-alp * (    0.00985 - rin))
    vel99 <- -(rin <   0.0098499) * khyd_tum * (alp * (eu99 - ed99) /     0.00985 - (eu99 + ed99) / 9.70225e-05)
    eu100 <- caa * exp(alp * (     0.0099 - rtum))
    ed100 <- cbb * exp(-alp * (     0.0099 - rin))
    vel100 <- -(rin <   0.0098999) * khyd_tum * (alp * (eu100 - ed100) /      0.0099 - (eu100 + ed100) /   9.801e-05)
    eu101 <- caa * exp(alp * (    0.00995 - rtum))
    ed101 <- cbb * exp(-alp * (    0.00995 - rin))
    vel101 <- -(rin <   0.0099499) * khyd_tum * (alp * (eu101 - ed101) /     0.00995 - (eu101 + ed101) / 9.90025e-05)
    eu102 <- caa * exp(alp * (       0.01 - rtum))
    ed102 <- cbb * exp(-alp * (       0.01 - rin))
    vel102 <- -(rin <   0.0099999) * khyd_tum * (alp * (eu102 - ed102) /        0.01 - (eu102 + ed102) /      0.0001)
    eu103 <- ccc * exp(bet * (    0.01005 - rnor))
    ed103 <- cdd * exp(-bet * (    0.01005 - rtum))
    vel103 <- -khyd_nor * (bet * (eu103 - ed103) /     0.01005 - (eu103 + ed103) / 0.0001010025)
    eu104 <- ccc * exp(bet * (     0.0101 - rnor))
    ed104 <- cdd * exp(-bet * (     0.0101 - rtum))
    vel104 <- -khyd_nor * (bet * (eu104 - ed104) /      0.0101 - (eu104 + ed104) /  0.00010201)
    eu105 <- ccc * exp(bet * (    0.01015 - rnor))
    ed105 <- cdd * exp(-bet * (    0.01015 - rtum))
    vel105 <- -khyd_nor * (bet * (eu105 - ed105) /     0.01015 - (eu105 + ed105) / 0.0001030225)
    eu106 <- ccc * exp(bet * (     0.0102 - rnor))
    ed106 <- cdd * exp(-bet * (     0.0102 - rtum))
    vel106 <- -khyd_nor * (bet * (eu106 - ed106) /      0.0102 - (eu106 + ed106) /  0.00010404)
    eu107 <- ccc * exp(bet * (    0.01025 - rnor))
    ed107 <- cdd * exp(-bet * (    0.01025 - rtum))
    vel107 <- -khyd_nor * (bet * (eu107 - ed107) /     0.01025 - (eu107 + ed107) / 0.0001050625)
    eu108 <- ccc * exp(bet * (     0.0103 - rnor))
    ed108 <- cdd * exp(-bet * (     0.0103 - rtum))
    vel108 <- -khyd_nor * (bet * (eu108 - ed108) /      0.0103 - (eu108 + ed108) /  0.00010609)
    eu109 <- ccc * exp(bet * (    0.01035 - rnor))
    ed109 <- cdd * exp(-bet * (    0.01035 - rtum))
    vel109 <- -khyd_nor * (bet * (eu109 - ed109) /     0.01035 - (eu109 + ed109) / 0.0001071225)
    eu110 <- ccc * exp(bet * (     0.0104 - rnor))
    ed110 <- cdd * exp(-bet * (     0.0104 - rtum))
    vel110 <- -khyd_nor * (bet * (eu110 - ed110) /      0.0104 - (eu110 + ed110) /  0.00010816)
    eu111 <- ccc * exp(bet * (    0.01045 - rnor))
    ed111 <- cdd * exp(-bet * (    0.01045 - rtum))
    vel111 <- -khyd_nor * (bet * (eu111 - ed111) /     0.01045 - (eu111 + ed111) / 0.0001092025)
    eu112 <- ccc * exp(bet * (     0.0105 - rnor))
    ed112 <- cdd * exp(-bet * (     0.0105 - rtum))
    vel112 <- -khyd_nor * (bet * (eu112 - ed112) /      0.0105 - (eu112 + ed112) /  0.00011025)
    eu113 <- ccc * exp(bet * (     0.0106 - rnor))
    ed113 <- cdd * exp(-bet * (     0.0106 - rtum))
    vel113 <- -khyd_nor * (bet * (eu113 - ed113) /      0.0106 - (eu113 + ed113) /  0.00011236)
    eu114 <- ccc * exp(bet * (     0.0107 - rnor))
    ed114 <- cdd * exp(-bet * (     0.0107 - rtum))
    vel114 <- -khyd_nor * (bet * (eu114 - ed114) /      0.0107 - (eu114 + ed114) /  0.00011449)
    eu115 <- ccc * exp(bet * (     0.0108 - rnor))
    ed115 <- cdd * exp(-bet * (     0.0108 - rtum))
    vel115 <- -khyd_nor * (bet * (eu115 - ed115) /      0.0108 - (eu115 + ed115) /  0.00011664)
    eu116 <- ccc * exp(bet * (     0.0109 - rnor))
    ed116 <- cdd * exp(-bet * (     0.0109 - rtum))
    vel116 <- -khyd_nor * (bet * (eu116 - ed116) /      0.0109 - (eu116 + ed116) /  0.00011881)
    eu117 <- ccc * exp(bet * (      0.011 - rnor))
    ed117 <- cdd * exp(-bet * (      0.011 - rtum))
    vel117 <- -khyd_nor * (bet * (eu117 - ed117) /       0.011 - (eu117 + ed117) /    0.000121)
    eu118 <- ccc * exp(bet * (     0.0111 - rnor))
    ed118 <- cdd * exp(-bet * (     0.0111 - rtum))
    vel118 <- -khyd_nor * (bet * (eu118 - ed118) /      0.0111 - (eu118 + ed118) /  0.00012321)
    eu119 <- ccc * exp(bet * (     0.0112 - rnor))
    ed119 <- cdd * exp(-bet * (     0.0112 - rtum))
    vel119 <- -khyd_nor * (bet * (eu119 - ed119) /      0.0112 - (eu119 + ed119) /  0.00012544)
    eu120 <- ccc * exp(bet * (     0.0113 - rnor))
    ed120 <- cdd * exp(-bet * (     0.0113 - rtum))
    vel120 <- -khyd_nor * (bet * (eu120 - ed120) /      0.0113 - (eu120 + ed120) /  0.00012769)
    eu121 <- ccc * exp(bet * (     0.0114 - rnor))
    ed121 <- cdd * exp(-bet * (     0.0114 - rtum))
    vel121 <- -khyd_nor * (bet * (eu121 - ed121) /      0.0114 - (eu121 + ed121) /  0.00012996)
    eu122 <- ccc * exp(bet * (     0.0115 - rnor))
    ed122 <- cdd * exp(-bet * (     0.0115 - rtum))
    vel122 <- -khyd_nor * (bet * (eu122 - ed122) /      0.0115 - (eu122 + ed122) /  0.00013225)
    eu123 <- ccc * exp(bet * (    0.01175 - rnor))
    ed123 <- cdd * exp(-bet * (    0.01175 - rtum))
    vel123 <- -khyd_nor * (bet * (eu123 - ed123) /     0.01175 - (eu123 + ed123) / 0.0001380625)
    eu124 <- ccc * exp(bet * (      0.012 - rnor))
    ed124 <- cdd * exp(-bet * (      0.012 - rtum))
    vel124 <- -khyd_nor * (bet * (eu124 - ed124) /       0.012 - (eu124 + ed124) /    0.000144)
    eu125 <- ccc * exp(bet * (    0.01225 - rnor))
    ed125 <- cdd * exp(-bet * (    0.01225 - rtum))
    vel125 <- -khyd_nor * (bet * (eu125 - ed125) /     0.01225 - (eu125 + ed125) / 0.0001500625)
    eu126 <- ccc * exp(bet * (     0.0125 - rnor))
    ed126 <- cdd * exp(-bet * (     0.0125 - rtum))
    vel126 <- -khyd_nor * (bet * (eu126 - ed126) /      0.0125 - (eu126 + ed126) /  0.00015625)
    eu127 <- ccc * exp(bet * (    0.01275 - rnor))
    ed127 <- cdd * exp(-bet * (    0.01275 - rtum))
    vel127 <- -khyd_nor * (bet * (eu127 - ed127) /     0.01275 - (eu127 + ed127) / 0.0001625625)
    eu128 <- ccc * exp(bet * (      0.013 - rnor))
    ed128 <- cdd * exp(-bet * (      0.013 - rtum))
    vel128 <- -khyd_nor * (bet * (eu128 - ed128) /       0.013 - (eu128 + ed128) /    0.000169)
    eu129 <- ccc * exp(bet * (    0.01325 - rnor))
    ed129 <- cdd * exp(-bet * (    0.01325 - rtum))
    vel129 <- -khyd_nor * (bet * (eu129 - ed129) /     0.01325 - (eu129 + ed129) / 0.0001755625)
    eu130 <- ccc * exp(bet * (     0.0135 - rnor))
    ed130 <- cdd * exp(-bet * (     0.0135 - rtum))
    vel130 <- -khyd_nor * (bet * (eu130 - ed130) /      0.0135 - (eu130 + ed130) /  0.00018225)
    eu131 <- ccc * exp(bet * (      0.014 - rnor))
    ed131 <- cdd * exp(-bet * (      0.014 - rtum))
    vel131 <- -khyd_nor * (bet * (eu131 - ed131) /       0.014 - (eu131 + ed131) /    0.000196)
    eu132 <- ccc * exp(bet * (     0.0145 - rnor))
    ed132 <- cdd * exp(-bet * (     0.0145 - rtum))
    vel132 <- -khyd_nor * (bet * (eu132 - ed132) /      0.0145 - (eu132 + ed132) /  0.00021025)

    # Face fluxes per steradian (kg/s): diffusion in series + central-difference convection
    jf1 <-  2.4025e-06 * ((free_slab1 - free_slab2) / (    2.5e-05 / df1 +     2.5e-05 / df2) + vel1 * (        0.5 * free_slab1 +         0.5 * free_slab2))
    jb1 <-  2.4025e-06 * ((bound_slab1 - bound_slab2) / (    2.5e-05 / db1 +     2.5e-05 / db2) + vel1 * (        0.5 * bound_slab1 +         0.5 * bound_slab2))
    jf2 <-    2.56e-06 * ((free_slab2 - free_slab3) / (    2.5e-05 / df2 +     2.5e-05 / df3) + vel2 * (        0.5 * free_slab2 +         0.5 * free_slab3))
    jb2 <-    2.56e-06 * ((bound_slab2 - bound_slab3) / (    2.5e-05 / db2 +     2.5e-05 / db3) + vel2 * (        0.5 * bound_slab2 +         0.5 * bound_slab3))
    jf3 <-  2.7225e-06 * ((free_slab3 - free_slab4) / (    2.5e-05 / df3 +     2.5e-05 / df4) + vel3 * (        0.5 * free_slab3 +         0.5 * free_slab4))
    jb3 <-  2.7225e-06 * ((bound_slab3 - bound_slab4) / (    2.5e-05 / db3 +     2.5e-05 / db4) + vel3 * (        0.5 * bound_slab3 +         0.5 * bound_slab4))
    jf4 <-    2.89e-06 * ((free_slab4 - free_slab5) / (    2.5e-05 / df4 +     2.5e-05 / df5) + vel4 * (        0.5 * free_slab4 +         0.5 * free_slab5))
    jb4 <-    2.89e-06 * ((bound_slab4 - bound_slab5) / (    2.5e-05 / db4 +     2.5e-05 / db5) + vel4 * (        0.5 * bound_slab4 +         0.5 * bound_slab5))
    jf5 <-  3.0625e-06 * ((free_slab5 - free_slab6) / (    2.5e-05 / df5 +     2.5e-05 / df6) + vel5 * (        0.5 * free_slab5 +         0.5 * free_slab6))
    jb5 <-  3.0625e-06 * ((bound_slab5 - bound_slab6) / (    2.5e-05 / db5 +     2.5e-05 / db6) + vel5 * (        0.5 * bound_slab5 +         0.5 * bound_slab6))
    jf6 <-    3.24e-06 * ((free_slab6 - free_slab7) / (    2.5e-05 / df6 +     2.5e-05 / df7) + vel6 * (        0.5 * free_slab6 +         0.5 * free_slab7))
    jb6 <-    3.24e-06 * ((bound_slab6 - bound_slab7) / (    2.5e-05 / db6 +     2.5e-05 / db7) + vel6 * (        0.5 * bound_slab6 +         0.5 * bound_slab7))
    jf7 <-  3.4225e-06 * ((free_slab7 - free_slab8) / (    2.5e-05 / df7 +     2.5e-05 / df8) + vel7 * (        0.5 * free_slab7 +         0.5 * free_slab8))
    jb7 <-  3.4225e-06 * ((bound_slab7 - bound_slab8) / (    2.5e-05 / db7 +     2.5e-05 / db8) + vel7 * (        0.5 * bound_slab7 +         0.5 * bound_slab8))
    jf8 <-    3.61e-06 * ((free_slab8 - free_slab9) / (    2.5e-05 / df8 +     2.5e-05 / df9) + vel8 * (        0.5 * free_slab8 +         0.5 * free_slab9))
    jb8 <-    3.61e-06 * ((bound_slab8 - bound_slab9) / (    2.5e-05 / db8 +     2.5e-05 / db9) + vel8 * (        0.5 * bound_slab8 +         0.5 * bound_slab9))
    jf9 <-  3.8025e-06 * ((free_slab9 - free_slab10) / (    2.5e-05 / df9 +     2.5e-05 / df10) + vel9 * (        0.5 * free_slab9 +         0.5 * free_slab10))
    jb9 <-  3.8025e-06 * ((bound_slab9 - bound_slab10) / (    2.5e-05 / db9 +     2.5e-05 / db10) + vel9 * (        0.5 * bound_slab9 +         0.5 * bound_slab10))
    jf10 <-       4e-06 * ((free_slab10 - free_slab11) / (    2.5e-05 / df10 +     2.5e-05 / df11) + vel10 * (        0.5 * free_slab10 +         0.5 * free_slab11))
    jb10 <-       4e-06 * ((bound_slab10 - bound_slab11) / (    2.5e-05 / db10 +     2.5e-05 / db11) + vel10 * (        0.5 * bound_slab10 +         0.5 * bound_slab11))
    jf11 <-  4.2025e-06 * ((free_slab11 - free_slab12) / (    2.5e-05 / df11 +     2.5e-05 / df12) + vel11 * (        0.5 * free_slab11 +         0.5 * free_slab12))
    jb11 <-  4.2025e-06 * ((bound_slab11 - bound_slab12) / (    2.5e-05 / db11 +     2.5e-05 / db12) + vel11 * (        0.5 * bound_slab11 +         0.5 * bound_slab12))
    jf12 <-    4.41e-06 * ((free_slab12 - free_slab13) / (    2.5e-05 / df12 +     2.5e-05 / df13) + vel12 * (        0.5 * free_slab12 +         0.5 * free_slab13))
    jb12 <-    4.41e-06 * ((bound_slab12 - bound_slab13) / (    2.5e-05 / db12 +     2.5e-05 / db13) + vel12 * (        0.5 * bound_slab12 +         0.5 * bound_slab13))
    jf13 <-  4.6225e-06 * ((free_slab13 - free_slab14) / (    2.5e-05 / df13 +     2.5e-05 / df14) + vel13 * (        0.5 * free_slab13 +         0.5 * free_slab14))
    jb13 <-  4.6225e-06 * ((bound_slab13 - bound_slab14) / (    2.5e-05 / db13 +     2.5e-05 / db14) + vel13 * (        0.5 * bound_slab13 +         0.5 * bound_slab14))
    jf14 <-    4.84e-06 * ((free_slab14 - free_slab15) / (    2.5e-05 / df14 +     2.5e-05 / df15) + vel14 * (        0.5 * free_slab14 +         0.5 * free_slab15))
    jb14 <-    4.84e-06 * ((bound_slab14 - bound_slab15) / (    2.5e-05 / db14 +     2.5e-05 / db15) + vel14 * (        0.5 * bound_slab14 +         0.5 * bound_slab15))
    jf15 <-  5.0625e-06 * ((free_slab15 - free_slab16) / (    2.5e-05 / df15 +     2.5e-05 / df16) + vel15 * (        0.5 * free_slab15 +         0.5 * free_slab16))
    jb15 <-  5.0625e-06 * ((bound_slab15 - bound_slab16) / (    2.5e-05 / db15 +     2.5e-05 / db16) + vel15 * (        0.5 * bound_slab15 +         0.5 * bound_slab16))
    jf16 <-    5.29e-06 * ((free_slab16 - free_slab17) / (    2.5e-05 / df16 +     2.5e-05 / df17) + vel16 * (        0.5 * free_slab16 +         0.5 * free_slab17))
    jb16 <-    5.29e-06 * ((bound_slab16 - bound_slab17) / (    2.5e-05 / db16 +     2.5e-05 / db17) + vel16 * (        0.5 * bound_slab16 +         0.5 * bound_slab17))
    jf17 <-  5.5225e-06 * ((free_slab17 - free_slab18) / (    2.5e-05 / df17 +     2.5e-05 / df18) + vel17 * (        0.5 * free_slab17 +         0.5 * free_slab18))
    jb17 <-  5.5225e-06 * ((bound_slab17 - bound_slab18) / (    2.5e-05 / db17 +     2.5e-05 / db18) + vel17 * (        0.5 * bound_slab17 +         0.5 * bound_slab18))
    jf18 <-    5.76e-06 * ((free_slab18 - free_slab19) / (    2.5e-05 / df18 +     2.5e-05 / df19) + vel18 * (        0.5 * free_slab18 +         0.5 * free_slab19))
    jb18 <-    5.76e-06 * ((bound_slab18 - bound_slab19) / (    2.5e-05 / db18 +     2.5e-05 / db19) + vel18 * (        0.5 * bound_slab18 +         0.5 * bound_slab19))
    jf19 <-  6.0025e-06 * ((free_slab19 - free_slab20) / (    2.5e-05 / df19 +     2.5e-05 / df20) + vel19 * (        0.5 * free_slab19 +         0.5 * free_slab20))
    jb19 <-  6.0025e-06 * ((bound_slab19 - bound_slab20) / (    2.5e-05 / db19 +     2.5e-05 / db20) + vel19 * (        0.5 * bound_slab19 +         0.5 * bound_slab20))
    jf20 <-    6.25e-06 * ((free_slab20 - free_slab21) / (    2.5e-05 / df20 +       5e-05 / df21) + vel20 * (0.6666666667 * free_slab20 + 0.3333333333 * free_slab21))
    jb20 <-    6.25e-06 * ((bound_slab20 - bound_slab21) / (    2.5e-05 / db20 +       5e-05 / db21) + vel20 * (0.6666666667 * bound_slab20 + 0.3333333333 * bound_slab21))
    jf21 <-    6.76e-06 * ((free_slab21 - free_slab22) / (      5e-05 / df21 +       5e-05 / df22) + vel21 * (        0.5 * free_slab21 +         0.5 * free_slab22))
    jb21 <-    6.76e-06 * ((bound_slab21 - bound_slab22) / (      5e-05 / db21 +       5e-05 / db22) + vel21 * (        0.5 * bound_slab21 +         0.5 * bound_slab22))
    jf22 <-    7.29e-06 * ((free_slab22 - free_slab23) / (      5e-05 / df22 +       5e-05 / df23) + vel22 * (        0.5 * free_slab22 +         0.5 * free_slab23))
    jb22 <-    7.29e-06 * ((bound_slab22 - bound_slab23) / (      5e-05 / db22 +       5e-05 / db23) + vel22 * (        0.5 * bound_slab22 +         0.5 * bound_slab23))
    jf23 <-    7.84e-06 * ((free_slab23 - free_slab24) / (      5e-05 / df23 +       5e-05 / df24) + vel23 * (        0.5 * free_slab23 +         0.5 * free_slab24))
    jb23 <-    7.84e-06 * ((bound_slab23 - bound_slab24) / (      5e-05 / db23 +       5e-05 / db24) + vel23 * (        0.5 * bound_slab23 +         0.5 * bound_slab24))
    jf24 <-    8.41e-06 * ((free_slab24 - free_slab25) / (      5e-05 / df24 +       5e-05 / df25) + vel24 * (        0.5 * free_slab24 +         0.5 * free_slab25))
    jb24 <-    8.41e-06 * ((bound_slab24 - bound_slab25) / (      5e-05 / db24 +       5e-05 / db25) + vel24 * (        0.5 * bound_slab24 +         0.5 * bound_slab25))
    jf25 <-       9e-06 * ((free_slab25 - free_slab26) / (      5e-05 / df25 +       5e-05 / df26) + vel25 * (        0.5 * free_slab25 +         0.5 * free_slab26))
    jb25 <-       9e-06 * ((bound_slab25 - bound_slab26) / (      5e-05 / db25 +       5e-05 / db26) + vel25 * (        0.5 * bound_slab25 +         0.5 * bound_slab26))
    jf26 <-    9.61e-06 * ((free_slab26 - free_slab27) / (      5e-05 / df26 +       5e-05 / df27) + vel26 * (        0.5 * free_slab26 +         0.5 * free_slab27))
    jb26 <-    9.61e-06 * ((bound_slab26 - bound_slab27) / (      5e-05 / db26 +       5e-05 / db27) + vel26 * (        0.5 * bound_slab26 +         0.5 * bound_slab27))
    jf27 <-   1.024e-05 * ((free_slab27 - free_slab28) / (      5e-05 / df27 +       5e-05 / df28) + vel27 * (        0.5 * free_slab27 +         0.5 * free_slab28))
    jb27 <-   1.024e-05 * ((bound_slab27 - bound_slab28) / (      5e-05 / db27 +       5e-05 / db28) + vel27 * (        0.5 * bound_slab27 +         0.5 * bound_slab28))
    jf28 <-   1.089e-05 * ((free_slab28 - free_slab29) / (      5e-05 / df28 +       5e-05 / df29) + vel28 * (        0.5 * free_slab28 +         0.5 * free_slab29))
    jb28 <-   1.089e-05 * ((bound_slab28 - bound_slab29) / (      5e-05 / db28 +       5e-05 / db29) + vel28 * (        0.5 * bound_slab28 +         0.5 * bound_slab29))
    jf29 <-   1.156e-05 * ((free_slab29 - free_slab30) / (      5e-05 / df29 +       5e-05 / df30) + vel29 * (        0.5 * free_slab29 +         0.5 * free_slab30))
    jb29 <-   1.156e-05 * ((bound_slab29 - bound_slab30) / (      5e-05 / db29 +       5e-05 / db30) + vel29 * (        0.5 * bound_slab29 +         0.5 * bound_slab30))
    jf30 <-   1.225e-05 * ((free_slab30 - free_slab31) / (      5e-05 / df30 +    0.000125 / df31) + vel30 * (0.7142857143 * free_slab30 + 0.2857142857 * free_slab31))
    jb30 <-   1.225e-05 * ((bound_slab30 - bound_slab31) / (      5e-05 / db30 +    0.000125 / db31) + vel30 * (0.7142857143 * bound_slab30 + 0.2857142857 * bound_slab31))
    jf31 <- 1.40625e-05 * ((free_slab31 - free_slab32) / (   0.000125 / df31 +    0.000125 / df32) + vel31 * (        0.5 * free_slab31 +         0.5 * free_slab32))
    jb31 <- 1.40625e-05 * ((bound_slab31 - bound_slab32) / (   0.000125 / db31 +    0.000125 / db32) + vel31 * (        0.5 * bound_slab31 +         0.5 * bound_slab32))
    jf32 <-     1.6e-05 * ((free_slab32 - free_slab33) / (   0.000125 / df32 +    0.000125 / df33) + vel32 * (        0.5 * free_slab32 +         0.5 * free_slab33))
    jb32 <-     1.6e-05 * ((bound_slab32 - bound_slab33) / (   0.000125 / db32 +    0.000125 / db33) + vel32 * (        0.5 * bound_slab32 +         0.5 * bound_slab33))
    jf33 <- 1.80625e-05 * ((free_slab33 - free_slab34) / (   0.000125 / df33 +    0.000125 / df34) + vel33 * (        0.5 * free_slab33 +         0.5 * free_slab34))
    jb33 <- 1.80625e-05 * ((bound_slab33 - bound_slab34) / (   0.000125 / db33 +    0.000125 / db34) + vel33 * (        0.5 * bound_slab33 +         0.5 * bound_slab34))
    jf34 <-   2.025e-05 * ((free_slab34 - free_slab35) / (   0.000125 / df34 +    0.000125 / df35) + vel34 * (        0.5 * free_slab34 +         0.5 * free_slab35))
    jb34 <-   2.025e-05 * ((bound_slab34 - bound_slab35) / (   0.000125 / db34 +    0.000125 / db35) + vel34 * (        0.5 * bound_slab34 +         0.5 * bound_slab35))
    jf35 <- 2.25625e-05 * ((free_slab35 - free_slab36) / (   0.000125 / df35 +    0.000125 / df36) + vel35 * (        0.5 * free_slab35 +         0.5 * free_slab36))
    jb35 <- 2.25625e-05 * ((bound_slab35 - bound_slab36) / (   0.000125 / db35 +    0.000125 / db36) + vel35 * (        0.5 * bound_slab35 +         0.5 * bound_slab36))
    jf36 <-     2.5e-05 * ((free_slab36 - free_slab37) / (   0.000125 / df36 +    0.000125 / df37) + vel36 * (        0.5 * free_slab36 +         0.5 * free_slab37))
    jb36 <-     2.5e-05 * ((bound_slab36 - bound_slab37) / (   0.000125 / db36 +    0.000125 / db37) + vel36 * (        0.5 * bound_slab36 +         0.5 * bound_slab37))
    jf37 <- 2.75625e-05 * ((free_slab37 - free_slab38) / (   0.000125 / df37 +    0.000125 / df38) + vel37 * (        0.5 * free_slab37 +         0.5 * free_slab38))
    jb37 <- 2.75625e-05 * ((bound_slab37 - bound_slab38) / (   0.000125 / db37 +    0.000125 / db38) + vel37 * (        0.5 * bound_slab37 +         0.5 * bound_slab38))
    jf38 <-   3.025e-05 * ((free_slab38 - free_slab39) / (   0.000125 / df38 +    0.000125 / df39) + vel38 * (        0.5 * free_slab38 +         0.5 * free_slab39))
    jb38 <-   3.025e-05 * ((bound_slab38 - bound_slab39) / (   0.000125 / db38 +    0.000125 / db39) + vel38 * (        0.5 * bound_slab38 +         0.5 * bound_slab39))
    jf39 <- 3.30625e-05 * ((free_slab39 - free_slab40) / (   0.000125 / df39 +    0.000125 / df40) + vel39 * (        0.5 * free_slab39 +         0.5 * free_slab40))
    jb39 <- 3.30625e-05 * ((bound_slab39 - bound_slab40) / (   0.000125 / db39 +    0.000125 / db40) + vel39 * (        0.5 * bound_slab39 +         0.5 * bound_slab40))
    jf40 <-     3.6e-05 * ((free_slab40 - free_slab41) / (   0.000125 / df40 +    0.000125 / df41) + vel40 * (        0.5 * free_slab40 +         0.5 * free_slab41))
    jb40 <-     3.6e-05 * ((bound_slab40 - bound_slab41) / (   0.000125 / db40 +    0.000125 / db41) + vel40 * (        0.5 * bound_slab40 +         0.5 * bound_slab41))
    jf41 <- 3.90625e-05 * ((free_slab41 - free_slab42) / (   0.000125 / df41 +    0.000125 / df42) + vel41 * (        0.5 * free_slab41 +         0.5 * free_slab42))
    jb41 <- 3.90625e-05 * ((bound_slab41 - bound_slab42) / (   0.000125 / db41 +    0.000125 / db42) + vel41 * (        0.5 * bound_slab41 +         0.5 * bound_slab42))
    jf42 <-   4.225e-05 * ((free_slab42 - free_slab43) / (   0.000125 / df42 +       5e-05 / df43) + vel42 * (0.2857142857 * free_slab42 + 0.7142857143 * free_slab43))
    jb42 <-   4.225e-05 * ((bound_slab42 - bound_slab43) / (   0.000125 / db42 +       5e-05 / db43) + vel42 * (0.2857142857 * bound_slab42 + 0.7142857143 * bound_slab43))
    jf43 <-   4.356e-05 * ((free_slab43 - free_slab44) / (      5e-05 / df43 +       5e-05 / df44) + vel43 * (        0.5 * free_slab43 +         0.5 * free_slab44))
    jb43 <-   4.356e-05 * ((bound_slab43 - bound_slab44) / (      5e-05 / db43 +       5e-05 / db44) + vel43 * (        0.5 * bound_slab43 +         0.5 * bound_slab44))
    jf44 <-   4.489e-05 * ((free_slab44 - free_slab45) / (      5e-05 / df44 +       5e-05 / df45) + vel44 * (        0.5 * free_slab44 +         0.5 * free_slab45))
    jb44 <-   4.489e-05 * ((bound_slab44 - bound_slab45) / (      5e-05 / db44 +       5e-05 / db45) + vel44 * (        0.5 * bound_slab44 +         0.5 * bound_slab45))
    jf45 <-   4.624e-05 * ((free_slab45 - free_slab46) / (      5e-05 / df45 +       5e-05 / df46) + vel45 * (        0.5 * free_slab45 +         0.5 * free_slab46))
    jb45 <-   4.624e-05 * ((bound_slab45 - bound_slab46) / (      5e-05 / db45 +       5e-05 / db46) + vel45 * (        0.5 * bound_slab45 +         0.5 * bound_slab46))
    jf46 <-   4.761e-05 * ((free_slab46 - free_slab47) / (      5e-05 / df46 +       5e-05 / df47) + vel46 * (        0.5 * free_slab46 +         0.5 * free_slab47))
    jb46 <-   4.761e-05 * ((bound_slab46 - bound_slab47) / (      5e-05 / db46 +       5e-05 / db47) + vel46 * (        0.5 * bound_slab46 +         0.5 * bound_slab47))
    jf47 <-     4.9e-05 * ((free_slab47 - free_slab48) / (      5e-05 / df47 +       5e-05 / df48) + vel47 * (        0.5 * free_slab47 +         0.5 * free_slab48))
    jb47 <-     4.9e-05 * ((bound_slab47 - bound_slab48) / (      5e-05 / db47 +       5e-05 / db48) + vel47 * (        0.5 * bound_slab47 +         0.5 * bound_slab48))
    jf48 <-   5.041e-05 * ((free_slab48 - free_slab49) / (      5e-05 / df48 +       5e-05 / df49) + vel48 * (        0.5 * free_slab48 +         0.5 * free_slab49))
    jb48 <-   5.041e-05 * ((bound_slab48 - bound_slab49) / (      5e-05 / db48 +       5e-05 / db49) + vel48 * (        0.5 * bound_slab48 +         0.5 * bound_slab49))
    jf49 <-   5.184e-05 * ((free_slab49 - free_slab50) / (      5e-05 / df49 +       5e-05 / df50) + vel49 * (        0.5 * free_slab49 +         0.5 * free_slab50))
    jb49 <-   5.184e-05 * ((bound_slab49 - bound_slab50) / (      5e-05 / db49 +       5e-05 / db50) + vel49 * (        0.5 * bound_slab49 +         0.5 * bound_slab50))
    jf50 <-   5.329e-05 * ((free_slab50 - free_slab51) / (      5e-05 / df50 +       5e-05 / df51) + vel50 * (        0.5 * free_slab50 +         0.5 * free_slab51))
    jb50 <-   5.329e-05 * ((bound_slab50 - bound_slab51) / (      5e-05 / db50 +       5e-05 / db51) + vel50 * (        0.5 * bound_slab50 +         0.5 * bound_slab51))
    jf51 <-   5.476e-05 * ((free_slab51 - free_slab52) / (      5e-05 / df51 +       5e-05 / df52) + vel51 * (        0.5 * free_slab51 +         0.5 * free_slab52))
    jb51 <-   5.476e-05 * ((bound_slab51 - bound_slab52) / (      5e-05 / db51 +       5e-05 / db52) + vel51 * (        0.5 * bound_slab51 +         0.5 * bound_slab52))
    jf52 <-   5.625e-05 * ((free_slab52 - free_slab53) / (      5e-05 / df52 +     2.5e-05 / df53) + vel52 * (0.3333333333 * free_slab52 + 0.6666666667 * free_slab53))
    jb52 <-   5.625e-05 * ((bound_slab52 - bound_slab53) / (      5e-05 / db52 +     2.5e-05 / db53) + vel52 * (0.3333333333 * bound_slab52 + 0.6666666667 * bound_slab53))
    jf53 <- 5.70025e-05 * ((free_slab53 - free_slab54) / (    2.5e-05 / df53 +     2.5e-05 / df54) + vel53 * (        0.5 * free_slab53 +         0.5 * free_slab54))
    jb53 <- 5.70025e-05 * ((bound_slab53 - bound_slab54) / (    2.5e-05 / db53 +     2.5e-05 / db54) + vel53 * (        0.5 * bound_slab53 +         0.5 * bound_slab54))
    jf54 <-   5.776e-05 * ((free_slab54 - free_slab55) / (    2.5e-05 / df54 +     2.5e-05 / df55) + vel54 * (        0.5 * free_slab54 +         0.5 * free_slab55))
    jb54 <-   5.776e-05 * ((bound_slab54 - bound_slab55) / (    2.5e-05 / db54 +     2.5e-05 / db55) + vel54 * (        0.5 * bound_slab54 +         0.5 * bound_slab55))
    jf55 <- 5.85225e-05 * ((free_slab55 - free_slab56) / (    2.5e-05 / df55 +     2.5e-05 / df56) + vel55 * (        0.5 * free_slab55 +         0.5 * free_slab56))
    jb55 <- 5.85225e-05 * ((bound_slab55 - bound_slab56) / (    2.5e-05 / db55 +     2.5e-05 / db56) + vel55 * (        0.5 * bound_slab55 +         0.5 * bound_slab56))
    jf56 <-   5.929e-05 * ((free_slab56 - free_slab57) / (    2.5e-05 / df56 +     2.5e-05 / df57) + vel56 * (        0.5 * free_slab56 +         0.5 * free_slab57))
    jb56 <-   5.929e-05 * ((bound_slab56 - bound_slab57) / (    2.5e-05 / db56 +     2.5e-05 / db57) + vel56 * (        0.5 * bound_slab56 +         0.5 * bound_slab57))
    jf57 <- 6.00625e-05 * ((free_slab57 - free_slab58) / (    2.5e-05 / df57 +     2.5e-05 / df58) + vel57 * (        0.5 * free_slab57 +         0.5 * free_slab58))
    jb57 <- 6.00625e-05 * ((bound_slab57 - bound_slab58) / (    2.5e-05 / db57 +     2.5e-05 / db58) + vel57 * (        0.5 * bound_slab57 +         0.5 * bound_slab58))
    jf58 <-   6.084e-05 * ((free_slab58 - free_slab59) / (    2.5e-05 / df58 +     2.5e-05 / df59) + vel58 * (        0.5 * free_slab58 +         0.5 * free_slab59))
    jb58 <-   6.084e-05 * ((bound_slab58 - bound_slab59) / (    2.5e-05 / db58 +     2.5e-05 / db59) + vel58 * (        0.5 * bound_slab58 +         0.5 * bound_slab59))
    jf59 <- 6.16225e-05 * ((free_slab59 - free_slab60) / (    2.5e-05 / df59 +     2.5e-05 / df60) + vel59 * (        0.5 * free_slab59 +         0.5 * free_slab60))
    jb59 <- 6.16225e-05 * ((bound_slab59 - bound_slab60) / (    2.5e-05 / db59 +     2.5e-05 / db60) + vel59 * (        0.5 * bound_slab59 +         0.5 * bound_slab60))
    jf60 <-   6.241e-05 * ((free_slab60 - free_slab61) / (    2.5e-05 / df60 +     2.5e-05 / df61) + vel60 * (        0.5 * free_slab60 +         0.5 * free_slab61))
    jb60 <-   6.241e-05 * ((bound_slab60 - bound_slab61) / (    2.5e-05 / db60 +     2.5e-05 / db61) + vel60 * (        0.5 * bound_slab60 +         0.5 * bound_slab61))
    jf61 <- 6.32025e-05 * ((free_slab61 - free_slab62) / (    2.5e-05 / df61 +     2.5e-05 / df62) + vel61 * (        0.5 * free_slab61 +         0.5 * free_slab62))
    jb61 <- 6.32025e-05 * ((bound_slab61 - bound_slab62) / (    2.5e-05 / db61 +     2.5e-05 / db62) + vel61 * (        0.5 * bound_slab61 +         0.5 * bound_slab62))
    jf62 <-     6.4e-05 * ((free_slab62 - free_slab63) / (    2.5e-05 / df62 +     2.5e-05 / df63) + vel62 * (        0.5 * free_slab62 +         0.5 * free_slab63))
    jb62 <-     6.4e-05 * ((bound_slab62 - bound_slab63) / (    2.5e-05 / db62 +     2.5e-05 / db63) + vel62 * (        0.5 * bound_slab62 +         0.5 * bound_slab63))
    jf63 <- 6.48025e-05 * ((free_slab63 - free_slab64) / (    2.5e-05 / df63 +     2.5e-05 / df64) + vel63 * (        0.5 * free_slab63 +         0.5 * free_slab64))
    jb63 <- 6.48025e-05 * ((bound_slab63 - bound_slab64) / (    2.5e-05 / db63 +     2.5e-05 / db64) + vel63 * (        0.5 * bound_slab63 +         0.5 * bound_slab64))
    jf64 <-   6.561e-05 * ((free_slab64 - free_slab65) / (    2.5e-05 / df64 +     2.5e-05 / df65) + vel64 * (        0.5 * free_slab64 +         0.5 * free_slab65))
    jb64 <-   6.561e-05 * ((bound_slab64 - bound_slab65) / (    2.5e-05 / db64 +     2.5e-05 / db65) + vel64 * (        0.5 * bound_slab64 +         0.5 * bound_slab65))
    jf65 <- 6.64225e-05 * ((free_slab65 - free_slab66) / (    2.5e-05 / df65 +     2.5e-05 / df66) + vel65 * (        0.5 * free_slab65 +         0.5 * free_slab66))
    jb65 <- 6.64225e-05 * ((bound_slab65 - bound_slab66) / (    2.5e-05 / db65 +     2.5e-05 / db66) + vel65 * (        0.5 * bound_slab65 +         0.5 * bound_slab66))
    jf66 <-   6.724e-05 * ((free_slab66 - free_slab67) / (    2.5e-05 / df66 +     2.5e-05 / df67) + vel66 * (        0.5 * free_slab66 +         0.5 * free_slab67))
    jb66 <-   6.724e-05 * ((bound_slab66 - bound_slab67) / (    2.5e-05 / db66 +     2.5e-05 / db67) + vel66 * (        0.5 * bound_slab66 +         0.5 * bound_slab67))
    jf67 <- 6.80625e-05 * ((free_slab67 - free_slab68) / (    2.5e-05 / df67 +     2.5e-05 / df68) + vel67 * (        0.5 * free_slab67 +         0.5 * free_slab68))
    jb67 <- 6.80625e-05 * ((bound_slab67 - bound_slab68) / (    2.5e-05 / db67 +     2.5e-05 / db68) + vel67 * (        0.5 * bound_slab67 +         0.5 * bound_slab68))
    jf68 <-   6.889e-05 * ((free_slab68 - free_slab69) / (    2.5e-05 / df68 +     2.5e-05 / df69) + vel68 * (        0.5 * free_slab68 +         0.5 * free_slab69))
    jb68 <-   6.889e-05 * ((bound_slab68 - bound_slab69) / (    2.5e-05 / db68 +     2.5e-05 / db69) + vel68 * (        0.5 * bound_slab68 +         0.5 * bound_slab69))
    jf69 <- 6.97225e-05 * ((free_slab69 - free_slab70) / (    2.5e-05 / df69 +     2.5e-05 / df70) + vel69 * (        0.5 * free_slab69 +         0.5 * free_slab70))
    jb69 <- 6.97225e-05 * ((bound_slab69 - bound_slab70) / (    2.5e-05 / db69 +     2.5e-05 / db70) + vel69 * (        0.5 * bound_slab69 +         0.5 * bound_slab70))
    jf70 <-   7.056e-05 * ((free_slab70 - free_slab71) / (    2.5e-05 / df70 +     2.5e-05 / df71) + vel70 * (        0.5 * free_slab70 +         0.5 * free_slab71))
    jb70 <-   7.056e-05 * ((bound_slab70 - bound_slab71) / (    2.5e-05 / db70 +     2.5e-05 / db71) + vel70 * (        0.5 * bound_slab70 +         0.5 * bound_slab71))
    jf71 <- 7.14025e-05 * ((free_slab71 - free_slab72) / (    2.5e-05 / df71 +     2.5e-05 / df72) + vel71 * (        0.5 * free_slab71 +         0.5 * free_slab72))
    jb71 <- 7.14025e-05 * ((bound_slab71 - bound_slab72) / (    2.5e-05 / db71 +     2.5e-05 / db72) + vel71 * (        0.5 * bound_slab71 +         0.5 * bound_slab72))
    jf72 <-   7.225e-05 * ((free_slab72 - free_slab73) / (    2.5e-05 / df72 +     2.5e-05 / df73) + vel72 * (        0.5 * free_slab72 +         0.5 * free_slab73))
    jb72 <-   7.225e-05 * ((bound_slab72 - bound_slab73) / (    2.5e-05 / db72 +     2.5e-05 / db73) + vel72 * (        0.5 * bound_slab72 +         0.5 * bound_slab73))
    jf73 <- 7.31025e-05 * ((free_slab73 - free_slab74) / (    2.5e-05 / df73 +     2.5e-05 / df74) + vel73 * (        0.5 * free_slab73 +         0.5 * free_slab74))
    jb73 <- 7.31025e-05 * ((bound_slab73 - bound_slab74) / (    2.5e-05 / db73 +     2.5e-05 / db74) + vel73 * (        0.5 * bound_slab73 +         0.5 * bound_slab74))
    jf74 <-   7.396e-05 * ((free_slab74 - free_slab75) / (    2.5e-05 / df74 +     2.5e-05 / df75) + vel74 * (        0.5 * free_slab74 +         0.5 * free_slab75))
    jb74 <-   7.396e-05 * ((bound_slab74 - bound_slab75) / (    2.5e-05 / db74 +     2.5e-05 / db75) + vel74 * (        0.5 * bound_slab74 +         0.5 * bound_slab75))
    jf75 <- 7.48225e-05 * ((free_slab75 - free_slab76) / (    2.5e-05 / df75 +     2.5e-05 / df76) + vel75 * (        0.5 * free_slab75 +         0.5 * free_slab76))
    jb75 <- 7.48225e-05 * ((bound_slab75 - bound_slab76) / (    2.5e-05 / db75 +     2.5e-05 / db76) + vel75 * (        0.5 * bound_slab75 +         0.5 * bound_slab76))
    jf76 <-   7.569e-05 * ((free_slab76 - free_slab77) / (    2.5e-05 / df76 +     2.5e-05 / df77) + vel76 * (        0.5 * free_slab76 +         0.5 * free_slab77))
    jb76 <-   7.569e-05 * ((bound_slab76 - bound_slab77) / (    2.5e-05 / db76 +     2.5e-05 / db77) + vel76 * (        0.5 * bound_slab76 +         0.5 * bound_slab77))
    jf77 <- 7.65625e-05 * ((free_slab77 - free_slab78) / (    2.5e-05 / df77 +     2.5e-05 / df78) + vel77 * (        0.5 * free_slab77 +         0.5 * free_slab78))
    jb77 <- 7.65625e-05 * ((bound_slab77 - bound_slab78) / (    2.5e-05 / db77 +     2.5e-05 / db78) + vel77 * (        0.5 * bound_slab77 +         0.5 * bound_slab78))
    jf78 <-   7.744e-05 * ((free_slab78 - free_slab79) / (    2.5e-05 / df78 +     2.5e-05 / df79) + vel78 * (        0.5 * free_slab78 +         0.5 * free_slab79))
    jb78 <-   7.744e-05 * ((bound_slab78 - bound_slab79) / (    2.5e-05 / db78 +     2.5e-05 / db79) + vel78 * (        0.5 * bound_slab78 +         0.5 * bound_slab79))
    jf79 <- 7.83225e-05 * ((free_slab79 - free_slab80) / (    2.5e-05 / df79 +     2.5e-05 / df80) + vel79 * (        0.5 * free_slab79 +         0.5 * free_slab80))
    jb79 <- 7.83225e-05 * ((bound_slab79 - bound_slab80) / (    2.5e-05 / db79 +     2.5e-05 / db80) + vel79 * (        0.5 * bound_slab79 +         0.5 * bound_slab80))
    jf80 <-   7.921e-05 * ((free_slab80 - free_slab81) / (    2.5e-05 / df80 +     2.5e-05 / df81) + vel80 * (        0.5 * free_slab80 +         0.5 * free_slab81))
    jb80 <-   7.921e-05 * ((bound_slab80 - bound_slab81) / (    2.5e-05 / db80 +     2.5e-05 / db81) + vel80 * (        0.5 * bound_slab80 +         0.5 * bound_slab81))
    jf81 <- 8.01025e-05 * ((free_slab81 - free_slab82) / (    2.5e-05 / df81 +     2.5e-05 / df82) + vel81 * (        0.5 * free_slab81 +         0.5 * free_slab82))
    jb81 <- 8.01025e-05 * ((bound_slab81 - bound_slab82) / (    2.5e-05 / db81 +     2.5e-05 / db82) + vel81 * (        0.5 * bound_slab81 +         0.5 * bound_slab82))
    jf82 <-     8.1e-05 * ((free_slab82 - free_slab83) / (    2.5e-05 / df82 +     2.5e-05 / df83) + vel82 * (        0.5 * free_slab82 +         0.5 * free_slab83))
    jb82 <-     8.1e-05 * ((bound_slab82 - bound_slab83) / (    2.5e-05 / db82 +     2.5e-05 / db83) + vel82 * (        0.5 * bound_slab82 +         0.5 * bound_slab83))
    jf83 <- 8.19025e-05 * ((free_slab83 - free_slab84) / (    2.5e-05 / df83 +     2.5e-05 / df84) + vel83 * (        0.5 * free_slab83 +         0.5 * free_slab84))
    jb83 <- 8.19025e-05 * ((bound_slab83 - bound_slab84) / (    2.5e-05 / db83 +     2.5e-05 / db84) + vel83 * (        0.5 * bound_slab83 +         0.5 * bound_slab84))
    jf84 <-   8.281e-05 * ((free_slab84 - free_slab85) / (    2.5e-05 / df84 +     2.5e-05 / df85) + vel84 * (        0.5 * free_slab84 +         0.5 * free_slab85))
    jb84 <-   8.281e-05 * ((bound_slab84 - bound_slab85) / (    2.5e-05 / db84 +     2.5e-05 / db85) + vel84 * (        0.5 * bound_slab84 +         0.5 * bound_slab85))
    jf85 <- 8.37225e-05 * ((free_slab85 - free_slab86) / (    2.5e-05 / df85 +     2.5e-05 / df86) + vel85 * (        0.5 * free_slab85 +         0.5 * free_slab86))
    jb85 <- 8.37225e-05 * ((bound_slab85 - bound_slab86) / (    2.5e-05 / db85 +     2.5e-05 / db86) + vel85 * (        0.5 * bound_slab85 +         0.5 * bound_slab86))
    jf86 <-   8.464e-05 * ((free_slab86 - free_slab87) / (    2.5e-05 / df86 +     2.5e-05 / df87) + vel86 * (        0.5 * free_slab86 +         0.5 * free_slab87))
    jb86 <-   8.464e-05 * ((bound_slab86 - bound_slab87) / (    2.5e-05 / db86 +     2.5e-05 / db87) + vel86 * (        0.5 * bound_slab86 +         0.5 * bound_slab87))
    jf87 <- 8.55625e-05 * ((free_slab87 - free_slab88) / (    2.5e-05 / df87 +     2.5e-05 / df88) + vel87 * (        0.5 * free_slab87 +         0.5 * free_slab88))
    jb87 <- 8.55625e-05 * ((bound_slab87 - bound_slab88) / (    2.5e-05 / db87 +     2.5e-05 / db88) + vel87 * (        0.5 * bound_slab87 +         0.5 * bound_slab88))
    jf88 <-   8.649e-05 * ((free_slab88 - free_slab89) / (    2.5e-05 / df88 +     2.5e-05 / df89) + vel88 * (        0.5 * free_slab88 +         0.5 * free_slab89))
    jb88 <-   8.649e-05 * ((bound_slab88 - bound_slab89) / (    2.5e-05 / db88 +     2.5e-05 / db89) + vel88 * (        0.5 * bound_slab88 +         0.5 * bound_slab89))
    jf89 <- 8.74225e-05 * ((free_slab89 - free_slab90) / (    2.5e-05 / df89 +     2.5e-05 / df90) + vel89 * (        0.5 * free_slab89 +         0.5 * free_slab90))
    jb89 <- 8.74225e-05 * ((bound_slab89 - bound_slab90) / (    2.5e-05 / db89 +     2.5e-05 / db90) + vel89 * (        0.5 * bound_slab89 +         0.5 * bound_slab90))
    jf90 <-   8.836e-05 * ((free_slab90 - free_slab91) / (    2.5e-05 / df90 +     2.5e-05 / df91) + vel90 * (        0.5 * free_slab90 +         0.5 * free_slab91))
    jb90 <-   8.836e-05 * ((bound_slab90 - bound_slab91) / (    2.5e-05 / db90 +     2.5e-05 / db91) + vel90 * (        0.5 * bound_slab90 +         0.5 * bound_slab91))
    jf91 <- 8.93025e-05 * ((free_slab91 - free_slab92) / (    2.5e-05 / df91 +     2.5e-05 / df92) + vel91 * (        0.5 * free_slab91 +         0.5 * free_slab92))
    jb91 <- 8.93025e-05 * ((bound_slab91 - bound_slab92) / (    2.5e-05 / db91 +     2.5e-05 / db92) + vel91 * (        0.5 * bound_slab91 +         0.5 * bound_slab92))
    jf92 <-   9.025e-05 * ((free_slab92 - free_slab93) / (    2.5e-05 / df92 +     2.5e-05 / df93) + vel92 * (        0.5 * free_slab92 +         0.5 * free_slab93))
    jb92 <-   9.025e-05 * ((bound_slab92 - bound_slab93) / (    2.5e-05 / db92 +     2.5e-05 / db93) + vel92 * (        0.5 * bound_slab92 +         0.5 * bound_slab93))
    jf93 <- 9.12025e-05 * ((free_slab93 - free_slab94) / (    2.5e-05 / df93 +     2.5e-05 / df94) + vel93 * (        0.5 * free_slab93 +         0.5 * free_slab94))
    jb93 <- 9.12025e-05 * ((bound_slab93 - bound_slab94) / (    2.5e-05 / db93 +     2.5e-05 / db94) + vel93 * (        0.5 * bound_slab93 +         0.5 * bound_slab94))
    jf94 <-   9.216e-05 * ((free_slab94 - free_slab95) / (    2.5e-05 / df94 +     2.5e-05 / df95) + vel94 * (        0.5 * free_slab94 +         0.5 * free_slab95))
    jb94 <-   9.216e-05 * ((bound_slab94 - bound_slab95) / (    2.5e-05 / db94 +     2.5e-05 / db95) + vel94 * (        0.5 * bound_slab94 +         0.5 * bound_slab95))
    jf95 <- 9.31225e-05 * ((free_slab95 - free_slab96) / (    2.5e-05 / df95 +     2.5e-05 / df96) + vel95 * (        0.5 * free_slab95 +         0.5 * free_slab96))
    jb95 <- 9.31225e-05 * ((bound_slab95 - bound_slab96) / (    2.5e-05 / db95 +     2.5e-05 / db96) + vel95 * (        0.5 * bound_slab95 +         0.5 * bound_slab96))
    jf96 <-   9.409e-05 * ((free_slab96 - free_slab97) / (    2.5e-05 / df96 +     2.5e-05 / df97) + vel96 * (        0.5 * free_slab96 +         0.5 * free_slab97))
    jb96 <-   9.409e-05 * ((bound_slab96 - bound_slab97) / (    2.5e-05 / db96 +     2.5e-05 / db97) + vel96 * (        0.5 * bound_slab96 +         0.5 * bound_slab97))
    jf97 <- 9.50625e-05 * ((free_slab97 - free_slab98) / (    2.5e-05 / df97 +     2.5e-05 / df98) + vel97 * (        0.5 * free_slab97 +         0.5 * free_slab98))
    jb97 <- 9.50625e-05 * ((bound_slab97 - bound_slab98) / (    2.5e-05 / db97 +     2.5e-05 / db98) + vel97 * (        0.5 * bound_slab97 +         0.5 * bound_slab98))
    jf98 <-   9.604e-05 * ((free_slab98 - free_slab99) / (    2.5e-05 / df98 +     2.5e-05 / df99) + vel98 * (        0.5 * free_slab98 +         0.5 * free_slab99))
    jb98 <-   9.604e-05 * ((bound_slab98 - bound_slab99) / (    2.5e-05 / db98 +     2.5e-05 / db99) + vel98 * (        0.5 * bound_slab98 +         0.5 * bound_slab99))
    jf99 <- 9.70225e-05 * ((free_slab99 - free_slab100) / (    2.5e-05 / df99 +     2.5e-05 / df100) + vel99 * (        0.5 * free_slab99 +         0.5 * free_slab100))
    jb99 <- 9.70225e-05 * ((bound_slab99 - bound_slab100) / (    2.5e-05 / db99 +     2.5e-05 / db100) + vel99 * (        0.5 * bound_slab99 +         0.5 * bound_slab100))
    jf100 <-   9.801e-05 * ((free_slab100 - free_slab101) / (    2.5e-05 / df100 +     2.5e-05 / df101) + vel100 * (        0.5 * free_slab100 +         0.5 * free_slab101))
    jb100 <-   9.801e-05 * ((bound_slab100 - bound_slab101) / (    2.5e-05 / db100 +     2.5e-05 / db101) + vel100 * (        0.5 * bound_slab100 +         0.5 * bound_slab101))
    jf101 <- 9.90025e-05 * ((free_slab101 - free_slab102) / (    2.5e-05 / df101 +     2.5e-05 / df102) + vel101 * (        0.5 * free_slab101 +         0.5 * free_slab102))
    jb101 <- 9.90025e-05 * ((bound_slab101 - bound_slab102) / (    2.5e-05 / db101 +     2.5e-05 / db102) + vel101 * (        0.5 * bound_slab101 +         0.5 * bound_slab102))
    jf102 <-      0.0001 * ((free_slab102 - free_slab103) / (    2.5e-05 / df102 +     2.5e-05 / dfree_nor) + vel102 * (        0.5 * free_slab102 +         0.5 * free_slab103))
    jb102 <-      0.0001 * ((bound_slab102 - bound_slab103) / (    2.5e-05 / db102 +     2.5e-05 / dbound_nor) + vel102 * (        0.5 * bound_slab102 +         0.5 * bound_slab103))
    jf103 <- 0.0001010025 * ((free_slab103 - free_slab104) / (    2.5e-05 / dfree_nor +     2.5e-05 / dfree_nor) + vel103 * (        0.5 * free_slab103 +         0.5 * free_slab104))
    jb103 <- 0.0001010025 * ((bound_slab103 - bound_slab104) / (    2.5e-05 / dbound_nor +     2.5e-05 / dbound_nor) + vel103 * (        0.5 * bound_slab103 +         0.5 * bound_slab104))
    jf104 <-  0.00010201 * ((free_slab104 - free_slab105) / (    2.5e-05 / dfree_nor +     2.5e-05 / dfree_nor) + vel104 * (        0.5 * free_slab104 +         0.5 * free_slab105))
    jb104 <-  0.00010201 * ((bound_slab104 - bound_slab105) / (    2.5e-05 / dbound_nor +     2.5e-05 / dbound_nor) + vel104 * (        0.5 * bound_slab104 +         0.5 * bound_slab105))
    jf105 <- 0.0001030225 * ((free_slab105 - free_slab106) / (    2.5e-05 / dfree_nor +     2.5e-05 / dfree_nor) + vel105 * (        0.5 * free_slab105 +         0.5 * free_slab106))
    jb105 <- 0.0001030225 * ((bound_slab105 - bound_slab106) / (    2.5e-05 / dbound_nor +     2.5e-05 / dbound_nor) + vel105 * (        0.5 * bound_slab105 +         0.5 * bound_slab106))
    jf106 <-  0.00010404 * ((free_slab106 - free_slab107) / (    2.5e-05 / dfree_nor +     2.5e-05 / dfree_nor) + vel106 * (        0.5 * free_slab106 +         0.5 * free_slab107))
    jb106 <-  0.00010404 * ((bound_slab106 - bound_slab107) / (    2.5e-05 / dbound_nor +     2.5e-05 / dbound_nor) + vel106 * (        0.5 * bound_slab106 +         0.5 * bound_slab107))
    jf107 <- 0.0001050625 * ((free_slab107 - free_slab108) / (    2.5e-05 / dfree_nor +     2.5e-05 / dfree_nor) + vel107 * (        0.5 * free_slab107 +         0.5 * free_slab108))
    jb107 <- 0.0001050625 * ((bound_slab107 - bound_slab108) / (    2.5e-05 / dbound_nor +     2.5e-05 / dbound_nor) + vel107 * (        0.5 * bound_slab107 +         0.5 * bound_slab108))
    jf108 <-  0.00010609 * ((free_slab108 - free_slab109) / (    2.5e-05 / dfree_nor +     2.5e-05 / dfree_nor) + vel108 * (        0.5 * free_slab108 +         0.5 * free_slab109))
    jb108 <-  0.00010609 * ((bound_slab108 - bound_slab109) / (    2.5e-05 / dbound_nor +     2.5e-05 / dbound_nor) + vel108 * (        0.5 * bound_slab108 +         0.5 * bound_slab109))
    jf109 <- 0.0001071225 * ((free_slab109 - free_slab110) / (    2.5e-05 / dfree_nor +     2.5e-05 / dfree_nor) + vel109 * (        0.5 * free_slab109 +         0.5 * free_slab110))
    jb109 <- 0.0001071225 * ((bound_slab109 - bound_slab110) / (    2.5e-05 / dbound_nor +     2.5e-05 / dbound_nor) + vel109 * (        0.5 * bound_slab109 +         0.5 * bound_slab110))
    jf110 <-  0.00010816 * ((free_slab110 - free_slab111) / (    2.5e-05 / dfree_nor +     2.5e-05 / dfree_nor) + vel110 * (        0.5 * free_slab110 +         0.5 * free_slab111))
    jb110 <-  0.00010816 * ((bound_slab110 - bound_slab111) / (    2.5e-05 / dbound_nor +     2.5e-05 / dbound_nor) + vel110 * (        0.5 * bound_slab110 +         0.5 * bound_slab111))
    jf111 <- 0.0001092025 * ((free_slab111 - free_slab112) / (    2.5e-05 / dfree_nor +     2.5e-05 / dfree_nor) + vel111 * (        0.5 * free_slab111 +         0.5 * free_slab112))
    jb111 <- 0.0001092025 * ((bound_slab111 - bound_slab112) / (    2.5e-05 / dbound_nor +     2.5e-05 / dbound_nor) + vel111 * (        0.5 * bound_slab111 +         0.5 * bound_slab112))
    jf112 <-  0.00011025 * ((free_slab112 - free_slab113) / (    2.5e-05 / dfree_nor +       5e-05 / dfree_nor) + vel112 * (0.6666666667 * free_slab112 + 0.3333333333 * free_slab113))
    jb112 <-  0.00011025 * ((bound_slab112 - bound_slab113) / (    2.5e-05 / dbound_nor +       5e-05 / dbound_nor) + vel112 * (0.6666666667 * bound_slab112 + 0.3333333333 * bound_slab113))
    jf113 <-  0.00011236 * ((free_slab113 - free_slab114) / (      5e-05 / dfree_nor +       5e-05 / dfree_nor) + vel113 * (        0.5 * free_slab113 +         0.5 * free_slab114))
    jb113 <-  0.00011236 * ((bound_slab113 - bound_slab114) / (      5e-05 / dbound_nor +       5e-05 / dbound_nor) + vel113 * (        0.5 * bound_slab113 +         0.5 * bound_slab114))
    jf114 <-  0.00011449 * ((free_slab114 - free_slab115) / (      5e-05 / dfree_nor +       5e-05 / dfree_nor) + vel114 * (        0.5 * free_slab114 +         0.5 * free_slab115))
    jb114 <-  0.00011449 * ((bound_slab114 - bound_slab115) / (      5e-05 / dbound_nor +       5e-05 / dbound_nor) + vel114 * (        0.5 * bound_slab114 +         0.5 * bound_slab115))
    jf115 <-  0.00011664 * ((free_slab115 - free_slab116) / (      5e-05 / dfree_nor +       5e-05 / dfree_nor) + vel115 * (        0.5 * free_slab115 +         0.5 * free_slab116))
    jb115 <-  0.00011664 * ((bound_slab115 - bound_slab116) / (      5e-05 / dbound_nor +       5e-05 / dbound_nor) + vel115 * (        0.5 * bound_slab115 +         0.5 * bound_slab116))
    jf116 <-  0.00011881 * ((free_slab116 - free_slab117) / (      5e-05 / dfree_nor +       5e-05 / dfree_nor) + vel116 * (        0.5 * free_slab116 +         0.5 * free_slab117))
    jb116 <-  0.00011881 * ((bound_slab116 - bound_slab117) / (      5e-05 / dbound_nor +       5e-05 / dbound_nor) + vel116 * (        0.5 * bound_slab116 +         0.5 * bound_slab117))
    jf117 <-    0.000121 * ((free_slab117 - free_slab118) / (      5e-05 / dfree_nor +       5e-05 / dfree_nor) + vel117 * (        0.5 * free_slab117 +         0.5 * free_slab118))
    jb117 <-    0.000121 * ((bound_slab117 - bound_slab118) / (      5e-05 / dbound_nor +       5e-05 / dbound_nor) + vel117 * (        0.5 * bound_slab117 +         0.5 * bound_slab118))
    jf118 <-  0.00012321 * ((free_slab118 - free_slab119) / (      5e-05 / dfree_nor +       5e-05 / dfree_nor) + vel118 * (        0.5 * free_slab118 +         0.5 * free_slab119))
    jb118 <-  0.00012321 * ((bound_slab118 - bound_slab119) / (      5e-05 / dbound_nor +       5e-05 / dbound_nor) + vel118 * (        0.5 * bound_slab118 +         0.5 * bound_slab119))
    jf119 <-  0.00012544 * ((free_slab119 - free_slab120) / (      5e-05 / dfree_nor +       5e-05 / dfree_nor) + vel119 * (        0.5 * free_slab119 +         0.5 * free_slab120))
    jb119 <-  0.00012544 * ((bound_slab119 - bound_slab120) / (      5e-05 / dbound_nor +       5e-05 / dbound_nor) + vel119 * (        0.5 * bound_slab119 +         0.5 * bound_slab120))
    jf120 <-  0.00012769 * ((free_slab120 - free_slab121) / (      5e-05 / dfree_nor +       5e-05 / dfree_nor) + vel120 * (        0.5 * free_slab120 +         0.5 * free_slab121))
    jb120 <-  0.00012769 * ((bound_slab120 - bound_slab121) / (      5e-05 / dbound_nor +       5e-05 / dbound_nor) + vel120 * (        0.5 * bound_slab120 +         0.5 * bound_slab121))
    jf121 <-  0.00012996 * ((free_slab121 - free_slab122) / (      5e-05 / dfree_nor +       5e-05 / dfree_nor) + vel121 * (        0.5 * free_slab121 +         0.5 * free_slab122))
    jb121 <-  0.00012996 * ((bound_slab121 - bound_slab122) / (      5e-05 / dbound_nor +       5e-05 / dbound_nor) + vel121 * (        0.5 * bound_slab121 +         0.5 * bound_slab122))
    jf122 <-  0.00013225 * ((free_slab122 - free_slab123) / (      5e-05 / dfree_nor +    0.000125 / dfree_nor) + vel122 * (0.7142857143 * free_slab122 + 0.2857142857 * free_slab123))
    jb122 <-  0.00013225 * ((bound_slab122 - bound_slab123) / (      5e-05 / dbound_nor +    0.000125 / dbound_nor) + vel122 * (0.7142857143 * bound_slab122 + 0.2857142857 * bound_slab123))
    jf123 <- 0.0001380625 * ((free_slab123 - free_slab124) / (   0.000125 / dfree_nor +    0.000125 / dfree_nor) + vel123 * (        0.5 * free_slab123 +         0.5 * free_slab124))
    jb123 <- 0.0001380625 * ((bound_slab123 - bound_slab124) / (   0.000125 / dbound_nor +    0.000125 / dbound_nor) + vel123 * (        0.5 * bound_slab123 +         0.5 * bound_slab124))
    jf124 <-    0.000144 * ((free_slab124 - free_slab125) / (   0.000125 / dfree_nor +    0.000125 / dfree_nor) + vel124 * (        0.5 * free_slab124 +         0.5 * free_slab125))
    jb124 <-    0.000144 * ((bound_slab124 - bound_slab125) / (   0.000125 / dbound_nor +    0.000125 / dbound_nor) + vel124 * (        0.5 * bound_slab124 +         0.5 * bound_slab125))
    jf125 <- 0.0001500625 * ((free_slab125 - free_slab126) / (   0.000125 / dfree_nor +    0.000125 / dfree_nor) + vel125 * (        0.5 * free_slab125 +         0.5 * free_slab126))
    jb125 <- 0.0001500625 * ((bound_slab125 - bound_slab126) / (   0.000125 / dbound_nor +    0.000125 / dbound_nor) + vel125 * (        0.5 * bound_slab125 +         0.5 * bound_slab126))
    jf126 <-  0.00015625 * ((free_slab126 - free_slab127) / (   0.000125 / dfree_nor +    0.000125 / dfree_nor) + vel126 * (        0.5 * free_slab126 +         0.5 * free_slab127))
    jb126 <-  0.00015625 * ((bound_slab126 - bound_slab127) / (   0.000125 / dbound_nor +    0.000125 / dbound_nor) + vel126 * (        0.5 * bound_slab126 +         0.5 * bound_slab127))
    jf127 <- 0.0001625625 * ((free_slab127 - free_slab128) / (   0.000125 / dfree_nor +    0.000125 / dfree_nor) + vel127 * (        0.5 * free_slab127 +         0.5 * free_slab128))
    jb127 <- 0.0001625625 * ((bound_slab127 - bound_slab128) / (   0.000125 / dbound_nor +    0.000125 / dbound_nor) + vel127 * (        0.5 * bound_slab127 +         0.5 * bound_slab128))
    jf128 <-    0.000169 * ((free_slab128 - free_slab129) / (   0.000125 / dfree_nor +    0.000125 / dfree_nor) + vel128 * (        0.5 * free_slab128 +         0.5 * free_slab129))
    jb128 <-    0.000169 * ((bound_slab128 - bound_slab129) / (   0.000125 / dbound_nor +    0.000125 / dbound_nor) + vel128 * (        0.5 * bound_slab128 +         0.5 * bound_slab129))
    jf129 <- 0.0001755625 * ((free_slab129 - free_slab130) / (   0.000125 / dfree_nor +    0.000125 / dfree_nor) + vel129 * (        0.5 * free_slab129 +         0.5 * free_slab130))
    jb129 <- 0.0001755625 * ((bound_slab129 - bound_slab130) / (   0.000125 / dbound_nor +    0.000125 / dbound_nor) + vel129 * (        0.5 * bound_slab129 +         0.5 * bound_slab130))
    jf130 <-  0.00018225 * ((free_slab130 - free_slab131) / (   0.000125 / dfree_nor +     0.00025 / dfree_nor) + vel130 * (0.6666666667 * free_slab130 + 0.3333333333 * free_slab131))
    jb130 <-  0.00018225 * ((bound_slab130 - bound_slab131) / (   0.000125 / dbound_nor +     0.00025 / dbound_nor) + vel130 * (0.6666666667 * bound_slab130 + 0.3333333333 * bound_slab131))
    jf131 <-    0.000196 * ((free_slab131 - free_slab132) / (    0.00025 / dfree_nor +     0.00025 / dfree_nor) + vel131 * (        0.5 * free_slab131 +         0.5 * free_slab132))
    jb131 <-    0.000196 * ((bound_slab131 - bound_slab132) / (    0.00025 / dbound_nor +     0.00025 / dbound_nor) + vel131 * (        0.5 * bound_slab131 +         0.5 * bound_slab132))
    jf132 <-  0.00021025 * ((free_slab132 - free_slab133) / (    0.00025 / dfree_nor +     0.00025 / dfree_nor) + vel132 * (        0.5 * free_slab132 +         0.5 * free_slab133))
    jb132 <-  0.00021025 * ((bound_slab132 - bound_slab133) / (    0.00025 / dbound_nor +     0.00025 / dbound_nor) + vel132 * (        0.5 * bound_slab132 +         0.5 * bound_slab133))

    # Shell balances (time in h; rates in the printed per-second units x 3600)
    src1 <- release * 1e-6 / (4 * pi * 1.162916667e-10)
    zin1 <- vmax_cell * free_slab1 / (free_slab1 + kecell)
    zef1 <- vmax_cell * intracell_slab1 / (intracell_slab1 + kc_cell)
    upt1 <- via1 * tumor_slab1 * (zin1 - zef1) * 1e-12
    d/dt(free_slab1) <- 3600 * ((0 - jf1) / 1.162916667e-10 + (kunbind_alb * bound_slab1 - kbind_alb * free_slab1) - upt1 - via1 * gfree_tum * free_slab1) + src1
    d/dt(bound_slab1) <- 3600 * ((0 - jb1) / 1.162916667e-10 - (kunbind_alb * bound_slab1 - kbind_alb * free_slab1) - via1 * gbound_tum * bound_slab1)
    d/dt(intracell_slab1) <- 3600 * via1 * (zin1 - zef1)
    d/dt(tumor_slab1) <- 3600 * via1 * ((kgrow - kdeath) * tumor_slab1 - kkill * intracell_slab1 / (intracell_slab1 + ec50) * tumor_slab1 - kcrowd * tumor_slab1^2)
    zin2 <- vmax_cell * free_slab2 / (free_slab2 + kecell)
    zef2 <- vmax_cell * intracell_slab2 / (intracell_slab2 + kc_cell)
    upt2 <- via2 * tumor_slab2 * (zin2 - zef2) * 1e-12
    d/dt(free_slab2) <- 3600 * ((jf1 - jf2) / 1.240416667e-10 + (kunbind_alb * bound_slab2 - kbind_alb * free_slab2) - upt2 - via2 * gfree_tum * free_slab2)
    d/dt(bound_slab2) <- 3600 * ((jb1 - jb2) / 1.240416667e-10 - (kunbind_alb * bound_slab2 - kbind_alb * free_slab2) - via2 * gbound_tum * bound_slab2)
    d/dt(intracell_slab2) <- 3600 * via2 * (zin2 - zef2)
    d/dt(tumor_slab2) <- 3600 * via2 * ((kgrow - kdeath) * tumor_slab2 - kkill * intracell_slab2 / (intracell_slab2 + ec50) * tumor_slab2 - kcrowd * tumor_slab2^2)
    zin3 <- vmax_cell * free_slab3 / (free_slab3 + kecell)
    zef3 <- vmax_cell * intracell_slab3 / (intracell_slab3 + kc_cell)
    upt3 <- via3 * tumor_slab3 * (zin3 - zef3) * 1e-12
    d/dt(free_slab3) <- 3600 * ((jf2 - jf3) / 1.320416667e-10 + (kunbind_alb * bound_slab3 - kbind_alb * free_slab3) - upt3 - via3 * gfree_tum * free_slab3)
    d/dt(bound_slab3) <- 3600 * ((jb2 - jb3) / 1.320416667e-10 - (kunbind_alb * bound_slab3 - kbind_alb * free_slab3) - via3 * gbound_tum * bound_slab3)
    d/dt(intracell_slab3) <- 3600 * via3 * (zin3 - zef3)
    d/dt(tumor_slab3) <- 3600 * via3 * ((kgrow - kdeath) * tumor_slab3 - kkill * intracell_slab3 / (intracell_slab3 + ec50) * tumor_slab3 - kcrowd * tumor_slab3^2)
    zin4 <- vmax_cell * free_slab4 / (free_slab4 + kecell)
    zef4 <- vmax_cell * intracell_slab4 / (intracell_slab4 + kc_cell)
    upt4 <- via4 * tumor_slab4 * (zin4 - zef4) * 1e-12
    d/dt(free_slab4) <- 3600 * ((jf3 - jf4) / 1.402916667e-10 + (kunbind_alb * bound_slab4 - kbind_alb * free_slab4) - upt4 - via4 * gfree_tum * free_slab4)
    d/dt(bound_slab4) <- 3600 * ((jb3 - jb4) / 1.402916667e-10 - (kunbind_alb * bound_slab4 - kbind_alb * free_slab4) - via4 * gbound_tum * bound_slab4)
    d/dt(intracell_slab4) <- 3600 * via4 * (zin4 - zef4)
    d/dt(tumor_slab4) <- 3600 * via4 * ((kgrow - kdeath) * tumor_slab4 - kkill * intracell_slab4 / (intracell_slab4 + ec50) * tumor_slab4 - kcrowd * tumor_slab4^2)
    zin5 <- vmax_cell * free_slab5 / (free_slab5 + kecell)
    zef5 <- vmax_cell * intracell_slab5 / (intracell_slab5 + kc_cell)
    upt5 <- via5 * tumor_slab5 * (zin5 - zef5) * 1e-12
    d/dt(free_slab5) <- 3600 * ((jf4 - jf5) / 1.487916667e-10 + (kunbind_alb * bound_slab5 - kbind_alb * free_slab5) - upt5 - via5 * gfree_tum * free_slab5)
    d/dt(bound_slab5) <- 3600 * ((jb4 - jb5) / 1.487916667e-10 - (kunbind_alb * bound_slab5 - kbind_alb * free_slab5) - via5 * gbound_tum * bound_slab5)
    d/dt(intracell_slab5) <- 3600 * via5 * (zin5 - zef5)
    d/dt(tumor_slab5) <- 3600 * via5 * ((kgrow - kdeath) * tumor_slab5 - kkill * intracell_slab5 / (intracell_slab5 + ec50) * tumor_slab5 - kcrowd * tumor_slab5^2)
    zin6 <- vmax_cell * free_slab6 / (free_slab6 + kecell)
    zef6 <- vmax_cell * intracell_slab6 / (intracell_slab6 + kc_cell)
    upt6 <- via6 * tumor_slab6 * (zin6 - zef6) * 1e-12
    d/dt(free_slab6) <- 3600 * ((jf5 - jf6) / 1.575416667e-10 + (kunbind_alb * bound_slab6 - kbind_alb * free_slab6) - upt6 - via6 * gfree_tum * free_slab6)
    d/dt(bound_slab6) <- 3600 * ((jb5 - jb6) / 1.575416667e-10 - (kunbind_alb * bound_slab6 - kbind_alb * free_slab6) - via6 * gbound_tum * bound_slab6)
    d/dt(intracell_slab6) <- 3600 * via6 * (zin6 - zef6)
    d/dt(tumor_slab6) <- 3600 * via6 * ((kgrow - kdeath) * tumor_slab6 - kkill * intracell_slab6 / (intracell_slab6 + ec50) * tumor_slab6 - kcrowd * tumor_slab6^2)
    zin7 <- vmax_cell * free_slab7 / (free_slab7 + kecell)
    zef7 <- vmax_cell * intracell_slab7 / (intracell_slab7 + kc_cell)
    upt7 <- via7 * tumor_slab7 * (zin7 - zef7) * 1e-12
    d/dt(free_slab7) <- 3600 * ((jf6 - jf7) / 1.665416667e-10 + (kunbind_alb * bound_slab7 - kbind_alb * free_slab7) - upt7 - via7 * gfree_tum * free_slab7)
    d/dt(bound_slab7) <- 3600 * ((jb6 - jb7) / 1.665416667e-10 - (kunbind_alb * bound_slab7 - kbind_alb * free_slab7) - via7 * gbound_tum * bound_slab7)
    d/dt(intracell_slab7) <- 3600 * via7 * (zin7 - zef7)
    d/dt(tumor_slab7) <- 3600 * via7 * ((kgrow - kdeath) * tumor_slab7 - kkill * intracell_slab7 / (intracell_slab7 + ec50) * tumor_slab7 - kcrowd * tumor_slab7^2)
    zin8 <- vmax_cell * free_slab8 / (free_slab8 + kecell)
    zef8 <- vmax_cell * intracell_slab8 / (intracell_slab8 + kc_cell)
    upt8 <- via8 * tumor_slab8 * (zin8 - zef8) * 1e-12
    d/dt(free_slab8) <- 3600 * ((jf7 - jf8) / 1.757916667e-10 + (kunbind_alb * bound_slab8 - kbind_alb * free_slab8) - upt8 - via8 * gfree_tum * free_slab8)
    d/dt(bound_slab8) <- 3600 * ((jb7 - jb8) / 1.757916667e-10 - (kunbind_alb * bound_slab8 - kbind_alb * free_slab8) - via8 * gbound_tum * bound_slab8)
    d/dt(intracell_slab8) <- 3600 * via8 * (zin8 - zef8)
    d/dt(tumor_slab8) <- 3600 * via8 * ((kgrow - kdeath) * tumor_slab8 - kkill * intracell_slab8 / (intracell_slab8 + ec50) * tumor_slab8 - kcrowd * tumor_slab8^2)
    zin9 <- vmax_cell * free_slab9 / (free_slab9 + kecell)
    zef9 <- vmax_cell * intracell_slab9 / (intracell_slab9 + kc_cell)
    upt9 <- via9 * tumor_slab9 * (zin9 - zef9) * 1e-12
    d/dt(free_slab9) <- 3600 * ((jf8 - jf9) / 1.852916667e-10 + (kunbind_alb * bound_slab9 - kbind_alb * free_slab9) - upt9 - via9 * gfree_tum * free_slab9)
    d/dt(bound_slab9) <- 3600 * ((jb8 - jb9) / 1.852916667e-10 - (kunbind_alb * bound_slab9 - kbind_alb * free_slab9) - via9 * gbound_tum * bound_slab9)
    d/dt(intracell_slab9) <- 3600 * via9 * (zin9 - zef9)
    d/dt(tumor_slab9) <- 3600 * via9 * ((kgrow - kdeath) * tumor_slab9 - kkill * intracell_slab9 / (intracell_slab9 + ec50) * tumor_slab9 - kcrowd * tumor_slab9^2)
    zin10 <- vmax_cell * free_slab10 / (free_slab10 + kecell)
    zef10 <- vmax_cell * intracell_slab10 / (intracell_slab10 + kc_cell)
    upt10 <- via10 * tumor_slab10 * (zin10 - zef10) * 1e-12
    d/dt(free_slab10) <- 3600 * ((jf9 - jf10) / 1.950416667e-10 + (kunbind_alb * bound_slab10 - kbind_alb * free_slab10) - upt10 - via10 * gfree_tum * free_slab10)
    d/dt(bound_slab10) <- 3600 * ((jb9 - jb10) / 1.950416667e-10 - (kunbind_alb * bound_slab10 - kbind_alb * free_slab10) - via10 * gbound_tum * bound_slab10)
    d/dt(intracell_slab10) <- 3600 * via10 * (zin10 - zef10)
    d/dt(tumor_slab10) <- 3600 * via10 * ((kgrow - kdeath) * tumor_slab10 - kkill * intracell_slab10 / (intracell_slab10 + ec50) * tumor_slab10 - kcrowd * tumor_slab10^2)
    zin11 <- vmax_cell * free_slab11 / (free_slab11 + kecell)
    zef11 <- vmax_cell * intracell_slab11 / (intracell_slab11 + kc_cell)
    upt11 <- via11 * tumor_slab11 * (zin11 - zef11) * 1e-12
    d/dt(free_slab11) <- 3600 * ((jf10 - jf11) / 2.050416667e-10 + (kunbind_alb * bound_slab11 - kbind_alb * free_slab11) - upt11 - via11 * gfree_tum * free_slab11)
    d/dt(bound_slab11) <- 3600 * ((jb10 - jb11) / 2.050416667e-10 - (kunbind_alb * bound_slab11 - kbind_alb * free_slab11) - via11 * gbound_tum * bound_slab11)
    d/dt(intracell_slab11) <- 3600 * via11 * (zin11 - zef11)
    d/dt(tumor_slab11) <- 3600 * via11 * ((kgrow - kdeath) * tumor_slab11 - kkill * intracell_slab11 / (intracell_slab11 + ec50) * tumor_slab11 - kcrowd * tumor_slab11^2)
    zin12 <- vmax_cell * free_slab12 / (free_slab12 + kecell)
    zef12 <- vmax_cell * intracell_slab12 / (intracell_slab12 + kc_cell)
    upt12 <- via12 * tumor_slab12 * (zin12 - zef12) * 1e-12
    d/dt(free_slab12) <- 3600 * ((jf11 - jf12) / 2.152916667e-10 + (kunbind_alb * bound_slab12 - kbind_alb * free_slab12) - upt12 - via12 * gfree_tum * free_slab12)
    d/dt(bound_slab12) <- 3600 * ((jb11 - jb12) / 2.152916667e-10 - (kunbind_alb * bound_slab12 - kbind_alb * free_slab12) - via12 * gbound_tum * bound_slab12)
    d/dt(intracell_slab12) <- 3600 * via12 * (zin12 - zef12)
    d/dt(tumor_slab12) <- 3600 * via12 * ((kgrow - kdeath) * tumor_slab12 - kkill * intracell_slab12 / (intracell_slab12 + ec50) * tumor_slab12 - kcrowd * tumor_slab12^2)
    zin13 <- vmax_cell * free_slab13 / (free_slab13 + kecell)
    zef13 <- vmax_cell * intracell_slab13 / (intracell_slab13 + kc_cell)
    upt13 <- via13 * tumor_slab13 * (zin13 - zef13) * 1e-12
    d/dt(free_slab13) <- 3600 * ((jf12 - jf13) / 2.257916667e-10 + (kunbind_alb * bound_slab13 - kbind_alb * free_slab13) - upt13 - via13 * gfree_tum * free_slab13)
    d/dt(bound_slab13) <- 3600 * ((jb12 - jb13) / 2.257916667e-10 - (kunbind_alb * bound_slab13 - kbind_alb * free_slab13) - via13 * gbound_tum * bound_slab13)
    d/dt(intracell_slab13) <- 3600 * via13 * (zin13 - zef13)
    d/dt(tumor_slab13) <- 3600 * via13 * ((kgrow - kdeath) * tumor_slab13 - kkill * intracell_slab13 / (intracell_slab13 + ec50) * tumor_slab13 - kcrowd * tumor_slab13^2)
    zin14 <- vmax_cell * free_slab14 / (free_slab14 + kecell)
    zef14 <- vmax_cell * intracell_slab14 / (intracell_slab14 + kc_cell)
    upt14 <- via14 * tumor_slab14 * (zin14 - zef14) * 1e-12
    d/dt(free_slab14) <- 3600 * ((jf13 - jf14) / 2.365416667e-10 + (kunbind_alb * bound_slab14 - kbind_alb * free_slab14) - upt14 - via14 * gfree_tum * free_slab14)
    d/dt(bound_slab14) <- 3600 * ((jb13 - jb14) / 2.365416667e-10 - (kunbind_alb * bound_slab14 - kbind_alb * free_slab14) - via14 * gbound_tum * bound_slab14)
    d/dt(intracell_slab14) <- 3600 * via14 * (zin14 - zef14)
    d/dt(tumor_slab14) <- 3600 * via14 * ((kgrow - kdeath) * tumor_slab14 - kkill * intracell_slab14 / (intracell_slab14 + ec50) * tumor_slab14 - kcrowd * tumor_slab14^2)
    zin15 <- vmax_cell * free_slab15 / (free_slab15 + kecell)
    zef15 <- vmax_cell * intracell_slab15 / (intracell_slab15 + kc_cell)
    upt15 <- via15 * tumor_slab15 * (zin15 - zef15) * 1e-12
    d/dt(free_slab15) <- 3600 * ((jf14 - jf15) / 2.475416667e-10 + (kunbind_alb * bound_slab15 - kbind_alb * free_slab15) - upt15 - via15 * gfree_tum * free_slab15)
    d/dt(bound_slab15) <- 3600 * ((jb14 - jb15) / 2.475416667e-10 - (kunbind_alb * bound_slab15 - kbind_alb * free_slab15) - via15 * gbound_tum * bound_slab15)
    d/dt(intracell_slab15) <- 3600 * via15 * (zin15 - zef15)
    d/dt(tumor_slab15) <- 3600 * via15 * ((kgrow - kdeath) * tumor_slab15 - kkill * intracell_slab15 / (intracell_slab15 + ec50) * tumor_slab15 - kcrowd * tumor_slab15^2)
    zin16 <- vmax_cell * free_slab16 / (free_slab16 + kecell)
    zef16 <- vmax_cell * intracell_slab16 / (intracell_slab16 + kc_cell)
    upt16 <- via16 * tumor_slab16 * (zin16 - zef16) * 1e-12
    d/dt(free_slab16) <- 3600 * ((jf15 - jf16) / 2.587916667e-10 + (kunbind_alb * bound_slab16 - kbind_alb * free_slab16) - upt16 - via16 * gfree_tum * free_slab16)
    d/dt(bound_slab16) <- 3600 * ((jb15 - jb16) / 2.587916667e-10 - (kunbind_alb * bound_slab16 - kbind_alb * free_slab16) - via16 * gbound_tum * bound_slab16)
    d/dt(intracell_slab16) <- 3600 * via16 * (zin16 - zef16)
    d/dt(tumor_slab16) <- 3600 * via16 * ((kgrow - kdeath) * tumor_slab16 - kkill * intracell_slab16 / (intracell_slab16 + ec50) * tumor_slab16 - kcrowd * tumor_slab16^2)
    zin17 <- vmax_cell * free_slab17 / (free_slab17 + kecell)
    zef17 <- vmax_cell * intracell_slab17 / (intracell_slab17 + kc_cell)
    upt17 <- via17 * tumor_slab17 * (zin17 - zef17) * 1e-12
    d/dt(free_slab17) <- 3600 * ((jf16 - jf17) / 2.702916667e-10 + (kunbind_alb * bound_slab17 - kbind_alb * free_slab17) - upt17 - via17 * gfree_tum * free_slab17)
    d/dt(bound_slab17) <- 3600 * ((jb16 - jb17) / 2.702916667e-10 - (kunbind_alb * bound_slab17 - kbind_alb * free_slab17) - via17 * gbound_tum * bound_slab17)
    d/dt(intracell_slab17) <- 3600 * via17 * (zin17 - zef17)
    d/dt(tumor_slab17) <- 3600 * via17 * ((kgrow - kdeath) * tumor_slab17 - kkill * intracell_slab17 / (intracell_slab17 + ec50) * tumor_slab17 - kcrowd * tumor_slab17^2)
    zin18 <- vmax_cell * free_slab18 / (free_slab18 + kecell)
    zef18 <- vmax_cell * intracell_slab18 / (intracell_slab18 + kc_cell)
    upt18 <- via18 * tumor_slab18 * (zin18 - zef18) * 1e-12
    d/dt(free_slab18) <- 3600 * ((jf17 - jf18) / 2.820416667e-10 + (kunbind_alb * bound_slab18 - kbind_alb * free_slab18) - upt18 - via18 * gfree_tum * free_slab18)
    d/dt(bound_slab18) <- 3600 * ((jb17 - jb18) / 2.820416667e-10 - (kunbind_alb * bound_slab18 - kbind_alb * free_slab18) - via18 * gbound_tum * bound_slab18)
    d/dt(intracell_slab18) <- 3600 * via18 * (zin18 - zef18)
    d/dt(tumor_slab18) <- 3600 * via18 * ((kgrow - kdeath) * tumor_slab18 - kkill * intracell_slab18 / (intracell_slab18 + ec50) * tumor_slab18 - kcrowd * tumor_slab18^2)
    zin19 <- vmax_cell * free_slab19 / (free_slab19 + kecell)
    zef19 <- vmax_cell * intracell_slab19 / (intracell_slab19 + kc_cell)
    upt19 <- via19 * tumor_slab19 * (zin19 - zef19) * 1e-12
    d/dt(free_slab19) <- 3600 * ((jf18 - jf19) / 2.940416667e-10 + (kunbind_alb * bound_slab19 - kbind_alb * free_slab19) - upt19 - via19 * gfree_tum * free_slab19)
    d/dt(bound_slab19) <- 3600 * ((jb18 - jb19) / 2.940416667e-10 - (kunbind_alb * bound_slab19 - kbind_alb * free_slab19) - via19 * gbound_tum * bound_slab19)
    d/dt(intracell_slab19) <- 3600 * via19 * (zin19 - zef19)
    d/dt(tumor_slab19) <- 3600 * via19 * ((kgrow - kdeath) * tumor_slab19 - kkill * intracell_slab19 / (intracell_slab19 + ec50) * tumor_slab19 - kcrowd * tumor_slab19^2)
    zin20 <- vmax_cell * free_slab20 / (free_slab20 + kecell)
    zef20 <- vmax_cell * intracell_slab20 / (intracell_slab20 + kc_cell)
    upt20 <- via20 * tumor_slab20 * (zin20 - zef20) * 1e-12
    d/dt(free_slab20) <- 3600 * ((jf19 - jf20) / 3.062916667e-10 + (kunbind_alb * bound_slab20 - kbind_alb * free_slab20) - upt20 - via20 * gfree_tum * free_slab20)
    d/dt(bound_slab20) <- 3600 * ((jb19 - jb20) / 3.062916667e-10 - (kunbind_alb * bound_slab20 - kbind_alb * free_slab20) - via20 * gbound_tum * bound_slab20)
    d/dt(intracell_slab20) <- 3600 * via20 * (zin20 - zef20)
    d/dt(tumor_slab20) <- 3600 * via20 * ((kgrow - kdeath) * tumor_slab20 - kkill * intracell_slab20 / (intracell_slab20 + ec50) * tumor_slab20 - kcrowd * tumor_slab20^2)
    zin21 <- vmax_cell * free_slab21 / (free_slab21 + kecell)
    zef21 <- vmax_cell * intracell_slab21 / (intracell_slab21 + kc_cell)
    upt21 <- via21 * tumor_slab21 * (zin21 - zef21) * 1e-12
    d/dt(free_slab21) <- 3600 * ((jf20 - jf21) / 6.503333333e-10 + (kunbind_alb * bound_slab21 - kbind_alb * free_slab21) - upt21 - via21 * gfree_tum * free_slab21)
    d/dt(bound_slab21) <- 3600 * ((jb20 - jb21) / 6.503333333e-10 - (kunbind_alb * bound_slab21 - kbind_alb * free_slab21) - via21 * gbound_tum * bound_slab21)
    d/dt(intracell_slab21) <- 3600 * via21 * (zin21 - zef21)
    d/dt(tumor_slab21) <- 3600 * via21 * ((kgrow - kdeath) * tumor_slab21 - kkill * intracell_slab21 / (intracell_slab21 + ec50) * tumor_slab21 - kcrowd * tumor_slab21^2)
    zin22 <- vmax_cell * free_slab22 / (free_slab22 + kecell)
    zef22 <- vmax_cell * intracell_slab22 / (intracell_slab22 + kc_cell)
    upt22 <- via22 * tumor_slab22 * (zin22 - zef22) * 1e-12
    d/dt(free_slab22) <- 3600 * ((jf21 - jf22) / 7.023333333e-10 + (kunbind_alb * bound_slab22 - kbind_alb * free_slab22) - upt22 - via22 * gfree_tum * free_slab22)
    d/dt(bound_slab22) <- 3600 * ((jb21 - jb22) / 7.023333333e-10 - (kunbind_alb * bound_slab22 - kbind_alb * free_slab22) - via22 * gbound_tum * bound_slab22)
    d/dt(intracell_slab22) <- 3600 * via22 * (zin22 - zef22)
    d/dt(tumor_slab22) <- 3600 * via22 * ((kgrow - kdeath) * tumor_slab22 - kkill * intracell_slab22 / (intracell_slab22 + ec50) * tumor_slab22 - kcrowd * tumor_slab22^2)
    zin23 <- vmax_cell * free_slab23 / (free_slab23 + kecell)
    zef23 <- vmax_cell * intracell_slab23 / (intracell_slab23 + kc_cell)
    upt23 <- via23 * tumor_slab23 * (zin23 - zef23) * 1e-12
    d/dt(free_slab23) <- 3600 * ((jf22 - jf23) / 7.563333333e-10 + (kunbind_alb * bound_slab23 - kbind_alb * free_slab23) - upt23 - via23 * gfree_tum * free_slab23)
    d/dt(bound_slab23) <- 3600 * ((jb22 - jb23) / 7.563333333e-10 - (kunbind_alb * bound_slab23 - kbind_alb * free_slab23) - via23 * gbound_tum * bound_slab23)
    d/dt(intracell_slab23) <- 3600 * via23 * (zin23 - zef23)
    d/dt(tumor_slab23) <- 3600 * via23 * ((kgrow - kdeath) * tumor_slab23 - kkill * intracell_slab23 / (intracell_slab23 + ec50) * tumor_slab23 - kcrowd * tumor_slab23^2)
    zin24 <- vmax_cell * free_slab24 / (free_slab24 + kecell)
    zef24 <- vmax_cell * intracell_slab24 / (intracell_slab24 + kc_cell)
    upt24 <- via24 * tumor_slab24 * (zin24 - zef24) * 1e-12
    d/dt(free_slab24) <- 3600 * ((jf23 - jf24) / 8.123333333e-10 + (kunbind_alb * bound_slab24 - kbind_alb * free_slab24) - upt24 - via24 * gfree_tum * free_slab24)
    d/dt(bound_slab24) <- 3600 * ((jb23 - jb24) / 8.123333333e-10 - (kunbind_alb * bound_slab24 - kbind_alb * free_slab24) - via24 * gbound_tum * bound_slab24)
    d/dt(intracell_slab24) <- 3600 * via24 * (zin24 - zef24)
    d/dt(tumor_slab24) <- 3600 * via24 * ((kgrow - kdeath) * tumor_slab24 - kkill * intracell_slab24 / (intracell_slab24 + ec50) * tumor_slab24 - kcrowd * tumor_slab24^2)
    zin25 <- vmax_cell * free_slab25 / (free_slab25 + kecell)
    zef25 <- vmax_cell * intracell_slab25 / (intracell_slab25 + kc_cell)
    upt25 <- via25 * tumor_slab25 * (zin25 - zef25) * 1e-12
    d/dt(free_slab25) <- 3600 * ((jf24 - jf25) / 8.703333333e-10 + (kunbind_alb * bound_slab25 - kbind_alb * free_slab25) - upt25 - via25 * gfree_tum * free_slab25)
    d/dt(bound_slab25) <- 3600 * ((jb24 - jb25) / 8.703333333e-10 - (kunbind_alb * bound_slab25 - kbind_alb * free_slab25) - via25 * gbound_tum * bound_slab25)
    d/dt(intracell_slab25) <- 3600 * via25 * (zin25 - zef25)
    d/dt(tumor_slab25) <- 3600 * via25 * ((kgrow - kdeath) * tumor_slab25 - kkill * intracell_slab25 / (intracell_slab25 + ec50) * tumor_slab25 - kcrowd * tumor_slab25^2)
    zin26 <- vmax_cell * free_slab26 / (free_slab26 + kecell)
    zef26 <- vmax_cell * intracell_slab26 / (intracell_slab26 + kc_cell)
    upt26 <- via26 * tumor_slab26 * (zin26 - zef26) * 1e-12
    d/dt(free_slab26) <- 3600 * ((jf25 - jf26) / 9.303333333e-10 + (kunbind_alb * bound_slab26 - kbind_alb * free_slab26) - upt26 - via26 * gfree_tum * free_slab26)
    d/dt(bound_slab26) <- 3600 * ((jb25 - jb26) / 9.303333333e-10 - (kunbind_alb * bound_slab26 - kbind_alb * free_slab26) - via26 * gbound_tum * bound_slab26)
    d/dt(intracell_slab26) <- 3600 * via26 * (zin26 - zef26)
    d/dt(tumor_slab26) <- 3600 * via26 * ((kgrow - kdeath) * tumor_slab26 - kkill * intracell_slab26 / (intracell_slab26 + ec50) * tumor_slab26 - kcrowd * tumor_slab26^2)
    zin27 <- vmax_cell * free_slab27 / (free_slab27 + kecell)
    zef27 <- vmax_cell * intracell_slab27 / (intracell_slab27 + kc_cell)
    upt27 <- via27 * tumor_slab27 * (zin27 - zef27) * 1e-12
    d/dt(free_slab27) <- 3600 * ((jf26 - jf27) / 9.923333333e-10 + (kunbind_alb * bound_slab27 - kbind_alb * free_slab27) - upt27 - via27 * gfree_tum * free_slab27)
    d/dt(bound_slab27) <- 3600 * ((jb26 - jb27) / 9.923333333e-10 - (kunbind_alb * bound_slab27 - kbind_alb * free_slab27) - via27 * gbound_tum * bound_slab27)
    d/dt(intracell_slab27) <- 3600 * via27 * (zin27 - zef27)
    d/dt(tumor_slab27) <- 3600 * via27 * ((kgrow - kdeath) * tumor_slab27 - kkill * intracell_slab27 / (intracell_slab27 + ec50) * tumor_slab27 - kcrowd * tumor_slab27^2)
    zin28 <- vmax_cell * free_slab28 / (free_slab28 + kecell)
    zef28 <- vmax_cell * intracell_slab28 / (intracell_slab28 + kc_cell)
    upt28 <- via28 * tumor_slab28 * (zin28 - zef28) * 1e-12
    d/dt(free_slab28) <- 3600 * ((jf27 - jf28) / 1.056333333e-09 + (kunbind_alb * bound_slab28 - kbind_alb * free_slab28) - upt28 - via28 * gfree_tum * free_slab28)
    d/dt(bound_slab28) <- 3600 * ((jb27 - jb28) / 1.056333333e-09 - (kunbind_alb * bound_slab28 - kbind_alb * free_slab28) - via28 * gbound_tum * bound_slab28)
    d/dt(intracell_slab28) <- 3600 * via28 * (zin28 - zef28)
    d/dt(tumor_slab28) <- 3600 * via28 * ((kgrow - kdeath) * tumor_slab28 - kkill * intracell_slab28 / (intracell_slab28 + ec50) * tumor_slab28 - kcrowd * tumor_slab28^2)
    zin29 <- vmax_cell * free_slab29 / (free_slab29 + kecell)
    zef29 <- vmax_cell * intracell_slab29 / (intracell_slab29 + kc_cell)
    upt29 <- via29 * tumor_slab29 * (zin29 - zef29) * 1e-12
    d/dt(free_slab29) <- 3600 * ((jf28 - jf29) / 1.122333333e-09 + (kunbind_alb * bound_slab29 - kbind_alb * free_slab29) - upt29 - via29 * gfree_tum * free_slab29)
    d/dt(bound_slab29) <- 3600 * ((jb28 - jb29) / 1.122333333e-09 - (kunbind_alb * bound_slab29 - kbind_alb * free_slab29) - via29 * gbound_tum * bound_slab29)
    d/dt(intracell_slab29) <- 3600 * via29 * (zin29 - zef29)
    d/dt(tumor_slab29) <- 3600 * via29 * ((kgrow - kdeath) * tumor_slab29 - kkill * intracell_slab29 / (intracell_slab29 + ec50) * tumor_slab29 - kcrowd * tumor_slab29^2)
    zin30 <- vmax_cell * free_slab30 / (free_slab30 + kecell)
    zef30 <- vmax_cell * intracell_slab30 / (intracell_slab30 + kc_cell)
    upt30 <- via30 * tumor_slab30 * (zin30 - zef30) * 1e-12
    d/dt(free_slab30) <- 3600 * ((jf29 - jf30) / 1.190333333e-09 + (kunbind_alb * bound_slab30 - kbind_alb * free_slab30) - upt30 - via30 * gfree_tum * free_slab30)
    d/dt(bound_slab30) <- 3600 * ((jb29 - jb30) / 1.190333333e-09 - (kunbind_alb * bound_slab30 - kbind_alb * free_slab30) - via30 * gbound_tum * bound_slab30)
    d/dt(intracell_slab30) <- 3600 * via30 * (zin30 - zef30)
    d/dt(tumor_slab30) <- 3600 * via30 * ((kgrow - kdeath) * tumor_slab30 - kkill * intracell_slab30 / (intracell_slab30 + ec50) * tumor_slab30 - kcrowd * tumor_slab30^2)
    zin31 <- vmax_cell * free_slab31 / (free_slab31 + kecell)
    zef31 <- vmax_cell * intracell_slab31 / (intracell_slab31 + kc_cell)
    upt31 <- via31 * tumor_slab31 * (zin31 - zef31) * 1e-12
    d/dt(free_slab31) <- 3600 * ((jf30 - jf31) / 3.286458333e-09 + (kunbind_alb * bound_slab31 - kbind_alb * free_slab31) - upt31 - via31 * gfree_tum * free_slab31)
    d/dt(bound_slab31) <- 3600 * ((jb30 - jb31) / 3.286458333e-09 - (kunbind_alb * bound_slab31 - kbind_alb * free_slab31) - via31 * gbound_tum * bound_slab31)
    d/dt(intracell_slab31) <- 3600 * via31 * (zin31 - zef31)
    d/dt(tumor_slab31) <- 3600 * via31 * ((kgrow - kdeath) * tumor_slab31 - kkill * intracell_slab31 / (intracell_slab31 + ec50) * tumor_slab31 - kcrowd * tumor_slab31^2)
    zin32 <- vmax_cell * free_slab32 / (free_slab32 + kecell)
    zef32 <- vmax_cell * intracell_slab32 / (intracell_slab32 + kc_cell)
    upt32 <- via32 * tumor_slab32 * (zin32 - zef32) * 1e-12
    d/dt(free_slab32) <- 3600 * ((jf31 - jf32) / 3.755208333e-09 + (kunbind_alb * bound_slab32 - kbind_alb * free_slab32) - upt32 - via32 * gfree_tum * free_slab32)
    d/dt(bound_slab32) <- 3600 * ((jb31 - jb32) / 3.755208333e-09 - (kunbind_alb * bound_slab32 - kbind_alb * free_slab32) - via32 * gbound_tum * bound_slab32)
    d/dt(intracell_slab32) <- 3600 * via32 * (zin32 - zef32)
    d/dt(tumor_slab32) <- 3600 * via32 * ((kgrow - kdeath) * tumor_slab32 - kkill * intracell_slab32 / (intracell_slab32 + ec50) * tumor_slab32 - kcrowd * tumor_slab32^2)
    zin33 <- vmax_cell * free_slab33 / (free_slab33 + kecell)
    zef33 <- vmax_cell * intracell_slab33 / (intracell_slab33 + kc_cell)
    upt33 <- via33 * tumor_slab33 * (zin33 - zef33) * 1e-12
    d/dt(free_slab33) <- 3600 * ((jf32 - jf33) / 4.255208333e-09 + (kunbind_alb * bound_slab33 - kbind_alb * free_slab33) - upt33 - via33 * gfree_tum * free_slab33)
    d/dt(bound_slab33) <- 3600 * ((jb32 - jb33) / 4.255208333e-09 - (kunbind_alb * bound_slab33 - kbind_alb * free_slab33) - via33 * gbound_tum * bound_slab33)
    d/dt(intracell_slab33) <- 3600 * via33 * (zin33 - zef33)
    d/dt(tumor_slab33) <- 3600 * via33 * ((kgrow - kdeath) * tumor_slab33 - kkill * intracell_slab33 / (intracell_slab33 + ec50) * tumor_slab33 - kcrowd * tumor_slab33^2)
    zin34 <- vmax_cell * free_slab34 / (free_slab34 + kecell)
    zef34 <- vmax_cell * intracell_slab34 / (intracell_slab34 + kc_cell)
    upt34 <- via34 * tumor_slab34 * (zin34 - zef34) * 1e-12
    d/dt(free_slab34) <- 3600 * ((jf33 - jf34) / 4.786458333e-09 + (kunbind_alb * bound_slab34 - kbind_alb * free_slab34) - upt34 - via34 * gfree_tum * free_slab34)
    d/dt(bound_slab34) <- 3600 * ((jb33 - jb34) / 4.786458333e-09 - (kunbind_alb * bound_slab34 - kbind_alb * free_slab34) - via34 * gbound_tum * bound_slab34)
    d/dt(intracell_slab34) <- 3600 * via34 * (zin34 - zef34)
    d/dt(tumor_slab34) <- 3600 * via34 * ((kgrow - kdeath) * tumor_slab34 - kkill * intracell_slab34 / (intracell_slab34 + ec50) * tumor_slab34 - kcrowd * tumor_slab34^2)
    zin35 <- vmax_cell * free_slab35 / (free_slab35 + kecell)
    zef35 <- vmax_cell * intracell_slab35 / (intracell_slab35 + kc_cell)
    upt35 <- via35 * tumor_slab35 * (zin35 - zef35) * 1e-12
    d/dt(free_slab35) <- 3600 * ((jf34 - jf35) / 5.348958333e-09 + (kunbind_alb * bound_slab35 - kbind_alb * free_slab35) - upt35 - via35 * gfree_tum * free_slab35)
    d/dt(bound_slab35) <- 3600 * ((jb34 - jb35) / 5.348958333e-09 - (kunbind_alb * bound_slab35 - kbind_alb * free_slab35) - via35 * gbound_tum * bound_slab35)
    d/dt(intracell_slab35) <- 3600 * via35 * (zin35 - zef35)
    d/dt(tumor_slab35) <- 3600 * via35 * ((kgrow - kdeath) * tumor_slab35 - kkill * intracell_slab35 / (intracell_slab35 + ec50) * tumor_slab35 - kcrowd * tumor_slab35^2)
    zin36 <- vmax_cell * free_slab36 / (free_slab36 + kecell)
    zef36 <- vmax_cell * intracell_slab36 / (intracell_slab36 + kc_cell)
    upt36 <- via36 * tumor_slab36 * (zin36 - zef36) * 1e-12
    d/dt(free_slab36) <- 3600 * ((jf35 - jf36) / 5.942708333e-09 + (kunbind_alb * bound_slab36 - kbind_alb * free_slab36) - upt36 - via36 * gfree_tum * free_slab36)
    d/dt(bound_slab36) <- 3600 * ((jb35 - jb36) / 5.942708333e-09 - (kunbind_alb * bound_slab36 - kbind_alb * free_slab36) - via36 * gbound_tum * bound_slab36)
    d/dt(intracell_slab36) <- 3600 * via36 * (zin36 - zef36)
    d/dt(tumor_slab36) <- 3600 * via36 * ((kgrow - kdeath) * tumor_slab36 - kkill * intracell_slab36 / (intracell_slab36 + ec50) * tumor_slab36 - kcrowd * tumor_slab36^2)
    zin37 <- vmax_cell * free_slab37 / (free_slab37 + kecell)
    zef37 <- vmax_cell * intracell_slab37 / (intracell_slab37 + kc_cell)
    upt37 <- via37 * tumor_slab37 * (zin37 - zef37) * 1e-12
    d/dt(free_slab37) <- 3600 * ((jf36 - jf37) / 6.567708333e-09 + (kunbind_alb * bound_slab37 - kbind_alb * free_slab37) - upt37 - via37 * gfree_tum * free_slab37)
    d/dt(bound_slab37) <- 3600 * ((jb36 - jb37) / 6.567708333e-09 - (kunbind_alb * bound_slab37 - kbind_alb * free_slab37) - via37 * gbound_tum * bound_slab37)
    d/dt(intracell_slab37) <- 3600 * via37 * (zin37 - zef37)
    d/dt(tumor_slab37) <- 3600 * via37 * ((kgrow - kdeath) * tumor_slab37 - kkill * intracell_slab37 / (intracell_slab37 + ec50) * tumor_slab37 - kcrowd * tumor_slab37^2)
    zin38 <- vmax_cell * free_slab38 / (free_slab38 + kecell)
    zef38 <- vmax_cell * intracell_slab38 / (intracell_slab38 + kc_cell)
    upt38 <- via38 * tumor_slab38 * (zin38 - zef38) * 1e-12
    d/dt(free_slab38) <- 3600 * ((jf37 - jf38) / 7.223958333e-09 + (kunbind_alb * bound_slab38 - kbind_alb * free_slab38) - upt38 - via38 * gfree_tum * free_slab38)
    d/dt(bound_slab38) <- 3600 * ((jb37 - jb38) / 7.223958333e-09 - (kunbind_alb * bound_slab38 - kbind_alb * free_slab38) - via38 * gbound_tum * bound_slab38)
    d/dt(intracell_slab38) <- 3600 * via38 * (zin38 - zef38)
    d/dt(tumor_slab38) <- 3600 * via38 * ((kgrow - kdeath) * tumor_slab38 - kkill * intracell_slab38 / (intracell_slab38 + ec50) * tumor_slab38 - kcrowd * tumor_slab38^2)
    zin39 <- vmax_cell * free_slab39 / (free_slab39 + kecell)
    zef39 <- vmax_cell * intracell_slab39 / (intracell_slab39 + kc_cell)
    upt39 <- via39 * tumor_slab39 * (zin39 - zef39) * 1e-12
    d/dt(free_slab39) <- 3600 * ((jf38 - jf39) / 7.911458333e-09 + (kunbind_alb * bound_slab39 - kbind_alb * free_slab39) - upt39 - via39 * gfree_tum * free_slab39)
    d/dt(bound_slab39) <- 3600 * ((jb38 - jb39) / 7.911458333e-09 - (kunbind_alb * bound_slab39 - kbind_alb * free_slab39) - via39 * gbound_tum * bound_slab39)
    d/dt(intracell_slab39) <- 3600 * via39 * (zin39 - zef39)
    d/dt(tumor_slab39) <- 3600 * via39 * ((kgrow - kdeath) * tumor_slab39 - kkill * intracell_slab39 / (intracell_slab39 + ec50) * tumor_slab39 - kcrowd * tumor_slab39^2)
    zin40 <- vmax_cell * free_slab40 / (free_slab40 + kecell)
    zef40 <- vmax_cell * intracell_slab40 / (intracell_slab40 + kc_cell)
    upt40 <- via40 * tumor_slab40 * (zin40 - zef40) * 1e-12
    d/dt(free_slab40) <- 3600 * ((jf39 - jf40) / 8.630208333e-09 + (kunbind_alb * bound_slab40 - kbind_alb * free_slab40) - upt40 - via40 * gfree_tum * free_slab40)
    d/dt(bound_slab40) <- 3600 * ((jb39 - jb40) / 8.630208333e-09 - (kunbind_alb * bound_slab40 - kbind_alb * free_slab40) - via40 * gbound_tum * bound_slab40)
    d/dt(intracell_slab40) <- 3600 * via40 * (zin40 - zef40)
    d/dt(tumor_slab40) <- 3600 * via40 * ((kgrow - kdeath) * tumor_slab40 - kkill * intracell_slab40 / (intracell_slab40 + ec50) * tumor_slab40 - kcrowd * tumor_slab40^2)
    zin41 <- vmax_cell * free_slab41 / (free_slab41 + kecell)
    zef41 <- vmax_cell * intracell_slab41 / (intracell_slab41 + kc_cell)
    upt41 <- via41 * tumor_slab41 * (zin41 - zef41) * 1e-12
    d/dt(free_slab41) <- 3600 * ((jf40 - jf41) / 9.380208333e-09 + (kunbind_alb * bound_slab41 - kbind_alb * free_slab41) - upt41 - via41 * gfree_tum * free_slab41)
    d/dt(bound_slab41) <- 3600 * ((jb40 - jb41) / 9.380208333e-09 - (kunbind_alb * bound_slab41 - kbind_alb * free_slab41) - via41 * gbound_tum * bound_slab41)
    d/dt(intracell_slab41) <- 3600 * via41 * (zin41 - zef41)
    d/dt(tumor_slab41) <- 3600 * via41 * ((kgrow - kdeath) * tumor_slab41 - kkill * intracell_slab41 / (intracell_slab41 + ec50) * tumor_slab41 - kcrowd * tumor_slab41^2)
    zin42 <- vmax_cell * free_slab42 / (free_slab42 + kecell)
    zef42 <- vmax_cell * intracell_slab42 / (intracell_slab42 + kc_cell)
    upt42 <- via42 * tumor_slab42 * (zin42 - zef42) * 1e-12
    d/dt(free_slab42) <- 3600 * ((jf41 - jf42) / 1.016145833e-08 + (kunbind_alb * bound_slab42 - kbind_alb * free_slab42) - upt42 - via42 * gfree_tum * free_slab42)
    d/dt(bound_slab42) <- 3600 * ((jb41 - jb42) / 1.016145833e-08 - (kunbind_alb * bound_slab42 - kbind_alb * free_slab42) - via42 * gbound_tum * bound_slab42)
    d/dt(intracell_slab42) <- 3600 * via42 * (zin42 - zef42)
    d/dt(tumor_slab42) <- 3600 * via42 * ((kgrow - kdeath) * tumor_slab42 - kkill * intracell_slab42 / (intracell_slab42 + ec50) * tumor_slab42 - kcrowd * tumor_slab42^2)
    zin43 <- vmax_cell * free_slab43 / (free_slab43 + kecell)
    zef43 <- vmax_cell * intracell_slab43 / (intracell_slab43 + kc_cell)
    upt43 <- via43 * tumor_slab43 * (zin43 - zef43) * 1e-12
    d/dt(free_slab43) <- 3600 * ((jf42 - jf43) / 4.290333333e-09 + (kunbind_alb * bound_slab43 - kbind_alb * free_slab43) - upt43 - via43 * gfree_tum * free_slab43)
    d/dt(bound_slab43) <- 3600 * ((jb42 - jb43) / 4.290333333e-09 - (kunbind_alb * bound_slab43 - kbind_alb * free_slab43) - via43 * gbound_tum * bound_slab43)
    d/dt(intracell_slab43) <- 3600 * via43 * (zin43 - zef43)
    d/dt(tumor_slab43) <- 3600 * via43 * ((kgrow - kdeath) * tumor_slab43 - kkill * intracell_slab43 / (intracell_slab43 + ec50) * tumor_slab43 - kcrowd * tumor_slab43^2)
    zin44 <- vmax_cell * free_slab44 / (free_slab44 + kecell)
    zef44 <- vmax_cell * intracell_slab44 / (intracell_slab44 + kc_cell)
    upt44 <- via44 * tumor_slab44 * (zin44 - zef44) * 1e-12
    d/dt(free_slab44) <- 3600 * ((jf43 - jf44) / 4.422333333e-09 + (kunbind_alb * bound_slab44 - kbind_alb * free_slab44) - upt44 - via44 * gfree_tum * free_slab44)
    d/dt(bound_slab44) <- 3600 * ((jb43 - jb44) / 4.422333333e-09 - (kunbind_alb * bound_slab44 - kbind_alb * free_slab44) - via44 * gbound_tum * bound_slab44)
    d/dt(intracell_slab44) <- 3600 * via44 * (zin44 - zef44)
    d/dt(tumor_slab44) <- 3600 * via44 * ((kgrow - kdeath) * tumor_slab44 - kkill * intracell_slab44 / (intracell_slab44 + ec50) * tumor_slab44 - kcrowd * tumor_slab44^2)
    zin45 <- vmax_cell * free_slab45 / (free_slab45 + kecell)
    zef45 <- vmax_cell * intracell_slab45 / (intracell_slab45 + kc_cell)
    upt45 <- via45 * tumor_slab45 * (zin45 - zef45) * 1e-12
    d/dt(free_slab45) <- 3600 * ((jf44 - jf45) / 4.556333333e-09 + (kunbind_alb * bound_slab45 - kbind_alb * free_slab45) - upt45 - via45 * gfree_tum * free_slab45)
    d/dt(bound_slab45) <- 3600 * ((jb44 - jb45) / 4.556333333e-09 - (kunbind_alb * bound_slab45 - kbind_alb * free_slab45) - via45 * gbound_tum * bound_slab45)
    d/dt(intracell_slab45) <- 3600 * via45 * (zin45 - zef45)
    d/dt(tumor_slab45) <- 3600 * via45 * ((kgrow - kdeath) * tumor_slab45 - kkill * intracell_slab45 / (intracell_slab45 + ec50) * tumor_slab45 - kcrowd * tumor_slab45^2)
    zin46 <- vmax_cell * free_slab46 / (free_slab46 + kecell)
    zef46 <- vmax_cell * intracell_slab46 / (intracell_slab46 + kc_cell)
    upt46 <- via46 * tumor_slab46 * (zin46 - zef46) * 1e-12
    d/dt(free_slab46) <- 3600 * ((jf45 - jf46) / 4.692333333e-09 + (kunbind_alb * bound_slab46 - kbind_alb * free_slab46) - upt46 - via46 * gfree_tum * free_slab46)
    d/dt(bound_slab46) <- 3600 * ((jb45 - jb46) / 4.692333333e-09 - (kunbind_alb * bound_slab46 - kbind_alb * free_slab46) - via46 * gbound_tum * bound_slab46)
    d/dt(intracell_slab46) <- 3600 * via46 * (zin46 - zef46)
    d/dt(tumor_slab46) <- 3600 * via46 * ((kgrow - kdeath) * tumor_slab46 - kkill * intracell_slab46 / (intracell_slab46 + ec50) * tumor_slab46 - kcrowd * tumor_slab46^2)
    zin47 <- vmax_cell * free_slab47 / (free_slab47 + kecell)
    zef47 <- vmax_cell * intracell_slab47 / (intracell_slab47 + kc_cell)
    upt47 <- via47 * tumor_slab47 * (zin47 - zef47) * 1e-12
    d/dt(free_slab47) <- 3600 * ((jf46 - jf47) / 4.830333333e-09 + (kunbind_alb * bound_slab47 - kbind_alb * free_slab47) - upt47 - via47 * gfree_tum * free_slab47)
    d/dt(bound_slab47) <- 3600 * ((jb46 - jb47) / 4.830333333e-09 - (kunbind_alb * bound_slab47 - kbind_alb * free_slab47) - via47 * gbound_tum * bound_slab47)
    d/dt(intracell_slab47) <- 3600 * via47 * (zin47 - zef47)
    d/dt(tumor_slab47) <- 3600 * via47 * ((kgrow - kdeath) * tumor_slab47 - kkill * intracell_slab47 / (intracell_slab47 + ec50) * tumor_slab47 - kcrowd * tumor_slab47^2)
    zin48 <- vmax_cell * free_slab48 / (free_slab48 + kecell)
    zef48 <- vmax_cell * intracell_slab48 / (intracell_slab48 + kc_cell)
    upt48 <- via48 * tumor_slab48 * (zin48 - zef48) * 1e-12
    d/dt(free_slab48) <- 3600 * ((jf47 - jf48) / 4.970333333e-09 + (kunbind_alb * bound_slab48 - kbind_alb * free_slab48) - upt48 - via48 * gfree_tum * free_slab48)
    d/dt(bound_slab48) <- 3600 * ((jb47 - jb48) / 4.970333333e-09 - (kunbind_alb * bound_slab48 - kbind_alb * free_slab48) - via48 * gbound_tum * bound_slab48)
    d/dt(intracell_slab48) <- 3600 * via48 * (zin48 - zef48)
    d/dt(tumor_slab48) <- 3600 * via48 * ((kgrow - kdeath) * tumor_slab48 - kkill * intracell_slab48 / (intracell_slab48 + ec50) * tumor_slab48 - kcrowd * tumor_slab48^2)
    zin49 <- vmax_cell * free_slab49 / (free_slab49 + kecell)
    zef49 <- vmax_cell * intracell_slab49 / (intracell_slab49 + kc_cell)
    upt49 <- via49 * tumor_slab49 * (zin49 - zef49) * 1e-12
    d/dt(free_slab49) <- 3600 * ((jf48 - jf49) / 5.112333333e-09 + (kunbind_alb * bound_slab49 - kbind_alb * free_slab49) - upt49 - via49 * gfree_tum * free_slab49)
    d/dt(bound_slab49) <- 3600 * ((jb48 - jb49) / 5.112333333e-09 - (kunbind_alb * bound_slab49 - kbind_alb * free_slab49) - via49 * gbound_tum * bound_slab49)
    d/dt(intracell_slab49) <- 3600 * via49 * (zin49 - zef49)
    d/dt(tumor_slab49) <- 3600 * via49 * ((kgrow - kdeath) * tumor_slab49 - kkill * intracell_slab49 / (intracell_slab49 + ec50) * tumor_slab49 - kcrowd * tumor_slab49^2)
    zin50 <- vmax_cell * free_slab50 / (free_slab50 + kecell)
    zef50 <- vmax_cell * intracell_slab50 / (intracell_slab50 + kc_cell)
    upt50 <- via50 * tumor_slab50 * (zin50 - zef50) * 1e-12
    d/dt(free_slab50) <- 3600 * ((jf49 - jf50) / 5.256333333e-09 + (kunbind_alb * bound_slab50 - kbind_alb * free_slab50) - upt50 - via50 * gfree_tum * free_slab50)
    d/dt(bound_slab50) <- 3600 * ((jb49 - jb50) / 5.256333333e-09 - (kunbind_alb * bound_slab50 - kbind_alb * free_slab50) - via50 * gbound_tum * bound_slab50)
    d/dt(intracell_slab50) <- 3600 * via50 * (zin50 - zef50)
    d/dt(tumor_slab50) <- 3600 * via50 * ((kgrow - kdeath) * tumor_slab50 - kkill * intracell_slab50 / (intracell_slab50 + ec50) * tumor_slab50 - kcrowd * tumor_slab50^2)
    zin51 <- vmax_cell * free_slab51 / (free_slab51 + kecell)
    zef51 <- vmax_cell * intracell_slab51 / (intracell_slab51 + kc_cell)
    upt51 <- via51 * tumor_slab51 * (zin51 - zef51) * 1e-12
    d/dt(free_slab51) <- 3600 * ((jf50 - jf51) / 5.402333333e-09 + (kunbind_alb * bound_slab51 - kbind_alb * free_slab51) - upt51 - via51 * gfree_tum * free_slab51)
    d/dt(bound_slab51) <- 3600 * ((jb50 - jb51) / 5.402333333e-09 - (kunbind_alb * bound_slab51 - kbind_alb * free_slab51) - via51 * gbound_tum * bound_slab51)
    d/dt(intracell_slab51) <- 3600 * via51 * (zin51 - zef51)
    d/dt(tumor_slab51) <- 3600 * via51 * ((kgrow - kdeath) * tumor_slab51 - kkill * intracell_slab51 / (intracell_slab51 + ec50) * tumor_slab51 - kcrowd * tumor_slab51^2)
    zin52 <- vmax_cell * free_slab52 / (free_slab52 + kecell)
    zef52 <- vmax_cell * intracell_slab52 / (intracell_slab52 + kc_cell)
    upt52 <- via52 * tumor_slab52 * (zin52 - zef52) * 1e-12
    d/dt(free_slab52) <- 3600 * ((jf51 - jf52) / 5.550333333e-09 + (kunbind_alb * bound_slab52 - kbind_alb * free_slab52) - upt52 - via52 * gfree_tum * free_slab52)
    d/dt(bound_slab52) <- 3600 * ((jb51 - jb52) / 5.550333333e-09 - (kunbind_alb * bound_slab52 - kbind_alb * free_slab52) - via52 * gbound_tum * bound_slab52)
    d/dt(intracell_slab52) <- 3600 * via52 * (zin52 - zef52)
    d/dt(tumor_slab52) <- 3600 * via52 * ((kgrow - kdeath) * tumor_slab52 - kkill * intracell_slab52 / (intracell_slab52 + ec50) * tumor_slab52 - kcrowd * tumor_slab52^2)
    zin53 <- vmax_cell * free_slab53 / (free_slab53 + kecell)
    zef53 <- vmax_cell * intracell_slab53 / (intracell_slab53 + kc_cell)
    upt53 <- via53 * tumor_slab53 * (zin53 - zef53) * 1e-12
    d/dt(free_slab53) <- 3600 * ((jf52 - jf53) / 2.831291667e-09 + (kunbind_alb * bound_slab53 - kbind_alb * free_slab53) - upt53 - via53 * gfree_tum * free_slab53)
    d/dt(bound_slab53) <- 3600 * ((jb52 - jb53) / 2.831291667e-09 - (kunbind_alb * bound_slab53 - kbind_alb * free_slab53) - via53 * gbound_tum * bound_slab53)
    d/dt(intracell_slab53) <- 3600 * via53 * (zin53 - zef53)
    d/dt(tumor_slab53) <- 3600 * via53 * ((kgrow - kdeath) * tumor_slab53 - kkill * intracell_slab53 / (intracell_slab53 + ec50) * tumor_slab53 - kcrowd * tumor_slab53^2)
    zin54 <- vmax_cell * free_slab54 / (free_slab54 + kecell)
    zef54 <- vmax_cell * intracell_slab54 / (intracell_slab54 + kc_cell)
    upt54 <- via54 * tumor_slab54 * (zin54 - zef54) * 1e-12
    d/dt(free_slab54) <- 3600 * ((jf53 - jf54) / 2.869041667e-09 + (kunbind_alb * bound_slab54 - kbind_alb * free_slab54) - upt54 - via54 * gfree_tum * free_slab54)
    d/dt(bound_slab54) <- 3600 * ((jb53 - jb54) / 2.869041667e-09 - (kunbind_alb * bound_slab54 - kbind_alb * free_slab54) - via54 * gbound_tum * bound_slab54)
    d/dt(intracell_slab54) <- 3600 * via54 * (zin54 - zef54)
    d/dt(tumor_slab54) <- 3600 * via54 * ((kgrow - kdeath) * tumor_slab54 - kkill * intracell_slab54 / (intracell_slab54 + ec50) * tumor_slab54 - kcrowd * tumor_slab54^2)
    zin55 <- vmax_cell * free_slab55 / (free_slab55 + kecell)
    zef55 <- vmax_cell * intracell_slab55 / (intracell_slab55 + kc_cell)
    upt55 <- via55 * tumor_slab55 * (zin55 - zef55) * 1e-12
    d/dt(free_slab55) <- 3600 * ((jf54 - jf55) / 2.907041667e-09 + (kunbind_alb * bound_slab55 - kbind_alb * free_slab55) - upt55 - via55 * gfree_tum * free_slab55)
    d/dt(bound_slab55) <- 3600 * ((jb54 - jb55) / 2.907041667e-09 - (kunbind_alb * bound_slab55 - kbind_alb * free_slab55) - via55 * gbound_tum * bound_slab55)
    d/dt(intracell_slab55) <- 3600 * via55 * (zin55 - zef55)
    d/dt(tumor_slab55) <- 3600 * via55 * ((kgrow - kdeath) * tumor_slab55 - kkill * intracell_slab55 / (intracell_slab55 + ec50) * tumor_slab55 - kcrowd * tumor_slab55^2)
    zin56 <- vmax_cell * free_slab56 / (free_slab56 + kecell)
    zef56 <- vmax_cell * intracell_slab56 / (intracell_slab56 + kc_cell)
    upt56 <- via56 * tumor_slab56 * (zin56 - zef56) * 1e-12
    d/dt(free_slab56) <- 3600 * ((jf55 - jf56) / 2.945291667e-09 + (kunbind_alb * bound_slab56 - kbind_alb * free_slab56) - upt56 - via56 * gfree_tum * free_slab56)
    d/dt(bound_slab56) <- 3600 * ((jb55 - jb56) / 2.945291667e-09 - (kunbind_alb * bound_slab56 - kbind_alb * free_slab56) - via56 * gbound_tum * bound_slab56)
    d/dt(intracell_slab56) <- 3600 * via56 * (zin56 - zef56)
    d/dt(tumor_slab56) <- 3600 * via56 * ((kgrow - kdeath) * tumor_slab56 - kkill * intracell_slab56 / (intracell_slab56 + ec50) * tumor_slab56 - kcrowd * tumor_slab56^2)
    zin57 <- vmax_cell * free_slab57 / (free_slab57 + kecell)
    zef57 <- vmax_cell * intracell_slab57 / (intracell_slab57 + kc_cell)
    upt57 <- via57 * tumor_slab57 * (zin57 - zef57) * 1e-12
    d/dt(free_slab57) <- 3600 * ((jf56 - jf57) / 2.983791667e-09 + (kunbind_alb * bound_slab57 - kbind_alb * free_slab57) - upt57 - via57 * gfree_tum * free_slab57)
    d/dt(bound_slab57) <- 3600 * ((jb56 - jb57) / 2.983791667e-09 - (kunbind_alb * bound_slab57 - kbind_alb * free_slab57) - via57 * gbound_tum * bound_slab57)
    d/dt(intracell_slab57) <- 3600 * via57 * (zin57 - zef57)
    d/dt(tumor_slab57) <- 3600 * via57 * ((kgrow - kdeath) * tumor_slab57 - kkill * intracell_slab57 / (intracell_slab57 + ec50) * tumor_slab57 - kcrowd * tumor_slab57^2)
    zin58 <- vmax_cell * free_slab58 / (free_slab58 + kecell)
    zef58 <- vmax_cell * intracell_slab58 / (intracell_slab58 + kc_cell)
    upt58 <- via58 * tumor_slab58 * (zin58 - zef58) * 1e-12
    d/dt(free_slab58) <- 3600 * ((jf57 - jf58) / 3.022541667e-09 + (kunbind_alb * bound_slab58 - kbind_alb * free_slab58) - upt58 - via58 * gfree_tum * free_slab58)
    d/dt(bound_slab58) <- 3600 * ((jb57 - jb58) / 3.022541667e-09 - (kunbind_alb * bound_slab58 - kbind_alb * free_slab58) - via58 * gbound_tum * bound_slab58)
    d/dt(intracell_slab58) <- 3600 * via58 * (zin58 - zef58)
    d/dt(tumor_slab58) <- 3600 * via58 * ((kgrow - kdeath) * tumor_slab58 - kkill * intracell_slab58 / (intracell_slab58 + ec50) * tumor_slab58 - kcrowd * tumor_slab58^2)
    zin59 <- vmax_cell * free_slab59 / (free_slab59 + kecell)
    zef59 <- vmax_cell * intracell_slab59 / (intracell_slab59 + kc_cell)
    upt59 <- via59 * tumor_slab59 * (zin59 - zef59) * 1e-12
    d/dt(free_slab59) <- 3600 * ((jf58 - jf59) / 3.061541667e-09 + (kunbind_alb * bound_slab59 - kbind_alb * free_slab59) - upt59 - via59 * gfree_tum * free_slab59)
    d/dt(bound_slab59) <- 3600 * ((jb58 - jb59) / 3.061541667e-09 - (kunbind_alb * bound_slab59 - kbind_alb * free_slab59) - via59 * gbound_tum * bound_slab59)
    d/dt(intracell_slab59) <- 3600 * via59 * (zin59 - zef59)
    d/dt(tumor_slab59) <- 3600 * via59 * ((kgrow - kdeath) * tumor_slab59 - kkill * intracell_slab59 / (intracell_slab59 + ec50) * tumor_slab59 - kcrowd * tumor_slab59^2)
    zin60 <- vmax_cell * free_slab60 / (free_slab60 + kecell)
    zef60 <- vmax_cell * intracell_slab60 / (intracell_slab60 + kc_cell)
    upt60 <- via60 * tumor_slab60 * (zin60 - zef60) * 1e-12
    d/dt(free_slab60) <- 3600 * ((jf59 - jf60) / 3.100791667e-09 + (kunbind_alb * bound_slab60 - kbind_alb * free_slab60) - upt60 - via60 * gfree_tum * free_slab60)
    d/dt(bound_slab60) <- 3600 * ((jb59 - jb60) / 3.100791667e-09 - (kunbind_alb * bound_slab60 - kbind_alb * free_slab60) - via60 * gbound_tum * bound_slab60)
    d/dt(intracell_slab60) <- 3600 * via60 * (zin60 - zef60)
    d/dt(tumor_slab60) <- 3600 * via60 * ((kgrow - kdeath) * tumor_slab60 - kkill * intracell_slab60 / (intracell_slab60 + ec50) * tumor_slab60 - kcrowd * tumor_slab60^2)
    zin61 <- vmax_cell * free_slab61 / (free_slab61 + kecell)
    zef61 <- vmax_cell * intracell_slab61 / (intracell_slab61 + kc_cell)
    upt61 <- via61 * tumor_slab61 * (zin61 - zef61) * 1e-12
    d/dt(free_slab61) <- 3600 * ((jf60 - jf61) / 3.140291667e-09 + (kunbind_alb * bound_slab61 - kbind_alb * free_slab61) - upt61 - via61 * gfree_tum * free_slab61)
    d/dt(bound_slab61) <- 3600 * ((jb60 - jb61) / 3.140291667e-09 - (kunbind_alb * bound_slab61 - kbind_alb * free_slab61) - via61 * gbound_tum * bound_slab61)
    d/dt(intracell_slab61) <- 3600 * via61 * (zin61 - zef61)
    d/dt(tumor_slab61) <- 3600 * via61 * ((kgrow - kdeath) * tumor_slab61 - kkill * intracell_slab61 / (intracell_slab61 + ec50) * tumor_slab61 - kcrowd * tumor_slab61^2)
    zin62 <- vmax_cell * free_slab62 / (free_slab62 + kecell)
    zef62 <- vmax_cell * intracell_slab62 / (intracell_slab62 + kc_cell)
    upt62 <- via62 * tumor_slab62 * (zin62 - zef62) * 1e-12
    d/dt(free_slab62) <- 3600 * ((jf61 - jf62) / 3.180041667e-09 + (kunbind_alb * bound_slab62 - kbind_alb * free_slab62) - upt62 - via62 * gfree_tum * free_slab62)
    d/dt(bound_slab62) <- 3600 * ((jb61 - jb62) / 3.180041667e-09 - (kunbind_alb * bound_slab62 - kbind_alb * free_slab62) - via62 * gbound_tum * bound_slab62)
    d/dt(intracell_slab62) <- 3600 * via62 * (zin62 - zef62)
    d/dt(tumor_slab62) <- 3600 * via62 * ((kgrow - kdeath) * tumor_slab62 - kkill * intracell_slab62 / (intracell_slab62 + ec50) * tumor_slab62 - kcrowd * tumor_slab62^2)
    zin63 <- vmax_cell * free_slab63 / (free_slab63 + kecell)
    zef63 <- vmax_cell * intracell_slab63 / (intracell_slab63 + kc_cell)
    upt63 <- via63 * tumor_slab63 * (zin63 - zef63) * 1e-12
    d/dt(free_slab63) <- 3600 * ((jf62 - jf63) / 3.220041667e-09 + (kunbind_alb * bound_slab63 - kbind_alb * free_slab63) - upt63 - via63 * gfree_tum * free_slab63)
    d/dt(bound_slab63) <- 3600 * ((jb62 - jb63) / 3.220041667e-09 - (kunbind_alb * bound_slab63 - kbind_alb * free_slab63) - via63 * gbound_tum * bound_slab63)
    d/dt(intracell_slab63) <- 3600 * via63 * (zin63 - zef63)
    d/dt(tumor_slab63) <- 3600 * via63 * ((kgrow - kdeath) * tumor_slab63 - kkill * intracell_slab63 / (intracell_slab63 + ec50) * tumor_slab63 - kcrowd * tumor_slab63^2)
    zin64 <- vmax_cell * free_slab64 / (free_slab64 + kecell)
    zef64 <- vmax_cell * intracell_slab64 / (intracell_slab64 + kc_cell)
    upt64 <- via64 * tumor_slab64 * (zin64 - zef64) * 1e-12
    d/dt(free_slab64) <- 3600 * ((jf63 - jf64) / 3.260291667e-09 + (kunbind_alb * bound_slab64 - kbind_alb * free_slab64) - upt64 - via64 * gfree_tum * free_slab64)
    d/dt(bound_slab64) <- 3600 * ((jb63 - jb64) / 3.260291667e-09 - (kunbind_alb * bound_slab64 - kbind_alb * free_slab64) - via64 * gbound_tum * bound_slab64)
    d/dt(intracell_slab64) <- 3600 * via64 * (zin64 - zef64)
    d/dt(tumor_slab64) <- 3600 * via64 * ((kgrow - kdeath) * tumor_slab64 - kkill * intracell_slab64 / (intracell_slab64 + ec50) * tumor_slab64 - kcrowd * tumor_slab64^2)
    zin65 <- vmax_cell * free_slab65 / (free_slab65 + kecell)
    zef65 <- vmax_cell * intracell_slab65 / (intracell_slab65 + kc_cell)
    upt65 <- via65 * tumor_slab65 * (zin65 - zef65) * 1e-12
    d/dt(free_slab65) <- 3600 * ((jf64 - jf65) / 3.300791667e-09 + (kunbind_alb * bound_slab65 - kbind_alb * free_slab65) - upt65 - via65 * gfree_tum * free_slab65)
    d/dt(bound_slab65) <- 3600 * ((jb64 - jb65) / 3.300791667e-09 - (kunbind_alb * bound_slab65 - kbind_alb * free_slab65) - via65 * gbound_tum * bound_slab65)
    d/dt(intracell_slab65) <- 3600 * via65 * (zin65 - zef65)
    d/dt(tumor_slab65) <- 3600 * via65 * ((kgrow - kdeath) * tumor_slab65 - kkill * intracell_slab65 / (intracell_slab65 + ec50) * tumor_slab65 - kcrowd * tumor_slab65^2)
    zin66 <- vmax_cell * free_slab66 / (free_slab66 + kecell)
    zef66 <- vmax_cell * intracell_slab66 / (intracell_slab66 + kc_cell)
    upt66 <- via66 * tumor_slab66 * (zin66 - zef66) * 1e-12
    d/dt(free_slab66) <- 3600 * ((jf65 - jf66) / 3.341541667e-09 + (kunbind_alb * bound_slab66 - kbind_alb * free_slab66) - upt66 - via66 * gfree_tum * free_slab66)
    d/dt(bound_slab66) <- 3600 * ((jb65 - jb66) / 3.341541667e-09 - (kunbind_alb * bound_slab66 - kbind_alb * free_slab66) - via66 * gbound_tum * bound_slab66)
    d/dt(intracell_slab66) <- 3600 * via66 * (zin66 - zef66)
    d/dt(tumor_slab66) <- 3600 * via66 * ((kgrow - kdeath) * tumor_slab66 - kkill * intracell_slab66 / (intracell_slab66 + ec50) * tumor_slab66 - kcrowd * tumor_slab66^2)
    zin67 <- vmax_cell * free_slab67 / (free_slab67 + kecell)
    zef67 <- vmax_cell * intracell_slab67 / (intracell_slab67 + kc_cell)
    upt67 <- via67 * tumor_slab67 * (zin67 - zef67) * 1e-12
    d/dt(free_slab67) <- 3600 * ((jf66 - jf67) / 3.382541667e-09 + (kunbind_alb * bound_slab67 - kbind_alb * free_slab67) - upt67 - via67 * gfree_tum * free_slab67)
    d/dt(bound_slab67) <- 3600 * ((jb66 - jb67) / 3.382541667e-09 - (kunbind_alb * bound_slab67 - kbind_alb * free_slab67) - via67 * gbound_tum * bound_slab67)
    d/dt(intracell_slab67) <- 3600 * via67 * (zin67 - zef67)
    d/dt(tumor_slab67) <- 3600 * via67 * ((kgrow - kdeath) * tumor_slab67 - kkill * intracell_slab67 / (intracell_slab67 + ec50) * tumor_slab67 - kcrowd * tumor_slab67^2)
    zin68 <- vmax_cell * free_slab68 / (free_slab68 + kecell)
    zef68 <- vmax_cell * intracell_slab68 / (intracell_slab68 + kc_cell)
    upt68 <- via68 * tumor_slab68 * (zin68 - zef68) * 1e-12
    d/dt(free_slab68) <- 3600 * ((jf67 - jf68) / 3.423791667e-09 + (kunbind_alb * bound_slab68 - kbind_alb * free_slab68) - upt68 - via68 * gfree_tum * free_slab68)
    d/dt(bound_slab68) <- 3600 * ((jb67 - jb68) / 3.423791667e-09 - (kunbind_alb * bound_slab68 - kbind_alb * free_slab68) - via68 * gbound_tum * bound_slab68)
    d/dt(intracell_slab68) <- 3600 * via68 * (zin68 - zef68)
    d/dt(tumor_slab68) <- 3600 * via68 * ((kgrow - kdeath) * tumor_slab68 - kkill * intracell_slab68 / (intracell_slab68 + ec50) * tumor_slab68 - kcrowd * tumor_slab68^2)
    zin69 <- vmax_cell * free_slab69 / (free_slab69 + kecell)
    zef69 <- vmax_cell * intracell_slab69 / (intracell_slab69 + kc_cell)
    upt69 <- via69 * tumor_slab69 * (zin69 - zef69) * 1e-12
    d/dt(free_slab69) <- 3600 * ((jf68 - jf69) / 3.465291667e-09 + (kunbind_alb * bound_slab69 - kbind_alb * free_slab69) - upt69 - via69 * gfree_tum * free_slab69)
    d/dt(bound_slab69) <- 3600 * ((jb68 - jb69) / 3.465291667e-09 - (kunbind_alb * bound_slab69 - kbind_alb * free_slab69) - via69 * gbound_tum * bound_slab69)
    d/dt(intracell_slab69) <- 3600 * via69 * (zin69 - zef69)
    d/dt(tumor_slab69) <- 3600 * via69 * ((kgrow - kdeath) * tumor_slab69 - kkill * intracell_slab69 / (intracell_slab69 + ec50) * tumor_slab69 - kcrowd * tumor_slab69^2)
    zin70 <- vmax_cell * free_slab70 / (free_slab70 + kecell)
    zef70 <- vmax_cell * intracell_slab70 / (intracell_slab70 + kc_cell)
    upt70 <- via70 * tumor_slab70 * (zin70 - zef70) * 1e-12
    d/dt(free_slab70) <- 3600 * ((jf69 - jf70) / 3.507041667e-09 + (kunbind_alb * bound_slab70 - kbind_alb * free_slab70) - upt70 - via70 * gfree_tum * free_slab70)
    d/dt(bound_slab70) <- 3600 * ((jb69 - jb70) / 3.507041667e-09 - (kunbind_alb * bound_slab70 - kbind_alb * free_slab70) - via70 * gbound_tum * bound_slab70)
    d/dt(intracell_slab70) <- 3600 * via70 * (zin70 - zef70)
    d/dt(tumor_slab70) <- 3600 * via70 * ((kgrow - kdeath) * tumor_slab70 - kkill * intracell_slab70 / (intracell_slab70 + ec50) * tumor_slab70 - kcrowd * tumor_slab70^2)
    zin71 <- vmax_cell * free_slab71 / (free_slab71 + kecell)
    zef71 <- vmax_cell * intracell_slab71 / (intracell_slab71 + kc_cell)
    upt71 <- via71 * tumor_slab71 * (zin71 - zef71) * 1e-12
    d/dt(free_slab71) <- 3600 * ((jf70 - jf71) / 3.549041667e-09 + (kunbind_alb * bound_slab71 - kbind_alb * free_slab71) - upt71 - via71 * gfree_tum * free_slab71)
    d/dt(bound_slab71) <- 3600 * ((jb70 - jb71) / 3.549041667e-09 - (kunbind_alb * bound_slab71 - kbind_alb * free_slab71) - via71 * gbound_tum * bound_slab71)
    d/dt(intracell_slab71) <- 3600 * via71 * (zin71 - zef71)
    d/dt(tumor_slab71) <- 3600 * via71 * ((kgrow - kdeath) * tumor_slab71 - kkill * intracell_slab71 / (intracell_slab71 + ec50) * tumor_slab71 - kcrowd * tumor_slab71^2)
    zin72 <- vmax_cell * free_slab72 / (free_slab72 + kecell)
    zef72 <- vmax_cell * intracell_slab72 / (intracell_slab72 + kc_cell)
    upt72 <- via72 * tumor_slab72 * (zin72 - zef72) * 1e-12
    d/dt(free_slab72) <- 3600 * ((jf71 - jf72) / 3.591291667e-09 + (kunbind_alb * bound_slab72 - kbind_alb * free_slab72) - upt72 - via72 * gfree_tum * free_slab72)
    d/dt(bound_slab72) <- 3600 * ((jb71 - jb72) / 3.591291667e-09 - (kunbind_alb * bound_slab72 - kbind_alb * free_slab72) - via72 * gbound_tum * bound_slab72)
    d/dt(intracell_slab72) <- 3600 * via72 * (zin72 - zef72)
    d/dt(tumor_slab72) <- 3600 * via72 * ((kgrow - kdeath) * tumor_slab72 - kkill * intracell_slab72 / (intracell_slab72 + ec50) * tumor_slab72 - kcrowd * tumor_slab72^2)
    zin73 <- vmax_cell * free_slab73 / (free_slab73 + kecell)
    zef73 <- vmax_cell * intracell_slab73 / (intracell_slab73 + kc_cell)
    upt73 <- via73 * tumor_slab73 * (zin73 - zef73) * 1e-12
    d/dt(free_slab73) <- 3600 * ((jf72 - jf73) / 3.633791667e-09 + (kunbind_alb * bound_slab73 - kbind_alb * free_slab73) - upt73 - via73 * gfree_tum * free_slab73)
    d/dt(bound_slab73) <- 3600 * ((jb72 - jb73) / 3.633791667e-09 - (kunbind_alb * bound_slab73 - kbind_alb * free_slab73) - via73 * gbound_tum * bound_slab73)
    d/dt(intracell_slab73) <- 3600 * via73 * (zin73 - zef73)
    d/dt(tumor_slab73) <- 3600 * via73 * ((kgrow - kdeath) * tumor_slab73 - kkill * intracell_slab73 / (intracell_slab73 + ec50) * tumor_slab73 - kcrowd * tumor_slab73^2)
    zin74 <- vmax_cell * free_slab74 / (free_slab74 + kecell)
    zef74 <- vmax_cell * intracell_slab74 / (intracell_slab74 + kc_cell)
    upt74 <- via74 * tumor_slab74 * (zin74 - zef74) * 1e-12
    d/dt(free_slab74) <- 3600 * ((jf73 - jf74) / 3.676541667e-09 + (kunbind_alb * bound_slab74 - kbind_alb * free_slab74) - upt74 - via74 * gfree_tum * free_slab74)
    d/dt(bound_slab74) <- 3600 * ((jb73 - jb74) / 3.676541667e-09 - (kunbind_alb * bound_slab74 - kbind_alb * free_slab74) - via74 * gbound_tum * bound_slab74)
    d/dt(intracell_slab74) <- 3600 * via74 * (zin74 - zef74)
    d/dt(tumor_slab74) <- 3600 * via74 * ((kgrow - kdeath) * tumor_slab74 - kkill * intracell_slab74 / (intracell_slab74 + ec50) * tumor_slab74 - kcrowd * tumor_slab74^2)
    zin75 <- vmax_cell * free_slab75 / (free_slab75 + kecell)
    zef75 <- vmax_cell * intracell_slab75 / (intracell_slab75 + kc_cell)
    upt75 <- via75 * tumor_slab75 * (zin75 - zef75) * 1e-12
    d/dt(free_slab75) <- 3600 * ((jf74 - jf75) / 3.719541667e-09 + (kunbind_alb * bound_slab75 - kbind_alb * free_slab75) - upt75 - via75 * gfree_tum * free_slab75)
    d/dt(bound_slab75) <- 3600 * ((jb74 - jb75) / 3.719541667e-09 - (kunbind_alb * bound_slab75 - kbind_alb * free_slab75) - via75 * gbound_tum * bound_slab75)
    d/dt(intracell_slab75) <- 3600 * via75 * (zin75 - zef75)
    d/dt(tumor_slab75) <- 3600 * via75 * ((kgrow - kdeath) * tumor_slab75 - kkill * intracell_slab75 / (intracell_slab75 + ec50) * tumor_slab75 - kcrowd * tumor_slab75^2)
    zin76 <- vmax_cell * free_slab76 / (free_slab76 + kecell)
    zef76 <- vmax_cell * intracell_slab76 / (intracell_slab76 + kc_cell)
    upt76 <- via76 * tumor_slab76 * (zin76 - zef76) * 1e-12
    d/dt(free_slab76) <- 3600 * ((jf75 - jf76) / 3.762791667e-09 + (kunbind_alb * bound_slab76 - kbind_alb * free_slab76) - upt76 - via76 * gfree_tum * free_slab76)
    d/dt(bound_slab76) <- 3600 * ((jb75 - jb76) / 3.762791667e-09 - (kunbind_alb * bound_slab76 - kbind_alb * free_slab76) - via76 * gbound_tum * bound_slab76)
    d/dt(intracell_slab76) <- 3600 * via76 * (zin76 - zef76)
    d/dt(tumor_slab76) <- 3600 * via76 * ((kgrow - kdeath) * tumor_slab76 - kkill * intracell_slab76 / (intracell_slab76 + ec50) * tumor_slab76 - kcrowd * tumor_slab76^2)
    zin77 <- vmax_cell * free_slab77 / (free_slab77 + kecell)
    zef77 <- vmax_cell * intracell_slab77 / (intracell_slab77 + kc_cell)
    upt77 <- via77 * tumor_slab77 * (zin77 - zef77) * 1e-12
    d/dt(free_slab77) <- 3600 * ((jf76 - jf77) / 3.806291667e-09 + (kunbind_alb * bound_slab77 - kbind_alb * free_slab77) - upt77 - via77 * gfree_tum * free_slab77)
    d/dt(bound_slab77) <- 3600 * ((jb76 - jb77) / 3.806291667e-09 - (kunbind_alb * bound_slab77 - kbind_alb * free_slab77) - via77 * gbound_tum * bound_slab77)
    d/dt(intracell_slab77) <- 3600 * via77 * (zin77 - zef77)
    d/dt(tumor_slab77) <- 3600 * via77 * ((kgrow - kdeath) * tumor_slab77 - kkill * intracell_slab77 / (intracell_slab77 + ec50) * tumor_slab77 - kcrowd * tumor_slab77^2)
    zin78 <- vmax_cell * free_slab78 / (free_slab78 + kecell)
    zef78 <- vmax_cell * intracell_slab78 / (intracell_slab78 + kc_cell)
    upt78 <- via78 * tumor_slab78 * (zin78 - zef78) * 1e-12
    d/dt(free_slab78) <- 3600 * ((jf77 - jf78) / 3.850041667e-09 + (kunbind_alb * bound_slab78 - kbind_alb * free_slab78) - upt78 - via78 * gfree_tum * free_slab78)
    d/dt(bound_slab78) <- 3600 * ((jb77 - jb78) / 3.850041667e-09 - (kunbind_alb * bound_slab78 - kbind_alb * free_slab78) - via78 * gbound_tum * bound_slab78)
    d/dt(intracell_slab78) <- 3600 * via78 * (zin78 - zef78)
    d/dt(tumor_slab78) <- 3600 * via78 * ((kgrow - kdeath) * tumor_slab78 - kkill * intracell_slab78 / (intracell_slab78 + ec50) * tumor_slab78 - kcrowd * tumor_slab78^2)
    zin79 <- vmax_cell * free_slab79 / (free_slab79 + kecell)
    zef79 <- vmax_cell * intracell_slab79 / (intracell_slab79 + kc_cell)
    upt79 <- via79 * tumor_slab79 * (zin79 - zef79) * 1e-12
    d/dt(free_slab79) <- 3600 * ((jf78 - jf79) / 3.894041667e-09 + (kunbind_alb * bound_slab79 - kbind_alb * free_slab79) - upt79 - via79 * gfree_tum * free_slab79)
    d/dt(bound_slab79) <- 3600 * ((jb78 - jb79) / 3.894041667e-09 - (kunbind_alb * bound_slab79 - kbind_alb * free_slab79) - via79 * gbound_tum * bound_slab79)
    d/dt(intracell_slab79) <- 3600 * via79 * (zin79 - zef79)
    d/dt(tumor_slab79) <- 3600 * via79 * ((kgrow - kdeath) * tumor_slab79 - kkill * intracell_slab79 / (intracell_slab79 + ec50) * tumor_slab79 - kcrowd * tumor_slab79^2)
    zin80 <- vmax_cell * free_slab80 / (free_slab80 + kecell)
    zef80 <- vmax_cell * intracell_slab80 / (intracell_slab80 + kc_cell)
    upt80 <- via80 * tumor_slab80 * (zin80 - zef80) * 1e-12
    d/dt(free_slab80) <- 3600 * ((jf79 - jf80) / 3.938291667e-09 + (kunbind_alb * bound_slab80 - kbind_alb * free_slab80) - upt80 - via80 * gfree_tum * free_slab80)
    d/dt(bound_slab80) <- 3600 * ((jb79 - jb80) / 3.938291667e-09 - (kunbind_alb * bound_slab80 - kbind_alb * free_slab80) - via80 * gbound_tum * bound_slab80)
    d/dt(intracell_slab80) <- 3600 * via80 * (zin80 - zef80)
    d/dt(tumor_slab80) <- 3600 * via80 * ((kgrow - kdeath) * tumor_slab80 - kkill * intracell_slab80 / (intracell_slab80 + ec50) * tumor_slab80 - kcrowd * tumor_slab80^2)
    zin81 <- vmax_cell * free_slab81 / (free_slab81 + kecell)
    zef81 <- vmax_cell * intracell_slab81 / (intracell_slab81 + kc_cell)
    upt81 <- via81 * tumor_slab81 * (zin81 - zef81) * 1e-12
    d/dt(free_slab81) <- 3600 * ((jf80 - jf81) / 3.982791667e-09 + (kunbind_alb * bound_slab81 - kbind_alb * free_slab81) - upt81 - via81 * gfree_tum * free_slab81)
    d/dt(bound_slab81) <- 3600 * ((jb80 - jb81) / 3.982791667e-09 - (kunbind_alb * bound_slab81 - kbind_alb * free_slab81) - via81 * gbound_tum * bound_slab81)
    d/dt(intracell_slab81) <- 3600 * via81 * (zin81 - zef81)
    d/dt(tumor_slab81) <- 3600 * via81 * ((kgrow - kdeath) * tumor_slab81 - kkill * intracell_slab81 / (intracell_slab81 + ec50) * tumor_slab81 - kcrowd * tumor_slab81^2)
    zin82 <- vmax_cell * free_slab82 / (free_slab82 + kecell)
    zef82 <- vmax_cell * intracell_slab82 / (intracell_slab82 + kc_cell)
    upt82 <- via82 * tumor_slab82 * (zin82 - zef82) * 1e-12
    d/dt(free_slab82) <- 3600 * ((jf81 - jf82) / 4.027541667e-09 + (kunbind_alb * bound_slab82 - kbind_alb * free_slab82) - upt82 - via82 * gfree_tum * free_slab82)
    d/dt(bound_slab82) <- 3600 * ((jb81 - jb82) / 4.027541667e-09 - (kunbind_alb * bound_slab82 - kbind_alb * free_slab82) - via82 * gbound_tum * bound_slab82)
    d/dt(intracell_slab82) <- 3600 * via82 * (zin82 - zef82)
    d/dt(tumor_slab82) <- 3600 * via82 * ((kgrow - kdeath) * tumor_slab82 - kkill * intracell_slab82 / (intracell_slab82 + ec50) * tumor_slab82 - kcrowd * tumor_slab82^2)
    zin83 <- vmax_cell * free_slab83 / (free_slab83 + kecell)
    zef83 <- vmax_cell * intracell_slab83 / (intracell_slab83 + kc_cell)
    upt83 <- via83 * tumor_slab83 * (zin83 - zef83) * 1e-12
    d/dt(free_slab83) <- 3600 * ((jf82 - jf83) / 4.072541667e-09 + (kunbind_alb * bound_slab83 - kbind_alb * free_slab83) - upt83 - via83 * gfree_tum * free_slab83)
    d/dt(bound_slab83) <- 3600 * ((jb82 - jb83) / 4.072541667e-09 - (kunbind_alb * bound_slab83 - kbind_alb * free_slab83) - via83 * gbound_tum * bound_slab83)
    d/dt(intracell_slab83) <- 3600 * via83 * (zin83 - zef83)
    d/dt(tumor_slab83) <- 3600 * via83 * ((kgrow - kdeath) * tumor_slab83 - kkill * intracell_slab83 / (intracell_slab83 + ec50) * tumor_slab83 - kcrowd * tumor_slab83^2)
    zin84 <- vmax_cell * free_slab84 / (free_slab84 + kecell)
    zef84 <- vmax_cell * intracell_slab84 / (intracell_slab84 + kc_cell)
    upt84 <- via84 * tumor_slab84 * (zin84 - zef84) * 1e-12
    d/dt(free_slab84) <- 3600 * ((jf83 - jf84) / 4.117791667e-09 + (kunbind_alb * bound_slab84 - kbind_alb * free_slab84) - upt84 - via84 * gfree_tum * free_slab84)
    d/dt(bound_slab84) <- 3600 * ((jb83 - jb84) / 4.117791667e-09 - (kunbind_alb * bound_slab84 - kbind_alb * free_slab84) - via84 * gbound_tum * bound_slab84)
    d/dt(intracell_slab84) <- 3600 * via84 * (zin84 - zef84)
    d/dt(tumor_slab84) <- 3600 * via84 * ((kgrow - kdeath) * tumor_slab84 - kkill * intracell_slab84 / (intracell_slab84 + ec50) * tumor_slab84 - kcrowd * tumor_slab84^2)
    zin85 <- vmax_cell * free_slab85 / (free_slab85 + kecell)
    zef85 <- vmax_cell * intracell_slab85 / (intracell_slab85 + kc_cell)
    upt85 <- via85 * tumor_slab85 * (zin85 - zef85) * 1e-12
    d/dt(free_slab85) <- 3600 * ((jf84 - jf85) / 4.163291667e-09 + (kunbind_alb * bound_slab85 - kbind_alb * free_slab85) - upt85 - via85 * gfree_tum * free_slab85)
    d/dt(bound_slab85) <- 3600 * ((jb84 - jb85) / 4.163291667e-09 - (kunbind_alb * bound_slab85 - kbind_alb * free_slab85) - via85 * gbound_tum * bound_slab85)
    d/dt(intracell_slab85) <- 3600 * via85 * (zin85 - zef85)
    d/dt(tumor_slab85) <- 3600 * via85 * ((kgrow - kdeath) * tumor_slab85 - kkill * intracell_slab85 / (intracell_slab85 + ec50) * tumor_slab85 - kcrowd * tumor_slab85^2)
    zin86 <- vmax_cell * free_slab86 / (free_slab86 + kecell)
    zef86 <- vmax_cell * intracell_slab86 / (intracell_slab86 + kc_cell)
    upt86 <- via86 * tumor_slab86 * (zin86 - zef86) * 1e-12
    d/dt(free_slab86) <- 3600 * ((jf85 - jf86) / 4.209041667e-09 + (kunbind_alb * bound_slab86 - kbind_alb * free_slab86) - upt86 - via86 * gfree_tum * free_slab86)
    d/dt(bound_slab86) <- 3600 * ((jb85 - jb86) / 4.209041667e-09 - (kunbind_alb * bound_slab86 - kbind_alb * free_slab86) - via86 * gbound_tum * bound_slab86)
    d/dt(intracell_slab86) <- 3600 * via86 * (zin86 - zef86)
    d/dt(tumor_slab86) <- 3600 * via86 * ((kgrow - kdeath) * tumor_slab86 - kkill * intracell_slab86 / (intracell_slab86 + ec50) * tumor_slab86 - kcrowd * tumor_slab86^2)
    zin87 <- vmax_cell * free_slab87 / (free_slab87 + kecell)
    zef87 <- vmax_cell * intracell_slab87 / (intracell_slab87 + kc_cell)
    upt87 <- via87 * tumor_slab87 * (zin87 - zef87) * 1e-12
    d/dt(free_slab87) <- 3600 * ((jf86 - jf87) / 4.255041667e-09 + (kunbind_alb * bound_slab87 - kbind_alb * free_slab87) - upt87 - via87 * gfree_tum * free_slab87)
    d/dt(bound_slab87) <- 3600 * ((jb86 - jb87) / 4.255041667e-09 - (kunbind_alb * bound_slab87 - kbind_alb * free_slab87) - via87 * gbound_tum * bound_slab87)
    d/dt(intracell_slab87) <- 3600 * via87 * (zin87 - zef87)
    d/dt(tumor_slab87) <- 3600 * via87 * ((kgrow - kdeath) * tumor_slab87 - kkill * intracell_slab87 / (intracell_slab87 + ec50) * tumor_slab87 - kcrowd * tumor_slab87^2)
    zin88 <- vmax_cell * free_slab88 / (free_slab88 + kecell)
    zef88 <- vmax_cell * intracell_slab88 / (intracell_slab88 + kc_cell)
    upt88 <- via88 * tumor_slab88 * (zin88 - zef88) * 1e-12
    d/dt(free_slab88) <- 3600 * ((jf87 - jf88) / 4.301291667e-09 + (kunbind_alb * bound_slab88 - kbind_alb * free_slab88) - upt88 - via88 * gfree_tum * free_slab88)
    d/dt(bound_slab88) <- 3600 * ((jb87 - jb88) / 4.301291667e-09 - (kunbind_alb * bound_slab88 - kbind_alb * free_slab88) - via88 * gbound_tum * bound_slab88)
    d/dt(intracell_slab88) <- 3600 * via88 * (zin88 - zef88)
    d/dt(tumor_slab88) <- 3600 * via88 * ((kgrow - kdeath) * tumor_slab88 - kkill * intracell_slab88 / (intracell_slab88 + ec50) * tumor_slab88 - kcrowd * tumor_slab88^2)
    zin89 <- vmax_cell * free_slab89 / (free_slab89 + kecell)
    zef89 <- vmax_cell * intracell_slab89 / (intracell_slab89 + kc_cell)
    upt89 <- via89 * tumor_slab89 * (zin89 - zef89) * 1e-12
    d/dt(free_slab89) <- 3600 * ((jf88 - jf89) / 4.347791667e-09 + (kunbind_alb * bound_slab89 - kbind_alb * free_slab89) - upt89 - via89 * gfree_tum * free_slab89)
    d/dt(bound_slab89) <- 3600 * ((jb88 - jb89) / 4.347791667e-09 - (kunbind_alb * bound_slab89 - kbind_alb * free_slab89) - via89 * gbound_tum * bound_slab89)
    d/dt(intracell_slab89) <- 3600 * via89 * (zin89 - zef89)
    d/dt(tumor_slab89) <- 3600 * via89 * ((kgrow - kdeath) * tumor_slab89 - kkill * intracell_slab89 / (intracell_slab89 + ec50) * tumor_slab89 - kcrowd * tumor_slab89^2)
    zin90 <- vmax_cell * free_slab90 / (free_slab90 + kecell)
    zef90 <- vmax_cell * intracell_slab90 / (intracell_slab90 + kc_cell)
    upt90 <- via90 * tumor_slab90 * (zin90 - zef90) * 1e-12
    d/dt(free_slab90) <- 3600 * ((jf89 - jf90) / 4.394541667e-09 + (kunbind_alb * bound_slab90 - kbind_alb * free_slab90) - upt90 - via90 * gfree_tum * free_slab90)
    d/dt(bound_slab90) <- 3600 * ((jb89 - jb90) / 4.394541667e-09 - (kunbind_alb * bound_slab90 - kbind_alb * free_slab90) - via90 * gbound_tum * bound_slab90)
    d/dt(intracell_slab90) <- 3600 * via90 * (zin90 - zef90)
    d/dt(tumor_slab90) <- 3600 * via90 * ((kgrow - kdeath) * tumor_slab90 - kkill * intracell_slab90 / (intracell_slab90 + ec50) * tumor_slab90 - kcrowd * tumor_slab90^2)
    zin91 <- vmax_cell * free_slab91 / (free_slab91 + kecell)
    zef91 <- vmax_cell * intracell_slab91 / (intracell_slab91 + kc_cell)
    upt91 <- via91 * tumor_slab91 * (zin91 - zef91) * 1e-12
    d/dt(free_slab91) <- 3600 * ((jf90 - jf91) / 4.441541667e-09 + (kunbind_alb * bound_slab91 - kbind_alb * free_slab91) - upt91 - via91 * gfree_tum * free_slab91)
    d/dt(bound_slab91) <- 3600 * ((jb90 - jb91) / 4.441541667e-09 - (kunbind_alb * bound_slab91 - kbind_alb * free_slab91) - via91 * gbound_tum * bound_slab91)
    d/dt(intracell_slab91) <- 3600 * via91 * (zin91 - zef91)
    d/dt(tumor_slab91) <- 3600 * via91 * ((kgrow - kdeath) * tumor_slab91 - kkill * intracell_slab91 / (intracell_slab91 + ec50) * tumor_slab91 - kcrowd * tumor_slab91^2)
    zin92 <- vmax_cell * free_slab92 / (free_slab92 + kecell)
    zef92 <- vmax_cell * intracell_slab92 / (intracell_slab92 + kc_cell)
    upt92 <- via92 * tumor_slab92 * (zin92 - zef92) * 1e-12
    d/dt(free_slab92) <- 3600 * ((jf91 - jf92) / 4.488791667e-09 + (kunbind_alb * bound_slab92 - kbind_alb * free_slab92) - upt92 - via92 * gfree_tum * free_slab92)
    d/dt(bound_slab92) <- 3600 * ((jb91 - jb92) / 4.488791667e-09 - (kunbind_alb * bound_slab92 - kbind_alb * free_slab92) - via92 * gbound_tum * bound_slab92)
    d/dt(intracell_slab92) <- 3600 * via92 * (zin92 - zef92)
    d/dt(tumor_slab92) <- 3600 * via92 * ((kgrow - kdeath) * tumor_slab92 - kkill * intracell_slab92 / (intracell_slab92 + ec50) * tumor_slab92 - kcrowd * tumor_slab92^2)
    zin93 <- vmax_cell * free_slab93 / (free_slab93 + kecell)
    zef93 <- vmax_cell * intracell_slab93 / (intracell_slab93 + kc_cell)
    upt93 <- via93 * tumor_slab93 * (zin93 - zef93) * 1e-12
    d/dt(free_slab93) <- 3600 * ((jf92 - jf93) / 4.536291667e-09 + (kunbind_alb * bound_slab93 - kbind_alb * free_slab93) - upt93 - via93 * gfree_tum * free_slab93)
    d/dt(bound_slab93) <- 3600 * ((jb92 - jb93) / 4.536291667e-09 - (kunbind_alb * bound_slab93 - kbind_alb * free_slab93) - via93 * gbound_tum * bound_slab93)
    d/dt(intracell_slab93) <- 3600 * via93 * (zin93 - zef93)
    d/dt(tumor_slab93) <- 3600 * via93 * ((kgrow - kdeath) * tumor_slab93 - kkill * intracell_slab93 / (intracell_slab93 + ec50) * tumor_slab93 - kcrowd * tumor_slab93^2)
    zin94 <- vmax_cell * free_slab94 / (free_slab94 + kecell)
    zef94 <- vmax_cell * intracell_slab94 / (intracell_slab94 + kc_cell)
    upt94 <- via94 * tumor_slab94 * (zin94 - zef94) * 1e-12
    d/dt(free_slab94) <- 3600 * ((jf93 - jf94) / 4.584041667e-09 + (kunbind_alb * bound_slab94 - kbind_alb * free_slab94) - upt94 - via94 * gfree_tum * free_slab94)
    d/dt(bound_slab94) <- 3600 * ((jb93 - jb94) / 4.584041667e-09 - (kunbind_alb * bound_slab94 - kbind_alb * free_slab94) - via94 * gbound_tum * bound_slab94)
    d/dt(intracell_slab94) <- 3600 * via94 * (zin94 - zef94)
    d/dt(tumor_slab94) <- 3600 * via94 * ((kgrow - kdeath) * tumor_slab94 - kkill * intracell_slab94 / (intracell_slab94 + ec50) * tumor_slab94 - kcrowd * tumor_slab94^2)
    zin95 <- vmax_cell * free_slab95 / (free_slab95 + kecell)
    zef95 <- vmax_cell * intracell_slab95 / (intracell_slab95 + kc_cell)
    upt95 <- via95 * tumor_slab95 * (zin95 - zef95) * 1e-12
    d/dt(free_slab95) <- 3600 * ((jf94 - jf95) / 4.632041667e-09 + (kunbind_alb * bound_slab95 - kbind_alb * free_slab95) - upt95 - via95 * gfree_tum * free_slab95)
    d/dt(bound_slab95) <- 3600 * ((jb94 - jb95) / 4.632041667e-09 - (kunbind_alb * bound_slab95 - kbind_alb * free_slab95) - via95 * gbound_tum * bound_slab95)
    d/dt(intracell_slab95) <- 3600 * via95 * (zin95 - zef95)
    d/dt(tumor_slab95) <- 3600 * via95 * ((kgrow - kdeath) * tumor_slab95 - kkill * intracell_slab95 / (intracell_slab95 + ec50) * tumor_slab95 - kcrowd * tumor_slab95^2)
    zin96 <- vmax_cell * free_slab96 / (free_slab96 + kecell)
    zef96 <- vmax_cell * intracell_slab96 / (intracell_slab96 + kc_cell)
    upt96 <- via96 * tumor_slab96 * (zin96 - zef96) * 1e-12
    d/dt(free_slab96) <- 3600 * ((jf95 - jf96) / 4.680291667e-09 + (kunbind_alb * bound_slab96 - kbind_alb * free_slab96) - upt96 - via96 * gfree_tum * free_slab96)
    d/dt(bound_slab96) <- 3600 * ((jb95 - jb96) / 4.680291667e-09 - (kunbind_alb * bound_slab96 - kbind_alb * free_slab96) - via96 * gbound_tum * bound_slab96)
    d/dt(intracell_slab96) <- 3600 * via96 * (zin96 - zef96)
    d/dt(tumor_slab96) <- 3600 * via96 * ((kgrow - kdeath) * tumor_slab96 - kkill * intracell_slab96 / (intracell_slab96 + ec50) * tumor_slab96 - kcrowd * tumor_slab96^2)
    zin97 <- vmax_cell * free_slab97 / (free_slab97 + kecell)
    zef97 <- vmax_cell * intracell_slab97 / (intracell_slab97 + kc_cell)
    upt97 <- via97 * tumor_slab97 * (zin97 - zef97) * 1e-12
    d/dt(free_slab97) <- 3600 * ((jf96 - jf97) / 4.728791667e-09 + (kunbind_alb * bound_slab97 - kbind_alb * free_slab97) - upt97 - via97 * gfree_tum * free_slab97)
    d/dt(bound_slab97) <- 3600 * ((jb96 - jb97) / 4.728791667e-09 - (kunbind_alb * bound_slab97 - kbind_alb * free_slab97) - via97 * gbound_tum * bound_slab97)
    d/dt(intracell_slab97) <- 3600 * via97 * (zin97 - zef97)
    d/dt(tumor_slab97) <- 3600 * via97 * ((kgrow - kdeath) * tumor_slab97 - kkill * intracell_slab97 / (intracell_slab97 + ec50) * tumor_slab97 - kcrowd * tumor_slab97^2)
    zin98 <- vmax_cell * free_slab98 / (free_slab98 + kecell)
    zef98 <- vmax_cell * intracell_slab98 / (intracell_slab98 + kc_cell)
    upt98 <- via98 * tumor_slab98 * (zin98 - zef98) * 1e-12
    d/dt(free_slab98) <- 3600 * ((jf97 - jf98) / 4.777541667e-09 + (kunbind_alb * bound_slab98 - kbind_alb * free_slab98) - upt98 - via98 * gfree_tum * free_slab98)
    d/dt(bound_slab98) <- 3600 * ((jb97 - jb98) / 4.777541667e-09 - (kunbind_alb * bound_slab98 - kbind_alb * free_slab98) - via98 * gbound_tum * bound_slab98)
    d/dt(intracell_slab98) <- 3600 * via98 * (zin98 - zef98)
    d/dt(tumor_slab98) <- 3600 * via98 * ((kgrow - kdeath) * tumor_slab98 - kkill * intracell_slab98 / (intracell_slab98 + ec50) * tumor_slab98 - kcrowd * tumor_slab98^2)
    zin99 <- vmax_cell * free_slab99 / (free_slab99 + kecell)
    zef99 <- vmax_cell * intracell_slab99 / (intracell_slab99 + kc_cell)
    upt99 <- via99 * tumor_slab99 * (zin99 - zef99) * 1e-12
    d/dt(free_slab99) <- 3600 * ((jf98 - jf99) / 4.826541667e-09 + (kunbind_alb * bound_slab99 - kbind_alb * free_slab99) - upt99 - via99 * gfree_tum * free_slab99)
    d/dt(bound_slab99) <- 3600 * ((jb98 - jb99) / 4.826541667e-09 - (kunbind_alb * bound_slab99 - kbind_alb * free_slab99) - via99 * gbound_tum * bound_slab99)
    d/dt(intracell_slab99) <- 3600 * via99 * (zin99 - zef99)
    d/dt(tumor_slab99) <- 3600 * via99 * ((kgrow - kdeath) * tumor_slab99 - kkill * intracell_slab99 / (intracell_slab99 + ec50) * tumor_slab99 - kcrowd * tumor_slab99^2)
    zin100 <- vmax_cell * free_slab100 / (free_slab100 + kecell)
    zef100 <- vmax_cell * intracell_slab100 / (intracell_slab100 + kc_cell)
    upt100 <- via100 * tumor_slab100 * (zin100 - zef100) * 1e-12
    d/dt(free_slab100) <- 3600 * ((jf99 - jf100) / 4.875791667e-09 + (kunbind_alb * bound_slab100 - kbind_alb * free_slab100) - upt100 - via100 * gfree_tum * free_slab100)
    d/dt(bound_slab100) <- 3600 * ((jb99 - jb100) / 4.875791667e-09 - (kunbind_alb * bound_slab100 - kbind_alb * free_slab100) - via100 * gbound_tum * bound_slab100)
    d/dt(intracell_slab100) <- 3600 * via100 * (zin100 - zef100)
    d/dt(tumor_slab100) <- 3600 * via100 * ((kgrow - kdeath) * tumor_slab100 - kkill * intracell_slab100 / (intracell_slab100 + ec50) * tumor_slab100 - kcrowd * tumor_slab100^2)
    zin101 <- vmax_cell * free_slab101 / (free_slab101 + kecell)
    zef101 <- vmax_cell * intracell_slab101 / (intracell_slab101 + kc_cell)
    upt101 <- via101 * tumor_slab101 * (zin101 - zef101) * 1e-12
    d/dt(free_slab101) <- 3600 * ((jf100 - jf101) / 4.925291667e-09 + (kunbind_alb * bound_slab101 - kbind_alb * free_slab101) - upt101 - via101 * gfree_tum * free_slab101)
    d/dt(bound_slab101) <- 3600 * ((jb100 - jb101) / 4.925291667e-09 - (kunbind_alb * bound_slab101 - kbind_alb * free_slab101) - via101 * gbound_tum * bound_slab101)
    d/dt(intracell_slab101) <- 3600 * via101 * (zin101 - zef101)
    d/dt(tumor_slab101) <- 3600 * via101 * ((kgrow - kdeath) * tumor_slab101 - kkill * intracell_slab101 / (intracell_slab101 + ec50) * tumor_slab101 - kcrowd * tumor_slab101^2)
    zin102 <- vmax_cell * free_slab102 / (free_slab102 + kecell)
    zef102 <- vmax_cell * intracell_slab102 / (intracell_slab102 + kc_cell)
    upt102 <- via102 * tumor_slab102 * (zin102 - zef102) * 1e-12
    d/dt(free_slab102) <- 3600 * ((jf101 - jf102) / 4.975041667e-09 + (kunbind_alb * bound_slab102 - kbind_alb * free_slab102) - upt102 - via102 * gfree_tum * free_slab102)
    d/dt(bound_slab102) <- 3600 * ((jb101 - jb102) / 4.975041667e-09 - (kunbind_alb * bound_slab102 - kbind_alb * free_slab102) - via102 * gbound_tum * bound_slab102)
    d/dt(intracell_slab102) <- 3600 * via102 * (zin102 - zef102)
    d/dt(tumor_slab102) <- 3600 * via102 * ((kgrow - kdeath) * tumor_slab102 - kkill * intracell_slab102 / (intracell_slab102 + ec50) * tumor_slab102 - kcrowd * tumor_slab102^2)
    phl103 <- lsv_nor * (prs103 - plym)
    d/dt(free_slab103) <- 3600 * ((jf102 - jf103) / 5.025041667e-09 + (kunbind_alb * bound_slab103 - kbind_alb * free_slab103) - (gfree_nor + phl103) * free_slab103)
    d/dt(bound_slab103) <- 3600 * ((jb102 - jb103) / 5.025041667e-09 - (kunbind_alb * bound_slab103 - kbind_alb * free_slab103) - (gbound_nor + phl103) * bound_slab103)
    phl104 <- lsv_nor * (prs104 - plym)
    d/dt(free_slab104) <- 3600 * ((jf103 - jf104) / 5.075291667e-09 + (kunbind_alb * bound_slab104 - kbind_alb * free_slab104) - (gfree_nor + phl104) * free_slab104)
    d/dt(bound_slab104) <- 3600 * ((jb103 - jb104) / 5.075291667e-09 - (kunbind_alb * bound_slab104 - kbind_alb * free_slab104) - (gbound_nor + phl104) * bound_slab104)
    phl105 <- lsv_nor * (prs105 - plym)
    d/dt(free_slab105) <- 3600 * ((jf104 - jf105) / 5.125791667e-09 + (kunbind_alb * bound_slab105 - kbind_alb * free_slab105) - (gfree_nor + phl105) * free_slab105)
    d/dt(bound_slab105) <- 3600 * ((jb104 - jb105) / 5.125791667e-09 - (kunbind_alb * bound_slab105 - kbind_alb * free_slab105) - (gbound_nor + phl105) * bound_slab105)
    phl106 <- lsv_nor * (prs106 - plym)
    d/dt(free_slab106) <- 3600 * ((jf105 - jf106) / 5.176541667e-09 + (kunbind_alb * bound_slab106 - kbind_alb * free_slab106) - (gfree_nor + phl106) * free_slab106)
    d/dt(bound_slab106) <- 3600 * ((jb105 - jb106) / 5.176541667e-09 - (kunbind_alb * bound_slab106 - kbind_alb * free_slab106) - (gbound_nor + phl106) * bound_slab106)
    phl107 <- lsv_nor * (prs107 - plym)
    d/dt(free_slab107) <- 3600 * ((jf106 - jf107) / 5.227541667e-09 + (kunbind_alb * bound_slab107 - kbind_alb * free_slab107) - (gfree_nor + phl107) * free_slab107)
    d/dt(bound_slab107) <- 3600 * ((jb106 - jb107) / 5.227541667e-09 - (kunbind_alb * bound_slab107 - kbind_alb * free_slab107) - (gbound_nor + phl107) * bound_slab107)
    phl108 <- lsv_nor * (prs108 - plym)
    d/dt(free_slab108) <- 3600 * ((jf107 - jf108) / 5.278791667e-09 + (kunbind_alb * bound_slab108 - kbind_alb * free_slab108) - (gfree_nor + phl108) * free_slab108)
    d/dt(bound_slab108) <- 3600 * ((jb107 - jb108) / 5.278791667e-09 - (kunbind_alb * bound_slab108 - kbind_alb * free_slab108) - (gbound_nor + phl108) * bound_slab108)
    phl109 <- lsv_nor * (prs109 - plym)
    d/dt(free_slab109) <- 3600 * ((jf108 - jf109) / 5.330291667e-09 + (kunbind_alb * bound_slab109 - kbind_alb * free_slab109) - (gfree_nor + phl109) * free_slab109)
    d/dt(bound_slab109) <- 3600 * ((jb108 - jb109) / 5.330291667e-09 - (kunbind_alb * bound_slab109 - kbind_alb * free_slab109) - (gbound_nor + phl109) * bound_slab109)
    phl110 <- lsv_nor * (prs110 - plym)
    d/dt(free_slab110) <- 3600 * ((jf109 - jf110) / 5.382041667e-09 + (kunbind_alb * bound_slab110 - kbind_alb * free_slab110) - (gfree_nor + phl110) * free_slab110)
    d/dt(bound_slab110) <- 3600 * ((jb109 - jb110) / 5.382041667e-09 - (kunbind_alb * bound_slab110 - kbind_alb * free_slab110) - (gbound_nor + phl110) * bound_slab110)
    phl111 <- lsv_nor * (prs111 - plym)
    d/dt(free_slab111) <- 3600 * ((jf110 - jf111) / 5.434041667e-09 + (kunbind_alb * bound_slab111 - kbind_alb * free_slab111) - (gfree_nor + phl111) * free_slab111)
    d/dt(bound_slab111) <- 3600 * ((jb110 - jb111) / 5.434041667e-09 - (kunbind_alb * bound_slab111 - kbind_alb * free_slab111) - (gbound_nor + phl111) * bound_slab111)
    phl112 <- lsv_nor * (prs112 - plym)
    d/dt(free_slab112) <- 3600 * ((jf111 - jf112) / 5.486291667e-09 + (kunbind_alb * bound_slab112 - kbind_alb * free_slab112) - (gfree_nor + phl112) * free_slab112)
    d/dt(bound_slab112) <- 3600 * ((jb111 - jb112) / 5.486291667e-09 - (kunbind_alb * bound_slab112 - kbind_alb * free_slab112) - (gbound_nor + phl112) * bound_slab112)
    phl113 <- lsv_nor * (prs113 - plym)
    d/dt(free_slab113) <- 3600 * ((jf112 - jf113) / 1.113033333e-08 + (kunbind_alb * bound_slab113 - kbind_alb * free_slab113) - (gfree_nor + phl113) * free_slab113)
    d/dt(bound_slab113) <- 3600 * ((jb112 - jb113) / 1.113033333e-08 - (kunbind_alb * bound_slab113 - kbind_alb * free_slab113) - (gbound_nor + phl113) * bound_slab113)
    phl114 <- lsv_nor * (prs114 - plym)
    d/dt(free_slab114) <- 3600 * ((jf113 - jf114) / 1.134233333e-08 + (kunbind_alb * bound_slab114 - kbind_alb * free_slab114) - (gfree_nor + phl114) * free_slab114)
    d/dt(bound_slab114) <- 3600 * ((jb113 - jb114) / 1.134233333e-08 - (kunbind_alb * bound_slab114 - kbind_alb * free_slab114) - (gbound_nor + phl114) * bound_slab114)
    phl115 <- lsv_nor * (prs115 - plym)
    d/dt(free_slab115) <- 3600 * ((jf114 - jf115) / 1.155633333e-08 + (kunbind_alb * bound_slab115 - kbind_alb * free_slab115) - (gfree_nor + phl115) * free_slab115)
    d/dt(bound_slab115) <- 3600 * ((jb114 - jb115) / 1.155633333e-08 - (kunbind_alb * bound_slab115 - kbind_alb * free_slab115) - (gbound_nor + phl115) * bound_slab115)
    phl116 <- lsv_nor * (prs116 - plym)
    d/dt(free_slab116) <- 3600 * ((jf115 - jf116) / 1.177233333e-08 + (kunbind_alb * bound_slab116 - kbind_alb * free_slab116) - (gfree_nor + phl116) * free_slab116)
    d/dt(bound_slab116) <- 3600 * ((jb115 - jb116) / 1.177233333e-08 - (kunbind_alb * bound_slab116 - kbind_alb * free_slab116) - (gbound_nor + phl116) * bound_slab116)
    phl117 <- lsv_nor * (prs117 - plym)
    d/dt(free_slab117) <- 3600 * ((jf116 - jf117) / 1.199033333e-08 + (kunbind_alb * bound_slab117 - kbind_alb * free_slab117) - (gfree_nor + phl117) * free_slab117)
    d/dt(bound_slab117) <- 3600 * ((jb116 - jb117) / 1.199033333e-08 - (kunbind_alb * bound_slab117 - kbind_alb * free_slab117) - (gbound_nor + phl117) * bound_slab117)
    phl118 <- lsv_nor * (prs118 - plym)
    d/dt(free_slab118) <- 3600 * ((jf117 - jf118) / 1.221033333e-08 + (kunbind_alb * bound_slab118 - kbind_alb * free_slab118) - (gfree_nor + phl118) * free_slab118)
    d/dt(bound_slab118) <- 3600 * ((jb117 - jb118) / 1.221033333e-08 - (kunbind_alb * bound_slab118 - kbind_alb * free_slab118) - (gbound_nor + phl118) * bound_slab118)
    phl119 <- lsv_nor * (prs119 - plym)
    d/dt(free_slab119) <- 3600 * ((jf118 - jf119) / 1.243233333e-08 + (kunbind_alb * bound_slab119 - kbind_alb * free_slab119) - (gfree_nor + phl119) * free_slab119)
    d/dt(bound_slab119) <- 3600 * ((jb118 - jb119) / 1.243233333e-08 - (kunbind_alb * bound_slab119 - kbind_alb * free_slab119) - (gbound_nor + phl119) * bound_slab119)
    phl120 <- lsv_nor * (prs120 - plym)
    d/dt(free_slab120) <- 3600 * ((jf119 - jf120) / 1.265633333e-08 + (kunbind_alb * bound_slab120 - kbind_alb * free_slab120) - (gfree_nor + phl120) * free_slab120)
    d/dt(bound_slab120) <- 3600 * ((jb119 - jb120) / 1.265633333e-08 - (kunbind_alb * bound_slab120 - kbind_alb * free_slab120) - (gbound_nor + phl120) * bound_slab120)
    phl121 <- lsv_nor * (prs121 - plym)
    d/dt(free_slab121) <- 3600 * ((jf120 - jf121) / 1.288233333e-08 + (kunbind_alb * bound_slab121 - kbind_alb * free_slab121) - (gfree_nor + phl121) * free_slab121)
    d/dt(bound_slab121) <- 3600 * ((jb120 - jb121) / 1.288233333e-08 - (kunbind_alb * bound_slab121 - kbind_alb * free_slab121) - (gbound_nor + phl121) * bound_slab121)
    phl122 <- lsv_nor * (prs122 - plym)
    d/dt(free_slab122) <- 3600 * ((jf121 - jf122) / 1.311033333e-08 + (kunbind_alb * bound_slab122 - kbind_alb * free_slab122) - (gfree_nor + phl122) * free_slab122)
    d/dt(bound_slab122) <- 3600 * ((jb121 - jb122) / 1.311033333e-08 - (kunbind_alb * bound_slab122 - kbind_alb * free_slab122) - (gbound_nor + phl122) * bound_slab122)
    phl123 <- lsv_nor * (prs123 - plym)
    d/dt(free_slab123) <- 3600 * ((jf122 - jf123) / 3.378645833e-08 + (kunbind_alb * bound_slab123 - kbind_alb * free_slab123) - (gfree_nor + phl123) * free_slab123)
    d/dt(bound_slab123) <- 3600 * ((jb122 - jb123) / 3.378645833e-08 - (kunbind_alb * bound_slab123 - kbind_alb * free_slab123) - (gbound_nor + phl123) * bound_slab123)
    phl124 <- lsv_nor * (prs124 - plym)
    d/dt(free_slab124) <- 3600 * ((jf123 - jf124) / 3.525520833e-08 + (kunbind_alb * bound_slab124 - kbind_alb * free_slab124) - (gfree_nor + phl124) * free_slab124)
    d/dt(bound_slab124) <- 3600 * ((jb123 - jb124) / 3.525520833e-08 - (kunbind_alb * bound_slab124 - kbind_alb * free_slab124) - (gbound_nor + phl124) * bound_slab124)
    phl125 <- lsv_nor * (prs125 - plym)
    d/dt(free_slab125) <- 3600 * ((jf124 - jf125) / 3.675520833e-08 + (kunbind_alb * bound_slab125 - kbind_alb * free_slab125) - (gfree_nor + phl125) * free_slab125)
    d/dt(bound_slab125) <- 3600 * ((jb124 - jb125) / 3.675520833e-08 - (kunbind_alb * bound_slab125 - kbind_alb * free_slab125) - (gbound_nor + phl125) * bound_slab125)
    phl126 <- lsv_nor * (prs126 - plym)
    d/dt(free_slab126) <- 3600 * ((jf125 - jf126) / 3.828645833e-08 + (kunbind_alb * bound_slab126 - kbind_alb * free_slab126) - (gfree_nor + phl126) * free_slab126)
    d/dt(bound_slab126) <- 3600 * ((jb125 - jb126) / 3.828645833e-08 - (kunbind_alb * bound_slab126 - kbind_alb * free_slab126) - (gbound_nor + phl126) * bound_slab126)
    phl127 <- lsv_nor * (prs127 - plym)
    d/dt(free_slab127) <- 3600 * ((jf126 - jf127) / 3.984895833e-08 + (kunbind_alb * bound_slab127 - kbind_alb * free_slab127) - (gfree_nor + phl127) * free_slab127)
    d/dt(bound_slab127) <- 3600 * ((jb126 - jb127) / 3.984895833e-08 - (kunbind_alb * bound_slab127 - kbind_alb * free_slab127) - (gbound_nor + phl127) * bound_slab127)
    phl128 <- lsv_nor * (prs128 - plym)
    d/dt(free_slab128) <- 3600 * ((jf127 - jf128) / 4.144270833e-08 + (kunbind_alb * bound_slab128 - kbind_alb * free_slab128) - (gfree_nor + phl128) * free_slab128)
    d/dt(bound_slab128) <- 3600 * ((jb127 - jb128) / 4.144270833e-08 - (kunbind_alb * bound_slab128 - kbind_alb * free_slab128) - (gbound_nor + phl128) * bound_slab128)
    phl129 <- lsv_nor * (prs129 - plym)
    d/dt(free_slab129) <- 3600 * ((jf128 - jf129) / 4.306770833e-08 + (kunbind_alb * bound_slab129 - kbind_alb * free_slab129) - (gfree_nor + phl129) * free_slab129)
    d/dt(bound_slab129) <- 3600 * ((jb128 - jb129) / 4.306770833e-08 - (kunbind_alb * bound_slab129 - kbind_alb * free_slab129) - (gbound_nor + phl129) * bound_slab129)
    phl130 <- lsv_nor * (prs130 - plym)
    d/dt(free_slab130) <- 3600 * ((jf129 - jf130) / 4.472395833e-08 + (kunbind_alb * bound_slab130 - kbind_alb * free_slab130) - (gfree_nor + phl130) * free_slab130)
    d/dt(bound_slab130) <- 3600 * ((jb129 - jb130) / 4.472395833e-08 - (kunbind_alb * bound_slab130 - kbind_alb * free_slab130) - (gbound_nor + phl130) * bound_slab130)
    phl131 <- lsv_nor * (prs131 - plym)
    d/dt(free_slab131) <- 3600 * ((jf130 - jf131) / 9.454166667e-08 + (kunbind_alb * bound_slab131 - kbind_alb * free_slab131) - (gfree_nor + phl131) * free_slab131)
    d/dt(bound_slab131) <- 3600 * ((jb130 - jb131) / 9.454166667e-08 - (kunbind_alb * bound_slab131 - kbind_alb * free_slab131) - (gbound_nor + phl131) * bound_slab131)
    phl132 <- lsv_nor * (prs132 - plym)
    d/dt(free_slab132) <- 3600 * ((jf131 - jf132) / 1.015416667e-07 + (kunbind_alb * bound_slab132 - kbind_alb * free_slab132) - (gfree_nor + phl132) * free_slab132)
    d/dt(bound_slab132) <- 3600 * ((jb131 - jb132) / 1.015416667e-07 - (kunbind_alb * bound_slab132 - kbind_alb * free_slab132) - (gbound_nor + phl132) * bound_slab132)
    phl133 <- lsv_nor * (prs133 - plym)
    d/dt(free_slab133) <- 3600 * ((jf132 - 0) / 1.087916667e-07 + (kunbind_alb * bound_slab133 - kbind_alb * free_slab133) - (gfree_nor + phl133) * free_slab133)
    d/dt(bound_slab133) <- 3600 * ((jb132 - 0) / 1.087916667e-07 - (kunbind_alb * bound_slab133 - kbind_alb * free_slab133) - (gbound_nor + phl133) * bound_slab133)

    # Initial tumour cell density: viable (non-ablated) tumour shells only
    tumor_slab1(0) <- via1 * dc0
    tumor_slab2(0) <- via2 * dc0
    tumor_slab3(0) <- via3 * dc0
    tumor_slab4(0) <- via4 * dc0
    tumor_slab5(0) <- via5 * dc0
    tumor_slab6(0) <- via6 * dc0
    tumor_slab7(0) <- via7 * dc0
    tumor_slab8(0) <- via8 * dc0
    tumor_slab9(0) <- via9 * dc0
    tumor_slab10(0) <- via10 * dc0
    tumor_slab11(0) <- via11 * dc0
    tumor_slab12(0) <- via12 * dc0
    tumor_slab13(0) <- via13 * dc0
    tumor_slab14(0) <- via14 * dc0
    tumor_slab15(0) <- via15 * dc0
    tumor_slab16(0) <- via16 * dc0
    tumor_slab17(0) <- via17 * dc0
    tumor_slab18(0) <- via18 * dc0
    tumor_slab19(0) <- via19 * dc0
    tumor_slab20(0) <- via20 * dc0
    tumor_slab21(0) <- via21 * dc0
    tumor_slab22(0) <- via22 * dc0
    tumor_slab23(0) <- via23 * dc0
    tumor_slab24(0) <- via24 * dc0
    tumor_slab25(0) <- via25 * dc0
    tumor_slab26(0) <- via26 * dc0
    tumor_slab27(0) <- via27 * dc0
    tumor_slab28(0) <- via28 * dc0
    tumor_slab29(0) <- via29 * dc0
    tumor_slab30(0) <- via30 * dc0
    tumor_slab31(0) <- via31 * dc0
    tumor_slab32(0) <- via32 * dc0
    tumor_slab33(0) <- via33 * dc0
    tumor_slab34(0) <- via34 * dc0
    tumor_slab35(0) <- via35 * dc0
    tumor_slab36(0) <- via36 * dc0
    tumor_slab37(0) <- via37 * dc0
    tumor_slab38(0) <- via38 * dc0
    tumor_slab39(0) <- via39 * dc0
    tumor_slab40(0) <- via40 * dc0
    tumor_slab41(0) <- via41 * dc0
    tumor_slab42(0) <- via42 * dc0
    tumor_slab43(0) <- via43 * dc0
    tumor_slab44(0) <- via44 * dc0
    tumor_slab45(0) <- via45 * dc0
    tumor_slab46(0) <- via46 * dc0
    tumor_slab47(0) <- via47 * dc0
    tumor_slab48(0) <- via48 * dc0
    tumor_slab49(0) <- via49 * dc0
    tumor_slab50(0) <- via50 * dc0
    tumor_slab51(0) <- via51 * dc0
    tumor_slab52(0) <- via52 * dc0
    tumor_slab53(0) <- via53 * dc0
    tumor_slab54(0) <- via54 * dc0
    tumor_slab55(0) <- via55 * dc0
    tumor_slab56(0) <- via56 * dc0
    tumor_slab57(0) <- via57 * dc0
    tumor_slab58(0) <- via58 * dc0
    tumor_slab59(0) <- via59 * dc0
    tumor_slab60(0) <- via60 * dc0
    tumor_slab61(0) <- via61 * dc0
    tumor_slab62(0) <- via62 * dc0
    tumor_slab63(0) <- via63 * dc0
    tumor_slab64(0) <- via64 * dc0
    tumor_slab65(0) <- via65 * dc0
    tumor_slab66(0) <- via66 * dc0
    tumor_slab67(0) <- via67 * dc0
    tumor_slab68(0) <- via68 * dc0
    tumor_slab69(0) <- via69 * dc0
    tumor_slab70(0) <- via70 * dc0
    tumor_slab71(0) <- via71 * dc0
    tumor_slab72(0) <- via72 * dc0
    tumor_slab73(0) <- via73 * dc0
    tumor_slab74(0) <- via74 * dc0
    tumor_slab75(0) <- via75 * dc0
    tumor_slab76(0) <- via76 * dc0
    tumor_slab77(0) <- via77 * dc0
    tumor_slab78(0) <- via78 * dc0
    tumor_slab79(0) <- via79 * dc0
    tumor_slab80(0) <- via80 * dc0
    tumor_slab81(0) <- via81 * dc0
    tumor_slab82(0) <- via82 * dc0
    tumor_slab83(0) <- via83 * dc0
    tumor_slab84(0) <- via84 * dc0
    tumor_slab85(0) <- via85 * dc0
    tumor_slab86(0) <- via86 * dc0
    tumor_slab87(0) <- via87 * dc0
    tumor_slab88(0) <- via88 * dc0
    tumor_slab89(0) <- via89 * dc0
    tumor_slab90(0) <- via90 * dc0
    tumor_slab91(0) <- via91 * dc0
    tumor_slab92(0) <- via92 * dc0
    tumor_slab93(0) <- via93 * dc0
    tumor_slab94(0) <- via94 * dc0
    tumor_slab95(0) <- via95 * dc0
    tumor_slab96(0) <- via96 * dc0
    tumor_slab97(0) <- via97 * dc0
    tumor_slab98(0) <- via98 * dc0
    tumor_slab99(0) <- via99 * dc0
    tumor_slab100(0) <- via100 * dc0
    tumor_slab101(0) <- via101 * dc0
    tumor_slab102(0) <- via102 * dc0

    # Outputs
    vrisk <- 1.162916667e-10 * via1 + 1.240416667e-10 * via2 + 1.320416667e-10 * via3 + 1.402916667e-10 * via4 + 1.487916667e-10 * via5 + 1.575416667e-10 * via6 + 1.665416667e-10 * via7 + 1.757916667e-10 * via8 + 1.852916667e-10 * via9 + 1.950416667e-10 * via10 + 2.050416667e-10 * via11 + 2.152916667e-10 * via12 + 2.257916667e-10 * via13 + 2.365416667e-10 * via14 + 2.475416667e-10 * via15 + 2.587916667e-10 * via16 + 2.702916667e-10 * via17 + 2.820416667e-10 * via18 + 2.940416667e-10 * via19 + 3.062916667e-10 * via20 + 6.503333333e-10 * via21 + 7.023333333e-10 * via22 + 7.563333333e-10 * via23 + 8.123333333e-10 * via24 + 8.703333333e-10 * via25 + 9.303333333e-10 * via26 + 9.923333333e-10 * via27 + 1.056333333e-09 * via28 + 1.122333333e-09 * via29 + 1.190333333e-09 * via30 + 3.286458333e-09 * via31 + 3.755208333e-09 * via32 + 4.255208333e-09 * via33 + 4.786458333e-09 * via34 + 5.348958333e-09 * via35 + 5.942708333e-09 * via36 + 6.567708333e-09 * via37 + 7.223958333e-09 * via38 + 7.911458333e-09 * via39 + 8.630208333e-09 * via40 + 9.380208333e-09 * via41 + 1.016145833e-08 * via42 + 4.290333333e-09 * via43 + 4.422333333e-09 * via44 + 4.556333333e-09 * via45 + 4.692333333e-09 * via46 + 4.830333333e-09 * via47 + 4.970333333e-09 * via48 + 5.112333333e-09 * via49 + 5.256333333e-09 * via50 + 5.402333333e-09 * via51 + 5.550333333e-09 * via52 + 2.831291667e-09 * via53 + 2.869041667e-09 * via54 + 2.907041667e-09 * via55 + 2.945291667e-09 * via56 + 2.983791667e-09 * via57 + 3.022541667e-09 * via58 + 3.061541667e-09 * via59 + 3.100791667e-09 * via60 + 3.140291667e-09 * via61 + 3.180041667e-09 * via62 + 3.220041667e-09 * via63 + 3.260291667e-09 * via64 + 3.300791667e-09 * via65 + 3.341541667e-09 * via66 + 3.382541667e-09 * via67 + 3.423791667e-09 * via68 + 3.465291667e-09 * via69 + 3.507041667e-09 * via70 + 3.549041667e-09 * via71 + 3.591291667e-09 * via72 + 3.633791667e-09 * via73 + 3.676541667e-09 * via74 + 3.719541667e-09 * via75 + 3.762791667e-09 * via76 + 3.806291667e-09 * via77 + 3.850041667e-09 * via78 + 3.894041667e-09 * via79 + 3.938291667e-09 * via80 + 3.982791667e-09 * via81 + 4.027541667e-09 * via82 + 4.072541667e-09 * via83 + 4.117791667e-09 * via84 + 4.163291667e-09 * via85 + 4.209041667e-09 * via86 + 4.255041667e-09 * via87 + 4.301291667e-09 * via88 + 4.347791667e-09 * via89 + 4.394541667e-09 * via90 + 4.441541667e-09 * via91 + 4.488791667e-09 * via92 + 4.536291667e-09 * via93 + 4.584041667e-09 * via94 + 4.632041667e-09 * via95 + 4.680291667e-09 * via96 + 4.728791667e-09 * via97 + 4.777541667e-09 * via98 + 4.826541667e-09 * via99 + 4.875791667e-09 * via100 + 4.925291667e-09 * via101 + 4.975041667e-09 * via102
    cfree_risk <- (1.162916667e-10 * via1 * free_slab1 + 1.240416667e-10 * via2 * free_slab2 + 1.320416667e-10 * via3 * free_slab3 + 1.402916667e-10 * via4 * free_slab4 + 1.487916667e-10 * via5 * free_slab5 + 1.575416667e-10 * via6 * free_slab6 + 1.665416667e-10 * via7 * free_slab7 + 1.757916667e-10 * via8 * free_slab8 + 1.852916667e-10 * via9 * free_slab9 + 1.950416667e-10 * via10 * free_slab10 + 2.050416667e-10 * via11 * free_slab11 + 2.152916667e-10 * via12 * free_slab12 + 2.257916667e-10 * via13 * free_slab13 + 2.365416667e-10 * via14 * free_slab14 + 2.475416667e-10 * via15 * free_slab15 + 2.587916667e-10 * via16 * free_slab16 + 2.702916667e-10 * via17 * free_slab17 + 2.820416667e-10 * via18 * free_slab18 + 2.940416667e-10 * via19 * free_slab19 + 3.062916667e-10 * via20 * free_slab20 + 6.503333333e-10 * via21 * free_slab21 + 7.023333333e-10 * via22 * free_slab22 + 7.563333333e-10 * via23 * free_slab23 + 8.123333333e-10 * via24 * free_slab24 + 8.703333333e-10 * via25 * free_slab25 + 9.303333333e-10 * via26 * free_slab26 + 9.923333333e-10 * via27 * free_slab27 + 1.056333333e-09 * via28 * free_slab28 + 1.122333333e-09 * via29 * free_slab29 + 1.190333333e-09 * via30 * free_slab30 + 3.286458333e-09 * via31 * free_slab31 + 3.755208333e-09 * via32 * free_slab32 + 4.255208333e-09 * via33 * free_slab33 + 4.786458333e-09 * via34 * free_slab34 + 5.348958333e-09 * via35 * free_slab35 + 5.942708333e-09 * via36 * free_slab36 + 6.567708333e-09 * via37 * free_slab37 + 7.223958333e-09 * via38 * free_slab38 + 7.911458333e-09 * via39 * free_slab39 + 8.630208333e-09 * via40 * free_slab40 + 9.380208333e-09 * via41 * free_slab41 + 1.016145833e-08 * via42 * free_slab42 + 4.290333333e-09 * via43 * free_slab43 + 4.422333333e-09 * via44 * free_slab44 + 4.556333333e-09 * via45 * free_slab45 + 4.692333333e-09 * via46 * free_slab46 + 4.830333333e-09 * via47 * free_slab47 + 4.970333333e-09 * via48 * free_slab48 + 5.112333333e-09 * via49 * free_slab49 + 5.256333333e-09 * via50 * free_slab50 + 5.402333333e-09 * via51 * free_slab51 + 5.550333333e-09 * via52 * free_slab52 + 2.831291667e-09 * via53 * free_slab53 + 2.869041667e-09 * via54 * free_slab54 + 2.907041667e-09 * via55 * free_slab55 + 2.945291667e-09 * via56 * free_slab56 + 2.983791667e-09 * via57 * free_slab57 + 3.022541667e-09 * via58 * free_slab58 + 3.061541667e-09 * via59 * free_slab59 + 3.100791667e-09 * via60 * free_slab60 + 3.140291667e-09 * via61 * free_slab61 + 3.180041667e-09 * via62 * free_slab62 + 3.220041667e-09 * via63 * free_slab63 + 3.260291667e-09 * via64 * free_slab64 + 3.300791667e-09 * via65 * free_slab65 + 3.341541667e-09 * via66 * free_slab66 + 3.382541667e-09 * via67 * free_slab67 + 3.423791667e-09 * via68 * free_slab68 + 3.465291667e-09 * via69 * free_slab69 + 3.507041667e-09 * via70 * free_slab70 + 3.549041667e-09 * via71 * free_slab71 + 3.591291667e-09 * via72 * free_slab72 + 3.633791667e-09 * via73 * free_slab73 + 3.676541667e-09 * via74 * free_slab74 + 3.719541667e-09 * via75 * free_slab75 + 3.762791667e-09 * via76 * free_slab76 + 3.806291667e-09 * via77 * free_slab77 + 3.850041667e-09 * via78 * free_slab78 + 3.894041667e-09 * via79 * free_slab79 + 3.938291667e-09 * via80 * free_slab80 + 3.982791667e-09 * via81 * free_slab81 + 4.027541667e-09 * via82 * free_slab82 + 4.072541667e-09 * via83 * free_slab83 + 4.117791667e-09 * via84 * free_slab84 + 4.163291667e-09 * via85 * free_slab85 + 4.209041667e-09 * via86 * free_slab86 + 4.255041667e-09 * via87 * free_slab87 + 4.301291667e-09 * via88 * free_slab88 + 4.347791667e-09 * via89 * free_slab89 + 4.394541667e-09 * via90 * free_slab90 + 4.441541667e-09 * via91 * free_slab91 + 4.488791667e-09 * via92 * free_slab92 + 4.536291667e-09 * via93 * free_slab93 + 4.584041667e-09 * via94 * free_slab94 + 4.632041667e-09 * via95 * free_slab95 + 4.680291667e-09 * via96 * free_slab96 + 4.728791667e-09 * via97 * free_slab97 + 4.777541667e-09 * via98 * free_slab98 + 4.826541667e-09 * via99 * free_slab99 + 4.875791667e-09 * via100 * free_slab100 + 4.925291667e-09 * via101 * free_slab101 + 4.975041667e-09 * via102 * free_slab102) / vrisk
    cbound_risk <- (1.162916667e-10 * via1 * bound_slab1 + 1.240416667e-10 * via2 * bound_slab2 + 1.320416667e-10 * via3 * bound_slab3 + 1.402916667e-10 * via4 * bound_slab4 + 1.487916667e-10 * via5 * bound_slab5 + 1.575416667e-10 * via6 * bound_slab6 + 1.665416667e-10 * via7 * bound_slab7 + 1.757916667e-10 * via8 * bound_slab8 + 1.852916667e-10 * via9 * bound_slab9 + 1.950416667e-10 * via10 * bound_slab10 + 2.050416667e-10 * via11 * bound_slab11 + 2.152916667e-10 * via12 * bound_slab12 + 2.257916667e-10 * via13 * bound_slab13 + 2.365416667e-10 * via14 * bound_slab14 + 2.475416667e-10 * via15 * bound_slab15 + 2.587916667e-10 * via16 * bound_slab16 + 2.702916667e-10 * via17 * bound_slab17 + 2.820416667e-10 * via18 * bound_slab18 + 2.940416667e-10 * via19 * bound_slab19 + 3.062916667e-10 * via20 * bound_slab20 + 6.503333333e-10 * via21 * bound_slab21 + 7.023333333e-10 * via22 * bound_slab22 + 7.563333333e-10 * via23 * bound_slab23 + 8.123333333e-10 * via24 * bound_slab24 + 8.703333333e-10 * via25 * bound_slab25 + 9.303333333e-10 * via26 * bound_slab26 + 9.923333333e-10 * via27 * bound_slab27 + 1.056333333e-09 * via28 * bound_slab28 + 1.122333333e-09 * via29 * bound_slab29 + 1.190333333e-09 * via30 * bound_slab30 + 3.286458333e-09 * via31 * bound_slab31 + 3.755208333e-09 * via32 * bound_slab32 + 4.255208333e-09 * via33 * bound_slab33 + 4.786458333e-09 * via34 * bound_slab34 + 5.348958333e-09 * via35 * bound_slab35 + 5.942708333e-09 * via36 * bound_slab36 + 6.567708333e-09 * via37 * bound_slab37 + 7.223958333e-09 * via38 * bound_slab38 + 7.911458333e-09 * via39 * bound_slab39 + 8.630208333e-09 * via40 * bound_slab40 + 9.380208333e-09 * via41 * bound_slab41 + 1.016145833e-08 * via42 * bound_slab42 + 4.290333333e-09 * via43 * bound_slab43 + 4.422333333e-09 * via44 * bound_slab44 + 4.556333333e-09 * via45 * bound_slab45 + 4.692333333e-09 * via46 * bound_slab46 + 4.830333333e-09 * via47 * bound_slab47 + 4.970333333e-09 * via48 * bound_slab48 + 5.112333333e-09 * via49 * bound_slab49 + 5.256333333e-09 * via50 * bound_slab50 + 5.402333333e-09 * via51 * bound_slab51 + 5.550333333e-09 * via52 * bound_slab52 + 2.831291667e-09 * via53 * bound_slab53 + 2.869041667e-09 * via54 * bound_slab54 + 2.907041667e-09 * via55 * bound_slab55 + 2.945291667e-09 * via56 * bound_slab56 + 2.983791667e-09 * via57 * bound_slab57 + 3.022541667e-09 * via58 * bound_slab58 + 3.061541667e-09 * via59 * bound_slab59 + 3.100791667e-09 * via60 * bound_slab60 + 3.140291667e-09 * via61 * bound_slab61 + 3.180041667e-09 * via62 * bound_slab62 + 3.220041667e-09 * via63 * bound_slab63 + 3.260291667e-09 * via64 * bound_slab64 + 3.300791667e-09 * via65 * bound_slab65 + 3.341541667e-09 * via66 * bound_slab66 + 3.382541667e-09 * via67 * bound_slab67 + 3.423791667e-09 * via68 * bound_slab68 + 3.465291667e-09 * via69 * bound_slab69 + 3.507041667e-09 * via70 * bound_slab70 + 3.549041667e-09 * via71 * bound_slab71 + 3.591291667e-09 * via72 * bound_slab72 + 3.633791667e-09 * via73 * bound_slab73 + 3.676541667e-09 * via74 * bound_slab74 + 3.719541667e-09 * via75 * bound_slab75 + 3.762791667e-09 * via76 * bound_slab76 + 3.806291667e-09 * via77 * bound_slab77 + 3.850041667e-09 * via78 * bound_slab78 + 3.894041667e-09 * via79 * bound_slab79 + 3.938291667e-09 * via80 * bound_slab80 + 3.982791667e-09 * via81 * bound_slab81 + 4.027541667e-09 * via82 * bound_slab82 + 4.072541667e-09 * via83 * bound_slab83 + 4.117791667e-09 * via84 * bound_slab84 + 4.163291667e-09 * via85 * bound_slab85 + 4.209041667e-09 * via86 * bound_slab86 + 4.255041667e-09 * via87 * bound_slab87 + 4.301291667e-09 * via88 * bound_slab88 + 4.347791667e-09 * via89 * bound_slab89 + 4.394541667e-09 * via90 * bound_slab90 + 4.441541667e-09 * via91 * bound_slab91 + 4.488791667e-09 * via92 * bound_slab92 + 4.536291667e-09 * via93 * bound_slab93 + 4.584041667e-09 * via94 * bound_slab94 + 4.632041667e-09 * via95 * bound_slab95 + 4.680291667e-09 * via96 * bound_slab96 + 4.728791667e-09 * via97 * bound_slab97 + 4.777541667e-09 * via98 * bound_slab98 + 4.826541667e-09 * via99 * bound_slab99 + 4.875791667e-09 * via100 * bound_slab100 + 4.925291667e-09 * via101 * bound_slab101 + 4.975041667e-09 * via102 * bound_slab102) / vrisk
    cintra_risk <- (1.162916667e-10 * via1 * intracell_slab1 + 1.240416667e-10 * via2 * intracell_slab2 + 1.320416667e-10 * via3 * intracell_slab3 + 1.402916667e-10 * via4 * intracell_slab4 + 1.487916667e-10 * via5 * intracell_slab5 + 1.575416667e-10 * via6 * intracell_slab6 + 1.665416667e-10 * via7 * intracell_slab7 + 1.757916667e-10 * via8 * intracell_slab8 + 1.852916667e-10 * via9 * intracell_slab9 + 1.950416667e-10 * via10 * intracell_slab10 + 2.050416667e-10 * via11 * intracell_slab11 + 2.152916667e-10 * via12 * intracell_slab12 + 2.257916667e-10 * via13 * intracell_slab13 + 2.365416667e-10 * via14 * intracell_slab14 + 2.475416667e-10 * via15 * intracell_slab15 + 2.587916667e-10 * via16 * intracell_slab16 + 2.702916667e-10 * via17 * intracell_slab17 + 2.820416667e-10 * via18 * intracell_slab18 + 2.940416667e-10 * via19 * intracell_slab19 + 3.062916667e-10 * via20 * intracell_slab20 + 6.503333333e-10 * via21 * intracell_slab21 + 7.023333333e-10 * via22 * intracell_slab22 + 7.563333333e-10 * via23 * intracell_slab23 + 8.123333333e-10 * via24 * intracell_slab24 + 8.703333333e-10 * via25 * intracell_slab25 + 9.303333333e-10 * via26 * intracell_slab26 + 9.923333333e-10 * via27 * intracell_slab27 + 1.056333333e-09 * via28 * intracell_slab28 + 1.122333333e-09 * via29 * intracell_slab29 + 1.190333333e-09 * via30 * intracell_slab30 + 3.286458333e-09 * via31 * intracell_slab31 + 3.755208333e-09 * via32 * intracell_slab32 + 4.255208333e-09 * via33 * intracell_slab33 + 4.786458333e-09 * via34 * intracell_slab34 + 5.348958333e-09 * via35 * intracell_slab35 + 5.942708333e-09 * via36 * intracell_slab36 + 6.567708333e-09 * via37 * intracell_slab37 + 7.223958333e-09 * via38 * intracell_slab38 + 7.911458333e-09 * via39 * intracell_slab39 + 8.630208333e-09 * via40 * intracell_slab40 + 9.380208333e-09 * via41 * intracell_slab41 + 1.016145833e-08 * via42 * intracell_slab42 + 4.290333333e-09 * via43 * intracell_slab43 + 4.422333333e-09 * via44 * intracell_slab44 + 4.556333333e-09 * via45 * intracell_slab45 + 4.692333333e-09 * via46 * intracell_slab46 + 4.830333333e-09 * via47 * intracell_slab47 + 4.970333333e-09 * via48 * intracell_slab48 + 5.112333333e-09 * via49 * intracell_slab49 + 5.256333333e-09 * via50 * intracell_slab50 + 5.402333333e-09 * via51 * intracell_slab51 + 5.550333333e-09 * via52 * intracell_slab52 + 2.831291667e-09 * via53 * intracell_slab53 + 2.869041667e-09 * via54 * intracell_slab54 + 2.907041667e-09 * via55 * intracell_slab55 + 2.945291667e-09 * via56 * intracell_slab56 + 2.983791667e-09 * via57 * intracell_slab57 + 3.022541667e-09 * via58 * intracell_slab58 + 3.061541667e-09 * via59 * intracell_slab59 + 3.100791667e-09 * via60 * intracell_slab60 + 3.140291667e-09 * via61 * intracell_slab61 + 3.180041667e-09 * via62 * intracell_slab62 + 3.220041667e-09 * via63 * intracell_slab63 + 3.260291667e-09 * via64 * intracell_slab64 + 3.300791667e-09 * via65 * intracell_slab65 + 3.341541667e-09 * via66 * intracell_slab66 + 3.382541667e-09 * via67 * intracell_slab67 + 3.423791667e-09 * via68 * intracell_slab68 + 3.465291667e-09 * via69 * intracell_slab69 + 3.507041667e-09 * via70 * intracell_slab70 + 3.549041667e-09 * via71 * intracell_slab71 + 3.591291667e-09 * via72 * intracell_slab72 + 3.633791667e-09 * via73 * intracell_slab73 + 3.676541667e-09 * via74 * intracell_slab74 + 3.719541667e-09 * via75 * intracell_slab75 + 3.762791667e-09 * via76 * intracell_slab76 + 3.806291667e-09 * via77 * intracell_slab77 + 3.850041667e-09 * via78 * intracell_slab78 + 3.894041667e-09 * via79 * intracell_slab79 + 3.938291667e-09 * via80 * intracell_slab80 + 3.982791667e-09 * via81 * intracell_slab81 + 4.027541667e-09 * via82 * intracell_slab82 + 4.072541667e-09 * via83 * intracell_slab83 + 4.117791667e-09 * via84 * intracell_slab84 + 4.163291667e-09 * via85 * intracell_slab85 + 4.209041667e-09 * via86 * intracell_slab86 + 4.255041667e-09 * via87 * intracell_slab87 + 4.301291667e-09 * via88 * intracell_slab88 + 4.347791667e-09 * via89 * intracell_slab89 + 4.394541667e-09 * via90 * intracell_slab90 + 4.441541667e-09 * via91 * intracell_slab91 + 4.488791667e-09 * via92 * intracell_slab92 + 4.536291667e-09 * via93 * intracell_slab93 + 4.584041667e-09 * via94 * intracell_slab94 + 4.632041667e-09 * via95 * intracell_slab95 + 4.680291667e-09 * via96 * intracell_slab96 + 4.728791667e-09 * via97 * intracell_slab97 + 4.777541667e-09 * via98 * intracell_slab98 + 4.826541667e-09 * via99 * intracell_slab99 + 4.875791667e-09 * via100 * intracell_slab100 + 4.925291667e-09 * via101 * intracell_slab101 + 4.975041667e-09 * via102 * intracell_slab102) / vrisk
    surv_frac <- (1.162916667e-10 * via1 * tumor_slab1 + 1.240416667e-10 * via2 * tumor_slab2 + 1.320416667e-10 * via3 * tumor_slab3 + 1.402916667e-10 * via4 * tumor_slab4 + 1.487916667e-10 * via5 * tumor_slab5 + 1.575416667e-10 * via6 * tumor_slab6 + 1.665416667e-10 * via7 * tumor_slab7 + 1.757916667e-10 * via8 * tumor_slab8 + 1.852916667e-10 * via9 * tumor_slab9 + 1.950416667e-10 * via10 * tumor_slab10 + 2.050416667e-10 * via11 * tumor_slab11 + 2.152916667e-10 * via12 * tumor_slab12 + 2.257916667e-10 * via13 * tumor_slab13 + 2.365416667e-10 * via14 * tumor_slab14 + 2.475416667e-10 * via15 * tumor_slab15 + 2.587916667e-10 * via16 * tumor_slab16 + 2.702916667e-10 * via17 * tumor_slab17 + 2.820416667e-10 * via18 * tumor_slab18 + 2.940416667e-10 * via19 * tumor_slab19 + 3.062916667e-10 * via20 * tumor_slab20 + 6.503333333e-10 * via21 * tumor_slab21 + 7.023333333e-10 * via22 * tumor_slab22 + 7.563333333e-10 * via23 * tumor_slab23 + 8.123333333e-10 * via24 * tumor_slab24 + 8.703333333e-10 * via25 * tumor_slab25 + 9.303333333e-10 * via26 * tumor_slab26 + 9.923333333e-10 * via27 * tumor_slab27 + 1.056333333e-09 * via28 * tumor_slab28 + 1.122333333e-09 * via29 * tumor_slab29 + 1.190333333e-09 * via30 * tumor_slab30 + 3.286458333e-09 * via31 * tumor_slab31 + 3.755208333e-09 * via32 * tumor_slab32 + 4.255208333e-09 * via33 * tumor_slab33 + 4.786458333e-09 * via34 * tumor_slab34 + 5.348958333e-09 * via35 * tumor_slab35 + 5.942708333e-09 * via36 * tumor_slab36 + 6.567708333e-09 * via37 * tumor_slab37 + 7.223958333e-09 * via38 * tumor_slab38 + 7.911458333e-09 * via39 * tumor_slab39 + 8.630208333e-09 * via40 * tumor_slab40 + 9.380208333e-09 * via41 * tumor_slab41 + 1.016145833e-08 * via42 * tumor_slab42 + 4.290333333e-09 * via43 * tumor_slab43 + 4.422333333e-09 * via44 * tumor_slab44 + 4.556333333e-09 * via45 * tumor_slab45 + 4.692333333e-09 * via46 * tumor_slab46 + 4.830333333e-09 * via47 * tumor_slab47 + 4.970333333e-09 * via48 * tumor_slab48 + 5.112333333e-09 * via49 * tumor_slab49 + 5.256333333e-09 * via50 * tumor_slab50 + 5.402333333e-09 * via51 * tumor_slab51 + 5.550333333e-09 * via52 * tumor_slab52 + 2.831291667e-09 * via53 * tumor_slab53 + 2.869041667e-09 * via54 * tumor_slab54 + 2.907041667e-09 * via55 * tumor_slab55 + 2.945291667e-09 * via56 * tumor_slab56 + 2.983791667e-09 * via57 * tumor_slab57 + 3.022541667e-09 * via58 * tumor_slab58 + 3.061541667e-09 * via59 * tumor_slab59 + 3.100791667e-09 * via60 * tumor_slab60 + 3.140291667e-09 * via61 * tumor_slab61 + 3.180041667e-09 * via62 * tumor_slab62 + 3.220041667e-09 * via63 * tumor_slab63 + 3.260291667e-09 * via64 * tumor_slab64 + 3.300791667e-09 * via65 * tumor_slab65 + 3.341541667e-09 * via66 * tumor_slab66 + 3.382541667e-09 * via67 * tumor_slab67 + 3.423791667e-09 * via68 * tumor_slab68 + 3.465291667e-09 * via69 * tumor_slab69 + 3.507041667e-09 * via70 * tumor_slab70 + 3.549041667e-09 * via71 * tumor_slab71 + 3.591291667e-09 * via72 * tumor_slab72 + 3.633791667e-09 * via73 * tumor_slab73 + 3.676541667e-09 * via74 * tumor_slab74 + 3.719541667e-09 * via75 * tumor_slab75 + 3.762791667e-09 * via76 * tumor_slab76 + 3.806291667e-09 * via77 * tumor_slab77 + 3.850041667e-09 * via78 * tumor_slab78 + 3.894041667e-09 * via79 * tumor_slab79 + 3.938291667e-09 * via80 * tumor_slab80 + 3.982791667e-09 * via81 * tumor_slab81 + 4.027541667e-09 * via82 * tumor_slab82 + 4.072541667e-09 * via83 * tumor_slab83 + 4.117791667e-09 * via84 * tumor_slab84 + 4.163291667e-09 * via85 * tumor_slab85 + 4.209041667e-09 * via86 * tumor_slab86 + 4.255041667e-09 * via87 * tumor_slab87 + 4.301291667e-09 * via88 * tumor_slab88 + 4.347791667e-09 * via89 * tumor_slab89 + 4.394541667e-09 * via90 * tumor_slab90 + 4.441541667e-09 * via91 * tumor_slab91 + 4.488791667e-09 * via92 * tumor_slab92 + 4.536291667e-09 * via93 * tumor_slab93 + 4.584041667e-09 * via94 * tumor_slab94 + 4.632041667e-09 * via95 * tumor_slab95 + 4.680291667e-09 * via96 * tumor_slab96 + 4.728791667e-09 * via97 * tumor_slab97 + 4.777541667e-09 * via98 * tumor_slab98 + 4.826541667e-09 * via99 * tumor_slab99 + 4.875791667e-09 * via100 * tumor_slab100 + 4.925291667e-09 * via101 * tumor_slab101 + 4.975041667e-09 * via102 * tumor_slab102) / (vrisk * dc0)
    cfree_normal_max <- (df102 /       5e-05 * free_slab102 + dfree_nor /       5e-05 * free_slab103) / (df102 /       5e-05 + dfree_nor /       5e-05)
    cbound_normal_max <- (db102 /       5e-05 * bound_slab102 + dbound_nor /       5e-05 * bound_slab103) / (db102 /       5e-05 + dbound_nor /       5e-05)
    cfree_normal <- (5.025041667e-09 * free_slab103 + 5.075291667e-09 * free_slab104 + 5.125791667e-09 * free_slab105 + 5.176541667e-09 * free_slab106 + 5.227541667e-09 * free_slab107 + 5.278791667e-09 * free_slab108 + 5.330291667e-09 * free_slab109 + 5.382041667e-09 * free_slab110 + 5.434041667e-09 * free_slab111 + 5.486291667e-09 * free_slab112 + 1.113033333e-08 * free_slab113 + 1.134233333e-08 * free_slab114 + 1.155633333e-08 * free_slab115 + 1.177233333e-08 * free_slab116 + 1.199033333e-08 * free_slab117 + 1.221033333e-08 * free_slab118 + 1.243233333e-08 * free_slab119 + 1.265633333e-08 * free_slab120 + 1.288233333e-08 * free_slab121 + 1.311033333e-08 * free_slab122 + 3.378645833e-08 * free_slab123 + 3.525520833e-08 * free_slab124 + 3.675520833e-08 * free_slab125 + 3.828645833e-08 * free_slab126 + 3.984895833e-08 * free_slab127 + 4.144270833e-08 * free_slab128 + 4.306770833e-08 * free_slab129 + 4.472395833e-08 * free_slab130 + 9.454166667e-08 * free_slab131 + 1.015416667e-07 * free_slab132 + 1.087916667e-07 * free_slab133) / 7.916666667e-07
    cbound_normal <- (5.025041667e-09 * bound_slab103 + 5.075291667e-09 * bound_slab104 + 5.125791667e-09 * bound_slab105 + 5.176541667e-09 * bound_slab106 + 5.227541667e-09 * bound_slab107 + 5.278791667e-09 * bound_slab108 + 5.330291667e-09 * bound_slab109 + 5.382041667e-09 * bound_slab110 + 5.434041667e-09 * bound_slab111 + 5.486291667e-09 * bound_slab112 + 1.113033333e-08 * bound_slab113 + 1.134233333e-08 * bound_slab114 + 1.155633333e-08 * bound_slab115 + 1.177233333e-08 * bound_slab116 + 1.199033333e-08 * bound_slab117 + 1.221033333e-08 * bound_slab118 + 1.243233333e-08 * bound_slab119 + 1.265633333e-08 * bound_slab120 + 1.288233333e-08 * bound_slab121 + 1.311033333e-08 * bound_slab122 + 3.378645833e-08 * bound_slab123 + 3.525520833e-08 * bound_slab124 + 3.675520833e-08 * bound_slab125 + 3.828645833e-08 * bound_slab126 + 3.984895833e-08 * bound_slab127 + 4.144270833e-08 * bound_slab128 + 4.306770833e-08 * bound_slab129 + 4.472395833e-08 * bound_slab130 + 9.454166667e-08 * bound_slab131 + 1.015416667e-07 * bound_slab132 + 1.087916667e-07 * bound_slab133) / 7.916666667e-07
    ifp_mean_tumor <- (1.162916667e-10 * prs1 + 1.240416667e-10 * prs2 + 1.320416667e-10 * prs3 + 1.402916667e-10 * prs4 + 1.487916667e-10 * prs5 + 1.575416667e-10 * prs6 + 1.665416667e-10 * prs7 + 1.757916667e-10 * prs8 + 1.852916667e-10 * prs9 + 1.950416667e-10 * prs10 + 2.050416667e-10 * prs11 + 2.152916667e-10 * prs12 + 2.257916667e-10 * prs13 + 2.365416667e-10 * prs14 + 2.475416667e-10 * prs15 + 2.587916667e-10 * prs16 + 2.702916667e-10 * prs17 + 2.820416667e-10 * prs18 + 2.940416667e-10 * prs19 + 3.062916667e-10 * prs20 + 6.503333333e-10 * prs21 + 7.023333333e-10 * prs22 + 7.563333333e-10 * prs23 + 8.123333333e-10 * prs24 + 8.703333333e-10 * prs25 + 9.303333333e-10 * prs26 + 9.923333333e-10 * prs27 + 1.056333333e-09 * prs28 + 1.122333333e-09 * prs29 + 1.190333333e-09 * prs30 + 3.286458333e-09 * prs31 + 3.755208333e-09 * prs32 + 4.255208333e-09 * prs33 + 4.786458333e-09 * prs34 + 5.348958333e-09 * prs35 + 5.942708333e-09 * prs36 + 6.567708333e-09 * prs37 + 7.223958333e-09 * prs38 + 7.911458333e-09 * prs39 + 8.630208333e-09 * prs40 + 9.380208333e-09 * prs41 + 1.016145833e-08 * prs42 + 4.290333333e-09 * prs43 + 4.422333333e-09 * prs44 + 4.556333333e-09 * prs45 + 4.692333333e-09 * prs46 + 4.830333333e-09 * prs47 + 4.970333333e-09 * prs48 + 5.112333333e-09 * prs49 + 5.256333333e-09 * prs50 + 5.402333333e-09 * prs51 + 5.550333333e-09 * prs52 + 2.831291667e-09 * prs53 + 2.869041667e-09 * prs54 + 2.907041667e-09 * prs55 + 2.945291667e-09 * prs56 + 2.983791667e-09 * prs57 + 3.022541667e-09 * prs58 + 3.061541667e-09 * prs59 + 3.100791667e-09 * prs60 + 3.140291667e-09 * prs61 + 3.180041667e-09 * prs62 + 3.220041667e-09 * prs63 + 3.260291667e-09 * prs64 + 3.300791667e-09 * prs65 + 3.341541667e-09 * prs66 + 3.382541667e-09 * prs67 + 3.423791667e-09 * prs68 + 3.465291667e-09 * prs69 + 3.507041667e-09 * prs70 + 3.549041667e-09 * prs71 + 3.591291667e-09 * prs72 + 3.633791667e-09 * prs73 + 3.676541667e-09 * prs74 + 3.719541667e-09 * prs75 + 3.762791667e-09 * prs76 + 3.806291667e-09 * prs77 + 3.850041667e-09 * prs78 + 3.894041667e-09 * prs79 + 3.938291667e-09 * prs80 + 3.982791667e-09 * prs81 + 4.027541667e-09 * prs82 + 4.072541667e-09 * prs83 + 4.117791667e-09 * prs84 + 4.163291667e-09 * prs85 + 4.209041667e-09 * prs86 + 4.255041667e-09 * prs87 + 4.301291667e-09 * prs88 + 4.347791667e-09 * prs89 + 4.394541667e-09 * prs90 + 4.441541667e-09 * prs91 + 4.488791667e-09 * prs92 + 4.536291667e-09 * prs93 + 4.584041667e-09 * prs94 + 4.632041667e-09 * prs95 + 4.680291667e-09 * prs96 + 4.728791667e-09 * prs97 + 4.777541667e-09 * prs98 + 4.826541667e-09 * prs99 + 4.875791667e-09 * prs100 + 4.925291667e-09 * prs101 + 4.975041667e-09 * prs102) / 3.322083333e-07
    ifp_mean_normal <- (5.025041667e-09 * prs103 + 5.075291667e-09 * prs104 + 5.125791667e-09 * prs105 + 5.176541667e-09 * prs106 + 5.227541667e-09 * prs107 + 5.278791667e-09 * prs108 + 5.330291667e-09 * prs109 + 5.382041667e-09 * prs110 + 5.434041667e-09 * prs111 + 5.486291667e-09 * prs112 + 1.113033333e-08 * prs113 + 1.134233333e-08 * prs114 + 1.155633333e-08 * prs115 + 1.177233333e-08 * prs116 + 1.199033333e-08 * prs117 + 1.221033333e-08 * prs118 + 1.243233333e-08 * prs119 + 1.265633333e-08 * prs120 + 1.288233333e-08 * prs121 + 1.311033333e-08 * prs122 + 3.378645833e-08 * prs123 + 3.525520833e-08 * prs124 + 3.675520833e-08 * prs125 + 3.828645833e-08 * prs126 + 3.984895833e-08 * prs127 + 4.144270833e-08 * prs128 + 4.306770833e-08 * prs129 + 4.472395833e-08 * prs130 + 9.454166667e-08 * prs131 + 1.015416667e-07 * prs132 + 1.087916667e-07 * prs133) / 7.916666667e-07
  })
}
