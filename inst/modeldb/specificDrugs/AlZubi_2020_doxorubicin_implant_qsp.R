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
  paper_specific_parameters <- c(
    "lhydraulic_conductivity_tumor",
    "d_ablated_unbound",
    "d_tumor_unbound",
    "d_normal_unbound",
    "d_ablated_bound",
    "d_tumor_bound",
    "d_normal_bound",
    "f_radius_ablated",
    "kbind_alb",
    "kunbind_alb",
    "sv_tum",
    "sv_nor",
    "lsv_nor",
    "khyd_tum",
    "khyd_nor",
    "pressure_microvascular",
    "oncotic_pressure_plasma",
    "oncotic_pressure_interstitium_tumor",
    "oncotic_pressure_interstitium_normal",
    "pressure_lymphatic",
    "pressure_interstitial_boundary",
    "ke_cell",
    "kc_cell",
    "f_volume_extracellular",
    "kcrowd",
    "permeability_tumor_unbound",
    "permeability_normal_unbound",
    "permeability_tumor_bound",
    "permeability_normal_bound",
    "hydraulic_conductivity_normal"
  )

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

    slab1_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 1 (centre 1.525 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab1_bound = list(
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
    slab2_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 2 (centre 1.575 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab2_bound = list(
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
    slab3_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 3 (centre 1.625 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab3_bound = list(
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
    slab4_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 4 (centre 1.675 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab4_bound = list(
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
    slab5_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 5 (centre 1.725 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab5_bound = list(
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
    slab6_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 6 (centre 1.775 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab6_bound = list(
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
    slab7_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 7 (centre 1.825 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab7_bound = list(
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
    slab8_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 8 (centre 1.875 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab8_bound = list(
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
    slab9_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 9 (centre 1.925 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab9_bound = list(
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
    slab10_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 10 (centre 1.975 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab10_bound = list(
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
    slab11_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 11 (centre 2.025 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab11_bound = list(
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
    slab12_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 12 (centre 2.075 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab12_bound = list(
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
    slab13_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 13 (centre 2.125 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab13_bound = list(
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
    slab14_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 14 (centre 2.175 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab14_bound = list(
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
    slab15_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 15 (centre 2.225 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab15_bound = list(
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
    slab16_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 16 (centre 2.275 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab16_bound = list(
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
    slab17_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 17 (centre 2.325 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab17_bound = list(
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
    slab18_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 18 (centre 2.375 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab18_bound = list(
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
    slab19_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 19 (centre 2.425 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab19_bound = list(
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
    slab20_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 20 (centre 2.475 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab20_bound = list(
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
    slab21_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 21 (centre 2.55 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab21_bound = list(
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
    slab22_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 22 (centre 2.65 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab22_bound = list(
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
    slab23_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 23 (centre 2.75 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab23_bound = list(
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
    slab24_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 24 (centre 2.85 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab24_bound = list(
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
    slab25_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 25 (centre 2.95 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab25_bound = list(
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
    slab26_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 26 (centre 3.05 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab26_bound = list(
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
    slab27_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 27 (centre 3.15 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab27_bound = list(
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
    slab28_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 28 (centre 3.25 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab28_bound = list(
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
    slab29_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 29 (centre 3.35 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab29_bound = list(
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
    slab30_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 30 (centre 3.45 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab30_bound = list(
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
    slab31_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 31 (centre 3.625 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab31_bound = list(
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
    slab32_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 32 (centre 3.875 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab32_bound = list(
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
    slab33_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 33 (centre 4.125 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab33_bound = list(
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
    slab34_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 34 (centre 4.375 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab34_bound = list(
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
    slab35_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 35 (centre 4.625 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab35_bound = list(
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
    slab36_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 36 (centre 4.875 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab36_bound = list(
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
    slab37_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 37 (centre 5.125 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab37_bound = list(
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
    slab38_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 38 (centre 5.375 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab38_bound = list(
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
    slab39_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 39 (centre 5.625 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab39_bound = list(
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
    slab40_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 40 (centre 5.875 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab40_bound = list(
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
    slab41_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 41 (centre 6.125 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab41_bound = list(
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
    slab42_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 42 (centre 6.375 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab42_bound = list(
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
    slab43_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 43 (centre 6.55 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab43_bound = list(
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
    slab44_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 44 (centre 6.65 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab44_bound = list(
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
    slab45_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 45 (centre 6.75 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab45_bound = list(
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
    slab46_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 46 (centre 6.85 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab46_bound = list(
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
    slab47_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 47 (centre 6.95 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab47_bound = list(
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
    slab48_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 48 (centre 7.05 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab48_bound = list(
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
    slab49_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 49 (centre 7.15 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab49_bound = list(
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
    slab50_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 50 (centre 7.25 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab50_bound = list(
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
    slab51_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 51 (centre 7.35 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab51_bound = list(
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
    slab52_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 52 (centre 7.45 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab52_bound = list(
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
    slab53_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 53 (centre 7.525 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab53_bound = list(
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
    slab54_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 54 (centre 7.575 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab54_bound = list(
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
    slab55_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 55 (centre 7.625 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab55_bound = list(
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
    slab56_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 56 (centre 7.675 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab56_bound = list(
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
    slab57_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 57 (centre 7.725 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab57_bound = list(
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
    slab58_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 58 (centre 7.775 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab58_bound = list(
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
    slab59_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 59 (centre 7.825 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab59_bound = list(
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
    slab60_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 60 (centre 7.875 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab60_bound = list(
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
    slab61_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 61 (centre 7.925 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab61_bound = list(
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
    slab62_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 62 (centre 7.975 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab62_bound = list(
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
    slab63_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 63 (centre 8.025 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab63_bound = list(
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
    slab64_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 64 (centre 8.075 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab64_bound = list(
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
    slab65_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 65 (centre 8.125 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab65_bound = list(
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
    slab66_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 66 (centre 8.175 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab66_bound = list(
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
    slab67_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 67 (centre 8.225 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab67_bound = list(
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
    slab68_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 68 (centre 8.275 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab68_bound = list(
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
    slab69_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 69 (centre 8.325 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab69_bound = list(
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
    slab70_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 70 (centre 8.375 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab70_bound = list(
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
    slab71_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 71 (centre 8.425 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab71_bound = list(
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
    slab72_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 72 (centre 8.475 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab72_bound = list(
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
    slab73_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 73 (centre 8.525 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab73_bound = list(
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
    slab74_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 74 (centre 8.575 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab74_bound = list(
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
    slab75_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 75 (centre 8.625 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab75_bound = list(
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
    slab76_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 76 (centre 8.675 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab76_bound = list(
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
    slab77_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 77 (centre 8.725 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab77_bound = list(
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
    slab78_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 78 (centre 8.775 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab78_bound = list(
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
    slab79_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 79 (centre 8.825 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab79_bound = list(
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
    slab80_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 80 (centre 8.875 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab80_bound = list(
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
    slab81_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 81 (centre 8.925 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab81_bound = list(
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
    slab82_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 82 (centre 8.975 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab82_bound = list(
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
    slab83_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 83 (centre 9.025 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab83_bound = list(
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
    slab84_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 84 (centre 9.075 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab84_bound = list(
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
    slab85_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 85 (centre 9.125 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab85_bound = list(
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
    slab86_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 86 (centre 9.175 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab86_bound = list(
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
    slab87_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 87 (centre 9.225 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab87_bound = list(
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
    slab88_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 88 (centre 9.275 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab88_bound = list(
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
    slab89_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 89 (centre 9.325 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab89_bound = list(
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
    slab90_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 90 (centre 9.375 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab90_bound = list(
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
    slab91_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 91 (centre 9.425 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab91_bound = list(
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
    slab92_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 92 (centre 9.475 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab92_bound = list(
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
    slab93_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 93 (centre 9.525 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab93_bound = list(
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
    slab94_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 94 (centre 9.575 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab94_bound = list(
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
    slab95_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 95 (centre 9.625 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab95_bound = list(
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
    slab96_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 96 (centre 9.675 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab96_bound = list(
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
    slab97_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 97 (centre 9.725 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab97_bound = list(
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
    slab98_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 98 (centre 9.775 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab98_bound = list(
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
    slab99_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 99 (centre 9.825 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab99_bound = list(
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
    slab100_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 100 (centre 9.875 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab100_bound = list(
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
    slab101_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 101 (centre 9.925 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab101_bound = list(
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
    slab102_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 102 (centre 9.975 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tumor",
      verified = TRUE
    ),
    slab102_bound = list(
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
    slab103_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 103 (centre 10.02 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab103_bound = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 103 (centre 10.02 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab104_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 104 (centre 10.08 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab104_bound = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 104 (centre 10.08 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab105_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 105 (centre 10.12 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab105_bound = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 105 (centre 10.12 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab106_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 106 (centre 10.18 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab106_bound = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 106 (centre 10.18 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab107_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 107 (centre 10.22 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab107_bound = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 107 (centre 10.22 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab108_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 108 (centre 10.27 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab108_bound = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 108 (centre 10.27 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab109_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 109 (centre 10.33 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab109_bound = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 109 (centre 10.33 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab110_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 110 (centre 10.37 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab110_bound = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 110 (centre 10.37 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab111_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 111 (centre 10.43 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab111_bound = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 111 (centre 10.43 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab112_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 112 (centre 10.47 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab112_bound = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 112 (centre 10.47 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab113_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 113 (centre 10.55 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab113_bound = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 113 (centre 10.55 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab114_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 114 (centre 10.65 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab114_bound = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 114 (centre 10.65 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab115_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 115 (centre 10.75 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab115_bound = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 115 (centre 10.75 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab116_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 116 (centre 10.85 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab116_bound = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 116 (centre 10.85 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab117_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 117 (centre 10.95 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab117_bound = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 117 (centre 10.95 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab118_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 118 (centre 11.05 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab118_bound = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 118 (centre 11.05 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab119_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 119 (centre 11.15 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab119_bound = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 119 (centre 11.15 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab120_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 120 (centre 11.25 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab120_bound = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 120 (centre 11.25 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab121_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 121 (centre 11.35 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab121_bound = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 121 (centre 11.35 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab122_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 122 (centre 11.45 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab122_bound = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 122 (centre 11.45 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab123_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 123 (centre 11.62 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab123_bound = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 123 (centre 11.62 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab124_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 124 (centre 11.88 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab124_bound = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 124 (centre 11.88 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab125_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 125 (centre 12.12 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab125_bound = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 125 (centre 12.12 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab126_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 126 (centre 12.38 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab126_bound = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 126 (centre 12.38 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab127_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 127 (centre 12.62 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab127_bound = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 127 (centre 12.62 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab128_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 128 (centre 12.88 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab128_bound = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 128 (centre 12.88 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab129_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 129 (centre 13.12 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab129_bound = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 129 (centre 13.12 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab130_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 130 (centre 13.38 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab130_bound = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 130 (centre 13.38 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab131_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 131 (centre 13.75 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab131_bound = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 131 (centre 13.75 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab132_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 132 (centre 14.25 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab132_bound = list(
      analyte = "albumin-bound extracellular doxorubicin, radial shell 132 (centre 14.25 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab133_unbound = list(
      analyte = "free extracellular doxorubicin, radial shell 133 (centre 14.75 mm from the tumour centre)",
      units = "kg/m^3",
      specimen = "tissue",
      verified = TRUE
    ),
    slab133_bound = list(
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
    lkrel_fast <- fixed(log(1.8)); label("Burst-release rate constant k_f (1/h)") # Table 3 k_f = 5 x 10^-4 1/s = 1.8 1/h
    lkrel_slow <- fixed(log(0.018)); label("Sustained-release rate constant k_s (1/h)") # Table 3 k_s = 1-25 x 10^-6 1/s; Figure 10 / text value 5 x 10^-6 1/s = 0.018 1/h (also simulated: 0.0036 and 0.09 1/h)

    # Geometry (Model geometry section)
    f_radius_ablated <- fixed(0.9); label("Ablated fraction of the tumour radius (fraction)") # Model geometry: 90% ablated tumour (also 0.8, and 0 = no ablation)

    # Doxorubicin transport (Table 5; m^2/s, 1/s, m/s)
    d_ablated_unbound <- fixed(5.34e-10); label("Diffusivity of free doxorubicin in the ablated tumour D_a (m^2/s)") # Table 5 D_a free = 5.34 x 10^-10 m^2/s
    d_tumor_unbound <- fixed(3.40e-10); label("Diffusivity of free doxorubicin in the non-ablated tumour D_t (m^2/s)") # Table 5 D_t free = 3.40 x 10^-10 m^2/s
    d_normal_unbound <- fixed(1.58e-10); label("Diffusivity of free doxorubicin in normal tissue D_n (m^2/s)") # Table 5 D_n free = 1.58 x 10^-10 m^2/s
    d_ablated_bound <- fixed(13.95e-12); label("Diffusivity of albumin-bound doxorubicin in the ablated tumour D_a (m^2/s)") # Table 5 D_a bound = 13.95 x 10^-12 m^2/s
    d_tumor_bound <- fixed(8.89e-12); label("Diffusivity of albumin-bound doxorubicin in the non-ablated tumour D_t (m^2/s)") # Table 5 D_t bound = 8.89 x 10^-12 m^2/s
    d_normal_bound <- fixed(4.17e-12); label("Diffusivity of albumin-bound doxorubicin in normal tissue D_n (m^2/s)") # Table 5 D_n bound = 4.17 x 10^-12 m^2/s
    kbind_alb <- fixed(0.833); label("Doxorubicin-albumin association rate constant k_a (1/s)") # Table 5 k_a = 0.833 1/s
    kunbind_alb <- fixed(0.278); label("Doxorubicin-albumin dissociation rate constant k_d (1/s)") # Table 5 k_d = 0.278 1/s
    permeability_tumor_unbound <- fixed(1e-6); label("Microvascular permeability to free doxorubicin in tumour P_t (m/s)") # Table 5 P_t free = 1 x 10^-6 m/s
    permeability_normal_unbound <- fixed(3.33e-7); label("Microvascular permeability to free doxorubicin in normal tissue P_n (m/s)") # Table 5 P_n free = 3.33 x 10^-7 m/s
    permeability_tumor_bound <- fixed(7.8e-9); label("Microvascular permeability to bound doxorubicin in tumour P_t (m/s)") # Table 5 P_t bound = 7.8 x 10^-9 m/s
    permeability_normal_bound <- fixed(2.6e-9); label("Microvascular permeability to bound doxorubicin in normal tissue P_n (m/s)") # Table 5 P_n bound = 2.6 x 10^-9 m/s

    # Interstitial fluid transport (Table 4; SI units)
    sv_tum <- fixed(10000); label("Microvascular surface area per tissue volume in tumour S_v/V (1/m)") # Table 4 S_v/V tumour = 10,000 1/m
    sv_nor <- fixed(7000); label("Microvascular surface area per tissue volume in normal tissue S_v/V (1/m)") # Table 4 S_v/V normal = 7000 1/m
    lhydraulic_conductivity_tumor <- fixed(2.1e-11); label("Hydraulic conductivity of the tumour microvessel wall L_v (m/(Pa*s))") # Table 4 L_v tumour = 2.10 x 10^-11 m/(Pa s)
    hydraulic_conductivity_normal <- fixed(2.7e-12); label("Hydraulic conductivity of the normal-tissue microvessel wall L_v (m/(Pa*s))") # Table 4 L_v normal = 2.70 x 10^-12 m/(Pa s)
    lsv_nor <- fixed(4.17e-7); label("Lymphatic filtration coefficient of normal tissue L_l S_l/V (1/(Pa*s))") # Table 4 L_l S_l/V normal = 4.17 x 10^-7 1/(Pa s); tumour = 0
    khyd_tum <- fixed(3.1e-14); label("Interstitial hydraulic conductivity of tumour k (m^2/(Pa*s))") # Table 4 k tumour = 3.10 x 10^-14 m^2/(Pa s)
    khyd_nor <- fixed(6.4e-15); label("Interstitial hydraulic conductivity of normal tissue k (m^2/(Pa*s))") # Table 4 k normal = 6.40 x 10^-15 m^2/(Pa s)
    pressure_microvascular <- fixed(2080); label("Microvascular blood pressure P_v (Pa)") # Table 4 P_v = 2080 Pa (tumour and normal)
    oncotic_pressure_plasma <- fixed(2666); label("Plasma osmotic pressure pi_v (Pa)") # Table 4 pi_v = 2666 Pa (tumour and normal)
    oncotic_pressure_interstitium_tumor <- fixed(2000); label("Interstitial osmotic pressure in tumour pi_i (Pa)") # Table 4 pi_i tumour = 2000 Pa
    oncotic_pressure_interstitium_normal <- fixed(1333); label("Interstitial osmotic pressure in normal tissue pi_i (Pa)") # Table 4 pi_i normal = 1333 Pa
    reflection_vascular_tumor <- fixed(0.82); label("Osmotic reflection coefficient in tumour sigma (fraction)") # Table 4 sigma tumour = 0.82
    reflection_vascular_normal <- fixed(0.91); label("Osmotic reflection coefficient in normal tissue sigma (fraction)") # Table 4 sigma normal = 0.91
    pressure_lymphatic <- fixed(0); label("Intra-lymphatic hydrostatic pressure P_l (Pa)") # Table 4 P_l = 0 Pa
    pressure_interstitial_boundary <- fixed(0); label("Interstitial fluid pressure at the outer normal-tissue boundary P_inf (Pa)") # Eq. 28; value not printed, set to 0 Pa (= P_l); reproduces the Figure 3 mean pressures

    # Tumour cells (Table 2)
    vmax_cell <- fixed(4.67e-3); label("Maximum transmembrane transport rate V_max (ng/(s*10^5 cells))") # Table 2 V_max = 4.67 x 10^-3 ng/(s 10^5 cells)
    ke_cell <- fixed(2.19e-4); label("Extracellular half-saturation constant of influx k_e (kg/m^3)") # Table 2 k_e = 2.19 x 10^-4 kg/m3
    kc_cell <- fixed(1.37); label("Intracellular half-saturation constant of efflux k_c (ng/10^5 cells)") # Table 2 k_c = 1.37 ng/10^5 cells
    f_volume_extracellular <- fixed(0.4); label("Extracellular volume fraction phi_e (fraction)") # Table 2 phi_e = 0.4
    rbase_tumor_cell_density <- fixed(1e10); label("Initial tumour-cell density D_c0 (10^5 cells/m^3)") # Table 2 D_c0 = 1 x 10^10 10^5 cells/m3
    kgrow <- fixed(5.78e-6); label("Tumour-cell natural growth rate constant k_gr (1/s)") # Table 2 k_gr = 5.78 x 10^-6 1/s
    kdeath <- fixed(2.78e-6); label("Tumour-cell natural death rate constant k_dr (1/s)") # Table 2 k_dr = 2.78 x 10^-6 1/s
    kcrowd <- fixed(3e-16); label("Tumour-cell density saturation constant k_m (m^3/(s*10^5 cells))") # Table 2 k_m = 3 x 10^-16 m3/(s 10^5 cells)
    kkill <- fixed(1.67e-5); label("Maximal doxorubicin cell-kill rate k_max (1/s)") # Table 2 k_max = 1.67 x 10^-5 1/s
    ec50 <- fixed(0.5); label("Intracellular doxorubicin giving half-maximal kill EC50 (ng/10^5 cells)") # Table 2 EC50 = 0.5 ng/10^5 cells
  })
  model({

    # Implant: dual (burst + sustained) first-order release, Eq. 20-21
    krel_fast <- exp(lkrel_fast)
    krel_slow <- exp(lkrel_slow)
    frel <- expit(logitfrel)
    fdepot <- exp(lfdepot)
    d/dt(depot) <- -krel_fast * depot
    d/dt(depot2) <- -krel_slow * depot2
    f(depot) <- fdepot * frel
    f(depot2) <- fdepot * (1 - frel)
    release <- krel_fast * depot + krel_slow * depot2
    d/dt(released) <- release

    # Geometry (m): implant radius 1.5 mm, tumour radius 10 mm, normal rim 5 mm
    rtum <-        0.01
    rnor <-       0.015
    rin <- f_radius_ablated * rtum
    if (rin <      0.0015) rin <-      0.0015

    # Steady-state interstitial fluid pressure (Eq. 1-7, 23-28), closed form
    # of the spherically symmetric problem: u = r (P - Pe) obeys u'' = alpha^2 u.
    pe_tum <- pressure_microvascular - reflection_vascular_tumor * (oncotic_pressure_plasma - oncotic_pressure_interstitium_tumor)
    lvs_tum <- lhydraulic_conductivity_tumor * sv_tum
    lvs_nor <- hydraulic_conductivity_normal * sv_nor
    pe_nor <- (lvs_nor * (pressure_microvascular - reflection_vascular_normal * (oncotic_pressure_plasma - oncotic_pressure_interstitium_normal)) + lsv_nor * pressure_lymphatic) / (lvs_nor + lsv_nor)
    alp <- sqrt(lvs_tum / khyd_tum)
    bet <- sqrt((lvs_nor + lsv_nor) / khyd_nor)
    ea <- exp(-alp * (rtum - rin))
    eb <- exp(-bet * (rnor - rtum))
    gg <- ea * (alp * rin - 1) / (alp * rin + 1)
    m1 <- 1 + gg * ea
    m2 <- alp * (1 - gg * ea)
    c0 <- rnor * (pressure_interstitial_boundary - pe_nor)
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
    g_tumor_unbound <- permeability_tumor_unbound * sv_tum
    g_tumor_bound <- permeability_tumor_bound * sv_tum
    g_normal_unbound <- permeability_normal_unbound * sv_nor
    g_normal_bound <- permeability_normal_bound * sv_nor
    kecell <- ke_cell * f_volume_extracellular

    # Shell region indicators (ablated / viable tumour) and pressures
    abl1 <- 1 - (rin <   0.0015499)
    via1 <- 1 - abl1
    ut1 <- caa * exp(alp * (   0.001525 - rtum)) + cbb * exp(-alp * (   0.001525 - rin))
    ut01 <- caa * exp(alp * (rin - rtum)) + cbb
    prs1 <- pe_tum + via1 * ut1 /    0.001525 + abl1 * ut01 / rin
    df1 <- abl1 * d_ablated_unbound + via1 * d_tumor_unbound
    db1 <- abl1 * d_ablated_bound + via1 * d_tumor_bound
    abl2 <- 1 - (rin <   0.0015999)
    via2 <- 1 - abl2
    ut2 <- caa * exp(alp * (   0.001575 - rtum)) + cbb * exp(-alp * (   0.001575 - rin))
    ut02 <- caa * exp(alp * (rin - rtum)) + cbb
    prs2 <- pe_tum + via2 * ut2 /    0.001575 + abl2 * ut02 / rin
    df2 <- abl2 * d_ablated_unbound + via2 * d_tumor_unbound
    db2 <- abl2 * d_ablated_bound + via2 * d_tumor_bound
    abl3 <- 1 - (rin <   0.0016499)
    via3 <- 1 - abl3
    ut3 <- caa * exp(alp * (   0.001625 - rtum)) + cbb * exp(-alp * (   0.001625 - rin))
    ut03 <- caa * exp(alp * (rin - rtum)) + cbb
    prs3 <- pe_tum + via3 * ut3 /    0.001625 + abl3 * ut03 / rin
    df3 <- abl3 * d_ablated_unbound + via3 * d_tumor_unbound
    db3 <- abl3 * d_ablated_bound + via3 * d_tumor_bound
    abl4 <- 1 - (rin <   0.0016999)
    via4 <- 1 - abl4
    ut4 <- caa * exp(alp * (   0.001675 - rtum)) + cbb * exp(-alp * (   0.001675 - rin))
    ut04 <- caa * exp(alp * (rin - rtum)) + cbb
    prs4 <- pe_tum + via4 * ut4 /    0.001675 + abl4 * ut04 / rin
    df4 <- abl4 * d_ablated_unbound + via4 * d_tumor_unbound
    db4 <- abl4 * d_ablated_bound + via4 * d_tumor_bound
    abl5 <- 1 - (rin <   0.0017499)
    via5 <- 1 - abl5
    ut5 <- caa * exp(alp * (   0.001725 - rtum)) + cbb * exp(-alp * (   0.001725 - rin))
    ut05 <- caa * exp(alp * (rin - rtum)) + cbb
    prs5 <- pe_tum + via5 * ut5 /    0.001725 + abl5 * ut05 / rin
    df5 <- abl5 * d_ablated_unbound + via5 * d_tumor_unbound
    db5 <- abl5 * d_ablated_bound + via5 * d_tumor_bound
    abl6 <- 1 - (rin <   0.0017999)
    via6 <- 1 - abl6
    ut6 <- caa * exp(alp * (   0.001775 - rtum)) + cbb * exp(-alp * (   0.001775 - rin))
    ut06 <- caa * exp(alp * (rin - rtum)) + cbb
    prs6 <- pe_tum + via6 * ut6 /    0.001775 + abl6 * ut06 / rin
    df6 <- abl6 * d_ablated_unbound + via6 * d_tumor_unbound
    db6 <- abl6 * d_ablated_bound + via6 * d_tumor_bound
    abl7 <- 1 - (rin <   0.0018499)
    via7 <- 1 - abl7
    ut7 <- caa * exp(alp * (   0.001825 - rtum)) + cbb * exp(-alp * (   0.001825 - rin))
    ut07 <- caa * exp(alp * (rin - rtum)) + cbb
    prs7 <- pe_tum + via7 * ut7 /    0.001825 + abl7 * ut07 / rin
    df7 <- abl7 * d_ablated_unbound + via7 * d_tumor_unbound
    db7 <- abl7 * d_ablated_bound + via7 * d_tumor_bound
    abl8 <- 1 - (rin <   0.0018999)
    via8 <- 1 - abl8
    ut8 <- caa * exp(alp * (   0.001875 - rtum)) + cbb * exp(-alp * (   0.001875 - rin))
    ut08 <- caa * exp(alp * (rin - rtum)) + cbb
    prs8 <- pe_tum + via8 * ut8 /    0.001875 + abl8 * ut08 / rin
    df8 <- abl8 * d_ablated_unbound + via8 * d_tumor_unbound
    db8 <- abl8 * d_ablated_bound + via8 * d_tumor_bound
    abl9 <- 1 - (rin <   0.0019499)
    via9 <- 1 - abl9
    ut9 <- caa * exp(alp * (   0.001925 - rtum)) + cbb * exp(-alp * (   0.001925 - rin))
    ut09 <- caa * exp(alp * (rin - rtum)) + cbb
    prs9 <- pe_tum + via9 * ut9 /    0.001925 + abl9 * ut09 / rin
    df9 <- abl9 * d_ablated_unbound + via9 * d_tumor_unbound
    db9 <- abl9 * d_ablated_bound + via9 * d_tumor_bound
    abl10 <- 1 - (rin <   0.0019999)
    via10 <- 1 - abl10
    ut10 <- caa * exp(alp * (   0.001975 - rtum)) + cbb * exp(-alp * (   0.001975 - rin))
    ut010 <- caa * exp(alp * (rin - rtum)) + cbb
    prs10 <- pe_tum + via10 * ut10 /    0.001975 + abl10 * ut010 / rin
    df10 <- abl10 * d_ablated_unbound + via10 * d_tumor_unbound
    db10 <- abl10 * d_ablated_bound + via10 * d_tumor_bound
    abl11 <- 1 - (rin <   0.0020499)
    via11 <- 1 - abl11
    ut11 <- caa * exp(alp * (   0.002025 - rtum)) + cbb * exp(-alp * (   0.002025 - rin))
    ut011 <- caa * exp(alp * (rin - rtum)) + cbb
    prs11 <- pe_tum + via11 * ut11 /    0.002025 + abl11 * ut011 / rin
    df11 <- abl11 * d_ablated_unbound + via11 * d_tumor_unbound
    db11 <- abl11 * d_ablated_bound + via11 * d_tumor_bound
    abl12 <- 1 - (rin <   0.0020999)
    via12 <- 1 - abl12
    ut12 <- caa * exp(alp * (   0.002075 - rtum)) + cbb * exp(-alp * (   0.002075 - rin))
    ut012 <- caa * exp(alp * (rin - rtum)) + cbb
    prs12 <- pe_tum + via12 * ut12 /    0.002075 + abl12 * ut012 / rin
    df12 <- abl12 * d_ablated_unbound + via12 * d_tumor_unbound
    db12 <- abl12 * d_ablated_bound + via12 * d_tumor_bound
    abl13 <- 1 - (rin <   0.0021499)
    via13 <- 1 - abl13
    ut13 <- caa * exp(alp * (   0.002125 - rtum)) + cbb * exp(-alp * (   0.002125 - rin))
    ut013 <- caa * exp(alp * (rin - rtum)) + cbb
    prs13 <- pe_tum + via13 * ut13 /    0.002125 + abl13 * ut013 / rin
    df13 <- abl13 * d_ablated_unbound + via13 * d_tumor_unbound
    db13 <- abl13 * d_ablated_bound + via13 * d_tumor_bound
    abl14 <- 1 - (rin <   0.0021999)
    via14 <- 1 - abl14
    ut14 <- caa * exp(alp * (   0.002175 - rtum)) + cbb * exp(-alp * (   0.002175 - rin))
    ut014 <- caa * exp(alp * (rin - rtum)) + cbb
    prs14 <- pe_tum + via14 * ut14 /    0.002175 + abl14 * ut014 / rin
    df14 <- abl14 * d_ablated_unbound + via14 * d_tumor_unbound
    db14 <- abl14 * d_ablated_bound + via14 * d_tumor_bound
    abl15 <- 1 - (rin <   0.0022499)
    via15 <- 1 - abl15
    ut15 <- caa * exp(alp * (   0.002225 - rtum)) + cbb * exp(-alp * (   0.002225 - rin))
    ut015 <- caa * exp(alp * (rin - rtum)) + cbb
    prs15 <- pe_tum + via15 * ut15 /    0.002225 + abl15 * ut015 / rin
    df15 <- abl15 * d_ablated_unbound + via15 * d_tumor_unbound
    db15 <- abl15 * d_ablated_bound + via15 * d_tumor_bound
    abl16 <- 1 - (rin <   0.0022999)
    via16 <- 1 - abl16
    ut16 <- caa * exp(alp * (   0.002275 - rtum)) + cbb * exp(-alp * (   0.002275 - rin))
    ut016 <- caa * exp(alp * (rin - rtum)) + cbb
    prs16 <- pe_tum + via16 * ut16 /    0.002275 + abl16 * ut016 / rin
    df16 <- abl16 * d_ablated_unbound + via16 * d_tumor_unbound
    db16 <- abl16 * d_ablated_bound + via16 * d_tumor_bound
    abl17 <- 1 - (rin <   0.0023499)
    via17 <- 1 - abl17
    ut17 <- caa * exp(alp * (   0.002325 - rtum)) + cbb * exp(-alp * (   0.002325 - rin))
    ut017 <- caa * exp(alp * (rin - rtum)) + cbb
    prs17 <- pe_tum + via17 * ut17 /    0.002325 + abl17 * ut017 / rin
    df17 <- abl17 * d_ablated_unbound + via17 * d_tumor_unbound
    db17 <- abl17 * d_ablated_bound + via17 * d_tumor_bound
    abl18 <- 1 - (rin <   0.0023999)
    via18 <- 1 - abl18
    ut18 <- caa * exp(alp * (   0.002375 - rtum)) + cbb * exp(-alp * (   0.002375 - rin))
    ut018 <- caa * exp(alp * (rin - rtum)) + cbb
    prs18 <- pe_tum + via18 * ut18 /    0.002375 + abl18 * ut018 / rin
    df18 <- abl18 * d_ablated_unbound + via18 * d_tumor_unbound
    db18 <- abl18 * d_ablated_bound + via18 * d_tumor_bound
    abl19 <- 1 - (rin <   0.0024499)
    via19 <- 1 - abl19
    ut19 <- caa * exp(alp * (   0.002425 - rtum)) + cbb * exp(-alp * (   0.002425 - rin))
    ut019 <- caa * exp(alp * (rin - rtum)) + cbb
    prs19 <- pe_tum + via19 * ut19 /    0.002425 + abl19 * ut019 / rin
    df19 <- abl19 * d_ablated_unbound + via19 * d_tumor_unbound
    db19 <- abl19 * d_ablated_bound + via19 * d_tumor_bound
    abl20 <- 1 - (rin <   0.0024999)
    via20 <- 1 - abl20
    ut20 <- caa * exp(alp * (   0.002475 - rtum)) + cbb * exp(-alp * (   0.002475 - rin))
    ut020 <- caa * exp(alp * (rin - rtum)) + cbb
    prs20 <- pe_tum + via20 * ut20 /    0.002475 + abl20 * ut020 / rin
    df20 <- abl20 * d_ablated_unbound + via20 * d_tumor_unbound
    db20 <- abl20 * d_ablated_bound + via20 * d_tumor_bound
    abl21 <- 1 - (rin <   0.0025999)
    via21 <- 1 - abl21
    ut21 <- caa * exp(alp * (    0.00255 - rtum)) + cbb * exp(-alp * (    0.00255 - rin))
    ut021 <- caa * exp(alp * (rin - rtum)) + cbb
    prs21 <- pe_tum + via21 * ut21 /     0.00255 + abl21 * ut021 / rin
    df21 <- abl21 * d_ablated_unbound + via21 * d_tumor_unbound
    db21 <- abl21 * d_ablated_bound + via21 * d_tumor_bound
    abl22 <- 1 - (rin <   0.0026999)
    via22 <- 1 - abl22
    ut22 <- caa * exp(alp * (    0.00265 - rtum)) + cbb * exp(-alp * (    0.00265 - rin))
    ut022 <- caa * exp(alp * (rin - rtum)) + cbb
    prs22 <- pe_tum + via22 * ut22 /     0.00265 + abl22 * ut022 / rin
    df22 <- abl22 * d_ablated_unbound + via22 * d_tumor_unbound
    db22 <- abl22 * d_ablated_bound + via22 * d_tumor_bound
    abl23 <- 1 - (rin <   0.0027999)
    via23 <- 1 - abl23
    ut23 <- caa * exp(alp * (    0.00275 - rtum)) + cbb * exp(-alp * (    0.00275 - rin))
    ut023 <- caa * exp(alp * (rin - rtum)) + cbb
    prs23 <- pe_tum + via23 * ut23 /     0.00275 + abl23 * ut023 / rin
    df23 <- abl23 * d_ablated_unbound + via23 * d_tumor_unbound
    db23 <- abl23 * d_ablated_bound + via23 * d_tumor_bound
    abl24 <- 1 - (rin <   0.0028999)
    via24 <- 1 - abl24
    ut24 <- caa * exp(alp * (    0.00285 - rtum)) + cbb * exp(-alp * (    0.00285 - rin))
    ut024 <- caa * exp(alp * (rin - rtum)) + cbb
    prs24 <- pe_tum + via24 * ut24 /     0.00285 + abl24 * ut024 / rin
    df24 <- abl24 * d_ablated_unbound + via24 * d_tumor_unbound
    db24 <- abl24 * d_ablated_bound + via24 * d_tumor_bound
    abl25 <- 1 - (rin <   0.0029999)
    via25 <- 1 - abl25
    ut25 <- caa * exp(alp * (    0.00295 - rtum)) + cbb * exp(-alp * (    0.00295 - rin))
    ut025 <- caa * exp(alp * (rin - rtum)) + cbb
    prs25 <- pe_tum + via25 * ut25 /     0.00295 + abl25 * ut025 / rin
    df25 <- abl25 * d_ablated_unbound + via25 * d_tumor_unbound
    db25 <- abl25 * d_ablated_bound + via25 * d_tumor_bound
    abl26 <- 1 - (rin <   0.0030999)
    via26 <- 1 - abl26
    ut26 <- caa * exp(alp * (    0.00305 - rtum)) + cbb * exp(-alp * (    0.00305 - rin))
    ut026 <- caa * exp(alp * (rin - rtum)) + cbb
    prs26 <- pe_tum + via26 * ut26 /     0.00305 + abl26 * ut026 / rin
    df26 <- abl26 * d_ablated_unbound + via26 * d_tumor_unbound
    db26 <- abl26 * d_ablated_bound + via26 * d_tumor_bound
    abl27 <- 1 - (rin <   0.0031999)
    via27 <- 1 - abl27
    ut27 <- caa * exp(alp * (    0.00315 - rtum)) + cbb * exp(-alp * (    0.00315 - rin))
    ut027 <- caa * exp(alp * (rin - rtum)) + cbb
    prs27 <- pe_tum + via27 * ut27 /     0.00315 + abl27 * ut027 / rin
    df27 <- abl27 * d_ablated_unbound + via27 * d_tumor_unbound
    db27 <- abl27 * d_ablated_bound + via27 * d_tumor_bound
    abl28 <- 1 - (rin <   0.0032999)
    via28 <- 1 - abl28
    ut28 <- caa * exp(alp * (    0.00325 - rtum)) + cbb * exp(-alp * (    0.00325 - rin))
    ut028 <- caa * exp(alp * (rin - rtum)) + cbb
    prs28 <- pe_tum + via28 * ut28 /     0.00325 + abl28 * ut028 / rin
    df28 <- abl28 * d_ablated_unbound + via28 * d_tumor_unbound
    db28 <- abl28 * d_ablated_bound + via28 * d_tumor_bound
    abl29 <- 1 - (rin <   0.0033999)
    via29 <- 1 - abl29
    ut29 <- caa * exp(alp * (    0.00335 - rtum)) + cbb * exp(-alp * (    0.00335 - rin))
    ut029 <- caa * exp(alp * (rin - rtum)) + cbb
    prs29 <- pe_tum + via29 * ut29 /     0.00335 + abl29 * ut029 / rin
    df29 <- abl29 * d_ablated_unbound + via29 * d_tumor_unbound
    db29 <- abl29 * d_ablated_bound + via29 * d_tumor_bound
    abl30 <- 1 - (rin <   0.0034999)
    via30 <- 1 - abl30
    ut30 <- caa * exp(alp * (    0.00345 - rtum)) + cbb * exp(-alp * (    0.00345 - rin))
    ut030 <- caa * exp(alp * (rin - rtum)) + cbb
    prs30 <- pe_tum + via30 * ut30 /     0.00345 + abl30 * ut030 / rin
    df30 <- abl30 * d_ablated_unbound + via30 * d_tumor_unbound
    db30 <- abl30 * d_ablated_bound + via30 * d_tumor_bound
    abl31 <- 1 - (rin <   0.0037499)
    via31 <- 1 - abl31
    ut31 <- caa * exp(alp * (   0.003625 - rtum)) + cbb * exp(-alp * (   0.003625 - rin))
    ut031 <- caa * exp(alp * (rin - rtum)) + cbb
    prs31 <- pe_tum + via31 * ut31 /    0.003625 + abl31 * ut031 / rin
    df31 <- abl31 * d_ablated_unbound + via31 * d_tumor_unbound
    db31 <- abl31 * d_ablated_bound + via31 * d_tumor_bound
    abl32 <- 1 - (rin <   0.0039999)
    via32 <- 1 - abl32
    ut32 <- caa * exp(alp * (   0.003875 - rtum)) + cbb * exp(-alp * (   0.003875 - rin))
    ut032 <- caa * exp(alp * (rin - rtum)) + cbb
    prs32 <- pe_tum + via32 * ut32 /    0.003875 + abl32 * ut032 / rin
    df32 <- abl32 * d_ablated_unbound + via32 * d_tumor_unbound
    db32 <- abl32 * d_ablated_bound + via32 * d_tumor_bound
    abl33 <- 1 - (rin <   0.0042499)
    via33 <- 1 - abl33
    ut33 <- caa * exp(alp * (   0.004125 - rtum)) + cbb * exp(-alp * (   0.004125 - rin))
    ut033 <- caa * exp(alp * (rin - rtum)) + cbb
    prs33 <- pe_tum + via33 * ut33 /    0.004125 + abl33 * ut033 / rin
    df33 <- abl33 * d_ablated_unbound + via33 * d_tumor_unbound
    db33 <- abl33 * d_ablated_bound + via33 * d_tumor_bound
    abl34 <- 1 - (rin <   0.0044999)
    via34 <- 1 - abl34
    ut34 <- caa * exp(alp * (   0.004375 - rtum)) + cbb * exp(-alp * (   0.004375 - rin))
    ut034 <- caa * exp(alp * (rin - rtum)) + cbb
    prs34 <- pe_tum + via34 * ut34 /    0.004375 + abl34 * ut034 / rin
    df34 <- abl34 * d_ablated_unbound + via34 * d_tumor_unbound
    db34 <- abl34 * d_ablated_bound + via34 * d_tumor_bound
    abl35 <- 1 - (rin <   0.0047499)
    via35 <- 1 - abl35
    ut35 <- caa * exp(alp * (   0.004625 - rtum)) + cbb * exp(-alp * (   0.004625 - rin))
    ut035 <- caa * exp(alp * (rin - rtum)) + cbb
    prs35 <- pe_tum + via35 * ut35 /    0.004625 + abl35 * ut035 / rin
    df35 <- abl35 * d_ablated_unbound + via35 * d_tumor_unbound
    db35 <- abl35 * d_ablated_bound + via35 * d_tumor_bound
    abl36 <- 1 - (rin <   0.0049999)
    via36 <- 1 - abl36
    ut36 <- caa * exp(alp * (   0.004875 - rtum)) + cbb * exp(-alp * (   0.004875 - rin))
    ut036 <- caa * exp(alp * (rin - rtum)) + cbb
    prs36 <- pe_tum + via36 * ut36 /    0.004875 + abl36 * ut036 / rin
    df36 <- abl36 * d_ablated_unbound + via36 * d_tumor_unbound
    db36 <- abl36 * d_ablated_bound + via36 * d_tumor_bound
    abl37 <- 1 - (rin <   0.0052499)
    via37 <- 1 - abl37
    ut37 <- caa * exp(alp * (   0.005125 - rtum)) + cbb * exp(-alp * (   0.005125 - rin))
    ut037 <- caa * exp(alp * (rin - rtum)) + cbb
    prs37 <- pe_tum + via37 * ut37 /    0.005125 + abl37 * ut037 / rin
    df37 <- abl37 * d_ablated_unbound + via37 * d_tumor_unbound
    db37 <- abl37 * d_ablated_bound + via37 * d_tumor_bound
    abl38 <- 1 - (rin <   0.0054999)
    via38 <- 1 - abl38
    ut38 <- caa * exp(alp * (   0.005375 - rtum)) + cbb * exp(-alp * (   0.005375 - rin))
    ut038 <- caa * exp(alp * (rin - rtum)) + cbb
    prs38 <- pe_tum + via38 * ut38 /    0.005375 + abl38 * ut038 / rin
    df38 <- abl38 * d_ablated_unbound + via38 * d_tumor_unbound
    db38 <- abl38 * d_ablated_bound + via38 * d_tumor_bound
    abl39 <- 1 - (rin <   0.0057499)
    via39 <- 1 - abl39
    ut39 <- caa * exp(alp * (   0.005625 - rtum)) + cbb * exp(-alp * (   0.005625 - rin))
    ut039 <- caa * exp(alp * (rin - rtum)) + cbb
    prs39 <- pe_tum + via39 * ut39 /    0.005625 + abl39 * ut039 / rin
    df39 <- abl39 * d_ablated_unbound + via39 * d_tumor_unbound
    db39 <- abl39 * d_ablated_bound + via39 * d_tumor_bound
    abl40 <- 1 - (rin <   0.0059999)
    via40 <- 1 - abl40
    ut40 <- caa * exp(alp * (   0.005875 - rtum)) + cbb * exp(-alp * (   0.005875 - rin))
    ut040 <- caa * exp(alp * (rin - rtum)) + cbb
    prs40 <- pe_tum + via40 * ut40 /    0.005875 + abl40 * ut040 / rin
    df40 <- abl40 * d_ablated_unbound + via40 * d_tumor_unbound
    db40 <- abl40 * d_ablated_bound + via40 * d_tumor_bound
    abl41 <- 1 - (rin <   0.0062499)
    via41 <- 1 - abl41
    ut41 <- caa * exp(alp * (   0.006125 - rtum)) + cbb * exp(-alp * (   0.006125 - rin))
    ut041 <- caa * exp(alp * (rin - rtum)) + cbb
    prs41 <- pe_tum + via41 * ut41 /    0.006125 + abl41 * ut041 / rin
    df41 <- abl41 * d_ablated_unbound + via41 * d_tumor_unbound
    db41 <- abl41 * d_ablated_bound + via41 * d_tumor_bound
    abl42 <- 1 - (rin <   0.0064999)
    via42 <- 1 - abl42
    ut42 <- caa * exp(alp * (   0.006375 - rtum)) + cbb * exp(-alp * (   0.006375 - rin))
    ut042 <- caa * exp(alp * (rin - rtum)) + cbb
    prs42 <- pe_tum + via42 * ut42 /    0.006375 + abl42 * ut042 / rin
    df42 <- abl42 * d_ablated_unbound + via42 * d_tumor_unbound
    db42 <- abl42 * d_ablated_bound + via42 * d_tumor_bound
    abl43 <- 1 - (rin <   0.0065999)
    via43 <- 1 - abl43
    ut43 <- caa * exp(alp * (    0.00655 - rtum)) + cbb * exp(-alp * (    0.00655 - rin))
    ut043 <- caa * exp(alp * (rin - rtum)) + cbb
    prs43 <- pe_tum + via43 * ut43 /     0.00655 + abl43 * ut043 / rin
    df43 <- abl43 * d_ablated_unbound + via43 * d_tumor_unbound
    db43 <- abl43 * d_ablated_bound + via43 * d_tumor_bound
    abl44 <- 1 - (rin <   0.0066999)
    via44 <- 1 - abl44
    ut44 <- caa * exp(alp * (    0.00665 - rtum)) + cbb * exp(-alp * (    0.00665 - rin))
    ut044 <- caa * exp(alp * (rin - rtum)) + cbb
    prs44 <- pe_tum + via44 * ut44 /     0.00665 + abl44 * ut044 / rin
    df44 <- abl44 * d_ablated_unbound + via44 * d_tumor_unbound
    db44 <- abl44 * d_ablated_bound + via44 * d_tumor_bound
    abl45 <- 1 - (rin <   0.0067999)
    via45 <- 1 - abl45
    ut45 <- caa * exp(alp * (    0.00675 - rtum)) + cbb * exp(-alp * (    0.00675 - rin))
    ut045 <- caa * exp(alp * (rin - rtum)) + cbb
    prs45 <- pe_tum + via45 * ut45 /     0.00675 + abl45 * ut045 / rin
    df45 <- abl45 * d_ablated_unbound + via45 * d_tumor_unbound
    db45 <- abl45 * d_ablated_bound + via45 * d_tumor_bound
    abl46 <- 1 - (rin <   0.0068999)
    via46 <- 1 - abl46
    ut46 <- caa * exp(alp * (    0.00685 - rtum)) + cbb * exp(-alp * (    0.00685 - rin))
    ut046 <- caa * exp(alp * (rin - rtum)) + cbb
    prs46 <- pe_tum + via46 * ut46 /     0.00685 + abl46 * ut046 / rin
    df46 <- abl46 * d_ablated_unbound + via46 * d_tumor_unbound
    db46 <- abl46 * d_ablated_bound + via46 * d_tumor_bound
    abl47 <- 1 - (rin <   0.0069999)
    via47 <- 1 - abl47
    ut47 <- caa * exp(alp * (    0.00695 - rtum)) + cbb * exp(-alp * (    0.00695 - rin))
    ut047 <- caa * exp(alp * (rin - rtum)) + cbb
    prs47 <- pe_tum + via47 * ut47 /     0.00695 + abl47 * ut047 / rin
    df47 <- abl47 * d_ablated_unbound + via47 * d_tumor_unbound
    db47 <- abl47 * d_ablated_bound + via47 * d_tumor_bound
    abl48 <- 1 - (rin <   0.0070999)
    via48 <- 1 - abl48
    ut48 <- caa * exp(alp * (    0.00705 - rtum)) + cbb * exp(-alp * (    0.00705 - rin))
    ut048 <- caa * exp(alp * (rin - rtum)) + cbb
    prs48 <- pe_tum + via48 * ut48 /     0.00705 + abl48 * ut048 / rin
    df48 <- abl48 * d_ablated_unbound + via48 * d_tumor_unbound
    db48 <- abl48 * d_ablated_bound + via48 * d_tumor_bound
    abl49 <- 1 - (rin <   0.0071999)
    via49 <- 1 - abl49
    ut49 <- caa * exp(alp * (    0.00715 - rtum)) + cbb * exp(-alp * (    0.00715 - rin))
    ut049 <- caa * exp(alp * (rin - rtum)) + cbb
    prs49 <- pe_tum + via49 * ut49 /     0.00715 + abl49 * ut049 / rin
    df49 <- abl49 * d_ablated_unbound + via49 * d_tumor_unbound
    db49 <- abl49 * d_ablated_bound + via49 * d_tumor_bound
    abl50 <- 1 - (rin <   0.0072999)
    via50 <- 1 - abl50
    ut50 <- caa * exp(alp * (    0.00725 - rtum)) + cbb * exp(-alp * (    0.00725 - rin))
    ut050 <- caa * exp(alp * (rin - rtum)) + cbb
    prs50 <- pe_tum + via50 * ut50 /     0.00725 + abl50 * ut050 / rin
    df50 <- abl50 * d_ablated_unbound + via50 * d_tumor_unbound
    db50 <- abl50 * d_ablated_bound + via50 * d_tumor_bound
    abl51 <- 1 - (rin <   0.0073999)
    via51 <- 1 - abl51
    ut51 <- caa * exp(alp * (    0.00735 - rtum)) + cbb * exp(-alp * (    0.00735 - rin))
    ut051 <- caa * exp(alp * (rin - rtum)) + cbb
    prs51 <- pe_tum + via51 * ut51 /     0.00735 + abl51 * ut051 / rin
    df51 <- abl51 * d_ablated_unbound + via51 * d_tumor_unbound
    db51 <- abl51 * d_ablated_bound + via51 * d_tumor_bound
    abl52 <- 1 - (rin <   0.0074999)
    via52 <- 1 - abl52
    ut52 <- caa * exp(alp * (    0.00745 - rtum)) + cbb * exp(-alp * (    0.00745 - rin))
    ut052 <- caa * exp(alp * (rin - rtum)) + cbb
    prs52 <- pe_tum + via52 * ut52 /     0.00745 + abl52 * ut052 / rin
    df52 <- abl52 * d_ablated_unbound + via52 * d_tumor_unbound
    db52 <- abl52 * d_ablated_bound + via52 * d_tumor_bound
    abl53 <- 1 - (rin <   0.0075499)
    via53 <- 1 - abl53
    ut53 <- caa * exp(alp * (   0.007525 - rtum)) + cbb * exp(-alp * (   0.007525 - rin))
    ut053 <- caa * exp(alp * (rin - rtum)) + cbb
    prs53 <- pe_tum + via53 * ut53 /    0.007525 + abl53 * ut053 / rin
    df53 <- abl53 * d_ablated_unbound + via53 * d_tumor_unbound
    db53 <- abl53 * d_ablated_bound + via53 * d_tumor_bound
    abl54 <- 1 - (rin <   0.0075999)
    via54 <- 1 - abl54
    ut54 <- caa * exp(alp * (   0.007575 - rtum)) + cbb * exp(-alp * (   0.007575 - rin))
    ut054 <- caa * exp(alp * (rin - rtum)) + cbb
    prs54 <- pe_tum + via54 * ut54 /    0.007575 + abl54 * ut054 / rin
    df54 <- abl54 * d_ablated_unbound + via54 * d_tumor_unbound
    db54 <- abl54 * d_ablated_bound + via54 * d_tumor_bound
    abl55 <- 1 - (rin <   0.0076499)
    via55 <- 1 - abl55
    ut55 <- caa * exp(alp * (   0.007625 - rtum)) + cbb * exp(-alp * (   0.007625 - rin))
    ut055 <- caa * exp(alp * (rin - rtum)) + cbb
    prs55 <- pe_tum + via55 * ut55 /    0.007625 + abl55 * ut055 / rin
    df55 <- abl55 * d_ablated_unbound + via55 * d_tumor_unbound
    db55 <- abl55 * d_ablated_bound + via55 * d_tumor_bound
    abl56 <- 1 - (rin <   0.0076999)
    via56 <- 1 - abl56
    ut56 <- caa * exp(alp * (   0.007675 - rtum)) + cbb * exp(-alp * (   0.007675 - rin))
    ut056 <- caa * exp(alp * (rin - rtum)) + cbb
    prs56 <- pe_tum + via56 * ut56 /    0.007675 + abl56 * ut056 / rin
    df56 <- abl56 * d_ablated_unbound + via56 * d_tumor_unbound
    db56 <- abl56 * d_ablated_bound + via56 * d_tumor_bound
    abl57 <- 1 - (rin <   0.0077499)
    via57 <- 1 - abl57
    ut57 <- caa * exp(alp * (   0.007725 - rtum)) + cbb * exp(-alp * (   0.007725 - rin))
    ut057 <- caa * exp(alp * (rin - rtum)) + cbb
    prs57 <- pe_tum + via57 * ut57 /    0.007725 + abl57 * ut057 / rin
    df57 <- abl57 * d_ablated_unbound + via57 * d_tumor_unbound
    db57 <- abl57 * d_ablated_bound + via57 * d_tumor_bound
    abl58 <- 1 - (rin <   0.0077999)
    via58 <- 1 - abl58
    ut58 <- caa * exp(alp * (   0.007775 - rtum)) + cbb * exp(-alp * (   0.007775 - rin))
    ut058 <- caa * exp(alp * (rin - rtum)) + cbb
    prs58 <- pe_tum + via58 * ut58 /    0.007775 + abl58 * ut058 / rin
    df58 <- abl58 * d_ablated_unbound + via58 * d_tumor_unbound
    db58 <- abl58 * d_ablated_bound + via58 * d_tumor_bound
    abl59 <- 1 - (rin <   0.0078499)
    via59 <- 1 - abl59
    ut59 <- caa * exp(alp * (   0.007825 - rtum)) + cbb * exp(-alp * (   0.007825 - rin))
    ut059 <- caa * exp(alp * (rin - rtum)) + cbb
    prs59 <- pe_tum + via59 * ut59 /    0.007825 + abl59 * ut059 / rin
    df59 <- abl59 * d_ablated_unbound + via59 * d_tumor_unbound
    db59 <- abl59 * d_ablated_bound + via59 * d_tumor_bound
    abl60 <- 1 - (rin <   0.0078999)
    via60 <- 1 - abl60
    ut60 <- caa * exp(alp * (   0.007875 - rtum)) + cbb * exp(-alp * (   0.007875 - rin))
    ut060 <- caa * exp(alp * (rin - rtum)) + cbb
    prs60 <- pe_tum + via60 * ut60 /    0.007875 + abl60 * ut060 / rin
    df60 <- abl60 * d_ablated_unbound + via60 * d_tumor_unbound
    db60 <- abl60 * d_ablated_bound + via60 * d_tumor_bound
    abl61 <- 1 - (rin <   0.0079499)
    via61 <- 1 - abl61
    ut61 <- caa * exp(alp * (   0.007925 - rtum)) + cbb * exp(-alp * (   0.007925 - rin))
    ut061 <- caa * exp(alp * (rin - rtum)) + cbb
    prs61 <- pe_tum + via61 * ut61 /    0.007925 + abl61 * ut061 / rin
    df61 <- abl61 * d_ablated_unbound + via61 * d_tumor_unbound
    db61 <- abl61 * d_ablated_bound + via61 * d_tumor_bound
    abl62 <- 1 - (rin <   0.0079999)
    via62 <- 1 - abl62
    ut62 <- caa * exp(alp * (   0.007975 - rtum)) + cbb * exp(-alp * (   0.007975 - rin))
    ut062 <- caa * exp(alp * (rin - rtum)) + cbb
    prs62 <- pe_tum + via62 * ut62 /    0.007975 + abl62 * ut062 / rin
    df62 <- abl62 * d_ablated_unbound + via62 * d_tumor_unbound
    db62 <- abl62 * d_ablated_bound + via62 * d_tumor_bound
    abl63 <- 1 - (rin <   0.0080499)
    via63 <- 1 - abl63
    ut63 <- caa * exp(alp * (   0.008025 - rtum)) + cbb * exp(-alp * (   0.008025 - rin))
    ut063 <- caa * exp(alp * (rin - rtum)) + cbb
    prs63 <- pe_tum + via63 * ut63 /    0.008025 + abl63 * ut063 / rin
    df63 <- abl63 * d_ablated_unbound + via63 * d_tumor_unbound
    db63 <- abl63 * d_ablated_bound + via63 * d_tumor_bound
    abl64 <- 1 - (rin <   0.0080999)
    via64 <- 1 - abl64
    ut64 <- caa * exp(alp * (   0.008075 - rtum)) + cbb * exp(-alp * (   0.008075 - rin))
    ut064 <- caa * exp(alp * (rin - rtum)) + cbb
    prs64 <- pe_tum + via64 * ut64 /    0.008075 + abl64 * ut064 / rin
    df64 <- abl64 * d_ablated_unbound + via64 * d_tumor_unbound
    db64 <- abl64 * d_ablated_bound + via64 * d_tumor_bound
    abl65 <- 1 - (rin <   0.0081499)
    via65 <- 1 - abl65
    ut65 <- caa * exp(alp * (   0.008125 - rtum)) + cbb * exp(-alp * (   0.008125 - rin))
    ut065 <- caa * exp(alp * (rin - rtum)) + cbb
    prs65 <- pe_tum + via65 * ut65 /    0.008125 + abl65 * ut065 / rin
    df65 <- abl65 * d_ablated_unbound + via65 * d_tumor_unbound
    db65 <- abl65 * d_ablated_bound + via65 * d_tumor_bound
    abl66 <- 1 - (rin <   0.0081999)
    via66 <- 1 - abl66
    ut66 <- caa * exp(alp * (   0.008175 - rtum)) + cbb * exp(-alp * (   0.008175 - rin))
    ut066 <- caa * exp(alp * (rin - rtum)) + cbb
    prs66 <- pe_tum + via66 * ut66 /    0.008175 + abl66 * ut066 / rin
    df66 <- abl66 * d_ablated_unbound + via66 * d_tumor_unbound
    db66 <- abl66 * d_ablated_bound + via66 * d_tumor_bound
    abl67 <- 1 - (rin <   0.0082499)
    via67 <- 1 - abl67
    ut67 <- caa * exp(alp * (   0.008225 - rtum)) + cbb * exp(-alp * (   0.008225 - rin))
    ut067 <- caa * exp(alp * (rin - rtum)) + cbb
    prs67 <- pe_tum + via67 * ut67 /    0.008225 + abl67 * ut067 / rin
    df67 <- abl67 * d_ablated_unbound + via67 * d_tumor_unbound
    db67 <- abl67 * d_ablated_bound + via67 * d_tumor_bound
    abl68 <- 1 - (rin <   0.0082999)
    via68 <- 1 - abl68
    ut68 <- caa * exp(alp * (   0.008275 - rtum)) + cbb * exp(-alp * (   0.008275 - rin))
    ut068 <- caa * exp(alp * (rin - rtum)) + cbb
    prs68 <- pe_tum + via68 * ut68 /    0.008275 + abl68 * ut068 / rin
    df68 <- abl68 * d_ablated_unbound + via68 * d_tumor_unbound
    db68 <- abl68 * d_ablated_bound + via68 * d_tumor_bound
    abl69 <- 1 - (rin <   0.0083499)
    via69 <- 1 - abl69
    ut69 <- caa * exp(alp * (   0.008325 - rtum)) + cbb * exp(-alp * (   0.008325 - rin))
    ut069 <- caa * exp(alp * (rin - rtum)) + cbb
    prs69 <- pe_tum + via69 * ut69 /    0.008325 + abl69 * ut069 / rin
    df69 <- abl69 * d_ablated_unbound + via69 * d_tumor_unbound
    db69 <- abl69 * d_ablated_bound + via69 * d_tumor_bound
    abl70 <- 1 - (rin <   0.0083999)
    via70 <- 1 - abl70
    ut70 <- caa * exp(alp * (   0.008375 - rtum)) + cbb * exp(-alp * (   0.008375 - rin))
    ut070 <- caa * exp(alp * (rin - rtum)) + cbb
    prs70 <- pe_tum + via70 * ut70 /    0.008375 + abl70 * ut070 / rin
    df70 <- abl70 * d_ablated_unbound + via70 * d_tumor_unbound
    db70 <- abl70 * d_ablated_bound + via70 * d_tumor_bound
    abl71 <- 1 - (rin <   0.0084499)
    via71 <- 1 - abl71
    ut71 <- caa * exp(alp * (   0.008425 - rtum)) + cbb * exp(-alp * (   0.008425 - rin))
    ut071 <- caa * exp(alp * (rin - rtum)) + cbb
    prs71 <- pe_tum + via71 * ut71 /    0.008425 + abl71 * ut071 / rin
    df71 <- abl71 * d_ablated_unbound + via71 * d_tumor_unbound
    db71 <- abl71 * d_ablated_bound + via71 * d_tumor_bound
    abl72 <- 1 - (rin <   0.0084999)
    via72 <- 1 - abl72
    ut72 <- caa * exp(alp * (   0.008475 - rtum)) + cbb * exp(-alp * (   0.008475 - rin))
    ut072 <- caa * exp(alp * (rin - rtum)) + cbb
    prs72 <- pe_tum + via72 * ut72 /    0.008475 + abl72 * ut072 / rin
    df72 <- abl72 * d_ablated_unbound + via72 * d_tumor_unbound
    db72 <- abl72 * d_ablated_bound + via72 * d_tumor_bound
    abl73 <- 1 - (rin <   0.0085499)
    via73 <- 1 - abl73
    ut73 <- caa * exp(alp * (   0.008525 - rtum)) + cbb * exp(-alp * (   0.008525 - rin))
    ut073 <- caa * exp(alp * (rin - rtum)) + cbb
    prs73 <- pe_tum + via73 * ut73 /    0.008525 + abl73 * ut073 / rin
    df73 <- abl73 * d_ablated_unbound + via73 * d_tumor_unbound
    db73 <- abl73 * d_ablated_bound + via73 * d_tumor_bound
    abl74 <- 1 - (rin <   0.0085999)
    via74 <- 1 - abl74
    ut74 <- caa * exp(alp * (   0.008575 - rtum)) + cbb * exp(-alp * (   0.008575 - rin))
    ut074 <- caa * exp(alp * (rin - rtum)) + cbb
    prs74 <- pe_tum + via74 * ut74 /    0.008575 + abl74 * ut074 / rin
    df74 <- abl74 * d_ablated_unbound + via74 * d_tumor_unbound
    db74 <- abl74 * d_ablated_bound + via74 * d_tumor_bound
    abl75 <- 1 - (rin <   0.0086499)
    via75 <- 1 - abl75
    ut75 <- caa * exp(alp * (   0.008625 - rtum)) + cbb * exp(-alp * (   0.008625 - rin))
    ut075 <- caa * exp(alp * (rin - rtum)) + cbb
    prs75 <- pe_tum + via75 * ut75 /    0.008625 + abl75 * ut075 / rin
    df75 <- abl75 * d_ablated_unbound + via75 * d_tumor_unbound
    db75 <- abl75 * d_ablated_bound + via75 * d_tumor_bound
    abl76 <- 1 - (rin <   0.0086999)
    via76 <- 1 - abl76
    ut76 <- caa * exp(alp * (   0.008675 - rtum)) + cbb * exp(-alp * (   0.008675 - rin))
    ut076 <- caa * exp(alp * (rin - rtum)) + cbb
    prs76 <- pe_tum + via76 * ut76 /    0.008675 + abl76 * ut076 / rin
    df76 <- abl76 * d_ablated_unbound + via76 * d_tumor_unbound
    db76 <- abl76 * d_ablated_bound + via76 * d_tumor_bound
    abl77 <- 1 - (rin <   0.0087499)
    via77 <- 1 - abl77
    ut77 <- caa * exp(alp * (   0.008725 - rtum)) + cbb * exp(-alp * (   0.008725 - rin))
    ut077 <- caa * exp(alp * (rin - rtum)) + cbb
    prs77 <- pe_tum + via77 * ut77 /    0.008725 + abl77 * ut077 / rin
    df77 <- abl77 * d_ablated_unbound + via77 * d_tumor_unbound
    db77 <- abl77 * d_ablated_bound + via77 * d_tumor_bound
    abl78 <- 1 - (rin <   0.0087999)
    via78 <- 1 - abl78
    ut78 <- caa * exp(alp * (   0.008775 - rtum)) + cbb * exp(-alp * (   0.008775 - rin))
    ut078 <- caa * exp(alp * (rin - rtum)) + cbb
    prs78 <- pe_tum + via78 * ut78 /    0.008775 + abl78 * ut078 / rin
    df78 <- abl78 * d_ablated_unbound + via78 * d_tumor_unbound
    db78 <- abl78 * d_ablated_bound + via78 * d_tumor_bound
    abl79 <- 1 - (rin <   0.0088499)
    via79 <- 1 - abl79
    ut79 <- caa * exp(alp * (   0.008825 - rtum)) + cbb * exp(-alp * (   0.008825 - rin))
    ut079 <- caa * exp(alp * (rin - rtum)) + cbb
    prs79 <- pe_tum + via79 * ut79 /    0.008825 + abl79 * ut079 / rin
    df79 <- abl79 * d_ablated_unbound + via79 * d_tumor_unbound
    db79 <- abl79 * d_ablated_bound + via79 * d_tumor_bound
    abl80 <- 1 - (rin <   0.0088999)
    via80 <- 1 - abl80
    ut80 <- caa * exp(alp * (   0.008875 - rtum)) + cbb * exp(-alp * (   0.008875 - rin))
    ut080 <- caa * exp(alp * (rin - rtum)) + cbb
    prs80 <- pe_tum + via80 * ut80 /    0.008875 + abl80 * ut080 / rin
    df80 <- abl80 * d_ablated_unbound + via80 * d_tumor_unbound
    db80 <- abl80 * d_ablated_bound + via80 * d_tumor_bound
    abl81 <- 1 - (rin <   0.0089499)
    via81 <- 1 - abl81
    ut81 <- caa * exp(alp * (   0.008925 - rtum)) + cbb * exp(-alp * (   0.008925 - rin))
    ut081 <- caa * exp(alp * (rin - rtum)) + cbb
    prs81 <- pe_tum + via81 * ut81 /    0.008925 + abl81 * ut081 / rin
    df81 <- abl81 * d_ablated_unbound + via81 * d_tumor_unbound
    db81 <- abl81 * d_ablated_bound + via81 * d_tumor_bound
    abl82 <- 1 - (rin <   0.0089999)
    via82 <- 1 - abl82
    ut82 <- caa * exp(alp * (   0.008975 - rtum)) + cbb * exp(-alp * (   0.008975 - rin))
    ut082 <- caa * exp(alp * (rin - rtum)) + cbb
    prs82 <- pe_tum + via82 * ut82 /    0.008975 + abl82 * ut082 / rin
    df82 <- abl82 * d_ablated_unbound + via82 * d_tumor_unbound
    db82 <- abl82 * d_ablated_bound + via82 * d_tumor_bound
    abl83 <- 1 - (rin <   0.0090499)
    via83 <- 1 - abl83
    ut83 <- caa * exp(alp * (   0.009025 - rtum)) + cbb * exp(-alp * (   0.009025 - rin))
    ut083 <- caa * exp(alp * (rin - rtum)) + cbb
    prs83 <- pe_tum + via83 * ut83 /    0.009025 + abl83 * ut083 / rin
    df83 <- abl83 * d_ablated_unbound + via83 * d_tumor_unbound
    db83 <- abl83 * d_ablated_bound + via83 * d_tumor_bound
    abl84 <- 1 - (rin <   0.0090999)
    via84 <- 1 - abl84
    ut84 <- caa * exp(alp * (   0.009075 - rtum)) + cbb * exp(-alp * (   0.009075 - rin))
    ut084 <- caa * exp(alp * (rin - rtum)) + cbb
    prs84 <- pe_tum + via84 * ut84 /    0.009075 + abl84 * ut084 / rin
    df84 <- abl84 * d_ablated_unbound + via84 * d_tumor_unbound
    db84 <- abl84 * d_ablated_bound + via84 * d_tumor_bound
    abl85 <- 1 - (rin <   0.0091499)
    via85 <- 1 - abl85
    ut85 <- caa * exp(alp * (   0.009125 - rtum)) + cbb * exp(-alp * (   0.009125 - rin))
    ut085 <- caa * exp(alp * (rin - rtum)) + cbb
    prs85 <- pe_tum + via85 * ut85 /    0.009125 + abl85 * ut085 / rin
    df85 <- abl85 * d_ablated_unbound + via85 * d_tumor_unbound
    db85 <- abl85 * d_ablated_bound + via85 * d_tumor_bound
    abl86 <- 1 - (rin <   0.0091999)
    via86 <- 1 - abl86
    ut86 <- caa * exp(alp * (   0.009175 - rtum)) + cbb * exp(-alp * (   0.009175 - rin))
    ut086 <- caa * exp(alp * (rin - rtum)) + cbb
    prs86 <- pe_tum + via86 * ut86 /    0.009175 + abl86 * ut086 / rin
    df86 <- abl86 * d_ablated_unbound + via86 * d_tumor_unbound
    db86 <- abl86 * d_ablated_bound + via86 * d_tumor_bound
    abl87 <- 1 - (rin <   0.0092499)
    via87 <- 1 - abl87
    ut87 <- caa * exp(alp * (   0.009225 - rtum)) + cbb * exp(-alp * (   0.009225 - rin))
    ut087 <- caa * exp(alp * (rin - rtum)) + cbb
    prs87 <- pe_tum + via87 * ut87 /    0.009225 + abl87 * ut087 / rin
    df87 <- abl87 * d_ablated_unbound + via87 * d_tumor_unbound
    db87 <- abl87 * d_ablated_bound + via87 * d_tumor_bound
    abl88 <- 1 - (rin <   0.0092999)
    via88 <- 1 - abl88
    ut88 <- caa * exp(alp * (   0.009275 - rtum)) + cbb * exp(-alp * (   0.009275 - rin))
    ut088 <- caa * exp(alp * (rin - rtum)) + cbb
    prs88 <- pe_tum + via88 * ut88 /    0.009275 + abl88 * ut088 / rin
    df88 <- abl88 * d_ablated_unbound + via88 * d_tumor_unbound
    db88 <- abl88 * d_ablated_bound + via88 * d_tumor_bound
    abl89 <- 1 - (rin <   0.0093499)
    via89 <- 1 - abl89
    ut89 <- caa * exp(alp * (   0.009325 - rtum)) + cbb * exp(-alp * (   0.009325 - rin))
    ut089 <- caa * exp(alp * (rin - rtum)) + cbb
    prs89 <- pe_tum + via89 * ut89 /    0.009325 + abl89 * ut089 / rin
    df89 <- abl89 * d_ablated_unbound + via89 * d_tumor_unbound
    db89 <- abl89 * d_ablated_bound + via89 * d_tumor_bound
    abl90 <- 1 - (rin <   0.0093999)
    via90 <- 1 - abl90
    ut90 <- caa * exp(alp * (   0.009375 - rtum)) + cbb * exp(-alp * (   0.009375 - rin))
    ut090 <- caa * exp(alp * (rin - rtum)) + cbb
    prs90 <- pe_tum + via90 * ut90 /    0.009375 + abl90 * ut090 / rin
    df90 <- abl90 * d_ablated_unbound + via90 * d_tumor_unbound
    db90 <- abl90 * d_ablated_bound + via90 * d_tumor_bound
    abl91 <- 1 - (rin <   0.0094499)
    via91 <- 1 - abl91
    ut91 <- caa * exp(alp * (   0.009425 - rtum)) + cbb * exp(-alp * (   0.009425 - rin))
    ut091 <- caa * exp(alp * (rin - rtum)) + cbb
    prs91 <- pe_tum + via91 * ut91 /    0.009425 + abl91 * ut091 / rin
    df91 <- abl91 * d_ablated_unbound + via91 * d_tumor_unbound
    db91 <- abl91 * d_ablated_bound + via91 * d_tumor_bound
    abl92 <- 1 - (rin <   0.0094999)
    via92 <- 1 - abl92
    ut92 <- caa * exp(alp * (   0.009475 - rtum)) + cbb * exp(-alp * (   0.009475 - rin))
    ut092 <- caa * exp(alp * (rin - rtum)) + cbb
    prs92 <- pe_tum + via92 * ut92 /    0.009475 + abl92 * ut092 / rin
    df92 <- abl92 * d_ablated_unbound + via92 * d_tumor_unbound
    db92 <- abl92 * d_ablated_bound + via92 * d_tumor_bound
    abl93 <- 1 - (rin <   0.0095499)
    via93 <- 1 - abl93
    ut93 <- caa * exp(alp * (   0.009525 - rtum)) + cbb * exp(-alp * (   0.009525 - rin))
    ut093 <- caa * exp(alp * (rin - rtum)) + cbb
    prs93 <- pe_tum + via93 * ut93 /    0.009525 + abl93 * ut093 / rin
    df93 <- abl93 * d_ablated_unbound + via93 * d_tumor_unbound
    db93 <- abl93 * d_ablated_bound + via93 * d_tumor_bound
    abl94 <- 1 - (rin <   0.0095999)
    via94 <- 1 - abl94
    ut94 <- caa * exp(alp * (   0.009575 - rtum)) + cbb * exp(-alp * (   0.009575 - rin))
    ut094 <- caa * exp(alp * (rin - rtum)) + cbb
    prs94 <- pe_tum + via94 * ut94 /    0.009575 + abl94 * ut094 / rin
    df94 <- abl94 * d_ablated_unbound + via94 * d_tumor_unbound
    db94 <- abl94 * d_ablated_bound + via94 * d_tumor_bound
    abl95 <- 1 - (rin <   0.0096499)
    via95 <- 1 - abl95
    ut95 <- caa * exp(alp * (   0.009625 - rtum)) + cbb * exp(-alp * (   0.009625 - rin))
    ut095 <- caa * exp(alp * (rin - rtum)) + cbb
    prs95 <- pe_tum + via95 * ut95 /    0.009625 + abl95 * ut095 / rin
    df95 <- abl95 * d_ablated_unbound + via95 * d_tumor_unbound
    db95 <- abl95 * d_ablated_bound + via95 * d_tumor_bound
    abl96 <- 1 - (rin <   0.0096999)
    via96 <- 1 - abl96
    ut96 <- caa * exp(alp * (   0.009675 - rtum)) + cbb * exp(-alp * (   0.009675 - rin))
    ut096 <- caa * exp(alp * (rin - rtum)) + cbb
    prs96 <- pe_tum + via96 * ut96 /    0.009675 + abl96 * ut096 / rin
    df96 <- abl96 * d_ablated_unbound + via96 * d_tumor_unbound
    db96 <- abl96 * d_ablated_bound + via96 * d_tumor_bound
    abl97 <- 1 - (rin <   0.0097499)
    via97 <- 1 - abl97
    ut97 <- caa * exp(alp * (   0.009725 - rtum)) + cbb * exp(-alp * (   0.009725 - rin))
    ut097 <- caa * exp(alp * (rin - rtum)) + cbb
    prs97 <- pe_tum + via97 * ut97 /    0.009725 + abl97 * ut097 / rin
    df97 <- abl97 * d_ablated_unbound + via97 * d_tumor_unbound
    db97 <- abl97 * d_ablated_bound + via97 * d_tumor_bound
    abl98 <- 1 - (rin <   0.0097999)
    via98 <- 1 - abl98
    ut98 <- caa * exp(alp * (   0.009775 - rtum)) + cbb * exp(-alp * (   0.009775 - rin))
    ut098 <- caa * exp(alp * (rin - rtum)) + cbb
    prs98 <- pe_tum + via98 * ut98 /    0.009775 + abl98 * ut098 / rin
    df98 <- abl98 * d_ablated_unbound + via98 * d_tumor_unbound
    db98 <- abl98 * d_ablated_bound + via98 * d_tumor_bound
    abl99 <- 1 - (rin <   0.0098499)
    via99 <- 1 - abl99
    ut99 <- caa * exp(alp * (   0.009825 - rtum)) + cbb * exp(-alp * (   0.009825 - rin))
    ut099 <- caa * exp(alp * (rin - rtum)) + cbb
    prs99 <- pe_tum + via99 * ut99 /    0.009825 + abl99 * ut099 / rin
    df99 <- abl99 * d_ablated_unbound + via99 * d_tumor_unbound
    db99 <- abl99 * d_ablated_bound + via99 * d_tumor_bound
    abl100 <- 1 - (rin <   0.0098999)
    via100 <- 1 - abl100
    ut100 <- caa * exp(alp * (   0.009875 - rtum)) + cbb * exp(-alp * (   0.009875 - rin))
    ut0100 <- caa * exp(alp * (rin - rtum)) + cbb
    prs100 <- pe_tum + via100 * ut100 /    0.009875 + abl100 * ut0100 / rin
    df100 <- abl100 * d_ablated_unbound + via100 * d_tumor_unbound
    db100 <- abl100 * d_ablated_bound + via100 * d_tumor_bound
    abl101 <- 1 - (rin <   0.0099499)
    via101 <- 1 - abl101
    ut101 <- caa * exp(alp * (   0.009925 - rtum)) + cbb * exp(-alp * (   0.009925 - rin))
    ut0101 <- caa * exp(alp * (rin - rtum)) + cbb
    prs101 <- pe_tum + via101 * ut101 /    0.009925 + abl101 * ut0101 / rin
    df101 <- abl101 * d_ablated_unbound + via101 * d_tumor_unbound
    db101 <- abl101 * d_ablated_bound + via101 * d_tumor_bound
    abl102 <- 1 - (rin <   0.0099999)
    via102 <- 1 - abl102
    ut102 <- caa * exp(alp * (   0.009975 - rtum)) + cbb * exp(-alp * (   0.009975 - rin))
    ut0102 <- caa * exp(alp * (rin - rtum)) + cbb
    prs102 <- pe_tum + via102 * ut102 /    0.009975 + abl102 * ut0102 / rin
    df102 <- abl102 * d_ablated_unbound + via102 * d_tumor_unbound
    db102 <- abl102 * d_ablated_bound + via102 * d_tumor_bound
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
    jf1 <-  2.4025e-06 * ((slab1_unbound - slab2_unbound) / (    2.5e-05 / df1 +     2.5e-05 / df2) + vel1 * (        0.5 * slab1_unbound +         0.5 * slab2_unbound))
    jb1 <-  2.4025e-06 * ((slab1_bound - slab2_bound) / (    2.5e-05 / db1 +     2.5e-05 / db2) + vel1 * (        0.5 * slab1_bound +         0.5 * slab2_bound))
    jf2 <-    2.56e-06 * ((slab2_unbound - slab3_unbound) / (    2.5e-05 / df2 +     2.5e-05 / df3) + vel2 * (        0.5 * slab2_unbound +         0.5 * slab3_unbound))
    jb2 <-    2.56e-06 * ((slab2_bound - slab3_bound) / (    2.5e-05 / db2 +     2.5e-05 / db3) + vel2 * (        0.5 * slab2_bound +         0.5 * slab3_bound))
    jf3 <-  2.7225e-06 * ((slab3_unbound - slab4_unbound) / (    2.5e-05 / df3 +     2.5e-05 / df4) + vel3 * (        0.5 * slab3_unbound +         0.5 * slab4_unbound))
    jb3 <-  2.7225e-06 * ((slab3_bound - slab4_bound) / (    2.5e-05 / db3 +     2.5e-05 / db4) + vel3 * (        0.5 * slab3_bound +         0.5 * slab4_bound))
    jf4 <-    2.89e-06 * ((slab4_unbound - slab5_unbound) / (    2.5e-05 / df4 +     2.5e-05 / df5) + vel4 * (        0.5 * slab4_unbound +         0.5 * slab5_unbound))
    jb4 <-    2.89e-06 * ((slab4_bound - slab5_bound) / (    2.5e-05 / db4 +     2.5e-05 / db5) + vel4 * (        0.5 * slab4_bound +         0.5 * slab5_bound))
    jf5 <-  3.0625e-06 * ((slab5_unbound - slab6_unbound) / (    2.5e-05 / df5 +     2.5e-05 / df6) + vel5 * (        0.5 * slab5_unbound +         0.5 * slab6_unbound))
    jb5 <-  3.0625e-06 * ((slab5_bound - slab6_bound) / (    2.5e-05 / db5 +     2.5e-05 / db6) + vel5 * (        0.5 * slab5_bound +         0.5 * slab6_bound))
    jf6 <-    3.24e-06 * ((slab6_unbound - slab7_unbound) / (    2.5e-05 / df6 +     2.5e-05 / df7) + vel6 * (        0.5 * slab6_unbound +         0.5 * slab7_unbound))
    jb6 <-    3.24e-06 * ((slab6_bound - slab7_bound) / (    2.5e-05 / db6 +     2.5e-05 / db7) + vel6 * (        0.5 * slab6_bound +         0.5 * slab7_bound))
    jf7 <-  3.4225e-06 * ((slab7_unbound - slab8_unbound) / (    2.5e-05 / df7 +     2.5e-05 / df8) + vel7 * (        0.5 * slab7_unbound +         0.5 * slab8_unbound))
    jb7 <-  3.4225e-06 * ((slab7_bound - slab8_bound) / (    2.5e-05 / db7 +     2.5e-05 / db8) + vel7 * (        0.5 * slab7_bound +         0.5 * slab8_bound))
    jf8 <-    3.61e-06 * ((slab8_unbound - slab9_unbound) / (    2.5e-05 / df8 +     2.5e-05 / df9) + vel8 * (        0.5 * slab8_unbound +         0.5 * slab9_unbound))
    jb8 <-    3.61e-06 * ((slab8_bound - slab9_bound) / (    2.5e-05 / db8 +     2.5e-05 / db9) + vel8 * (        0.5 * slab8_bound +         0.5 * slab9_bound))
    jf9 <-  3.8025e-06 * ((slab9_unbound - slab10_unbound) / (    2.5e-05 / df9 +     2.5e-05 / df10) + vel9 * (        0.5 * slab9_unbound +         0.5 * slab10_unbound))
    jb9 <-  3.8025e-06 * ((slab9_bound - slab10_bound) / (    2.5e-05 / db9 +     2.5e-05 / db10) + vel9 * (        0.5 * slab9_bound +         0.5 * slab10_bound))
    jf10 <-       4e-06 * ((slab10_unbound - slab11_unbound) / (    2.5e-05 / df10 +     2.5e-05 / df11) + vel10 * (        0.5 * slab10_unbound +         0.5 * slab11_unbound))
    jb10 <-       4e-06 * ((slab10_bound - slab11_bound) / (    2.5e-05 / db10 +     2.5e-05 / db11) + vel10 * (        0.5 * slab10_bound +         0.5 * slab11_bound))
    jf11 <-  4.2025e-06 * ((slab11_unbound - slab12_unbound) / (    2.5e-05 / df11 +     2.5e-05 / df12) + vel11 * (        0.5 * slab11_unbound +         0.5 * slab12_unbound))
    jb11 <-  4.2025e-06 * ((slab11_bound - slab12_bound) / (    2.5e-05 / db11 +     2.5e-05 / db12) + vel11 * (        0.5 * slab11_bound +         0.5 * slab12_bound))
    jf12 <-    4.41e-06 * ((slab12_unbound - slab13_unbound) / (    2.5e-05 / df12 +     2.5e-05 / df13) + vel12 * (        0.5 * slab12_unbound +         0.5 * slab13_unbound))
    jb12 <-    4.41e-06 * ((slab12_bound - slab13_bound) / (    2.5e-05 / db12 +     2.5e-05 / db13) + vel12 * (        0.5 * slab12_bound +         0.5 * slab13_bound))
    jf13 <-  4.6225e-06 * ((slab13_unbound - slab14_unbound) / (    2.5e-05 / df13 +     2.5e-05 / df14) + vel13 * (        0.5 * slab13_unbound +         0.5 * slab14_unbound))
    jb13 <-  4.6225e-06 * ((slab13_bound - slab14_bound) / (    2.5e-05 / db13 +     2.5e-05 / db14) + vel13 * (        0.5 * slab13_bound +         0.5 * slab14_bound))
    jf14 <-    4.84e-06 * ((slab14_unbound - slab15_unbound) / (    2.5e-05 / df14 +     2.5e-05 / df15) + vel14 * (        0.5 * slab14_unbound +         0.5 * slab15_unbound))
    jb14 <-    4.84e-06 * ((slab14_bound - slab15_bound) / (    2.5e-05 / db14 +     2.5e-05 / db15) + vel14 * (        0.5 * slab14_bound +         0.5 * slab15_bound))
    jf15 <-  5.0625e-06 * ((slab15_unbound - slab16_unbound) / (    2.5e-05 / df15 +     2.5e-05 / df16) + vel15 * (        0.5 * slab15_unbound +         0.5 * slab16_unbound))
    jb15 <-  5.0625e-06 * ((slab15_bound - slab16_bound) / (    2.5e-05 / db15 +     2.5e-05 / db16) + vel15 * (        0.5 * slab15_bound +         0.5 * slab16_bound))
    jf16 <-    5.29e-06 * ((slab16_unbound - slab17_unbound) / (    2.5e-05 / df16 +     2.5e-05 / df17) + vel16 * (        0.5 * slab16_unbound +         0.5 * slab17_unbound))
    jb16 <-    5.29e-06 * ((slab16_bound - slab17_bound) / (    2.5e-05 / db16 +     2.5e-05 / db17) + vel16 * (        0.5 * slab16_bound +         0.5 * slab17_bound))
    jf17 <-  5.5225e-06 * ((slab17_unbound - slab18_unbound) / (    2.5e-05 / df17 +     2.5e-05 / df18) + vel17 * (        0.5 * slab17_unbound +         0.5 * slab18_unbound))
    jb17 <-  5.5225e-06 * ((slab17_bound - slab18_bound) / (    2.5e-05 / db17 +     2.5e-05 / db18) + vel17 * (        0.5 * slab17_bound +         0.5 * slab18_bound))
    jf18 <-    5.76e-06 * ((slab18_unbound - slab19_unbound) / (    2.5e-05 / df18 +     2.5e-05 / df19) + vel18 * (        0.5 * slab18_unbound +         0.5 * slab19_unbound))
    jb18 <-    5.76e-06 * ((slab18_bound - slab19_bound) / (    2.5e-05 / db18 +     2.5e-05 / db19) + vel18 * (        0.5 * slab18_bound +         0.5 * slab19_bound))
    jf19 <-  6.0025e-06 * ((slab19_unbound - slab20_unbound) / (    2.5e-05 / df19 +     2.5e-05 / df20) + vel19 * (        0.5 * slab19_unbound +         0.5 * slab20_unbound))
    jb19 <-  6.0025e-06 * ((slab19_bound - slab20_bound) / (    2.5e-05 / db19 +     2.5e-05 / db20) + vel19 * (        0.5 * slab19_bound +         0.5 * slab20_bound))
    jf20 <-    6.25e-06 * ((slab20_unbound - slab21_unbound) / (    2.5e-05 / df20 +       5e-05 / df21) + vel20 * (0.6666666667 * slab20_unbound + 0.3333333333 * slab21_unbound))
    jb20 <-    6.25e-06 * ((slab20_bound - slab21_bound) / (    2.5e-05 / db20 +       5e-05 / db21) + vel20 * (0.6666666667 * slab20_bound + 0.3333333333 * slab21_bound))
    jf21 <-    6.76e-06 * ((slab21_unbound - slab22_unbound) / (      5e-05 / df21 +       5e-05 / df22) + vel21 * (        0.5 * slab21_unbound +         0.5 * slab22_unbound))
    jb21 <-    6.76e-06 * ((slab21_bound - slab22_bound) / (      5e-05 / db21 +       5e-05 / db22) + vel21 * (        0.5 * slab21_bound +         0.5 * slab22_bound))
    jf22 <-    7.29e-06 * ((slab22_unbound - slab23_unbound) / (      5e-05 / df22 +       5e-05 / df23) + vel22 * (        0.5 * slab22_unbound +         0.5 * slab23_unbound))
    jb22 <-    7.29e-06 * ((slab22_bound - slab23_bound) / (      5e-05 / db22 +       5e-05 / db23) + vel22 * (        0.5 * slab22_bound +         0.5 * slab23_bound))
    jf23 <-    7.84e-06 * ((slab23_unbound - slab24_unbound) / (      5e-05 / df23 +       5e-05 / df24) + vel23 * (        0.5 * slab23_unbound +         0.5 * slab24_unbound))
    jb23 <-    7.84e-06 * ((slab23_bound - slab24_bound) / (      5e-05 / db23 +       5e-05 / db24) + vel23 * (        0.5 * slab23_bound +         0.5 * slab24_bound))
    jf24 <-    8.41e-06 * ((slab24_unbound - slab25_unbound) / (      5e-05 / df24 +       5e-05 / df25) + vel24 * (        0.5 * slab24_unbound +         0.5 * slab25_unbound))
    jb24 <-    8.41e-06 * ((slab24_bound - slab25_bound) / (      5e-05 / db24 +       5e-05 / db25) + vel24 * (        0.5 * slab24_bound +         0.5 * slab25_bound))
    jf25 <-       9e-06 * ((slab25_unbound - slab26_unbound) / (      5e-05 / df25 +       5e-05 / df26) + vel25 * (        0.5 * slab25_unbound +         0.5 * slab26_unbound))
    jb25 <-       9e-06 * ((slab25_bound - slab26_bound) / (      5e-05 / db25 +       5e-05 / db26) + vel25 * (        0.5 * slab25_bound +         0.5 * slab26_bound))
    jf26 <-    9.61e-06 * ((slab26_unbound - slab27_unbound) / (      5e-05 / df26 +       5e-05 / df27) + vel26 * (        0.5 * slab26_unbound +         0.5 * slab27_unbound))
    jb26 <-    9.61e-06 * ((slab26_bound - slab27_bound) / (      5e-05 / db26 +       5e-05 / db27) + vel26 * (        0.5 * slab26_bound +         0.5 * slab27_bound))
    jf27 <-   1.024e-05 * ((slab27_unbound - slab28_unbound) / (      5e-05 / df27 +       5e-05 / df28) + vel27 * (        0.5 * slab27_unbound +         0.5 * slab28_unbound))
    jb27 <-   1.024e-05 * ((slab27_bound - slab28_bound) / (      5e-05 / db27 +       5e-05 / db28) + vel27 * (        0.5 * slab27_bound +         0.5 * slab28_bound))
    jf28 <-   1.089e-05 * ((slab28_unbound - slab29_unbound) / (      5e-05 / df28 +       5e-05 / df29) + vel28 * (        0.5 * slab28_unbound +         0.5 * slab29_unbound))
    jb28 <-   1.089e-05 * ((slab28_bound - slab29_bound) / (      5e-05 / db28 +       5e-05 / db29) + vel28 * (        0.5 * slab28_bound +         0.5 * slab29_bound))
    jf29 <-   1.156e-05 * ((slab29_unbound - slab30_unbound) / (      5e-05 / df29 +       5e-05 / df30) + vel29 * (        0.5 * slab29_unbound +         0.5 * slab30_unbound))
    jb29 <-   1.156e-05 * ((slab29_bound - slab30_bound) / (      5e-05 / db29 +       5e-05 / db30) + vel29 * (        0.5 * slab29_bound +         0.5 * slab30_bound))
    jf30 <-   1.225e-05 * ((slab30_unbound - slab31_unbound) / (      5e-05 / df30 +    0.000125 / df31) + vel30 * (0.7142857143 * slab30_unbound + 0.2857142857 * slab31_unbound))
    jb30 <-   1.225e-05 * ((slab30_bound - slab31_bound) / (      5e-05 / db30 +    0.000125 / db31) + vel30 * (0.7142857143 * slab30_bound + 0.2857142857 * slab31_bound))
    jf31 <- 1.40625e-05 * ((slab31_unbound - slab32_unbound) / (   0.000125 / df31 +    0.000125 / df32) + vel31 * (        0.5 * slab31_unbound +         0.5 * slab32_unbound))
    jb31 <- 1.40625e-05 * ((slab31_bound - slab32_bound) / (   0.000125 / db31 +    0.000125 / db32) + vel31 * (        0.5 * slab31_bound +         0.5 * slab32_bound))
    jf32 <-     1.6e-05 * ((slab32_unbound - slab33_unbound) / (   0.000125 / df32 +    0.000125 / df33) + vel32 * (        0.5 * slab32_unbound +         0.5 * slab33_unbound))
    jb32 <-     1.6e-05 * ((slab32_bound - slab33_bound) / (   0.000125 / db32 +    0.000125 / db33) + vel32 * (        0.5 * slab32_bound +         0.5 * slab33_bound))
    jf33 <- 1.80625e-05 * ((slab33_unbound - slab34_unbound) / (   0.000125 / df33 +    0.000125 / df34) + vel33 * (        0.5 * slab33_unbound +         0.5 * slab34_unbound))
    jb33 <- 1.80625e-05 * ((slab33_bound - slab34_bound) / (   0.000125 / db33 +    0.000125 / db34) + vel33 * (        0.5 * slab33_bound +         0.5 * slab34_bound))
    jf34 <-   2.025e-05 * ((slab34_unbound - slab35_unbound) / (   0.000125 / df34 +    0.000125 / df35) + vel34 * (        0.5 * slab34_unbound +         0.5 * slab35_unbound))
    jb34 <-   2.025e-05 * ((slab34_bound - slab35_bound) / (   0.000125 / db34 +    0.000125 / db35) + vel34 * (        0.5 * slab34_bound +         0.5 * slab35_bound))
    jf35 <- 2.25625e-05 * ((slab35_unbound - slab36_unbound) / (   0.000125 / df35 +    0.000125 / df36) + vel35 * (        0.5 * slab35_unbound +         0.5 * slab36_unbound))
    jb35 <- 2.25625e-05 * ((slab35_bound - slab36_bound) / (   0.000125 / db35 +    0.000125 / db36) + vel35 * (        0.5 * slab35_bound +         0.5 * slab36_bound))
    jf36 <-     2.5e-05 * ((slab36_unbound - slab37_unbound) / (   0.000125 / df36 +    0.000125 / df37) + vel36 * (        0.5 * slab36_unbound +         0.5 * slab37_unbound))
    jb36 <-     2.5e-05 * ((slab36_bound - slab37_bound) / (   0.000125 / db36 +    0.000125 / db37) + vel36 * (        0.5 * slab36_bound +         0.5 * slab37_bound))
    jf37 <- 2.75625e-05 * ((slab37_unbound - slab38_unbound) / (   0.000125 / df37 +    0.000125 / df38) + vel37 * (        0.5 * slab37_unbound +         0.5 * slab38_unbound))
    jb37 <- 2.75625e-05 * ((slab37_bound - slab38_bound) / (   0.000125 / db37 +    0.000125 / db38) + vel37 * (        0.5 * slab37_bound +         0.5 * slab38_bound))
    jf38 <-   3.025e-05 * ((slab38_unbound - slab39_unbound) / (   0.000125 / df38 +    0.000125 / df39) + vel38 * (        0.5 * slab38_unbound +         0.5 * slab39_unbound))
    jb38 <-   3.025e-05 * ((slab38_bound - slab39_bound) / (   0.000125 / db38 +    0.000125 / db39) + vel38 * (        0.5 * slab38_bound +         0.5 * slab39_bound))
    jf39 <- 3.30625e-05 * ((slab39_unbound - slab40_unbound) / (   0.000125 / df39 +    0.000125 / df40) + vel39 * (        0.5 * slab39_unbound +         0.5 * slab40_unbound))
    jb39 <- 3.30625e-05 * ((slab39_bound - slab40_bound) / (   0.000125 / db39 +    0.000125 / db40) + vel39 * (        0.5 * slab39_bound +         0.5 * slab40_bound))
    jf40 <-     3.6e-05 * ((slab40_unbound - slab41_unbound) / (   0.000125 / df40 +    0.000125 / df41) + vel40 * (        0.5 * slab40_unbound +         0.5 * slab41_unbound))
    jb40 <-     3.6e-05 * ((slab40_bound - slab41_bound) / (   0.000125 / db40 +    0.000125 / db41) + vel40 * (        0.5 * slab40_bound +         0.5 * slab41_bound))
    jf41 <- 3.90625e-05 * ((slab41_unbound - slab42_unbound) / (   0.000125 / df41 +    0.000125 / df42) + vel41 * (        0.5 * slab41_unbound +         0.5 * slab42_unbound))
    jb41 <- 3.90625e-05 * ((slab41_bound - slab42_bound) / (   0.000125 / db41 +    0.000125 / db42) + vel41 * (        0.5 * slab41_bound +         0.5 * slab42_bound))
    jf42 <-   4.225e-05 * ((slab42_unbound - slab43_unbound) / (   0.000125 / df42 +       5e-05 / df43) + vel42 * (0.2857142857 * slab42_unbound + 0.7142857143 * slab43_unbound))
    jb42 <-   4.225e-05 * ((slab42_bound - slab43_bound) / (   0.000125 / db42 +       5e-05 / db43) + vel42 * (0.2857142857 * slab42_bound + 0.7142857143 * slab43_bound))
    jf43 <-   4.356e-05 * ((slab43_unbound - slab44_unbound) / (      5e-05 / df43 +       5e-05 / df44) + vel43 * (        0.5 * slab43_unbound +         0.5 * slab44_unbound))
    jb43 <-   4.356e-05 * ((slab43_bound - slab44_bound) / (      5e-05 / db43 +       5e-05 / db44) + vel43 * (        0.5 * slab43_bound +         0.5 * slab44_bound))
    jf44 <-   4.489e-05 * ((slab44_unbound - slab45_unbound) / (      5e-05 / df44 +       5e-05 / df45) + vel44 * (        0.5 * slab44_unbound +         0.5 * slab45_unbound))
    jb44 <-   4.489e-05 * ((slab44_bound - slab45_bound) / (      5e-05 / db44 +       5e-05 / db45) + vel44 * (        0.5 * slab44_bound +         0.5 * slab45_bound))
    jf45 <-   4.624e-05 * ((slab45_unbound - slab46_unbound) / (      5e-05 / df45 +       5e-05 / df46) + vel45 * (        0.5 * slab45_unbound +         0.5 * slab46_unbound))
    jb45 <-   4.624e-05 * ((slab45_bound - slab46_bound) / (      5e-05 / db45 +       5e-05 / db46) + vel45 * (        0.5 * slab45_bound +         0.5 * slab46_bound))
    jf46 <-   4.761e-05 * ((slab46_unbound - slab47_unbound) / (      5e-05 / df46 +       5e-05 / df47) + vel46 * (        0.5 * slab46_unbound +         0.5 * slab47_unbound))
    jb46 <-   4.761e-05 * ((slab46_bound - slab47_bound) / (      5e-05 / db46 +       5e-05 / db47) + vel46 * (        0.5 * slab46_bound +         0.5 * slab47_bound))
    jf47 <-     4.9e-05 * ((slab47_unbound - slab48_unbound) / (      5e-05 / df47 +       5e-05 / df48) + vel47 * (        0.5 * slab47_unbound +         0.5 * slab48_unbound))
    jb47 <-     4.9e-05 * ((slab47_bound - slab48_bound) / (      5e-05 / db47 +       5e-05 / db48) + vel47 * (        0.5 * slab47_bound +         0.5 * slab48_bound))
    jf48 <-   5.041e-05 * ((slab48_unbound - slab49_unbound) / (      5e-05 / df48 +       5e-05 / df49) + vel48 * (        0.5 * slab48_unbound +         0.5 * slab49_unbound))
    jb48 <-   5.041e-05 * ((slab48_bound - slab49_bound) / (      5e-05 / db48 +       5e-05 / db49) + vel48 * (        0.5 * slab48_bound +         0.5 * slab49_bound))
    jf49 <-   5.184e-05 * ((slab49_unbound - slab50_unbound) / (      5e-05 / df49 +       5e-05 / df50) + vel49 * (        0.5 * slab49_unbound +         0.5 * slab50_unbound))
    jb49 <-   5.184e-05 * ((slab49_bound - slab50_bound) / (      5e-05 / db49 +       5e-05 / db50) + vel49 * (        0.5 * slab49_bound +         0.5 * slab50_bound))
    jf50 <-   5.329e-05 * ((slab50_unbound - slab51_unbound) / (      5e-05 / df50 +       5e-05 / df51) + vel50 * (        0.5 * slab50_unbound +         0.5 * slab51_unbound))
    jb50 <-   5.329e-05 * ((slab50_bound - slab51_bound) / (      5e-05 / db50 +       5e-05 / db51) + vel50 * (        0.5 * slab50_bound +         0.5 * slab51_bound))
    jf51 <-   5.476e-05 * ((slab51_unbound - slab52_unbound) / (      5e-05 / df51 +       5e-05 / df52) + vel51 * (        0.5 * slab51_unbound +         0.5 * slab52_unbound))
    jb51 <-   5.476e-05 * ((slab51_bound - slab52_bound) / (      5e-05 / db51 +       5e-05 / db52) + vel51 * (        0.5 * slab51_bound +         0.5 * slab52_bound))
    jf52 <-   5.625e-05 * ((slab52_unbound - slab53_unbound) / (      5e-05 / df52 +     2.5e-05 / df53) + vel52 * (0.3333333333 * slab52_unbound + 0.6666666667 * slab53_unbound))
    jb52 <-   5.625e-05 * ((slab52_bound - slab53_bound) / (      5e-05 / db52 +     2.5e-05 / db53) + vel52 * (0.3333333333 * slab52_bound + 0.6666666667 * slab53_bound))
    jf53 <- 5.70025e-05 * ((slab53_unbound - slab54_unbound) / (    2.5e-05 / df53 +     2.5e-05 / df54) + vel53 * (        0.5 * slab53_unbound +         0.5 * slab54_unbound))
    jb53 <- 5.70025e-05 * ((slab53_bound - slab54_bound) / (    2.5e-05 / db53 +     2.5e-05 / db54) + vel53 * (        0.5 * slab53_bound +         0.5 * slab54_bound))
    jf54 <-   5.776e-05 * ((slab54_unbound - slab55_unbound) / (    2.5e-05 / df54 +     2.5e-05 / df55) + vel54 * (        0.5 * slab54_unbound +         0.5 * slab55_unbound))
    jb54 <-   5.776e-05 * ((slab54_bound - slab55_bound) / (    2.5e-05 / db54 +     2.5e-05 / db55) + vel54 * (        0.5 * slab54_bound +         0.5 * slab55_bound))
    jf55 <- 5.85225e-05 * ((slab55_unbound - slab56_unbound) / (    2.5e-05 / df55 +     2.5e-05 / df56) + vel55 * (        0.5 * slab55_unbound +         0.5 * slab56_unbound))
    jb55 <- 5.85225e-05 * ((slab55_bound - slab56_bound) / (    2.5e-05 / db55 +     2.5e-05 / db56) + vel55 * (        0.5 * slab55_bound +         0.5 * slab56_bound))
    jf56 <-   5.929e-05 * ((slab56_unbound - slab57_unbound) / (    2.5e-05 / df56 +     2.5e-05 / df57) + vel56 * (        0.5 * slab56_unbound +         0.5 * slab57_unbound))
    jb56 <-   5.929e-05 * ((slab56_bound - slab57_bound) / (    2.5e-05 / db56 +     2.5e-05 / db57) + vel56 * (        0.5 * slab56_bound +         0.5 * slab57_bound))
    jf57 <- 6.00625e-05 * ((slab57_unbound - slab58_unbound) / (    2.5e-05 / df57 +     2.5e-05 / df58) + vel57 * (        0.5 * slab57_unbound +         0.5 * slab58_unbound))
    jb57 <- 6.00625e-05 * ((slab57_bound - slab58_bound) / (    2.5e-05 / db57 +     2.5e-05 / db58) + vel57 * (        0.5 * slab57_bound +         0.5 * slab58_bound))
    jf58 <-   6.084e-05 * ((slab58_unbound - slab59_unbound) / (    2.5e-05 / df58 +     2.5e-05 / df59) + vel58 * (        0.5 * slab58_unbound +         0.5 * slab59_unbound))
    jb58 <-   6.084e-05 * ((slab58_bound - slab59_bound) / (    2.5e-05 / db58 +     2.5e-05 / db59) + vel58 * (        0.5 * slab58_bound +         0.5 * slab59_bound))
    jf59 <- 6.16225e-05 * ((slab59_unbound - slab60_unbound) / (    2.5e-05 / df59 +     2.5e-05 / df60) + vel59 * (        0.5 * slab59_unbound +         0.5 * slab60_unbound))
    jb59 <- 6.16225e-05 * ((slab59_bound - slab60_bound) / (    2.5e-05 / db59 +     2.5e-05 / db60) + vel59 * (        0.5 * slab59_bound +         0.5 * slab60_bound))
    jf60 <-   6.241e-05 * ((slab60_unbound - slab61_unbound) / (    2.5e-05 / df60 +     2.5e-05 / df61) + vel60 * (        0.5 * slab60_unbound +         0.5 * slab61_unbound))
    jb60 <-   6.241e-05 * ((slab60_bound - slab61_bound) / (    2.5e-05 / db60 +     2.5e-05 / db61) + vel60 * (        0.5 * slab60_bound +         0.5 * slab61_bound))
    jf61 <- 6.32025e-05 * ((slab61_unbound - slab62_unbound) / (    2.5e-05 / df61 +     2.5e-05 / df62) + vel61 * (        0.5 * slab61_unbound +         0.5 * slab62_unbound))
    jb61 <- 6.32025e-05 * ((slab61_bound - slab62_bound) / (    2.5e-05 / db61 +     2.5e-05 / db62) + vel61 * (        0.5 * slab61_bound +         0.5 * slab62_bound))
    jf62 <-     6.4e-05 * ((slab62_unbound - slab63_unbound) / (    2.5e-05 / df62 +     2.5e-05 / df63) + vel62 * (        0.5 * slab62_unbound +         0.5 * slab63_unbound))
    jb62 <-     6.4e-05 * ((slab62_bound - slab63_bound) / (    2.5e-05 / db62 +     2.5e-05 / db63) + vel62 * (        0.5 * slab62_bound +         0.5 * slab63_bound))
    jf63 <- 6.48025e-05 * ((slab63_unbound - slab64_unbound) / (    2.5e-05 / df63 +     2.5e-05 / df64) + vel63 * (        0.5 * slab63_unbound +         0.5 * slab64_unbound))
    jb63 <- 6.48025e-05 * ((slab63_bound - slab64_bound) / (    2.5e-05 / db63 +     2.5e-05 / db64) + vel63 * (        0.5 * slab63_bound +         0.5 * slab64_bound))
    jf64 <-   6.561e-05 * ((slab64_unbound - slab65_unbound) / (    2.5e-05 / df64 +     2.5e-05 / df65) + vel64 * (        0.5 * slab64_unbound +         0.5 * slab65_unbound))
    jb64 <-   6.561e-05 * ((slab64_bound - slab65_bound) / (    2.5e-05 / db64 +     2.5e-05 / db65) + vel64 * (        0.5 * slab64_bound +         0.5 * slab65_bound))
    jf65 <- 6.64225e-05 * ((slab65_unbound - slab66_unbound) / (    2.5e-05 / df65 +     2.5e-05 / df66) + vel65 * (        0.5 * slab65_unbound +         0.5 * slab66_unbound))
    jb65 <- 6.64225e-05 * ((slab65_bound - slab66_bound) / (    2.5e-05 / db65 +     2.5e-05 / db66) + vel65 * (        0.5 * slab65_bound +         0.5 * slab66_bound))
    jf66 <-   6.724e-05 * ((slab66_unbound - slab67_unbound) / (    2.5e-05 / df66 +     2.5e-05 / df67) + vel66 * (        0.5 * slab66_unbound +         0.5 * slab67_unbound))
    jb66 <-   6.724e-05 * ((slab66_bound - slab67_bound) / (    2.5e-05 / db66 +     2.5e-05 / db67) + vel66 * (        0.5 * slab66_bound +         0.5 * slab67_bound))
    jf67 <- 6.80625e-05 * ((slab67_unbound - slab68_unbound) / (    2.5e-05 / df67 +     2.5e-05 / df68) + vel67 * (        0.5 * slab67_unbound +         0.5 * slab68_unbound))
    jb67 <- 6.80625e-05 * ((slab67_bound - slab68_bound) / (    2.5e-05 / db67 +     2.5e-05 / db68) + vel67 * (        0.5 * slab67_bound +         0.5 * slab68_bound))
    jf68 <-   6.889e-05 * ((slab68_unbound - slab69_unbound) / (    2.5e-05 / df68 +     2.5e-05 / df69) + vel68 * (        0.5 * slab68_unbound +         0.5 * slab69_unbound))
    jb68 <-   6.889e-05 * ((slab68_bound - slab69_bound) / (    2.5e-05 / db68 +     2.5e-05 / db69) + vel68 * (        0.5 * slab68_bound +         0.5 * slab69_bound))
    jf69 <- 6.97225e-05 * ((slab69_unbound - slab70_unbound) / (    2.5e-05 / df69 +     2.5e-05 / df70) + vel69 * (        0.5 * slab69_unbound +         0.5 * slab70_unbound))
    jb69 <- 6.97225e-05 * ((slab69_bound - slab70_bound) / (    2.5e-05 / db69 +     2.5e-05 / db70) + vel69 * (        0.5 * slab69_bound +         0.5 * slab70_bound))
    jf70 <-   7.056e-05 * ((slab70_unbound - slab71_unbound) / (    2.5e-05 / df70 +     2.5e-05 / df71) + vel70 * (        0.5 * slab70_unbound +         0.5 * slab71_unbound))
    jb70 <-   7.056e-05 * ((slab70_bound - slab71_bound) / (    2.5e-05 / db70 +     2.5e-05 / db71) + vel70 * (        0.5 * slab70_bound +         0.5 * slab71_bound))
    jf71 <- 7.14025e-05 * ((slab71_unbound - slab72_unbound) / (    2.5e-05 / df71 +     2.5e-05 / df72) + vel71 * (        0.5 * slab71_unbound +         0.5 * slab72_unbound))
    jb71 <- 7.14025e-05 * ((slab71_bound - slab72_bound) / (    2.5e-05 / db71 +     2.5e-05 / db72) + vel71 * (        0.5 * slab71_bound +         0.5 * slab72_bound))
    jf72 <-   7.225e-05 * ((slab72_unbound - slab73_unbound) / (    2.5e-05 / df72 +     2.5e-05 / df73) + vel72 * (        0.5 * slab72_unbound +         0.5 * slab73_unbound))
    jb72 <-   7.225e-05 * ((slab72_bound - slab73_bound) / (    2.5e-05 / db72 +     2.5e-05 / db73) + vel72 * (        0.5 * slab72_bound +         0.5 * slab73_bound))
    jf73 <- 7.31025e-05 * ((slab73_unbound - slab74_unbound) / (    2.5e-05 / df73 +     2.5e-05 / df74) + vel73 * (        0.5 * slab73_unbound +         0.5 * slab74_unbound))
    jb73 <- 7.31025e-05 * ((slab73_bound - slab74_bound) / (    2.5e-05 / db73 +     2.5e-05 / db74) + vel73 * (        0.5 * slab73_bound +         0.5 * slab74_bound))
    jf74 <-   7.396e-05 * ((slab74_unbound - slab75_unbound) / (    2.5e-05 / df74 +     2.5e-05 / df75) + vel74 * (        0.5 * slab74_unbound +         0.5 * slab75_unbound))
    jb74 <-   7.396e-05 * ((slab74_bound - slab75_bound) / (    2.5e-05 / db74 +     2.5e-05 / db75) + vel74 * (        0.5 * slab74_bound +         0.5 * slab75_bound))
    jf75 <- 7.48225e-05 * ((slab75_unbound - slab76_unbound) / (    2.5e-05 / df75 +     2.5e-05 / df76) + vel75 * (        0.5 * slab75_unbound +         0.5 * slab76_unbound))
    jb75 <- 7.48225e-05 * ((slab75_bound - slab76_bound) / (    2.5e-05 / db75 +     2.5e-05 / db76) + vel75 * (        0.5 * slab75_bound +         0.5 * slab76_bound))
    jf76 <-   7.569e-05 * ((slab76_unbound - slab77_unbound) / (    2.5e-05 / df76 +     2.5e-05 / df77) + vel76 * (        0.5 * slab76_unbound +         0.5 * slab77_unbound))
    jb76 <-   7.569e-05 * ((slab76_bound - slab77_bound) / (    2.5e-05 / db76 +     2.5e-05 / db77) + vel76 * (        0.5 * slab76_bound +         0.5 * slab77_bound))
    jf77 <- 7.65625e-05 * ((slab77_unbound - slab78_unbound) / (    2.5e-05 / df77 +     2.5e-05 / df78) + vel77 * (        0.5 * slab77_unbound +         0.5 * slab78_unbound))
    jb77 <- 7.65625e-05 * ((slab77_bound - slab78_bound) / (    2.5e-05 / db77 +     2.5e-05 / db78) + vel77 * (        0.5 * slab77_bound +         0.5 * slab78_bound))
    jf78 <-   7.744e-05 * ((slab78_unbound - slab79_unbound) / (    2.5e-05 / df78 +     2.5e-05 / df79) + vel78 * (        0.5 * slab78_unbound +         0.5 * slab79_unbound))
    jb78 <-   7.744e-05 * ((slab78_bound - slab79_bound) / (    2.5e-05 / db78 +     2.5e-05 / db79) + vel78 * (        0.5 * slab78_bound +         0.5 * slab79_bound))
    jf79 <- 7.83225e-05 * ((slab79_unbound - slab80_unbound) / (    2.5e-05 / df79 +     2.5e-05 / df80) + vel79 * (        0.5 * slab79_unbound +         0.5 * slab80_unbound))
    jb79 <- 7.83225e-05 * ((slab79_bound - slab80_bound) / (    2.5e-05 / db79 +     2.5e-05 / db80) + vel79 * (        0.5 * slab79_bound +         0.5 * slab80_bound))
    jf80 <-   7.921e-05 * ((slab80_unbound - slab81_unbound) / (    2.5e-05 / df80 +     2.5e-05 / df81) + vel80 * (        0.5 * slab80_unbound +         0.5 * slab81_unbound))
    jb80 <-   7.921e-05 * ((slab80_bound - slab81_bound) / (    2.5e-05 / db80 +     2.5e-05 / db81) + vel80 * (        0.5 * slab80_bound +         0.5 * slab81_bound))
    jf81 <- 8.01025e-05 * ((slab81_unbound - slab82_unbound) / (    2.5e-05 / df81 +     2.5e-05 / df82) + vel81 * (        0.5 * slab81_unbound +         0.5 * slab82_unbound))
    jb81 <- 8.01025e-05 * ((slab81_bound - slab82_bound) / (    2.5e-05 / db81 +     2.5e-05 / db82) + vel81 * (        0.5 * slab81_bound +         0.5 * slab82_bound))
    jf82 <-     8.1e-05 * ((slab82_unbound - slab83_unbound) / (    2.5e-05 / df82 +     2.5e-05 / df83) + vel82 * (        0.5 * slab82_unbound +         0.5 * slab83_unbound))
    jb82 <-     8.1e-05 * ((slab82_bound - slab83_bound) / (    2.5e-05 / db82 +     2.5e-05 / db83) + vel82 * (        0.5 * slab82_bound +         0.5 * slab83_bound))
    jf83 <- 8.19025e-05 * ((slab83_unbound - slab84_unbound) / (    2.5e-05 / df83 +     2.5e-05 / df84) + vel83 * (        0.5 * slab83_unbound +         0.5 * slab84_unbound))
    jb83 <- 8.19025e-05 * ((slab83_bound - slab84_bound) / (    2.5e-05 / db83 +     2.5e-05 / db84) + vel83 * (        0.5 * slab83_bound +         0.5 * slab84_bound))
    jf84 <-   8.281e-05 * ((slab84_unbound - slab85_unbound) / (    2.5e-05 / df84 +     2.5e-05 / df85) + vel84 * (        0.5 * slab84_unbound +         0.5 * slab85_unbound))
    jb84 <-   8.281e-05 * ((slab84_bound - slab85_bound) / (    2.5e-05 / db84 +     2.5e-05 / db85) + vel84 * (        0.5 * slab84_bound +         0.5 * slab85_bound))
    jf85 <- 8.37225e-05 * ((slab85_unbound - slab86_unbound) / (    2.5e-05 / df85 +     2.5e-05 / df86) + vel85 * (        0.5 * slab85_unbound +         0.5 * slab86_unbound))
    jb85 <- 8.37225e-05 * ((slab85_bound - slab86_bound) / (    2.5e-05 / db85 +     2.5e-05 / db86) + vel85 * (        0.5 * slab85_bound +         0.5 * slab86_bound))
    jf86 <-   8.464e-05 * ((slab86_unbound - slab87_unbound) / (    2.5e-05 / df86 +     2.5e-05 / df87) + vel86 * (        0.5 * slab86_unbound +         0.5 * slab87_unbound))
    jb86 <-   8.464e-05 * ((slab86_bound - slab87_bound) / (    2.5e-05 / db86 +     2.5e-05 / db87) + vel86 * (        0.5 * slab86_bound +         0.5 * slab87_bound))
    jf87 <- 8.55625e-05 * ((slab87_unbound - slab88_unbound) / (    2.5e-05 / df87 +     2.5e-05 / df88) + vel87 * (        0.5 * slab87_unbound +         0.5 * slab88_unbound))
    jb87 <- 8.55625e-05 * ((slab87_bound - slab88_bound) / (    2.5e-05 / db87 +     2.5e-05 / db88) + vel87 * (        0.5 * slab87_bound +         0.5 * slab88_bound))
    jf88 <-   8.649e-05 * ((slab88_unbound - slab89_unbound) / (    2.5e-05 / df88 +     2.5e-05 / df89) + vel88 * (        0.5 * slab88_unbound +         0.5 * slab89_unbound))
    jb88 <-   8.649e-05 * ((slab88_bound - slab89_bound) / (    2.5e-05 / db88 +     2.5e-05 / db89) + vel88 * (        0.5 * slab88_bound +         0.5 * slab89_bound))
    jf89 <- 8.74225e-05 * ((slab89_unbound - slab90_unbound) / (    2.5e-05 / df89 +     2.5e-05 / df90) + vel89 * (        0.5 * slab89_unbound +         0.5 * slab90_unbound))
    jb89 <- 8.74225e-05 * ((slab89_bound - slab90_bound) / (    2.5e-05 / db89 +     2.5e-05 / db90) + vel89 * (        0.5 * slab89_bound +         0.5 * slab90_bound))
    jf90 <-   8.836e-05 * ((slab90_unbound - slab91_unbound) / (    2.5e-05 / df90 +     2.5e-05 / df91) + vel90 * (        0.5 * slab90_unbound +         0.5 * slab91_unbound))
    jb90 <-   8.836e-05 * ((slab90_bound - slab91_bound) / (    2.5e-05 / db90 +     2.5e-05 / db91) + vel90 * (        0.5 * slab90_bound +         0.5 * slab91_bound))
    jf91 <- 8.93025e-05 * ((slab91_unbound - slab92_unbound) / (    2.5e-05 / df91 +     2.5e-05 / df92) + vel91 * (        0.5 * slab91_unbound +         0.5 * slab92_unbound))
    jb91 <- 8.93025e-05 * ((slab91_bound - slab92_bound) / (    2.5e-05 / db91 +     2.5e-05 / db92) + vel91 * (        0.5 * slab91_bound +         0.5 * slab92_bound))
    jf92 <-   9.025e-05 * ((slab92_unbound - slab93_unbound) / (    2.5e-05 / df92 +     2.5e-05 / df93) + vel92 * (        0.5 * slab92_unbound +         0.5 * slab93_unbound))
    jb92 <-   9.025e-05 * ((slab92_bound - slab93_bound) / (    2.5e-05 / db92 +     2.5e-05 / db93) + vel92 * (        0.5 * slab92_bound +         0.5 * slab93_bound))
    jf93 <- 9.12025e-05 * ((slab93_unbound - slab94_unbound) / (    2.5e-05 / df93 +     2.5e-05 / df94) + vel93 * (        0.5 * slab93_unbound +         0.5 * slab94_unbound))
    jb93 <- 9.12025e-05 * ((slab93_bound - slab94_bound) / (    2.5e-05 / db93 +     2.5e-05 / db94) + vel93 * (        0.5 * slab93_bound +         0.5 * slab94_bound))
    jf94 <-   9.216e-05 * ((slab94_unbound - slab95_unbound) / (    2.5e-05 / df94 +     2.5e-05 / df95) + vel94 * (        0.5 * slab94_unbound +         0.5 * slab95_unbound))
    jb94 <-   9.216e-05 * ((slab94_bound - slab95_bound) / (    2.5e-05 / db94 +     2.5e-05 / db95) + vel94 * (        0.5 * slab94_bound +         0.5 * slab95_bound))
    jf95 <- 9.31225e-05 * ((slab95_unbound - slab96_unbound) / (    2.5e-05 / df95 +     2.5e-05 / df96) + vel95 * (        0.5 * slab95_unbound +         0.5 * slab96_unbound))
    jb95 <- 9.31225e-05 * ((slab95_bound - slab96_bound) / (    2.5e-05 / db95 +     2.5e-05 / db96) + vel95 * (        0.5 * slab95_bound +         0.5 * slab96_bound))
    jf96 <-   9.409e-05 * ((slab96_unbound - slab97_unbound) / (    2.5e-05 / df96 +     2.5e-05 / df97) + vel96 * (        0.5 * slab96_unbound +         0.5 * slab97_unbound))
    jb96 <-   9.409e-05 * ((slab96_bound - slab97_bound) / (    2.5e-05 / db96 +     2.5e-05 / db97) + vel96 * (        0.5 * slab96_bound +         0.5 * slab97_bound))
    jf97 <- 9.50625e-05 * ((slab97_unbound - slab98_unbound) / (    2.5e-05 / df97 +     2.5e-05 / df98) + vel97 * (        0.5 * slab97_unbound +         0.5 * slab98_unbound))
    jb97 <- 9.50625e-05 * ((slab97_bound - slab98_bound) / (    2.5e-05 / db97 +     2.5e-05 / db98) + vel97 * (        0.5 * slab97_bound +         0.5 * slab98_bound))
    jf98 <-   9.604e-05 * ((slab98_unbound - slab99_unbound) / (    2.5e-05 / df98 +     2.5e-05 / df99) + vel98 * (        0.5 * slab98_unbound +         0.5 * slab99_unbound))
    jb98 <-   9.604e-05 * ((slab98_bound - slab99_bound) / (    2.5e-05 / db98 +     2.5e-05 / db99) + vel98 * (        0.5 * slab98_bound +         0.5 * slab99_bound))
    jf99 <- 9.70225e-05 * ((slab99_unbound - slab100_unbound) / (    2.5e-05 / df99 +     2.5e-05 / df100) + vel99 * (        0.5 * slab99_unbound +         0.5 * slab100_unbound))
    jb99 <- 9.70225e-05 * ((slab99_bound - slab100_bound) / (    2.5e-05 / db99 +     2.5e-05 / db100) + vel99 * (        0.5 * slab99_bound +         0.5 * slab100_bound))
    jf100 <-   9.801e-05 * ((slab100_unbound - slab101_unbound) / (    2.5e-05 / df100 +     2.5e-05 / df101) + vel100 * (        0.5 * slab100_unbound +         0.5 * slab101_unbound))
    jb100 <-   9.801e-05 * ((slab100_bound - slab101_bound) / (    2.5e-05 / db100 +     2.5e-05 / db101) + vel100 * (        0.5 * slab100_bound +         0.5 * slab101_bound))
    jf101 <- 9.90025e-05 * ((slab101_unbound - slab102_unbound) / (    2.5e-05 / df101 +     2.5e-05 / df102) + vel101 * (        0.5 * slab101_unbound +         0.5 * slab102_unbound))
    jb101 <- 9.90025e-05 * ((slab101_bound - slab102_bound) / (    2.5e-05 / db101 +     2.5e-05 / db102) + vel101 * (        0.5 * slab101_bound +         0.5 * slab102_bound))
    jf102 <-      0.0001 * ((slab102_unbound - slab103_unbound) / (    2.5e-05 / df102 +     2.5e-05 / d_normal_unbound) + vel102 * (        0.5 * slab102_unbound +         0.5 * slab103_unbound))
    jb102 <-      0.0001 * ((slab102_bound - slab103_bound) / (    2.5e-05 / db102 +     2.5e-05 / d_normal_bound) + vel102 * (        0.5 * slab102_bound +         0.5 * slab103_bound))
    jf103 <- 0.0001010025 * ((slab103_unbound - slab104_unbound) / (    2.5e-05 / d_normal_unbound +     2.5e-05 / d_normal_unbound) + vel103 * (        0.5 * slab103_unbound +         0.5 * slab104_unbound))
    jb103 <- 0.0001010025 * ((slab103_bound - slab104_bound) / (    2.5e-05 / d_normal_bound +     2.5e-05 / d_normal_bound) + vel103 * (        0.5 * slab103_bound +         0.5 * slab104_bound))
    jf104 <-  0.00010201 * ((slab104_unbound - slab105_unbound) / (    2.5e-05 / d_normal_unbound +     2.5e-05 / d_normal_unbound) + vel104 * (        0.5 * slab104_unbound +         0.5 * slab105_unbound))
    jb104 <-  0.00010201 * ((slab104_bound - slab105_bound) / (    2.5e-05 / d_normal_bound +     2.5e-05 / d_normal_bound) + vel104 * (        0.5 * slab104_bound +         0.5 * slab105_bound))
    jf105 <- 0.0001030225 * ((slab105_unbound - slab106_unbound) / (    2.5e-05 / d_normal_unbound +     2.5e-05 / d_normal_unbound) + vel105 * (        0.5 * slab105_unbound +         0.5 * slab106_unbound))
    jb105 <- 0.0001030225 * ((slab105_bound - slab106_bound) / (    2.5e-05 / d_normal_bound +     2.5e-05 / d_normal_bound) + vel105 * (        0.5 * slab105_bound +         0.5 * slab106_bound))
    jf106 <-  0.00010404 * ((slab106_unbound - slab107_unbound) / (    2.5e-05 / d_normal_unbound +     2.5e-05 / d_normal_unbound) + vel106 * (        0.5 * slab106_unbound +         0.5 * slab107_unbound))
    jb106 <-  0.00010404 * ((slab106_bound - slab107_bound) / (    2.5e-05 / d_normal_bound +     2.5e-05 / d_normal_bound) + vel106 * (        0.5 * slab106_bound +         0.5 * slab107_bound))
    jf107 <- 0.0001050625 * ((slab107_unbound - slab108_unbound) / (    2.5e-05 / d_normal_unbound +     2.5e-05 / d_normal_unbound) + vel107 * (        0.5 * slab107_unbound +         0.5 * slab108_unbound))
    jb107 <- 0.0001050625 * ((slab107_bound - slab108_bound) / (    2.5e-05 / d_normal_bound +     2.5e-05 / d_normal_bound) + vel107 * (        0.5 * slab107_bound +         0.5 * slab108_bound))
    jf108 <-  0.00010609 * ((slab108_unbound - slab109_unbound) / (    2.5e-05 / d_normal_unbound +     2.5e-05 / d_normal_unbound) + vel108 * (        0.5 * slab108_unbound +         0.5 * slab109_unbound))
    jb108 <-  0.00010609 * ((slab108_bound - slab109_bound) / (    2.5e-05 / d_normal_bound +     2.5e-05 / d_normal_bound) + vel108 * (        0.5 * slab108_bound +         0.5 * slab109_bound))
    jf109 <- 0.0001071225 * ((slab109_unbound - slab110_unbound) / (    2.5e-05 / d_normal_unbound +     2.5e-05 / d_normal_unbound) + vel109 * (        0.5 * slab109_unbound +         0.5 * slab110_unbound))
    jb109 <- 0.0001071225 * ((slab109_bound - slab110_bound) / (    2.5e-05 / d_normal_bound +     2.5e-05 / d_normal_bound) + vel109 * (        0.5 * slab109_bound +         0.5 * slab110_bound))
    jf110 <-  0.00010816 * ((slab110_unbound - slab111_unbound) / (    2.5e-05 / d_normal_unbound +     2.5e-05 / d_normal_unbound) + vel110 * (        0.5 * slab110_unbound +         0.5 * slab111_unbound))
    jb110 <-  0.00010816 * ((slab110_bound - slab111_bound) / (    2.5e-05 / d_normal_bound +     2.5e-05 / d_normal_bound) + vel110 * (        0.5 * slab110_bound +         0.5 * slab111_bound))
    jf111 <- 0.0001092025 * ((slab111_unbound - slab112_unbound) / (    2.5e-05 / d_normal_unbound +     2.5e-05 / d_normal_unbound) + vel111 * (        0.5 * slab111_unbound +         0.5 * slab112_unbound))
    jb111 <- 0.0001092025 * ((slab111_bound - slab112_bound) / (    2.5e-05 / d_normal_bound +     2.5e-05 / d_normal_bound) + vel111 * (        0.5 * slab111_bound +         0.5 * slab112_bound))
    jf112 <-  0.00011025 * ((slab112_unbound - slab113_unbound) / (    2.5e-05 / d_normal_unbound +       5e-05 / d_normal_unbound) + vel112 * (0.6666666667 * slab112_unbound + 0.3333333333 * slab113_unbound))
    jb112 <-  0.00011025 * ((slab112_bound - slab113_bound) / (    2.5e-05 / d_normal_bound +       5e-05 / d_normal_bound) + vel112 * (0.6666666667 * slab112_bound + 0.3333333333 * slab113_bound))
    jf113 <-  0.00011236 * ((slab113_unbound - slab114_unbound) / (      5e-05 / d_normal_unbound +       5e-05 / d_normal_unbound) + vel113 * (        0.5 * slab113_unbound +         0.5 * slab114_unbound))
    jb113 <-  0.00011236 * ((slab113_bound - slab114_bound) / (      5e-05 / d_normal_bound +       5e-05 / d_normal_bound) + vel113 * (        0.5 * slab113_bound +         0.5 * slab114_bound))
    jf114 <-  0.00011449 * ((slab114_unbound - slab115_unbound) / (      5e-05 / d_normal_unbound +       5e-05 / d_normal_unbound) + vel114 * (        0.5 * slab114_unbound +         0.5 * slab115_unbound))
    jb114 <-  0.00011449 * ((slab114_bound - slab115_bound) / (      5e-05 / d_normal_bound +       5e-05 / d_normal_bound) + vel114 * (        0.5 * slab114_bound +         0.5 * slab115_bound))
    jf115 <-  0.00011664 * ((slab115_unbound - slab116_unbound) / (      5e-05 / d_normal_unbound +       5e-05 / d_normal_unbound) + vel115 * (        0.5 * slab115_unbound +         0.5 * slab116_unbound))
    jb115 <-  0.00011664 * ((slab115_bound - slab116_bound) / (      5e-05 / d_normal_bound +       5e-05 / d_normal_bound) + vel115 * (        0.5 * slab115_bound +         0.5 * slab116_bound))
    jf116 <-  0.00011881 * ((slab116_unbound - slab117_unbound) / (      5e-05 / d_normal_unbound +       5e-05 / d_normal_unbound) + vel116 * (        0.5 * slab116_unbound +         0.5 * slab117_unbound))
    jb116 <-  0.00011881 * ((slab116_bound - slab117_bound) / (      5e-05 / d_normal_bound +       5e-05 / d_normal_bound) + vel116 * (        0.5 * slab116_bound +         0.5 * slab117_bound))
    jf117 <-    0.000121 * ((slab117_unbound - slab118_unbound) / (      5e-05 / d_normal_unbound +       5e-05 / d_normal_unbound) + vel117 * (        0.5 * slab117_unbound +         0.5 * slab118_unbound))
    jb117 <-    0.000121 * ((slab117_bound - slab118_bound) / (      5e-05 / d_normal_bound +       5e-05 / d_normal_bound) + vel117 * (        0.5 * slab117_bound +         0.5 * slab118_bound))
    jf118 <-  0.00012321 * ((slab118_unbound - slab119_unbound) / (      5e-05 / d_normal_unbound +       5e-05 / d_normal_unbound) + vel118 * (        0.5 * slab118_unbound +         0.5 * slab119_unbound))
    jb118 <-  0.00012321 * ((slab118_bound - slab119_bound) / (      5e-05 / d_normal_bound +       5e-05 / d_normal_bound) + vel118 * (        0.5 * slab118_bound +         0.5 * slab119_bound))
    jf119 <-  0.00012544 * ((slab119_unbound - slab120_unbound) / (      5e-05 / d_normal_unbound +       5e-05 / d_normal_unbound) + vel119 * (        0.5 * slab119_unbound +         0.5 * slab120_unbound))
    jb119 <-  0.00012544 * ((slab119_bound - slab120_bound) / (      5e-05 / d_normal_bound +       5e-05 / d_normal_bound) + vel119 * (        0.5 * slab119_bound +         0.5 * slab120_bound))
    jf120 <-  0.00012769 * ((slab120_unbound - slab121_unbound) / (      5e-05 / d_normal_unbound +       5e-05 / d_normal_unbound) + vel120 * (        0.5 * slab120_unbound +         0.5 * slab121_unbound))
    jb120 <-  0.00012769 * ((slab120_bound - slab121_bound) / (      5e-05 / d_normal_bound +       5e-05 / d_normal_bound) + vel120 * (        0.5 * slab120_bound +         0.5 * slab121_bound))
    jf121 <-  0.00012996 * ((slab121_unbound - slab122_unbound) / (      5e-05 / d_normal_unbound +       5e-05 / d_normal_unbound) + vel121 * (        0.5 * slab121_unbound +         0.5 * slab122_unbound))
    jb121 <-  0.00012996 * ((slab121_bound - slab122_bound) / (      5e-05 / d_normal_bound +       5e-05 / d_normal_bound) + vel121 * (        0.5 * slab121_bound +         0.5 * slab122_bound))
    jf122 <-  0.00013225 * ((slab122_unbound - slab123_unbound) / (      5e-05 / d_normal_unbound +    0.000125 / d_normal_unbound) + vel122 * (0.7142857143 * slab122_unbound + 0.2857142857 * slab123_unbound))
    jb122 <-  0.00013225 * ((slab122_bound - slab123_bound) / (      5e-05 / d_normal_bound +    0.000125 / d_normal_bound) + vel122 * (0.7142857143 * slab122_bound + 0.2857142857 * slab123_bound))
    jf123 <- 0.0001380625 * ((slab123_unbound - slab124_unbound) / (   0.000125 / d_normal_unbound +    0.000125 / d_normal_unbound) + vel123 * (        0.5 * slab123_unbound +         0.5 * slab124_unbound))
    jb123 <- 0.0001380625 * ((slab123_bound - slab124_bound) / (   0.000125 / d_normal_bound +    0.000125 / d_normal_bound) + vel123 * (        0.5 * slab123_bound +         0.5 * slab124_bound))
    jf124 <-    0.000144 * ((slab124_unbound - slab125_unbound) / (   0.000125 / d_normal_unbound +    0.000125 / d_normal_unbound) + vel124 * (        0.5 * slab124_unbound +         0.5 * slab125_unbound))
    jb124 <-    0.000144 * ((slab124_bound - slab125_bound) / (   0.000125 / d_normal_bound +    0.000125 / d_normal_bound) + vel124 * (        0.5 * slab124_bound +         0.5 * slab125_bound))
    jf125 <- 0.0001500625 * ((slab125_unbound - slab126_unbound) / (   0.000125 / d_normal_unbound +    0.000125 / d_normal_unbound) + vel125 * (        0.5 * slab125_unbound +         0.5 * slab126_unbound))
    jb125 <- 0.0001500625 * ((slab125_bound - slab126_bound) / (   0.000125 / d_normal_bound +    0.000125 / d_normal_bound) + vel125 * (        0.5 * slab125_bound +         0.5 * slab126_bound))
    jf126 <-  0.00015625 * ((slab126_unbound - slab127_unbound) / (   0.000125 / d_normal_unbound +    0.000125 / d_normal_unbound) + vel126 * (        0.5 * slab126_unbound +         0.5 * slab127_unbound))
    jb126 <-  0.00015625 * ((slab126_bound - slab127_bound) / (   0.000125 / d_normal_bound +    0.000125 / d_normal_bound) + vel126 * (        0.5 * slab126_bound +         0.5 * slab127_bound))
    jf127 <- 0.0001625625 * ((slab127_unbound - slab128_unbound) / (   0.000125 / d_normal_unbound +    0.000125 / d_normal_unbound) + vel127 * (        0.5 * slab127_unbound +         0.5 * slab128_unbound))
    jb127 <- 0.0001625625 * ((slab127_bound - slab128_bound) / (   0.000125 / d_normal_bound +    0.000125 / d_normal_bound) + vel127 * (        0.5 * slab127_bound +         0.5 * slab128_bound))
    jf128 <-    0.000169 * ((slab128_unbound - slab129_unbound) / (   0.000125 / d_normal_unbound +    0.000125 / d_normal_unbound) + vel128 * (        0.5 * slab128_unbound +         0.5 * slab129_unbound))
    jb128 <-    0.000169 * ((slab128_bound - slab129_bound) / (   0.000125 / d_normal_bound +    0.000125 / d_normal_bound) + vel128 * (        0.5 * slab128_bound +         0.5 * slab129_bound))
    jf129 <- 0.0001755625 * ((slab129_unbound - slab130_unbound) / (   0.000125 / d_normal_unbound +    0.000125 / d_normal_unbound) + vel129 * (        0.5 * slab129_unbound +         0.5 * slab130_unbound))
    jb129 <- 0.0001755625 * ((slab129_bound - slab130_bound) / (   0.000125 / d_normal_bound +    0.000125 / d_normal_bound) + vel129 * (        0.5 * slab129_bound +         0.5 * slab130_bound))
    jf130 <-  0.00018225 * ((slab130_unbound - slab131_unbound) / (   0.000125 / d_normal_unbound +     0.00025 / d_normal_unbound) + vel130 * (0.6666666667 * slab130_unbound + 0.3333333333 * slab131_unbound))
    jb130 <-  0.00018225 * ((slab130_bound - slab131_bound) / (   0.000125 / d_normal_bound +     0.00025 / d_normal_bound) + vel130 * (0.6666666667 * slab130_bound + 0.3333333333 * slab131_bound))
    jf131 <-    0.000196 * ((slab131_unbound - slab132_unbound) / (    0.00025 / d_normal_unbound +     0.00025 / d_normal_unbound) + vel131 * (        0.5 * slab131_unbound +         0.5 * slab132_unbound))
    jb131 <-    0.000196 * ((slab131_bound - slab132_bound) / (    0.00025 / d_normal_bound +     0.00025 / d_normal_bound) + vel131 * (        0.5 * slab131_bound +         0.5 * slab132_bound))
    jf132 <-  0.00021025 * ((slab132_unbound - slab133_unbound) / (    0.00025 / d_normal_unbound +     0.00025 / d_normal_unbound) + vel132 * (        0.5 * slab132_unbound +         0.5 * slab133_unbound))
    jb132 <-  0.00021025 * ((slab132_bound - slab133_bound) / (    0.00025 / d_normal_bound +     0.00025 / d_normal_bound) + vel132 * (        0.5 * slab132_bound +         0.5 * slab133_bound))

    # Shell balances (time in h; rates in the printed per-second units x 3600)
    src1 <- release * 1e-6 / (4 * pi * 1.162916667e-10)
    zin1 <- vmax_cell * slab1_unbound / (slab1_unbound + kecell)
    zef1 <- vmax_cell * intracell_slab1 / (intracell_slab1 + kc_cell)
    upt1 <- via1 * tumor_slab1 * (zin1 - zef1) * 1e-12
    d/dt(slab1_unbound) <- 3600 * ((0 - jf1) / 1.162916667e-10 + (kunbind_alb * slab1_bound - kbind_alb * slab1_unbound) - upt1 - via1 * g_tumor_unbound * slab1_unbound) + src1
    d/dt(slab1_bound) <- 3600 * ((0 - jb1) / 1.162916667e-10 - (kunbind_alb * slab1_bound - kbind_alb * slab1_unbound) - via1 * g_tumor_bound * slab1_bound)
    d/dt(intracell_slab1) <- 3600 * via1 * (zin1 - zef1)
    d/dt(tumor_slab1) <- 3600 * via1 * ((kgrow - kdeath) * tumor_slab1 - kkill * intracell_slab1 / (intracell_slab1 + ec50) * tumor_slab1 - kcrowd * tumor_slab1^2)
    zin2 <- vmax_cell * slab2_unbound / (slab2_unbound + kecell)
    zef2 <- vmax_cell * intracell_slab2 / (intracell_slab2 + kc_cell)
    upt2 <- via2 * tumor_slab2 * (zin2 - zef2) * 1e-12
    d/dt(slab2_unbound) <- 3600 * ((jf1 - jf2) / 1.240416667e-10 + (kunbind_alb * slab2_bound - kbind_alb * slab2_unbound) - upt2 - via2 * g_tumor_unbound * slab2_unbound)
    d/dt(slab2_bound) <- 3600 * ((jb1 - jb2) / 1.240416667e-10 - (kunbind_alb * slab2_bound - kbind_alb * slab2_unbound) - via2 * g_tumor_bound * slab2_bound)
    d/dt(intracell_slab2) <- 3600 * via2 * (zin2 - zef2)
    d/dt(tumor_slab2) <- 3600 * via2 * ((kgrow - kdeath) * tumor_slab2 - kkill * intracell_slab2 / (intracell_slab2 + ec50) * tumor_slab2 - kcrowd * tumor_slab2^2)
    zin3 <- vmax_cell * slab3_unbound / (slab3_unbound + kecell)
    zef3 <- vmax_cell * intracell_slab3 / (intracell_slab3 + kc_cell)
    upt3 <- via3 * tumor_slab3 * (zin3 - zef3) * 1e-12
    d/dt(slab3_unbound) <- 3600 * ((jf2 - jf3) / 1.320416667e-10 + (kunbind_alb * slab3_bound - kbind_alb * slab3_unbound) - upt3 - via3 * g_tumor_unbound * slab3_unbound)
    d/dt(slab3_bound) <- 3600 * ((jb2 - jb3) / 1.320416667e-10 - (kunbind_alb * slab3_bound - kbind_alb * slab3_unbound) - via3 * g_tumor_bound * slab3_bound)
    d/dt(intracell_slab3) <- 3600 * via3 * (zin3 - zef3)
    d/dt(tumor_slab3) <- 3600 * via3 * ((kgrow - kdeath) * tumor_slab3 - kkill * intracell_slab3 / (intracell_slab3 + ec50) * tumor_slab3 - kcrowd * tumor_slab3^2)
    zin4 <- vmax_cell * slab4_unbound / (slab4_unbound + kecell)
    zef4 <- vmax_cell * intracell_slab4 / (intracell_slab4 + kc_cell)
    upt4 <- via4 * tumor_slab4 * (zin4 - zef4) * 1e-12
    d/dt(slab4_unbound) <- 3600 * ((jf3 - jf4) / 1.402916667e-10 + (kunbind_alb * slab4_bound - kbind_alb * slab4_unbound) - upt4 - via4 * g_tumor_unbound * slab4_unbound)
    d/dt(slab4_bound) <- 3600 * ((jb3 - jb4) / 1.402916667e-10 - (kunbind_alb * slab4_bound - kbind_alb * slab4_unbound) - via4 * g_tumor_bound * slab4_bound)
    d/dt(intracell_slab4) <- 3600 * via4 * (zin4 - zef4)
    d/dt(tumor_slab4) <- 3600 * via4 * ((kgrow - kdeath) * tumor_slab4 - kkill * intracell_slab4 / (intracell_slab4 + ec50) * tumor_slab4 - kcrowd * tumor_slab4^2)
    zin5 <- vmax_cell * slab5_unbound / (slab5_unbound + kecell)
    zef5 <- vmax_cell * intracell_slab5 / (intracell_slab5 + kc_cell)
    upt5 <- via5 * tumor_slab5 * (zin5 - zef5) * 1e-12
    d/dt(slab5_unbound) <- 3600 * ((jf4 - jf5) / 1.487916667e-10 + (kunbind_alb * slab5_bound - kbind_alb * slab5_unbound) - upt5 - via5 * g_tumor_unbound * slab5_unbound)
    d/dt(slab5_bound) <- 3600 * ((jb4 - jb5) / 1.487916667e-10 - (kunbind_alb * slab5_bound - kbind_alb * slab5_unbound) - via5 * g_tumor_bound * slab5_bound)
    d/dt(intracell_slab5) <- 3600 * via5 * (zin5 - zef5)
    d/dt(tumor_slab5) <- 3600 * via5 * ((kgrow - kdeath) * tumor_slab5 - kkill * intracell_slab5 / (intracell_slab5 + ec50) * tumor_slab5 - kcrowd * tumor_slab5^2)
    zin6 <- vmax_cell * slab6_unbound / (slab6_unbound + kecell)
    zef6 <- vmax_cell * intracell_slab6 / (intracell_slab6 + kc_cell)
    upt6 <- via6 * tumor_slab6 * (zin6 - zef6) * 1e-12
    d/dt(slab6_unbound) <- 3600 * ((jf5 - jf6) / 1.575416667e-10 + (kunbind_alb * slab6_bound - kbind_alb * slab6_unbound) - upt6 - via6 * g_tumor_unbound * slab6_unbound)
    d/dt(slab6_bound) <- 3600 * ((jb5 - jb6) / 1.575416667e-10 - (kunbind_alb * slab6_bound - kbind_alb * slab6_unbound) - via6 * g_tumor_bound * slab6_bound)
    d/dt(intracell_slab6) <- 3600 * via6 * (zin6 - zef6)
    d/dt(tumor_slab6) <- 3600 * via6 * ((kgrow - kdeath) * tumor_slab6 - kkill * intracell_slab6 / (intracell_slab6 + ec50) * tumor_slab6 - kcrowd * tumor_slab6^2)
    zin7 <- vmax_cell * slab7_unbound / (slab7_unbound + kecell)
    zef7 <- vmax_cell * intracell_slab7 / (intracell_slab7 + kc_cell)
    upt7 <- via7 * tumor_slab7 * (zin7 - zef7) * 1e-12
    d/dt(slab7_unbound) <- 3600 * ((jf6 - jf7) / 1.665416667e-10 + (kunbind_alb * slab7_bound - kbind_alb * slab7_unbound) - upt7 - via7 * g_tumor_unbound * slab7_unbound)
    d/dt(slab7_bound) <- 3600 * ((jb6 - jb7) / 1.665416667e-10 - (kunbind_alb * slab7_bound - kbind_alb * slab7_unbound) - via7 * g_tumor_bound * slab7_bound)
    d/dt(intracell_slab7) <- 3600 * via7 * (zin7 - zef7)
    d/dt(tumor_slab7) <- 3600 * via7 * ((kgrow - kdeath) * tumor_slab7 - kkill * intracell_slab7 / (intracell_slab7 + ec50) * tumor_slab7 - kcrowd * tumor_slab7^2)
    zin8 <- vmax_cell * slab8_unbound / (slab8_unbound + kecell)
    zef8 <- vmax_cell * intracell_slab8 / (intracell_slab8 + kc_cell)
    upt8 <- via8 * tumor_slab8 * (zin8 - zef8) * 1e-12
    d/dt(slab8_unbound) <- 3600 * ((jf7 - jf8) / 1.757916667e-10 + (kunbind_alb * slab8_bound - kbind_alb * slab8_unbound) - upt8 - via8 * g_tumor_unbound * slab8_unbound)
    d/dt(slab8_bound) <- 3600 * ((jb7 - jb8) / 1.757916667e-10 - (kunbind_alb * slab8_bound - kbind_alb * slab8_unbound) - via8 * g_tumor_bound * slab8_bound)
    d/dt(intracell_slab8) <- 3600 * via8 * (zin8 - zef8)
    d/dt(tumor_slab8) <- 3600 * via8 * ((kgrow - kdeath) * tumor_slab8 - kkill * intracell_slab8 / (intracell_slab8 + ec50) * tumor_slab8 - kcrowd * tumor_slab8^2)
    zin9 <- vmax_cell * slab9_unbound / (slab9_unbound + kecell)
    zef9 <- vmax_cell * intracell_slab9 / (intracell_slab9 + kc_cell)
    upt9 <- via9 * tumor_slab9 * (zin9 - zef9) * 1e-12
    d/dt(slab9_unbound) <- 3600 * ((jf8 - jf9) / 1.852916667e-10 + (kunbind_alb * slab9_bound - kbind_alb * slab9_unbound) - upt9 - via9 * g_tumor_unbound * slab9_unbound)
    d/dt(slab9_bound) <- 3600 * ((jb8 - jb9) / 1.852916667e-10 - (kunbind_alb * slab9_bound - kbind_alb * slab9_unbound) - via9 * g_tumor_bound * slab9_bound)
    d/dt(intracell_slab9) <- 3600 * via9 * (zin9 - zef9)
    d/dt(tumor_slab9) <- 3600 * via9 * ((kgrow - kdeath) * tumor_slab9 - kkill * intracell_slab9 / (intracell_slab9 + ec50) * tumor_slab9 - kcrowd * tumor_slab9^2)
    zin10 <- vmax_cell * slab10_unbound / (slab10_unbound + kecell)
    zef10 <- vmax_cell * intracell_slab10 / (intracell_slab10 + kc_cell)
    upt10 <- via10 * tumor_slab10 * (zin10 - zef10) * 1e-12
    d/dt(slab10_unbound) <- 3600 * ((jf9 - jf10) / 1.950416667e-10 + (kunbind_alb * slab10_bound - kbind_alb * slab10_unbound) - upt10 - via10 * g_tumor_unbound * slab10_unbound)
    d/dt(slab10_bound) <- 3600 * ((jb9 - jb10) / 1.950416667e-10 - (kunbind_alb * slab10_bound - kbind_alb * slab10_unbound) - via10 * g_tumor_bound * slab10_bound)
    d/dt(intracell_slab10) <- 3600 * via10 * (zin10 - zef10)
    d/dt(tumor_slab10) <- 3600 * via10 * ((kgrow - kdeath) * tumor_slab10 - kkill * intracell_slab10 / (intracell_slab10 + ec50) * tumor_slab10 - kcrowd * tumor_slab10^2)
    zin11 <- vmax_cell * slab11_unbound / (slab11_unbound + kecell)
    zef11 <- vmax_cell * intracell_slab11 / (intracell_slab11 + kc_cell)
    upt11 <- via11 * tumor_slab11 * (zin11 - zef11) * 1e-12
    d/dt(slab11_unbound) <- 3600 * ((jf10 - jf11) / 2.050416667e-10 + (kunbind_alb * slab11_bound - kbind_alb * slab11_unbound) - upt11 - via11 * g_tumor_unbound * slab11_unbound)
    d/dt(slab11_bound) <- 3600 * ((jb10 - jb11) / 2.050416667e-10 - (kunbind_alb * slab11_bound - kbind_alb * slab11_unbound) - via11 * g_tumor_bound * slab11_bound)
    d/dt(intracell_slab11) <- 3600 * via11 * (zin11 - zef11)
    d/dt(tumor_slab11) <- 3600 * via11 * ((kgrow - kdeath) * tumor_slab11 - kkill * intracell_slab11 / (intracell_slab11 + ec50) * tumor_slab11 - kcrowd * tumor_slab11^2)
    zin12 <- vmax_cell * slab12_unbound / (slab12_unbound + kecell)
    zef12 <- vmax_cell * intracell_slab12 / (intracell_slab12 + kc_cell)
    upt12 <- via12 * tumor_slab12 * (zin12 - zef12) * 1e-12
    d/dt(slab12_unbound) <- 3600 * ((jf11 - jf12) / 2.152916667e-10 + (kunbind_alb * slab12_bound - kbind_alb * slab12_unbound) - upt12 - via12 * g_tumor_unbound * slab12_unbound)
    d/dt(slab12_bound) <- 3600 * ((jb11 - jb12) / 2.152916667e-10 - (kunbind_alb * slab12_bound - kbind_alb * slab12_unbound) - via12 * g_tumor_bound * slab12_bound)
    d/dt(intracell_slab12) <- 3600 * via12 * (zin12 - zef12)
    d/dt(tumor_slab12) <- 3600 * via12 * ((kgrow - kdeath) * tumor_slab12 - kkill * intracell_slab12 / (intracell_slab12 + ec50) * tumor_slab12 - kcrowd * tumor_slab12^2)
    zin13 <- vmax_cell * slab13_unbound / (slab13_unbound + kecell)
    zef13 <- vmax_cell * intracell_slab13 / (intracell_slab13 + kc_cell)
    upt13 <- via13 * tumor_slab13 * (zin13 - zef13) * 1e-12
    d/dt(slab13_unbound) <- 3600 * ((jf12 - jf13) / 2.257916667e-10 + (kunbind_alb * slab13_bound - kbind_alb * slab13_unbound) - upt13 - via13 * g_tumor_unbound * slab13_unbound)
    d/dt(slab13_bound) <- 3600 * ((jb12 - jb13) / 2.257916667e-10 - (kunbind_alb * slab13_bound - kbind_alb * slab13_unbound) - via13 * g_tumor_bound * slab13_bound)
    d/dt(intracell_slab13) <- 3600 * via13 * (zin13 - zef13)
    d/dt(tumor_slab13) <- 3600 * via13 * ((kgrow - kdeath) * tumor_slab13 - kkill * intracell_slab13 / (intracell_slab13 + ec50) * tumor_slab13 - kcrowd * tumor_slab13^2)
    zin14 <- vmax_cell * slab14_unbound / (slab14_unbound + kecell)
    zef14 <- vmax_cell * intracell_slab14 / (intracell_slab14 + kc_cell)
    upt14 <- via14 * tumor_slab14 * (zin14 - zef14) * 1e-12
    d/dt(slab14_unbound) <- 3600 * ((jf13 - jf14) / 2.365416667e-10 + (kunbind_alb * slab14_bound - kbind_alb * slab14_unbound) - upt14 - via14 * g_tumor_unbound * slab14_unbound)
    d/dt(slab14_bound) <- 3600 * ((jb13 - jb14) / 2.365416667e-10 - (kunbind_alb * slab14_bound - kbind_alb * slab14_unbound) - via14 * g_tumor_bound * slab14_bound)
    d/dt(intracell_slab14) <- 3600 * via14 * (zin14 - zef14)
    d/dt(tumor_slab14) <- 3600 * via14 * ((kgrow - kdeath) * tumor_slab14 - kkill * intracell_slab14 / (intracell_slab14 + ec50) * tumor_slab14 - kcrowd * tumor_slab14^2)
    zin15 <- vmax_cell * slab15_unbound / (slab15_unbound + kecell)
    zef15 <- vmax_cell * intracell_slab15 / (intracell_slab15 + kc_cell)
    upt15 <- via15 * tumor_slab15 * (zin15 - zef15) * 1e-12
    d/dt(slab15_unbound) <- 3600 * ((jf14 - jf15) / 2.475416667e-10 + (kunbind_alb * slab15_bound - kbind_alb * slab15_unbound) - upt15 - via15 * g_tumor_unbound * slab15_unbound)
    d/dt(slab15_bound) <- 3600 * ((jb14 - jb15) / 2.475416667e-10 - (kunbind_alb * slab15_bound - kbind_alb * slab15_unbound) - via15 * g_tumor_bound * slab15_bound)
    d/dt(intracell_slab15) <- 3600 * via15 * (zin15 - zef15)
    d/dt(tumor_slab15) <- 3600 * via15 * ((kgrow - kdeath) * tumor_slab15 - kkill * intracell_slab15 / (intracell_slab15 + ec50) * tumor_slab15 - kcrowd * tumor_slab15^2)
    zin16 <- vmax_cell * slab16_unbound / (slab16_unbound + kecell)
    zef16 <- vmax_cell * intracell_slab16 / (intracell_slab16 + kc_cell)
    upt16 <- via16 * tumor_slab16 * (zin16 - zef16) * 1e-12
    d/dt(slab16_unbound) <- 3600 * ((jf15 - jf16) / 2.587916667e-10 + (kunbind_alb * slab16_bound - kbind_alb * slab16_unbound) - upt16 - via16 * g_tumor_unbound * slab16_unbound)
    d/dt(slab16_bound) <- 3600 * ((jb15 - jb16) / 2.587916667e-10 - (kunbind_alb * slab16_bound - kbind_alb * slab16_unbound) - via16 * g_tumor_bound * slab16_bound)
    d/dt(intracell_slab16) <- 3600 * via16 * (zin16 - zef16)
    d/dt(tumor_slab16) <- 3600 * via16 * ((kgrow - kdeath) * tumor_slab16 - kkill * intracell_slab16 / (intracell_slab16 + ec50) * tumor_slab16 - kcrowd * tumor_slab16^2)
    zin17 <- vmax_cell * slab17_unbound / (slab17_unbound + kecell)
    zef17 <- vmax_cell * intracell_slab17 / (intracell_slab17 + kc_cell)
    upt17 <- via17 * tumor_slab17 * (zin17 - zef17) * 1e-12
    d/dt(slab17_unbound) <- 3600 * ((jf16 - jf17) / 2.702916667e-10 + (kunbind_alb * slab17_bound - kbind_alb * slab17_unbound) - upt17 - via17 * g_tumor_unbound * slab17_unbound)
    d/dt(slab17_bound) <- 3600 * ((jb16 - jb17) / 2.702916667e-10 - (kunbind_alb * slab17_bound - kbind_alb * slab17_unbound) - via17 * g_tumor_bound * slab17_bound)
    d/dt(intracell_slab17) <- 3600 * via17 * (zin17 - zef17)
    d/dt(tumor_slab17) <- 3600 * via17 * ((kgrow - kdeath) * tumor_slab17 - kkill * intracell_slab17 / (intracell_slab17 + ec50) * tumor_slab17 - kcrowd * tumor_slab17^2)
    zin18 <- vmax_cell * slab18_unbound / (slab18_unbound + kecell)
    zef18 <- vmax_cell * intracell_slab18 / (intracell_slab18 + kc_cell)
    upt18 <- via18 * tumor_slab18 * (zin18 - zef18) * 1e-12
    d/dt(slab18_unbound) <- 3600 * ((jf17 - jf18) / 2.820416667e-10 + (kunbind_alb * slab18_bound - kbind_alb * slab18_unbound) - upt18 - via18 * g_tumor_unbound * slab18_unbound)
    d/dt(slab18_bound) <- 3600 * ((jb17 - jb18) / 2.820416667e-10 - (kunbind_alb * slab18_bound - kbind_alb * slab18_unbound) - via18 * g_tumor_bound * slab18_bound)
    d/dt(intracell_slab18) <- 3600 * via18 * (zin18 - zef18)
    d/dt(tumor_slab18) <- 3600 * via18 * ((kgrow - kdeath) * tumor_slab18 - kkill * intracell_slab18 / (intracell_slab18 + ec50) * tumor_slab18 - kcrowd * tumor_slab18^2)
    zin19 <- vmax_cell * slab19_unbound / (slab19_unbound + kecell)
    zef19 <- vmax_cell * intracell_slab19 / (intracell_slab19 + kc_cell)
    upt19 <- via19 * tumor_slab19 * (zin19 - zef19) * 1e-12
    d/dt(slab19_unbound) <- 3600 * ((jf18 - jf19) / 2.940416667e-10 + (kunbind_alb * slab19_bound - kbind_alb * slab19_unbound) - upt19 - via19 * g_tumor_unbound * slab19_unbound)
    d/dt(slab19_bound) <- 3600 * ((jb18 - jb19) / 2.940416667e-10 - (kunbind_alb * slab19_bound - kbind_alb * slab19_unbound) - via19 * g_tumor_bound * slab19_bound)
    d/dt(intracell_slab19) <- 3600 * via19 * (zin19 - zef19)
    d/dt(tumor_slab19) <- 3600 * via19 * ((kgrow - kdeath) * tumor_slab19 - kkill * intracell_slab19 / (intracell_slab19 + ec50) * tumor_slab19 - kcrowd * tumor_slab19^2)
    zin20 <- vmax_cell * slab20_unbound / (slab20_unbound + kecell)
    zef20 <- vmax_cell * intracell_slab20 / (intracell_slab20 + kc_cell)
    upt20 <- via20 * tumor_slab20 * (zin20 - zef20) * 1e-12
    d/dt(slab20_unbound) <- 3600 * ((jf19 - jf20) / 3.062916667e-10 + (kunbind_alb * slab20_bound - kbind_alb * slab20_unbound) - upt20 - via20 * g_tumor_unbound * slab20_unbound)
    d/dt(slab20_bound) <- 3600 * ((jb19 - jb20) / 3.062916667e-10 - (kunbind_alb * slab20_bound - kbind_alb * slab20_unbound) - via20 * g_tumor_bound * slab20_bound)
    d/dt(intracell_slab20) <- 3600 * via20 * (zin20 - zef20)
    d/dt(tumor_slab20) <- 3600 * via20 * ((kgrow - kdeath) * tumor_slab20 - kkill * intracell_slab20 / (intracell_slab20 + ec50) * tumor_slab20 - kcrowd * tumor_slab20^2)
    zin21 <- vmax_cell * slab21_unbound / (slab21_unbound + kecell)
    zef21 <- vmax_cell * intracell_slab21 / (intracell_slab21 + kc_cell)
    upt21 <- via21 * tumor_slab21 * (zin21 - zef21) * 1e-12
    d/dt(slab21_unbound) <- 3600 * ((jf20 - jf21) / 6.503333333e-10 + (kunbind_alb * slab21_bound - kbind_alb * slab21_unbound) - upt21 - via21 * g_tumor_unbound * slab21_unbound)
    d/dt(slab21_bound) <- 3600 * ((jb20 - jb21) / 6.503333333e-10 - (kunbind_alb * slab21_bound - kbind_alb * slab21_unbound) - via21 * g_tumor_bound * slab21_bound)
    d/dt(intracell_slab21) <- 3600 * via21 * (zin21 - zef21)
    d/dt(tumor_slab21) <- 3600 * via21 * ((kgrow - kdeath) * tumor_slab21 - kkill * intracell_slab21 / (intracell_slab21 + ec50) * tumor_slab21 - kcrowd * tumor_slab21^2)
    zin22 <- vmax_cell * slab22_unbound / (slab22_unbound + kecell)
    zef22 <- vmax_cell * intracell_slab22 / (intracell_slab22 + kc_cell)
    upt22 <- via22 * tumor_slab22 * (zin22 - zef22) * 1e-12
    d/dt(slab22_unbound) <- 3600 * ((jf21 - jf22) / 7.023333333e-10 + (kunbind_alb * slab22_bound - kbind_alb * slab22_unbound) - upt22 - via22 * g_tumor_unbound * slab22_unbound)
    d/dt(slab22_bound) <- 3600 * ((jb21 - jb22) / 7.023333333e-10 - (kunbind_alb * slab22_bound - kbind_alb * slab22_unbound) - via22 * g_tumor_bound * slab22_bound)
    d/dt(intracell_slab22) <- 3600 * via22 * (zin22 - zef22)
    d/dt(tumor_slab22) <- 3600 * via22 * ((kgrow - kdeath) * tumor_slab22 - kkill * intracell_slab22 / (intracell_slab22 + ec50) * tumor_slab22 - kcrowd * tumor_slab22^2)
    zin23 <- vmax_cell * slab23_unbound / (slab23_unbound + kecell)
    zef23 <- vmax_cell * intracell_slab23 / (intracell_slab23 + kc_cell)
    upt23 <- via23 * tumor_slab23 * (zin23 - zef23) * 1e-12
    d/dt(slab23_unbound) <- 3600 * ((jf22 - jf23) / 7.563333333e-10 + (kunbind_alb * slab23_bound - kbind_alb * slab23_unbound) - upt23 - via23 * g_tumor_unbound * slab23_unbound)
    d/dt(slab23_bound) <- 3600 * ((jb22 - jb23) / 7.563333333e-10 - (kunbind_alb * slab23_bound - kbind_alb * slab23_unbound) - via23 * g_tumor_bound * slab23_bound)
    d/dt(intracell_slab23) <- 3600 * via23 * (zin23 - zef23)
    d/dt(tumor_slab23) <- 3600 * via23 * ((kgrow - kdeath) * tumor_slab23 - kkill * intracell_slab23 / (intracell_slab23 + ec50) * tumor_slab23 - kcrowd * tumor_slab23^2)
    zin24 <- vmax_cell * slab24_unbound / (slab24_unbound + kecell)
    zef24 <- vmax_cell * intracell_slab24 / (intracell_slab24 + kc_cell)
    upt24 <- via24 * tumor_slab24 * (zin24 - zef24) * 1e-12
    d/dt(slab24_unbound) <- 3600 * ((jf23 - jf24) / 8.123333333e-10 + (kunbind_alb * slab24_bound - kbind_alb * slab24_unbound) - upt24 - via24 * g_tumor_unbound * slab24_unbound)
    d/dt(slab24_bound) <- 3600 * ((jb23 - jb24) / 8.123333333e-10 - (kunbind_alb * slab24_bound - kbind_alb * slab24_unbound) - via24 * g_tumor_bound * slab24_bound)
    d/dt(intracell_slab24) <- 3600 * via24 * (zin24 - zef24)
    d/dt(tumor_slab24) <- 3600 * via24 * ((kgrow - kdeath) * tumor_slab24 - kkill * intracell_slab24 / (intracell_slab24 + ec50) * tumor_slab24 - kcrowd * tumor_slab24^2)
    zin25 <- vmax_cell * slab25_unbound / (slab25_unbound + kecell)
    zef25 <- vmax_cell * intracell_slab25 / (intracell_slab25 + kc_cell)
    upt25 <- via25 * tumor_slab25 * (zin25 - zef25) * 1e-12
    d/dt(slab25_unbound) <- 3600 * ((jf24 - jf25) / 8.703333333e-10 + (kunbind_alb * slab25_bound - kbind_alb * slab25_unbound) - upt25 - via25 * g_tumor_unbound * slab25_unbound)
    d/dt(slab25_bound) <- 3600 * ((jb24 - jb25) / 8.703333333e-10 - (kunbind_alb * slab25_bound - kbind_alb * slab25_unbound) - via25 * g_tumor_bound * slab25_bound)
    d/dt(intracell_slab25) <- 3600 * via25 * (zin25 - zef25)
    d/dt(tumor_slab25) <- 3600 * via25 * ((kgrow - kdeath) * tumor_slab25 - kkill * intracell_slab25 / (intracell_slab25 + ec50) * tumor_slab25 - kcrowd * tumor_slab25^2)
    zin26 <- vmax_cell * slab26_unbound / (slab26_unbound + kecell)
    zef26 <- vmax_cell * intracell_slab26 / (intracell_slab26 + kc_cell)
    upt26 <- via26 * tumor_slab26 * (zin26 - zef26) * 1e-12
    d/dt(slab26_unbound) <- 3600 * ((jf25 - jf26) / 9.303333333e-10 + (kunbind_alb * slab26_bound - kbind_alb * slab26_unbound) - upt26 - via26 * g_tumor_unbound * slab26_unbound)
    d/dt(slab26_bound) <- 3600 * ((jb25 - jb26) / 9.303333333e-10 - (kunbind_alb * slab26_bound - kbind_alb * slab26_unbound) - via26 * g_tumor_bound * slab26_bound)
    d/dt(intracell_slab26) <- 3600 * via26 * (zin26 - zef26)
    d/dt(tumor_slab26) <- 3600 * via26 * ((kgrow - kdeath) * tumor_slab26 - kkill * intracell_slab26 / (intracell_slab26 + ec50) * tumor_slab26 - kcrowd * tumor_slab26^2)
    zin27 <- vmax_cell * slab27_unbound / (slab27_unbound + kecell)
    zef27 <- vmax_cell * intracell_slab27 / (intracell_slab27 + kc_cell)
    upt27 <- via27 * tumor_slab27 * (zin27 - zef27) * 1e-12
    d/dt(slab27_unbound) <- 3600 * ((jf26 - jf27) / 9.923333333e-10 + (kunbind_alb * slab27_bound - kbind_alb * slab27_unbound) - upt27 - via27 * g_tumor_unbound * slab27_unbound)
    d/dt(slab27_bound) <- 3600 * ((jb26 - jb27) / 9.923333333e-10 - (kunbind_alb * slab27_bound - kbind_alb * slab27_unbound) - via27 * g_tumor_bound * slab27_bound)
    d/dt(intracell_slab27) <- 3600 * via27 * (zin27 - zef27)
    d/dt(tumor_slab27) <- 3600 * via27 * ((kgrow - kdeath) * tumor_slab27 - kkill * intracell_slab27 / (intracell_slab27 + ec50) * tumor_slab27 - kcrowd * tumor_slab27^2)
    zin28 <- vmax_cell * slab28_unbound / (slab28_unbound + kecell)
    zef28 <- vmax_cell * intracell_slab28 / (intracell_slab28 + kc_cell)
    upt28 <- via28 * tumor_slab28 * (zin28 - zef28) * 1e-12
    d/dt(slab28_unbound) <- 3600 * ((jf27 - jf28) / 1.056333333e-09 + (kunbind_alb * slab28_bound - kbind_alb * slab28_unbound) - upt28 - via28 * g_tumor_unbound * slab28_unbound)
    d/dt(slab28_bound) <- 3600 * ((jb27 - jb28) / 1.056333333e-09 - (kunbind_alb * slab28_bound - kbind_alb * slab28_unbound) - via28 * g_tumor_bound * slab28_bound)
    d/dt(intracell_slab28) <- 3600 * via28 * (zin28 - zef28)
    d/dt(tumor_slab28) <- 3600 * via28 * ((kgrow - kdeath) * tumor_slab28 - kkill * intracell_slab28 / (intracell_slab28 + ec50) * tumor_slab28 - kcrowd * tumor_slab28^2)
    zin29 <- vmax_cell * slab29_unbound / (slab29_unbound + kecell)
    zef29 <- vmax_cell * intracell_slab29 / (intracell_slab29 + kc_cell)
    upt29 <- via29 * tumor_slab29 * (zin29 - zef29) * 1e-12
    d/dt(slab29_unbound) <- 3600 * ((jf28 - jf29) / 1.122333333e-09 + (kunbind_alb * slab29_bound - kbind_alb * slab29_unbound) - upt29 - via29 * g_tumor_unbound * slab29_unbound)
    d/dt(slab29_bound) <- 3600 * ((jb28 - jb29) / 1.122333333e-09 - (kunbind_alb * slab29_bound - kbind_alb * slab29_unbound) - via29 * g_tumor_bound * slab29_bound)
    d/dt(intracell_slab29) <- 3600 * via29 * (zin29 - zef29)
    d/dt(tumor_slab29) <- 3600 * via29 * ((kgrow - kdeath) * tumor_slab29 - kkill * intracell_slab29 / (intracell_slab29 + ec50) * tumor_slab29 - kcrowd * tumor_slab29^2)
    zin30 <- vmax_cell * slab30_unbound / (slab30_unbound + kecell)
    zef30 <- vmax_cell * intracell_slab30 / (intracell_slab30 + kc_cell)
    upt30 <- via30 * tumor_slab30 * (zin30 - zef30) * 1e-12
    d/dt(slab30_unbound) <- 3600 * ((jf29 - jf30) / 1.190333333e-09 + (kunbind_alb * slab30_bound - kbind_alb * slab30_unbound) - upt30 - via30 * g_tumor_unbound * slab30_unbound)
    d/dt(slab30_bound) <- 3600 * ((jb29 - jb30) / 1.190333333e-09 - (kunbind_alb * slab30_bound - kbind_alb * slab30_unbound) - via30 * g_tumor_bound * slab30_bound)
    d/dt(intracell_slab30) <- 3600 * via30 * (zin30 - zef30)
    d/dt(tumor_slab30) <- 3600 * via30 * ((kgrow - kdeath) * tumor_slab30 - kkill * intracell_slab30 / (intracell_slab30 + ec50) * tumor_slab30 - kcrowd * tumor_slab30^2)
    zin31 <- vmax_cell * slab31_unbound / (slab31_unbound + kecell)
    zef31 <- vmax_cell * intracell_slab31 / (intracell_slab31 + kc_cell)
    upt31 <- via31 * tumor_slab31 * (zin31 - zef31) * 1e-12
    d/dt(slab31_unbound) <- 3600 * ((jf30 - jf31) / 3.286458333e-09 + (kunbind_alb * slab31_bound - kbind_alb * slab31_unbound) - upt31 - via31 * g_tumor_unbound * slab31_unbound)
    d/dt(slab31_bound) <- 3600 * ((jb30 - jb31) / 3.286458333e-09 - (kunbind_alb * slab31_bound - kbind_alb * slab31_unbound) - via31 * g_tumor_bound * slab31_bound)
    d/dt(intracell_slab31) <- 3600 * via31 * (zin31 - zef31)
    d/dt(tumor_slab31) <- 3600 * via31 * ((kgrow - kdeath) * tumor_slab31 - kkill * intracell_slab31 / (intracell_slab31 + ec50) * tumor_slab31 - kcrowd * tumor_slab31^2)
    zin32 <- vmax_cell * slab32_unbound / (slab32_unbound + kecell)
    zef32 <- vmax_cell * intracell_slab32 / (intracell_slab32 + kc_cell)
    upt32 <- via32 * tumor_slab32 * (zin32 - zef32) * 1e-12
    d/dt(slab32_unbound) <- 3600 * ((jf31 - jf32) / 3.755208333e-09 + (kunbind_alb * slab32_bound - kbind_alb * slab32_unbound) - upt32 - via32 * g_tumor_unbound * slab32_unbound)
    d/dt(slab32_bound) <- 3600 * ((jb31 - jb32) / 3.755208333e-09 - (kunbind_alb * slab32_bound - kbind_alb * slab32_unbound) - via32 * g_tumor_bound * slab32_bound)
    d/dt(intracell_slab32) <- 3600 * via32 * (zin32 - zef32)
    d/dt(tumor_slab32) <- 3600 * via32 * ((kgrow - kdeath) * tumor_slab32 - kkill * intracell_slab32 / (intracell_slab32 + ec50) * tumor_slab32 - kcrowd * tumor_slab32^2)
    zin33 <- vmax_cell * slab33_unbound / (slab33_unbound + kecell)
    zef33 <- vmax_cell * intracell_slab33 / (intracell_slab33 + kc_cell)
    upt33 <- via33 * tumor_slab33 * (zin33 - zef33) * 1e-12
    d/dt(slab33_unbound) <- 3600 * ((jf32 - jf33) / 4.255208333e-09 + (kunbind_alb * slab33_bound - kbind_alb * slab33_unbound) - upt33 - via33 * g_tumor_unbound * slab33_unbound)
    d/dt(slab33_bound) <- 3600 * ((jb32 - jb33) / 4.255208333e-09 - (kunbind_alb * slab33_bound - kbind_alb * slab33_unbound) - via33 * g_tumor_bound * slab33_bound)
    d/dt(intracell_slab33) <- 3600 * via33 * (zin33 - zef33)
    d/dt(tumor_slab33) <- 3600 * via33 * ((kgrow - kdeath) * tumor_slab33 - kkill * intracell_slab33 / (intracell_slab33 + ec50) * tumor_slab33 - kcrowd * tumor_slab33^2)
    zin34 <- vmax_cell * slab34_unbound / (slab34_unbound + kecell)
    zef34 <- vmax_cell * intracell_slab34 / (intracell_slab34 + kc_cell)
    upt34 <- via34 * tumor_slab34 * (zin34 - zef34) * 1e-12
    d/dt(slab34_unbound) <- 3600 * ((jf33 - jf34) / 4.786458333e-09 + (kunbind_alb * slab34_bound - kbind_alb * slab34_unbound) - upt34 - via34 * g_tumor_unbound * slab34_unbound)
    d/dt(slab34_bound) <- 3600 * ((jb33 - jb34) / 4.786458333e-09 - (kunbind_alb * slab34_bound - kbind_alb * slab34_unbound) - via34 * g_tumor_bound * slab34_bound)
    d/dt(intracell_slab34) <- 3600 * via34 * (zin34 - zef34)
    d/dt(tumor_slab34) <- 3600 * via34 * ((kgrow - kdeath) * tumor_slab34 - kkill * intracell_slab34 / (intracell_slab34 + ec50) * tumor_slab34 - kcrowd * tumor_slab34^2)
    zin35 <- vmax_cell * slab35_unbound / (slab35_unbound + kecell)
    zef35 <- vmax_cell * intracell_slab35 / (intracell_slab35 + kc_cell)
    upt35 <- via35 * tumor_slab35 * (zin35 - zef35) * 1e-12
    d/dt(slab35_unbound) <- 3600 * ((jf34 - jf35) / 5.348958333e-09 + (kunbind_alb * slab35_bound - kbind_alb * slab35_unbound) - upt35 - via35 * g_tumor_unbound * slab35_unbound)
    d/dt(slab35_bound) <- 3600 * ((jb34 - jb35) / 5.348958333e-09 - (kunbind_alb * slab35_bound - kbind_alb * slab35_unbound) - via35 * g_tumor_bound * slab35_bound)
    d/dt(intracell_slab35) <- 3600 * via35 * (zin35 - zef35)
    d/dt(tumor_slab35) <- 3600 * via35 * ((kgrow - kdeath) * tumor_slab35 - kkill * intracell_slab35 / (intracell_slab35 + ec50) * tumor_slab35 - kcrowd * tumor_slab35^2)
    zin36 <- vmax_cell * slab36_unbound / (slab36_unbound + kecell)
    zef36 <- vmax_cell * intracell_slab36 / (intracell_slab36 + kc_cell)
    upt36 <- via36 * tumor_slab36 * (zin36 - zef36) * 1e-12
    d/dt(slab36_unbound) <- 3600 * ((jf35 - jf36) / 5.942708333e-09 + (kunbind_alb * slab36_bound - kbind_alb * slab36_unbound) - upt36 - via36 * g_tumor_unbound * slab36_unbound)
    d/dt(slab36_bound) <- 3600 * ((jb35 - jb36) / 5.942708333e-09 - (kunbind_alb * slab36_bound - kbind_alb * slab36_unbound) - via36 * g_tumor_bound * slab36_bound)
    d/dt(intracell_slab36) <- 3600 * via36 * (zin36 - zef36)
    d/dt(tumor_slab36) <- 3600 * via36 * ((kgrow - kdeath) * tumor_slab36 - kkill * intracell_slab36 / (intracell_slab36 + ec50) * tumor_slab36 - kcrowd * tumor_slab36^2)
    zin37 <- vmax_cell * slab37_unbound / (slab37_unbound + kecell)
    zef37 <- vmax_cell * intracell_slab37 / (intracell_slab37 + kc_cell)
    upt37 <- via37 * tumor_slab37 * (zin37 - zef37) * 1e-12
    d/dt(slab37_unbound) <- 3600 * ((jf36 - jf37) / 6.567708333e-09 + (kunbind_alb * slab37_bound - kbind_alb * slab37_unbound) - upt37 - via37 * g_tumor_unbound * slab37_unbound)
    d/dt(slab37_bound) <- 3600 * ((jb36 - jb37) / 6.567708333e-09 - (kunbind_alb * slab37_bound - kbind_alb * slab37_unbound) - via37 * g_tumor_bound * slab37_bound)
    d/dt(intracell_slab37) <- 3600 * via37 * (zin37 - zef37)
    d/dt(tumor_slab37) <- 3600 * via37 * ((kgrow - kdeath) * tumor_slab37 - kkill * intracell_slab37 / (intracell_slab37 + ec50) * tumor_slab37 - kcrowd * tumor_slab37^2)
    zin38 <- vmax_cell * slab38_unbound / (slab38_unbound + kecell)
    zef38 <- vmax_cell * intracell_slab38 / (intracell_slab38 + kc_cell)
    upt38 <- via38 * tumor_slab38 * (zin38 - zef38) * 1e-12
    d/dt(slab38_unbound) <- 3600 * ((jf37 - jf38) / 7.223958333e-09 + (kunbind_alb * slab38_bound - kbind_alb * slab38_unbound) - upt38 - via38 * g_tumor_unbound * slab38_unbound)
    d/dt(slab38_bound) <- 3600 * ((jb37 - jb38) / 7.223958333e-09 - (kunbind_alb * slab38_bound - kbind_alb * slab38_unbound) - via38 * g_tumor_bound * slab38_bound)
    d/dt(intracell_slab38) <- 3600 * via38 * (zin38 - zef38)
    d/dt(tumor_slab38) <- 3600 * via38 * ((kgrow - kdeath) * tumor_slab38 - kkill * intracell_slab38 / (intracell_slab38 + ec50) * tumor_slab38 - kcrowd * tumor_slab38^2)
    zin39 <- vmax_cell * slab39_unbound / (slab39_unbound + kecell)
    zef39 <- vmax_cell * intracell_slab39 / (intracell_slab39 + kc_cell)
    upt39 <- via39 * tumor_slab39 * (zin39 - zef39) * 1e-12
    d/dt(slab39_unbound) <- 3600 * ((jf38 - jf39) / 7.911458333e-09 + (kunbind_alb * slab39_bound - kbind_alb * slab39_unbound) - upt39 - via39 * g_tumor_unbound * slab39_unbound)
    d/dt(slab39_bound) <- 3600 * ((jb38 - jb39) / 7.911458333e-09 - (kunbind_alb * slab39_bound - kbind_alb * slab39_unbound) - via39 * g_tumor_bound * slab39_bound)
    d/dt(intracell_slab39) <- 3600 * via39 * (zin39 - zef39)
    d/dt(tumor_slab39) <- 3600 * via39 * ((kgrow - kdeath) * tumor_slab39 - kkill * intracell_slab39 / (intracell_slab39 + ec50) * tumor_slab39 - kcrowd * tumor_slab39^2)
    zin40 <- vmax_cell * slab40_unbound / (slab40_unbound + kecell)
    zef40 <- vmax_cell * intracell_slab40 / (intracell_slab40 + kc_cell)
    upt40 <- via40 * tumor_slab40 * (zin40 - zef40) * 1e-12
    d/dt(slab40_unbound) <- 3600 * ((jf39 - jf40) / 8.630208333e-09 + (kunbind_alb * slab40_bound - kbind_alb * slab40_unbound) - upt40 - via40 * g_tumor_unbound * slab40_unbound)
    d/dt(slab40_bound) <- 3600 * ((jb39 - jb40) / 8.630208333e-09 - (kunbind_alb * slab40_bound - kbind_alb * slab40_unbound) - via40 * g_tumor_bound * slab40_bound)
    d/dt(intracell_slab40) <- 3600 * via40 * (zin40 - zef40)
    d/dt(tumor_slab40) <- 3600 * via40 * ((kgrow - kdeath) * tumor_slab40 - kkill * intracell_slab40 / (intracell_slab40 + ec50) * tumor_slab40 - kcrowd * tumor_slab40^2)
    zin41 <- vmax_cell * slab41_unbound / (slab41_unbound + kecell)
    zef41 <- vmax_cell * intracell_slab41 / (intracell_slab41 + kc_cell)
    upt41 <- via41 * tumor_slab41 * (zin41 - zef41) * 1e-12
    d/dt(slab41_unbound) <- 3600 * ((jf40 - jf41) / 9.380208333e-09 + (kunbind_alb * slab41_bound - kbind_alb * slab41_unbound) - upt41 - via41 * g_tumor_unbound * slab41_unbound)
    d/dt(slab41_bound) <- 3600 * ((jb40 - jb41) / 9.380208333e-09 - (kunbind_alb * slab41_bound - kbind_alb * slab41_unbound) - via41 * g_tumor_bound * slab41_bound)
    d/dt(intracell_slab41) <- 3600 * via41 * (zin41 - zef41)
    d/dt(tumor_slab41) <- 3600 * via41 * ((kgrow - kdeath) * tumor_slab41 - kkill * intracell_slab41 / (intracell_slab41 + ec50) * tumor_slab41 - kcrowd * tumor_slab41^2)
    zin42 <- vmax_cell * slab42_unbound / (slab42_unbound + kecell)
    zef42 <- vmax_cell * intracell_slab42 / (intracell_slab42 + kc_cell)
    upt42 <- via42 * tumor_slab42 * (zin42 - zef42) * 1e-12
    d/dt(slab42_unbound) <- 3600 * ((jf41 - jf42) / 1.016145833e-08 + (kunbind_alb * slab42_bound - kbind_alb * slab42_unbound) - upt42 - via42 * g_tumor_unbound * slab42_unbound)
    d/dt(slab42_bound) <- 3600 * ((jb41 - jb42) / 1.016145833e-08 - (kunbind_alb * slab42_bound - kbind_alb * slab42_unbound) - via42 * g_tumor_bound * slab42_bound)
    d/dt(intracell_slab42) <- 3600 * via42 * (zin42 - zef42)
    d/dt(tumor_slab42) <- 3600 * via42 * ((kgrow - kdeath) * tumor_slab42 - kkill * intracell_slab42 / (intracell_slab42 + ec50) * tumor_slab42 - kcrowd * tumor_slab42^2)
    zin43 <- vmax_cell * slab43_unbound / (slab43_unbound + kecell)
    zef43 <- vmax_cell * intracell_slab43 / (intracell_slab43 + kc_cell)
    upt43 <- via43 * tumor_slab43 * (zin43 - zef43) * 1e-12
    d/dt(slab43_unbound) <- 3600 * ((jf42 - jf43) / 4.290333333e-09 + (kunbind_alb * slab43_bound - kbind_alb * slab43_unbound) - upt43 - via43 * g_tumor_unbound * slab43_unbound)
    d/dt(slab43_bound) <- 3600 * ((jb42 - jb43) / 4.290333333e-09 - (kunbind_alb * slab43_bound - kbind_alb * slab43_unbound) - via43 * g_tumor_bound * slab43_bound)
    d/dt(intracell_slab43) <- 3600 * via43 * (zin43 - zef43)
    d/dt(tumor_slab43) <- 3600 * via43 * ((kgrow - kdeath) * tumor_slab43 - kkill * intracell_slab43 / (intracell_slab43 + ec50) * tumor_slab43 - kcrowd * tumor_slab43^2)
    zin44 <- vmax_cell * slab44_unbound / (slab44_unbound + kecell)
    zef44 <- vmax_cell * intracell_slab44 / (intracell_slab44 + kc_cell)
    upt44 <- via44 * tumor_slab44 * (zin44 - zef44) * 1e-12
    d/dt(slab44_unbound) <- 3600 * ((jf43 - jf44) / 4.422333333e-09 + (kunbind_alb * slab44_bound - kbind_alb * slab44_unbound) - upt44 - via44 * g_tumor_unbound * slab44_unbound)
    d/dt(slab44_bound) <- 3600 * ((jb43 - jb44) / 4.422333333e-09 - (kunbind_alb * slab44_bound - kbind_alb * slab44_unbound) - via44 * g_tumor_bound * slab44_bound)
    d/dt(intracell_slab44) <- 3600 * via44 * (zin44 - zef44)
    d/dt(tumor_slab44) <- 3600 * via44 * ((kgrow - kdeath) * tumor_slab44 - kkill * intracell_slab44 / (intracell_slab44 + ec50) * tumor_slab44 - kcrowd * tumor_slab44^2)
    zin45 <- vmax_cell * slab45_unbound / (slab45_unbound + kecell)
    zef45 <- vmax_cell * intracell_slab45 / (intracell_slab45 + kc_cell)
    upt45 <- via45 * tumor_slab45 * (zin45 - zef45) * 1e-12
    d/dt(slab45_unbound) <- 3600 * ((jf44 - jf45) / 4.556333333e-09 + (kunbind_alb * slab45_bound - kbind_alb * slab45_unbound) - upt45 - via45 * g_tumor_unbound * slab45_unbound)
    d/dt(slab45_bound) <- 3600 * ((jb44 - jb45) / 4.556333333e-09 - (kunbind_alb * slab45_bound - kbind_alb * slab45_unbound) - via45 * g_tumor_bound * slab45_bound)
    d/dt(intracell_slab45) <- 3600 * via45 * (zin45 - zef45)
    d/dt(tumor_slab45) <- 3600 * via45 * ((kgrow - kdeath) * tumor_slab45 - kkill * intracell_slab45 / (intracell_slab45 + ec50) * tumor_slab45 - kcrowd * tumor_slab45^2)
    zin46 <- vmax_cell * slab46_unbound / (slab46_unbound + kecell)
    zef46 <- vmax_cell * intracell_slab46 / (intracell_slab46 + kc_cell)
    upt46 <- via46 * tumor_slab46 * (zin46 - zef46) * 1e-12
    d/dt(slab46_unbound) <- 3600 * ((jf45 - jf46) / 4.692333333e-09 + (kunbind_alb * slab46_bound - kbind_alb * slab46_unbound) - upt46 - via46 * g_tumor_unbound * slab46_unbound)
    d/dt(slab46_bound) <- 3600 * ((jb45 - jb46) / 4.692333333e-09 - (kunbind_alb * slab46_bound - kbind_alb * slab46_unbound) - via46 * g_tumor_bound * slab46_bound)
    d/dt(intracell_slab46) <- 3600 * via46 * (zin46 - zef46)
    d/dt(tumor_slab46) <- 3600 * via46 * ((kgrow - kdeath) * tumor_slab46 - kkill * intracell_slab46 / (intracell_slab46 + ec50) * tumor_slab46 - kcrowd * tumor_slab46^2)
    zin47 <- vmax_cell * slab47_unbound / (slab47_unbound + kecell)
    zef47 <- vmax_cell * intracell_slab47 / (intracell_slab47 + kc_cell)
    upt47 <- via47 * tumor_slab47 * (zin47 - zef47) * 1e-12
    d/dt(slab47_unbound) <- 3600 * ((jf46 - jf47) / 4.830333333e-09 + (kunbind_alb * slab47_bound - kbind_alb * slab47_unbound) - upt47 - via47 * g_tumor_unbound * slab47_unbound)
    d/dt(slab47_bound) <- 3600 * ((jb46 - jb47) / 4.830333333e-09 - (kunbind_alb * slab47_bound - kbind_alb * slab47_unbound) - via47 * g_tumor_bound * slab47_bound)
    d/dt(intracell_slab47) <- 3600 * via47 * (zin47 - zef47)
    d/dt(tumor_slab47) <- 3600 * via47 * ((kgrow - kdeath) * tumor_slab47 - kkill * intracell_slab47 / (intracell_slab47 + ec50) * tumor_slab47 - kcrowd * tumor_slab47^2)
    zin48 <- vmax_cell * slab48_unbound / (slab48_unbound + kecell)
    zef48 <- vmax_cell * intracell_slab48 / (intracell_slab48 + kc_cell)
    upt48 <- via48 * tumor_slab48 * (zin48 - zef48) * 1e-12
    d/dt(slab48_unbound) <- 3600 * ((jf47 - jf48) / 4.970333333e-09 + (kunbind_alb * slab48_bound - kbind_alb * slab48_unbound) - upt48 - via48 * g_tumor_unbound * slab48_unbound)
    d/dt(slab48_bound) <- 3600 * ((jb47 - jb48) / 4.970333333e-09 - (kunbind_alb * slab48_bound - kbind_alb * slab48_unbound) - via48 * g_tumor_bound * slab48_bound)
    d/dt(intracell_slab48) <- 3600 * via48 * (zin48 - zef48)
    d/dt(tumor_slab48) <- 3600 * via48 * ((kgrow - kdeath) * tumor_slab48 - kkill * intracell_slab48 / (intracell_slab48 + ec50) * tumor_slab48 - kcrowd * tumor_slab48^2)
    zin49 <- vmax_cell * slab49_unbound / (slab49_unbound + kecell)
    zef49 <- vmax_cell * intracell_slab49 / (intracell_slab49 + kc_cell)
    upt49 <- via49 * tumor_slab49 * (zin49 - zef49) * 1e-12
    d/dt(slab49_unbound) <- 3600 * ((jf48 - jf49) / 5.112333333e-09 + (kunbind_alb * slab49_bound - kbind_alb * slab49_unbound) - upt49 - via49 * g_tumor_unbound * slab49_unbound)
    d/dt(slab49_bound) <- 3600 * ((jb48 - jb49) / 5.112333333e-09 - (kunbind_alb * slab49_bound - kbind_alb * slab49_unbound) - via49 * g_tumor_bound * slab49_bound)
    d/dt(intracell_slab49) <- 3600 * via49 * (zin49 - zef49)
    d/dt(tumor_slab49) <- 3600 * via49 * ((kgrow - kdeath) * tumor_slab49 - kkill * intracell_slab49 / (intracell_slab49 + ec50) * tumor_slab49 - kcrowd * tumor_slab49^2)
    zin50 <- vmax_cell * slab50_unbound / (slab50_unbound + kecell)
    zef50 <- vmax_cell * intracell_slab50 / (intracell_slab50 + kc_cell)
    upt50 <- via50 * tumor_slab50 * (zin50 - zef50) * 1e-12
    d/dt(slab50_unbound) <- 3600 * ((jf49 - jf50) / 5.256333333e-09 + (kunbind_alb * slab50_bound - kbind_alb * slab50_unbound) - upt50 - via50 * g_tumor_unbound * slab50_unbound)
    d/dt(slab50_bound) <- 3600 * ((jb49 - jb50) / 5.256333333e-09 - (kunbind_alb * slab50_bound - kbind_alb * slab50_unbound) - via50 * g_tumor_bound * slab50_bound)
    d/dt(intracell_slab50) <- 3600 * via50 * (zin50 - zef50)
    d/dt(tumor_slab50) <- 3600 * via50 * ((kgrow - kdeath) * tumor_slab50 - kkill * intracell_slab50 / (intracell_slab50 + ec50) * tumor_slab50 - kcrowd * tumor_slab50^2)
    zin51 <- vmax_cell * slab51_unbound / (slab51_unbound + kecell)
    zef51 <- vmax_cell * intracell_slab51 / (intracell_slab51 + kc_cell)
    upt51 <- via51 * tumor_slab51 * (zin51 - zef51) * 1e-12
    d/dt(slab51_unbound) <- 3600 * ((jf50 - jf51) / 5.402333333e-09 + (kunbind_alb * slab51_bound - kbind_alb * slab51_unbound) - upt51 - via51 * g_tumor_unbound * slab51_unbound)
    d/dt(slab51_bound) <- 3600 * ((jb50 - jb51) / 5.402333333e-09 - (kunbind_alb * slab51_bound - kbind_alb * slab51_unbound) - via51 * g_tumor_bound * slab51_bound)
    d/dt(intracell_slab51) <- 3600 * via51 * (zin51 - zef51)
    d/dt(tumor_slab51) <- 3600 * via51 * ((kgrow - kdeath) * tumor_slab51 - kkill * intracell_slab51 / (intracell_slab51 + ec50) * tumor_slab51 - kcrowd * tumor_slab51^2)
    zin52 <- vmax_cell * slab52_unbound / (slab52_unbound + kecell)
    zef52 <- vmax_cell * intracell_slab52 / (intracell_slab52 + kc_cell)
    upt52 <- via52 * tumor_slab52 * (zin52 - zef52) * 1e-12
    d/dt(slab52_unbound) <- 3600 * ((jf51 - jf52) / 5.550333333e-09 + (kunbind_alb * slab52_bound - kbind_alb * slab52_unbound) - upt52 - via52 * g_tumor_unbound * slab52_unbound)
    d/dt(slab52_bound) <- 3600 * ((jb51 - jb52) / 5.550333333e-09 - (kunbind_alb * slab52_bound - kbind_alb * slab52_unbound) - via52 * g_tumor_bound * slab52_bound)
    d/dt(intracell_slab52) <- 3600 * via52 * (zin52 - zef52)
    d/dt(tumor_slab52) <- 3600 * via52 * ((kgrow - kdeath) * tumor_slab52 - kkill * intracell_slab52 / (intracell_slab52 + ec50) * tumor_slab52 - kcrowd * tumor_slab52^2)
    zin53 <- vmax_cell * slab53_unbound / (slab53_unbound + kecell)
    zef53 <- vmax_cell * intracell_slab53 / (intracell_slab53 + kc_cell)
    upt53 <- via53 * tumor_slab53 * (zin53 - zef53) * 1e-12
    d/dt(slab53_unbound) <- 3600 * ((jf52 - jf53) / 2.831291667e-09 + (kunbind_alb * slab53_bound - kbind_alb * slab53_unbound) - upt53 - via53 * g_tumor_unbound * slab53_unbound)
    d/dt(slab53_bound) <- 3600 * ((jb52 - jb53) / 2.831291667e-09 - (kunbind_alb * slab53_bound - kbind_alb * slab53_unbound) - via53 * g_tumor_bound * slab53_bound)
    d/dt(intracell_slab53) <- 3600 * via53 * (zin53 - zef53)
    d/dt(tumor_slab53) <- 3600 * via53 * ((kgrow - kdeath) * tumor_slab53 - kkill * intracell_slab53 / (intracell_slab53 + ec50) * tumor_slab53 - kcrowd * tumor_slab53^2)
    zin54 <- vmax_cell * slab54_unbound / (slab54_unbound + kecell)
    zef54 <- vmax_cell * intracell_slab54 / (intracell_slab54 + kc_cell)
    upt54 <- via54 * tumor_slab54 * (zin54 - zef54) * 1e-12
    d/dt(slab54_unbound) <- 3600 * ((jf53 - jf54) / 2.869041667e-09 + (kunbind_alb * slab54_bound - kbind_alb * slab54_unbound) - upt54 - via54 * g_tumor_unbound * slab54_unbound)
    d/dt(slab54_bound) <- 3600 * ((jb53 - jb54) / 2.869041667e-09 - (kunbind_alb * slab54_bound - kbind_alb * slab54_unbound) - via54 * g_tumor_bound * slab54_bound)
    d/dt(intracell_slab54) <- 3600 * via54 * (zin54 - zef54)
    d/dt(tumor_slab54) <- 3600 * via54 * ((kgrow - kdeath) * tumor_slab54 - kkill * intracell_slab54 / (intracell_slab54 + ec50) * tumor_slab54 - kcrowd * tumor_slab54^2)
    zin55 <- vmax_cell * slab55_unbound / (slab55_unbound + kecell)
    zef55 <- vmax_cell * intracell_slab55 / (intracell_slab55 + kc_cell)
    upt55 <- via55 * tumor_slab55 * (zin55 - zef55) * 1e-12
    d/dt(slab55_unbound) <- 3600 * ((jf54 - jf55) / 2.907041667e-09 + (kunbind_alb * slab55_bound - kbind_alb * slab55_unbound) - upt55 - via55 * g_tumor_unbound * slab55_unbound)
    d/dt(slab55_bound) <- 3600 * ((jb54 - jb55) / 2.907041667e-09 - (kunbind_alb * slab55_bound - kbind_alb * slab55_unbound) - via55 * g_tumor_bound * slab55_bound)
    d/dt(intracell_slab55) <- 3600 * via55 * (zin55 - zef55)
    d/dt(tumor_slab55) <- 3600 * via55 * ((kgrow - kdeath) * tumor_slab55 - kkill * intracell_slab55 / (intracell_slab55 + ec50) * tumor_slab55 - kcrowd * tumor_slab55^2)
    zin56 <- vmax_cell * slab56_unbound / (slab56_unbound + kecell)
    zef56 <- vmax_cell * intracell_slab56 / (intracell_slab56 + kc_cell)
    upt56 <- via56 * tumor_slab56 * (zin56 - zef56) * 1e-12
    d/dt(slab56_unbound) <- 3600 * ((jf55 - jf56) / 2.945291667e-09 + (kunbind_alb * slab56_bound - kbind_alb * slab56_unbound) - upt56 - via56 * g_tumor_unbound * slab56_unbound)
    d/dt(slab56_bound) <- 3600 * ((jb55 - jb56) / 2.945291667e-09 - (kunbind_alb * slab56_bound - kbind_alb * slab56_unbound) - via56 * g_tumor_bound * slab56_bound)
    d/dt(intracell_slab56) <- 3600 * via56 * (zin56 - zef56)
    d/dt(tumor_slab56) <- 3600 * via56 * ((kgrow - kdeath) * tumor_slab56 - kkill * intracell_slab56 / (intracell_slab56 + ec50) * tumor_slab56 - kcrowd * tumor_slab56^2)
    zin57 <- vmax_cell * slab57_unbound / (slab57_unbound + kecell)
    zef57 <- vmax_cell * intracell_slab57 / (intracell_slab57 + kc_cell)
    upt57 <- via57 * tumor_slab57 * (zin57 - zef57) * 1e-12
    d/dt(slab57_unbound) <- 3600 * ((jf56 - jf57) / 2.983791667e-09 + (kunbind_alb * slab57_bound - kbind_alb * slab57_unbound) - upt57 - via57 * g_tumor_unbound * slab57_unbound)
    d/dt(slab57_bound) <- 3600 * ((jb56 - jb57) / 2.983791667e-09 - (kunbind_alb * slab57_bound - kbind_alb * slab57_unbound) - via57 * g_tumor_bound * slab57_bound)
    d/dt(intracell_slab57) <- 3600 * via57 * (zin57 - zef57)
    d/dt(tumor_slab57) <- 3600 * via57 * ((kgrow - kdeath) * tumor_slab57 - kkill * intracell_slab57 / (intracell_slab57 + ec50) * tumor_slab57 - kcrowd * tumor_slab57^2)
    zin58 <- vmax_cell * slab58_unbound / (slab58_unbound + kecell)
    zef58 <- vmax_cell * intracell_slab58 / (intracell_slab58 + kc_cell)
    upt58 <- via58 * tumor_slab58 * (zin58 - zef58) * 1e-12
    d/dt(slab58_unbound) <- 3600 * ((jf57 - jf58) / 3.022541667e-09 + (kunbind_alb * slab58_bound - kbind_alb * slab58_unbound) - upt58 - via58 * g_tumor_unbound * slab58_unbound)
    d/dt(slab58_bound) <- 3600 * ((jb57 - jb58) / 3.022541667e-09 - (kunbind_alb * slab58_bound - kbind_alb * slab58_unbound) - via58 * g_tumor_bound * slab58_bound)
    d/dt(intracell_slab58) <- 3600 * via58 * (zin58 - zef58)
    d/dt(tumor_slab58) <- 3600 * via58 * ((kgrow - kdeath) * tumor_slab58 - kkill * intracell_slab58 / (intracell_slab58 + ec50) * tumor_slab58 - kcrowd * tumor_slab58^2)
    zin59 <- vmax_cell * slab59_unbound / (slab59_unbound + kecell)
    zef59 <- vmax_cell * intracell_slab59 / (intracell_slab59 + kc_cell)
    upt59 <- via59 * tumor_slab59 * (zin59 - zef59) * 1e-12
    d/dt(slab59_unbound) <- 3600 * ((jf58 - jf59) / 3.061541667e-09 + (kunbind_alb * slab59_bound - kbind_alb * slab59_unbound) - upt59 - via59 * g_tumor_unbound * slab59_unbound)
    d/dt(slab59_bound) <- 3600 * ((jb58 - jb59) / 3.061541667e-09 - (kunbind_alb * slab59_bound - kbind_alb * slab59_unbound) - via59 * g_tumor_bound * slab59_bound)
    d/dt(intracell_slab59) <- 3600 * via59 * (zin59 - zef59)
    d/dt(tumor_slab59) <- 3600 * via59 * ((kgrow - kdeath) * tumor_slab59 - kkill * intracell_slab59 / (intracell_slab59 + ec50) * tumor_slab59 - kcrowd * tumor_slab59^2)
    zin60 <- vmax_cell * slab60_unbound / (slab60_unbound + kecell)
    zef60 <- vmax_cell * intracell_slab60 / (intracell_slab60 + kc_cell)
    upt60 <- via60 * tumor_slab60 * (zin60 - zef60) * 1e-12
    d/dt(slab60_unbound) <- 3600 * ((jf59 - jf60) / 3.100791667e-09 + (kunbind_alb * slab60_bound - kbind_alb * slab60_unbound) - upt60 - via60 * g_tumor_unbound * slab60_unbound)
    d/dt(slab60_bound) <- 3600 * ((jb59 - jb60) / 3.100791667e-09 - (kunbind_alb * slab60_bound - kbind_alb * slab60_unbound) - via60 * g_tumor_bound * slab60_bound)
    d/dt(intracell_slab60) <- 3600 * via60 * (zin60 - zef60)
    d/dt(tumor_slab60) <- 3600 * via60 * ((kgrow - kdeath) * tumor_slab60 - kkill * intracell_slab60 / (intracell_slab60 + ec50) * tumor_slab60 - kcrowd * tumor_slab60^2)
    zin61 <- vmax_cell * slab61_unbound / (slab61_unbound + kecell)
    zef61 <- vmax_cell * intracell_slab61 / (intracell_slab61 + kc_cell)
    upt61 <- via61 * tumor_slab61 * (zin61 - zef61) * 1e-12
    d/dt(slab61_unbound) <- 3600 * ((jf60 - jf61) / 3.140291667e-09 + (kunbind_alb * slab61_bound - kbind_alb * slab61_unbound) - upt61 - via61 * g_tumor_unbound * slab61_unbound)
    d/dt(slab61_bound) <- 3600 * ((jb60 - jb61) / 3.140291667e-09 - (kunbind_alb * slab61_bound - kbind_alb * slab61_unbound) - via61 * g_tumor_bound * slab61_bound)
    d/dt(intracell_slab61) <- 3600 * via61 * (zin61 - zef61)
    d/dt(tumor_slab61) <- 3600 * via61 * ((kgrow - kdeath) * tumor_slab61 - kkill * intracell_slab61 / (intracell_slab61 + ec50) * tumor_slab61 - kcrowd * tumor_slab61^2)
    zin62 <- vmax_cell * slab62_unbound / (slab62_unbound + kecell)
    zef62 <- vmax_cell * intracell_slab62 / (intracell_slab62 + kc_cell)
    upt62 <- via62 * tumor_slab62 * (zin62 - zef62) * 1e-12
    d/dt(slab62_unbound) <- 3600 * ((jf61 - jf62) / 3.180041667e-09 + (kunbind_alb * slab62_bound - kbind_alb * slab62_unbound) - upt62 - via62 * g_tumor_unbound * slab62_unbound)
    d/dt(slab62_bound) <- 3600 * ((jb61 - jb62) / 3.180041667e-09 - (kunbind_alb * slab62_bound - kbind_alb * slab62_unbound) - via62 * g_tumor_bound * slab62_bound)
    d/dt(intracell_slab62) <- 3600 * via62 * (zin62 - zef62)
    d/dt(tumor_slab62) <- 3600 * via62 * ((kgrow - kdeath) * tumor_slab62 - kkill * intracell_slab62 / (intracell_slab62 + ec50) * tumor_slab62 - kcrowd * tumor_slab62^2)
    zin63 <- vmax_cell * slab63_unbound / (slab63_unbound + kecell)
    zef63 <- vmax_cell * intracell_slab63 / (intracell_slab63 + kc_cell)
    upt63 <- via63 * tumor_slab63 * (zin63 - zef63) * 1e-12
    d/dt(slab63_unbound) <- 3600 * ((jf62 - jf63) / 3.220041667e-09 + (kunbind_alb * slab63_bound - kbind_alb * slab63_unbound) - upt63 - via63 * g_tumor_unbound * slab63_unbound)
    d/dt(slab63_bound) <- 3600 * ((jb62 - jb63) / 3.220041667e-09 - (kunbind_alb * slab63_bound - kbind_alb * slab63_unbound) - via63 * g_tumor_bound * slab63_bound)
    d/dt(intracell_slab63) <- 3600 * via63 * (zin63 - zef63)
    d/dt(tumor_slab63) <- 3600 * via63 * ((kgrow - kdeath) * tumor_slab63 - kkill * intracell_slab63 / (intracell_slab63 + ec50) * tumor_slab63 - kcrowd * tumor_slab63^2)
    zin64 <- vmax_cell * slab64_unbound / (slab64_unbound + kecell)
    zef64 <- vmax_cell * intracell_slab64 / (intracell_slab64 + kc_cell)
    upt64 <- via64 * tumor_slab64 * (zin64 - zef64) * 1e-12
    d/dt(slab64_unbound) <- 3600 * ((jf63 - jf64) / 3.260291667e-09 + (kunbind_alb * slab64_bound - kbind_alb * slab64_unbound) - upt64 - via64 * g_tumor_unbound * slab64_unbound)
    d/dt(slab64_bound) <- 3600 * ((jb63 - jb64) / 3.260291667e-09 - (kunbind_alb * slab64_bound - kbind_alb * slab64_unbound) - via64 * g_tumor_bound * slab64_bound)
    d/dt(intracell_slab64) <- 3600 * via64 * (zin64 - zef64)
    d/dt(tumor_slab64) <- 3600 * via64 * ((kgrow - kdeath) * tumor_slab64 - kkill * intracell_slab64 / (intracell_slab64 + ec50) * tumor_slab64 - kcrowd * tumor_slab64^2)
    zin65 <- vmax_cell * slab65_unbound / (slab65_unbound + kecell)
    zef65 <- vmax_cell * intracell_slab65 / (intracell_slab65 + kc_cell)
    upt65 <- via65 * tumor_slab65 * (zin65 - zef65) * 1e-12
    d/dt(slab65_unbound) <- 3600 * ((jf64 - jf65) / 3.300791667e-09 + (kunbind_alb * slab65_bound - kbind_alb * slab65_unbound) - upt65 - via65 * g_tumor_unbound * slab65_unbound)
    d/dt(slab65_bound) <- 3600 * ((jb64 - jb65) / 3.300791667e-09 - (kunbind_alb * slab65_bound - kbind_alb * slab65_unbound) - via65 * g_tumor_bound * slab65_bound)
    d/dt(intracell_slab65) <- 3600 * via65 * (zin65 - zef65)
    d/dt(tumor_slab65) <- 3600 * via65 * ((kgrow - kdeath) * tumor_slab65 - kkill * intracell_slab65 / (intracell_slab65 + ec50) * tumor_slab65 - kcrowd * tumor_slab65^2)
    zin66 <- vmax_cell * slab66_unbound / (slab66_unbound + kecell)
    zef66 <- vmax_cell * intracell_slab66 / (intracell_slab66 + kc_cell)
    upt66 <- via66 * tumor_slab66 * (zin66 - zef66) * 1e-12
    d/dt(slab66_unbound) <- 3600 * ((jf65 - jf66) / 3.341541667e-09 + (kunbind_alb * slab66_bound - kbind_alb * slab66_unbound) - upt66 - via66 * g_tumor_unbound * slab66_unbound)
    d/dt(slab66_bound) <- 3600 * ((jb65 - jb66) / 3.341541667e-09 - (kunbind_alb * slab66_bound - kbind_alb * slab66_unbound) - via66 * g_tumor_bound * slab66_bound)
    d/dt(intracell_slab66) <- 3600 * via66 * (zin66 - zef66)
    d/dt(tumor_slab66) <- 3600 * via66 * ((kgrow - kdeath) * tumor_slab66 - kkill * intracell_slab66 / (intracell_slab66 + ec50) * tumor_slab66 - kcrowd * tumor_slab66^2)
    zin67 <- vmax_cell * slab67_unbound / (slab67_unbound + kecell)
    zef67 <- vmax_cell * intracell_slab67 / (intracell_slab67 + kc_cell)
    upt67 <- via67 * tumor_slab67 * (zin67 - zef67) * 1e-12
    d/dt(slab67_unbound) <- 3600 * ((jf66 - jf67) / 3.382541667e-09 + (kunbind_alb * slab67_bound - kbind_alb * slab67_unbound) - upt67 - via67 * g_tumor_unbound * slab67_unbound)
    d/dt(slab67_bound) <- 3600 * ((jb66 - jb67) / 3.382541667e-09 - (kunbind_alb * slab67_bound - kbind_alb * slab67_unbound) - via67 * g_tumor_bound * slab67_bound)
    d/dt(intracell_slab67) <- 3600 * via67 * (zin67 - zef67)
    d/dt(tumor_slab67) <- 3600 * via67 * ((kgrow - kdeath) * tumor_slab67 - kkill * intracell_slab67 / (intracell_slab67 + ec50) * tumor_slab67 - kcrowd * tumor_slab67^2)
    zin68 <- vmax_cell * slab68_unbound / (slab68_unbound + kecell)
    zef68 <- vmax_cell * intracell_slab68 / (intracell_slab68 + kc_cell)
    upt68 <- via68 * tumor_slab68 * (zin68 - zef68) * 1e-12
    d/dt(slab68_unbound) <- 3600 * ((jf67 - jf68) / 3.423791667e-09 + (kunbind_alb * slab68_bound - kbind_alb * slab68_unbound) - upt68 - via68 * g_tumor_unbound * slab68_unbound)
    d/dt(slab68_bound) <- 3600 * ((jb67 - jb68) / 3.423791667e-09 - (kunbind_alb * slab68_bound - kbind_alb * slab68_unbound) - via68 * g_tumor_bound * slab68_bound)
    d/dt(intracell_slab68) <- 3600 * via68 * (zin68 - zef68)
    d/dt(tumor_slab68) <- 3600 * via68 * ((kgrow - kdeath) * tumor_slab68 - kkill * intracell_slab68 / (intracell_slab68 + ec50) * tumor_slab68 - kcrowd * tumor_slab68^2)
    zin69 <- vmax_cell * slab69_unbound / (slab69_unbound + kecell)
    zef69 <- vmax_cell * intracell_slab69 / (intracell_slab69 + kc_cell)
    upt69 <- via69 * tumor_slab69 * (zin69 - zef69) * 1e-12
    d/dt(slab69_unbound) <- 3600 * ((jf68 - jf69) / 3.465291667e-09 + (kunbind_alb * slab69_bound - kbind_alb * slab69_unbound) - upt69 - via69 * g_tumor_unbound * slab69_unbound)
    d/dt(slab69_bound) <- 3600 * ((jb68 - jb69) / 3.465291667e-09 - (kunbind_alb * slab69_bound - kbind_alb * slab69_unbound) - via69 * g_tumor_bound * slab69_bound)
    d/dt(intracell_slab69) <- 3600 * via69 * (zin69 - zef69)
    d/dt(tumor_slab69) <- 3600 * via69 * ((kgrow - kdeath) * tumor_slab69 - kkill * intracell_slab69 / (intracell_slab69 + ec50) * tumor_slab69 - kcrowd * tumor_slab69^2)
    zin70 <- vmax_cell * slab70_unbound / (slab70_unbound + kecell)
    zef70 <- vmax_cell * intracell_slab70 / (intracell_slab70 + kc_cell)
    upt70 <- via70 * tumor_slab70 * (zin70 - zef70) * 1e-12
    d/dt(slab70_unbound) <- 3600 * ((jf69 - jf70) / 3.507041667e-09 + (kunbind_alb * slab70_bound - kbind_alb * slab70_unbound) - upt70 - via70 * g_tumor_unbound * slab70_unbound)
    d/dt(slab70_bound) <- 3600 * ((jb69 - jb70) / 3.507041667e-09 - (kunbind_alb * slab70_bound - kbind_alb * slab70_unbound) - via70 * g_tumor_bound * slab70_bound)
    d/dt(intracell_slab70) <- 3600 * via70 * (zin70 - zef70)
    d/dt(tumor_slab70) <- 3600 * via70 * ((kgrow - kdeath) * tumor_slab70 - kkill * intracell_slab70 / (intracell_slab70 + ec50) * tumor_slab70 - kcrowd * tumor_slab70^2)
    zin71 <- vmax_cell * slab71_unbound / (slab71_unbound + kecell)
    zef71 <- vmax_cell * intracell_slab71 / (intracell_slab71 + kc_cell)
    upt71 <- via71 * tumor_slab71 * (zin71 - zef71) * 1e-12
    d/dt(slab71_unbound) <- 3600 * ((jf70 - jf71) / 3.549041667e-09 + (kunbind_alb * slab71_bound - kbind_alb * slab71_unbound) - upt71 - via71 * g_tumor_unbound * slab71_unbound)
    d/dt(slab71_bound) <- 3600 * ((jb70 - jb71) / 3.549041667e-09 - (kunbind_alb * slab71_bound - kbind_alb * slab71_unbound) - via71 * g_tumor_bound * slab71_bound)
    d/dt(intracell_slab71) <- 3600 * via71 * (zin71 - zef71)
    d/dt(tumor_slab71) <- 3600 * via71 * ((kgrow - kdeath) * tumor_slab71 - kkill * intracell_slab71 / (intracell_slab71 + ec50) * tumor_slab71 - kcrowd * tumor_slab71^2)
    zin72 <- vmax_cell * slab72_unbound / (slab72_unbound + kecell)
    zef72 <- vmax_cell * intracell_slab72 / (intracell_slab72 + kc_cell)
    upt72 <- via72 * tumor_slab72 * (zin72 - zef72) * 1e-12
    d/dt(slab72_unbound) <- 3600 * ((jf71 - jf72) / 3.591291667e-09 + (kunbind_alb * slab72_bound - kbind_alb * slab72_unbound) - upt72 - via72 * g_tumor_unbound * slab72_unbound)
    d/dt(slab72_bound) <- 3600 * ((jb71 - jb72) / 3.591291667e-09 - (kunbind_alb * slab72_bound - kbind_alb * slab72_unbound) - via72 * g_tumor_bound * slab72_bound)
    d/dt(intracell_slab72) <- 3600 * via72 * (zin72 - zef72)
    d/dt(tumor_slab72) <- 3600 * via72 * ((kgrow - kdeath) * tumor_slab72 - kkill * intracell_slab72 / (intracell_slab72 + ec50) * tumor_slab72 - kcrowd * tumor_slab72^2)
    zin73 <- vmax_cell * slab73_unbound / (slab73_unbound + kecell)
    zef73 <- vmax_cell * intracell_slab73 / (intracell_slab73 + kc_cell)
    upt73 <- via73 * tumor_slab73 * (zin73 - zef73) * 1e-12
    d/dt(slab73_unbound) <- 3600 * ((jf72 - jf73) / 3.633791667e-09 + (kunbind_alb * slab73_bound - kbind_alb * slab73_unbound) - upt73 - via73 * g_tumor_unbound * slab73_unbound)
    d/dt(slab73_bound) <- 3600 * ((jb72 - jb73) / 3.633791667e-09 - (kunbind_alb * slab73_bound - kbind_alb * slab73_unbound) - via73 * g_tumor_bound * slab73_bound)
    d/dt(intracell_slab73) <- 3600 * via73 * (zin73 - zef73)
    d/dt(tumor_slab73) <- 3600 * via73 * ((kgrow - kdeath) * tumor_slab73 - kkill * intracell_slab73 / (intracell_slab73 + ec50) * tumor_slab73 - kcrowd * tumor_slab73^2)
    zin74 <- vmax_cell * slab74_unbound / (slab74_unbound + kecell)
    zef74 <- vmax_cell * intracell_slab74 / (intracell_slab74 + kc_cell)
    upt74 <- via74 * tumor_slab74 * (zin74 - zef74) * 1e-12
    d/dt(slab74_unbound) <- 3600 * ((jf73 - jf74) / 3.676541667e-09 + (kunbind_alb * slab74_bound - kbind_alb * slab74_unbound) - upt74 - via74 * g_tumor_unbound * slab74_unbound)
    d/dt(slab74_bound) <- 3600 * ((jb73 - jb74) / 3.676541667e-09 - (kunbind_alb * slab74_bound - kbind_alb * slab74_unbound) - via74 * g_tumor_bound * slab74_bound)
    d/dt(intracell_slab74) <- 3600 * via74 * (zin74 - zef74)
    d/dt(tumor_slab74) <- 3600 * via74 * ((kgrow - kdeath) * tumor_slab74 - kkill * intracell_slab74 / (intracell_slab74 + ec50) * tumor_slab74 - kcrowd * tumor_slab74^2)
    zin75 <- vmax_cell * slab75_unbound / (slab75_unbound + kecell)
    zef75 <- vmax_cell * intracell_slab75 / (intracell_slab75 + kc_cell)
    upt75 <- via75 * tumor_slab75 * (zin75 - zef75) * 1e-12
    d/dt(slab75_unbound) <- 3600 * ((jf74 - jf75) / 3.719541667e-09 + (kunbind_alb * slab75_bound - kbind_alb * slab75_unbound) - upt75 - via75 * g_tumor_unbound * slab75_unbound)
    d/dt(slab75_bound) <- 3600 * ((jb74 - jb75) / 3.719541667e-09 - (kunbind_alb * slab75_bound - kbind_alb * slab75_unbound) - via75 * g_tumor_bound * slab75_bound)
    d/dt(intracell_slab75) <- 3600 * via75 * (zin75 - zef75)
    d/dt(tumor_slab75) <- 3600 * via75 * ((kgrow - kdeath) * tumor_slab75 - kkill * intracell_slab75 / (intracell_slab75 + ec50) * tumor_slab75 - kcrowd * tumor_slab75^2)
    zin76 <- vmax_cell * slab76_unbound / (slab76_unbound + kecell)
    zef76 <- vmax_cell * intracell_slab76 / (intracell_slab76 + kc_cell)
    upt76 <- via76 * tumor_slab76 * (zin76 - zef76) * 1e-12
    d/dt(slab76_unbound) <- 3600 * ((jf75 - jf76) / 3.762791667e-09 + (kunbind_alb * slab76_bound - kbind_alb * slab76_unbound) - upt76 - via76 * g_tumor_unbound * slab76_unbound)
    d/dt(slab76_bound) <- 3600 * ((jb75 - jb76) / 3.762791667e-09 - (kunbind_alb * slab76_bound - kbind_alb * slab76_unbound) - via76 * g_tumor_bound * slab76_bound)
    d/dt(intracell_slab76) <- 3600 * via76 * (zin76 - zef76)
    d/dt(tumor_slab76) <- 3600 * via76 * ((kgrow - kdeath) * tumor_slab76 - kkill * intracell_slab76 / (intracell_slab76 + ec50) * tumor_slab76 - kcrowd * tumor_slab76^2)
    zin77 <- vmax_cell * slab77_unbound / (slab77_unbound + kecell)
    zef77 <- vmax_cell * intracell_slab77 / (intracell_slab77 + kc_cell)
    upt77 <- via77 * tumor_slab77 * (zin77 - zef77) * 1e-12
    d/dt(slab77_unbound) <- 3600 * ((jf76 - jf77) / 3.806291667e-09 + (kunbind_alb * slab77_bound - kbind_alb * slab77_unbound) - upt77 - via77 * g_tumor_unbound * slab77_unbound)
    d/dt(slab77_bound) <- 3600 * ((jb76 - jb77) / 3.806291667e-09 - (kunbind_alb * slab77_bound - kbind_alb * slab77_unbound) - via77 * g_tumor_bound * slab77_bound)
    d/dt(intracell_slab77) <- 3600 * via77 * (zin77 - zef77)
    d/dt(tumor_slab77) <- 3600 * via77 * ((kgrow - kdeath) * tumor_slab77 - kkill * intracell_slab77 / (intracell_slab77 + ec50) * tumor_slab77 - kcrowd * tumor_slab77^2)
    zin78 <- vmax_cell * slab78_unbound / (slab78_unbound + kecell)
    zef78 <- vmax_cell * intracell_slab78 / (intracell_slab78 + kc_cell)
    upt78 <- via78 * tumor_slab78 * (zin78 - zef78) * 1e-12
    d/dt(slab78_unbound) <- 3600 * ((jf77 - jf78) / 3.850041667e-09 + (kunbind_alb * slab78_bound - kbind_alb * slab78_unbound) - upt78 - via78 * g_tumor_unbound * slab78_unbound)
    d/dt(slab78_bound) <- 3600 * ((jb77 - jb78) / 3.850041667e-09 - (kunbind_alb * slab78_bound - kbind_alb * slab78_unbound) - via78 * g_tumor_bound * slab78_bound)
    d/dt(intracell_slab78) <- 3600 * via78 * (zin78 - zef78)
    d/dt(tumor_slab78) <- 3600 * via78 * ((kgrow - kdeath) * tumor_slab78 - kkill * intracell_slab78 / (intracell_slab78 + ec50) * tumor_slab78 - kcrowd * tumor_slab78^2)
    zin79 <- vmax_cell * slab79_unbound / (slab79_unbound + kecell)
    zef79 <- vmax_cell * intracell_slab79 / (intracell_slab79 + kc_cell)
    upt79 <- via79 * tumor_slab79 * (zin79 - zef79) * 1e-12
    d/dt(slab79_unbound) <- 3600 * ((jf78 - jf79) / 3.894041667e-09 + (kunbind_alb * slab79_bound - kbind_alb * slab79_unbound) - upt79 - via79 * g_tumor_unbound * slab79_unbound)
    d/dt(slab79_bound) <- 3600 * ((jb78 - jb79) / 3.894041667e-09 - (kunbind_alb * slab79_bound - kbind_alb * slab79_unbound) - via79 * g_tumor_bound * slab79_bound)
    d/dt(intracell_slab79) <- 3600 * via79 * (zin79 - zef79)
    d/dt(tumor_slab79) <- 3600 * via79 * ((kgrow - kdeath) * tumor_slab79 - kkill * intracell_slab79 / (intracell_slab79 + ec50) * tumor_slab79 - kcrowd * tumor_slab79^2)
    zin80 <- vmax_cell * slab80_unbound / (slab80_unbound + kecell)
    zef80 <- vmax_cell * intracell_slab80 / (intracell_slab80 + kc_cell)
    upt80 <- via80 * tumor_slab80 * (zin80 - zef80) * 1e-12
    d/dt(slab80_unbound) <- 3600 * ((jf79 - jf80) / 3.938291667e-09 + (kunbind_alb * slab80_bound - kbind_alb * slab80_unbound) - upt80 - via80 * g_tumor_unbound * slab80_unbound)
    d/dt(slab80_bound) <- 3600 * ((jb79 - jb80) / 3.938291667e-09 - (kunbind_alb * slab80_bound - kbind_alb * slab80_unbound) - via80 * g_tumor_bound * slab80_bound)
    d/dt(intracell_slab80) <- 3600 * via80 * (zin80 - zef80)
    d/dt(tumor_slab80) <- 3600 * via80 * ((kgrow - kdeath) * tumor_slab80 - kkill * intracell_slab80 / (intracell_slab80 + ec50) * tumor_slab80 - kcrowd * tumor_slab80^2)
    zin81 <- vmax_cell * slab81_unbound / (slab81_unbound + kecell)
    zef81 <- vmax_cell * intracell_slab81 / (intracell_slab81 + kc_cell)
    upt81 <- via81 * tumor_slab81 * (zin81 - zef81) * 1e-12
    d/dt(slab81_unbound) <- 3600 * ((jf80 - jf81) / 3.982791667e-09 + (kunbind_alb * slab81_bound - kbind_alb * slab81_unbound) - upt81 - via81 * g_tumor_unbound * slab81_unbound)
    d/dt(slab81_bound) <- 3600 * ((jb80 - jb81) / 3.982791667e-09 - (kunbind_alb * slab81_bound - kbind_alb * slab81_unbound) - via81 * g_tumor_bound * slab81_bound)
    d/dt(intracell_slab81) <- 3600 * via81 * (zin81 - zef81)
    d/dt(tumor_slab81) <- 3600 * via81 * ((kgrow - kdeath) * tumor_slab81 - kkill * intracell_slab81 / (intracell_slab81 + ec50) * tumor_slab81 - kcrowd * tumor_slab81^2)
    zin82 <- vmax_cell * slab82_unbound / (slab82_unbound + kecell)
    zef82 <- vmax_cell * intracell_slab82 / (intracell_slab82 + kc_cell)
    upt82 <- via82 * tumor_slab82 * (zin82 - zef82) * 1e-12
    d/dt(slab82_unbound) <- 3600 * ((jf81 - jf82) / 4.027541667e-09 + (kunbind_alb * slab82_bound - kbind_alb * slab82_unbound) - upt82 - via82 * g_tumor_unbound * slab82_unbound)
    d/dt(slab82_bound) <- 3600 * ((jb81 - jb82) / 4.027541667e-09 - (kunbind_alb * slab82_bound - kbind_alb * slab82_unbound) - via82 * g_tumor_bound * slab82_bound)
    d/dt(intracell_slab82) <- 3600 * via82 * (zin82 - zef82)
    d/dt(tumor_slab82) <- 3600 * via82 * ((kgrow - kdeath) * tumor_slab82 - kkill * intracell_slab82 / (intracell_slab82 + ec50) * tumor_slab82 - kcrowd * tumor_slab82^2)
    zin83 <- vmax_cell * slab83_unbound / (slab83_unbound + kecell)
    zef83 <- vmax_cell * intracell_slab83 / (intracell_slab83 + kc_cell)
    upt83 <- via83 * tumor_slab83 * (zin83 - zef83) * 1e-12
    d/dt(slab83_unbound) <- 3600 * ((jf82 - jf83) / 4.072541667e-09 + (kunbind_alb * slab83_bound - kbind_alb * slab83_unbound) - upt83 - via83 * g_tumor_unbound * slab83_unbound)
    d/dt(slab83_bound) <- 3600 * ((jb82 - jb83) / 4.072541667e-09 - (kunbind_alb * slab83_bound - kbind_alb * slab83_unbound) - via83 * g_tumor_bound * slab83_bound)
    d/dt(intracell_slab83) <- 3600 * via83 * (zin83 - zef83)
    d/dt(tumor_slab83) <- 3600 * via83 * ((kgrow - kdeath) * tumor_slab83 - kkill * intracell_slab83 / (intracell_slab83 + ec50) * tumor_slab83 - kcrowd * tumor_slab83^2)
    zin84 <- vmax_cell * slab84_unbound / (slab84_unbound + kecell)
    zef84 <- vmax_cell * intracell_slab84 / (intracell_slab84 + kc_cell)
    upt84 <- via84 * tumor_slab84 * (zin84 - zef84) * 1e-12
    d/dt(slab84_unbound) <- 3600 * ((jf83 - jf84) / 4.117791667e-09 + (kunbind_alb * slab84_bound - kbind_alb * slab84_unbound) - upt84 - via84 * g_tumor_unbound * slab84_unbound)
    d/dt(slab84_bound) <- 3600 * ((jb83 - jb84) / 4.117791667e-09 - (kunbind_alb * slab84_bound - kbind_alb * slab84_unbound) - via84 * g_tumor_bound * slab84_bound)
    d/dt(intracell_slab84) <- 3600 * via84 * (zin84 - zef84)
    d/dt(tumor_slab84) <- 3600 * via84 * ((kgrow - kdeath) * tumor_slab84 - kkill * intracell_slab84 / (intracell_slab84 + ec50) * tumor_slab84 - kcrowd * tumor_slab84^2)
    zin85 <- vmax_cell * slab85_unbound / (slab85_unbound + kecell)
    zef85 <- vmax_cell * intracell_slab85 / (intracell_slab85 + kc_cell)
    upt85 <- via85 * tumor_slab85 * (zin85 - zef85) * 1e-12
    d/dt(slab85_unbound) <- 3600 * ((jf84 - jf85) / 4.163291667e-09 + (kunbind_alb * slab85_bound - kbind_alb * slab85_unbound) - upt85 - via85 * g_tumor_unbound * slab85_unbound)
    d/dt(slab85_bound) <- 3600 * ((jb84 - jb85) / 4.163291667e-09 - (kunbind_alb * slab85_bound - kbind_alb * slab85_unbound) - via85 * g_tumor_bound * slab85_bound)
    d/dt(intracell_slab85) <- 3600 * via85 * (zin85 - zef85)
    d/dt(tumor_slab85) <- 3600 * via85 * ((kgrow - kdeath) * tumor_slab85 - kkill * intracell_slab85 / (intracell_slab85 + ec50) * tumor_slab85 - kcrowd * tumor_slab85^2)
    zin86 <- vmax_cell * slab86_unbound / (slab86_unbound + kecell)
    zef86 <- vmax_cell * intracell_slab86 / (intracell_slab86 + kc_cell)
    upt86 <- via86 * tumor_slab86 * (zin86 - zef86) * 1e-12
    d/dt(slab86_unbound) <- 3600 * ((jf85 - jf86) / 4.209041667e-09 + (kunbind_alb * slab86_bound - kbind_alb * slab86_unbound) - upt86 - via86 * g_tumor_unbound * slab86_unbound)
    d/dt(slab86_bound) <- 3600 * ((jb85 - jb86) / 4.209041667e-09 - (kunbind_alb * slab86_bound - kbind_alb * slab86_unbound) - via86 * g_tumor_bound * slab86_bound)
    d/dt(intracell_slab86) <- 3600 * via86 * (zin86 - zef86)
    d/dt(tumor_slab86) <- 3600 * via86 * ((kgrow - kdeath) * tumor_slab86 - kkill * intracell_slab86 / (intracell_slab86 + ec50) * tumor_slab86 - kcrowd * tumor_slab86^2)
    zin87 <- vmax_cell * slab87_unbound / (slab87_unbound + kecell)
    zef87 <- vmax_cell * intracell_slab87 / (intracell_slab87 + kc_cell)
    upt87 <- via87 * tumor_slab87 * (zin87 - zef87) * 1e-12
    d/dt(slab87_unbound) <- 3600 * ((jf86 - jf87) / 4.255041667e-09 + (kunbind_alb * slab87_bound - kbind_alb * slab87_unbound) - upt87 - via87 * g_tumor_unbound * slab87_unbound)
    d/dt(slab87_bound) <- 3600 * ((jb86 - jb87) / 4.255041667e-09 - (kunbind_alb * slab87_bound - kbind_alb * slab87_unbound) - via87 * g_tumor_bound * slab87_bound)
    d/dt(intracell_slab87) <- 3600 * via87 * (zin87 - zef87)
    d/dt(tumor_slab87) <- 3600 * via87 * ((kgrow - kdeath) * tumor_slab87 - kkill * intracell_slab87 / (intracell_slab87 + ec50) * tumor_slab87 - kcrowd * tumor_slab87^2)
    zin88 <- vmax_cell * slab88_unbound / (slab88_unbound + kecell)
    zef88 <- vmax_cell * intracell_slab88 / (intracell_slab88 + kc_cell)
    upt88 <- via88 * tumor_slab88 * (zin88 - zef88) * 1e-12
    d/dt(slab88_unbound) <- 3600 * ((jf87 - jf88) / 4.301291667e-09 + (kunbind_alb * slab88_bound - kbind_alb * slab88_unbound) - upt88 - via88 * g_tumor_unbound * slab88_unbound)
    d/dt(slab88_bound) <- 3600 * ((jb87 - jb88) / 4.301291667e-09 - (kunbind_alb * slab88_bound - kbind_alb * slab88_unbound) - via88 * g_tumor_bound * slab88_bound)
    d/dt(intracell_slab88) <- 3600 * via88 * (zin88 - zef88)
    d/dt(tumor_slab88) <- 3600 * via88 * ((kgrow - kdeath) * tumor_slab88 - kkill * intracell_slab88 / (intracell_slab88 + ec50) * tumor_slab88 - kcrowd * tumor_slab88^2)
    zin89 <- vmax_cell * slab89_unbound / (slab89_unbound + kecell)
    zef89 <- vmax_cell * intracell_slab89 / (intracell_slab89 + kc_cell)
    upt89 <- via89 * tumor_slab89 * (zin89 - zef89) * 1e-12
    d/dt(slab89_unbound) <- 3600 * ((jf88 - jf89) / 4.347791667e-09 + (kunbind_alb * slab89_bound - kbind_alb * slab89_unbound) - upt89 - via89 * g_tumor_unbound * slab89_unbound)
    d/dt(slab89_bound) <- 3600 * ((jb88 - jb89) / 4.347791667e-09 - (kunbind_alb * slab89_bound - kbind_alb * slab89_unbound) - via89 * g_tumor_bound * slab89_bound)
    d/dt(intracell_slab89) <- 3600 * via89 * (zin89 - zef89)
    d/dt(tumor_slab89) <- 3600 * via89 * ((kgrow - kdeath) * tumor_slab89 - kkill * intracell_slab89 / (intracell_slab89 + ec50) * tumor_slab89 - kcrowd * tumor_slab89^2)
    zin90 <- vmax_cell * slab90_unbound / (slab90_unbound + kecell)
    zef90 <- vmax_cell * intracell_slab90 / (intracell_slab90 + kc_cell)
    upt90 <- via90 * tumor_slab90 * (zin90 - zef90) * 1e-12
    d/dt(slab90_unbound) <- 3600 * ((jf89 - jf90) / 4.394541667e-09 + (kunbind_alb * slab90_bound - kbind_alb * slab90_unbound) - upt90 - via90 * g_tumor_unbound * slab90_unbound)
    d/dt(slab90_bound) <- 3600 * ((jb89 - jb90) / 4.394541667e-09 - (kunbind_alb * slab90_bound - kbind_alb * slab90_unbound) - via90 * g_tumor_bound * slab90_bound)
    d/dt(intracell_slab90) <- 3600 * via90 * (zin90 - zef90)
    d/dt(tumor_slab90) <- 3600 * via90 * ((kgrow - kdeath) * tumor_slab90 - kkill * intracell_slab90 / (intracell_slab90 + ec50) * tumor_slab90 - kcrowd * tumor_slab90^2)
    zin91 <- vmax_cell * slab91_unbound / (slab91_unbound + kecell)
    zef91 <- vmax_cell * intracell_slab91 / (intracell_slab91 + kc_cell)
    upt91 <- via91 * tumor_slab91 * (zin91 - zef91) * 1e-12
    d/dt(slab91_unbound) <- 3600 * ((jf90 - jf91) / 4.441541667e-09 + (kunbind_alb * slab91_bound - kbind_alb * slab91_unbound) - upt91 - via91 * g_tumor_unbound * slab91_unbound)
    d/dt(slab91_bound) <- 3600 * ((jb90 - jb91) / 4.441541667e-09 - (kunbind_alb * slab91_bound - kbind_alb * slab91_unbound) - via91 * g_tumor_bound * slab91_bound)
    d/dt(intracell_slab91) <- 3600 * via91 * (zin91 - zef91)
    d/dt(tumor_slab91) <- 3600 * via91 * ((kgrow - kdeath) * tumor_slab91 - kkill * intracell_slab91 / (intracell_slab91 + ec50) * tumor_slab91 - kcrowd * tumor_slab91^2)
    zin92 <- vmax_cell * slab92_unbound / (slab92_unbound + kecell)
    zef92 <- vmax_cell * intracell_slab92 / (intracell_slab92 + kc_cell)
    upt92 <- via92 * tumor_slab92 * (zin92 - zef92) * 1e-12
    d/dt(slab92_unbound) <- 3600 * ((jf91 - jf92) / 4.488791667e-09 + (kunbind_alb * slab92_bound - kbind_alb * slab92_unbound) - upt92 - via92 * g_tumor_unbound * slab92_unbound)
    d/dt(slab92_bound) <- 3600 * ((jb91 - jb92) / 4.488791667e-09 - (kunbind_alb * slab92_bound - kbind_alb * slab92_unbound) - via92 * g_tumor_bound * slab92_bound)
    d/dt(intracell_slab92) <- 3600 * via92 * (zin92 - zef92)
    d/dt(tumor_slab92) <- 3600 * via92 * ((kgrow - kdeath) * tumor_slab92 - kkill * intracell_slab92 / (intracell_slab92 + ec50) * tumor_slab92 - kcrowd * tumor_slab92^2)
    zin93 <- vmax_cell * slab93_unbound / (slab93_unbound + kecell)
    zef93 <- vmax_cell * intracell_slab93 / (intracell_slab93 + kc_cell)
    upt93 <- via93 * tumor_slab93 * (zin93 - zef93) * 1e-12
    d/dt(slab93_unbound) <- 3600 * ((jf92 - jf93) / 4.536291667e-09 + (kunbind_alb * slab93_bound - kbind_alb * slab93_unbound) - upt93 - via93 * g_tumor_unbound * slab93_unbound)
    d/dt(slab93_bound) <- 3600 * ((jb92 - jb93) / 4.536291667e-09 - (kunbind_alb * slab93_bound - kbind_alb * slab93_unbound) - via93 * g_tumor_bound * slab93_bound)
    d/dt(intracell_slab93) <- 3600 * via93 * (zin93 - zef93)
    d/dt(tumor_slab93) <- 3600 * via93 * ((kgrow - kdeath) * tumor_slab93 - kkill * intracell_slab93 / (intracell_slab93 + ec50) * tumor_slab93 - kcrowd * tumor_slab93^2)
    zin94 <- vmax_cell * slab94_unbound / (slab94_unbound + kecell)
    zef94 <- vmax_cell * intracell_slab94 / (intracell_slab94 + kc_cell)
    upt94 <- via94 * tumor_slab94 * (zin94 - zef94) * 1e-12
    d/dt(slab94_unbound) <- 3600 * ((jf93 - jf94) / 4.584041667e-09 + (kunbind_alb * slab94_bound - kbind_alb * slab94_unbound) - upt94 - via94 * g_tumor_unbound * slab94_unbound)
    d/dt(slab94_bound) <- 3600 * ((jb93 - jb94) / 4.584041667e-09 - (kunbind_alb * slab94_bound - kbind_alb * slab94_unbound) - via94 * g_tumor_bound * slab94_bound)
    d/dt(intracell_slab94) <- 3600 * via94 * (zin94 - zef94)
    d/dt(tumor_slab94) <- 3600 * via94 * ((kgrow - kdeath) * tumor_slab94 - kkill * intracell_slab94 / (intracell_slab94 + ec50) * tumor_slab94 - kcrowd * tumor_slab94^2)
    zin95 <- vmax_cell * slab95_unbound / (slab95_unbound + kecell)
    zef95 <- vmax_cell * intracell_slab95 / (intracell_slab95 + kc_cell)
    upt95 <- via95 * tumor_slab95 * (zin95 - zef95) * 1e-12
    d/dt(slab95_unbound) <- 3600 * ((jf94 - jf95) / 4.632041667e-09 + (kunbind_alb * slab95_bound - kbind_alb * slab95_unbound) - upt95 - via95 * g_tumor_unbound * slab95_unbound)
    d/dt(slab95_bound) <- 3600 * ((jb94 - jb95) / 4.632041667e-09 - (kunbind_alb * slab95_bound - kbind_alb * slab95_unbound) - via95 * g_tumor_bound * slab95_bound)
    d/dt(intracell_slab95) <- 3600 * via95 * (zin95 - zef95)
    d/dt(tumor_slab95) <- 3600 * via95 * ((kgrow - kdeath) * tumor_slab95 - kkill * intracell_slab95 / (intracell_slab95 + ec50) * tumor_slab95 - kcrowd * tumor_slab95^2)
    zin96 <- vmax_cell * slab96_unbound / (slab96_unbound + kecell)
    zef96 <- vmax_cell * intracell_slab96 / (intracell_slab96 + kc_cell)
    upt96 <- via96 * tumor_slab96 * (zin96 - zef96) * 1e-12
    d/dt(slab96_unbound) <- 3600 * ((jf95 - jf96) / 4.680291667e-09 + (kunbind_alb * slab96_bound - kbind_alb * slab96_unbound) - upt96 - via96 * g_tumor_unbound * slab96_unbound)
    d/dt(slab96_bound) <- 3600 * ((jb95 - jb96) / 4.680291667e-09 - (kunbind_alb * slab96_bound - kbind_alb * slab96_unbound) - via96 * g_tumor_bound * slab96_bound)
    d/dt(intracell_slab96) <- 3600 * via96 * (zin96 - zef96)
    d/dt(tumor_slab96) <- 3600 * via96 * ((kgrow - kdeath) * tumor_slab96 - kkill * intracell_slab96 / (intracell_slab96 + ec50) * tumor_slab96 - kcrowd * tumor_slab96^2)
    zin97 <- vmax_cell * slab97_unbound / (slab97_unbound + kecell)
    zef97 <- vmax_cell * intracell_slab97 / (intracell_slab97 + kc_cell)
    upt97 <- via97 * tumor_slab97 * (zin97 - zef97) * 1e-12
    d/dt(slab97_unbound) <- 3600 * ((jf96 - jf97) / 4.728791667e-09 + (kunbind_alb * slab97_bound - kbind_alb * slab97_unbound) - upt97 - via97 * g_tumor_unbound * slab97_unbound)
    d/dt(slab97_bound) <- 3600 * ((jb96 - jb97) / 4.728791667e-09 - (kunbind_alb * slab97_bound - kbind_alb * slab97_unbound) - via97 * g_tumor_bound * slab97_bound)
    d/dt(intracell_slab97) <- 3600 * via97 * (zin97 - zef97)
    d/dt(tumor_slab97) <- 3600 * via97 * ((kgrow - kdeath) * tumor_slab97 - kkill * intracell_slab97 / (intracell_slab97 + ec50) * tumor_slab97 - kcrowd * tumor_slab97^2)
    zin98 <- vmax_cell * slab98_unbound / (slab98_unbound + kecell)
    zef98 <- vmax_cell * intracell_slab98 / (intracell_slab98 + kc_cell)
    upt98 <- via98 * tumor_slab98 * (zin98 - zef98) * 1e-12
    d/dt(slab98_unbound) <- 3600 * ((jf97 - jf98) / 4.777541667e-09 + (kunbind_alb * slab98_bound - kbind_alb * slab98_unbound) - upt98 - via98 * g_tumor_unbound * slab98_unbound)
    d/dt(slab98_bound) <- 3600 * ((jb97 - jb98) / 4.777541667e-09 - (kunbind_alb * slab98_bound - kbind_alb * slab98_unbound) - via98 * g_tumor_bound * slab98_bound)
    d/dt(intracell_slab98) <- 3600 * via98 * (zin98 - zef98)
    d/dt(tumor_slab98) <- 3600 * via98 * ((kgrow - kdeath) * tumor_slab98 - kkill * intracell_slab98 / (intracell_slab98 + ec50) * tumor_slab98 - kcrowd * tumor_slab98^2)
    zin99 <- vmax_cell * slab99_unbound / (slab99_unbound + kecell)
    zef99 <- vmax_cell * intracell_slab99 / (intracell_slab99 + kc_cell)
    upt99 <- via99 * tumor_slab99 * (zin99 - zef99) * 1e-12
    d/dt(slab99_unbound) <- 3600 * ((jf98 - jf99) / 4.826541667e-09 + (kunbind_alb * slab99_bound - kbind_alb * slab99_unbound) - upt99 - via99 * g_tumor_unbound * slab99_unbound)
    d/dt(slab99_bound) <- 3600 * ((jb98 - jb99) / 4.826541667e-09 - (kunbind_alb * slab99_bound - kbind_alb * slab99_unbound) - via99 * g_tumor_bound * slab99_bound)
    d/dt(intracell_slab99) <- 3600 * via99 * (zin99 - zef99)
    d/dt(tumor_slab99) <- 3600 * via99 * ((kgrow - kdeath) * tumor_slab99 - kkill * intracell_slab99 / (intracell_slab99 + ec50) * tumor_slab99 - kcrowd * tumor_slab99^2)
    zin100 <- vmax_cell * slab100_unbound / (slab100_unbound + kecell)
    zef100 <- vmax_cell * intracell_slab100 / (intracell_slab100 + kc_cell)
    upt100 <- via100 * tumor_slab100 * (zin100 - zef100) * 1e-12
    d/dt(slab100_unbound) <- 3600 * ((jf99 - jf100) / 4.875791667e-09 + (kunbind_alb * slab100_bound - kbind_alb * slab100_unbound) - upt100 - via100 * g_tumor_unbound * slab100_unbound)
    d/dt(slab100_bound) <- 3600 * ((jb99 - jb100) / 4.875791667e-09 - (kunbind_alb * slab100_bound - kbind_alb * slab100_unbound) - via100 * g_tumor_bound * slab100_bound)
    d/dt(intracell_slab100) <- 3600 * via100 * (zin100 - zef100)
    d/dt(tumor_slab100) <- 3600 * via100 * ((kgrow - kdeath) * tumor_slab100 - kkill * intracell_slab100 / (intracell_slab100 + ec50) * tumor_slab100 - kcrowd * tumor_slab100^2)
    zin101 <- vmax_cell * slab101_unbound / (slab101_unbound + kecell)
    zef101 <- vmax_cell * intracell_slab101 / (intracell_slab101 + kc_cell)
    upt101 <- via101 * tumor_slab101 * (zin101 - zef101) * 1e-12
    d/dt(slab101_unbound) <- 3600 * ((jf100 - jf101) / 4.925291667e-09 + (kunbind_alb * slab101_bound - kbind_alb * slab101_unbound) - upt101 - via101 * g_tumor_unbound * slab101_unbound)
    d/dt(slab101_bound) <- 3600 * ((jb100 - jb101) / 4.925291667e-09 - (kunbind_alb * slab101_bound - kbind_alb * slab101_unbound) - via101 * g_tumor_bound * slab101_bound)
    d/dt(intracell_slab101) <- 3600 * via101 * (zin101 - zef101)
    d/dt(tumor_slab101) <- 3600 * via101 * ((kgrow - kdeath) * tumor_slab101 - kkill * intracell_slab101 / (intracell_slab101 + ec50) * tumor_slab101 - kcrowd * tumor_slab101^2)
    zin102 <- vmax_cell * slab102_unbound / (slab102_unbound + kecell)
    zef102 <- vmax_cell * intracell_slab102 / (intracell_slab102 + kc_cell)
    upt102 <- via102 * tumor_slab102 * (zin102 - zef102) * 1e-12
    d/dt(slab102_unbound) <- 3600 * ((jf101 - jf102) / 4.975041667e-09 + (kunbind_alb * slab102_bound - kbind_alb * slab102_unbound) - upt102 - via102 * g_tumor_unbound * slab102_unbound)
    d/dt(slab102_bound) <- 3600 * ((jb101 - jb102) / 4.975041667e-09 - (kunbind_alb * slab102_bound - kbind_alb * slab102_unbound) - via102 * g_tumor_bound * slab102_bound)
    d/dt(intracell_slab102) <- 3600 * via102 * (zin102 - zef102)
    d/dt(tumor_slab102) <- 3600 * via102 * ((kgrow - kdeath) * tumor_slab102 - kkill * intracell_slab102 / (intracell_slab102 + ec50) * tumor_slab102 - kcrowd * tumor_slab102^2)
    phl103 <- lsv_nor * (prs103 - pressure_lymphatic)
    d/dt(slab103_unbound) <- 3600 * ((jf102 - jf103) / 5.025041667e-09 + (kunbind_alb * slab103_bound - kbind_alb * slab103_unbound) - (g_normal_unbound + phl103) * slab103_unbound)
    d/dt(slab103_bound) <- 3600 * ((jb102 - jb103) / 5.025041667e-09 - (kunbind_alb * slab103_bound - kbind_alb * slab103_unbound) - (g_normal_bound + phl103) * slab103_bound)
    phl104 <- lsv_nor * (prs104 - pressure_lymphatic)
    d/dt(slab104_unbound) <- 3600 * ((jf103 - jf104) / 5.075291667e-09 + (kunbind_alb * slab104_bound - kbind_alb * slab104_unbound) - (g_normal_unbound + phl104) * slab104_unbound)
    d/dt(slab104_bound) <- 3600 * ((jb103 - jb104) / 5.075291667e-09 - (kunbind_alb * slab104_bound - kbind_alb * slab104_unbound) - (g_normal_bound + phl104) * slab104_bound)
    phl105 <- lsv_nor * (prs105 - pressure_lymphatic)
    d/dt(slab105_unbound) <- 3600 * ((jf104 - jf105) / 5.125791667e-09 + (kunbind_alb * slab105_bound - kbind_alb * slab105_unbound) - (g_normal_unbound + phl105) * slab105_unbound)
    d/dt(slab105_bound) <- 3600 * ((jb104 - jb105) / 5.125791667e-09 - (kunbind_alb * slab105_bound - kbind_alb * slab105_unbound) - (g_normal_bound + phl105) * slab105_bound)
    phl106 <- lsv_nor * (prs106 - pressure_lymphatic)
    d/dt(slab106_unbound) <- 3600 * ((jf105 - jf106) / 5.176541667e-09 + (kunbind_alb * slab106_bound - kbind_alb * slab106_unbound) - (g_normal_unbound + phl106) * slab106_unbound)
    d/dt(slab106_bound) <- 3600 * ((jb105 - jb106) / 5.176541667e-09 - (kunbind_alb * slab106_bound - kbind_alb * slab106_unbound) - (g_normal_bound + phl106) * slab106_bound)
    phl107 <- lsv_nor * (prs107 - pressure_lymphatic)
    d/dt(slab107_unbound) <- 3600 * ((jf106 - jf107) / 5.227541667e-09 + (kunbind_alb * slab107_bound - kbind_alb * slab107_unbound) - (g_normal_unbound + phl107) * slab107_unbound)
    d/dt(slab107_bound) <- 3600 * ((jb106 - jb107) / 5.227541667e-09 - (kunbind_alb * slab107_bound - kbind_alb * slab107_unbound) - (g_normal_bound + phl107) * slab107_bound)
    phl108 <- lsv_nor * (prs108 - pressure_lymphatic)
    d/dt(slab108_unbound) <- 3600 * ((jf107 - jf108) / 5.278791667e-09 + (kunbind_alb * slab108_bound - kbind_alb * slab108_unbound) - (g_normal_unbound + phl108) * slab108_unbound)
    d/dt(slab108_bound) <- 3600 * ((jb107 - jb108) / 5.278791667e-09 - (kunbind_alb * slab108_bound - kbind_alb * slab108_unbound) - (g_normal_bound + phl108) * slab108_bound)
    phl109 <- lsv_nor * (prs109 - pressure_lymphatic)
    d/dt(slab109_unbound) <- 3600 * ((jf108 - jf109) / 5.330291667e-09 + (kunbind_alb * slab109_bound - kbind_alb * slab109_unbound) - (g_normal_unbound + phl109) * slab109_unbound)
    d/dt(slab109_bound) <- 3600 * ((jb108 - jb109) / 5.330291667e-09 - (kunbind_alb * slab109_bound - kbind_alb * slab109_unbound) - (g_normal_bound + phl109) * slab109_bound)
    phl110 <- lsv_nor * (prs110 - pressure_lymphatic)
    d/dt(slab110_unbound) <- 3600 * ((jf109 - jf110) / 5.382041667e-09 + (kunbind_alb * slab110_bound - kbind_alb * slab110_unbound) - (g_normal_unbound + phl110) * slab110_unbound)
    d/dt(slab110_bound) <- 3600 * ((jb109 - jb110) / 5.382041667e-09 - (kunbind_alb * slab110_bound - kbind_alb * slab110_unbound) - (g_normal_bound + phl110) * slab110_bound)
    phl111 <- lsv_nor * (prs111 - pressure_lymphatic)
    d/dt(slab111_unbound) <- 3600 * ((jf110 - jf111) / 5.434041667e-09 + (kunbind_alb * slab111_bound - kbind_alb * slab111_unbound) - (g_normal_unbound + phl111) * slab111_unbound)
    d/dt(slab111_bound) <- 3600 * ((jb110 - jb111) / 5.434041667e-09 - (kunbind_alb * slab111_bound - kbind_alb * slab111_unbound) - (g_normal_bound + phl111) * slab111_bound)
    phl112 <- lsv_nor * (prs112 - pressure_lymphatic)
    d/dt(slab112_unbound) <- 3600 * ((jf111 - jf112) / 5.486291667e-09 + (kunbind_alb * slab112_bound - kbind_alb * slab112_unbound) - (g_normal_unbound + phl112) * slab112_unbound)
    d/dt(slab112_bound) <- 3600 * ((jb111 - jb112) / 5.486291667e-09 - (kunbind_alb * slab112_bound - kbind_alb * slab112_unbound) - (g_normal_bound + phl112) * slab112_bound)
    phl113 <- lsv_nor * (prs113 - pressure_lymphatic)
    d/dt(slab113_unbound) <- 3600 * ((jf112 - jf113) / 1.113033333e-08 + (kunbind_alb * slab113_bound - kbind_alb * slab113_unbound) - (g_normal_unbound + phl113) * slab113_unbound)
    d/dt(slab113_bound) <- 3600 * ((jb112 - jb113) / 1.113033333e-08 - (kunbind_alb * slab113_bound - kbind_alb * slab113_unbound) - (g_normal_bound + phl113) * slab113_bound)
    phl114 <- lsv_nor * (prs114 - pressure_lymphatic)
    d/dt(slab114_unbound) <- 3600 * ((jf113 - jf114) / 1.134233333e-08 + (kunbind_alb * slab114_bound - kbind_alb * slab114_unbound) - (g_normal_unbound + phl114) * slab114_unbound)
    d/dt(slab114_bound) <- 3600 * ((jb113 - jb114) / 1.134233333e-08 - (kunbind_alb * slab114_bound - kbind_alb * slab114_unbound) - (g_normal_bound + phl114) * slab114_bound)
    phl115 <- lsv_nor * (prs115 - pressure_lymphatic)
    d/dt(slab115_unbound) <- 3600 * ((jf114 - jf115) / 1.155633333e-08 + (kunbind_alb * slab115_bound - kbind_alb * slab115_unbound) - (g_normal_unbound + phl115) * slab115_unbound)
    d/dt(slab115_bound) <- 3600 * ((jb114 - jb115) / 1.155633333e-08 - (kunbind_alb * slab115_bound - kbind_alb * slab115_unbound) - (g_normal_bound + phl115) * slab115_bound)
    phl116 <- lsv_nor * (prs116 - pressure_lymphatic)
    d/dt(slab116_unbound) <- 3600 * ((jf115 - jf116) / 1.177233333e-08 + (kunbind_alb * slab116_bound - kbind_alb * slab116_unbound) - (g_normal_unbound + phl116) * slab116_unbound)
    d/dt(slab116_bound) <- 3600 * ((jb115 - jb116) / 1.177233333e-08 - (kunbind_alb * slab116_bound - kbind_alb * slab116_unbound) - (g_normal_bound + phl116) * slab116_bound)
    phl117 <- lsv_nor * (prs117 - pressure_lymphatic)
    d/dt(slab117_unbound) <- 3600 * ((jf116 - jf117) / 1.199033333e-08 + (kunbind_alb * slab117_bound - kbind_alb * slab117_unbound) - (g_normal_unbound + phl117) * slab117_unbound)
    d/dt(slab117_bound) <- 3600 * ((jb116 - jb117) / 1.199033333e-08 - (kunbind_alb * slab117_bound - kbind_alb * slab117_unbound) - (g_normal_bound + phl117) * slab117_bound)
    phl118 <- lsv_nor * (prs118 - pressure_lymphatic)
    d/dt(slab118_unbound) <- 3600 * ((jf117 - jf118) / 1.221033333e-08 + (kunbind_alb * slab118_bound - kbind_alb * slab118_unbound) - (g_normal_unbound + phl118) * slab118_unbound)
    d/dt(slab118_bound) <- 3600 * ((jb117 - jb118) / 1.221033333e-08 - (kunbind_alb * slab118_bound - kbind_alb * slab118_unbound) - (g_normal_bound + phl118) * slab118_bound)
    phl119 <- lsv_nor * (prs119 - pressure_lymphatic)
    d/dt(slab119_unbound) <- 3600 * ((jf118 - jf119) / 1.243233333e-08 + (kunbind_alb * slab119_bound - kbind_alb * slab119_unbound) - (g_normal_unbound + phl119) * slab119_unbound)
    d/dt(slab119_bound) <- 3600 * ((jb118 - jb119) / 1.243233333e-08 - (kunbind_alb * slab119_bound - kbind_alb * slab119_unbound) - (g_normal_bound + phl119) * slab119_bound)
    phl120 <- lsv_nor * (prs120 - pressure_lymphatic)
    d/dt(slab120_unbound) <- 3600 * ((jf119 - jf120) / 1.265633333e-08 + (kunbind_alb * slab120_bound - kbind_alb * slab120_unbound) - (g_normal_unbound + phl120) * slab120_unbound)
    d/dt(slab120_bound) <- 3600 * ((jb119 - jb120) / 1.265633333e-08 - (kunbind_alb * slab120_bound - kbind_alb * slab120_unbound) - (g_normal_bound + phl120) * slab120_bound)
    phl121 <- lsv_nor * (prs121 - pressure_lymphatic)
    d/dt(slab121_unbound) <- 3600 * ((jf120 - jf121) / 1.288233333e-08 + (kunbind_alb * slab121_bound - kbind_alb * slab121_unbound) - (g_normal_unbound + phl121) * slab121_unbound)
    d/dt(slab121_bound) <- 3600 * ((jb120 - jb121) / 1.288233333e-08 - (kunbind_alb * slab121_bound - kbind_alb * slab121_unbound) - (g_normal_bound + phl121) * slab121_bound)
    phl122 <- lsv_nor * (prs122 - pressure_lymphatic)
    d/dt(slab122_unbound) <- 3600 * ((jf121 - jf122) / 1.311033333e-08 + (kunbind_alb * slab122_bound - kbind_alb * slab122_unbound) - (g_normal_unbound + phl122) * slab122_unbound)
    d/dt(slab122_bound) <- 3600 * ((jb121 - jb122) / 1.311033333e-08 - (kunbind_alb * slab122_bound - kbind_alb * slab122_unbound) - (g_normal_bound + phl122) * slab122_bound)
    phl123 <- lsv_nor * (prs123 - pressure_lymphatic)
    d/dt(slab123_unbound) <- 3600 * ((jf122 - jf123) / 3.378645833e-08 + (kunbind_alb * slab123_bound - kbind_alb * slab123_unbound) - (g_normal_unbound + phl123) * slab123_unbound)
    d/dt(slab123_bound) <- 3600 * ((jb122 - jb123) / 3.378645833e-08 - (kunbind_alb * slab123_bound - kbind_alb * slab123_unbound) - (g_normal_bound + phl123) * slab123_bound)
    phl124 <- lsv_nor * (prs124 - pressure_lymphatic)
    d/dt(slab124_unbound) <- 3600 * ((jf123 - jf124) / 3.525520833e-08 + (kunbind_alb * slab124_bound - kbind_alb * slab124_unbound) - (g_normal_unbound + phl124) * slab124_unbound)
    d/dt(slab124_bound) <- 3600 * ((jb123 - jb124) / 3.525520833e-08 - (kunbind_alb * slab124_bound - kbind_alb * slab124_unbound) - (g_normal_bound + phl124) * slab124_bound)
    phl125 <- lsv_nor * (prs125 - pressure_lymphatic)
    d/dt(slab125_unbound) <- 3600 * ((jf124 - jf125) / 3.675520833e-08 + (kunbind_alb * slab125_bound - kbind_alb * slab125_unbound) - (g_normal_unbound + phl125) * slab125_unbound)
    d/dt(slab125_bound) <- 3600 * ((jb124 - jb125) / 3.675520833e-08 - (kunbind_alb * slab125_bound - kbind_alb * slab125_unbound) - (g_normal_bound + phl125) * slab125_bound)
    phl126 <- lsv_nor * (prs126 - pressure_lymphatic)
    d/dt(slab126_unbound) <- 3600 * ((jf125 - jf126) / 3.828645833e-08 + (kunbind_alb * slab126_bound - kbind_alb * slab126_unbound) - (g_normal_unbound + phl126) * slab126_unbound)
    d/dt(slab126_bound) <- 3600 * ((jb125 - jb126) / 3.828645833e-08 - (kunbind_alb * slab126_bound - kbind_alb * slab126_unbound) - (g_normal_bound + phl126) * slab126_bound)
    phl127 <- lsv_nor * (prs127 - pressure_lymphatic)
    d/dt(slab127_unbound) <- 3600 * ((jf126 - jf127) / 3.984895833e-08 + (kunbind_alb * slab127_bound - kbind_alb * slab127_unbound) - (g_normal_unbound + phl127) * slab127_unbound)
    d/dt(slab127_bound) <- 3600 * ((jb126 - jb127) / 3.984895833e-08 - (kunbind_alb * slab127_bound - kbind_alb * slab127_unbound) - (g_normal_bound + phl127) * slab127_bound)
    phl128 <- lsv_nor * (prs128 - pressure_lymphatic)
    d/dt(slab128_unbound) <- 3600 * ((jf127 - jf128) / 4.144270833e-08 + (kunbind_alb * slab128_bound - kbind_alb * slab128_unbound) - (g_normal_unbound + phl128) * slab128_unbound)
    d/dt(slab128_bound) <- 3600 * ((jb127 - jb128) / 4.144270833e-08 - (kunbind_alb * slab128_bound - kbind_alb * slab128_unbound) - (g_normal_bound + phl128) * slab128_bound)
    phl129 <- lsv_nor * (prs129 - pressure_lymphatic)
    d/dt(slab129_unbound) <- 3600 * ((jf128 - jf129) / 4.306770833e-08 + (kunbind_alb * slab129_bound - kbind_alb * slab129_unbound) - (g_normal_unbound + phl129) * slab129_unbound)
    d/dt(slab129_bound) <- 3600 * ((jb128 - jb129) / 4.306770833e-08 - (kunbind_alb * slab129_bound - kbind_alb * slab129_unbound) - (g_normal_bound + phl129) * slab129_bound)
    phl130 <- lsv_nor * (prs130 - pressure_lymphatic)
    d/dt(slab130_unbound) <- 3600 * ((jf129 - jf130) / 4.472395833e-08 + (kunbind_alb * slab130_bound - kbind_alb * slab130_unbound) - (g_normal_unbound + phl130) * slab130_unbound)
    d/dt(slab130_bound) <- 3600 * ((jb129 - jb130) / 4.472395833e-08 - (kunbind_alb * slab130_bound - kbind_alb * slab130_unbound) - (g_normal_bound + phl130) * slab130_bound)
    phl131 <- lsv_nor * (prs131 - pressure_lymphatic)
    d/dt(slab131_unbound) <- 3600 * ((jf130 - jf131) / 9.454166667e-08 + (kunbind_alb * slab131_bound - kbind_alb * slab131_unbound) - (g_normal_unbound + phl131) * slab131_unbound)
    d/dt(slab131_bound) <- 3600 * ((jb130 - jb131) / 9.454166667e-08 - (kunbind_alb * slab131_bound - kbind_alb * slab131_unbound) - (g_normal_bound + phl131) * slab131_bound)
    phl132 <- lsv_nor * (prs132 - pressure_lymphatic)
    d/dt(slab132_unbound) <- 3600 * ((jf131 - jf132) / 1.015416667e-07 + (kunbind_alb * slab132_bound - kbind_alb * slab132_unbound) - (g_normal_unbound + phl132) * slab132_unbound)
    d/dt(slab132_bound) <- 3600 * ((jb131 - jb132) / 1.015416667e-07 - (kunbind_alb * slab132_bound - kbind_alb * slab132_unbound) - (g_normal_bound + phl132) * slab132_bound)
    phl133 <- lsv_nor * (prs133 - pressure_lymphatic)
    d/dt(slab133_unbound) <- 3600 * ((jf132 - 0) / 1.087916667e-07 + (kunbind_alb * slab133_bound - kbind_alb * slab133_unbound) - (g_normal_unbound + phl133) * slab133_unbound)
    d/dt(slab133_bound) <- 3600 * ((jb132 - 0) / 1.087916667e-07 - (kunbind_alb * slab133_bound - kbind_alb * slab133_unbound) - (g_normal_bound + phl133) * slab133_bound)

    # Initial tumour cell density: viable (non-ablated) tumour shells only
    tumor_slab1(0) <- via1 * rbase_tumor_cell_density
    tumor_slab2(0) <- via2 * rbase_tumor_cell_density
    tumor_slab3(0) <- via3 * rbase_tumor_cell_density
    tumor_slab4(0) <- via4 * rbase_tumor_cell_density
    tumor_slab5(0) <- via5 * rbase_tumor_cell_density
    tumor_slab6(0) <- via6 * rbase_tumor_cell_density
    tumor_slab7(0) <- via7 * rbase_tumor_cell_density
    tumor_slab8(0) <- via8 * rbase_tumor_cell_density
    tumor_slab9(0) <- via9 * rbase_tumor_cell_density
    tumor_slab10(0) <- via10 * rbase_tumor_cell_density
    tumor_slab11(0) <- via11 * rbase_tumor_cell_density
    tumor_slab12(0) <- via12 * rbase_tumor_cell_density
    tumor_slab13(0) <- via13 * rbase_tumor_cell_density
    tumor_slab14(0) <- via14 * rbase_tumor_cell_density
    tumor_slab15(0) <- via15 * rbase_tumor_cell_density
    tumor_slab16(0) <- via16 * rbase_tumor_cell_density
    tumor_slab17(0) <- via17 * rbase_tumor_cell_density
    tumor_slab18(0) <- via18 * rbase_tumor_cell_density
    tumor_slab19(0) <- via19 * rbase_tumor_cell_density
    tumor_slab20(0) <- via20 * rbase_tumor_cell_density
    tumor_slab21(0) <- via21 * rbase_tumor_cell_density
    tumor_slab22(0) <- via22 * rbase_tumor_cell_density
    tumor_slab23(0) <- via23 * rbase_tumor_cell_density
    tumor_slab24(0) <- via24 * rbase_tumor_cell_density
    tumor_slab25(0) <- via25 * rbase_tumor_cell_density
    tumor_slab26(0) <- via26 * rbase_tumor_cell_density
    tumor_slab27(0) <- via27 * rbase_tumor_cell_density
    tumor_slab28(0) <- via28 * rbase_tumor_cell_density
    tumor_slab29(0) <- via29 * rbase_tumor_cell_density
    tumor_slab30(0) <- via30 * rbase_tumor_cell_density
    tumor_slab31(0) <- via31 * rbase_tumor_cell_density
    tumor_slab32(0) <- via32 * rbase_tumor_cell_density
    tumor_slab33(0) <- via33 * rbase_tumor_cell_density
    tumor_slab34(0) <- via34 * rbase_tumor_cell_density
    tumor_slab35(0) <- via35 * rbase_tumor_cell_density
    tumor_slab36(0) <- via36 * rbase_tumor_cell_density
    tumor_slab37(0) <- via37 * rbase_tumor_cell_density
    tumor_slab38(0) <- via38 * rbase_tumor_cell_density
    tumor_slab39(0) <- via39 * rbase_tumor_cell_density
    tumor_slab40(0) <- via40 * rbase_tumor_cell_density
    tumor_slab41(0) <- via41 * rbase_tumor_cell_density
    tumor_slab42(0) <- via42 * rbase_tumor_cell_density
    tumor_slab43(0) <- via43 * rbase_tumor_cell_density
    tumor_slab44(0) <- via44 * rbase_tumor_cell_density
    tumor_slab45(0) <- via45 * rbase_tumor_cell_density
    tumor_slab46(0) <- via46 * rbase_tumor_cell_density
    tumor_slab47(0) <- via47 * rbase_tumor_cell_density
    tumor_slab48(0) <- via48 * rbase_tumor_cell_density
    tumor_slab49(0) <- via49 * rbase_tumor_cell_density
    tumor_slab50(0) <- via50 * rbase_tumor_cell_density
    tumor_slab51(0) <- via51 * rbase_tumor_cell_density
    tumor_slab52(0) <- via52 * rbase_tumor_cell_density
    tumor_slab53(0) <- via53 * rbase_tumor_cell_density
    tumor_slab54(0) <- via54 * rbase_tumor_cell_density
    tumor_slab55(0) <- via55 * rbase_tumor_cell_density
    tumor_slab56(0) <- via56 * rbase_tumor_cell_density
    tumor_slab57(0) <- via57 * rbase_tumor_cell_density
    tumor_slab58(0) <- via58 * rbase_tumor_cell_density
    tumor_slab59(0) <- via59 * rbase_tumor_cell_density
    tumor_slab60(0) <- via60 * rbase_tumor_cell_density
    tumor_slab61(0) <- via61 * rbase_tumor_cell_density
    tumor_slab62(0) <- via62 * rbase_tumor_cell_density
    tumor_slab63(0) <- via63 * rbase_tumor_cell_density
    tumor_slab64(0) <- via64 * rbase_tumor_cell_density
    tumor_slab65(0) <- via65 * rbase_tumor_cell_density
    tumor_slab66(0) <- via66 * rbase_tumor_cell_density
    tumor_slab67(0) <- via67 * rbase_tumor_cell_density
    tumor_slab68(0) <- via68 * rbase_tumor_cell_density
    tumor_slab69(0) <- via69 * rbase_tumor_cell_density
    tumor_slab70(0) <- via70 * rbase_tumor_cell_density
    tumor_slab71(0) <- via71 * rbase_tumor_cell_density
    tumor_slab72(0) <- via72 * rbase_tumor_cell_density
    tumor_slab73(0) <- via73 * rbase_tumor_cell_density
    tumor_slab74(0) <- via74 * rbase_tumor_cell_density
    tumor_slab75(0) <- via75 * rbase_tumor_cell_density
    tumor_slab76(0) <- via76 * rbase_tumor_cell_density
    tumor_slab77(0) <- via77 * rbase_tumor_cell_density
    tumor_slab78(0) <- via78 * rbase_tumor_cell_density
    tumor_slab79(0) <- via79 * rbase_tumor_cell_density
    tumor_slab80(0) <- via80 * rbase_tumor_cell_density
    tumor_slab81(0) <- via81 * rbase_tumor_cell_density
    tumor_slab82(0) <- via82 * rbase_tumor_cell_density
    tumor_slab83(0) <- via83 * rbase_tumor_cell_density
    tumor_slab84(0) <- via84 * rbase_tumor_cell_density
    tumor_slab85(0) <- via85 * rbase_tumor_cell_density
    tumor_slab86(0) <- via86 * rbase_tumor_cell_density
    tumor_slab87(0) <- via87 * rbase_tumor_cell_density
    tumor_slab88(0) <- via88 * rbase_tumor_cell_density
    tumor_slab89(0) <- via89 * rbase_tumor_cell_density
    tumor_slab90(0) <- via90 * rbase_tumor_cell_density
    tumor_slab91(0) <- via91 * rbase_tumor_cell_density
    tumor_slab92(0) <- via92 * rbase_tumor_cell_density
    tumor_slab93(0) <- via93 * rbase_tumor_cell_density
    tumor_slab94(0) <- via94 * rbase_tumor_cell_density
    tumor_slab95(0) <- via95 * rbase_tumor_cell_density
    tumor_slab96(0) <- via96 * rbase_tumor_cell_density
    tumor_slab97(0) <- via97 * rbase_tumor_cell_density
    tumor_slab98(0) <- via98 * rbase_tumor_cell_density
    tumor_slab99(0) <- via99 * rbase_tumor_cell_density
    tumor_slab100(0) <- via100 * rbase_tumor_cell_density
    tumor_slab101(0) <- via101 * rbase_tumor_cell_density
    tumor_slab102(0) <- via102 * rbase_tumor_cell_density

    # Outputs
    vrisk <- 1.162916667e-10 * via1 + 1.240416667e-10 * via2 + 1.320416667e-10 * via3 + 1.402916667e-10 * via4 + 1.487916667e-10 * via5 + 1.575416667e-10 * via6 + 1.665416667e-10 * via7 + 1.757916667e-10 * via8 + 1.852916667e-10 * via9 + 1.950416667e-10 * via10 + 2.050416667e-10 * via11 + 2.152916667e-10 * via12 + 2.257916667e-10 * via13 + 2.365416667e-10 * via14 + 2.475416667e-10 * via15 + 2.587916667e-10 * via16 + 2.702916667e-10 * via17 + 2.820416667e-10 * via18 + 2.940416667e-10 * via19 + 3.062916667e-10 * via20 + 6.503333333e-10 * via21 + 7.023333333e-10 * via22 + 7.563333333e-10 * via23 + 8.123333333e-10 * via24 + 8.703333333e-10 * via25 + 9.303333333e-10 * via26 + 9.923333333e-10 * via27 + 1.056333333e-09 * via28 + 1.122333333e-09 * via29 + 1.190333333e-09 * via30 + 3.286458333e-09 * via31 + 3.755208333e-09 * via32 + 4.255208333e-09 * via33 + 4.786458333e-09 * via34 + 5.348958333e-09 * via35 + 5.942708333e-09 * via36 + 6.567708333e-09 * via37 + 7.223958333e-09 * via38 + 7.911458333e-09 * via39 + 8.630208333e-09 * via40 + 9.380208333e-09 * via41 + 1.016145833e-08 * via42 + 4.290333333e-09 * via43 + 4.422333333e-09 * via44 + 4.556333333e-09 * via45 + 4.692333333e-09 * via46 + 4.830333333e-09 * via47 + 4.970333333e-09 * via48 + 5.112333333e-09 * via49 + 5.256333333e-09 * via50 + 5.402333333e-09 * via51 + 5.550333333e-09 * via52 + 2.831291667e-09 * via53 + 2.869041667e-09 * via54 + 2.907041667e-09 * via55 + 2.945291667e-09 * via56 + 2.983791667e-09 * via57 + 3.022541667e-09 * via58 + 3.061541667e-09 * via59 + 3.100791667e-09 * via60 + 3.140291667e-09 * via61 + 3.180041667e-09 * via62 + 3.220041667e-09 * via63 + 3.260291667e-09 * via64 + 3.300791667e-09 * via65 + 3.341541667e-09 * via66 + 3.382541667e-09 * via67 + 3.423791667e-09 * via68 + 3.465291667e-09 * via69 + 3.507041667e-09 * via70 + 3.549041667e-09 * via71 + 3.591291667e-09 * via72 + 3.633791667e-09 * via73 + 3.676541667e-09 * via74 + 3.719541667e-09 * via75 + 3.762791667e-09 * via76 + 3.806291667e-09 * via77 + 3.850041667e-09 * via78 + 3.894041667e-09 * via79 + 3.938291667e-09 * via80 + 3.982791667e-09 * via81 + 4.027541667e-09 * via82 + 4.072541667e-09 * via83 + 4.117791667e-09 * via84 + 4.163291667e-09 * via85 + 4.209041667e-09 * via86 + 4.255041667e-09 * via87 + 4.301291667e-09 * via88 + 4.347791667e-09 * via89 + 4.394541667e-09 * via90 + 4.441541667e-09 * via91 + 4.488791667e-09 * via92 + 4.536291667e-09 * via93 + 4.584041667e-09 * via94 + 4.632041667e-09 * via95 + 4.680291667e-09 * via96 + 4.728791667e-09 * via97 + 4.777541667e-09 * via98 + 4.826541667e-09 * via99 + 4.875791667e-09 * via100 + 4.925291667e-09 * via101 + 4.975041667e-09 * via102
    c_risk_unbound <- (1.162916667e-10 * via1 * slab1_unbound + 1.240416667e-10 * via2 * slab2_unbound + 1.320416667e-10 * via3 * slab3_unbound + 1.402916667e-10 * via4 * slab4_unbound + 1.487916667e-10 * via5 * slab5_unbound + 1.575416667e-10 * via6 * slab6_unbound + 1.665416667e-10 * via7 * slab7_unbound + 1.757916667e-10 * via8 * slab8_unbound + 1.852916667e-10 * via9 * slab9_unbound + 1.950416667e-10 * via10 * slab10_unbound + 2.050416667e-10 * via11 * slab11_unbound + 2.152916667e-10 * via12 * slab12_unbound + 2.257916667e-10 * via13 * slab13_unbound + 2.365416667e-10 * via14 * slab14_unbound + 2.475416667e-10 * via15 * slab15_unbound + 2.587916667e-10 * via16 * slab16_unbound + 2.702916667e-10 * via17 * slab17_unbound + 2.820416667e-10 * via18 * slab18_unbound + 2.940416667e-10 * via19 * slab19_unbound + 3.062916667e-10 * via20 * slab20_unbound + 6.503333333e-10 * via21 * slab21_unbound + 7.023333333e-10 * via22 * slab22_unbound + 7.563333333e-10 * via23 * slab23_unbound + 8.123333333e-10 * via24 * slab24_unbound + 8.703333333e-10 * via25 * slab25_unbound + 9.303333333e-10 * via26 * slab26_unbound + 9.923333333e-10 * via27 * slab27_unbound + 1.056333333e-09 * via28 * slab28_unbound + 1.122333333e-09 * via29 * slab29_unbound + 1.190333333e-09 * via30 * slab30_unbound + 3.286458333e-09 * via31 * slab31_unbound + 3.755208333e-09 * via32 * slab32_unbound + 4.255208333e-09 * via33 * slab33_unbound + 4.786458333e-09 * via34 * slab34_unbound + 5.348958333e-09 * via35 * slab35_unbound + 5.942708333e-09 * via36 * slab36_unbound + 6.567708333e-09 * via37 * slab37_unbound + 7.223958333e-09 * via38 * slab38_unbound + 7.911458333e-09 * via39 * slab39_unbound + 8.630208333e-09 * via40 * slab40_unbound + 9.380208333e-09 * via41 * slab41_unbound + 1.016145833e-08 * via42 * slab42_unbound + 4.290333333e-09 * via43 * slab43_unbound + 4.422333333e-09 * via44 * slab44_unbound + 4.556333333e-09 * via45 * slab45_unbound + 4.692333333e-09 * via46 * slab46_unbound + 4.830333333e-09 * via47 * slab47_unbound + 4.970333333e-09 * via48 * slab48_unbound + 5.112333333e-09 * via49 * slab49_unbound + 5.256333333e-09 * via50 * slab50_unbound + 5.402333333e-09 * via51 * slab51_unbound + 5.550333333e-09 * via52 * slab52_unbound + 2.831291667e-09 * via53 * slab53_unbound + 2.869041667e-09 * via54 * slab54_unbound + 2.907041667e-09 * via55 * slab55_unbound + 2.945291667e-09 * via56 * slab56_unbound + 2.983791667e-09 * via57 * slab57_unbound + 3.022541667e-09 * via58 * slab58_unbound + 3.061541667e-09 * via59 * slab59_unbound + 3.100791667e-09 * via60 * slab60_unbound + 3.140291667e-09 * via61 * slab61_unbound + 3.180041667e-09 * via62 * slab62_unbound + 3.220041667e-09 * via63 * slab63_unbound + 3.260291667e-09 * via64 * slab64_unbound + 3.300791667e-09 * via65 * slab65_unbound + 3.341541667e-09 * via66 * slab66_unbound + 3.382541667e-09 * via67 * slab67_unbound + 3.423791667e-09 * via68 * slab68_unbound + 3.465291667e-09 * via69 * slab69_unbound + 3.507041667e-09 * via70 * slab70_unbound + 3.549041667e-09 * via71 * slab71_unbound + 3.591291667e-09 * via72 * slab72_unbound + 3.633791667e-09 * via73 * slab73_unbound + 3.676541667e-09 * via74 * slab74_unbound + 3.719541667e-09 * via75 * slab75_unbound + 3.762791667e-09 * via76 * slab76_unbound + 3.806291667e-09 * via77 * slab77_unbound + 3.850041667e-09 * via78 * slab78_unbound + 3.894041667e-09 * via79 * slab79_unbound + 3.938291667e-09 * via80 * slab80_unbound + 3.982791667e-09 * via81 * slab81_unbound + 4.027541667e-09 * via82 * slab82_unbound + 4.072541667e-09 * via83 * slab83_unbound + 4.117791667e-09 * via84 * slab84_unbound + 4.163291667e-09 * via85 * slab85_unbound + 4.209041667e-09 * via86 * slab86_unbound + 4.255041667e-09 * via87 * slab87_unbound + 4.301291667e-09 * via88 * slab88_unbound + 4.347791667e-09 * via89 * slab89_unbound + 4.394541667e-09 * via90 * slab90_unbound + 4.441541667e-09 * via91 * slab91_unbound + 4.488791667e-09 * via92 * slab92_unbound + 4.536291667e-09 * via93 * slab93_unbound + 4.584041667e-09 * via94 * slab94_unbound + 4.632041667e-09 * via95 * slab95_unbound + 4.680291667e-09 * via96 * slab96_unbound + 4.728791667e-09 * via97 * slab97_unbound + 4.777541667e-09 * via98 * slab98_unbound + 4.826541667e-09 * via99 * slab99_unbound + 4.875791667e-09 * via100 * slab100_unbound + 4.925291667e-09 * via101 * slab101_unbound + 4.975041667e-09 * via102 * slab102_unbound) / vrisk
    c_risk_bound <- (1.162916667e-10 * via1 * slab1_bound + 1.240416667e-10 * via2 * slab2_bound + 1.320416667e-10 * via3 * slab3_bound + 1.402916667e-10 * via4 * slab4_bound + 1.487916667e-10 * via5 * slab5_bound + 1.575416667e-10 * via6 * slab6_bound + 1.665416667e-10 * via7 * slab7_bound + 1.757916667e-10 * via8 * slab8_bound + 1.852916667e-10 * via9 * slab9_bound + 1.950416667e-10 * via10 * slab10_bound + 2.050416667e-10 * via11 * slab11_bound + 2.152916667e-10 * via12 * slab12_bound + 2.257916667e-10 * via13 * slab13_bound + 2.365416667e-10 * via14 * slab14_bound + 2.475416667e-10 * via15 * slab15_bound + 2.587916667e-10 * via16 * slab16_bound + 2.702916667e-10 * via17 * slab17_bound + 2.820416667e-10 * via18 * slab18_bound + 2.940416667e-10 * via19 * slab19_bound + 3.062916667e-10 * via20 * slab20_bound + 6.503333333e-10 * via21 * slab21_bound + 7.023333333e-10 * via22 * slab22_bound + 7.563333333e-10 * via23 * slab23_bound + 8.123333333e-10 * via24 * slab24_bound + 8.703333333e-10 * via25 * slab25_bound + 9.303333333e-10 * via26 * slab26_bound + 9.923333333e-10 * via27 * slab27_bound + 1.056333333e-09 * via28 * slab28_bound + 1.122333333e-09 * via29 * slab29_bound + 1.190333333e-09 * via30 * slab30_bound + 3.286458333e-09 * via31 * slab31_bound + 3.755208333e-09 * via32 * slab32_bound + 4.255208333e-09 * via33 * slab33_bound + 4.786458333e-09 * via34 * slab34_bound + 5.348958333e-09 * via35 * slab35_bound + 5.942708333e-09 * via36 * slab36_bound + 6.567708333e-09 * via37 * slab37_bound + 7.223958333e-09 * via38 * slab38_bound + 7.911458333e-09 * via39 * slab39_bound + 8.630208333e-09 * via40 * slab40_bound + 9.380208333e-09 * via41 * slab41_bound + 1.016145833e-08 * via42 * slab42_bound + 4.290333333e-09 * via43 * slab43_bound + 4.422333333e-09 * via44 * slab44_bound + 4.556333333e-09 * via45 * slab45_bound + 4.692333333e-09 * via46 * slab46_bound + 4.830333333e-09 * via47 * slab47_bound + 4.970333333e-09 * via48 * slab48_bound + 5.112333333e-09 * via49 * slab49_bound + 5.256333333e-09 * via50 * slab50_bound + 5.402333333e-09 * via51 * slab51_bound + 5.550333333e-09 * via52 * slab52_bound + 2.831291667e-09 * via53 * slab53_bound + 2.869041667e-09 * via54 * slab54_bound + 2.907041667e-09 * via55 * slab55_bound + 2.945291667e-09 * via56 * slab56_bound + 2.983791667e-09 * via57 * slab57_bound + 3.022541667e-09 * via58 * slab58_bound + 3.061541667e-09 * via59 * slab59_bound + 3.100791667e-09 * via60 * slab60_bound + 3.140291667e-09 * via61 * slab61_bound + 3.180041667e-09 * via62 * slab62_bound + 3.220041667e-09 * via63 * slab63_bound + 3.260291667e-09 * via64 * slab64_bound + 3.300791667e-09 * via65 * slab65_bound + 3.341541667e-09 * via66 * slab66_bound + 3.382541667e-09 * via67 * slab67_bound + 3.423791667e-09 * via68 * slab68_bound + 3.465291667e-09 * via69 * slab69_bound + 3.507041667e-09 * via70 * slab70_bound + 3.549041667e-09 * via71 * slab71_bound + 3.591291667e-09 * via72 * slab72_bound + 3.633791667e-09 * via73 * slab73_bound + 3.676541667e-09 * via74 * slab74_bound + 3.719541667e-09 * via75 * slab75_bound + 3.762791667e-09 * via76 * slab76_bound + 3.806291667e-09 * via77 * slab77_bound + 3.850041667e-09 * via78 * slab78_bound + 3.894041667e-09 * via79 * slab79_bound + 3.938291667e-09 * via80 * slab80_bound + 3.982791667e-09 * via81 * slab81_bound + 4.027541667e-09 * via82 * slab82_bound + 4.072541667e-09 * via83 * slab83_bound + 4.117791667e-09 * via84 * slab84_bound + 4.163291667e-09 * via85 * slab85_bound + 4.209041667e-09 * via86 * slab86_bound + 4.255041667e-09 * via87 * slab87_bound + 4.301291667e-09 * via88 * slab88_bound + 4.347791667e-09 * via89 * slab89_bound + 4.394541667e-09 * via90 * slab90_bound + 4.441541667e-09 * via91 * slab91_bound + 4.488791667e-09 * via92 * slab92_bound + 4.536291667e-09 * via93 * slab93_bound + 4.584041667e-09 * via94 * slab94_bound + 4.632041667e-09 * via95 * slab95_bound + 4.680291667e-09 * via96 * slab96_bound + 4.728791667e-09 * via97 * slab97_bound + 4.777541667e-09 * via98 * slab98_bound + 4.826541667e-09 * via99 * slab99_bound + 4.875791667e-09 * via100 * slab100_bound + 4.925291667e-09 * via101 * slab101_bound + 4.975041667e-09 * via102 * slab102_bound) / vrisk
    cintra_risk <- (1.162916667e-10 * via1 * intracell_slab1 + 1.240416667e-10 * via2 * intracell_slab2 + 1.320416667e-10 * via3 * intracell_slab3 + 1.402916667e-10 * via4 * intracell_slab4 + 1.487916667e-10 * via5 * intracell_slab5 + 1.575416667e-10 * via6 * intracell_slab6 + 1.665416667e-10 * via7 * intracell_slab7 + 1.757916667e-10 * via8 * intracell_slab8 + 1.852916667e-10 * via9 * intracell_slab9 + 1.950416667e-10 * via10 * intracell_slab10 + 2.050416667e-10 * via11 * intracell_slab11 + 2.152916667e-10 * via12 * intracell_slab12 + 2.257916667e-10 * via13 * intracell_slab13 + 2.365416667e-10 * via14 * intracell_slab14 + 2.475416667e-10 * via15 * intracell_slab15 + 2.587916667e-10 * via16 * intracell_slab16 + 2.702916667e-10 * via17 * intracell_slab17 + 2.820416667e-10 * via18 * intracell_slab18 + 2.940416667e-10 * via19 * intracell_slab19 + 3.062916667e-10 * via20 * intracell_slab20 + 6.503333333e-10 * via21 * intracell_slab21 + 7.023333333e-10 * via22 * intracell_slab22 + 7.563333333e-10 * via23 * intracell_slab23 + 8.123333333e-10 * via24 * intracell_slab24 + 8.703333333e-10 * via25 * intracell_slab25 + 9.303333333e-10 * via26 * intracell_slab26 + 9.923333333e-10 * via27 * intracell_slab27 + 1.056333333e-09 * via28 * intracell_slab28 + 1.122333333e-09 * via29 * intracell_slab29 + 1.190333333e-09 * via30 * intracell_slab30 + 3.286458333e-09 * via31 * intracell_slab31 + 3.755208333e-09 * via32 * intracell_slab32 + 4.255208333e-09 * via33 * intracell_slab33 + 4.786458333e-09 * via34 * intracell_slab34 + 5.348958333e-09 * via35 * intracell_slab35 + 5.942708333e-09 * via36 * intracell_slab36 + 6.567708333e-09 * via37 * intracell_slab37 + 7.223958333e-09 * via38 * intracell_slab38 + 7.911458333e-09 * via39 * intracell_slab39 + 8.630208333e-09 * via40 * intracell_slab40 + 9.380208333e-09 * via41 * intracell_slab41 + 1.016145833e-08 * via42 * intracell_slab42 + 4.290333333e-09 * via43 * intracell_slab43 + 4.422333333e-09 * via44 * intracell_slab44 + 4.556333333e-09 * via45 * intracell_slab45 + 4.692333333e-09 * via46 * intracell_slab46 + 4.830333333e-09 * via47 * intracell_slab47 + 4.970333333e-09 * via48 * intracell_slab48 + 5.112333333e-09 * via49 * intracell_slab49 + 5.256333333e-09 * via50 * intracell_slab50 + 5.402333333e-09 * via51 * intracell_slab51 + 5.550333333e-09 * via52 * intracell_slab52 + 2.831291667e-09 * via53 * intracell_slab53 + 2.869041667e-09 * via54 * intracell_slab54 + 2.907041667e-09 * via55 * intracell_slab55 + 2.945291667e-09 * via56 * intracell_slab56 + 2.983791667e-09 * via57 * intracell_slab57 + 3.022541667e-09 * via58 * intracell_slab58 + 3.061541667e-09 * via59 * intracell_slab59 + 3.100791667e-09 * via60 * intracell_slab60 + 3.140291667e-09 * via61 * intracell_slab61 + 3.180041667e-09 * via62 * intracell_slab62 + 3.220041667e-09 * via63 * intracell_slab63 + 3.260291667e-09 * via64 * intracell_slab64 + 3.300791667e-09 * via65 * intracell_slab65 + 3.341541667e-09 * via66 * intracell_slab66 + 3.382541667e-09 * via67 * intracell_slab67 + 3.423791667e-09 * via68 * intracell_slab68 + 3.465291667e-09 * via69 * intracell_slab69 + 3.507041667e-09 * via70 * intracell_slab70 + 3.549041667e-09 * via71 * intracell_slab71 + 3.591291667e-09 * via72 * intracell_slab72 + 3.633791667e-09 * via73 * intracell_slab73 + 3.676541667e-09 * via74 * intracell_slab74 + 3.719541667e-09 * via75 * intracell_slab75 + 3.762791667e-09 * via76 * intracell_slab76 + 3.806291667e-09 * via77 * intracell_slab77 + 3.850041667e-09 * via78 * intracell_slab78 + 3.894041667e-09 * via79 * intracell_slab79 + 3.938291667e-09 * via80 * intracell_slab80 + 3.982791667e-09 * via81 * intracell_slab81 + 4.027541667e-09 * via82 * intracell_slab82 + 4.072541667e-09 * via83 * intracell_slab83 + 4.117791667e-09 * via84 * intracell_slab84 + 4.163291667e-09 * via85 * intracell_slab85 + 4.209041667e-09 * via86 * intracell_slab86 + 4.255041667e-09 * via87 * intracell_slab87 + 4.301291667e-09 * via88 * intracell_slab88 + 4.347791667e-09 * via89 * intracell_slab89 + 4.394541667e-09 * via90 * intracell_slab90 + 4.441541667e-09 * via91 * intracell_slab91 + 4.488791667e-09 * via92 * intracell_slab92 + 4.536291667e-09 * via93 * intracell_slab93 + 4.584041667e-09 * via94 * intracell_slab94 + 4.632041667e-09 * via95 * intracell_slab95 + 4.680291667e-09 * via96 * intracell_slab96 + 4.728791667e-09 * via97 * intracell_slab97 + 4.777541667e-09 * via98 * intracell_slab98 + 4.826541667e-09 * via99 * intracell_slab99 + 4.875791667e-09 * via100 * intracell_slab100 + 4.925291667e-09 * via101 * intracell_slab101 + 4.975041667e-09 * via102 * intracell_slab102) / vrisk
    surv_frac <- (1.162916667e-10 * via1 * tumor_slab1 + 1.240416667e-10 * via2 * tumor_slab2 + 1.320416667e-10 * via3 * tumor_slab3 + 1.402916667e-10 * via4 * tumor_slab4 + 1.487916667e-10 * via5 * tumor_slab5 + 1.575416667e-10 * via6 * tumor_slab6 + 1.665416667e-10 * via7 * tumor_slab7 + 1.757916667e-10 * via8 * tumor_slab8 + 1.852916667e-10 * via9 * tumor_slab9 + 1.950416667e-10 * via10 * tumor_slab10 + 2.050416667e-10 * via11 * tumor_slab11 + 2.152916667e-10 * via12 * tumor_slab12 + 2.257916667e-10 * via13 * tumor_slab13 + 2.365416667e-10 * via14 * tumor_slab14 + 2.475416667e-10 * via15 * tumor_slab15 + 2.587916667e-10 * via16 * tumor_slab16 + 2.702916667e-10 * via17 * tumor_slab17 + 2.820416667e-10 * via18 * tumor_slab18 + 2.940416667e-10 * via19 * tumor_slab19 + 3.062916667e-10 * via20 * tumor_slab20 + 6.503333333e-10 * via21 * tumor_slab21 + 7.023333333e-10 * via22 * tumor_slab22 + 7.563333333e-10 * via23 * tumor_slab23 + 8.123333333e-10 * via24 * tumor_slab24 + 8.703333333e-10 * via25 * tumor_slab25 + 9.303333333e-10 * via26 * tumor_slab26 + 9.923333333e-10 * via27 * tumor_slab27 + 1.056333333e-09 * via28 * tumor_slab28 + 1.122333333e-09 * via29 * tumor_slab29 + 1.190333333e-09 * via30 * tumor_slab30 + 3.286458333e-09 * via31 * tumor_slab31 + 3.755208333e-09 * via32 * tumor_slab32 + 4.255208333e-09 * via33 * tumor_slab33 + 4.786458333e-09 * via34 * tumor_slab34 + 5.348958333e-09 * via35 * tumor_slab35 + 5.942708333e-09 * via36 * tumor_slab36 + 6.567708333e-09 * via37 * tumor_slab37 + 7.223958333e-09 * via38 * tumor_slab38 + 7.911458333e-09 * via39 * tumor_slab39 + 8.630208333e-09 * via40 * tumor_slab40 + 9.380208333e-09 * via41 * tumor_slab41 + 1.016145833e-08 * via42 * tumor_slab42 + 4.290333333e-09 * via43 * tumor_slab43 + 4.422333333e-09 * via44 * tumor_slab44 + 4.556333333e-09 * via45 * tumor_slab45 + 4.692333333e-09 * via46 * tumor_slab46 + 4.830333333e-09 * via47 * tumor_slab47 + 4.970333333e-09 * via48 * tumor_slab48 + 5.112333333e-09 * via49 * tumor_slab49 + 5.256333333e-09 * via50 * tumor_slab50 + 5.402333333e-09 * via51 * tumor_slab51 + 5.550333333e-09 * via52 * tumor_slab52 + 2.831291667e-09 * via53 * tumor_slab53 + 2.869041667e-09 * via54 * tumor_slab54 + 2.907041667e-09 * via55 * tumor_slab55 + 2.945291667e-09 * via56 * tumor_slab56 + 2.983791667e-09 * via57 * tumor_slab57 + 3.022541667e-09 * via58 * tumor_slab58 + 3.061541667e-09 * via59 * tumor_slab59 + 3.100791667e-09 * via60 * tumor_slab60 + 3.140291667e-09 * via61 * tumor_slab61 + 3.180041667e-09 * via62 * tumor_slab62 + 3.220041667e-09 * via63 * tumor_slab63 + 3.260291667e-09 * via64 * tumor_slab64 + 3.300791667e-09 * via65 * tumor_slab65 + 3.341541667e-09 * via66 * tumor_slab66 + 3.382541667e-09 * via67 * tumor_slab67 + 3.423791667e-09 * via68 * tumor_slab68 + 3.465291667e-09 * via69 * tumor_slab69 + 3.507041667e-09 * via70 * tumor_slab70 + 3.549041667e-09 * via71 * tumor_slab71 + 3.591291667e-09 * via72 * tumor_slab72 + 3.633791667e-09 * via73 * tumor_slab73 + 3.676541667e-09 * via74 * tumor_slab74 + 3.719541667e-09 * via75 * tumor_slab75 + 3.762791667e-09 * via76 * tumor_slab76 + 3.806291667e-09 * via77 * tumor_slab77 + 3.850041667e-09 * via78 * tumor_slab78 + 3.894041667e-09 * via79 * tumor_slab79 + 3.938291667e-09 * via80 * tumor_slab80 + 3.982791667e-09 * via81 * tumor_slab81 + 4.027541667e-09 * via82 * tumor_slab82 + 4.072541667e-09 * via83 * tumor_slab83 + 4.117791667e-09 * via84 * tumor_slab84 + 4.163291667e-09 * via85 * tumor_slab85 + 4.209041667e-09 * via86 * tumor_slab86 + 4.255041667e-09 * via87 * tumor_slab87 + 4.301291667e-09 * via88 * tumor_slab88 + 4.347791667e-09 * via89 * tumor_slab89 + 4.394541667e-09 * via90 * tumor_slab90 + 4.441541667e-09 * via91 * tumor_slab91 + 4.488791667e-09 * via92 * tumor_slab92 + 4.536291667e-09 * via93 * tumor_slab93 + 4.584041667e-09 * via94 * tumor_slab94 + 4.632041667e-09 * via95 * tumor_slab95 + 4.680291667e-09 * via96 * tumor_slab96 + 4.728791667e-09 * via97 * tumor_slab97 + 4.777541667e-09 * via98 * tumor_slab98 + 4.826541667e-09 * via99 * tumor_slab99 + 4.875791667e-09 * via100 * tumor_slab100 + 4.925291667e-09 * via101 * tumor_slab101 + 4.975041667e-09 * via102 * tumor_slab102) / (vrisk * rbase_tumor_cell_density)
    c_normal_max_unbound <- (df102 /       5e-05 * slab102_unbound + d_normal_unbound /       5e-05 * slab103_unbound) / (df102 /       5e-05 + d_normal_unbound /       5e-05)
    c_normal_max_bound <- (db102 /       5e-05 * slab102_bound + d_normal_bound /       5e-05 * slab103_bound) / (db102 /       5e-05 + d_normal_bound /       5e-05)
    c_normal_unbound <- (5.025041667e-09 * slab103_unbound + 5.075291667e-09 * slab104_unbound + 5.125791667e-09 * slab105_unbound + 5.176541667e-09 * slab106_unbound + 5.227541667e-09 * slab107_unbound + 5.278791667e-09 * slab108_unbound + 5.330291667e-09 * slab109_unbound + 5.382041667e-09 * slab110_unbound + 5.434041667e-09 * slab111_unbound + 5.486291667e-09 * slab112_unbound + 1.113033333e-08 * slab113_unbound + 1.134233333e-08 * slab114_unbound + 1.155633333e-08 * slab115_unbound + 1.177233333e-08 * slab116_unbound + 1.199033333e-08 * slab117_unbound + 1.221033333e-08 * slab118_unbound + 1.243233333e-08 * slab119_unbound + 1.265633333e-08 * slab120_unbound + 1.288233333e-08 * slab121_unbound + 1.311033333e-08 * slab122_unbound + 3.378645833e-08 * slab123_unbound + 3.525520833e-08 * slab124_unbound + 3.675520833e-08 * slab125_unbound + 3.828645833e-08 * slab126_unbound + 3.984895833e-08 * slab127_unbound + 4.144270833e-08 * slab128_unbound + 4.306770833e-08 * slab129_unbound + 4.472395833e-08 * slab130_unbound + 9.454166667e-08 * slab131_unbound + 1.015416667e-07 * slab132_unbound + 1.087916667e-07 * slab133_unbound) / 7.916666667e-07
    c_normal_bound <- (5.025041667e-09 * slab103_bound + 5.075291667e-09 * slab104_bound + 5.125791667e-09 * slab105_bound + 5.176541667e-09 * slab106_bound + 5.227541667e-09 * slab107_bound + 5.278791667e-09 * slab108_bound + 5.330291667e-09 * slab109_bound + 5.382041667e-09 * slab110_bound + 5.434041667e-09 * slab111_bound + 5.486291667e-09 * slab112_bound + 1.113033333e-08 * slab113_bound + 1.134233333e-08 * slab114_bound + 1.155633333e-08 * slab115_bound + 1.177233333e-08 * slab116_bound + 1.199033333e-08 * slab117_bound + 1.221033333e-08 * slab118_bound + 1.243233333e-08 * slab119_bound + 1.265633333e-08 * slab120_bound + 1.288233333e-08 * slab121_bound + 1.311033333e-08 * slab122_bound + 3.378645833e-08 * slab123_bound + 3.525520833e-08 * slab124_bound + 3.675520833e-08 * slab125_bound + 3.828645833e-08 * slab126_bound + 3.984895833e-08 * slab127_bound + 4.144270833e-08 * slab128_bound + 4.306770833e-08 * slab129_bound + 4.472395833e-08 * slab130_bound + 9.454166667e-08 * slab131_bound + 1.015416667e-07 * slab132_bound + 1.087916667e-07 * slab133_bound) / 7.916666667e-07
    ifp_mean_tumor <- (1.162916667e-10 * prs1 + 1.240416667e-10 * prs2 + 1.320416667e-10 * prs3 + 1.402916667e-10 * prs4 + 1.487916667e-10 * prs5 + 1.575416667e-10 * prs6 + 1.665416667e-10 * prs7 + 1.757916667e-10 * prs8 + 1.852916667e-10 * prs9 + 1.950416667e-10 * prs10 + 2.050416667e-10 * prs11 + 2.152916667e-10 * prs12 + 2.257916667e-10 * prs13 + 2.365416667e-10 * prs14 + 2.475416667e-10 * prs15 + 2.587916667e-10 * prs16 + 2.702916667e-10 * prs17 + 2.820416667e-10 * prs18 + 2.940416667e-10 * prs19 + 3.062916667e-10 * prs20 + 6.503333333e-10 * prs21 + 7.023333333e-10 * prs22 + 7.563333333e-10 * prs23 + 8.123333333e-10 * prs24 + 8.703333333e-10 * prs25 + 9.303333333e-10 * prs26 + 9.923333333e-10 * prs27 + 1.056333333e-09 * prs28 + 1.122333333e-09 * prs29 + 1.190333333e-09 * prs30 + 3.286458333e-09 * prs31 + 3.755208333e-09 * prs32 + 4.255208333e-09 * prs33 + 4.786458333e-09 * prs34 + 5.348958333e-09 * prs35 + 5.942708333e-09 * prs36 + 6.567708333e-09 * prs37 + 7.223958333e-09 * prs38 + 7.911458333e-09 * prs39 + 8.630208333e-09 * prs40 + 9.380208333e-09 * prs41 + 1.016145833e-08 * prs42 + 4.290333333e-09 * prs43 + 4.422333333e-09 * prs44 + 4.556333333e-09 * prs45 + 4.692333333e-09 * prs46 + 4.830333333e-09 * prs47 + 4.970333333e-09 * prs48 + 5.112333333e-09 * prs49 + 5.256333333e-09 * prs50 + 5.402333333e-09 * prs51 + 5.550333333e-09 * prs52 + 2.831291667e-09 * prs53 + 2.869041667e-09 * prs54 + 2.907041667e-09 * prs55 + 2.945291667e-09 * prs56 + 2.983791667e-09 * prs57 + 3.022541667e-09 * prs58 + 3.061541667e-09 * prs59 + 3.100791667e-09 * prs60 + 3.140291667e-09 * prs61 + 3.180041667e-09 * prs62 + 3.220041667e-09 * prs63 + 3.260291667e-09 * prs64 + 3.300791667e-09 * prs65 + 3.341541667e-09 * prs66 + 3.382541667e-09 * prs67 + 3.423791667e-09 * prs68 + 3.465291667e-09 * prs69 + 3.507041667e-09 * prs70 + 3.549041667e-09 * prs71 + 3.591291667e-09 * prs72 + 3.633791667e-09 * prs73 + 3.676541667e-09 * prs74 + 3.719541667e-09 * prs75 + 3.762791667e-09 * prs76 + 3.806291667e-09 * prs77 + 3.850041667e-09 * prs78 + 3.894041667e-09 * prs79 + 3.938291667e-09 * prs80 + 3.982791667e-09 * prs81 + 4.027541667e-09 * prs82 + 4.072541667e-09 * prs83 + 4.117791667e-09 * prs84 + 4.163291667e-09 * prs85 + 4.209041667e-09 * prs86 + 4.255041667e-09 * prs87 + 4.301291667e-09 * prs88 + 4.347791667e-09 * prs89 + 4.394541667e-09 * prs90 + 4.441541667e-09 * prs91 + 4.488791667e-09 * prs92 + 4.536291667e-09 * prs93 + 4.584041667e-09 * prs94 + 4.632041667e-09 * prs95 + 4.680291667e-09 * prs96 + 4.728791667e-09 * prs97 + 4.777541667e-09 * prs98 + 4.826541667e-09 * prs99 + 4.875791667e-09 * prs100 + 4.925291667e-09 * prs101 + 4.975041667e-09 * prs102) / 3.322083333e-07
    ifp_mean_normal <- (5.025041667e-09 * prs103 + 5.075291667e-09 * prs104 + 5.125791667e-09 * prs105 + 5.176541667e-09 * prs106 + 5.227541667e-09 * prs107 + 5.278791667e-09 * prs108 + 5.330291667e-09 * prs109 + 5.382041667e-09 * prs110 + 5.434041667e-09 * prs111 + 5.486291667e-09 * prs112 + 1.113033333e-08 * prs113 + 1.134233333e-08 * prs114 + 1.155633333e-08 * prs115 + 1.177233333e-08 * prs116 + 1.199033333e-08 * prs117 + 1.221033333e-08 * prs118 + 1.243233333e-08 * prs119 + 1.265633333e-08 * prs120 + 1.288233333e-08 * prs121 + 1.311033333e-08 * prs122 + 3.378645833e-08 * prs123 + 3.525520833e-08 * prs124 + 3.675520833e-08 * prs125 + 3.828645833e-08 * prs126 + 3.984895833e-08 * prs127 + 4.144270833e-08 * prs128 + 4.306770833e-08 * prs129 + 4.472395833e-08 * prs130 + 9.454166667e-08 * prs131 + 1.015416667e-07 * prs132 + 1.087916667e-07 * prs133) / 7.916666667e-07
  })
}
