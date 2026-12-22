# Tendances des précipitations du bassin versant du Loukkos (1991-2020)

Scripts et données du chapitre « Tendances des précipitations dans le bassin versant du Loukkos, 1991-2020 » (Monitoring V).

Trois produits maillés sont comparés: CHIRPS v3, ERA5-Land et TerraClimate. Les tendances sont estimées par le test de Mann-Kendall et la pente de Sen (échelles annuelle, mensuelle, saisonnière et pixel par pixel).

## Contenu

| Fichier | Rôle |
|---|---|
| `scripts/01_extraction_precipitations_GEE.js` | Extraction des précipitations (moyenne du bassin) dans Google Earth Engine |
| `scripts/02_tendances_bassin_GEE.js` | Mann-Kendall, pente de Sen, Hamed-Rao, MK saisonnier, FDR (moyenne du bassin) |
| `scripts/03_tendances_spatiales_GEE.js` | Mann-Kendall et pente de Sen pixel par pixel, accord du signe entre produits |
| `scripts/04_analyse_tendances_loukkos.py` | Analyse des séries exportées (accord entre produits, tendances, figures) |
| `donnees/` | Séries mensuelles, indices annuels, comparaison deux à deux, résumé spatial |

## Utilisation

1. Exécuter les scripts `01` à `03` dans le Code Editor de Google Earth Engine (adapter les chemins des assets).
2. Exporter les tables CSV vers un dossier local.
3. Lancer: `python scripts/04_analyse_tendances_loukkos.py DOSSIER_CSV [DOSSIER_RESULTATS] [--coupure ANNEE]`

## Données sources

- CHIRPS v3 (`UCSB-CHC/CHIRPS/V3/PENTAD`)
- ERA5-Land, agrégats mensuels (`ECMWF/ERA5_LAND/MONTHLY_AGGR`)
- TerraClimate (`IDAHO_EPSCOR/TERRACLIMATE`)
- Contour du bassin: HydroBASINS niveau 8 (`WWF/HydroSHEDS/v1/Basins/hybas_8`)

## Auteurs

Emad Bouyzillan, Anouar Ajame

## Licence

MIT
