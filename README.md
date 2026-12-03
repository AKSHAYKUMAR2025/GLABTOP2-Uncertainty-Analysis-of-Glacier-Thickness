# GlabTop2 Uncertainty Analysis of Glacier Thickness

Python workflow to quantify the uncertainty of glacier ice thickness modelled with **GlabTop2**, using the vertical accuracy of the input DEM measured against **ICESat-2 ATL06** laser altimetry.

The DEM's RMSE against ICESat-2 sets the uncertainty in surface slope (sin α). That is combined with the uncertainties of basal shear stress, shape factor and ice density to give the relative uncertainty of ice thickness. The result is applied to every glacier's mean, maximum and minimum thickness.

Applied to Stok glaciers (Ladakh) and Nundkol (Kashmir), Indian Himalaya.

## Workflow

| Script | What it does | Main output |
|---|---|---|
| `scripts/dem_accuracy.py` | Downloads ICESat-2 ATL06, selects stable snow-free reference points, harmonises vertical datums, co-registers each DEM, removes outliers, computes accuracy metrics and the ice-thickness uncertainty | `vertical_accuracy.xlsx`, `atl06_points_dH.csv`, figures |
| `scripts/thickness_uncertainty.py` | Applies each year's uncertainty to glacier-wise GlabTop2 thickness tables and tests whether thickness change between two years is significant | `thickness_uncertainty.xlsx` |

### Steps

1. **Download ICESat-2 ATL06** for the study box with `earthaccess` (NASA Earthdata login). The download resumes after interruptions, re-fetches incomplete files and is skipped when all files are present.
2. **Select reference points:** `atl06_quality_summary = 0`, `h_li_sigma` < 1 m, snow-free months (July–October), and stable terrain only. Glacier outlines, ESA WorldCover 2021 snow/ice (class 70) and water (class 80), plus a 30 m buffer, are removed.
3. **Harmonise vertical datums** to EGM2008: `H = h − N_EGM2008`. EGM96 DEMs (e.g. NASADEM) are converted with `H_EGM2008 = H_EGM96 + N_EGM96 − N_EGM2008`.
4. **Elevation differences:** `ΔH = H_DEM − H_ICESat-2`, with the DEM sampled bilinearly.
5. **Horizontal co-registration** after Nuth and Kääb (2011): `(ΔH − median) / tan(slope) = a·cos(b − aspect) + c`, iterated until the extra shift is below 0.5 m. Only the horizontal shift is removed; the vertical bias is kept.
6. **Outlier removal:** `|ΔH − median(ΔH)| ≤ 3 × NMAD` (Höhle and Höhle, 2009).
7. **Accuracy metrics:** ME, SD, RMSE, MAE, MAD, NMAD, LE95 and the 95th percentile of |ΔH|, overall and by slope and aspect class (Okolie et al., 2024).
8. **Vertical accuracy at 95% confidence:** `1.96 × RMSE` (FGDC, 1998; ASPRS, 2015).
9. **Slope uncertainty:** `u(sin α)/sin α = RMSE / 100` (Ramsankaran et al., 2018).
10. **Error propagation:**

    ```
    u(h)/h = sqrt( (u(τ)/τ)² + (u(f)/f)² + (u(ρ)/ρ)² + (u(sin α)/sin α)² )
    ```

    | Parameter | Value | Relative uncertainty | Source |
    |---|---|---|---|
    | Basal shear stress τ | from ΔH parameterisation | 5.0% | Driedger and Kennard (1986); Haeberli and Hoelzle (1995) |
    | Shape factor f | 0.8 (range 0.70–0.90) | 12.5% | Frey et al. (2014); Paterson (1994) |
    | Ice density ρ | 900 kg m⁻³ | 10.0% | Gantayat et al. (2014) |
    | Surface slope sin α | from DEM | RMSE/100 | ICESat-2 ATL06 (this workflow) |

11. **Per-glacier uncertainty:** absolute uncertainty = thickness × u(h)/h. A change between two years counts as significant only when it exceeds `sqrt(u₁² + u₂²)`.

## Installation

Python 3.11–3.13. Install into a clean environment, not the ArcGIS Pro Python environment, because rasterio's GDAL can conflict with `arcpy`.

```bash
pip install -r requirements.txt
```

A free NASA Earthdata account is needed for ICESat-2: https://urs.earthdata.nasa.gov

## Usage

1. Edit the settings block at the top of `scripts/dem_accuracy.py`:
   - `DEM_DIR` and `WORK_DIR`
   - the DEM files and their vertical datums (`EGM2008` or `EGM96`)
   - `BBOX` (west, south, east, north in degrees)
   - `GLACIER_MASK` (glacier outline shapefile)
2. Run it:

   ```bash
   python scripts/dem_accuracy.py
   ```

   The first run asks for your Earthdata login and downloads ATL06, which can take several GB and hours. Later runs reuse the files.
3. Copy each DEM's RMSE into `YEARS` in `scripts/thickness_uncertainty.py`, and point it to your thickness tables.
4. Run it:

   ```bash
   python scripts/thickness_uncertainty.py
   ```

### Thickness table format

One CSV or Excel file per year, exported from ArcGIS ("Zonal Statistics as Table" on the GlabTop2 thickness raster, joined to the glacier outlines). It needs these columns:

- `GLACID` (glacier ID)
- `Area` (km²)
- `MIN`, `MAX`, `MEAN` (thickness, m)
- `SUM` (sum of pixel thicknesses)
- optionally `Glaciers_N` (glacier name) and `COUNT` (pixel count)

See `examples/example_thickness_table.csv`.

## Example results: Stok glaciers, Ladakh

Based on 180,306 ICESat-2 points on stable, snow-free terrain (2018–2026).

| | NASADEM (2000) | Copernicus GLO-30 (2013) |
|---|---|---|
| Co-registration shift | 3.65 m | 2.07 m |
| Mean error | −1.09 m | −0.13 m |
| RMSE | 6.95 m | 3.65 m |
| Vertical accuracy, 95% | ±13.63 m | ±7.16 m |
| Ice-thickness uncertainty u(h)/h | ±18.2% | ±17.2% |
| Mean thickness, 33 glaciers | 27.69 ± 5.03 m | 28.37 ± 4.87 m |

No glacier's mean thickness change between 2000 and 2013 exceeds its combined uncertainty.

## Limitations

- ICESat-2 is not contemporaneous with older DEMs, so some real surface change remains in ΔH.
- WorldCover does not map debris-covered ice; provide glacier outlines to exclude it.
- Points along an ICESat-2 track are spatially correlated, so the effective sample size is smaller than N.
- `RMSE/100` for sin α is an empirical rule. Analytical propagation over the 50 m GlabTop2 interval (`√2 × RMSE / 50`) is reported as an upper bound.
- Parameter errors are treated as independent.

## References

- ASPRS (2015). ASPRS positional accuracy standards for digital geospatial data. *Photogrammetric Engineering & Remote Sensing*, 81(3), A1–A26. https://doi.org/10.14358/PERS.81.3.A1-A26
- Driedger, C. L., & Kennard, P. M. (1986). Ice volumes on Cascade volcanoes. *USGS Professional Paper* 1365.
- FGDC (1998). *Geospatial Positioning Accuracy Standards, Part 3: National Standard for Spatial Data Accuracy* (FGDC-STD-007.3-1998).
- Frey, H., et al. (2014). Estimating the volume of glaciers in the Himalayan–Karakoram region using different methods. *The Cryosphere*, 8, 2313–2333. https://doi.org/10.5194/tc-8-2313-2014
- Gantayat, P., Kulkarni, A. V., & Srinivasan, J. (2014). Estimation of ice thickness using surface velocities and slope: case study at Gangotri Glacier, India. *Journal of Glaciology*, 60(220), 277–282. https://doi.org/10.3189/2014JoG13J078
- Haeberli, W., & Hoelzle, M. (1995). Application of inventory data for estimating characteristics of and regional climate-change effects on mountain glaciers. *Annals of Glaciology*, 21, 206–212.
- Höhle, J., & Höhle, M. (2009). Accuracy assessment of digital elevation models by means of robust statistical methods. *ISPRS Journal of Photogrammetry and Remote Sensing*, 64(4), 398–406. https://doi.org/10.1016/j.isprsjprs.2009.02.003
- Linsbauer, A., Paul, F., & Haeberli, W. (2012). Modeling glacier thickness distribution and bed topography over entire mountain ranges with GlabTop. *Journal of Geophysical Research: Earth Surface*, 117, F03007. https://doi.org/10.1029/2011JF002313
- Nuth, C., & Kääb, A. (2011). Co-registration and bias corrections of satellite elevation data sets for quantifying glacier thickness change. *The Cryosphere*, 5, 271–290. https://doi.org/10.5194/tc-5-271-2011
- Okolie, C. J., et al. (2024). Assessment of the global Copernicus, NASADEM, ASTER and AW3D digital elevation models in Central and Southern Africa. *Geo-spatial Information Science*, 27(4), 1362–1390. https://doi.org/10.1080/10095020.2023.2296010
- Paterson, W. S. B. (1994). *The Physics of Glaciers* (3rd ed.). Pergamon.
- Ramsankaran, R., Pandit, A., & Azam, M. F. (2018). Spatially distributed ice-thickness modelling for Chhota Shigri Glacier in western Himalayas, India. *International Journal of Remote Sensing*, 39(10), 3320–3343. https://doi.org/10.1080/01431161.2018.1441563
- Smith, B., et al. ATLAS/ICESat-2 L3A Land Ice Height (ATL06), Version 007. NASA NSIDC DAAC.
- Zanaga, D., et al. (2022). ESA WorldCover 10 m 2021 v200. https://doi.org/10.5281/zenodo.7254221

## Author

Pragati Singh
