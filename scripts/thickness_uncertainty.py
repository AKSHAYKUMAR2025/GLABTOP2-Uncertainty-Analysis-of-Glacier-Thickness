"""
Script 2 - Glacier-wise uncertainty of GlabTop2 ice thickness.

Input : one table per year exported from ArcGIS (Zonal Statistics as Table joined to
        the glacier outlines), with columns GLACID, Glaciers_N, Area, MIN, MAX, MEAN, SUM
        and, if present, COUNT (number of thickness pixels).
Method: u(sin a)/sin a = RMSE/100 (Ramsankaran et al., 2018), with RMSE of the DEM used
        for that year from script 1, and
        u(h)/h = sqrt((u(tau)/tau)^2 + (u(f)/f)^2 + (u(rho)/rho)^2 + (u(sin a)/sin a)^2).
        The absolute uncertainty of each thickness value = value x u(h)/h.
Output: thickness_uncertainty.xlsx (parameters, per-glacier tables, summary, change test).
"""

import os
import math

import numpy as np
import pandas as pd

# =========================== settings ===========================
FOLDER = r"D:\stok_glacier"
YEARS = {
    # label: (thickness table, DEM name, DEM RMSE in m from script 1)
    "2000": (os.path.join(FOLDER, "stock_2000.csv"), "NASADEM", 6.954),
    "2013": (os.path.join(FOLDER, "stock_2013.csv"), "Copernicus GLO-30", 3.651),
}
PIXEL_AREA_M2 = 10 * 10            # thickness raster cell size (10 m)
OUT_XLSX = os.path.join(FOLDER, "thickness_uncertainty.xlsx")

# relative parameter uncertainties (fractions) and their sources
PARAMS = [
    ("Basal shear stress", "tau", "from dH parameterisation", 0.05,
     "Driedger and Kennard (1986); Haeberli and Hoelzle (1995)"),
    ("Shape factor", "f", "0.8 (range 0.70-0.90)", 0.125, "Frey et al. (2014); Paterson (1994)"),
    ("Ice density", "rho", "900 kg m-3", 0.10, "Gantayat et al. (2014)"),
]


def relative_uncertainty(rmse):
    """u(h)/h for a DEM with the given RMSE (m)."""
    u_sin = rmse / 100.0
    return math.sqrt(sum(p[3] ** 2 for p in PARAMS) + u_sin ** 2), u_sin


def read_table(path):
    d = pd.read_csv(path) if path.lower().endswith(".csv") else pd.read_excel(path)
    d.columns = [c.strip() for c in d.columns]
    need = {"GLACID", "Area", "MIN", "MAX", "MEAN", "SUM"}
    missing = need - set(d.columns)
    if missing:
        raise SystemExit(f"{os.path.basename(path)} is missing columns: {sorted(missing)}")
    if "Glaciers_N" not in d.columns:
        d["Glaciers_N"] = ""
    d["Glaciers_N"] = d["Glaciers_N"].fillna("").astype(str).str.strip().replace("", "-")
    if "COUNT" in d.columns:
        d["pixels"] = d["COUNT"].astype(float)
    else:
        d["pixels"] = d["Area"] * 1e6 / PIXEL_AREA_M2      # Area in km2
    return d.sort_values("GLACID").reset_index(drop=True)


def main():
    param_rows, glacier_tabs, summary = [], {}, {}
    for year, (path, dem, rmse) in YEARS.items():
        if not os.path.exists(path):
            raise SystemExit(f"Thickness table not found: {path}")
        d = read_table(path)
        u, u_sin = relative_uncertainty(rmse)

        for name, sym, val, rel, src in PARAMS:
            param_rows.append(dict(Year=year, Parameter=name, Symbol=sym, Value=val,
                                   Relative_uncertainty_pct=100 * rel, Squared=rel ** 2, Source=src))
        param_rows.append(dict(Year=year, Parameter="Surface slope", Symbol="sin a",
                               Value=f"{dem}, RMSE {rmse:.2f} m", Relative_uncertainty_pct=100 * u_sin,
                               Squared=u_sin ** 2, Source="ICESat-2 ATL06 (script 1)"))
        param_rows.append(dict(Year=year, Parameter="Total", Symbol="u(h)/h", Value="",
                               Relative_uncertainty_pct=100 * u, Squared=u ** 2, Source="this study"))

        t = pd.DataFrame({
            "GLACID": d["GLACID"], "Glacier": d["Glaciers_N"], "Area_km2": d["Area"].round(3),
            "Mean_m": d["MEAN"], "Mean_unc_m": u * d["MEAN"],
            "Max_m": d["MAX"], "Max_unc_m": u * d["MAX"],
            "Min_m": d["MIN"], "Min_unc_m": u * d["MIN"],
        })
        t["Mean (m)"] = [f"{a:.2f} ± {b:.2f}" for a, b in zip(t["Mean_m"], t["Mean_unc_m"])]
        t["Maximum (m)"] = [f"{a:.2f} ± {b:.2f}" for a, b in zip(t["Max_m"], t["Max_unc_m"])]
        t["Minimum (m)"] = [f"{a:.2f} ± {b:.2f}" for a, b in zip(t["Min_m"], t["Min_unc_m"])]
        glacier_tabs[year] = t

        mean_all = d["SUM"].sum() / d["pixels"].sum()          # area-weighted mean thickness
        imax = d["MAX"].idxmax()
        summary[year] = {
            "DEM": dem, "DEM RMSE (m)": rmse, "Vertical accuracy 95% (m)": 1.96 * rmse,
            "u(sin a)/sin a (%)": 100 * u_sin, "u(h)/h (%)": 100 * u,
            "Glaciers": len(d), "Total area (km2)": d["Area"].sum(),
            "Mean thickness, all glaciers (m)": mean_all, "Mean uncertainty (m)": u * mean_all,
            "Maximum thickness (m)": d["MAX"].max(), "Maximum uncertainty (m)": u * d["MAX"].max(),
            "Glacier with maximum": int(d.loc[imax, "GLACID"]),
            "Minimum thickness (m)": d["MIN"].min(), "Minimum uncertainty (m)": u * d["MIN"].min(),
        }
        print(f"{year} ({dem}): RMSE {rmse:.2f} m -> u(sin a)/sin a {100 * u_sin:.1f}% -> "
              f"u(h)/h {100 * u:.1f}%; mean thickness {mean_all:.2f} ± {u * mean_all:.2f} m")

    summ = pd.DataFrame(summary)

    # change between the first two years, glacier by glacier
    change = None
    y = list(YEARS)
    if len(y) >= 2:
        a, b = glacier_tabs[y[0]], glacier_tabs[y[1]]
        m = a.merge(b, on="GLACID", suffixes=(f"_{y[0]}", f"_{y[1]}"))
        dmean = m[f"Mean_m_{y[1]}"] - m[f"Mean_m_{y[0]}"]
        umean = np.sqrt(m[f"Mean_unc_m_{y[0]}"] ** 2 + m[f"Mean_unc_m_{y[1]}"] ** 2)
        change = pd.DataFrame({"GLACID": m["GLACID"], "Glacier": m[f"Glacier_{y[0]}"],
                               f"Mean change {y[0]}-{y[1]} (m)": dmean.round(2),
                               "Combined uncertainty (m)": umean.round(2),
                               "Significant (|change| > uncertainty)": np.where(dmean.abs() > umean, "yes", "no")})
        n_sig = int((dmean.abs() > umean).sum())
        print(f"Mean thickness change {y[0]}-{y[1]} significant for {n_sig} of {len(m)} glaciers")

    with pd.ExcelWriter(OUT_XLSX) as xw:
        summ.round(3).to_excel(xw, sheet_name="Summary")
        pd.DataFrame(param_rows).round(6).to_excel(xw, sheet_name="Parameters", index=False)
        for year, t in glacier_tabs.items():
            cols = ["GLACID", "Glacier", "Area_km2", "Mean (m)", "Maximum (m)", "Minimum (m)",
                    "Mean_m", "Mean_unc_m", "Max_m", "Max_unc_m", "Min_m", "Min_unc_m"]
            t[cols].round(3).to_excel(xw, sheet_name=f"Glaciers {year}", index=False)
        if change is not None:
            change.to_excel(xw, sheet_name="Change test", index=False)
    pd.set_option("display.width", 200)
    print("\n=== Summary ===")
    print(summ.round(2).to_string())
    print(f"\nAll tables: {OUT_XLSX}")


if __name__ == "__main__":
    main()
