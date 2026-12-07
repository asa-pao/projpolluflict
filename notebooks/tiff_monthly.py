import os
import re
import sys
import glob
import datetime as dt

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.dates as mdates

# --------------------------------------------------------------------
# settings
START = dt.date(2021, 1, 1)
OUTDIR = "figures"
BOUNDARY = None
ZERO_IS_NODATA = True

# one hue to rule them all
CMAP = "Blues"
LINE = "#257de0"
#conv
PRODUCTS = {
    "NO2":  dict(label="Tropospheric NO₂ column", factor=1e6, units="µmol/m²"),
    "CO":   dict(label="CO total column",              factor=1e3, units="mmol/m²"),
    "SO2":  dict(label="SO₂ total column",         factor=1e6, units="µmol/m²"),
    "PM25": dict(label="Surface PM2.5 (CAMS model)",   factor=1e9, units="µg/m³"),
}


# --------------------------------------------------------------------------
# reading
def find_files(folder):
    found = {}
    for path in sorted(glob.glob(os.path.join(folder, "*.tif*"))):
        stem = os.path.basename(path).split("_")[0].upper()
        if stem in PRODUCTS:
            found.setdefault(stem, []).append(path)
    return found


def month_list(n, start=START):
    out, y, m = [], start.year, start.month
    for _ in range(n):
        out.append(dt.date(y, m, 1))
        m += 1
        if m > 12:
            y, m = y + 1, 1
    return out


def months_from_names(names, n):
    parsed = []
    for nm in names:
        hit = re.search(r"(\d{4})_(\d{2})", nm or "")
        if not hit:
            return month_list(n)
        parsed.append(dt.date(int(hit.group(1)), int(hit.group(2)), 1))
    return parsed


def read_stack(paths):
    import rasterio
    from rasterio.merge import merge

    srcs = [rasterio.open(p) for p in paths]
    try:
        if len(srcs) == 1:
            src = srcs[0]
            data = src.read(masked=True)
            transform = src.transform
        else:
            arr, transform = merge(srcs)
            data = np.ma.masked_equal(arr, srcs[0].nodata) if srcs[0].nodata is not None \
                else np.ma.masked_array(arr)
        names = list(srcs[0].descriptions)
        crs = srcs[0].crs
    finally:
        for s in srcs:
            s.close()

    if crs is not None and crs.to_epsg() != 4326:
        print(f"  warning: CRS is {crs}, expected EPSG:4326... fix this!!!!!")

    stack = data.astype("float32").filled(np.nan)
    if ZERO_IS_NODATA:
        stack[stack == 0] = np.nan
    stack = np.moveaxis(stack, 0, -1)
    h, w = stack.shape[:2]
    xmin, ymax = transform.c, transform.f
    xmax, ymin = xmin + transform.a * w, ymax + transform.e * h
    lats = ymax + transform.e * (np.arange(h) + 0.5)
    months = months_from_names(names, stack.shape[2])
    return stack, (xmin, xmax, ymin, ymax), lats, months

def boundary_rings(path):
    if not path:
        return []
    import geopandas as gpd
    gdf = gpd.read_file(path).to_crs(4326)
    rings = []
    for geom in gdf.geometry:
        polys = getattr(geom, "geoms", [geom])
        rings += [np.asarray(p.exterior.coords) for p in polys]
    return rings


# -----------------------------------------------------------------------------
# stats
def regional_series(stack, lats):
    """cos(lat)-weighted mean and unweighted 25/75th pct for each month."""
    w = np.repeat(np.cos(np.deg2rad(lats))[:, None], stack.shape[1], axis=1)
    mean, q25, q75, npx = [], [], [], []
    for k in range(stack.shape[2]):
        band = stack[:, :, k]
        ok = np.isfinite(band)
        npx.append(int(ok.sum()))
        if not ok.any():
            mean.append(np.nan); q25.append(np.nan); q75.append(np.nan)
            continue
        mean.append(np.average(band[ok], weights=w[ok]))
        q25.append(np.percentile(band[ok], 25))
        q75.append(np.percentile(band[ok], 75))
    return np.array(mean), np.array(q25), np.array(q75), np.array(npx)


# ------------------------------------------------------------------------
# plotting
def _style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#9c9c9c")
    ax.tick_params(colors="#666666", labelsize=9)
    ax.grid(axis="y", color="#e6e6e6", linewidth=0.8)
    ax.set_axisbelow(True)

def plot_timeseries(name, p, months, mean, q25, q75, outdir):
    x = [dt.datetime(d.year, d.month, 15) for d in months]
    fig, ax = plt.subplots(figsize=(10, 3.8))
    ax.fill_between(x, q25, q75, color=LINE, alpha=0.18, linewidth=0)
    ax.plot(x, mean, color=LINE, linewidth=2, marker="o", markersize=4)
    ax.set_ylabel(p["units"], color="#666666")
    ax.set_title(f"{p['label']} — monthly mean over AOI",
                 loc="left", fontsize=12, color="#191919", pad=20)
    ax.text(0, 1.02, "line: area-weighted mean   band: 25–75th percentile of pixels",
            transform=ax.transAxes, fontsize=8.5, color="#666666", va="bottom")
    _style(ax)
    ax.xaxis.set_major_locator(mdates.MonthLocator(bymonth=[1, 4, 7, 10]))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%b\n%Y"))
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, f"{name}_timeseries.png"), dpi=200)
    plt.close(fig)

def plot_maps(name, p, months, stack, extent, rings, outdir):
    finite = stack[np.isfinite(stack)]
    vmin, vmax = np.percentile(finite, [2, 98]) if finite.size else (0, 1)
    years = sorted({d.year for d in months})
    xmin, xmax, ymin, ymax = extent
    coslat = np.cos(np.deg2rad((ymin + ymax) / 2))
    aspect = (ymax - ymin) / (xmax - xmin) / coslat
    cell = 1.35
    fig, axes = plt.subplots(len(years), 12,figsize=(12 * cell, len(years) * cell * aspect + 1.1),squeeze=False)
    cmap = plt.get_cmap(CMAP).copy()
    cmap.set_bad("white")

    for ax in axes.flat:
        ax.set_axis_off()
    im = None
    for k, d in enumerate(months):
        ax = axes[years.index(d.year), d.month - 1]
        ax.set_axis_on()
        im = ax.imshow(stack[:, :, k], extent=extent, origin="upper",
                       cmap=cmap, vmin=vmin, vmax=vmax, interpolation="nearest")
        for r in rings:
            ax.plot(r[:, 0], r[:, 1], color="#444444", linewidth=0.5)
        ax.set_xlim(xmin, xmax); ax.set_ylim(ymin, ymax)
        ax.set_aspect(1 / coslat)
        ax.set_xticks([]); ax.set_yticks([])
        for s in ax.spines.values():
            s.set_visible(False)
        if d.year == years[0]:
            ax.set_title(f"{d:%b}", fontsize=9, color="#666666")
        if d.month == 1:
            ax.set_ylabel(str(d.year), fontsize=10, color="#191919")

    fig.suptitle(f"{p['label']} — monthly mean", x=0.01, ha="left",
                 fontsize=12, color="#191919")
    fig.subplots_adjust(left=0.03, right=0.9, top=0.9, bottom=0.03,
                        wspace=0.04, hspace=0.06)
    cax = fig.add_axes([0.92, 0.12, 0.012, 0.7])
    cb = fig.colorbar(im, cax=cax, extend="both")
    cb.set_label(p["units"], color="#666666")
    cb.ax.tick_params(labelsize=8, colors="#666666")
    cb.outline.set_visible(False)
    fig.savefig(os.path.join(outdir, f"{name}_maps.png"), dpi=200)
    plt.close(fig)


def write_csv(name, months, mean, q25, q75, npx, outdir):
    with open(os.path.join(outdir, f"{name}_monthly.csv"), "w") as fh:
        fh.write("month,mean,p25,p75,valid_pixels\n")
        for i, d in enumerate(months):
            fh.write(f"{d:%Y-%m},{mean[i]:.6g},{q25[i]:.6g},{q75[i]:.6g},{npx[i]}\n")


# ------------------------------------------------------------
# main
def main(folder):
    os.makedirs(OUTDIR, exist_ok=True)
    files = find_files(folder)
    if not files:
        sys.exit(f"No files starting with {list(PRODUCTS)} found in {folder}")
    rings = boundary_rings(BOUNDARY)
    for name, paths in files.items():
        p = PRODUCTS[name]
        stack, extent, lats, months = read_stack(paths)
        stack *= p["factor"]
        print(f"{name}: {len(paths)} file(s), {stack.shape[1]} x {stack.shape[0]} px, "f"{stack.shape[2]} bands, {months[0]:%Y-%m} to {months[-1]:%Y-%m}")
        mean, q25, q75, npx = regional_series(stack, lats)
        plot_timeseries(name, p, months, mean, q25, q75, OUTDIR)
        plot_maps(name, p, months, stack, extent, rings, OUTDIR)
        write_csv(name, months, mean, q25, q75, npx, OUTDIR)
    print(f"done -> {os.path.abspath(OUTDIR)}")

if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else ".")
