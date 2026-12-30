"""Figure 1: study-area map, in Spanish and English.

IDIOMA=es|en python3 -I fig1_mapa.py  ->  figuras/<language>/Fig1_area_estudio.(png|pdf)

Two panels on the SAME coordinate reference system (EPSG:32719, UTM 19S), the same extent
and the same graphic scale, so a single north arrow and scale bar serve both. There is no
national locator panel: Elsevier's policy on jurisdictional claims requires the map to
show only the study area. The intake positions are not drawn because their published
coordinates are not available.
"""
import os
import numpy as np, pandas as pd, rasterio, geopandas as gpd
import matplotlib
import os as _os
_here = _os.path.dirname(_os.path.abspath(__file__)) if "__file__" in globals() else _os.getcwd()
_os.chdir(_here)                      # run from anywhere: paths below are relative to this file
def _p(f):                            # a file of the repository's results/ folder, if not here
    return f if _os.path.exists(f) else _os.path.join("..", "results", f)
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from shapely.ops import transform as _shp_tr

IDIOMA = os.environ.get("IDIOMA", "es").lower()
D = os.path.join("figuras", IDIOMA)
os.makedirs(D, exist_ok=True)

T = {
    "es": dict(elev="Elevación (m s. n. m.)", gl="Glaciares (inventario público)",
               cuenca="Cuenca del río Olivares", est="Estación fluviométrica",
               km="km", norte="N", red="Red hidrográfica",
               loc="Red hidrográfica y glaciares",
               hip="Hipsometría y estación fluviométrica",
               hielo="Hielo del modelo"),
    "en": dict(elev="Elevation (m a.s.l.)", gl="Glaciers (public inventory)",
               cuenca="Olivares River basin", est="Streamgauge",
               km="km", norte="N", red="Drainage network",
               loc="Drainage network and glaciers",
               hip="Hypsometry and streamgauge",
               hielo="Model ice cover"),
}[IDIOMA]

CRS = "EPSG:32719"
U = "../"                     # repository root (cwd set above)
Q = U + "input_data/"


def a_km(g):
    """Reproyecta a UTM 19S y pasa las coordenadas a kilometros."""
    g = g.to_crs(CRS).copy()
    g["geometry"] = g.geometry.apply(
        lambda s: _shp_tr(lambda x, y, z=None: (x / 1000, y / 1000), s))
    return g


# ---- band raster -> mean elevation of each band (100 m step) -------------------------
with rasterio.open(U + "model_setup/basin_05706001.tif") as b:
    bandas = b.read(1).astype(float)
    bandas[bandas == b.nodata] = np.nan
    tr, crs_r = b.transform, b.crs
    ext_r = (b.bounds.left / 1000, b.bounds.right / 1000,
             b.bounds.bottom / 1000, b.bounds.top / 1000)
assert rasterio.crs.CRS.from_string(CRS) == crs_r, "el raster de bandas no esta en UTM 19S"

bas = pd.read_csv("basin_05706001_sin_rocosos.csv")
z = np.full_like(bandas, np.nan)
for k, v in zip(bas.elev_band.astype(int), bas.mean_elev.astype(float)):
    z[bandas == k] = v

# ---- vectors from the QGIS project ---------------------------------------------------
cuenca = a_km(gpd.read_file(Q + "study_area/cuenca_reproyect.shp"))
red = a_km(gpd.read_file(Q + "study_area/red_hidrica_cuenca.shp"))
gl_inv = a_km(gpd.read_file(Q + "study_area/glaciares_cuenca.shp"))
gl = a_km(gpd.read_file("geod/gl_hielo.shp"))   # ice layer used by the model

# The national locator panel was removed: Elsevier's policy on jurisdictional claims
# requires the map to show only the study area and forbids a location map of larger
# extent than the study area itself.

# ---- common extent: basin plus 4 % margin --------------------------------------------
x0, y0, x1, y1 = cuenca.total_bounds
mx, my = 0.10 * (x1 - x0), 0.03 * (y1 - y0)
EXT = (x0 - mx, x1 + mx, y0 - my, y1 + my)
DX, DY = EXT[1] - EXT[0], EXT[3] - EXT[2]

# The basin is elongated: a square window would waste most of the width. The figure is
# sized to the real shape of the window, keeping the aspect equal in both panels, which
# is what guarantees the same scale.
PH = 7.0                                   # usable height of each panel, in inches
PW = PH * DX / DY

# Two columns, one per panel. Legends go at the foot, outside the maps, so as not to
# cover the basin.
fig = plt.figure(figsize=(2 * PW + 2.9, PH + 1.5))
gs = fig.add_gridspec(2, 2, width_ratios=[PW, PW], height_ratios=[1, 0.07],
                      wspace=0.16, hspace=0.14)
axa = fig.add_subplot(gs[0, 0])
axb = fig.add_subplot(gs[0, 1])
axleg = fig.add_subplot(gs[1, :]); axleg.axis("off")

# ---- panel (a): drainage network and glaciers ----------------------------------------
cuenca.plot(ax=axa, facecolor="#f3f0e7", edgecolor="#222222", linewidth=1.4, zorder=1)
red.plot(ax=axa, color="#2f7fb5", linewidth=0.9, zorder=2)
gl_inv.plot(ax=axa, facecolor="#9ad7f0", edgecolor="#1f6f94", linewidth=0.3,
            alpha=0.95, zorder=3)

# named glaciers: label the largest ones
gn = gl_inv[gl_inv["NOMBRE"].notna() & (gl_inv["NOMBRE"] != "S/N")].copy()
gn["a"] = gn.geometry.area
# greedy labelling: walk from largest to smallest and drop any glacier whose label would
# fall within SEP km of one already placed, so they do not overlap
SEP, puestas = 0.055 * DY, []
for _, f in gn.sort_values("a", ascending=False).iterrows():
    if len(puestas) >= 6:
        break
    p = f.geometry.representative_point()
    if any((p.x - q[0]) ** 2 + (p.y - q[1]) ** 2 < SEP ** 2 for q in puestas):
        continue
    puestas.append((p.x, p.y))
    axa.annotate(str(f["NOMBRE"]).title(), xy=(p.x, p.y), fontsize=6.5,
                 ha="center", va="center", zorder=6,
                 path_effects=None, color="#0d3f57",
                 bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.72))


# ---- panel (b): hypsometry and streamgauge -------------------------------------------
im = axb.imshow(z, extent=ext_r, cmap="terrain", origin="upper", interpolation="nearest")
# The colour bar goes in an inset axis, not via fig.colorbar(ax=axb): the latter takes
# width from panel (b) and its scale stops matching panel (a).
cax = axb.inset_axes([1.035, 0.0, 0.030, 1.0])
cb = fig.colorbar(im, cax=cax)
cb.set_label(T["elev"], fontsize=9); cb.ax.tick_params(labelsize=8)
cuenca.boundary.plot(ax=axb, color="#222222", linewidth=1.4, zorder=4)
gl.plot(ax=axb, facecolor="#9ad7f0", edgecolor="#1f6f94", linewidth=0.35,
        alpha=0.95, zorder=3)

# streamgauge: basin outlet = lowest pixel with data
ys, xs = np.where(~np.isnan(z))
i = np.argmin(z[ys, xs])
ex = ext_r[0] + (xs[i] + 0.5) * (ext_r[1] - ext_r[0]) / z.shape[1]
ey = ext_r[3] - (ys[i] + 0.5) * (ext_r[3] - ext_r[2]) / z.shape[0]
axb.plot(ex, ey, marker="v", ms=9, mfc="#d1352b", mec="black", mew=0.7, zorder=5)

# single legend at the foot, outside the maps
axleg.legend(handles=[
    Line2D([], [], color="#222222", lw=1.4, label=T["cuenca"]),
    Line2D([], [], color="#2f7fb5", lw=1.1, label=T["red"]),
    Patch(facecolor="#9ad7f0", edgecolor="#1f6f94", label=T["gl"]),
    Line2D([], [], marker="v", color="none", mfc="#d1352b", mec="black", ms=9,
           label=T["est"]),
], loc="center", ncol=4, fontsize=8.5, frameon=False)

# ---- identical axes in both panels ---------------------------------------------------
for k, ax in (("a", axa), ("b", axb)):
    ax.set_xlim(EXT[0], EXT[1]); ax.set_ylim(EXT[2], EXT[3])
    ax.set_aspect("equal")
    ax.set_xlabel("UTM 19S E (%s)" % T["km"], fontsize=9)
    ax.tick_params(labelsize=8)
    ax.set_title("(%s) %s" % (k, T["loc"] if k == "a" else T["hip"]),
                 fontsize=10, fontweight="bold", loc="left")
axa.set_ylabel("UTM 19S N (%s)" % T["km"], fontsize=9)
axb.set_ylabel("")                          # geopandas labels the axes on its own
axb.tick_params(labelleft=False)

# ---- north arrow and scale bar: drawn once, valid for both panels --------------------
sx = EXT[0] + 0.06 * (EXT[1] - EXT[0]); sy = EXT[2] + 0.05 * (EXT[3] - EXT[2])
axa.plot([sx, sx + 10], [sy, sy], color="black", lw=2.8, solid_capstyle="butt", zorder=7)
axa.text(sx + 5, sy + 0.012 * (EXT[3] - EXT[2]), "10 %s" % T["km"],
         ha="center", fontsize=8, zorder=7)
nx = EXT[1] - 0.085 * (EXT[1] - EXT[0])     # on the right: the legend takes the left
axa.annotate(T["norte"], xy=(nx, EXT[3] - 0.025 * (EXT[3] - EXT[2])),
             xytext=(nx, EXT[3] - 0.075 * (EXT[3] - EXT[2])),
             ha="center", fontsize=10, fontweight="bold", zorder=7,
             arrowprops=dict(arrowstyle="-|>", color="black", lw=1.2))

fig.subplots_adjust(left=0.035, right=0.955, top=0.94, bottom=0.045)
for e in ("png", "pdf"):
    fig.savefig(os.path.join(D, "Fig1_area_estudio." + e), dpi=600, bbox_inches="tight")

# ---- explicit check that the scale is identical --------------------------------------
ba, bb = axa.get_window_extent(fig.canvas.get_renderer()), axb.get_window_extent(fig.canvas.get_renderer())
ea = (EXT[1] - EXT[0]) / ba.width
eb = (EXT[1] - EXT[0]) / bb.width
print("  %s/Fig1_area_estudio.png + .pdf" % D)
print("  CRS of both panels: %s | common extent: %.1f x %.1f km" %
      (CRS, EXT[1] - EXT[0], EXT[3] - EXT[2]))
print("  scale (a): %.4f km/pt | scale (b): %.4f km/pt | difference: %.2f %%" %
      (ea, eb, 100 * abs(ea - eb) / ea))
# geometries are already in km, so .area is in km2 directly
print("  cuenca: %.1f km2 | hielo modelo: %.1f km2 | hielo inventario: %.1f km2" %
      (cuenca.area.sum(), gl.area.sum(), gl_inv.area.sum()))
assert ea == 0 or 100 * abs(ea - eb) / ea < 0.5, "los paneles no quedaron a la misma escala"
