# -*- coding: utf-8 -*-
"""
Étape 4 : cartes et graphiques, à partir des sorties de l'étape 3.
Sorties : figures/*.png
"""

import os
import urllib.request
import zipfile

import geopandas as gpd
import matplotlib

matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.patheffects as pe
import matplotlib.ticker as mticker
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import BoundaryNorm, LightSource, ListedColormap, TwoSlopeNorm
from matplotlib.lines import Line2D

from commun import BRUTES, COUCHES, FIGURES, GADM1, PIXEL, RASTERS, REFERENCE, RESULTATS, SORTIES, lire_tif

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
    "font.size": 9.5,
    "axes.titlesize": 13,
    "axes.titleweight": "bold",
    "axes.labelcolor": "#333333",
    "xtick.color": "#333333",
    "ytick.color": "#333333",
    "axes.edgecolor": "#888888",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "legend.frameon": False,
    "savefig.dpi": 200,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.15,
})

ROUGE = "#b2182b"
ORANGE = "#e08214"
GRIS = "#8c8c8c"
TEXTE = "#333333"
# fond de carte : terres voisines gris clair, mer blanche, comme les cartes de presse
TERRE = "#ecebe7"
MER_TEXTE = "#7a93a8"
NATURAL_EARTH = "https://naciscdn.org/naturalearth/10m/cultural/ne_10m_admin_0_countries.zip"
SOURCE = "Sources : Copernicus Sentinel-2 (Earth Engine), Copernicus DEM, GBIF, GADM 4.1, OpenStreetMap, Natural Earth. ETRS89 / UTM 30N."

# ---------------------------------------------------------------------------
# Données
# ---------------------------------------------------------------------------
ref, profil = lire_tif(REFERENCE)
dedans = np.isfinite(ref)
x0, y1 = profil["transform"].c, profil["transform"].f
etendue_raster = [x0, x0 + profil["width"] * PIXEL, y1 - profil["height"] * PIXEL, y1]


def raster(nom):
    arr, _ = lire_tif(os.path.join(RASTERS, f"{nom}.tif"))
    return np.where(dedans, arr, np.nan)


def couche(nom):
    return gpd.read_file(COUCHES, layer=nom)


zone = couche("zone")
provinces = couche("provinces")
obs = couche("observations")
chasse = couche("chasse")
g20 = couche("grille_20km_resultats")
g5 = couche("points_chauds_5km")
noyaux = couche("noyaux")
corridors = couche("corridors")
synthese = pd.read_csv(os.path.join(RESULTATS, "synthese.csv")).set_index("statistique")["valeur"]

# Cadre des cartes : le continent, sans l'île d'Alborán qui étirerait la carte vers le sud
parties = zone.explode(index_parts=False).reset_index(drop=True)
continent = parties.loc[[parties.area.idxmax()]]
trace_zone = parties[parties.area > 1e6]
# Limites de provinces sans les îlots (Alborán), qui faisaient un point isolé en bas des cartes
limites_provinces = provinces.explode(index_parts=False).reset_index(drop=True)
limites_provinces = limites_provinces[limites_provinces.area > 1e6].boundary
cx0, cy0, cx1, cy1 = continent.total_bounds
# Les pixels d'Alborán sortent aussi des rasters
y_pixels = y1 - (np.arange(profil["height"]) + 0.5) * PIXEL
dedans[y_pixels < cy0 - 5000, :] = False
marge = 12_000
cadre = (cx0 - marge, cx1 + marge, cy0 - marge, cy1 + marge)

# pays voisins (Natural Earth), pour que l'Andalousie ne flotte pas dans le vide
fichier_pays = os.path.join(BRUTES, "naturalearth", "ne_10m_admin_0_countries.shp")
if not os.path.exists(fichier_pays):
    os.makedirs(os.path.dirname(fichier_pays), exist_ok=True)
    archive = fichier_pays.replace(".shp", ".zip")
    urllib.request.urlretrieve(NATURAL_EARTH, archive)
    zipfile.ZipFile(archive).extractall(os.path.dirname(fichier_pays))
pays = gpd.read_file(fichier_pays, bbox=(-12, 33, 2, 41)).to_crs(zone.crs)

altitude = raster("altitude")
ombrage = LightSource(azdeg=315, altdeg=40).hillshade(np.nan_to_num(altitude, nan=0), vert_exag=3, dx=PIXEL, dy=PIXEL)
ombrage = np.where(dedans, ombrage, np.nan)

LIBELLES = {
    "P_moyen": "P, productivité cumulée",
    "M_moyen": "M, productivité minimale",
    "V_moyen": "V, variabilité saisonnière",
    "DHI_moyen": "DHI synthétique",
    "altitude": "Altitude",
    "pente": "Pente",
    "dist_routes": "Distance aux routes",
}
UNITES = {"P_moyen": "NDVI cumulé sur l'année", "M_moyen": "NDVI minimal", "V_moyen": "coefficient de variation", "DHI_moyen": "sans unité", "altitude": "m", "pente": "degrés", "dist_routes": "km"}


# ---------------------------------------------------------------------------
# Habillage commun des cartes
# ---------------------------------------------------------------------------
def nouvelle_carte(largeur=10):
    hauteur = largeur * (cadre[3] - cadre[2]) / (cadre[1] - cadre[0])
    fig, ax = plt.subplots(figsize=(largeur, hauteur + 0.9))
    fig.subplots_adjust(left=0.01, right=0.99, bottom=0.06, top=0.9)
    return fig, ax


def fond_relief(ax, alpha=1.0):
    ax.imshow(ombrage, cmap="Greys_r", extent=etendue_raster, vmin=0, vmax=1, alpha=alpha, interpolation="bilinear", zorder=0)


def habiller(ax, titre, sous_titre=None, limites=True, avec_echelle=False, mers=True):
    pays.plot(ax=ax, color=TERRE, edgecolor="white", linewidth=0.8, zorder=-2)
    if mers:
        ax.text(cadre[0] + 0.06 * (cadre[1] - cadre[0]), cadre[2] + 0.38 * (cadre[3] - cadre[2]), "Océan\nAtlantique", fontsize=8.5, style="italic", color=MER_TEXTE, ha="left", va="center", zorder=11)
        ax.text(cadre[0] + 0.50 * (cadre[1] - cadre[0]), cadre[2] + 0.06 * (cadre[3] - cadre[2]), "Mer Méditerranée", fontsize=8.5, style="italic", color=MER_TEXTE, ha="center", va="center", zorder=11)
    if limites:
        limites_provinces.plot(ax=ax, color="white", linewidth=0.9, zorder=8)
        limites_provinces.plot(ax=ax, color="#555555", linewidth=0.35, zorder=9)
    trace_zone.boundary.plot(ax=ax, color="#222222", linewidth=0.8, zorder=10)
    ax.set_xlim(cadre[0], cadre[1])
    ax.set_ylim(cadre[2], cadre[3])
    ax.set_aspect("equal")
    ax.set_axis_off()
    nord(ax)
    # échelle seulement quand les distances comptent
    if avec_echelle:
        echelle(ax)
    ax.set_title(titre, loc="left", pad=22 if sous_titre else 6)
    if sous_titre:
        ax.text(0, 1.012, sous_titre, transform=ax.transAxes, fontsize=9.5, color="#555555", va="bottom")


def echelle(ax):
    """Échelle discrète de 50 km, dans la mer au-dessus de la légende."""
    x, y = cadre[0] + 0.78 * (cadre[1] - cadre[0]), cadre[2] + 0.2 * (cadre[3] - cadre[2])
    ax.plot([x, x + 50_000], [y, y], color="#555555", linewidth=1, solid_capstyle="butt", zorder=20)
    for d in (0, 25, 50):
        ax.plot([x + d * 1000] * 2, [y, y + 2_500], color="#555555", linewidth=1, zorder=20)
    ax.text(x + 50_000 + 3_000, y, "50 km", fontsize=8, color="#555555", va="center", zorder=20)


def nord(ax):
    """Flèche du nord fine, en haut à droite sur les terres voisines."""
    x = cadre[0] + 0.965 * (cadre[1] - cadre[0])
    y = cadre[2] + 0.83 * (cadre[3] - cadre[2])
    ax.annotate("", xy=(x, y + 22_000), xytext=(x, y), arrowprops={"arrowstyle": "-|>,head_width=0.25,head_length=0.5", "color": "#555555", "linewidth": 0.9}, zorder=20)
    ax.text(x, y + 25_000, "N", ha="center", va="bottom", fontsize=8.5, color="#555555", zorder=20)


def fond_sans_donnee(ax):
    """Gris sous les rasters : les pixels sans donnée (nuages persistants, neige, eau) restent visibles comme tels."""
    trace_zone.plot(ax=ax, color="#c8c8c8", edgecolor="none", zorder=0)


def barre_couleur(fig, ax, image, titre, ticks=None, format_=None, sans_donnee=True):
    """Barre de couleur horizontale posée dans la mer, en bas à droite de la carte."""
    cax = ax.inset_axes([0.62, 0.07, 0.3, 0.035])
    if sans_donnee:
        nd = ax.inset_axes([0.62, 0.0, 0.012, 0.025])
        nd.set_facecolor("#c8c8c8")
        nd.set_xticks([])
        nd.set_yticks([])
        for bord in nd.spines.values():
            bord.set_visible(False)
        ax.text(0.637, 0.0125, "sans donnée", transform=ax.transAxes, fontsize=7, color=TEXTE, va="center")
    cb = fig.colorbar(image, cax=cax, orientation="horizontal", ticks=ticks, format=format_)
    cb.outline.set_linewidth(0.5)
    cb.ax.tick_params(labelsize=7.5, length=2)
    cax.set_title(titre, fontsize=8, color=TEXTE, loc="left", pad=3)
    return cb


def legende(ax, elements, titre=None, loc="lower right", ncol=1):
    leg = ax.legend(handles=elements, title=titre, loc=loc, ncol=ncol, fontsize=8, title_fontsize=8.5, bbox_to_anchor=(0.98, 0.04) if loc == "lower right" else None, borderaxespad=0.2, handlelength=1.6)
    leg._legend_box.align = "left"
    return leg


class Virgule(mticker.ScalarFormatter):
    """Graduations avec la virgule décimale, comme dans les titres."""

    def __call__(self, x, pos=None):
        return super().__call__(x, pos).replace(".", ",")


def enregistrer(fig, nom, source=SOURCE):
    # graduations des axes et des barres de couleur (axes encartés compris) passées à la virgule
    for ax in fig.axes:
        for a in [ax] + ax.child_axes:
            for axe in (a.xaxis, a.yaxis):
                if type(axe.get_major_formatter()) is mticker.ScalarFormatter:
                    axe.set_major_formatter(Virgule())
    fig.text(0.01, 0.012, source, fontsize=7.5, color="#666666")
    fig.savefig(os.path.join(FIGURES, nom), facecolor="white")
    plt.close(fig)
    print(f"  {nom}")


def etiquettes_provinces(ax, couleur=TEXTE):
    for _, p in provinces.iterrows():
        pt = p.geometry.representative_point()
        ax.text(pt.x, pt.y, p["province"], fontsize=8, ha="center", va="center", color=couleur, zorder=12, path_effects=[pe.withStroke(linewidth=2.5, foreground="white", alpha=0.8)])


print("Figures")

# ---------------------------------------------------------------------------
# 1. Situation
# ---------------------------------------------------------------------------
fig, ax = nouvelle_carte()
# relief gris clair (esprit Gray Earth) : il situe les sierras sans concurrencer les données
trace_zone.plot(ax=ax, color="#f4f2ee", edgecolor="none", zorder=0)
ax.imshow(ombrage, cmap="Greys_r", extent=etendue_raster, vmin=0.1, vmax=1, alpha=0.45, interpolation="bilinear", zorder=1)
carres = chasse.copy()
carres["geometry"] = chasse.to_crs("EPSG:3035").buffer(2_500, cap_style=3).to_crs(zone.crs)
carres.plot(ax=ax, facecolor=ORANGE, edgecolor="none", alpha=0.35, zorder=3)
obs.plot(ax=ax, color=ROUGE, markersize=3, edgecolor="none", zorder=5)
etiquettes_provinces(ax)
habiller(ax, "Les observations se concentrent dans les sierras du sud et de l'est", f"Bouquetin ibérique en Andalousie, 2017-2024 : {len(obs):_} observations localisées à 1 km près, {len(chasse):_} mailles de 5 km avec un prélèvement de chasse".replace("_", " "), avec_echelle=True)
legende(ax, [
    Line2D([], [], marker="o", linestyle="none", markerfacecolor=ROUGE, markeredgecolor="none", markersize=4.5, label="observation (GBIF)"),
    mpatches.Patch(facecolor=ORANGE, alpha=0.35, label="maille de 5 km avec prélèvement\n(tableaux de chasse, 2017-2021)"),
])

# Encart : place de l'Andalousie en Espagne (sans les Canaries)
espagne = gpd.read_file(GADM1).to_crs(zone.crs)
espagne = espagne[espagne.representative_point().x > -500_000]
encart = ax.inset_axes([0.0, 0.03, 0.16, 0.22])
encart.set_zorder(30)
espagne.plot(ax=encart, color="#d9d9d9", edgecolor="white", linewidth=0.3)
espagne[espagne["NAME_1"].str.contains("Andaluc", na=False)].plot(ax=encart, color=ROUGE)
encart.set_xlim(-50_000, 1_150_000)
encart.set_ylim(3_950_000, 4_900_000)
encart.set_xticks([])
encart.set_yticks([])
encart.set_xlabel("")
encart.set_ylabel("")
encart.set_title("Espagne", fontsize=8, color="#555555", pad=2, loc="left")
for cote in encart.spines.values():
    cote.set_visible(False)
encart.set_facecolor("white")
enregistrer(fig, "fig01_situation.png", "Sources : GBIF (téléchargement 10/12/2025), Copernicus DEM GLO-30, GADM 4.1, Natural Earth. ETRS89 / UTM 30N.")

# ---------------------------------------------------------------------------
# 2. Évolution annuelle
# ---------------------------------------------------------------------------
annuel = pd.read_csv(os.path.join(RESULTATS, "dhi_annuel.csv"))
fig, axes = plt.subplots(1, 4, figsize=(12, 3.3), sharex=True)
for ax, (col, titre, unite) in zip(axes, (("P", "P, productivité cumulée", "NDVI cumulé"), ("M", "M, minimum annuel", "NDVI"), ("V", "V, variabilité saisonnière", "coefficient de variation"), ("DHI", "DHI synthétique", "sans unité"))):
    ax.plot(annuel["annee"], annuel[col], color="#2166ac", linewidth=1.6, marker="o", markersize=4, markerfacecolor="white", zorder=3)
    ax.set_title(titre, loc="left", fontsize=9.5)
    ax.set_ylabel(unite)
    ax.set_xticks(annuel["annee"][::2])
    ax.grid(axis="y", color="#e5e5e5", linewidth=0.6)
    marge_y = (annuel[col].max() - annuel[col].min()) * 0.6
    ax.set_ylim(annuel[col].min() - marge_y, annuel[col].max() + marge_y)
ax2 = axes[3].twinx()
ax2.bar(annuel["annee"], annuel["observations"], color=ROUGE, alpha=0.18, width=0.7, zorder=0)
ax2.set_ylabel("observations GBIF localisées", color=ROUGE)
ax2.tick_params(axis="y", colors=ROUGE)
ax2.spines["right"].set_visible(True)
ax2.spines["right"].set_color(ROUGE)
axes[3].set_zorder(ax2.get_zorder() + 1)
axes[3].patch.set_visible(False)
tau, p = synthese["tendance_kendall_tau"], synthese["tendance_kendall_p"]
fig.suptitle(f"Moyennes régionales des composantes du DHI, 2017-2024 : pas de tendance (DHI : tau de Kendall = {tau:.2f}, p = {p:.2f})".replace(".", ","), x=0.01, ha="left", fontweight="bold", fontsize=11)
fig.tight_layout(rect=(0, 0.04, 1, 0.95))
enregistrer(fig, "fig02_dhi_annuel.png", "Sources : Copernicus Sentinel-2 (Earth Engine), GBIF. Composites mensuels médians, nuages masqués par la bande SCL.")

# ---------------------------------------------------------------------------
# 3. DHI moyen et variation 2017-2024
# ---------------------------------------------------------------------------
dhi = raster("DHI_moyen")
fig, ax = nouvelle_carte()
fond_sans_donnee(ax)
im = ax.imshow(dhi, cmap="YlGn", extent=etendue_raster, vmin=0.1, vmax=0.9, interpolation="nearest", zorder=1)
fond_relief(ax, alpha=0.18)
habiller(ax, "La végétation est la plus riche dans les sierras, la plus pauvre dans la vallée du Guadalquivir et à Almería", "DHI moyen 2017-2024 = 0,5 P + 0,3 M + 0,2 (1 - V), composantes normalisées sur toute la période")
barre_couleur(fig, ax, im, "DHI moyen (sans unité)", ticks=[0.1, 0.3, 0.5, 0.7, 0.9])
enregistrer(fig, "fig03a_dhi_moyen.png")

delta = raster("DHI_delta_2024_2017")
lim = float(np.nanpercentile(np.abs(delta), 98))
fig, ax = nouvelle_carte()
fond_sans_donnee(ax)
im = ax.imshow(delta, cmap="BrBG", extent=etendue_raster, norm=TwoSlopeNorm(0, -lim, lim), interpolation="nearest", zorder=1)
fond_relief(ax, alpha=0.15)
hausse, baisse = synthese["part_hausse_delta_sup_0.02"], synthese["part_baisse_delta_inf_-0.02"]
habiller(ax, "Le DHI a peu varié entre 2017 et 2024", f"{hausse:.0%} du territoire en hausse de plus de 0,02, {baisse:.0%} en baisse de plus de 0,02 ; écart entre ces deux années seulement, sans test de tendance".replace("%", " %"))
borne = np.floor(lim * 100) / 100
barre_couleur(fig, ax, im, "DHI 2024 - DHI 2017 (sans unité)", ticks=[-borne, -borne / 2, 0, borne / 2, borne], format_=mticker.FuncFormatter(lambda x, _: f"{x:+.2f}".replace(".", ",")))
enregistrer(fig, "fig03b_dhi_variation.png")

# ---------------------------------------------------------------------------
# 4. Les trois composantes en petits multiples (plus lisible qu'un composite RVB)
# ---------------------------------------------------------------------------
composantes = (
    ("P_moyen", "P, productivité cumulée", "YlGn", "NDVI cumulé sur l'année"),
    ("M_moyen", "M, productivité minimale", "YlGn", "NDVI minimal"),
    ("V_moyen", "V, variabilité saisonnière", "PuRd", "coefficient de variation"),
)
largeur = 15
hauteur = largeur / 3 * (cadre[3] - cadre[2]) / (cadre[1] - cadre[0])
fig, axes = plt.subplots(1, 3, figsize=(largeur, hauteur + 2))
fig.subplots_adjust(left=0.01, right=0.99, bottom=0.22, top=0.78, wspace=0.04)
for ax, (nom, titre, palette, unite) in zip(axes, composantes):
    arr = raster(nom)
    bas, haut = np.nanpercentile(arr, [2, 98])
    fond_sans_donnee(ax)
    im = ax.imshow(arr, cmap=palette, extent=etendue_raster, vmin=bas, vmax=haut, interpolation="nearest", zorder=1)
    fond_relief(ax, alpha=0.12)
    habiller(ax, titre, mers=False)
    ax.title.set_fontsize(11)
    cax = ax.inset_axes([0.2, -0.1, 0.6, 0.045])
    cb = fig.colorbar(im, cax=cax, orientation="horizontal")
    cb.outline.set_linewidth(0.5)
    cb.ax.tick_params(labelsize=8, length=2)
    cb.set_label(unite, fontsize=8.5, color=TEXTE)
fig.suptitle("La vallée du Guadalquivir a la végétation la moins productive et la plus saisonnière", x=0.01, ha="left", fontweight="bold", fontsize=13)
fig.text(0.01, 0.87, "Moyennes 2017-2024 des trois composantes du DHI ; couleurs étirées entre les centiles 2 et 98 ; gris : sans donnée", fontsize=9.5, color="#555555")
enregistrer(fig, "fig04_composantes.png")

# ---------------------------------------------------------------------------
# 5. Utilisation et disponibilité : résumé par AUC, puis distributions
# ---------------------------------------------------------------------------
ua1 = pd.read_csv(os.path.join(RESULTATS, "utilisation_disponibilite.csv")).set_index("variable")
ua5 = pd.read_csv(os.path.join(RESULTATS, "utilisation_disponibilite_chasse_5km.csv")).set_index("variable")
ordre = ["P_moyen", "M_moyen", "V_moyen", "DHI_moyen", "altitude", "pente", "dist_routes"]
hyp = {"P_moyen": "H1", "M_moyen": "H2", "V_moyen": "H3"}
fig, ax = plt.subplots(figsize=(8.5, 4.6))
ax.axvspan(0.5, 1, color="#f4f9f4", zorder=0)
ax.axvspan(0, 0.5, color="#fbf4f2", zorder=0)
ax.axvline(0.5, color=GRIS, linewidth=1, zorder=1)
for i, v in enumerate(ordre):
    y = len(ordre) - 1 - i
    a1, a5 = ua1.loc[v, "auc"], ua5.loc[v, "auc"]
    ax.plot([a1, a5], [y, y], color="#bbbbbb", linewidth=1, zorder=2)
    ax.scatter(a1, y, s=55, color=ROUGE, zorder=3, label="observations, mailles de 1 km" if i == 0 else None)
    ax.scatter(a5, y, s=55, color=ORANGE, marker="s", zorder=3, label="tableaux de chasse, mailles de 5 km" if i == 0 else None)
ax.set_yticks(range(len(ordre)))
ax.set_yticklabels([f"{LIBELLES[v]} ({hyp[v]})" if v in hyp else LIBELLES[v] for v in ordre][::-1])
ax.set_xlim(0.2, 0.9)
ax.set_xlabel("AUC : probabilité qu'une maille occupée ait une valeur plus forte qu'une maille quelconque")
ax.text(0.52, len(ordre) - 0.45, "à droite, valeurs plus fortes là où vit l'espèce", fontsize=8, color="#3a7d44")
ax.text(0.48, len(ordre) - 0.45, "valeurs plus faibles à gauche", fontsize=8, color="#a0522d", ha="right")
ax.set_ylim(-0.6, len(ordre) - 0.2)
ax.legend(loc="lower left", fontsize=8)
ax.set_title("La pente et l'altitude distinguent le mieux les zones occupées", loc="left")
fig.tight_layout(rect=(0, 0.03, 1, 1))
enregistrer(fig, "fig05a_selection_auc.png", "AUC = U de Mann-Whitney / (n1 x n2). 0,5 = aucune différence avec le territoire disponible.")

ech = pd.read_csv(os.path.join(SORTIES, "echantillons.csv"))
# demi-violons plutôt que boîtes à moustaches : on voit la forme de chaque distribution, point = médiane, trait = quartiles
fig, axes = plt.subplots(2, 3, figsize=(11, 6.6))
couleurs_groupes = {("1 km", "territoire"): "#bdbdbd", ("1 km", "presence"): ROUGE, ("5 km", "territoire"): "#bdbdbd", ("5 km", "presence"): ORANGE}
positions = {("1 km", "territoire"): 0, ("1 km", "presence"): 0.9, ("5 km", "territoire"): 2.2, ("5 km", "presence"): 3.1}
for ax, v in zip(axes.ravel(), ["altitude", "pente", "V_moyen", "P_moyen", "M_moyen", "dist_routes"]):
    d = ech[ech["variable"] == v]
    facteur = 0.001 if v == "dist_routes" else 1
    for (e, g), x in positions.items():
        vals = d[(d["echelle"] == e) & (d["groupe"] == g)]["valeur"].dropna().to_numpy() * facteur
        bas, haut = np.nanpercentile(vals, [1, 99])
        vp = ax.violinplot(vals[(vals >= bas) & (vals <= haut)], positions=[x], widths=0.8, showextrema=False, side="high")
        for corps in vp["bodies"]:
            corps.set_facecolor(couleurs_groupes[(e, g)])
            corps.set_edgecolor("none")
            corps.set_alpha(0.85)
        q1, med, q3 = np.nanpercentile(vals, [25, 50, 75])
        ax.plot([x - 0.06, x - 0.06], [q1, q3], color="#222222", linewidth=1.2)
        ax.scatter(x - 0.06, med, s=14, color="#222222", zorder=4)
    ax.set_xticks([0.65, 2.85], ["mailles de 1 km", "mailles de 5 km"])
    ax.set_title(LIBELLES[v], loc="left", fontsize=10)
    ax.set_ylabel(UNITES[v])
    ax.grid(axis="y", color="#eeeeee", linewidth=0.6)
    ax.tick_params(axis="x", length=0)
    # quelques valeurs extrêmes de V (pixels presque toujours nus) écrasent le panneau
    if v == "V_moyen":
        ax.set_ylim(0, 1)
fig.legend(handles=[mpatches.Patch(facecolor="#bdbdbd", label="territoire disponible"), mpatches.Patch(facecolor=ROUGE, label="mailles avec observation"), mpatches.Patch(facecolor=ORANGE, label="mailles avec prélèvement de chasse")], loc="upper left", bbox_to_anchor=(0.008, 0.935), ncol=3, fontsize=9)
fig.suptitle("Le bouquetin vit plus haut et sur des pentes plus fortes que la moyenne du territoire", x=0.01, ha="left", fontweight="bold", fontsize=13)
fig.tight_layout(rect=(0, 0.03, 1, 0.92))
enregistrer(fig, "fig05b_distributions.png", "Forme : densité des valeurs (1 % le plus bas et 1 % le plus haut coupés) ; point : médiane ; trait : quartiles. Sources : Sentinel-2, Copernicus DEM, OpenStreetMap, GBIF.")

# ---------------------------------------------------------------------------
# 6. Grille de 20 km et points chauds
# ---------------------------------------------------------------------------
fig, ax = nouvelle_carte()
fond_relief(ax, alpha=0.35)
bornes = [0, 1, 6, 21, 101, 10_000]
couleurs = ["#f7f7f7", "#fdd49e", "#fc8d59", "#d7301f", "#7f0000"]
classes = np.digitize(g20["nb_obs"], bornes[1:-1])
g20.assign(classe=classes).plot(ax=ax, column="classe", cmap=ListedColormap(couleurs), norm=BoundaryNorm(np.arange(-0.5, 5.5), 5), edgecolor="white", linewidth=0.4, alpha=0.9, zorder=2)
habiller(ax, "Les cellules riches en observations sont voisines les unes des autres", f"I de Moran (log du nombre d'observations) = {synthese['moran_grille_observations_I']:.2f}, p = {synthese['moran_grille_observations_p']:.3f}".replace(".", ","), limites=True)
legende(ax, [mpatches.Patch(facecolor=c, edgecolor="#bbbbbb", label=l) for c, l in zip(couleurs, ["aucune", "1 à 5", "6 à 20", "21 à 100", "plus de 100"])], titre="observations")
enregistrer(fig, "fig06a_grille_20km.png", "Sources : GBIF (observations localisées à 1 km près), GADM 4.1, Natural Earth. ETRS89 / UTM 30N.")

fig, ax = nouvelle_carte()
fond_relief(ax, alpha=0.8)
g5[g5["point_chaud"]].plot(ax=ax, facecolor=ROUGE, edgecolor="none", alpha=0.75, zorder=3)
noyaux.boundary.plot(ax=ax, color="black", linewidth=1.1, zorder=4)
for i, n in noyaux.iterrows():
    pt = n.geometry.representative_point()
    ax.text(pt.x, pt.y + 14_000, f"{i + 1}", fontsize=9, fontweight="bold", ha="center", va="center", zorder=6, bbox={"boxstyle": "circle,pad=0.25", "facecolor": "white", "edgecolor": "black", "linewidth": 0.8})
part = synthese["part_obs_en_point_chaud"]
habiller(ax, f"{len(noyaux)} noyaux de population se dégagent des points chauds d'observations", f"Getis-Ord Gi*, mailles de 5 km, voisinage de 10 km, 999 permutations ; {part:.0%} des observations tombent dans un point chaud".replace("%", " %"))
legende(ax, [mpatches.Patch(facecolor=ROUGE, alpha=0.75, label="point chaud (z > 1,96, p < 0,05)"), mpatches.Patch(facecolor="none", edgecolor="black", label="noyau de population (numéroté)")])
enregistrer(fig, "fig06b_points_chauds.png", "Sources : GBIF (observations localisées à 1 km près), Copernicus DEM (relief), Natural Earth. Grille européenne EPSG:3035.")

# ---------------------------------------------------------------------------
# 7. Distance aux routes
# ---------------------------------------------------------------------------
routes = pd.read_csv(os.path.join(RESULTATS, "routes.csv"))
d1 = ech[(ech["variable"] == "dist_routes") & (ech["echelle"] == "1 km")]
fig, ax = plt.subplots(figsize=(7.5, 4.2))
for groupe, libelle, couleur in (("territoire", "territoire andalou (10 000 points tirés au hasard)", GRIS), ("presence", "mailles de 1 km avec observation", ROUGE)):
    v = np.sort(d1[d1["groupe"] == groupe]["valeur"].to_numpy()) / 1000
    ax.plot(v, np.arange(1, len(v) + 1) / len(v), color=couleur, linewidth=2, label=libelle)
r5 = routes.set_index("seuil_m").loc[5000]
ax.text(5.15, 0.99, "5 km", fontsize=7.5, color="#888888", va="top")
ax.axvline(5, color="#bbbbbb", linestyle="--", linewidth=1)
ax.scatter([5, 5], [r5["part_territoire"], r5["part_mailles_1km"]], color=[GRIS, ROUGE], s=25, zorder=4)
ax.text(4.6, r5["part_territoire"] + 0.06, f"{r5['part_territoire']:.0%} du territoire".replace("%", " %"), fontsize=8, color="#555555", ha="right", va="center")
ax.text(5.4, r5["part_mailles_1km"] - 0.03, f"{r5['part_mailles_1km']:.0%} des mailles occupées".replace("%", " %"), fontsize=8, color=ROUGE, ha="left", va="top")
ax.set_xlim(0, 35)
ax.set_ylim(0, 1.01)
ax.yaxis.set_major_formatter(mticker.PercentFormatter(1, decimals=0, symbol=" %"))
ax.set_xlabel("distance à la route principale la plus proche (km)")
ax.set_ylabel("part à moins de cette distance")
ax.grid(color="#eeeeee", linewidth=0.6)
ax.legend(loc="lower right", fontsize=8)
ax.set_title("Le bouquetin est un peu plus loin des routes que la moyenne du territoire", loc="left", fontsize=10.5)
fig.tight_layout(rect=(0, 0.04, 1, 1))
enregistrer(fig, "fig07_routes.png", "Routes principales OpenStreetMap : motorway, trunk, primary. Distances euclidiennes sur grille de 250 m.")

# ---------------------------------------------------------------------------
# 8. Forêt aléatoire : importance des variables
# ---------------------------------------------------------------------------
imp = pd.read_csv(os.path.join(RESULTATS, "random_forest_importance.csv")).sort_values("importance_moyenne")
fig, ax = plt.subplots(figsize=(7.5, 3.8))
couleurs = ["#2166ac" if v in ("altitude", "pente") else ("#5aae61" if v.endswith("_moyen") else GRIS) for v in imp["variable"]]
ax.barh([LIBELLES[v] for v in imp["variable"]], imp["importance_moyenne"], xerr=imp["importance_ecart_type"], color=couleurs, error_kw={"ecolor": "#555555", "linewidth": 0.8, "capsize": 2})
ax.axvline(0, color="#555555", linewidth=0.8)
ax.set_xlabel("perte d'AUC quand la variable est mélangée (moyenne des 5 plis)")
ax.grid(axis="x", color="#eeeeee", linewidth=0.6)
auc_s, auc_a = synthese["rf_auc_spatial_moyenne"], synthese["rf_auc_aleatoire_moyenne"]
ax.set_title(f"Forêt aléatoire : la pente et l'altitude pèsent le plus dans le modèle\nAUC : {auc_s:.2f} par blocs spatiaux, {auc_a:.2f} en découpage aléatoire".replace(".", ","), loc="left", fontsize=10)
ax.legend(handles=[mpatches.Patch(color="#2166ac", label="relief"), mpatches.Patch(color="#5aae61", label="composantes du DHI"), mpatches.Patch(color=GRIS, label="routes")], loc="lower right", fontsize=8)
fig.tight_layout(rect=(0, 0.04, 1, 1))
enregistrer(fig, "fig08_foret_importance.png", "Validation croisée par blocs de 50 km, 5 plis. Présences : une par maille de 1 km ; 10 000 points de fond.")

# ---------------------------------------------------------------------------
# 9. Probabilité de présence et zones favorables inoccupées
# ---------------------------------------------------------------------------
proba = raster("probabilite_presence")
fig, ax = nouvelle_carte()
fond_sans_donnee(ax)
im = ax.imshow(proba, cmap="YlGnBu", extent=etendue_raster, vmin=0, vmax=1, interpolation="nearest", zorder=1)
fond_relief(ax, alpha=0.15)
habiller(ax, "Le modèle prédit la présence dans les sierras bétiques, du sud-ouest à l'est", "Probabilité de présence prédite par la forêt aléatoire ; prédicteurs : pente, altitude, composantes P, M, V du DHI, distance aux routes ; grille de 250 m")
barre_couleur(fig, ax, im, "probabilité de présence", ticks=[0, 0.25, 0.5, 0.75, 1])
enregistrer(fig, "fig09a_probabilite_presence.png")

seuil = synthese["rf_seuil_p10"]
recol = raster("potentiel_recolonisation")
classes = np.full(dedans.shape, np.nan)
classes[np.isfinite(proba)] = 0
classes[proba >= seuil] = 1
classes[recol == 1] = 2
fig, ax = nouvelle_carte()
couleurs = ["#f0f0f0", "#9ecae1", "#08519c"]
ax.imshow(classes, cmap=ListedColormap(couleurs), extent=etendue_raster, vmin=-0.5, vmax=2.5, interpolation="nearest", zorder=1)
fond_relief(ax, alpha=0.2)
obs.plot(ax=ax, color=ROUGE, markersize=1.5, zorder=4)
surface = synthese["surface_favorable_non_occupee_km2"]
surface_txt = f"{surface:,.0f}".replace(",", " ")
seuil_txt = f"{seuil:.2f}".replace(".", ",")
habiller(ax, f"{surface_txt} km² d'habitat favorable sans observation à moins de 10 km", f"Favorable : probabilité ≥ {seuil_txt} (seuil P10, dépassé par 90 % des présences prédites hors de leur bloc)")
legende(ax, [
    mpatches.Patch(facecolor=couleurs[0], edgecolor="#bbbbbb", label="défavorable"),
    mpatches.Patch(facecolor=couleurs[1], label="favorable, observations à moins de 10 km"),
    mpatches.Patch(facecolor=couleurs[2], label="favorable, aucune observation à moins de 10 km"),
    Line2D([], [], marker="o", linestyle="none", color=ROUGE, markersize=3, label="observation"),
])
enregistrer(fig, "fig09b_habitat_favorable.png")

# ---------------------------------------------------------------------------
# 10. Corridors
# ---------------------------------------------------------------------------
resistance = raster("resistance")
fig, ax = nouvelle_carte()
fond_sans_donnee(ax)
im = ax.imshow(resistance, cmap="Greys", extent=etendue_raster, vmin=1, vmax=float(np.nanpercentile(resistance, 99)), interpolation="nearest", zorder=1)
corridors.plot(ax=ax, color="white", linewidth=3.2, zorder=4)
corridors.plot(ax=ax, column="cout_par_km", cmap="viridis_r", linewidth=1.8, zorder=5)
noyaux.plot(ax=ax, facecolor=ROUGE, edgecolor="black", alpha=0.7, linewidth=0.8, zorder=6)
for i, n in noyaux.iterrows():
    pt = n.geometry.representative_point()
    ax.text(pt.x, pt.y + 14_000, f"{i + 1}", fontsize=9, fontweight="bold", ha="center", va="center", zorder=7, bbox={"boxstyle": "circle,pad=0.25", "facecolor": "white", "edgecolor": "black", "linewidth": 0.8})
longueurs = pd.read_csv(os.path.join(RESULTATS, "corridors.csv"))["longueur_km"]
habiller(ax, f"Les noyaux de population sont reliés par des chemins de moindre coût de {longueurs.min():.0f} à {longueurs.max():.0f} km", "Résistance = 1 + 4 (1 - DHI) + 5 exp(- distance aux routes / 500 m) ; noyaux issus des points chauds Gi*")
barre_couleur(fig, ax, im, "résistance au déplacement (sans unité)", sans_donnee=False)
ax.legend(handles=[Line2D([], [], color="#440154", linewidth=2, label="chemin coûteux"), Line2D([], [], color="#fde725", linewidth=2, label="chemin peu coûteux"), mpatches.Patch(facecolor=ROUGE, alpha=0.7, edgecolor="black", label="noyau de population")], loc="lower right", bbox_to_anchor=(0.98, 0.16), fontsize=8)
enregistrer(fig, "fig10_corridors.png")

print(f"Étape 4 terminée : {FIGURES}")
