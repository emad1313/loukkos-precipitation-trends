#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Analyse des tendances pluviométriques du bassin du Loukkos (1991-2020)
CHIRPS v3, ERA5-Land, TerraClimate. Niveau C (sans station de référence).

Entrées (exportées par Loukkos_BV_precipitations_GEE.js, dossier Drive
Monitoring_Loukkos_BV) :
    LOUKKOS_BV_serie_mensuelle.csv   (360 mois)
    LOUKKOS_BV_indices_annuels.csv   (29 années hydrologiques, sept.-août)

Sorties (dossier de résultats) :
    Resultats_BV_Loukkos_1991_2020.xlsx, fig1_series_annuelles.png,
    fig2_regime_mensuel.png, fig3_pentes_mensuelles.png, fig4_nuages_mensuels.png

Méthodes : Mann-Kendall bilatéral (correction des ex aequo), pente de Sen
avec IC à 95 %, correction d'autocorrélation de Hamed et Rao (facteur borné
à 1), test saisonnier de Hirsch (12 mois), correction FDR de Benjamini et
Hochberg, comparaison deux à deux (R, R sur anomalies, écart, RMSE, RMSE
relatif) et rang de cohérence.

Usage :
    python analyse_tendances_loukkos.py DOSSIER_CSV [DOSSIER_RESULTATS] [--coupure 2005]
    --coupure : première année hydrologique (année de septembre) de la seconde
                sous-période ; ajoute la feuille Sous_periodes.
"""
import argparse, os, sys
import numpy as np
import pandas as pd
from scipy import stats

PRODUITS = {'CHIRPS v3': 'P_CHIRPS_mm', 'ERA5-Land': 'P_ERA5_mm',
            'TerraClimate': 'P_TERRACLIMATE_mm'}
MOIS = ['Janvier', 'Février', 'Mars', 'Avril', 'Mai', 'Juin', 'Juillet', 'Août',
        'Septembre', 'Octobre', 'Novembre', 'Décembre']
ORDRE_HYDRO = [9, 10, 11, 12, 1, 2, 3, 4, 5, 6, 7, 8]
COULEURS = {'CHIRPS v3': '#4D4D4D', 'ERA5-Land': '#A6A6A6', 'TerraClimate': '#8C510A'}   # couleurs communes de l'ouvrage


# ---------------------------------------------------------------- tests
def _var_s(x):
    n = len(x)
    _, c = np.unique(x, return_counts=True)
    return (n * (n - 1) * (2 * n + 5) - sum(k * (k - 1) * (2 * k + 5) for k in c)) / 18


def pentes(x):
    n = len(x)
    return np.array([(x[j] - x[i]) / (j - i) for i in range(n - 1) for j in range(i + 1, n)])


def sen(x, alpha=0.05):
    """Pente de Sen et intervalle de confiance (Sen, 1968)."""
    x = np.asarray(x, float)
    sl = np.sort(pentes(x))
    n_pairs = len(sl)
    c = stats.norm.ppf(1 - alpha / 2) * np.sqrt(_var_s(x))
    lo = int(np.floor((n_pairs - c) / 2))
    hi = int(np.ceil((n_pairs + c) / 2))
    return np.median(sl), sl[max(lo, 0)], sl[min(hi, n_pairs - 1)]


def facteur_hamed_rao(x):
    """Facteur n/n* de Hamed et Rao (1998), borné à 1 (jamais de réduction de variance)."""
    x = np.asarray(x, float)
    n = len(x)
    b = np.median(pentes(x))
    r = stats.rankdata(x - b * np.arange(n))
    r = r - r.mean()
    lim = 1.96 / np.sqrt(n)
    s = 0.0
    for k in range(1, n - 1):
        rho = np.sum(r[:n - k] * r[k:]) / np.sum(r * r)
        if abs(rho) > lim:
            s += (n - k) * (n - k - 1) * (n - k - 2) * rho
    return max(1.0, 1 + 2 / (n * (n - 1) * (n - 2)) * s)


def mann_kendall(x, hamed_rao=False):
    x = np.asarray(x, float)
    n = len(x)
    s = sum(np.sign(x[j] - x[i]) for i in range(n - 1) for j in range(i + 1, n))
    v = _var_s(x) * (facteur_hamed_rao(x) if hamed_rao else 1.0)
    z = 0.0 if s == 0 else (s - np.sign(s)) / np.sqrt(v)
    return s, z, 2 * (1 - stats.norm.cdf(abs(z))), s / (n * (n - 1) / 2)


def acf1(x):
    x = np.asarray(x, float) - np.mean(x)
    return np.sum(x[:-1] * x[1:]) / np.sum(x * x)


def benjamini_hochberg(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    n = len(p)
    q = np.empty(n)
    prev = 1.0
    for rang in range(n, 0, -1):
        prev = min(prev, p[o[rang - 1]] * n / rang)
        q[o[rang - 1]] = prev
    return q


def seuil_r(n):
    """Seuil de significativité à 5 % d'une corrélation (sans correction d'autocorrélation)."""
    ddl = max(n - 2, 1)
    t = 1.96 + 2.5 / ddl
    return t / np.sqrt(ddl + t * t)


# ---------------------------------------------------------------- calculs
def tendances_annuelles(A, col_annee='annee_hydro'):
    lignes = []
    for prod, c in PRODUITS.items():
        x = A[c].values
        s, z, p, tau = mann_kendall(x)
        _, z_hr, p_hr, _ = mann_kendall(x, hamed_rao=True)
        sl, lo, hi = sen(x)
        lignes.append({
            'Produit': prod, 'n': len(x), 'Moyenne_mm': x.mean(),
            'Ecart_type_mm': x.std(ddof=1), 'CV_pct': 100 * x.std(ddof=1) / x.mean(),
            'Min_mm': x.min(), 'Annee_min': A[col_annee].iloc[x.argmin()],
            'Max_mm': x.max(), 'Annee_max': A[col_annee].iloc[x.argmax()],
            'Tau': tau, 'Z': z, 'p': p, 'Z_Hamed_Rao': z_hr, 'p_Hamed_Rao': p_hr,
            'Facteur_Hamed_Rao': facteur_hamed_rao(x), 'ACF_lag1': acf1(x),
            'Sen_mm_an': sl, 'IC95_inf': lo, 'IC95_sup': hi,
            'Sen_mm_decennie': 10 * sl, 'Sen_pct_moyenne_decennie': 1000 * sl / x.mean(),
            'Significatif_5pct': 'oui' if p < 0.05 else 'non'})
    return pd.DataFrame(lignes)


def tendances_mensuelles(M):
    lignes = []
    for prod, c in PRODUITS.items():
        for m in range(1, 13):
            x = M[M.mois_num == m].sort_values('mois')[c].values
            s, z, p, tau = mann_kendall(x)
            _, z_hr, p_hr, _ = mann_kendall(x, hamed_rao=True)
            sl, lo, hi = sen(x)
            lignes.append({'Produit': prod, 'Mois': MOIS[m - 1], 'Mois_num': m,
                           'N': len(x), 'Moyenne_mm': x.mean(), 'Tau': tau, 'Z': z, 'p': p,
                           'Z_Hamed_Rao': z_hr, 'p_Hamed_Rao': p_hr, 'ACF_lag1': acf1(x),
                           'Sen_mm_an': sl, 'IC95_inf': lo, 'IC95_sup': hi})
    df = pd.DataFrame(lignes)
    df['q_BH_p'] = benjamini_hochberg(df.p.values)
    df['q_BH_p_Hamed_Rao'] = benjamini_hochberg(df.p_Hamed_Rao.values)
    return df


def test_saisonnier(M):
    lignes = []
    for prod, c in PRODUITS.items():
        S = V = 0.0
        sl = []
        for m in range(1, 13):
            x = M[M.mois_num == m].sort_values('mois')[c].values
            n = len(x)
            S += sum(np.sign(x[j] - x[i]) for i in range(n - 1) for j in range(i + 1, n))
            V += _var_s(x)
            sl.extend(pentes(x))
        z = 0.0 if S == 0 else (S - np.sign(S)) / np.sqrt(V)
        lignes.append({'Produit': prod, 'S': S, 'Z': z,
                       'p': 2 * (1 - stats.norm.cdf(abs(z))),
                       'Sen_mm_an': np.median(sl)})
    return pd.DataFrame(lignes)


def sous_periodes(A, coupure):
    """Mann-Kendall et Sen sur deux sous-périodes (année de septembre < / >= coupure)."""
    annee = A['annee_hydro'].str[:4].astype(int).values
    lignes = []
    for prod, c in PRODUITS.items():
        for nom, masque in [(f'{annee.min()}-{coupure - 1}', annee < coupure),
                            (f'{coupure}-{annee.max()}', annee >= coupure)]:
            x = A.loc[masque, c].values
            s, z, p, tau = mann_kendall(x)
            sl, lo, hi = sen(x)
            lignes.append({'Produit': prod, 'Sous_periode': nom, 'n': len(x),
                           'Moyenne_mm': x.mean(), 'Tau': tau, 'Z': z, 'p': p,
                           'Sen_mm_an': sl, 'IC95_inf': lo, 'IC95_sup': hi,
                           'Significatif_5pct': 'oui' if p < 0.05 else 'non'})
    return pd.DataFrame(lignes)


def comparaison(M, A):
    M = M.copy()
    for c in PRODUITS.values():
        M[c + '_anom'] = M[c] - M.groupby('mois_num')[c].transform('mean')
    noms = list(PRODUITS.items())
    lignes = []
    for i in range(3):
        for j in range(i + 1, 3):
            (ka, ca), (kb, cb) = noms[i], noms[j]
            for echelle, df, anom in [('mensuelle', M, True), ('annuelle', A, False)]:
                a, b = df[ca].values, df[cb].values
                rmse = np.sqrt(np.mean((b - a) ** 2))
                lignes.append({
                    'Echelle': echelle, 'Produit_A': ka, 'Produit_B': kb, 'n': len(a),
                    'R': np.corrcoef(a, b)[0, 1],
                    'R_anom': np.corrcoef(df[ca + '_anom'], df[cb + '_anom'])[0, 1] if anom else np.nan,
                    'R_seuil_5pct': seuil_r(len(a)),
                    'Ecart_B_vs_A_pct': 100 * (b.sum() - a.sum()) / a.sum(),
                    'RMSE_mm': rmse, 'RMSE_rel_pct': 100 * rmse / ((a.mean() + b.mean()) / 2)})
    pw = pd.DataFrame(lignes)
    rang = []
    for k in PRODUITS:
        s = pw[(pw.Echelle == 'mensuelle') & ((pw.Produit_A == k) | (pw.Produit_B == k))]
        rang.append({'Produit': k, 'R_moyen': s.R.mean(), 'R_anom_moyen': s.R_anom.mean()})
    rang = pd.DataFrame(rang).sort_values('R_anom_moyen', ascending=False)
    rang['Rang_coherence'] = range(1, len(rang) + 1)
    return pw, rang


def climatologie(M):
    out = {'Mois': MOIS}
    for k, c in PRODUITS.items():
        out[k] = [M[M.mois_num == m][c].mean() for m in range(1, 13)]
    return pd.DataFrame(out)


# ---------------------------------------------------------------- figures
def figures(A, M, mon, clim, sortie):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family': 'serif', 'font.size': 10})
    lab = ['Sep', 'Oct', 'Nov', 'Déc', 'Jan', 'Fév', 'Mar', 'Avr', 'Mai', 'Juin', 'Juil', 'Août']
    x = np.arange(len(A))
    fig, ax = plt.subplots(figsize=(7.2, 3.4))
    for k, c in PRODUITS.items():
        ax.plot(x, A[c], color=COULEURS[k], lw=1.6, marker='o', ms=3, label=k)
    ax.set_xticks(x[::2]); ax.set_xticklabels(A.annee_hydro[::2], rotation=60, ha='right')
    ax.set_ylabel('Précipitations annuelles (mm)'); ax.legend(frameon=False, ncol=3)
    ax.spines[['top', 'right']].set_visible(False); ax.grid(axis='y', alpha=.25)
    fig.tight_layout(); fig.savefig(os.path.join(sortie, 'fig1_series_annuelles.png'), dpi=220); plt.close(fig)

    fig, ax = plt.subplots(figsize=(7.2, 3.2))
    for k in PRODUITS:
        ax.plot(range(12), clim[k].values[[m - 1 for m in ORDRE_HYDRO]], color=COULEURS[k],
                lw=1.8, marker='o', ms=3.5, label=k)
    ax.set_xticks(range(12)); ax.set_xticklabels(lab)
    ax.set_ylabel('Précipitation mensuelle moyenne (mm)'); ax.legend(frameon=False)
    ax.spines[['top', 'right']].set_visible(False); ax.grid(axis='y', alpha=.25)
    fig.tight_layout(); fig.savefig(os.path.join(sortie, 'fig2_regime_mensuel.png'), dpi=220); plt.close(fig)

    fig, ax = plt.subplots(figsize=(7.2, 3.4)); w = .27
    for i, k in enumerate(PRODUITS):
        s = mon[mon.Produit == k].set_index('Mois_num').loc[ORDRE_HYDRO]
        ax.bar(np.arange(12) + (i - 1) * w, s.Sen_mm_an, w, color=COULEURS[k], label=k)
    ax.axhline(0, color='k', lw=.8); ax.set_xticks(range(12)); ax.set_xticklabels(lab)
    ax.set_ylabel('Pente de Sen (mm/an)'); ax.legend(frameon=False, ncol=3)
    ax.spines[['top', 'right']].set_visible(False); ax.grid(axis='y', alpha=.25)
    fig.tight_layout(); fig.savefig(os.path.join(sortie, 'fig3_pentes_mensuelles.png'), dpi=220); plt.close(fig)

    # nuages de points mensuels, deux à deux, droite 1:1
    noms = list(PRODUITS.items())
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.6))
    for ax, (i, j) in zip(axs, [(0, 1), (0, 2), (1, 2)]):
        (ka, ca), (kb, cb) = noms[i], noms[j]
        a, b = M[ca].values, M[cb].values
        r = np.corrcoef(a, b)[0, 1]; ec = 100 * (b.sum() - a.sum()) / a.sum()
        lim = max(a.max(), b.max()) * 1.05
        ax.scatter(a, b, s=5, color=COULEURS[kb], alpha=.6, lw=0)
        ax.plot([0, lim], [0, lim], color='k', lw=.8); ax.set_xlim(0, lim); ax.set_ylim(0, lim)
        ax.set_title(f'{kb} vs {ka}', fontsize=8.5)
        ax.text(.04, .93, f'R = {r:.2f}'.replace('.', ',') + f'\nÉcart = {ec:+.0f} %'.replace('.', ',').replace('-', '−'),
                transform=ax.transAxes, va='top', fontsize=8)
        ax.set_xlabel(f'{ka} (mm/mois)', fontsize=8); ax.set_ylabel(f'{kb} (mm/mois)', fontsize=8)
        ax.tick_params(labelsize=7.5); ax.spines[['top', 'right']].set_visible(False)
    fig.tight_layout(); fig.savefig(os.path.join(sortie, 'fig4_nuages_mensuels.png'), dpi=220); plt.close(fig)


# ---------------------------------------------------------------- principal
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('dossier_csv')
    ap.add_argument('dossier_resultats', nargs='?', default='resultats_Loukkos')
    ap.add_argument('--coupure', type=int, default=None)
    a = ap.parse_args()
    os.makedirs(a.dossier_resultats, exist_ok=True)

    M = pd.read_csv(os.path.join(a.dossier_csv, 'LOUKKOS_BV_serie_mensuelle.csv'))
    A = pd.read_csv(os.path.join(a.dossier_csv, 'LOUKKOS_BV_indices_annuels.csv'))
    if len(M) != 360 or len(A) != 29 or not (A.n_mois == 12).all():
        sys.exit('Contrôle : 360 mois, 29 années hydrologiques de 12 mois attendus.')

    ann = tendances_annuelles(A)
    mon = tendances_mensuelles(M)
    sea = test_saisonnier(M)
    clim = climatologie(M)
    pw, rang = comparaison(M, A)

    feuilles = {'Annuel_stats_MK_Sen': ann, 'Mensuel_MK_Sen': mon, 'Seasonal_MK': sea,
                'Climatologie_mensuelle': clim, 'Comparaison_2_a_2': pw,
                'Rang_coherence': rang, 'Series_annuelles': A}
    if a.coupure:
        feuilles['Sous_periodes'] = sous_periodes(A, a.coupure)
    with pd.ExcelWriter(os.path.join(a.dossier_resultats, 'Resultats_BV_Loukkos_1991_2020.xlsx')) as w:
        for nom, df in feuilles.items():
            df.round(4).to_excel(w, sheet_name=nom, index=False)
    figures(A, M, mon, clim, a.dossier_resultats)

    print(ann[['Produit', 'Moyenne_mm', 'Sen_mm_an', 'p', 'Significatif_5pct']].round(3).to_string(index=False))
    print('Tests mensuels significatifs à 5 % :', int((mon.p < .05).sum()), 'sur', len(mon))
    print('Résultats écrits dans', a.dossier_resultats)


if __name__ == '__main__':
    main()
