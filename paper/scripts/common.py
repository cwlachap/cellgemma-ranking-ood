"""Shared helpers: baseline classification, Wilson intervals, Fisher tests."""
import numpy as np, pandas as pd
from scipy.stats import fisher_exact, beta
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]; PAPER = ROOT / 'paper'  # repo root (was hard-coded /workspace/clinical-cellgemma)

ORAL_TISSUE = ['TS_tongue_basal', 'TS_tongue_squamous', 'gingiva_keratinocyte_normal', 'GSE211630_normal_epi']
NONORAL_TISSUE = ['TS_lung_basal', 'TS_lung_AT2', 'skin_epidermis_keratinocyte']
PATIENT = ['LP181919_pooled', 'PVL196296_LesionA', 'PVL196296_LesionB', 'PVL196296_LesionC']
SW900_TAHOE = ['anchor_SW_900_tahoe', 'SW900_tahoe', 'SW900_k20single']
LABEL = {
 'TS_tongue_basal': 'Tongue basal (TS)', 'TS_tongue_squamous': 'Tongue squamous (TS)',
 'gingiva_keratinocyte_normal': 'Gingival keratinocyte', 'GSE211630_normal_epi': 'Normal oral epith. (GSE211630)',
 'TS_lung_basal': 'Lung basal (TS)', 'TS_lung_AT2': 'Lung AT2 (TS)', 'skin_epidermis_keratinocyte': 'Skin keratinocyte',
 'LP181919_pooled': 'Leukoplakia pooled (GSE181919)', 'PVL196296_LesionA': 'PVL lesion A (GSE196296)',
 'PVL196296_LesionB': 'PVL lesion B (GSE196296)', 'PVL196296_LesionC': 'PVL lesion C (GSE196296)',
 'SW900_tahoe': 'SW 900 (Tahoe DMSO)', 'anchor_SW_900_tahoe': 'SW 900 (Tahoe DMSO)',
 'Hs_766T_tahoe_k20_v2': 'Hs 766T (Tahoe DMSO)', 'BICR6_l1000_level3': 'BICR6 (L1000 DMSO)',
}

def base_profile(b):
    return b.split('__')[0]

def wilson(k, n, z=1.96):
    if n == 0: return (np.nan, np.nan)
    p = k / n; d = 1 + z*z/n; c = (p + z*z/(2*n)) / d; h = z*np.sqrt(p*(1-p)/n + z*z/(4*n*n)) / d
    return (max(0, c-h), min(1, c+h))

def fisher(k1, n1, k2, n2):
    return fisher_exact([[k1, n1-k1], [k2, n2-k2]])[1]

def load():
    return pd.read_csv(PAPER / 'data/master_draws.csv')

# ---------------- plotting style ----------------
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
C_CULT = '#1b6ca8'   # in-distribution cultured line
C_ORAL = '#c0392b'   # oral primary tissue
C_NON = '#e67e22'    # non-oral primary tissue
C_PAT = '#8e44ad'    # patient lesion
C_EXT = '#7f8c8d'    # cultured line, external bulk profile
C_VAR = '#16a085'    # transformed / depleted tissue
def style():
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8, 'axes.titlesize': 9, 'axes.labelsize': 8,
        'xtick.labelsize': 7, 'ytick.labelsize': 7, 'legend.fontsize': 7, 'axes.spines.top': False,
        'axes.spines.right': False, 'axes.linewidth': 0.7, 'pdf.fonttype': 42, 'ps.fonttype': 42,
        'savefig.dpi': 300, 'figure.dpi': 150})
def panel(ax, letter, x=-0.12, y=1.04):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=11, fontweight='bold', va='bottom', ha='left')
def save(fig, name):
    out = PAPER / 'figures'
    fig.savefig(out / f'{name}.png', dpi=300, bbox_inches='tight')
    fig.savefig(out / f'{name}.pdf', bbox_inches='tight')
    print('saved', out / name)
def standard():
    d = load(); return d[d['mode'] == 'standard'].copy()
def err(k, n):
    lo, hi = wilson(k, n); p = k / n
    return [[max(0.0, p - lo)], [max(0.0, hi - p)]], lo, hi
