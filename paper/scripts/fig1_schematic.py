#!/usr/bin/env python3
"""Fig 1. Schematic of the CellGemma drug-perturbation prompt and two-stage pipeline, and where termination fails.
Numbers in the two outcome boxes are read from paper/data/stats_summary.json (E1 oral identity test)."""
import json, sys; sys.path.insert(0, __import__('os').path.dirname(__file__))
from common import *
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
style(); S = json.load(open(PAPER / 'data/stats_summary.json')); E1 = S['E1']
fig, ax = plt.subplots(figsize=(7.6, 4.8)); ax.set_xlim(-1.5, 101.5); ax.set_ylim(-1, 64); ax.axis('off')
def box(x, y, w, h, text, fc, ec='black', fs=7, weight='normal', ha='left'):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.4,rounding_size=1.2', fc=fc, ec=ec, lw=0.8))
    tx = x + 1.2 if ha == 'left' else x + w/2
    ax.text(tx, y + h/2, text, ha=ha, va='center', fontsize=fs, fontweight=weight, linespacing=1.35)
def arrow(x1, y1, x2, y2, color='black', ls='-'):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle='-|>', mutation_scale=9, lw=0.9, color=color, linestyle=ls))
# baseline construction
box(0, 42, 22, 18, 'Baseline profile ("Source")\n'
    'cultured line (Tahoe/L1000\nDMSO) or primary-tissue\nscRNA-seq; raw counts,\npseudobulked\n'
    '→ 19,720 Tahoe genes\n→ total 1,543, log1p\n→ top 1,000 by rank', '#f4f6f7', fs=5.8)
# prompt
box(26.5, 42, 37, 18, '<|turn>user\n'
    'Preamble (task sentence from model card)\n'
    'Drug name: …\nDrug SMILES: …   Concentration: 5.0 uM\n'
    'Source: GENE1 GENE2 … GENE1000\n'
    'Mean Global prediction: GENE1 … GENE1000\n'
    'Target: <turn|>\n<|turn>model', '#fdfefe', fs=5.8)
ax.text(45, 61.8, 'Prompt (≈4,140 tokens; byte-identical to card template)', ha='center', fontsize=6.6, fontweight='bold')
arrow(22.9, 51, 25.6, 51)
# model
box(68, 42, 31, 18, 'Stage 1: CellGemma e4b\nQ8_0 GGUF, llama-server\n/completion endpoint\nT 0.7, top-k 64, top-p 0.95\nstop <turn|>/EOS; cap 8,192\nemits "+GENE −GENE …"\n(usually 2 tokens per signed gene)', '#eaf2f8', fs=5.8)
arrow(64.4, 51, 67.1, 51)
# outcomes
box(51, 8, 49, 22, f'Cultured line in training distribution\n(e.g. SW 900, Tahoe DMSO pseudobulk)\n'
    f'• <turn|>/EOS after median {E1["sw900_tokens_median"]:.0f} tokens\n  ({E1["sw900_signed_median"]:.0f} signed genes)\n'
    f'• median {E1["sw900_dup_gene_median"]:.1f} repeated genes (max {E1["sw900_dup_gene_max"]})\n'
    f'• oral identity test (E1): {E1["sw900"]["eos"]}/{E1["sw900"]["n"]} draws terminate\n'
    '→ Stage 2 ExpressionDecoder → LFC vector', '#e8f6ee', ec='#1e8449', fs=6.2)
box(0, 8, 48.5, 22, f'Primary-tissue scRNA-seq Source (oral or non-oral)\n'
    f'• essentially never emits <turn|>/EOS;\n  runs to the 8,192-token cap\n'
    f'• medians per capped draw (independent; do not subtract):\n'
    f'  signed genes {E1["tissue_cap_signed_median"]:.0f}; repeated genes {E1["tissue_cap_dup_gene_median"]:.0f} (range {E1["tissue_cap_dup_gene_range"][0]}–{E1["tissue_cap_dup_gene_range"][1]})\n'
    f'• oral identity test (E1): {E1["tissue_all"]["n"]-E1["tissue_all"]["eos"]}/{E1["tissue_all"]["n"]} draws capped\n'
    '→ truncated list; later ranks are not interpretable', '#fdedec', ec='#c0392b', fs=6.2)
arrow(86, 41.2, 80, 31.2, color='#1e8449'); arrow(74, 41.2, 26, 31.2, color='#c0392b')
ax.text(87.4, 35.6, 'terminates', color='#1e8449', fontsize=6.5, ha='left', va='center'); ax.text(43, 37.6, 'fails to terminate', color='#c0392b', fontsize=6.5, ha='center')
ax.text(50, 2.5, 'Termination failure occurs inside Stage 1 (the language model essentially never emits the stop token);\n'
        'Stage 2 is never reached with a complete ranked list. Nothing in the prompt template differs between the two cases;\n'
        'only the 1,000 gene names in "Source:" (and the derived Mean Global list) change.', ha='center', va='center', fontsize=6.5, style='italic')
save(fig, 'Fig1_pipeline_schematic')
