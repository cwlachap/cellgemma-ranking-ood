"""Fig 8: rev(lambda*MDG + mean residual) vs measured reversal, decoder (11,923-gene) space and landmark-978 space.
Reads paper/data/lambda_sweep_both_spaces.csv (produced by bicr6/fullplate/lambda_sweep_both_spaces.py; needs the decoder, not run here)."""
import pandas as pd
from common import *
style(); d = pd.read_csv(PAPER / 'data/lambda_sweep_both_spaces.csv')
fig, ax = plt.subplots(figsize=(3.6, 2.8))
ax.plot(d['lambda'], d['rho_decoder_full'], 'o-', ms=3, color=C_CULT, label='Decoder space (521 signature genes)')
ax.plot(d['lambda'], d['rho_landmark978'], 's-', ms=3, color=C_ORAL, label='Landmark-978 (49 signature genes)')
ax.axhline(0.150, color='0.5', ls=':', lw=0.8); ax.text(1.0, 0.157, 'null p95 ≈ 0.15', ha='right', fontsize=6, color='0.4')
ax.axhline(0, color='0.8', lw=0.6)
ax.set_xlabel('λ (weight on MDG in λ·MDG + mean residual)'); ax.set_ylabel('Spearman ρ vs measured reversal (n = 119)')
ax.set_xlim(-0.02, 1.02); ax.legend(frameon=False, loc='upper right', bbox_to_anchor=(1.0, 0.82))
save(fig, 'Fig8_lambda_sweep_both_spaces')
