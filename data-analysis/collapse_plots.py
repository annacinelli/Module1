#!/usr/bin/env python3
"""Collapse plot FSS con i valori critici esatti del modello di Ising 2D."""
import argparse
from pathlib import Path
import numpy as np
from fss_common import BASE, BETA_C, plt, configure_plots

# ============================================================
# 1. ESPONENTI CRITICI NOTI ANALITICAMENTE
# ============================================================

NU = 1.0
BETA_EXP = 1/8
GAMMA = 7/4

# Nome del grafico, colonna del valore centrale, potenza di L, etichetta.
# L'incertezza occupa la colonna immediatamente successiva.
OBSERVABLES = (
    ('abs_m', 2, BETA_EXP/NU, r'\langle |m|\rangle L^{\beta_{\rm exp}/\nu}'),
    ('chi', 6, -GAMMA/NU, r'\chi/L^{\gamma/\nu}'),
    ('chi_prime', 8, -GAMMA/NU, r"\chi'/L^{\gamma/\nu}"),
    ('U', 12, 0.0, r'U'),
)


# ============================================================
# 2. GRAFICI DI COLLASSO
# ============================================================

def plot_collapse(data, out_dir):
    """Riscalo le ascisse, le osservabili e le rispettive incertezze."""
    configure_plots()
    sizes = sorted(set(data[:, 0].astype(int)))
    colors = plt.get_cmap('viridis')(np.linspace(0.08, 0.9, len(sizes)))
    markers = ('o', 's', 'D', '^', 'v', '<', '>', 'P')

    for key, col, exponent, label in OBSERVABLES:
        fig, ax = plt.subplots(figsize=(8, 5.5))
        rows = []
        for i, (L, color) in enumerate(zip(sizes, colors)):
            arr = data[data[:, 0] == L]
            arr = arr[np.argsort(arr[:, 1])]

            # Variabile di scala e riscalamento verticale.
            x = (arr[:, 1] - BETA_C) * L**(1/NU)
            factor = L**exponent
            y = arr[:, col] * factor
            error = arr[:, col+1] * abs(factor)

            # Salvo anche i dati numerici riscalati.
            rows.extend(np.column_stack((arr[:, 0], arr[:, 1], x, y, error)))
            ax.errorbar(x, y, yerr=error, fmt=markers[i % len(markers)],
                        linestyle='none', ms=4, color=color, elinewidth=0.8,
                        capsize=1.5, label=rf'$L={L}$')

        # Il punto critico corrisponde a x=0 per ogni L.
        ax.axvline(0, color='0.25', lw=0.7, ls='--', zorder=0)
        ax.set(xlabel=r'$(\beta-\beta_c)L^{1/\nu}$', ylabel=rf'${label}$')
        ax.legend(frameon=False, ncol=2)
        ax.grid(False)
        fig.tight_layout()
        fig.savefig(out_dir / f'{key}_collapse.png', dpi=300)
        plt.close(fig)

        np.savetxt(out_dir / f'{key}_collapse.txt', np.asarray(rows),
                   header='L beta x scaled_observable scaled_stderr',
                   fmt=['%d', '%.10f', '%.12g', '%.12g', '%.12g'])


# ============================================================
# 3. PROGRAMMA PRINCIPALE
# ============================================================

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path,
                        default=BASE / 'analyzed_results' / 'observables.txt')
    parser.add_argument('--out-dir', type=Path, default=BASE / 'collapse_plots')
    args = parser.parse_args()

    data = np.loadtxt(args.input, ndmin=2)
    if data.shape[1] != 14 or not len(data) or not np.isfinite(data).all():
        parser.error('Tabella delle osservabili non valida o vuota')
    if np.any(data[:, 3::2] < 0) or np.any(data[:, 0] <= 0):
        parser.error('Incertezze negative o dimensioni non valide')
    if len(set(map(tuple, data[:, :2]))) != len(data):
        parser.error('Coppie (L,beta) duplicate')
    for L in sorted(set(data[:, 0])):
        if np.count_nonzero(data[:, 0] == L) != 41:
            print(f'ATTENZIONE: griglia incompleta per L={L:g}')

    args.out_dir.mkdir(parents=True, exist_ok=True)
    plot_collapse(data, args.out_dir)
    print('Grafici e dati riscalati:', args.out_dir)


if __name__ == '__main__':
    main()
