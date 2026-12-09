#!/usr/bin/env python3
"""Grafici delle osservabili termodinamiche in funzione di beta."""
import argparse
from pathlib import Path
import numpy as np
from fss_common import BASE, BETA_C, LABELS, plt, configure_plots


def spontaneous_magnetization(beta):
    """Soluzione esatta nel limite termodinamico, J=1 e h=0."""
    beta = np.asarray(beta, dtype=float)
    result = np.zeros_like(beta)
    critical = 0.5 * np.log1p(np.sqrt(2.0))
    ordered = beta > critical
    result[ordered] = np.maximum(0, 1 - np.sinh(2*beta[ordered])**(-4))**(1/8)
    return result


def plot_observables(data, out_dir):
    """Sei figure con barre d'errore, linea critica e curva analitica di m0."""
    configure_plots()
    sizes = sorted(set(data[:, 0].astype(int)))
    colors = plt.get_cmap('viridis')(np.linspace(0.08, 0.9, len(sizes)))
    for j, (key, label) in enumerate(LABELS.items()):
        fig, ax = plt.subplots(figsize=(8, 5.5))
        for L, color in zip(sizes, colors):
            arr = data[data[:, 0] == L]
            arr = arr[np.argsort(arr[:, 1])]
            ax.errorbar(arr[:, 1], arr[:, 2+2*j], yerr=arr[:, 3+2*j],
                        fmt='o-', ms=3, lw=2, elinewidth=0.8, capsize=2,
                        color=color, label=rf'$L={L}$')
        if key == 'abs_m':
            # Inserisco il punto critico esatto per rappresentare la cuspide.
            beta = np.unique(np.r_[np.linspace(data[:,1].min(), data[:,1].max(), 4000),
                                   0.5*np.log1p(np.sqrt(2.0))])
            ax.plot(beta, spontaneous_magnetization(beta), color='#D14859', lw=2,
                    label=r'$m_0(\beta)$')
        ax.axvline(BETA_C, color='0.25', lw=0.7, ls='--', zorder=0)
        ax.set(xlabel=r'$\beta$', ylabel=rf'${label}$')
        ax.ticklabel_format(axis='x', style='plain', useOffset=False)
        ax.legend(frameon=False, ncol=2)
        ax.grid(False)
        fig.tight_layout()
        fig.savefig(out_dir / f'{key}_vs_beta.png', dpi=300)
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, default=BASE / 'analyzed_results' / 'observables.txt')
    parser.add_argument('--out-dir', type=Path, default=BASE / 'fss_plots')
    args = parser.parse_args()
    data = np.loadtxt(args.input, ndmin=2)
    if data.shape[1] != 14 or not len(data) or not np.isfinite(data).all():
        parser.error('Tabella delle osservabili non valida o vuota')
    if np.any(data[:,3::2] < 0):
        parser.error('Incertezze negative')
    args.out_dir.mkdir(parents=True, exist_ok=True)
    plot_observables(data, args.out_dir)
    print('Grafici:', args.out_dir)


if __name__ == '__main__':
    raise SystemExit(main())
