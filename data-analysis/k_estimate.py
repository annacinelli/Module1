#!/usr/bin/env python3
"""Scansione della taglia dei blocchi per le sei osservabili FSS."""
import argparse
from pathlib import Path
import numpy as np
from fss_common import (BASE, BETA_C, LABELS, plt, common_arguments, load_jobs,
                        load_run, primary_series, estimate, configure_plots)

# ============================================================
# 1. SCANSIONE DELLE DIMENSIONI DEI BLOCCHI
# ============================================================

def scan(m, e, L, ks):
    """Per ogni k calcolo valore centrale ed errore delle sei osservabili."""
    x = primary_series(m, e)
    result = {key: [] for key in LABELS}
    for k in ks:
        M = len(m) // k
        for key in LABELS:
            mean, error = estimate(key, x, L, k)
            result[key].append((k, M, mean, error))
    return {key: np.asarray(rows) for key, rows in result.items()}


# ============================================================
# 2. GRAFICI DEI PLATEAU
# ============================================================

def plot_curves(L, curves, out_dir):
    """Un grafico per osservabile, con le tre temperature inverse."""
    styles = [('min', '#2877B8', r'$\beta_{\min}$'),
              ('c', '#D14859', r'$\beta_c$'),
              ('max', '#31956A', r'$\beta_{\max}$')]
    for key, label in LABELS.items():
        fig, ax = plt.subplots(figsize=(8, 5.5))
        for tag, color, legend in styles:
            if tag in curves:
                arr = curves[tag][key]
                ax.plot(arr[:, 0], arr[:, 3], lw=2, color=color, label=legend)
        ax.set(xscale='log', xlabel=r'Block size $k$ (saved measurements)',
               ylabel=rf'$\sigma_{{{label}}}(k)$')
        ax.legend(frameon=False)
        ax.grid(False)
        fig.tight_layout()
        fig.savefig(out_dir / f'L{L}_{key}.png', dpi=300)
        plt.close(fig)


# ============================================================
# 3. PROGRAMMA PRINCIPALE
# ============================================================

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    common_arguments(parser)
    parser.add_argument('--out-dir', type=Path, default=BASE / 'blocking_analysis')
    parser.add_argument('--k-max', type=int, default=20000)
    parser.add_argument('--points', type=int, default=100)
    args = parser.parse_args()
    if args.k_max < 1 or args.points < 2:
        parser.error('Parametri della scansione non validi')
    try:
        jobs = load_jobs(args)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
    configure_plots()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    failures = []

    # Per ogni L considero gli estremi della griglia e beta_c.
    for L in sorted(set(args.L)):
        curves = {}
        temperatures = [('min', BETA_C - 1/L), ('c', BETA_C),
                        ('max', BETA_C + 1/L)]
        for tag, beta in temperatures:
            b = f'{beta:.10f}'
            try:
                T, seed = jobs[L, b]
                m, e = load_run(args.data_dir, L, b, seed, T)
                # Mantengo almeno min_blocks blocchi indipendentemente da k.
                upper = min(args.k_max, len(m) // args.min_blocks)
                if upper < 1:
                    raise ValueError('Campione troppo corto')
                ks = np.unique(np.rint(np.geomspace(1, upper, args.points)).astype(int))
                curves[tag] = scan(m, e, L, ks)
                for key, arr in curves[tag].items():
                    np.savetxt(args.out_dir / f'L{L}_{tag}_{key}.txt', arr,
                               header=f'L={L} beta={b} seed={seed}\nk M mean stderr',
                               fmt=['%d', '%d', '%.12g', '%.12g'])
                print(f'L={L} beta={b}: completato', flush=True)
                del m, e
            except (OSError, ValueError, KeyError) as exc:
                msg = f'L={L} beta={b}: {exc}'
                failures.append(msg)
                print(msg, flush=True)
        if curves:
            plot_curves(L, curves, args.out_dir)
    (args.out_dir / 'missing.txt').write_text('\n'.join(failures))
    print('Risultati:', args.out_dir)
    return int(bool(failures))


if __name__ == '__main__':
    raise SystemExit(main())
