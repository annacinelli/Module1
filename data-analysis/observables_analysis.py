#!/usr/bin/env python3
"""Analisi definitiva FSS con dimensioni dei blocchi già determinate."""
import argparse
from pathlib import Path
import numpy as np
from fss_common import (BASE, LABELS, plt, common_arguments, load_jobs,
                        load_run, primary_series, estimate, configure_plots)

# ============================================================
# 1. LETTURA DELLE DIMENSIONI DEI BLOCCHI
# ============================================================

def read_block_sizes(path, sizes):
    """Tabella: L k_abs_m k_e k_chi k_chi_prime k_C k_U."""
    table = np.loadtxt(path, dtype=int, ndmin=2)
    if table.shape[1] != 7 or len(set(table[:, 0])) != len(table):
        raise ValueError('Tabella k: servono sette colonne e L distinti')
    result = {int(row[0]): dict(zip(LABELS, map(int, row[1:]))) for row in table}
    for L in sizes:
        if L not in result or min(result[L].values()) < 1:
            raise ValueError(f'Inserire i sei valori positivi di k per L={L}')
    return result


# ============================================================
# 2. CALCOLO DELLE OSSERVABILI
# ============================================================

def analyze(m, e, L, block_sizes, min_blocks):
    x = primary_series(m, e)
    values = []
    for key in LABELS:
        k = block_sizes[key]
        if len(m) // k < min_blocks:
            raise ValueError(f'{key}: troppo pochi blocchi per k={k}')
        mean, error = estimate(key, x, L, k)
        if not np.isfinite([mean, error]).all():
            raise ValueError(f'{key}: risultato non finito')
        values.extend((mean, error))
    return values


# ============================================================
# 3. PROGRAMMA PRINCIPALE
# ============================================================

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    common_arguments(parser)
    parser.add_argument('--k-file', type=Path,
                        default=Path(__file__).resolve().parent / 'block_sizes.txt')
    parser.add_argument('--out-dir', type=Path, default=BASE / 'analyzed_results')
    args = parser.parse_args()
    sizes = sorted(set(args.L))
    try:
        jobs = load_jobs(args)
        blocks = read_block_sizes(args.k_file, sizes)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
    args.out_dir.mkdir(parents=True, exist_ok=True)
    # Conservo una copia dei k effettivamente utilizzati.
    with (args.out_dir / 'block_sizes_used.txt').open('w') as f:
        f.write('# L ' + ' '.join(LABELS) + '\n')
        for L in sizes:
            f.write(str(L) + ' ' + ' '.join(str(v) for v in blocks[L].values()) + '\n')
    rows = []
    failures = []
    for L in sizes:
        cases = sorted((b, T, seed) for (side,b),(T,seed) in jobs.items() if side == L)
        if len(cases) != 41:
            failures.append(f'L={L}: {len(cases)} casi nel manifesto (attesi 41)')
        for beta, T, seed in cases:
            try:
                m, e = load_run(args.data_dir, L, beta, seed, T)
                values = analyze(m, e, L, blocks[L], args.min_blocks)
                rows.append([L, float(beta), *values])
                print(f'L={L} beta={beta}: completato', flush=True)
                del m, e
            except (OSError, ValueError, KeyError) as exc:
                msg = f'L={L} beta={beta}: {exc}'
                failures.append(msg)
                print(msg, flush=True)
    # Una tabella con una riga per coppia (L,beta) e due colonne per osservabile.
    header = 'L beta ' + ' '.join(f'{key} err_{key}' for key in LABELS)
    path = args.out_dir / 'observables.txt'
    np.savetxt(path, np.asarray(rows).reshape(-1, 14), header=header,
               fmt=['%d', '%.10f'] + ['%.12g']*12)
    (args.out_dir / 'missing.txt').write_text('\n'.join(failures))
    print(f'Risultati: {path} ({len(rows)} simulazioni valide)')
    return int(bool(failures))


if __name__ == '__main__':
    raise SystemExit(main())
