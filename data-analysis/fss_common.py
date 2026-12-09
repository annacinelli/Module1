"""Parametri, lettura dei dati e osservabili comuni alle due analisi FSS."""
import argparse
import gzip
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager

from blocking import blocking
from jackknife import blocked_jackknife

LS = (20, 40, 50, 60, 70, 80, 90, 100)
BETA_C = 0.4406867935
NTH = 10000
SAVE_EVERY = 10
EPSILON = 0.01
BASE = Path(__file__).resolve().parent.parent / 'results'
LABELS = {'abs_m': r'\langle |m|\rangle', 'e': r'\langle e\rangle',
          'chi': r'\chi', 'chi_prime': r"\chi'", 'C': 'C', 'U': 'U'}


def common_arguments(parser):
    """Opzioni condivise dai programmi di analisi."""
    parser.add_argument('--data-dir', type=Path, default=BASE / 'results-fss')
    parser.add_argument('--jobs', type=Path, help='Manifesto jobs.txt originale')
    parser.add_argument('--L', type=int, nargs='+', choices=LS, default=list(LS))
    parser.add_argument('--sweeps', type=int, default=10000000)
    parser.add_argument('--seed-base', type=int, default=300000)
    parser.add_argument('--min-blocks', type=int, default=50)


def load_jobs(args):
    """Ricostruisco la griglia completa nello stesso ordine del generatore C."""
    if args.sweeps < 10 or args.sweeps % 10 or args.seed_base < 0 or args.min_blocks < 2:
        raise ValueError('Parametri non validi')
    jobs = {}
    if args.jobs:
        for line in args.jobs.read_text().splitlines():
            if not line.strip() or line.lstrip().startswith('#'):
                continue
            L, beta, T, seed = line.split()
            key = (int(L), f'{float(beta):.10f}')
            if key in jobs:
                raise ValueError(f'Coppia duplicata nel manifesto: {key}')
            if int(T) < 10 or int(T) % 10:
                raise ValueError('Sweep non validi nel manifesto')
            jobs[key] = (int(T), int(seed))
    else:
        seed = args.seed_base
        for L in reversed(LS):
            grid = [BETA_C + (-1.0 + 2.0*i/39)/L for i in range(40)]
            grid.insert(20, BETA_C)
            for beta in grid:
                seed += 1
                jobs[L, f'{beta:.10f}'] = (args.sweeps, seed)
    return jobs


def read_run(path, L, beta, seed, sweeps):
    """Leggo una serie termalizzata e verifico metadati e completamento."""
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt') as f:
        head = dict(item.split('=', 1) for item in f.readline().lstrip('# ').split())
        expected = {'L': L, 'seed': seed, 'production_sweeps': sweeps,
                    'Nth': NTH, 'save_every': SAVE_EVERY}
        if any(int(head[key]) != val for key, val in expected.items()):
            raise ValueError('Metadati incompatibili')
        if not np.isclose(float(head['beta']), float(beta), rtol=0, atol=1e-11):
            raise ValueError('Beta incompatibile')
        if not np.isclose(float(head['epsilon']), EPSILON, rtol=0, atol=1e-12):
            raise ValueError('Epsilon incompatibile')
        footer = []

        def rows():
            for line in f:
                if line.startswith('#'):
                    if 'completed=' in line:
                        footer.append(line)
                else:
                    yield line

        data = np.loadtxt(rows(), ndmin=2)
    if not footer or 'completed=1' not in footer[-1].split():
        raise ValueError('Simulazione non completata')
    if data.shape != (sweeps // SAVE_EVERY, 3) or not np.isfinite(data).all():
        raise ValueError('Numero di misure o dati non validi')
    if (data[0, 0] != NTH + SAVE_EVERY or data[-1, 0] != NTH + sweeps
            or not np.all(np.diff(data[:, 0]) == SAVE_EVERY)):
        raise ValueError('Step non uniformi o termalizzazione incompatibile')
    # Nessuno scarto iniziale: la termalizzazione è già esclusa dal C.
    return data[:, 1].copy(), data[:, 2].copy()


def load_run(data_dir, L, beta, seed, sweeps):
    name = f'L{L}_beta{beta}'
    path = data_dir / name / f'{name}_seed{seed}.txt'
    if not path.exists():
        path = Path(str(path) + '.gz')
    return read_run(path, L, beta, seed, sweeps)


def primary_series(m, e):
    """Calcolo una sola volta le potenze delle serie temporali."""
    m2 = m*m
    return {'abs_m': np.abs(m), 'e': e, 'm2': m2, 'm4': m2*m2, 'e2': e*e}


def estimate(key, x, L, k):
    """Valore centrale ed errore sul campione formato dai blocchi completi."""
    if key in ('abs_m', 'e'):
        return blocking(x[key], k)
    if key == 'chi':
        mean, error = blocking(x['m2'], k)
        return L**2 * mean, L**2 * error
    if key == 'chi_prime':
        return blocked_jackknife([x['m2'], x['abs_m']], lambda a,b: L**2*(a-b*b), k)
    if key == 'C':
        return blocked_jackknife([x['e2'], x['e']], lambda a,b: L**2*(a-b*b), k)
    if key == 'U':
        return blocked_jackknife([x['m4'], x['m2']], lambda a,b: a/(b*b), k)
    raise ValueError(f'Osservabile sconosciuta: {key}')


def configure_plots():
    fonts = {f.name for f in font_manager.fontManager.ttflist}
    font = next(f for f in ('Palatino', 'TeX Gyre Pagella', 'DejaVu Serif') if f in fonts)
    plt.rcParams.update({'font.family': font, 'mathtext.fontset': 'stix',
                         'axes.labelsize': 21, 'xtick.labelsize': 18,
                         'ytick.labelsize': 18, 'legend.fontsize': 18})
