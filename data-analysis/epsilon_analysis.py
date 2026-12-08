#!/usr/bin/env python3

"""
epsilon_analysis.py

Studio della dipendenza delle autocorrelazioni da epsilon
alla temperatura critica del modello di Ising bidimensionale.

Calcolo le autocorrelazioni di realizzazioni indipendenti,
ne determino la media e il relativo errore standard.

Stimo inoltre i tempi di autocorrelazione integrati e
l'efficienza computazionale delle simulazioni.
"""


# ============================================================
# 1. LIBRERIE E PARAMETRI
# ============================================================

import argparse
import re
from pathlib import Path

import numpy as np

import matplotlib
matplotlib.use('Agg')

import matplotlib.pyplot as plt
from matplotlib import font_manager

from scipy.fft import rfft, irfft, next_fast_len


# Dimensioni del reticolo.
LS = (60, 80)

# Lag massimo per ciascuna dimensione, in unità di misure salvate.
MAX_LAG = {60: 150, 80: 200}

# Valori di epsilon da analizzare.
EPS = (0.5, 0.1, 0.01, 0.001)

# Osservabili e corrispondenti etichette dei grafici.
OBS = {
    'm':     r'$C_m(t)$',
    'abs_m': r'$C_{|m|}(t)$',
    'e':     r'$C_e(t)$'
}

# Colori associati ai quattro valori di epsilon.
COLORS = (
    '#440154',
    '#31688e',
    '#35b779',
    '#b8a600'
)

# Numero di sweep tra due misure consecutive.
SAVE_EVERY = 10


# ============================================================
# 2. FUNZIONI DI ANALISI STATISTICA
# ============================================================

# ------------------------------------------------------------
# 2.1 Funzione di autocorrelazione
# ------------------------------------------------------------

def autocorrelation(x, max_lag):

    """
    Calcolo la funzione di autocorrelazione normalizzata
    mediante la Fast Fourier Transform (FFT).

    Utilizzo lo zero padding per evitare correlazioni
    artificiali tra la fine e l'inizio della serie temporale.
    """

    # Sottraggo il valore medio dell'osservabile.
    x = x - x.mean()

    n = len(x)

    # Verifico che la serie temporale sia sufficientemente lunga.
    if n <= 2 * max_lag:
        raise ValueError(
            'Serie troppo corta rispetto al lag massimo'
        )

    # Dimensione ottimale della FFT, includendo lo zero padding.
    size = next_fast_len(2 * n - 1)

    # Calcolo la trasformata di Fourier.
    f = rfft(x, n=size)

    # Calcolo lo spettro di potenza |f|^2.
    power = f.real**2 + f.imag**2

    # Libero la memoria occupata dalla trasformata.
    del f

    # Mediante la trasformata inversa ottengo l'autocovarianza.
    # Mantengo soltanto i lag compresi tra 0 e max_lag.
    cov = irfft(power, n=size)[:max_lag + 1].copy()

    # Verifico che la varianza dell'osservabile non sia nulla.
    if cov[0] <= 0:
        raise ValueError('Varianza nulla')

    # Normalizzo imponendo C(0) = 1.
    return cov / cov[0]


# ------------------------------------------------------------
# 2.2 Tempo di autocorrelazione integrato
# ------------------------------------------------------------

def tau_window(c):

    """
    Stimo il tempo di autocorrelazione integrato secondo
    la convenzione:

        tau_int = 1/2 + somma C(t)

    Utilizzo una finestra autoconsistente:

        W >= 6 * tau_int(W)

    Restituisco il risultato in unità di sweep completi.
    """

    # Calcolo la somma cumulativa delle autocorrelazioni.
    sums = 0.5 + np.cumsum(c[1:])

    # Lag corrispondenti alle somme cumulative.
    idx = np.arange(1, len(c))

    # Individuo le finestre che soddisfano il criterio.
    good = np.flatnonzero(
        (sums > 0) & (idx >= 6 * sums)
    )

    # Se il lag massimo non è sufficiente per raggiungere
    # la finestra autoconsistente, non restituisco una stima.
    if not len(good):
        return np.nan

    # Utilizzo la prima finestra che soddisfa il criterio.
    tau = sums[good[0]]

    # Converto il risultato da misure salvate a sweep.
    return float(tau * SAVE_EVERY)


# ------------------------------------------------------------
# 2.3 Media ed errore standard
# ------------------------------------------------------------

def mean_sem(values):

    """
    Calcolo la media e il relativo errore standard
    a partire da realizzazioni indipendenti.
    """

    v = np.asarray(values)

    mean = v.mean(axis=0)

    # Numero di realizzazioni indipendenti.
    R = len(v)

    if R > 1:

        # Deviazione standard campionaria divisa per sqrt(R).
        sem = v.std(axis=0, ddof=1) / np.sqrt(R)

    else:

        # Con una sola realizzazione non posso stimare
        # l'errore standard mediante il confronto tra repliche.
        sem = np.full(v.shape[1:], np.nan)

    return mean, sem


# ============================================================
# 3. LETTURA DEI RISULTATI DELLE SIMULAZIONI
# ============================================================

# ------------------------------------------------------------
# 3.1 Lettura dei metadati
# ------------------------------------------------------------

def metadata(path):

    """
    Leggo l'intestazione e la parte finale del file dei dati.

    Estraggo:
        - numero totale di sweep;
        - intervallo di salvataggio;
        - seed;
        - tempo CPU medio per sweep.

    Verifico inoltre che la simulazione sia stata completata.
    """

    with path.open('rb') as f:

        # Prima riga: parametri della simulazione.
        head = f.readline().decode()

        # Ultimi byte: informazioni sul completamento e sui tempi.
        f.seek(max(0, path.stat().st_size - 4096))

        tail = f.read().decode()

    # Estraggo le informazioni nella forma chiave=valore.
    h = dict(re.findall(r'(\w+)=([^\s]+)', head))
    q = dict(re.findall(r'(\w+)=([^\s]+)', tail))

    # Escludo le simulazioni non completate.
    if q.get('completed') != '1':
        raise ValueError('Simulazione non completata')

    sweeps = int(h['sweeps'])
    stride = int(h['save_every'])
    seed = int(h['seed'])
    cpu = float(q['cpu_seconds_per_sweep'])

    return sweeps, stride, seed, cpu


# ------------------------------------------------------------
# 3.2 Lettura di una singola realizzazione
# ------------------------------------------------------------

def read_run(path, discard, max_lag, sweeps):

    """
    Leggo una singola serie temporale, verifico la validità
    dei dati e calcolo le autocorrelazioni di:

        m, |m|, e.

    Elaboro un solo file alla volta per limitare
    il consumo di memoria RAM.
    """

    # Leggo i parametri della simulazione.
    total, stride, seed, cpu = metadata(path)

    # Verifico che il file corrisponda allo studio richiesto.
    if total != sweeps or stride != SAVE_EVERY:

        raise ValueError(
            'Numero di sweep o intervallo di salvataggio '
            'diverso da quello richiesto'
        )

    # Leggo le tre colonne: step, magnetizzazione ed energia.
    data = np.loadtxt(
        path,
        comments='#',
        ndmin=2
    )

    # Numero atteso di misure.
    expected_rows = total // stride

    # Verifico le dimensioni e la validità numerica dei dati.
    if (
        data.shape != (expected_rows, 3)
        or not np.isfinite(data).all()
    ):

        raise ValueError(
            'Dimensioni dei dati errate o valori non finiti'
        )

    # Verifico che non siano presenti step mancanti.
    if (
        data[0, 0] != stride
        or not np.all(np.diff(data[:, 0]) == stride)
    ):

        raise ValueError('Step mancanti o non uniformi')

    # Scarto le misure iniziali associate alla termalizzazione.
    m = data[discard:, 1]
    e = data[discard:, 2]

    # Definisco le tre osservabili.
    observables = {
        'm': m,
        'abs_m': np.abs(m),
        'e': e
    }

    # Calcolo separatamente le autocorrelazioni.
    acf = {}

    for key, x in observables.items():

        acf[key] = autocorrelation(x, max_lag)

    return seed, cpu, acf


# ============================================================
# 4. IMPOSTAZIONI GRAFICHE
# ============================================================

def configure_plots():

    """
    Imposto lo stile utilizzato per tutti i grafici.
    """

    # Individuo i font disponibili sulla macchina.
    fonts = {
        f.name
        for f in font_manager.fontManager.ttflist
    }

    # Utilizzo Palatino, se disponibile.
    font = next(
        f for f in (
            'Palatino',
            'TeX Gyre Pagella',
            'DejaVu Serif'
        )
        if f in fonts
    )

    plt.rcParams.update({
        'font.family': font,
        'mathtext.fontset': 'stix',
        'axes.labelsize': 21,
        'xtick.labelsize': 18,
        'ytick.labelsize': 18,
        'legend.fontsize': 18
    })


# ============================================================
# 5. PROGRAMMA PRINCIPALE
# ============================================================

def main():

    # --------------------------------------------------------
    # 5.1 Definizione dei percorsi e degli argomenti
    # --------------------------------------------------------

    # Cartella principale dei risultati.
    base = (
        Path(__file__).resolve().parent.parent
        / 'results'
    )

    parser = argparse.ArgumentParser(
        description=(
            'Analisi delle autocorrelazioni '
            'di realizzazioni indipendenti'
        )
    )

    parser.add_argument(
        '--data-dir',
        type=Path,
        default=base / 'results-epsilon'
    )

    parser.add_argument(
        '--out-dir',
        type=Path,
        default=base / 'epsilon_analysis'
    )

    parser.add_argument(
        '--sweeps',
        type=int,
        default=10000000
    )

    parser.add_argument(
        '--seed-base',
        type=int,
        default=3000
    )

    parser.add_argument(
        '--replicas',
        type=int,
        default=5
    )

    parser.add_argument(
        '--max-lag',
        type=int,
        default=None,
        help='Lag massimo comune a tutte le dimensioni (opzionale)'
    )

    parser.add_argument(
        '--max-lag-60',
        type=int,
        default=MAX_LAG[60]
    )

    parser.add_argument(
        '--max-lag-80',
        type=int,
        default=MAX_LAG[80]
    )

    parser.add_argument(
        '--discard',
        type=int,
        default=1000,
        help=(
            'Misure iniziali da scartare '
            '(1 misura = 10 sweep)'
        )
    )

    args = parser.parse_args()

    # Imposto il lag massimo per ciascuna dimensione.
    max_lags = {60: args.max_lag_60, 80: args.max_lag_80}
    if args.max_lag is not None:
        max_lags = {L: args.max_lag for L in LS}

    # Verifico la validità dei parametri.
    if (
        min(args.sweeps, args.replicas, *max_lags.values()) < 1
        or args.discard < 0
        or args.seed_base < 0
        or args.sweeps % SAVE_EVERY != 0
    ):

        parser.error('Parametri non validi')


    # --------------------------------------------------------
    # 5.2 Preparazione della cartella di output
    # --------------------------------------------------------

    # Distinguo le analisi effettuate con parametri differenti.
    out = args.out_dir / (
        f'L60_80'
        f'_sweeps{args.sweeps}'
        f'_seed{args.seed_base}'
        f'_R{args.replicas}'
        f'_discard{args.discard}'
        f'_lag60_{max_lags[60]}_lag80_{max_lags[80]}'
    )

    out.mkdir(
        parents=True,
        exist_ok=True
    )

    configure_plots()

    # Liste utilizzate per salvare i risultati finali.
    missing = []
    summary = []
    individual = []


    # --------------------------------------------------------
    # 5.3 Analisi delle combinazioni di L ed epsilon
    # --------------------------------------------------------

    for i, L in enumerate(LS):

        # Stesso lag per tutte le osservabili e tutti gli epsilon a L fissato.
        max_lag = max_lags[L]
        lag = np.arange(max_lag + 1)

        # Risultati relativi alla dimensione L corrente.
        results = {}

        for j, eps in enumerate(EPS):

            name = f'L{L}_epsilon{eps:.3f}'

            # Realizzazioni valide per la coppia (L, epsilon).
            runs = []


            # ................................................
            # Lettura delle realizzazioni indipendenti
            # ................................................

            for r in range(args.replicas):

                # Ricostruisco il seed utilizzando lo stesso
                # ordine delle simulazioni dello script Bash.
                seed = (
                    args.seed_base
                    + len(LS) * len(EPS) * r
                    + len(EPS) * i
                    + j + 1
                )

                # Percorso del file associato alla realizzazione.
                path = (
                    args.data_dir
                    / name
                    / f'{name}_seed{seed}.txt'
                )

                try:

                    actual, cpu, acf = read_run(
                        path,
                        args.discard,
                        max_lag,
                        args.sweeps
                    )

                    # Controllo il seed e il tempo CPU.
                    if (
                        actual != seed
                        or not np.isfinite(cpu)
                        or cpu <= 0
                    ):

                        raise ValueError(
                            'Seed o tempo CPU non valido'
                        )

                    runs.append((seed, cpu, acf))

                except (ValueError, OSError, KeyError) as exc:

                    missing.append(str(path))

                    print(
                        f'Escluso {path.name}: {exc}',
                        flush=True
                    )

            # Passo alla combinazione successiva se non
            # è disponibile alcuna realizzazione valida.
            if not runs:
                continue


            # ................................................
            # Media delle autocorrelazioni
            # ................................................

            results[eps] = {}

            for key in OBS:

                # Raccolgo le autocorrelazioni delle repliche.
                curves = [
                    acf[key]
                    for _, _, acf in runs
                ]

                # Calcolo la media e il relativo errore standard.
                avg, sem = mean_sem(curves)

                results[eps][key] = (avg, sem)


            # ................................................
            # Salvataggio delle autocorrelazioni medie
            # ................................................

            columns = [
                lag,
                lag * SAVE_EVERY
            ]

            for key in OBS:

                avg, sem = results[eps][key]

                columns.extend([avg, sem])

            np.savetxt(
                out / f'acf_{name}.txt',
                np.column_stack(columns),
                header=(
                    'lag_saved lag_sweeps '
                    'C_m SEM_m '
                    'C_abs_m SEM_abs_m '
                    'C_e SEM_e; '
                    f'runs={len(runs)}'
                ),
                fmt='%.10g'
            )


            # ................................................
            # Tempi di autocorrelazione ed efficienza
            # ................................................

            for key in OBS:

                # Stimo tau_int per ciascuna realizzazione.
                tau = np.array([
                    tau_window(acf[key])
                    for _, _, acf in runs
                ])

                # Tempi CPU medi per sweep.
                cpu = np.array([
                    c for _, c, _ in runs
                ])

                # Costo CPU per misura indipendente:
                #
                # cost = 2 * tau_int * cpu_per_sweep
                #
                # tau_int è espresso in sweep completi.
                cost = 2 * tau * cpu


                # Salvo i risultati delle singole realizzazioni.
                for (seed, c, _), t, b in zip(
                    runs, tau, cost
                ):

                    individual.append(
                        f'{L}\t{eps:g}\t{key}\t{seed}\t'
                        f'{t:.10g}\t{c:.10g}\t{b:.10g}'
                    )


                # Calcolo media ed errore standard.
                tm, te = mean_sem(tau)
                cm, ce = mean_sem(cpu)
                bm, be = mean_sem(cost)

                summary.append(
                    f'{L}\t{eps:g}\t{key}\t{len(runs)}\t'
                    f'{tm:.10g}\t{te:.10g}\t'
                    f'{cm:.10g}\t{ce:.10g}\t'
                    f'{bm:.10g}\t{be:.10g}'
                )

            print(
                f'L={L}, epsilon={eps}: '
                f'{len(runs)}/{args.replicas} '
                'realizzazioni valide',
                flush=True
            )


        # ----------------------------------------------------
        # 5.4 Produzione dei grafici per la dimensione L
        # ----------------------------------------------------

        for key, label in OBS.items():

            if not results:
                continue

            fig, ax = plt.subplots(
                figsize=(8, 5.5)
            )

            for eps, color in zip(EPS, COLORS):

                if eps not in results:
                    continue

                avg, sem = results[eps][key]

                # Rappresento l'autocorrelazione media.
                ax.plot(
                    lag,
                    avg,
                    lw=2,
                    color=color,
                    label=rf'$\epsilon={eps:g}$'
                )

                # Rappresento l'errore standard mediante
                # una fascia colorata semitrasparente.
                if np.isfinite(sem).all():

                    ax.fill_between(
                        lag,
                        avg - sem,
                        avg + sem,
                        color=color,
                        alpha=0.20,
                        linewidth=0
                    )

            # Linea orizzontale corrispondente a C(t) = 0.
            ax.axhline(
                0,
                color='gray',
                lw=0.8
            )

            ax.set(
                xlabel=r'Lag $t$ (in saved measurements)',
                ylabel=label,
                xlim=(0, max_lag)
            )

            ax.legend(frameon=False)
            ax.grid(False)

            fig.tight_layout()

            fig.savefig(
                out / f'acf_{key}_L{L}.png',
                dpi=300
            )

            plt.close(fig)


    # --------------------------------------------------------
    # 5.5 Salvataggio dei risultati dell'efficienza
    # --------------------------------------------------------

    # Risultati medi per ogni coppia (L, epsilon).
    (out / 'efficiency.txt').write_text(
        '# L epsilon observable R '
        'tau_int_sweeps SEM_tau '
        'cpu_per_sweep SEM_cpu '
        'cpu_per_independent_sample SEM_cost\n'
        + '\n'.join(summary)
        + '\n'
    )

    # Risultati delle singole realizzazioni.
    (out / 'efficiency_replicas.txt').write_text(
        '# L epsilon observable seed '
        'tau_int_sweeps cpu_per_sweep '
        'cpu_per_independent_sample\n'
        + '\n'.join(individual)
        + '\n'
    )

    # Elenco delle simulazioni mancanti o non valide.
    (out / 'missing.txt').write_text(
        '\n'.join(missing)
    )


    # --------------------------------------------------------
    # 5.6 Riepilogo finale
    # --------------------------------------------------------

    print('Risultati:', out)

    if missing:

        print(
            f'ATTENZIONE: {len(missing)} repliche '
            'mancanti o non valide; analisi parziale.'
        )

    print(
        'Verificare termalizzazione e stabilità '
        'delle stime variando discard e lag.'
    )

    return int(bool(missing))


# ============================================================
# 6. ESECUZIONE DEL PROGRAMMA
# ============================================================

if __name__ == '__main__':

    raise SystemExit(main())
