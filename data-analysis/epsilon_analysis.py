#!/usr/bin/env python3
# Analisi delle autocorrelazioni di realizzazioni indipendenti.
import argparse
import re
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from scipy.fft import rfft, irfft, next_fast_len

LS = (60, 80)
EPS = (0.5, 0.1, 0.01, 0.001)
OBS = {'m': r'$C_m(t)$', 'abs_m': r'$C_{|m|}(t)$', 'e': r'$C_e(t)$'}
COLORS = ('#440154', '#31688e', '#35b779', '#b8a600')


def autocorrelation(x, max_lag):
    # Zero padding: nessuna correlazione artificiale tra fine e inizio.
    x = x - x.mean()
    n = len(x)
    if n <= 2 * max_lag:
        raise ValueError('Serie troppo corta rispetto al lag massimo')
    size = next_fast_len(2*n-1)
    f = rfft(x, n=size)
    power = f.real**2 + f.imag**2
    del f
    cov = irfft(power, n=size)[:max_lag+1].copy()
    if cov[0] <= 0:
        raise ValueError('Varianza nulla')
    return cov / cov[0]


def metadata(path):
    with path.open('rb') as f:
        head = f.readline().decode()
        f.seek(max(0, path.stat().st_size-4096))
        tail = f.read().decode()
    h = dict(re.findall(r'(\w+)=([^\s]+)', head))
    q = dict(re.findall(r'(\w+)=([^\s]+)', tail))
    if q.get('completed') != '1':
        raise ValueError('Simulazione non completata')
    return int(h['sweeps']), int(h['save_every']), int(h['seed']), float(q['cpu_seconds_per_sweep'])


def read_run(path, discard, max_lag, sweeps):
    # Leggo un solo file alla volta e controllo la sequenza degli step.
    total, stride, seed, cpu = metadata(path)
    if total != sweeps or stride != 10:
        raise ValueError('Numero di sweep o intervallo di salvataggio diverso da quello richiesto')
    data = np.loadtxt(path, comments='#', ndmin=2)
    if data.shape != (total//stride, 3) or not np.isfinite(data).all():
        raise ValueError('Dimensioni dei dati errate o valori non finiti')
    if data[0,0] != stride or not np.all(np.diff(data[:,0]) == stride):
        raise ValueError('Step mancanti o non uniformi')
    m, e = data[discard:,1], data[discard:,2]
    return seed, cpu, {k: autocorrelation(x,max_lag) for k,x in [('m',m),('abs_m',np.abs(m)),('e',e)]}


def tau_window(c):
    # Convenzione 1/2 + somma C(k); finestra autoconsistente 6*tau.
    # Se non raggiunta, non restituisco una stima apparentemente precisa.
    sums = 0.5 + np.cumsum(c[1:])
    idx = np.arange(1,len(c))
    good = np.flatnonzero((sums > 0) & (idx >= 6*sums))
    if not len(good):
        return np.nan
    return float(sums[good[0]] * 10)  # in sweep


def mean_sem(values):
    v = np.asarray(values)
    return v.mean(axis=0), v.std(axis=0,ddof=1)/np.sqrt(len(v)) if len(v)>1 else np.full(v.shape[1:],np.nan)


def main():
    base = Path(__file__).resolve().parent.parent/'results'
    p = argparse.ArgumentParser(description='Media delle ACF di repliche indipendenti')
    p.add_argument('--data-dir',type=Path,default=base/'results-epsilon')
    p.add_argument('--out-dir',type=Path,default=base/'epsilon_analysis')
    p.add_argument('--sweeps',type=int,default=50000000)
    p.add_argument('--seed-base',type=int,default=2000)
    p.add_argument('--replicas',type=int,default=5)
    p.add_argument('--max-lag',type=int,default=5000)
    p.add_argument('--discard',type=int,default=10000,help='Misure iniziali da scartare (1 misura = 10 sweep)')
    args = p.parse_args()
    if min(args.sweeps,args.replicas,args.max_lag)<1 or args.discard<0 or args.seed_base<0 or args.sweeps%10:
        p.error('Parametri non validi')
    out = args.out_dir/f'L60_80_sweeps{args.sweeps}_seed{args.seed_base}_R{args.replicas}_discard{args.discard}_lag{args.max_lag}'
    out.mkdir(parents=True,exist_ok=True)
    lag = np.arange(args.max_lag+1)
    fonts = {f.name for f in font_manager.fontManager.ttflist}
    font = next(f for f in ('Palatino','TeX Gyre Pagella','DejaVu Serif') if f in fonts)
    plt.rcParams.update({'font.family':font,'mathtext.fontset':'stix','axes.labelsize':21,'xtick.labelsize':18,'ytick.labelsize':18,'legend.fontsize':18})
    missing = []
    summary = []
    individual = []
    for i,L in enumerate(LS):
        results = {}
        for j,eps in enumerate(EPS):
            name = f'L{L}_epsilon{eps:.3f}'
            runs = []
            # Stessi seed dello script Bash: escludo le vecchie simulazioni.
            for r in range(args.replicas):
                seed = args.seed_base + 8*r + 4*i + j + 1
                path = args.data_dir/name/f'{name}_seed{seed}.txt'
                try:
                    actual,cpu,acf = read_run(path,args.discard,args.max_lag,args.sweeps)
                    if actual != seed or not np.isfinite(cpu) or cpu <= 0:
                        raise ValueError('Seed o tempo CPU non valido')
                    runs.append((seed,cpu,acf))
                except (ValueError,OSError,KeyError) as exc:
                    missing.append(str(path))
                    print(f'Escluso {path.name}: {exc}',flush=True)
            if not runs:
                continue
            results[eps] = {key:mean_sem([a[key] for _,_,a in runs]) for key in OBS}
            np.savetxt(out/f'acf_{name}.txt',np.column_stack([lag,lag*10,*[col for key in OBS for col in results[eps][key]]]),header=f'lag_saved lag_sweeps C_m SEM_m C_abs_m SEM_abs_m C_e SEM_e; runs={len(runs)}',fmt='%.10g')
            for key in OBS:
                tau = np.array([tau_window(a[key]) for _,_,a in runs])
                cpu = np.array([c for _,c,_ in runs])
                cost = 2*tau*cpu
                for (seed,c,_),t,b in zip(runs,tau,cost):
                    individual.append(f'{L}\t{eps:g}\t{key}\t{seed}\t{t:.10g}\t{c:.10g}\t{b:.10g}')
                tm,te = mean_sem(tau)
                cm,ce = mean_sem(cpu)
                bm,be = mean_sem(cost)
                summary.append(f'{L}\t{eps:g}\t{key}\t{len(runs)}\t{tm:.10g}\t{te:.10g}\t{cm:.10g}\t{ce:.10g}\t{bm:.10g}\t{be:.10g}')
            print(f'L={L}, epsilon={eps}: {len(runs)}/{args.replicas} realizzazioni valide',flush=True)
        for key,label in OBS.items():
            if not results:
                continue
            fig,ax = plt.subplots(figsize=(8,5.5))
            for eps,color in zip(EPS,COLORS):
                if eps not in results:
                    continue
                avg,sem = results[eps][key]
                ax.plot(lag,avg,lw=2,color=color,label=rf'$\epsilon={eps:g}$')
                if np.isfinite(sem).all():
                    ax.fill_between(lag,avg-sem,avg+sem,color=color,alpha=.20,linewidth=0)
            ax.axhline(0,color='gray',lw=.8)
            ax.set(xlabel=r'Lag $t$ (in saved measurements)',ylabel=label,xlim=(0,args.max_lag))
            ax.legend(frameon=False); ax.grid(False)
            fig.tight_layout(); fig.savefig(out/f'acf_{key}_L{L}.png',dpi=300); plt.close(fig)
    (out/'efficiency.txt').write_text('# L epsilon observable R tau_int_sweeps SEM_tau cpu_per_sweep SEM_cpu cpu_per_independent_sample SEM_cost\n'+'\n'.join(summary)+'\n')
    (out/'efficiency_replicas.txt').write_text('# L epsilon observable seed tau_int_sweeps cpu_per_sweep cpu_per_independent_sample\n'+'\n'.join(individual)+'\n')
    (out/'missing.txt').write_text('\n'.join(missing))
    print('Risultati:',out)
    if missing:
        print(f'ATTENZIONE: {len(missing)} repliche mancanti o non valide; analisi parziale.')
    print('Verificare termalizzazione e stabilità delle stime variando discard e lag.')
    return int(bool(missing))

if __name__ == '__main__':
    raise SystemExit(main())
