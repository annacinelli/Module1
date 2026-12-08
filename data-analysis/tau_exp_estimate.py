#!/usr/bin/env python3
"""Stima di tau_exp da |m|, scaling dinamico e controllo dell’autocorrelazione dell’energia."""

# ============================================================
# 1. LIBRERIE E PARAMETRI
# ============================================================

import argparse
from pathlib import Path
import re
import numpy as np
from scipy.fft import rfft, irfft, next_fast_len
from scipy.optimize import curve_fit
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager

# Ordine di lancio delle simulazioni, necessario per ricostruire i seed.
OLD_LS = (100, 80, 60, 50, 45, 40, 35, 30, 25, 20, 15, 10)
NEW_LS = (90, 70, 30, 25, 20, 15, 10)
# Insieme ordinato di tutte le dimensioni, senza duplicati.
LS = np.array(sorted(set(OLD_LS + NEW_LS)))
EPSILON = 0.01
BETA_C = 0.4406867935
FINAL_L = np.arange(20, 161, 20)
DT = 10  # unità di riferimento per il lag e le simulazioni definitive
# Intervalli di salvataggio diversi da 10 sweep.
STRIDES = {10: 1, 15: 2, 20: 3, 25: 5, 30: 5}

# ============================================================
# 2. AUTOCORRELAZIONE E LETTURA DELLE SERIE TEMPORALI
# ============================================================


def acf(x, lag):
    """Calcolo la correlazione connessa normalizzata mediante FFT."""
    # Correlazione connessa normalizzata, senza periodicità artificiale.
    x = np.asarray(x, dtype=float)
    n = len(x)
    if n <= 2*lag:
        raise ValueError('Serie troppo corta per il lag richiesto')
    # Centro la serie e aggiungo zeri per evitare la correlazione circolare.
    x = x - x.mean()
    size = next_fast_len(2*n-1)
    f = rfft(x, n=size)
    # Lo spettro di potenza permette di ottenere tutte le autocovarianze.
    power_spectrum = f.real**2 + f.imag**2
    del f
    c = irfft(power_spectrum, n=size)[:lag+1].copy()
    if c[0] <= 0:
        raise ValueError('Varianza nulla')
    # Impongo C(0) = 1.
    return c / c[0]

def read_run(path, discard, sweeps, L, seed, stride):
    """Leggo |m| ed energia da una singola simulazione completata."""
    # Verifico intestazione, completamento e numero di misure atteso.
    with path.open('rb') as f:
        header = f.readline().decode()
        f.seek(max(0,path.stat().st_size-4096))
        if b'completed=1' not in f.read():
            raise ValueError('File non completato')
    meta = dict(re.findall(r'(\w+)=([^\s]+)', header))
    total = int(meta['sweeps'])
    if (total != sweeps or int(meta['L']) != L or int(meta['seed']) != seed
            or not np.isclose(float(meta['epsilon']), EPSILON, rtol=0, atol=1e-12)
            or not np.isclose(float(meta['beta']), BETA_C, rtol=0, atol=1e-10)):
        raise ValueError('Metadati incompatibili con la simulazione richiesta')
    actual_stride = int(meta['save_every'])
    if actual_stride != stride:
        raise ValueError('Intervallo di salvataggio inatteso')
    stride = actual_stride
    data = np.loadtxt(path, usecols=(0,1,2), ndmin=2)
    if len(data)!=total//stride or not np.isfinite(data).all() or data[0,0]!=stride or not np.all(np.diff(data[:,0])==stride):
        raise ValueError('Serie incompleta o non uniforme')
    # Scarto tutte le misure con step <= Nth preliminare (in sweep).
    return np.abs(data[discard//stride:,1]), data[discard//stride:,2].copy()

# ============================================================
# 3. FIT ESPONENZIALE E LEGGE DI SCALING
# ============================================================


def exp_decay(t,A,tau):
    return A*np.exp(-t/tau)

def fit_exp(t,c,upper,lower):
    # Finestra contigua: primo attraversamento di upper, poi di lower.
    starts=np.flatnonzero(c[1:]<=upper)+1
    if not len(starts):
        raise ValueError('ACF non raggiunge la soglia superiore')
    i=starts[0]
    ends=np.flatnonzero(c[i:]<=lower)+i
    if not len(ends):
        raise ValueError('ACF non raggiunge la soglia inferiore: aumentare max-lag')
    j=ends[0]
    if j-i<5:
        raise ValueError('Meno di 5 lag nella finestra: usare salvataggi più frequenti')
    if not np.all(np.isfinite(c[i:j])) or np.any(c[i:j] <= 0):
        raise ValueError('Finestra esponenziale non valida')
    # Stima iniziale del tempo caratteristico dalla durata della finestra.
    tau_initial = max(t[1] - t[0], (t[j] - t[i]) / np.log(upper / lower))

    # Fit non pesato: A e tau sono entrambi parametri liberi.
    p, _ = curve_fit(
        exp_decay,
        t[i:j],
        c[i:j],
        p0=(1, tau_initial),
        bounds=([0, 1e-9], [np.inf, np.inf]),
        maxfev=10000,
    )
    return p[0],p[1],t[i],t[j-1]

def power(L,a,z):
    return a*L**z

# ============================================================
# 4. FUNZIONI GRAFICHE
# ============================================================


def save(fig,out,name):
    fig.tight_layout()
    fig.savefig(out/name,dpi=300,bbox_inches='tight')
    plt.close(fig)

def plot_acf(curves, times, args, out, ylabel, filename):
    """Rappresento ogni curva fino al proprio plateau vicino a zero."""
    styles = ['-', '--', '-.', ':']
    colors = plt.cm.viridis(np.linspace(.05, .9, len(LS)))
    # Dopo il primo arrivo vicino a zero mostro un plateau proporzionale
    # alla durata del decadimento (30% con plateau_factor=1.3).
    # Il taglio riguarda soltanto il grafico, non i dati o il fit.
    ends = {}
    for L, c in curves.items():
        hits = np.flatnonzero(c <= 0.02)
        ends[L] = min(int(np.ceil(args.plateau_factor * hits[0])), len(c)-1) if hits.size else len(c)-1
    plot_end = max((times[L][end] for L, end in ends.items()), default=args.max_lag*DT)
    if args.plot_max_lag is not None:
        plot_end = args.plot_max_lag*DT
    fig,ax=plt.subplots(figsize=(8,5.8))
    for k,L in enumerate(LS):
        if L not in curves:
            continue
        t = times[L]
        end = min(ends[L], int(plot_end // (t[1]-t[0])))
        ax.plot(t[:end+1],curves[L][:end+1],color=colors[k],ls=styles[k%4],label=f'$L={L}$')
    ax.set(xlabel=r'$t$ (sweeps)',ylabel=ylabel,xlim=(0,plot_end))
    ax.axhline(0,color='gray',lw=.8)
    if curves:
        ax.legend(ncol=2,frameon=False)
    save(fig,out,filename)
    print(f'Limite grafico {filename}: {plot_end} sweep')

# ============================================================
# 5. PROGRAMMA PRINCIPALE
# ============================================================


def main():
    # 5.1 Argomenti da terminale e percorsi.
    base=Path(__file__).resolve().parent
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--sweeps', type=int, default=10000000)
    p.add_argument('--seed-base', type=int, default=100000)
    p.add_argument('--extension-seed-base', type=int, default=200000)
    p.add_argument('--plateau-factor', type=float, default=1.3,
                   help='Fattore moltiplicativo del lag al primo arrivo vicino a zero')
    p.add_argument('--plot-max-lag', type=int, default=None,
                   help='Limite grafico in unità di 10 sweep; non modifica il fit')
    p.add_argument('--data-dir',type=Path,default=base.parent/'results'/'results-tau-exp-sweeps')
    p.add_argument('--out-dir',type=Path,default=base.parent/'results'/'tau_exp_analysis')
    p.add_argument('--discard-sweeps',type=int,default=0,help='Scarto preliminare comune in sweep (non misure)')
    p.add_argument('--max-lag',type=int,default=500,help='Lag massimo in unità di 10 sweep (comune a tutti i reticoli)' )
    p.add_argument('--upper',type=float,default=.7)
    p.add_argument('--lower',type=float,default=.1)
    p.add_argument('--lmin',type=int,default=10)
    p.add_argument('--factor',type=float,default=10.)
    args=p.parse_args()
    if not (
        args.sweeps > 0
        and args.sweeps % DT == 0
        and args.seed_base >= 0
        and args.extension_seed_base >= 0
        and np.isfinite(args.plateau_factor)
        and args.plateau_factor >= 1
        and (args.plot_max_lag is None or 0 < args.plot_max_lag <= args.max_lag)
        and args.sweeps // DT - args.discard_sweeps // DT > 2 * args.max_lag
        and 0 < args.lower < args.upper < 1
        and args.discard_sweeps >= 0
        and args.max_lag >= 5
        and args.factor > 0
        and args.lmin <= 60
    ):
        p.error('Parametri non validi')
    # 5.2 Cartella di output e stile dei grafici.
    out=args.out_dir/f'abs_m_only_scaling_epsilon{EPSILON:.8g}_sweeps{args.sweeps}_seed{args.seed_base}_extra{args.extension_seed_base}_variable_stride_discard{args.discard_sweeps}_lag{args.max_lag}_window{args.upper:g}-{args.lower:g}_Lmin{args.lmin}_k{args.factor:g}'
    out.mkdir(parents=True,exist_ok=True)
    fonts={f.name for f in font_manager.fontManager.ttflist}
    font=next(f for f in ('Palatino','TeX Gyre Pagella','DejaVu Serif') if f in fonts)
    plt.rcParams.update({'font.family':font,'mathtext.fontset':'stix','axes.labelsize':21,'xtick.labelsize':18,'ytick.labelsize':18,'legend.fontsize':18,'lines.linewidth':2})
    # 5.3 Analisi delle singole dimensioni del reticolo.
    times = {}
    rows=[]
    curves={}
    energy_curves={}
    missing=[]
    fit_points=[]
    for L in LS:
        folder=args.data_dir/f'L{L}_epsilon{EPSILON:.8g}'
        # Lo script Bash assegna i seed in ordine decrescente di L.
        # Seleziono esattamente una traiettoria per L, senza mediare vecchi run.
        stride = STRIDES.get(int(L), DT)
        seed = (args.extension_seed_base + NEW_LS.index(L) + 1
                if L in NEW_LS else args.seed_base + OLD_LS.index(L) + 1)
        lag = args.max_lag * DT // stride
        t = np.arange(lag + 1) * stride
        path = folder / f'L{L}_epsilon{EPSILON:.8g}_seed{seed}.txt'
        try:
            m_abs, e = read_run(path, args.discard_sweeps, args.sweeps, L, seed, stride)
            c = acf(m_abs, lag)
        except (ValueError, OSError, AttributeError, KeyError) as exc:
            print(f'Escluso {path.name}: {exc}')
            missing.append(L)
            continue
        curves[L] = c
        times[L] = t
        np.savetxt(out/f'acf_L{L}.txt',np.column_stack((t,c)),header='t_sweeps C_abs_m')
        # Energia: solo autocorrelazione, nessun fit esponenziale o di scaling.
        try:
            ce = acf(e, lag)
        except (ValueError, RuntimeError) as exc:
            print(f'L={L}: autocorrelazione energia non disponibile: {exc}')
        else:
            energy_curves[L] = ce
            np.savetxt(out/f'acf_e_L{L}.txt', np.column_stack((t,ce)), header='t_sweeps C_e')
        del m_abs, e
        try:
            A,tau,t0,t1=fit_exp(t,c,args.upper,args.lower)
        except (ValueError, RuntimeError) as exc:
            print(f'L={L}: {exc}')
            missing.append(L)
            continue
        # Una sola traiettoria: nessun errore standard tra repliche.
        se = np.nan
        rows.append((L, tau, se, A, t0, t1, 1))
        nfit = int((t1-t0)//stride + 1)
        fit_points.append((L, stride, nfit))
        print(f'L={L}: tau_abs_m={tau:.4g} sweep, finestra [{t0},{t1}], punti={nfit}, seed={seed}')
        if nfit < 10:
            print(f'ATTENZIONE: L={L}, meno di 10 punti nel fit.')
    # 5.4 Salvataggio delle stime locali e grafici delle autocorrelazioni.
    np.savetxt(out/'tau_exp_results.txt',np.array(rows).reshape(-1,7),header='L tau_sweeps replica_SE_sweeps A t_min t_max n_runs',fmt='%.10g')
    np.savetxt(out/'fit_points.txt', np.array(fit_points, dtype=int).reshape(-1,3), header='L save_every_sweeps n_fit_points', fmt='%d')
    plot_acf(curves, times, args, out, r'$C_{|m|}(t)$', 'acf_abs_m.png')
    plot_acf(energy_curves, times, args, out, r'$C_e(t)$', 'acf_e.png')
    if missing:
        print(f'ATTENZIONE: fit locali mancanti per L={list(map(int, missing))}. Uso solo i fit validi.')
    if len(rows) < 3:
        raise SystemExit('Fit globale non eseguito: servono almeno tre fit locali validi.')
    # 5.5 Fit globale di z: utilizzo esclusivamente i risultati di |m|.
    R=np.array(rows)
    L,tau,se=R[:,:3].T
    # Fit non lineare nello spazio originale. Con una sola traiettoria
    # per L il fit non e pesato; gli errori sono soltanto formali.
    def scaling(mask):
        weighted=np.all(np.isfinite(se[mask]) & (se[mask]>0))
        par,cov=curve_fit(power,L[mask],tau[mask],p0=(tau[0]/L[0]**2,2),bounds=([0,0],[np.inf,5]),sigma=se[mask] if weighted else None,absolute_sigma=weighted,maxfev=10000)
        return par,np.sqrt(np.diag(cov)),weighted
    mask=L>=args.lmin
    if np.count_nonzero(mask)<3:
        raise SystemExit('Fit globale: meno di tre punti validi dopo il taglio Lmin.')
    par,err,weighted=scaling(mask)
    a,z=par
    # Controllo della sensibilità del fit escludendo i reticoli più piccoli.
    sensitivity=[]
    for lmin in L[:-2]:
        pp,ee,ww=scaling(L>=lmin)
        sensitivity.append([lmin,*pp,*ee,int(ww)])
    np.savetxt(out/'scaling_abs_m_sensitivity.txt',sensitivity,header='Lmin a z formal_SE_a formal_SE_z weighted')
    # 5.6 Stima indicativa della termalizzazione per le simulazioni definitive.
    pred=power(FINAL_L,a,z)
    nth=DT*np.ceil(args.factor*pred/DT).astype(np.int64)
    np.savetxt(out/'thermalization_abs_m_candidate.txt',np.column_stack((FINAL_L,pred,nth,nth//DT)),header='L tau_abs_m_pred_sweeps Nth_candidate_sweeps Nth_candidate_saved; not a bound on global relaxation',fmt=['%d','%.8g','%d','%d'])
    msg=f'L_used = {L[mask].astype(int).tolist()}\nL_missing = {list(map(int, missing))}\na = {a:.9g}\nz = {z:.9g}\nformal_SE_a = {err[0]:.9g}\nformal_SE_z = {err[1]:.9g}\nweighted = {weighted}\nLmin = {args.lmin}\nNth_factor = {args.factor}\n'
    (out/'scaling_abs_m_fit.txt').write_text(msg)
    print(msg)
    # 5.7 Grafici della legge di scaling e della sua estrapolazione.
    for log in (False,True):
        fig,ax=plt.subplots(figsize=(7.5,5.8))
        ax.plot(L,tau,'o',mfc='white',label='Simulation')
        good=np.isfinite(se)&(se>0)
        if np.any(good):
            ax.errorbar(L[good],tau[good],yerr=se[good],fmt='none',capsize=3)
        xx=np.linspace(L[mask].min(),L.max(),300)
        ax.plot(xx,power(xx,a,z),label=rf'Fit: $z={z:.3f}$')
        if log:
            ax.set(xscale='log',yscale='log')
        ax.set(xlabel='$L$',ylabel=r'$\tau_{\mathrm{exp},|m|}$ (sweeps)')
        ax.legend()
        save(fig,out,'scaling_abs_m_log.png' if log else 'scaling_abs_m.png')
    fig,ax=plt.subplots(figsize=(8,5.8))
    xx=np.linspace(10,160,400)
    ax.plot(xx,power(xx,a,z),label='Scaling fit / extrapolation')
    ax.plot(L,tau,'o',label='Simulation')
    ax.plot(FINAL_L,pred,'x',label='Predicted values')
    ax.axvline(L.max(),color='gray',ls='--',lw=1)
    ax.set(xlabel='$L$',ylabel=r'$\tau_{\mathrm{exp},|m|}$ (sweeps)')
    ax.legend()
    save(fig,out,'scaling_abs_m_extrapolation.png')
    print('ATTENZIONE: tau_exp stimato da |m|; termalizzazione solo indicativa, non un limite sul rilassamento globale.')
    print(f'Risultati: {out}')

if __name__=='__main__':
    main()
