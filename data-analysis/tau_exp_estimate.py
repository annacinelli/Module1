#!/usr/bin/env python3
"""Stima di tau_exp dalla magnetizzazione e fit dello scaling dinamico."""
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

LS = np.arange(10, 51, 5)
FINAL_L = np.arange(20, 161, 20)
DT = 10  # sweep completi fra due misure

def acf(x, lag):
    # Correlazione connessa normalizzata, senza periodicità artificiale.
    x = np.asarray(x, dtype=float) - np.mean(x)
    n = len(x)
    if n <= 2*lag:
        raise ValueError('Serie troppo corta per il lag richiesto')
    size = next_fast_len(2*n-1)
    f = rfft(x, n=size)
    c = irfft(f*f.conj(), n=size)[:lag+1].copy()
    if c[0] <= 0:
        raise ValueError('Varianza nulla')
    return c/c[0]

def read_run(path, discard):
    # Verifico intestazione, completamento e numero di misure atteso.
    with path.open('rb') as f:
        header = f.readline().decode()
        f.seek(max(0,path.stat().st_size-4096))
        if b'completed=1' not in f.read():
            raise ValueError('File non completato')
    total = int(re.search(r'\bsweeps=(\d+)',header).group(1))
    if int(re.search(r'\bsave_every=(\d+)',header).group(1)) != DT:
        raise ValueError('Intervallo di salvataggio inatteso')
    data = np.loadtxt(path, usecols=(0,1), ndmin=2)
    if len(data)!=total//DT or not np.isfinite(data).all() or data[0,0]!=DT or not np.all(np.diff(data[:,0])==DT):
        raise ValueError('Serie incompleta o non uniforme')
    # Scarto tutte le misure con step <= Nth preliminare (in sweep).
    return data[discard//DT:,1].copy()

def exp_decay(t,A,tau):
    return A*np.exp(-t/tau)

def fit_exp(t,c,upper,lower):
    # Finestra contigua: primo attraversamento di upper, poi di lower.
    starts=np.flatnonzero(c[1:]<=upper)+1
    if not len(starts): raise ValueError('ACF non raggiunge la soglia superiore')
    i=starts[0]
    ends=np.flatnonzero(c[i:]<=lower)+i
    if not len(ends): raise ValueError('ACF non raggiunge la soglia inferiore: aumentare max-lag')
    j=ends[0]
    if j-i<5: raise ValueError('Meno di 5 lag nella finestra: usare salvataggi più frequenti')
    p,_=curve_fit(exp_decay,t[i:j],c[i:j],p0=(1,max(DT,(t[j]-t[i])/np.log(upper/lower))),bounds=([0,1e-9],[np.inf,np.inf]),maxfev=10000)
    return p[0],p[1],t[i],t[j-1]

def power(L,a,z): return a*L**z

def save(fig,out,name):
    fig.tight_layout(); fig.savefig(out/name,dpi=300,bbox_inches='tight'); plt.close(fig)

def main():
    base=Path(__file__).resolve().parent
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('epsilon',type=float)
    p.add_argument('--data-dir',type=Path,default=base.parent/'results'/'results-tau-exp-sweeps')
    p.add_argument('--out-dir',type=Path,default=base.parent/'results'/'tau_exp_analysis')
    p.add_argument('--discard-sweeps',type=int,default=100000,help='Scarto preliminare comune in sweep (non misure)')
    p.add_argument('--max-lag',type=int,default=5000,help='Lag massimo in misure salvate')
    p.add_argument('--upper',type=float,default=.7)
    p.add_argument('--lower',type=float,default=.1)
    p.add_argument('--lmin',type=int,default=10)
    p.add_argument('--factor',type=float,default=10.)
    args=p.parse_args()
    if not (0<args.epsilon<1 and 0<args.lower<args.upper<1 and args.discard_sweeps>=0 and args.max_lag>=5 and args.factor>0 and args.lmin<=40): p.error('Parametri non validi')
    out=args.out_dir/f'epsilon{args.epsilon:.8g}_discard{args.discard_sweeps}_lag{args.max_lag}_window{args.upper:g}-{args.lower:g}_Lmin{args.lmin}_k{args.factor:g}'
    out.mkdir(parents=True,exist_ok=True)
    fonts={f.name for f in font_manager.fontManager.ttflist}
    font=next(f for f in ('Palatino','TeX Gyre Pagella','DejaVu Serif') if f in fonts)
    plt.rcParams.update({'font.family':font,'mathtext.fontset':'stix','axes.labelsize':21,'xtick.labelsize':18,'ytick.labelsize':18,'legend.fontsize':14,'lines.linewidth':2})
    t=np.arange(args.max_lag+1)*DT
    rows=[]; curves={}; missing=[]
    for L in LS:
        folder=args.data_dir/f'L{L}_epsilon{args.epsilon:.8g}'
        paths=sorted(folder.glob(f'L{L}_epsilon{args.epsilon:.8g}_seed*.txt'))
        runs=[]; taus=[]
        for path in paths:
            try:
                c=acf(read_run(path,args.discard_sweeps),args.max_lag)
                runs.append(c)
                try: taus.append(fit_exp(t,c,args.upper,args.lower)[1])
                except ValueError as exc: print(f'Fit replica {path.name}: {exc}')
            except (ValueError,OSError,AttributeError) as exc: print(f'Escluso {path.name}: {exc}')
        if not runs:
            missing.append(L); continue
        c=np.mean(runs,axis=0); curves[L]=c
        np.savetxt(out/f'acf_L{L}.txt',np.column_stack((t,c)),header='t_sweeps C_m')
        try: A,tau,t0,t1=fit_exp(t,c,args.upper,args.lower)
        except ValueError as exc:
            print(f'L={L}: {exc}'); missing.append(L); continue
        # Errore tra repliche indipendenti, non dalla covarianza ingenua del fit ACF.
        se=np.std(taus,ddof=1)/np.sqrt(len(taus)) if len(taus)>1 and len(taus)==len(runs) else np.nan
        rows.append((L,tau,se,A,t0,t1,len(runs)))
        print(f'L={L}: tau={tau:.4g} sweep, finestra [{t0},{t1}], repliche={len(runs)}')
    np.savetxt(out/'tau_exp_results.txt',np.array(rows).reshape(-1,7),header='L tau_sweeps replica_SE_sweeps A t_min t_max n_runs',fmt='%.10g')
    styles=['-','--','-.',':']
    colors=plt.cm.viridis(np.linspace(.05,.9,len(LS)))
    for log in (False,True):
        fig,ax=plt.subplots(figsize=(8,5.8))
        for k,L in enumerate(LS):
            if L not in curves: continue
            c=curves[L]; mask=(c>0) if log else np.ones(len(c),bool)
            ax.plot(t,np.where(mask,c,np.nan),color=colors[k],ls=styles[k%4],label=f'$L={L}$')
            if log:
                for r in rows:
                    if r[0]==L:
                        q=(t>=r[4])&(t<=r[5]); ax.plot(t[q],exp_decay(t[q],r[3],r[1]),color=colors[k],lw=3,alpha=.55)
        ax.set(xlabel=r'$t$ (sweeps)',ylabel=r'$C_m(t)$',xlim=(0,t[-1]))
        if log: ax.set_yscale('log'); ax.set_ylim(.01,1.05)
        else: ax.axhline(0,color='gray',lw=.8)
        if curves: ax.legend(ncol=2)
        save(fig,out,'acf_m_log.png' if log else 'acf_m.png')
    if missing:
        raise SystemExit(f'Fit globale non eseguito: mancano fit validi per L={missing}. Grafici e dati parziali salvati in {out}')
    R=np.array(rows); L,tau,se=R[:,:3].T
    # Fit non lineare nello spazio originale, pesato solo se tutti gli errori sono disponibili.
    def scaling(mask):
        weighted=np.all(np.isfinite(se[mask]) & (se[mask]>0))
        par,cov=curve_fit(power,L[mask],tau[mask],p0=(tau[0]/L[0]**2,2),bounds=([0,0],[np.inf,5]),sigma=se[mask] if weighted else None,absolute_sigma=weighted,maxfev=10000)
        return par,np.sqrt(np.diag(cov)),weighted
    mask=L>=args.lmin; par,err,weighted=scaling(mask); a,z=par
    # Controllo della sensibilità del fit escludendo i reticoli più piccoli.
    sensitivity=[]
    for lmin in LS[:-2]:
        pp,ee,ww=scaling(L>=lmin); sensitivity.append([lmin,*pp,*ee,int(ww)])
    np.savetxt(out/'scaling_sensitivity.txt',sensitivity,header='Lmin a z formal_SE_a formal_SE_z weighted')
    pred=power(FINAL_L,a,z); nth=DT*np.ceil(args.factor*pred/DT).astype(np.int64)
    np.savetxt(out/'thermalization.txt',np.column_stack((FINAL_L,pred,nth,nth//DT)),header='L tau_pred_sweeps Nth_sweeps Nth_saved',fmt=['%d','%.8g','%d','%d'])
    msg=f'a = {a:.9g}\nz = {z:.9g}\nformal_SE_a = {err[0]:.9g}\nformal_SE_z = {err[1]:.9g}\nweighted = {weighted}\nLmin = {args.lmin}\nNth_factor = {args.factor}\n'
    (out/'scaling_fit.txt').write_text(msg); print(msg)
    for log in (False,True):
        fig,ax=plt.subplots(figsize=(7.5,5.8))
        ax.plot(L,tau,'o',mfc='white',label='Simulation')
        good=np.isfinite(se)&(se>0)
        if np.any(good): ax.errorbar(L[good],tau[good],yerr=se[good],fmt='none',capsize=3)
        xx=np.linspace(L[mask].min(),50,300); ax.plot(xx,power(xx,a,z),label=rf'Fit: $z={z:.3f}$')
        if log: ax.set(xscale='log',yscale='log')
        ax.set(xlabel='$L$',ylabel=r'$\tau_{\mathrm{exp}}$ (sweeps)'); ax.legend(); save(fig,out,'scaling_log.png' if log else 'scaling.png')
    fig,ax=plt.subplots(figsize=(8,5.8)); xx=np.linspace(10,160,400)
    ax.plot(xx,power(xx,a,z),label='Scaling fit / extrapolation'); ax.plot(L,tau,'o',label='Simulation'); ax.plot(FINAL_L,pred,'x',label='Predicted values'); ax.axvline(50,color='gray',ls='--',lw=1)
    ax.set(xlabel='$L$',ylabel=r'$\tau_{\mathrm{exp}}$ (sweeps)'); ax.legend(); save(fig,out,'scaling_extrapolation.png')
    print(f'Risultati: {out}')

if __name__=='__main__': main()
