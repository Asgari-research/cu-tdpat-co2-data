"""Replay isosteres from stored temperature-specific coefficients; not a fresh MATLAB optimization."""
from pathlib import Path
import argparse,json
import numpy as np,pandas as pd
from scipy.optimize import brentq
R=8.3144598
root=Path(__file__).resolve().parents[1]
a=argparse.ArgumentParser();a.add_argument('--out',type=Path,required=True); args=a.parse_args();out=args.out;out.mkdir(parents=True,exist_ok=True)
f=root/'data/figure_02/fitting';base=root/'data/figure_02';raw=pd.read_csv(next(base.glob('isotherms/panel_a_experimental_adsorption*'))); temps=np.array([278,288,298]);pars=[]; matches=[]
for t in temps:
    x=pd.read_csv(f/f'fit_isotherm_{t}K.csv',header=None).iloc[:,:2].dropna().to_numpy()[1:];x[:,0]/=100
    y=raw[raw.temperature_K==t][['pressure_bar','uptake_mmol_g']].to_numpy(); err=np.abs(x[:,None,:]-y[None,:,:]).max(axis=2); matches.append(dict(temperature_K=int(t),workbook_nonzero_rows=len(x),instrument_rows=len(y),max_nearest_error=float(err.min(axis=1).max()),max_reverse_error=float(err.min(axis=0).max()),unique_workbook_rows=len(np.unique(x,axis=0))))
    pars.append(pd.read_csv(f/f'tsl_coefficients_{t}K.csv').iloc[0].to_numpy().reshape(3,2))
pars=np.array(pars); fits=[]
for i in range(3):
    m,c=np.polyfit(1/temps,np.log(pars[:,i,1]),1); fits.append(dict(component=i+1,H_kJ_mol=m*R/1000,S_Pa_convention_J_mol_K=c*R,b0_Pa_inverse=np.exp(c),qsat_288K=pars[1,i,0]))
ref=pd.read_csv(base/'raw/isosteric_heat_source.csv').to_numpy();target=pd.read_csv(next(base.glob('isosteric_heat/*.csv'))).iloc[:,:2].to_numpy(); pressures=np.empty((len(ref),3))
for j,p in enumerate(pars):
    # monotonically increasing q(p); use vectorized bisection to recover unique positive root
    lo=np.zeros(len(ref));hi=np.full(len(ref),1e7)
    for _ in range(80):
        mid=(lo+hi)/2; z=mid[:,None]*p[:,1]; q=(p[:,0]*z/(1+z)).sum(axis=1);lo=np.where(q<ref[:,0],mid,lo);hi=np.where(q>=ref[:,0],mid,hi)
    pressures[:,j]=(lo+hi)/2
x=1/temps; slope=(np.log(pressures)@(x-x.mean()))/np.sum((x-x.mean())**2); Q=-R*slope/1000
pd.DataFrame(matches).to_csv(out/'isotherm_source_match.csv',index=False);pd.DataFrame(fits).to_csv(out/'recovered_parameters.csv',index=False)
pd.DataFrame(dict(loading_mmol_g=ref[:,0],Qst_archived=ref[:,1],Qst_recomputed=Q,error=Q-ref[:,1],p278_Pa=pressures[:,0],p288_Pa=pressures[:,1],p298_Pa=pressures[:,2])).to_csv(out/'isostere_replay.csv',index=False)
summary=dict(rows=len(ref),max_abs_Q_error=float(np.max(abs(Q-ref[:,1]))),max_abs_final_table_error=float(np.max(abs(ref-target))),method='Stored per-temperature TSL coefficients; positive root; OLS ln(p) vs 1/T. No refit.',temperature_K=temps.tolist())
(out/'summary.json').write_text(json.dumps(summary,indent=2));print(summary);assert summary['max_abs_Q_error']<1e-7 and summary['max_abs_final_table_error']<1e-10
