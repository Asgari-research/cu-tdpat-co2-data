"""Replay the adsorption curves from measured instrument points and saved TSL parameters.
The common temperature-dependent model is the one used in Figure 2; the three
individual temperature fits are the input to the isostere calculation.
"""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
ROOT=Path(__file__).resolve().parents[1]
BASE=ROOT/'data/figure_02'
TEMPS=(278,288,298,308)
COLORS=('#196A9A','#328779','#AC7536','#9A526D')
R=8.31446261815324

def read_adsorption(T):
    rows=[]; active=False
    for line in (BASE/'raw'/f'CO2_{T}K.csv').read_text(errors='replace').splitlines():
        line=line.strip()
        if line=='ADS':active=True;continue
        if line=='DES':break
        if active and line and line[0].isdigit():
            fields=line.split(',')
            if len(fields)>=7:rows.append((float(fields[2])/100,float(fields[6])*1000))
    return np.array(rows)

def langmuir(p,qs,b):
    z=np.asarray(p)[:,None]*b
    return (qs*z/(1+z)).sum(axis=1)

def run(out):
    out.mkdir(parents=True,exist_ok=True)
    params=pd.read_csv(BASE/'raw/thermodynamic_parameters_source.csv')
    # Use the exact rounded model parameters printed in Figure 2 and SI.
    # The reference model table also records the affinity at each temperature.
    ref=pd.read_csv(BASE/'isotherms/global_TSL_model_parameters_by_temperature.csv')
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.linewidth':.8,'pdf.fonttype':42,'savefig.dpi':300})
    fig,axs=plt.subplots(2,2,figsize=(7.5,5.8),sharex=True,layout='constrained')
    fig2,ax2=plt.subplots(figsize=(6.4,4.0),layout='constrained')
    points=[];curves=[];quality=[]
    for k,(T,c,ax) in enumerate(zip(TEMPS,COLORS,axs.flat)):
        xy=read_adsorption(T)
        stored=pd.read_csv(BASE/'isotherms/panel_a_experimental_adsorption.csv').query('temperature_K==@T')[['pressure_bar','uptake_mmol_g']].to_numpy()
        np.testing.assert_allclose(xy,stored,rtol=0,atol=1e-12)
        p=np.unique(np.r_[0,np.linspace(0,xy[:,0].max(),1001),np.linspace(0,.15,401)])
        p=p[p<=xy[:,0].max()]
        v=ref.query('temperature_K==@T');qs=v.qsat_mmol_g.to_numpy();b=1e5*np.exp(v.deltaS_ads_J_mol_K.to_numpy()/R+1000*v.minus_deltaH_ads_kJ_mol.to_numpy()/(R*T))
        np.testing.assert_allclose(b,v.b_bar_minus1.to_numpy(),rtol=1e-12)
        common=langmuir(p,qs,b); at_meas=langmuir(xy[:,0],qs,b)
        rmse=float(np.sqrt(np.mean((xy[:,1]-at_meas)**2))); r2=1-np.sum((xy[:,1]-at_meas)**2)/np.sum((xy[:,1]-xy[:,1].mean())**2)
        quality.append({'temperature_K':T,'common_model_rmse_mmol_g':rmse,'common_model_R2':r2})
        individual=np.full_like(p,np.nan)
        if T<308:
            fit=pd.read_csv(BASE/'fitting'/f'tsl_coefficients_{T}K.csv').iloc[0].to_numpy().reshape(3,2)
            individual=langmuir(p,fit[:,0],fit[:,1]*1e5)
            ax.plot(p,individual,color='#555555',lw=1.6,ls='--',label='Individual TSL fit',zorder=2)
        ax.plot(p,common,color=c,lw=2.4,label='Temperature-dependent TSL',zorder=3)
        ax.scatter(xy[:,0],xy[:,1],color=c,s=24,edgecolor='white',linewidth=.4,label='Experiment',zorder=4)
        ax.set_title(f'({chr(97+k)})  {T} K',loc='left',fontweight='bold');ax.set(xlim=(0,1),ylim=(0,None));ax.yaxis.set_major_locator(MaxNLocator(5));ax.spines[['top','right']].set_visible(False)
        if k in (2,3):ax.set_xlabel('CO₂ pressure (bar)')
        if k in (0,2):ax.set_ylabel('CO₂ uptake (mmol g⁻¹)')
        if k==0:ax.legend(frameon=False,fontsize=7.7,loc='lower right')
        sel=p<=.15;ax2.plot(p[sel],common[sel],color=c,lw=2.4,label=f'{T} K');sel2=xy[:,0]<=.15;ax2.scatter(xy[sel2,0],xy[sel2,1],color=c,s=29,edgecolor='white',linewidth=.4,zorder=4)
        points.extend({'temperature_K':T,'pressure_bar':a,'uptake_mmol_g':y,'common_model_mmol_g':z} for (a,y),z in zip(xy,at_meas))
        curves.extend({'temperature_K':T,'pressure_bar':a,'common_model_mmol_g':z,'individual_fit_mmol_g':i} for a,z,i in zip(p,common,individual))
    ax2.set(xlim=(0,.15),ylim=(0,None),xlabel='CO₂ pressure (bar)',ylabel='CO₂ uptake (mmol g⁻¹)');ax2.spines[['top','right']].set_visible(False);ax2.legend(frameon=False,loc='lower right',ncol=2)
    for f,name in [(fig,'adsorption_fits'),(fig2,'adsorption_fits_low_pressure')]:
        f.savefig(out/(name+'.pdf'),bbox_inches='tight');plt.close(f)
    pd.DataFrame(points).to_csv(out/'adsorption_fit_points.csv',index=False);pd.DataFrame(curves).to_csv(out/'adsorption_fit_curves.csv',index=False);pd.DataFrame(quality).to_csv(out/'adsorption_fit_quality.csv',index=False)
    q=pd.read_csv(BASE/'isotherms/global_TSL_fit_quality_vs_raw_adsorption.csv');print(pd.DataFrame(quality).to_string(index=False));print(q.to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path,required=True);run(p.parse_args().out)
