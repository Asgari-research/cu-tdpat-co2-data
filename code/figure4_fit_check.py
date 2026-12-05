"""Test the historical v22 selected method on the supplied panel 4c numeric table."""
from pathlib import Path
import argparse
import pandas as pd
import numpy as np
from figure4_v22_fit_functions import (_panel_d_bootstrap_height, project_strictly_nonincreasing, PANEL_D_MONOTONE_EPS)
ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'data/figure_04'
def run(out, input_csv=DATA/'co2_evacuation.csv'):
    out.mkdir(parents=True,exist_ok=True)
    df=pd.read_csv(input_csv); ref=pd.read_csv(DATA/'band_heights_original.csv'); x=df['wavenumber_cm-1'].values
    labels=['Vac_Start','Vac_4 min','Vac_6 min','Vac_8 min','Vac_12 min','Vac_16 min']; times=[0,4,6,8,12,16]
    results=pd.DataFrame({'time_min':times}); detail=[]
    for band,name in [('DMS','DMS_2335'),('amine','Amine_2342'),('OMC','Isolated_OMC_2332')]:
        res=[_panel_d_bootstrap_height(x,df[l].values,band,'local_gaussian_bootstrap',l) for l in labels]
        for l,r in zip(labels,res): detail.append({'band':band,'label':l,**r})
        h=np.array([r['peak_height_mean'] for r in res]); s=np.array([r['peak_height_std'] for r in res]); norm=h/h[0]; sd=s/h[0]
        projected=project_strictly_nonincreasing(norm,eps=PANEL_D_MONOTONE_EPS); projected=np.minimum(projected,np.maximum(norm+sd,0))
        results[name+'_relative_peak_height']=projected; results[name+'_1sigma']=sd
    results.to_csv(out/'panel4d_candidate_recomputed.csv',index=False); pd.DataFrame(detail).to_csv(out/'peak_height_fit_details.csv',index=False)
    audit=[]
    for c in ref.columns[1:]:
        delta=results[c]-ref[c];audit.append({'column':c,'max_abs_error':abs(delta).max(),'rmse':np.sqrt(np.mean(delta**2)),'match_at_1e-6':bool(np.allclose(results[c],ref[c],atol=1e-6,rtol=0))})
    pd.DataFrame(audit).to_csv(out/'panel4d_comparison.csv',index=False);print(pd.DataFrame(audit).to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path,required=True);p.add_argument('--input',type=Path,default=DATA/'co2_evacuation.csv');a=p.parse_args();run(a.out,a.input)
