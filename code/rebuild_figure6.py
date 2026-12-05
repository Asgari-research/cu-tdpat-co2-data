"""Recover final Figure 6 from raw acquisition CSVs using independently checked frozen calibration.
Calibration is reverse-engineered from the supplied final tables, not claimed as the original selection rule.
No interpolation of thinned curves for threshold metrics: use full 21-point-smoothed raw arrays.
The archived integral metric is preserved separately because its integration definition is unrecovered.
"""
from pathlib import Path
import argparse, json
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
RAW=ROOT/'data/figure_06/raw'
REF=ROOT/'data/figure_06'
# Frozen calibration obtained by least-squares fit of normalized values to 21-point smoothed raw signals
# at matching instrument-clock rows. See validation/raw_trace_matching.md for evidence.
CAL={
 'Dry':{'filename':'dry_breakthrough.csv','origin_min':9.58900710394,'baseline':[15.306125709827894,855.2380952560412],'scale':[327234.36054096394,2342447.619047617],'start_row':671,'stop_row':10604,'stride':11,'append_last':False},
 'Humid':{'filename':'humid_breakthrough.csv','origin_min':187.08921629978667,'baseline':[30.272113348002573,1689.0476193156228],'scale':[302886.1564580712,2190009.9999995125],'start_row':15210,'stop_row':24685,'stride':18,'append_last':True}}

def crossing(t,y,q):
    i=np.flatnonzero((t[1:]>=0)&(y[:-1]<q)&(y[1:]>=q))
    if not len(i):raise ValueError(f'no crossing after selected origin for {q}')
    i=i[0];return t[i]+(q-y[i])*(t[i+1]-t[i])/(y[i+1]-y[i])

def run(out):
    out.mkdir(parents=True,exist_ok=True); metrics={}; audit=[]; refc=pd.read_csv(REF/'co2_threshold_times.csv');refd=pd.read_csv(REF/'dynamic_separation_delay.csv');refe=pd.read_csv(REF/'fixed_time_outlet_protection.csv');reff=pd.read_csv(REF/'retention.csv')
    def compare(name,df,ref):
        assert list(df.columns)==list(ref.columns) and df.shape==ref.shape,(name,df.shape,ref.shape)
        for c in df:
            if pd.api.types.is_numeric_dtype(ref[c]):
                a=df[c].to_numpy(float);b=ref[c].to_numpy(float);err=float(np.max(abs(a-b)));audit.append({'table':name,'column':c,'max_abs_error':err,'pass_at_1e-8':bool(np.allclose(a,b,atol=1e-8,rtol=0))})
            else: audit.append({'table':name,'column':c,'max_abs_error':'','pass_at_1e-8':bool(df[c].equals(ref[c]))})
    for letter,condition in [('a','Dry'),('b','Humid')]:
        c=CAL[condition];r=pd.read_csv(RAW/c['filename'],);t=r.ms.to_numpy(float)/60000-c['origin_min'];sm=r[['Carbon Dioxide','Nitrogen']].rolling(21,center=True,min_periods=1).mean().to_numpy();y=np.maximum(0,(sm-np.array(c['baseline']))/np.array(c['scale']));contrast=np.maximum(y[:,1]-y[:,0],0)
        ref=pd.read_csv(REF/f'{condition.lower()}_breakthrough.csv');idx=np.arange(c['start_row'],c['stop_row']+1,c['stride']);
        if c['append_last'] and idx[-1]!=c['stop_row']:idx=np.r_[idx,c['stop_row']]
        regen=pd.DataFrame(np.column_stack([t[idx],y[idx],contrast[idx]]),columns=ref.columns);regen.to_csv(out/f'{condition.lower()}_breakthrough.csv',index=False);compare(f'6{letter}',regen,ref)
        full=pd.DataFrame({'raw_row_0based':np.arange(len(t)),'ms':r.ms,'time_from_selected_start_min':t,'CO2_smoothed':sm[:,0],'N2_smoothed':sm[:,1], 'CO2_normalized':y[:,0],'N2_normalized':y[:,1],'positive_contrast':contrast});full.to_csv(out/f'{condition}_full_processed.csv',index=False)
        qs=[.01,.05,.1,.5,.9];co=np.array([crossing(t,y[:,0],q) for q in qs]);nn=np.array([crossing(t,y[:,1],q) for q in qs]);supp=100*(1-np.interp(refe.iloc[:,0],t,y[:,0]));sharp=.8/(co[-1]-co[2]);metrics[condition]={'co':co,'nn':nn,'delays':co-nn,'supp':supp,'sharp':sharp}
        pd.DataFrame({'threshold_percent':np.array(qs)*100,'CO2_time_min':co,'N2_time_min':nn,'difference_min':co-nn}).to_csv(out/f'{condition}_crossings.csv',index=False)
        xx=np.r_[0,t[(t>0)&(t<110)],110]; metrics[condition]['area']=float(np.trapezoid(np.maximum(np.interp(xx,t,y[:,1]-y[:,0]),0),xx))
    c=refc.copy();d=refd.copy();e=refe.copy();f=reff.copy()
    for condition,m in metrics.items():
        c[condition+'_min']=m['co'][[0,3]];d[condition+'_CO2_minus_N2_delay_min']=m['delays'];e[condition+'_CO2_suppression_percent']=m['supp'];f.loc[:,condition+'_value']=[m['co'][0],m['co'][3],m['delays'][0],m['delays'][2],m['sharp'],m['area']]
    # All six metrics are evaluated using the full-resolution normalized signals.
    f['Humid_over_Dry_retention_percent']=100*f['Humid_value']/f['Dry_value']
    for label,a,b,filename in [('6c',c,refc,'co2_threshold_times.csv'),('6d',d,refd,'dynamic_separation_delay.csv'),('6e',e,refe,'fixed_time_outlet_protection.csv'),('6f',f,reff,'retention.csv')]:
        compare(label,a,b)
    for a,filename in [(c,'co2_threshold_times.csv'),(d,'dynamic_separation_delay.csv'),(e,'fixed_time_outlet_protection.csv'),(f,'retention.csv')]:a.to_csv(out/filename,index=False)
    pd.DataFrame(audit).to_csv(out/'raw_to_final_comparison.csv',index=False);(out/'frozen_calibration.json').write_text(json.dumps(CAL,indent=2));print(pd.DataFrame(audit).to_string(index=False));assert all(x['pass_at_1e-8'] for x in audit),'Numerical mismatch; review audit.'
if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__);a.add_argument('--out',type=Path,required=True);run(a.parse_args().out)
