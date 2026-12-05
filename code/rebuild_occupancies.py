"""Rebuild Figure 3f from supplied refined fractions and position-level means/SDs."""
from pathlib import Path
import argparse,json, pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from PIL import Image
ROOT=Path(__file__).resolve().parents[1]
def run(out):
 out.mkdir(parents=True,exist_ok=True); d=ROOT/'data/figure_03'
 x=pd.read_csv(d/'site_occupancies.csv'); p=pd.read_csv(d/'individual_position_occupancies.csv')
 a=p.groupby(['stage','site']).refined_fraction.agg(['mean','std','count']).reset_index(); 
 for linked in json.loads((d/'occupancy_metadata.json').read_text())['linked_groups']:
  a.loc[(a.stage==linked['stage']) & (a.site==linked['site']),'std']=np.nan
 x=x.merge(a,on=['stage','site'],how='left');mask=x['mean'].notna();assert np.all(abs(x.loc[mask,'mean']-x.loc[mask,'reported_fraction'])<=0.00051);x['plot_fraction']=x['mean'].fillna(x.reported_fraction);x=x.rename(columns={'std':'position_sd','count':'n_positions'}).drop(columns='mean');x.to_csv(out/'occupancy_summary.csv',index=False)
 # Verify each provided position against the deposited atomic-site records.
 atoms=pd.read_csv(ROOT/'data/crystallography/derived/all_atomic_sites.csv',dtype=str); checks=[]
 for row in p.itertuples():
  c=atoms[(atoms.model==f'Lab {row.stage}') & (atoms.label==row.atom_label)];assert len(c)==1; v=float(c.iloc[0].occupancy.split('(')[0]);assert abs(v-row.refined_fraction)<1e-12;checks.append({'stage':row.stage,'site':row.site,'atom_label':row.atom_label,'refined_fraction':v,'refinement_occupancy':c.iloc[0].occupancy})
 pd.DataFrame(checks).to_csv(out/'position_refinement_checks.csv',index=False)
 colors=['#1648ed','#159b10','#d000c9','#9b4a00','#638de5'];markers=['o','^','s','D','*'];labels=['I (DMS1)','II (DMS2)','III (linker pocket)','V (isolated Cu)','VI (weak pocket)'];fig=plt.figure(figsize=(6.78,4.99),dpi=100,facecolor='white');ax=fig.add_axes([.19,.21,.75,.57]);fig.patches.append(FancyBboxPatch((.025,.05),.96,.92,boxstyle='round,pad=0.008,rounding_size=0.04',transform=fig.transFigure,facecolor='none',edgecolor='black',linewidth=2.5));fig.text(.048,.93,'(f)  Double-metal sites fill before\n       secondary adsorption environments',ha='left',va='top',fontsize=16)
 for (site,g),color,marker,label in zip(x.groupby('site',sort=False),colors,markers,labels):
  xx=np.arange(1,4); y=g.plot_fraction.to_numpy();ax.plot(xx,y,marker=marker,color=color,label=label,lw=1.6,ms=7);m=g.position_sd.notna().to_numpy();
  if m.any():ax.errorbar(xx[m],y[m],yerr=g.position_sd.to_numpy()[m],fmt='none',capsize=4,elinewidth=1.4,color=color)
 ax.set(xlim=(.5,3.5),ylim=(-.05,1.5),xticks=[1,2,3],xticklabels=['L1\n(low)','L2\n(intermediate)','L3\n(high)'],ylabel='Site occupancy (fraction)',xlabel='CO$_2$ loading stage');ax.set_yticks([0,.25,.5,.75,1,1.25,1.5]);ax.tick_params(labelsize=11);ax.xaxis.label.set_size(12);ax.yaxis.label.set_size(12);ax.legend(ncol=2,loc='upper center',frameon=False,fontsize=9,columnspacing=.8,handletextpad=.4);fig.savefig(out/'figure_3f.png',dpi=100);fig.savefig(out/'figure_3f.pdf');plt.close(fig)
 im=Image.open(d/'structural_panels.png').convert('RGB');panel=Image.open(out/'figure_3f.png').convert('RGB');box=json.loads((d/'occupancy_metadata.json').read_text())['artwork_panel_box'];assert panel.size==(box[2]-box[0],box[3]-box[1]);im.paste(panel,tuple(box[:2]));im.save(out/'figure_03.png')
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',required=True,type=Path);run(p.parse_args().out)
