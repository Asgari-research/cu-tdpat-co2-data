"""New explicit common-window positive-contrast integral; NOT recovery of historical index.
Preserves original artwork and first five rows. Makes a replacement panel and composite from raw signals.
"""
from pathlib import Path
import argparse
import numpy as np,pandas as pd
from scipy.integrate import trapezoid
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image
from rebuild_figure6 import CAL,RAW,REF,ROOT,crossing

def run(out):
 out.mkdir(parents=True,exist_ok=True)
 values={}; audits=[]; target=pd.read_csv(REF/'retention.csv')
 for name,c in CAL.items():
  r=pd.read_csv(RAW/c['filename'],);t=r.ms.to_numpy(float)/60000-c['origin_min'];y=np.maximum(0,(r[['Carbon Dioxide','Nitrogen']].rolling(21,center=True,min_periods=1).mean().to_numpy()-c['baseline'])/c['scale']); v=y[:,1]-y[:,0]
  def integrate(end,positive=True):
   assert t[0]<=0 and end<=t[-1];x=np.r_[0,t[(t>0)&(t<end)],end]; z=np.interp(x,t,v);return float(trapezoid(np.maximum(z,0) if positive else z,x))
  for end in (30,60,90,110):
   audits.append((name,end,integrate(end),integrate(end,False)))
  values[name]=integrate(110)
 pd.DataFrame(audits,columns=['condition','window_end_min','positive_contrast_area_min','signed_contrast_area_min']).to_csv(out/'integral_window_sensitivity.csv',index=False)
 new=target.copy();new.loc[5,'index']='contrast area (0-110 min)';new.loc[5,'Dry_value']=values['Dry'];new.loc[5,'Humid_value']=values['Humid'];new.loc[5,'Humid_over_Dry_retention_percent']=100*values['Humid']/values['Dry'];new.to_csv(out/'Figure6f_revised.csv',index=False)
 print(new.to_string(index=False))
 original=(ROOT/'data/figure_06/artwork_base.jpg'); im=Image.open(original).convert('RGB');assert im.size==(2126,1182)
 # Panel f only; other panel pixels remain identical after lossless PNG encoding.
 x0,y0=1411,592;w,h=im.width-x0,im.height-y0
 plt.rcParams.update({'font.family':'DejaVu Sans','font.size':15,'axes.linewidth':1.4})
 fig=plt.figure(figsize=(w/100,h/100),dpi=100,facecolor='white');ax=fig.add_axes([.28,.17,.66,.73]);lab=['CO$_2$ t1%','CO$_2$ t50%','Δt1%','Δt10%','sharpness','contrast area\n(0–110 min)'];bars=ax.barh(lab,new.Humid_over_Dry_retention_percent,color=['#7e290f']*5+['#50739a'],edgecolor='black',height=.78);ax.bar_label(bars,fmt='%.0f',padding=4,fontsize=13);ax.set_xlim(0,108);ax.set_xticks(np.arange(0,101,20));ax.tick_params(axis='both',labelsize=13);ax.set_xlabel('Humid / dry index retention (%)',fontsize=14);ax.set_title('Dry–humid index retention',fontsize=16,pad=10);fig.text(.02,.96,'f)',fontsize=22,va='top');fig.savefig(out/'Figure6f_revised.png',dpi=100);fig.savefig(out/'Figure6f_revised.pdf');plt.close(fig)
 panel=Image.open(out/'Figure6f_revised.png').convert('RGB');assert panel.size==(w,h);im.paste(panel,(x0,y0));im.save(out/'Figure6_revised.png');print('New common-window area; historical value remains archived.')
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);run(p.parse_args().out)
