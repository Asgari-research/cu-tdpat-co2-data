"""Regenerate manuscript panel 4d from the supplied 4c spectra and the archived fit algorithm.
Original 4a-c artwork remains unchanged (decoded RGB pixels). Original 4d and CSV remain archived.
Time values are nominal labels from supplied figure; see the metadata reconciliation in the SI.
"""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from PIL import Image
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from figure4_fit_check import run as fit
ROOT=Path(__file__).resolve().parents[1]
def run(out):
    out.mkdir(parents=True,exist_ok=True)
    fit(out)
    data=pd.read_csv(out/'panel4d_candidate_recomputed.csv')
    original=(ROOT/'data/figure_04/artwork_base.jpg')
    im=Image.open(original).convert('RGB'); assert im.size==(1418,1257)
    # Panel c plot ends at x~630; panel d includes its left axis label.
    x0,y0=675,629; w,h=im.width-x0,im.height-y0
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':16,'axes.linewidth':1.5,'pdf.fonttype':42})
    fig=plt.figure(figsize=(w/100,h/100),dpi=100,facecolor='white'); ax=fig.add_axes([.16,.17,.79,.69])
    for col,lab,c in [('DMS_2335','DMS (2335 cm$^{-1}$)','#3279C5'),('Amine_2342','Linker (2342 cm$^{-1}$)','#BC4F17'),('Isolated_OMC_2332','Isolated Cu (2332 cm$^{-1}$)','#399629')]:
        ax.errorbar(data.time_min,data[col+'_relative_peak_height'],yerr=data[col+'_1sigma'],color=c,marker='o',markersize=5,lw=1.9,elinewidth=1.2,capsize=4,label=lab)
    ax.set(xlim=(-.7,17),ylim=(-.12,1.5),xlabel='Evacuation time (min)',ylabel='Relative peak height')
    ax.set_xticks(np.arange(0,17,2)); ax.set_yticks([0,.25,.5,.75,1.,1.25,1.5]); ax.tick_params(labelsize=14)
    ax.legend(loc='upper right',fontsize=12,frameon=False,handlelength=1.6)
    fig.text(.02,.985,'d)',fontsize=25,va='top');fig.text(.55,.955,'Persistence of CO$_2$ bands',ha='center',va='top',fontsize=19)
    fig.text(.55,.905,'Gaussian peak heights; bootstrap SD',ha='center',va='top',fontsize=12)
    fig.savefig(out/'Figure4d_revised.png',dpi=100);fig.savefig(out/'Figure4d_revised.pdf');plt.close(fig)
    panel=Image.open(out/'Figure4d_revised.png').convert('RGB'); assert panel.size==(w,h)
    im.paste(panel,(x0,y0)); im.save(out/'Figure4_revised.png')
    print('Panel 4d recalculated; original figure and data preserved.')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path,required=True);run(p.parse_args().out)
