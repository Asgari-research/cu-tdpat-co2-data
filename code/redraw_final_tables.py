"""Redraw all supplied numerical panels, and crop the exact supplied artwork for all 34 panels.
Original image bytes and tables are never modified. Redraws are scientifically faithful numerical
plots, NOT pixel-identical reproductions of the manually edited artwork. Unverified schematic or
crystallographic artwork remains a reference crop, never synthetic replacement data.
"""
from pathlib import Path
import argparse
import numpy as np,pandas as pd
from PIL import Image
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.axes_grid1.inset_locator import inset_axes
ROOT=Path(__file__).resolve().parents[1]
F2=ROOT/'data/figure_02';F4=ROOT/'data/figure_04';F5=ROOT/'data/figure_05';F6=ROOT/'data/figure_06'
COL=['#861418','#a94703','#1c559b'];DRY='#245f9f';HUMID='#a33b1c'
plt.rcParams.update({'font.size':10,'axes.labelsize':11,'axes.linewidth':1.1,'figure.dpi':120,'pdf.fonttype':42,'axes.spines.top':True,'axes.spines.right':True})
def find2(prefix):
    hits=list(F2.rglob(prefix+'*.csv'));assert len(hits)==1,(prefix,hits);return pd.read_csv(hits[0])
def setup(title=None):
    fig,ax=plt.subplots(figsize=(5.0,3.75),layout='constrained');
    if title:ax.set_title(title)
    return fig,ax
def save(fig,out,name):
    out.mkdir(parents=True,exist_ok=True);fig.savefig(out/(name+'.png'),dpi=220);fig.savefig(out/(name+'.pdf'));plt.close(fig)
def crops(out):
    records=[]
    for n in range(1,7):
        hits=list((ROOT/'figures').glob(f'figure_{n:02d}.*'));
        if not hits:continue  # regenerated composites are assembled by reproduce.py
        f=hits[0];image=Image.open(f);w,h=image.size;cols,rows=(2,3) if n==5 else ((2,2) if n==4 else (3,2));dest=out/f'Figure_{n:02}'/'artwork_panel_crops';dest.mkdir(parents=True,exist_ok=True)
        # Grid boundaries determined by the supplied composite layout, not by data extraction.
        for j in range(rows):
            for i in range(cols):
                panel=chr(97+j*cols+i);box=(round(w*i/cols),round(h*j/rows),round(w*(i+1)/cols),round(h*(j+1)/rows));image.crop(box).convert('RGB').save(dest/f'Figure{n}{panel}_reference_crop.png');records.append({'panel':f'{n}{panel}','source':str(f.relative_to(ROOT)),'x0':box[0],'y0':box[1],'x1_exclusive':box[2],'y1_exclusive':box[3],'note':'Reference crop of manuscript artwork; original JPEG retained separately'})
    pd.DataFrame(records).to_csv(out/'artwork_crop_manifest.csv',index=False)
def figure2(out):
    exp=find2('panel_a_experimental_adsorption');model=find2('panel_a_global_TSL_model_curves');fig,ax=setup();ia=inset_axes(ax,width='38%',height='38%',loc='upper left',borderpad=1.2)
    for T,c in zip([278,288,298,308],['#111111','#ef2724','#1d52e5','#2ba824']):
        a=exp[exp.temperature_K==T];b=model[model.temperature_K==T]
        for xx in [ax,ia]:
            xx.plot(b.pressure_bar,b.model_total_mmol_g,color=c,lw=1.3);xx.scatter(a.pressure_bar,a.uptake_mmol_g,c=c,s=13,label=f'{T} K' if xx is ax else None,zorder=3)
    ia.set(xlim=(0,.15),ylim=(0,2.1),xlabel='Pressure (bar)',ylabel='Uptake');ia.tick_params(labelsize=7);ia.xaxis.label.set_size(7);ia.yaxis.label.set_size(7);ax.set(xlim=(0,1),ylim=(0,8),xlabel='Pressure (bar)',ylabel='Uptake (mmol g$^{-1}$)');ax.legend(frameon=False,loc='lower right');save(fig,out,'Figure2a_table_redraw')
    d=find2('panel_b_Qst_vs_loading');fig,ax=setup();ax.fill_between(d.loading_mmol_g,22,d.Qst_kJ_mol,color='#80aaf2');ax.plot(d.loading_mmol_g,d.Qst_kJ_mol,color='#326cea');ax.set(xlim=(0,5),ylim=(22,52),xlabel='Loading (mmol g$^{-1}$)',ylabel='$Q_{st}$ (kJ mol$^{-1}$)');ax.annotate(f'Near-zero loading\n{d.Qst_kJ_mol.iloc[0]:.1f} kJ mol$^{{-1}}$',(d.loading_mmol_g.iloc[0],d.Qst_kJ_mol.iloc[0]),xytext=(1.2,45),arrowprops={'arrowstyle':'->'});save(fig,out,'Figure2b_table_redraw')
    d=find2('panel_d_site_thermodynamics');fig,ax=setup();bars=ax.bar(d.site,d.minus_deltaH_ads_kJ_mol,color=COL,edgecolor='black');ax.bar_label(bars,fmt='%.1f');ax.set(ylim=(0,56),ylabel=r'$-\Delta H_{ads}$ (kJ mol$^{-1}$)');
    for b,q in zip(bars,d.qsat_mmol_g):ax.text(b.get_x()+b.get_width()/2,2.5,f'$q_{{sat}}$\n{q:g}',ha='center',color='white')
    save(fig,out,'Figure2d_table_redraw')
    d=find2('panel_e_Cu_site_Qst_benchmark');fig,ax=setup();bars=ax.barh(d.material,d.Qst_kJ_mol,color=[COL[0]]+['#3075e9']*4,edgecolor='black');ax.bar_label(bars,fmt='%.1f',padding=2);ax.invert_yaxis();ax.set(xlim=(0,60),xlabel='$Q_{st}$ (kJ mol$^{-1}$)');save(fig,out,'Figure2e_table_redraw')
    d=find2('panel_f_site_contributions_298K');fig,ax=setup()
    for col,label,c in [('DMS1_mmol_g','DMS1',COL[0]),('DMS2_mmol_g','DMS2',COL[1]),('remaining_mmol_g','remaining',COL[2]),('total_model_mmol_g','total model','#54606b')]:
        ax.fill_between(d.pressure_bar,0,d[col],alpha=.22,color=c,label=label);ax.plot(d.pressure_bar,d[col],color=c,lw=1.2)
    ax.set(xlim=(0,.2),ylim=(0,1.9),xlabel='Pressure (bar)',ylabel='Contribution (mmol g$^{-1}$)');ax.legend(frameon=False,loc='upper left');save(fig,out,'Figure2f_table_redraw')
def spectra(path,out,name,title,markers=(),cols=None):
    d=pd.read_csv(path);fig,ax=setup(title);x=d.iloc[:,0];colors=cols or ['#222222','#23bde5','#168de4','#12bb31','#1722ca','#7b31ee','#ed351f','#f5a524','#804300','#a70000']
    for i,col in enumerate(d.columns[1:]):ax.plot(x,d[col],label=col.replace('_',' '),lw=1.2,color=colors[i%len(colors)])
    for v,label in markers:ax.axvline(v,ls='--',lw=.7,color='#666666');ax.annotate(label,(v,ax.get_ylim()[1]*.84),fontsize=8,ha='left')
    ax.set(xlim=(x.max(),x.min()),xlabel='Wavenumber (cm$^{-1}$)',ylabel='Absorbance / intensity (a.u.)');ax.legend(frameon=False,fontsize=7,loc='best');save(fig,out,name)
def figure4(out):
    spectra(F4/'co_dosing.csv',out,'Figure4a_table_redraw','CO, dry, 150 K',[(2172,'2172')]);spectra(F4/'co2_dosing.csv',out,'Figure4b_table_redraw','CO$_2$, dry, 150 K',[(2342,'amine'),(2335,'DMS'),(2332,'OMC')]);spectra(F4/'co2_evacuation.csv',out,'Figure4c_table_redraw','Dynamic evacuation',cols=['#d72527','#2538ee','#9050fc','#e86d15','#345de6','#38a8eb']);d=pd.read_csv(ROOT/'data/figure_04/relative_band_heights.csv');fig,ax=setup('Relative band persistence')
    for site,label,c in [('DMS_2335','DMS','#287ee5'),('Amine_2342','Amine','#ce4e18'),('Isolated_OMC_2332','Isolated OMC','#36ba1c')]:ax.errorbar(d.time_min,d[site+'_relative_peak_height'],yerr=d[site+'_1sigma'],marker='o',capsize=3,label=label,c=c,lw=1.3)
    ax.set(ylim=(-.1,1.5),xlabel='Evacuation time (min)',ylabel='Normalized peak height');ax.legend(frameon=False);save(fig,out,'Figure4d_table_redraw')
def figure5(out):
    # The reconstruction tables are final handoff data, but remain preview-derived; include all columns.
    for l,name,title in [('d','air dosing','Air dosing — preview reconstruction'),('e','CO2 dosing','CO$_2$ dosing — preview reconstruction')]:spectra(F5/({'d':'air_dosing.csv','e':'co2_after_hydration_plotted.csv'}[l]),out,f'Figure5{l}_preview_data_redraw',title,[(2335.5,'2335.5')],['#e21e18','#5627ec','#a339f1','#1845e0','#11a7de','#35c51e','#111111','#008b5a'])
def figure6(out):
    for l,cond,c in [('a','Dry',DRY),('b','Humid',HUMID)]:
        d=pd.read_csv(F6/f'{cond.lower()}_breakthrough.csv');fig,ax=setup(f'{cond}: selected N$_2$ front');t,co,n2,contrast=d.to_numpy().T;ax.fill_between(t,co,co+contrast,color=c,alpha=.23,label='N$_2$–CO$_2$ positive contrast');ax.plot(t,co,color=c,lw=1.5,label='CO$_2$');ax.plot(t,n2,color='#777777',lw=1.1,label='N$_2$');ax.set(xlim=(0,120),ylim=(0,1.04),xlabel='Time from selected start (min)',ylabel='$C/C_0$ (post-breakthrough normalized)');ax.legend(frameon=False,fontsize=8);save(fig,out,f'Figure6{l}_table_redraw')
    d=pd.read_csv(F6/'co2_threshold_times.csv');fig,ax=setup('CO$_2$ protection/midpoint times');i=np.arange(len(d));ax.bar(i-.18,d.Dry_min,.36,color=DRY,label='Dry');ax.bar(i+.18,d.Humid_min,.36,color=HUMID,label='Humid');ax.set_xticks(i,[r'CO$_2$ t$_{1\%}$',r'CO$_2$ t$_{50\%}$']);ax.set_ylabel('Time (min)');ax.legend(frameon=False);save(fig,out,'Figure6c_table_redraw')
    for l,fn,title,xlabel,ylabel in [('d','Dynamic_separation_delay','Dynamic separation delay','Threshold (%)','CO$_2$ minus N$_2$ delay (min)'),('e','Fixed_time_outlet_protection','Fixed-time outlet protection','Time after selected start (min)','CO$_2$ suppression (%)')]:
        d=pd.read_csv(F6/(fn.lower()+'.csv'));fig,ax=setup(title);ax.plot(d.iloc[:,0],d.iloc[:,1],'-o',color=DRY,label='Dry');ax.plot(d.iloc[:,0],d.iloc[:,2],'-o',color=HUMID,label='Humid');ax.set(xlabel=xlabel,ylabel=ylabel);ax.legend(frameon=False);save(fig,out,f'Figure6{l}_table_redraw')
    d=pd.read_csv(ROOT/'data/figure_06/retention.csv');fig,ax=setup('Dry/humid index retention');bars=ax.barh(d['index'],d.Humid_over_Dry_retention_percent,color=[HUMID]*5+['#7390aa'],edgecolor='#444444');ax.bar_label(bars,fmt='%.0f',padding=2);ax.axvline(100,color='#666666',ls='--');ax.set(xlim=(0,113),xlabel='Humid / dry retention (%)');save(fig,out,'Figure6f_table_redraw')
def main():
    a=argparse.ArgumentParser(description=__doc__);a.add_argument('--out',type=Path,required=True);a.add_argument('--figure',choices=['all','2','4','5','6'],default='all');args=a.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    if args.figure=='all':crops(args.out)
    for n,func in [(2,figure2),(4,figure4),(5,figure5),(6,figure6)]:
        if args.figure in ['all',str(n)]:func(args.out/f'Figure_{n:02}'/'numeric_redraws')
if __name__=='__main__':main()
