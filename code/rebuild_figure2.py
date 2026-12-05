
"""
Rebuild Figure 2 validated plot-ready CSVs and figures from the archived raw Cu-TDPAT data.

Run from anywhere with:
    python make_figure2_validated.py

The script resolves the package root relative to itself. It intentionally does not build the
Excel workbooks; those are already supplied as redraw-ready artifacts. The numerical figure
data and all PNG/PDF panels are reproducible from this script and the raw archive.
"""
from pathlib import Path
import csv, math, shutil, hashlib, zipfile, xml.etree.ElementTree as ET, textwrap, json
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyBboxPatch
from mpl_toolkits.axes_grid1.inset_locator import inset_axes

import argparse
p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);args=p.parse_args();OUT=args.out;RAW=Path(__file__).resolve().parents[1]/'data/figure_02/raw'
for d in ['isotherms','isosteric_heat','site_schematic','site_thermodynamics','literature_comparison','site_contributions','literature_sources','figures','checks','raw']:(OUT/d).mkdir(parents=True,exist_ok=True)

# ---------- helpers ----------
def write_txt(path, txt): Path(path).write_text(textwrap.dedent(txt).strip()+'\n', encoding='utf-8')

def write_csv(path, headers, rows):
    with open(path,'w',newline='',encoding='utf-8') as f:
        w=csv.writer(f); w.writerow(headers); w.writerows(rows)

def read_csv_first_sheet(path):
    with open(path,newline='') as f:
        rows=list(csv.reader(f))
    def conv(x):
        try:return float(x)
        except ValueError:return x
    return [[conv(x) for x in r] for r in rows]

def parse_instrument_csv(path):
    lines=Path(path).read_text(encoding='utf-8', errors='replace').splitlines()
    meta={}
    for line in lines:
        if line.startswith('Adsorption temperature,'):
            meta['temperature_K']=float(line.split(',')[1])
        elif line.startswith('Sample weight,'):
            meta['sample_weight_g']=float(line.split(',')[1])
        elif line.startswith('Standard volume,'):
            meta['standard_volume_cm3']=float(line.split(',')[1])
        elif line.startswith('Dead volume,'):
            meta['dead_volume_cm3']=float(line.split(',')[1])
        elif line.startswith('Date of measurement,'):
            meta['measurement_date']=line.split(',')[1]
        elif line.startswith('File Name,'):
            meta['instrument_file_name']=line.split(',',1)[1]
    ads, des=[],[]; mode=None
    for line in lines:
        s=line.strip()
        if s=='ADS': mode='ADS'; continue
        if s=='DES': mode='DES'; continue
        if mode in ('ADS','DES') and s and s[0].isdigit():
            parts=s.split(',')
            if len(parts)>=7:
                n=int(parts[0]); pe_kpa=float(parts[2]); na_molg=float(parts[6])
                rec={'point_no':n,'pressure_bar':pe_kpa/100.0,'uptake_mmol_g':na_molg*1000.0}
                (ads if mode=='ADS' else des).append(rec)
    return meta, ads, des

def tsl_b_bar(deltaH_pos_kJ_mol, deltaS_J_mol_K, T):
    R=8.31446261815324
    # b(Pa^-1) = exp(DeltaS/R + (-DeltaH_ads)/(RT)); supplied deltaH_pos = -DeltaH_ads >0
    return math.exp(deltaS_J_mol_K/R + deltaH_pos_kJ_mol*1000/(R*T))*1e5

def tsl_components(Pbar, T, params):
    qs=[]
    for p in params:
        b=tsl_b_bar(p['minus_deltaH_ads_kJ_mol'], p['deltaS_ads_J_mol_K'], T)
        qs.append(p['qsat_mmol_g']*b*Pbar/(1+b*Pbar))
    return qs

def rmse(y,yp): return float(np.sqrt(np.mean((np.array(y)-np.array(yp))**2)))
def r2(y,yp):
    y=np.array(y); yp=np.array(yp); ssr=np.sum((y-yp)**2); sst=np.sum((y-y.mean())**2); return float(1-ssr/sst)

# ---------- copy raw unchanged & hashes ----------
raw_names=['CO2_278K.csv','CO2_288K.csv','CO2_298K.csv','CO2_308K.csv','CO2_318K.csv','isosteric_heat_source.csv','thermodynamic_parameters_source.csv']
hashes=[]
for n in raw_names:
    src=RAW/n
    if src.exists():
        dst=OUT/'raw'/n
        if src.resolve() != dst.resolve():
            shutil.copy2(src, dst)
        hashes.append([n,src.stat().st_size,hashlib.sha256(src.read_bytes()).hexdigest()])
write_csv(OUT/'checks'/'raw_file_sha256.csv',['file','size_bytes','sha256'],hashes)

# ---------- own experimental data ----------
Ts=[278,288,298,308]
meta_all=[]; exp_ads=[]; exp_des=[]
for T in Ts:
    meta,ads,des=parse_instrument_csv(RAW/f'CO2_{T}K.csv')
    meta_all.append([T,meta.get('measurement_date',''),meta.get('sample_weight_g'),meta.get('standard_volume_cm3'),meta.get('dead_volume_cm3'),meta.get('instrument_file_name',''),f'CO2_{T}K.csv'])
    for r in ads: exp_ads.append([T,'ADS',r['point_no'],r['pressure_bar'],r['uptake_mmol_g'],f'CO2_{T}K.csv'])
    for r in des: exp_des.append([T,'DES',r['point_no'],r['pressure_bar'],r['uptake_mmol_g'],f'CO2_{T}K.csv'])
write_csv(OUT/'isotherms'/'panel_a_experimental_adsorption.csv', ['temperature_K','branch','point_no','pressure_bar','uptake_mmol_g','source_file'], exp_ads)
write_csv(OUT/'isotherms'/'panel_a_experimental_desorption_optional.csv', ['temperature_K','branch','point_no','pressure_bar','uptake_mmol_g','source_file'], exp_des)
write_csv(OUT/'isotherms'/'panel_a_instrument_metadata.csv', ['temperature_K','measurement_date','sample_weight_g','standard_volume_cm3','dead_volume_cm3','instrument_file_name','source_file'], meta_all)

# site parameters directly from raw deltaH source (preserve values; fix unit label in processed data with audit note)
site_params=[
 {'site':'DMS1','description':'strongest cooperative Cu-Cu double-metal site','qsat_mmol_g':0.62,'minus_deltaH_ads_kJ_mol':50.5,'deltaS_ads_J_mol_K':-223.9},
 {'site':'DMS2','description':'secondary cooperative Cu-Cu double-metal site','qsat_mmol_g':0.32,'minus_deltaH_ads_kJ_mol':40.3,'deltaS_ads_J_mol_K':-223.5},
 {'site':'Remaining sites','description':'weaker framework / residual adsorption sites','qsat_mmol_g':20.95,'minus_deltaH_ads_kJ_mol':24.6,'deltaS_ads_J_mol_K':-189.7},
]
site_rows=[]
for p in site_params:
    site_rows.append([p['site'],p['description'],p['qsat_mmol_g'],p['minus_deltaH_ads_kJ_mol'],p['deltaS_ads_J_mol_K'],'thermodynamic_parameters_source.csv','Processed entropy unit set to J mol^-1 K^-1 because values around -190 to -224 are physically consistent with J/mol/K; original workbook header says kJ/(mol.K) and is flagged as a source-header unit error.'])
write_csv(OUT/'site_thermodynamics'/'panel_d_site_thermodynamics.csv',['site','description','qsat_mmol_g','minus_deltaH_ads_kJ_mol','deltaS_ads_J_mol_K','source_file','unit_audit_note'],site_rows)

# global TSL model curves based exactly on the supplied thermodynamic parameters
model_rows=[]; fit_quality=[]; b_rows=[]
for T in Ts:
    for p in site_params:
        b=tsl_b_bar(p['minus_deltaH_ads_kJ_mol'],p['deltaS_ads_J_mol_K'],T)
        b_rows.append([T,p['site'],p['qsat_mmol_g'],p['minus_deltaH_ads_kJ_mol'],p['deltaS_ads_J_mol_K'],b])
    Pgrid=np.r_[np.linspace(0,0.02,120,endpoint=False),np.linspace(0.02,0.2,160,endpoint=False),np.linspace(0.2,1.0,220)]
    for P in Pgrid:
        comps=tsl_components(float(P),T,site_params); total=sum(comps)
        model_rows.append([T,float(P),total,*comps])
    # fit quality using raw adsorption points
    y=[]; yp=[]
    for row in exp_ads:
        if row[0]==T:
            P=row[3]; obs=row[4]; pred=sum(tsl_components(P,T,site_params)); y.append(obs); yp.append(pred)
    fit_quality.append([T,len(y),rmse(y,yp),r2(y,yp),max(abs(np.array(y)-np.array(yp)))])
write_csv(OUT/'isotherms'/'panel_a_global_TSL_model_curves.csv',['temperature_K','pressure_bar','model_total_mmol_g','DMS1_mmol_g','DMS2_mmol_g','remaining_sites_mmol_g'],model_rows)
write_csv(OUT/'isotherms'/'global_TSL_model_parameters_by_temperature.csv',['temperature_K','site','qsat_mmol_g','minus_deltaH_ads_kJ_mol','deltaS_ads_J_mol_K','b_bar_minus1'],b_rows)
write_csv(OUT/'isotherms'/'global_TSL_fit_quality_vs_raw_adsorption.csv',['temperature_K','n_experimental_points','RMSE_mmol_g','R2','max_abs_error_mmol_g'],fit_quality)

# low pressure easy-to-plot combined file
low_rows=[]
for row in exp_ads:
    if row[3] <= 0.15: low_rows.append(['experiment',row[0],row[3],row[4],'ADS'])
for row in model_rows:
    if row[1] <= 0.15: low_rows.append(['global_TSL_model',row[0],row[1],row[2],'model'])
write_csv(OUT/'isotherms'/'panel_a_low_pressure_inset_P_le_0p15bar.csv',['series_type','temperature_K','pressure_bar','uptake_mmol_g','branch_or_model'],low_rows)

# Qst raw workbook direct extraction
qrows=read_csv_first_sheet(RAW/'isosteric_heat_source.csv')
qst_rows=[]
for r in qrows[1:]:
    if len(r)>=2 and isinstance(r[0],(int,float)) and isinstance(r[1],(int,float)):
        qst_rows.append([float(r[0]),float(r[1]),'isosteric_heat_source.csv'])
write_csv(OUT/'isosteric_heat'/'panel_b_Qst_vs_loading.csv',['loading_mmol_g','Qst_kJ_mol','source_file'],qst_rows)

# Panel c schematic spec
schem=[
 ['framework_box','framework',0.09,0.18,0.91,0.84,0.06,'','','#F8FAFC','#CBD5E1',1.2,'rounded framework boundary'],
 ['site_node','DMS1',0.30,0.63,'','',0.085,'DMS1','strong cooperative Cu-Cu','#8B1E1E','#FFFFFF',1.3,'strongest double-metal site'],
 ['site_node','DMS2',0.66,0.63,'','',0.085,'DMS2','secondary Cu-Cu','#C94B0C','#FFFFFF',1.3,'secondary double-metal site'],
 ['site_node','remaining',0.49,0.34,'','',0.085,'other','weaker framework','#6B7C93','#FFFFFF',1.3,'remaining sites'],
 ['edge','DMS1-DMS2',0.30,0.63,0.66,0.63,'','','','', '#CBD5E1',2.0,'conceptual connection'],
 ['edge','DMS1-remaining',0.30,0.63,0.49,0.34,'','','','', '#CBD5E1',2.0,'conceptual connection'],
 ['edge','DMS2-remaining',0.66,0.63,0.49,0.34,'','','','', '#CBD5E1',2.0,'conceptual connection'],
 ['arrow','CO2_left',0.05,0.87,0.23,0.70,'','CO2','','', '#475569',1.2,'incoming CO2'],
 ['arrow','CO2_right',0.96,0.86,0.73,0.70,'','CO2','','', '#475569',1.2,'incoming CO2'],
 ['arrow','CO2_top',0.50,0.95,0.50,0.72,'','CO2','','', '#475569',1.2,'incoming CO2'],
 ['text','CO2_label',0.50,0.92,'','','','CO2','','', '#334155','', 'central gas label'],
 ['text','interpretation_text',0.50,0.08,'','','','Global TSL interpretation','links uptake to site-resolved thermodynamics','', '#334155','', 'explanatory text']
]
write_csv(OUT/'site_schematic'/'panel_c_schematic_spec.csv',['element_type','element_id','x1','y1','x2','y2','radius','label','sublabel','fill_hex','line_hex','line_width','notes'],schem)

# Panel e literature benchmark (curated matched conventional Cu OMS set)
lit_rows=[
 # material, qst, coverage, motif, source, doi, evidence note, main
 ['Cu-TDPAT (current work)',qst_rows[0][1],'near-zero loading','cooperative Cu-Cu double-metal site','Current supplied isosteric_heat_source.csv','', 'first available Qst point at loading %.6g mmol/g'%qst_rows[0][0],True],
 ['Cu-BTT',30.7,'zero coverage','single exposed Cu site in sodalite BTT','Asgari et al., Chem. Sci. 2018, 9, 4579-4588','https://doi.org/10.1039/C8SC00971F','primary paper reports zero-coverage Qst = 30.7 kJ/mol for Cu-BTT',True],
 ['Cu2(dobdc) / Cu-MOF-74',22.1,'low coverage: 0.1 CO2 per Cu','single exposed Cu site in MOF-74 topology','Queen et al., Chem. Sci. 2014, 5, 4569-4581','https://doi.org/10.1039/C4SC02064B','experimental low-coverage Qst at 0.1 CO2 per M2+; not strictly zero coverage',True],
 ['Cu-BTTri',21.7,'zero coverage','single exposed Cu site in sodalite BTTri','Asgari et al., Chem. Mater. 2020, 32, 1526-1536','https://doi.org/10.1021/acs.chemmater.9b04631','primary paper reports zero-coverage Qst = 21.7 kJ/mol',True],
 ['HKUST-1',20.3,'zero coverage (specific pristine sample)','conventional Cu paddlewheel OMS','Vrtovec et al., Cryst. Growth Des. 2020, 20, 5455-5465','https://doi.org/10.1021/acs.cgd.0c00667','specific pristine sample reports 20.3 kJ/mol; literature values vary with sample/method',True],
]
historic_qst=42.2
write_csv(OUT/'literature_comparison'/'panel_e_Cu_site_Qst_benchmark.csv', ['material','Qst_kJ_mol','coverage_definition','Cu_site_motif','source','doi_url','evidence_note','include_main_plot'],lit_rows)
write_csv(OUT/'literature_comparison'/'Cu_TDPAT_historical_crosscheck.csv',['material','Qst_kJ_mol','coverage_definition','source','doi_url','note'],[
 ['Cu-TDPAT',42.2,'zero loading','Li et al., Angew. Chem. Int. Ed. 2012, 51, 1412-1415','https://doi.org/10.1002/anie.201105966','historical literature value; shown as a secondary marker, not substituted for current-work Qst']
])
# broader evidence / source database
sources=[
 ['Cu-TDPAT historical','Li et al.','Enhanced binding affinity, remarkable selectivity, and high capacity of CO2 by dual functionalization of a rht-type metal-organic framework','Angew. Chem. Int. Ed.',2012,'51','1412-1415','10.1002/anie.201105966','https://doi.org/10.1002/anie.201105966','42.2 kJ/mol zero-loading Qst reported historically'],
 ['Cu-TDPAT double-site mechanism','Semino et al.','Origin of the Strong Interaction between Polar Molecules and Copper(II) Paddle-Wheels in Metal Organic Frameworks','J. Phys. Chem. C',2017,'121','15135-15144','10.1021/acs.jpcc.7b02302','https://doi.org/10.1021/acs.jpcc.7b02302','describes Cu-TDPAT double open metal sites where both CO2 oxygens interact with two Cu centers'],
 ['Cu-BTT','Asgari et al.','An experimental and computational study of CO2 adsorption in the sodalite-type M-BTT (M=Cr,Mn,Fe,Cu) MOFs featuring open metal sites','Chemical Science',2018,'9','4579-4588','10.1039/C8SC00971F','https://doi.org/10.1039/C8SC00971F','Cu-BTT zero-coverage Qst 30.7 kJ/mol'],
 ['Cu-BTTri','Asgari et al.','Understanding How Ligand Functionalization Influences CO2 and N2 Adsorption in a Sodalite Metal-Organic Framework','Chemistry of Materials',2020,'32','1526-1536','10.1021/acs.chemmater.9b04631','https://doi.org/10.1021/acs.chemmater.9b04631','Cu-BTTri zero-coverage Qst 21.7 kJ/mol'],
 ['Cu2(dobdc)','Queen et al.','Comprehensive study of carbon dioxide adsorption in the metal-organic frameworks M2(dobdc) (M=Mg,Mn,Fe,Co,Ni,Cu,Zn)','Chemical Science',2014,'5','4569-4581','10.1039/C4SC02064B','https://doi.org/10.1039/C4SC02064B','Cu2(dobdc) low-coverage Qst 22.1 kJ/mol at 0.1 CO2 per M2+'],
 ['HKUST-1','Vrtovec et al.','Structural and CO2 Capture Properties of Ethylenediamine-Modified HKUST-1 Metal-Organic Framework','Crystal Growth & Design',2020,'20','5455-5465','10.1021/acs.cgd.0c00667','https://doi.org/10.1021/acs.cgd.0c00667','pristine sample zero-coverage enthalpy 20.3 kJ/mol; illustrates sample-specific value'],
]
write_csv(OUT/'literature_sources'/'validated_primary_literature_sources.csv',['dataset_item','authors','title','journal','year','volume','pages','doi','doi_url','relevance'],sources)

# inclusion/exclusion audit
excl=[
 ['Cu-BTT','included','Cu framework; direct experimental zero-coverage Qst; conventional single-Cu OMS benchmark'],
 ['Cu-BTTri','included','Cu framework; direct experimental zero-coverage Qst; conventional single-Cu OMS benchmark'],
 ['Cu2(dobdc)','included with dagger','Cu framework; structurally characterized single-Cu OMS; value is low-coverage (0.1 CO2/Cu), not strict zero coverage'],
 ['HKUST-1','included with variability note','canonical Cu paddlewheel OMS; selected primary source gives a direct pristine zero-coverage value; literature values vary with sample/method'],
 ['Cu-TDPAT historical 2012','secondary marker only','same target material; historical zero-loading Qst cross-check, not an independent benchmark'],
 ['Mg-/Ni-/Co-MOF-74','excluded from panel e','different metal chemistry; useful broad adsorption benchmarks but not matched Cu-site comparison'],
 ['Fe-BTTri / Fe-BTT','excluded from panel e','different metal chemistry'],
 ['UTSA-16','excluded','not a Cu framework; old package incorrectly labelled it Cu-based'],
 ['PCN-14','not used in validated main panel','Cu paddlewheel framework but old package value was not traced to a directly comparable experimental zero-coverage CO2 Qst during this rebuild'],
 ['NOTT-101','not used in validated main panel','Cu paddlewheel framework but old package value was not traced to a directly comparable experimental zero-coverage CO2 Qst during this rebuild'],
 ['Cu(TATB) and other specialized high-Qst Cu MOFs','not used','panel e is a chemically matched representative conventional single-Cu OMS comparison, not an exhaustive Cu-MOF leaderboard; specialized pore/functional motifs can exceed Cu-TDPAT'],
 ['Old uptake comparison','retired','Cu-TDPAT total capacity is not the central distinguishing feature and heterogeneous literature uptake conditions can distract from the cooperative-site thermodynamic story'],
 ['Old selectivity-Qst bubble map','retired','literature selectivities were not all demonstrated to use a harmonized definition/condition; replaced by internally consistent model-derived site decomposition']
]
write_csv(OUT/'literature_sources'/'benchmark_inclusion_exclusion_audit.csv',['material_or_dataset','status','reason'],excl)

# Panel f model-derived contribution dataset, 298 K
P_f=np.r_[np.linspace(0,0.02,120,endpoint=False),np.linspace(0.02,0.2,280)]
f_rows=[]
for P in P_f:
    c=tsl_components(float(P),298,site_params); total=sum(c)
    fracs=[(x/total*100 if total>0 else np.nan) for x in c]
    f_rows.append([float(P),total,*c,*fracs])
write_csv(OUT/'site_contributions'/'panel_f_site_contributions_298K.csv',['pressure_bar','total_model_mmol_g','DMS1_mmol_g','DMS2_mmol_g','remaining_mmol_g','DMS1_fraction_pct','DMS2_fraction_pct','remaining_fraction_pct'],f_rows)
selected=[]
for P in [0.001,0.005,0.01,0.05,0.10,0.15]:
    c=tsl_components(P,298,site_params); total=sum(c); selected.append([P,total,*c,*[x/total*100 for x in c]])
write_csv(OUT/'site_contributions'/'panel_f_selected_pressures_summary.csv',['pressure_bar','total_mmol_g','DMS1_mmol_g','DMS2_mmol_g','remaining_mmol_g','DMS1_pct','DMS2_pct','remaining_pct'],selected)

# ---------- figures ----------
plt.rcParams.update({'font.size':8.5,'axes.titlesize':10,'axes.labelsize':9,'legend.fontsize':7.5,'xtick.labelsize':8,'ytick.labelsize':8,'font.family':'DejaVu Sans','axes.linewidth':0.8})
colors_T={278:'#1f77b4',288:'#2ca02c',298:'#d62728',308:'#9467bd'}
site_colors=['#8B1E1E','#C94B0C','#6B7C93']

def panel_a(ax):
    for T in Ts:
        xx=[r[3] for r in exp_ads if r[0]==T]; yy=[r[4] for r in exp_ads if r[0]==T]
        ax.scatter(xx,yy,s=12,color=colors_T[T],edgecolor='white',linewidth=0.35,zorder=3,label=f'{T} K data')
        mm=[r for r in model_rows if r[0]==T]
        ax.plot([r[1] for r in mm],[r[2] for r in mm],color=colors_T[T],lw=1.6,label=f'{T} K global TSL')
    ax.set(xlim=(0,1.0),ylim=(0,None),xlabel='Pressure (bar)',ylabel=r'CO$_2$ uptake (mmol g$^{-1}$)',title=r'CO$_2$ isotherms and global thermodynamic TSL model')
    ax.grid(alpha=.18,lw=.5)
    # compact legend one label per T with data/model explained separately
    handles=[]; labels=[]
    for T in Ts:
        h,=ax.plot([],[],color=colors_T[T],marker='o',ms=4,lw=1.3); handles.append(h); labels.append(f'{T} K')
    ax.legend(handles,labels,ncol=2,loc='lower right',frameon=True,title='symbols: data | lines: model',title_fontsize=7)
    iax=inset_axes(ax,width='43%',height='43%',loc='upper left',borderpad=1.0)
    for T in Ts:
        xx=[r[3] for r in exp_ads if r[0]==T and r[3]<=0.15]; yy=[r[4] for r in exp_ads if r[0]==T and r[3]<=0.15]
        iax.scatter(xx,yy,s=7,color=colors_T[T],edgecolor='white',linewidth=.2,zorder=3)
        mm=[r for r in model_rows if r[0]==T and r[1]<=0.15]
        iax.plot([r[1] for r in mm],[r[2] for r in mm],color=colors_T[T],lw=.9)
    iax.axvline(0.15,color='0.4',lw=.7,ls='--')
    iax.set_xlim(0,0.15); iax.set_ylim(0,None); iax.set_title('Low-pressure region',fontsize=7.5,pad=2); iax.tick_params(labelsize=6); iax.grid(alpha=.15,lw=.4)

def panel_b(ax):
    x=np.array([r[0] for r in qst_rows]); y=np.array([r[1] for r in qst_rows])
    ax.plot(x,y,lw=1.8,color='#0B5E8E'); ax.fill_between(x,y,y.min()-1,color='#0B5E8E',alpha=.10)
    ax.scatter([x[0]],[y[0]],s=28,color='#8B1E1E',zorder=4)
    ax.annotate(f'near-zero loading\n{y[0]:.1f} kJ mol$^{{-1}}$',xy=(x[0],y[0]),xytext=(0.8,48.8),arrowprops=dict(arrowstyle='->',lw=.7,color='0.25'),fontsize=7.5)
    ax.set(xlabel=r'CO$_2$ loading (mmol g$^{-1}$)',ylabel=r'$Q_{st}$ (kJ mol$^{-1}$)',title=r'Coverage-dependent $Q_{st}$')
    ax.grid(alpha=.18,lw=.5)

def panel_c(ax):
    ax.set_xlim(0,1); ax.set_ylim(0,1); ax.axis('off'); ax.set_title('Site-resolved adsorption model')
    box=FancyBboxPatch((.09,.18),.82,.66,boxstyle='round,pad=0.02,rounding_size=0.05',fc='#F8FAFC',ec='#CBD5E1',lw=1.0); ax.add_patch(box)
    # edges
    ax.plot([.30,.66],[.63,.63],color='#CBD5E1',lw=1.7,zorder=1); ax.plot([.30,.49],[.63,.34],color='#CBD5E1',lw=1.7,zorder=1); ax.plot([.66,.49],[.63,.34],color='#CBD5E1',lw=1.7,zorder=1)
    for (x,y,c,lbl,sub) in [(.30,.63,site_colors[0],'DMS1','strong Cu-Cu'),(.66,.63,site_colors[1],'DMS2','secondary Cu-Cu'),(.49,.34,site_colors[2],'other','weaker framework')]:
        ax.add_patch(Circle((x,y),.085,fc=c,ec='white',lw=1.1,zorder=3)); ax.text(x,y,lbl,ha='center',va='center',color='white',weight='bold',fontsize=8); ax.text(x,y-.105,sub,ha='center',va='top',color='#475569',fontsize=6.8)
    for x0,y0,x1,y1 in [(.05,.87,.23,.70),(.96,.86,.73,.70),(.50,.95,.50,.72)]: ax.annotate('',xy=(x1,y1),xytext=(x0,y0),arrowprops=dict(arrowstyle='-|>',lw=.8,color='#475569'))
    ax.text(.50,.93,r'CO$_2$',ha='center',va='bottom',weight='bold',color='#334155')
    ax.text(.50,.075,'Global TSL interpretation\nlinks uptake to site-resolved thermodynamics',ha='center',va='center',fontsize=7,color='#475569')

def panel_d(ax):
    vals=[p['minus_deltaH_ads_kJ_mol'] for p in site_params]; labels=[p['site'] for p in site_params]
    bars=ax.bar(labels,vals,color=site_colors,width=.62,edgecolor='#333333',lw=.5)
    for b,p in zip(bars,site_params):
        ax.text(b.get_x()+b.get_width()/2,b.get_height()+1.0,f"{p['minus_deltaH_ads_kJ_mol']:.1f}",ha='center',va='bottom',fontsize=8,weight='bold')
        ax.text(b.get_x()+b.get_width()/2,6.0,r'$q_{sat}$'+f"\n{p['qsat_mmol_g']:.2f}",ha='center',va='center',fontsize=7,color='white',weight='bold')
    ax.set(ylabel=r'$-\Delta H_{ads}$ (kJ mol$^{-1}$)',title='Site-specific thermodynamics',ylim=(0,60)); ax.grid(axis='y',alpha=.18,lw=.5); ax.set_axisbelow(True)

def panel_e(ax):
    mats=[r[0] for r in lit_rows]; vals=[r[1] for r in lit_rows]
    mats=[(r'Cu$_2$(dobdc)$^\dagger$ / Cu-MOF-74' if m.startswith('Cu2(dobdc)') else m) for m in mats]
    y=np.arange(len(mats))[::-1]
    cols=[site_colors[0]]+['#9AAABD']*(len(mats)-1)
    ax.barh(y,vals,color=cols,edgecolor='#4B5563',lw=.5,height=.62)
    for yi,v in zip(y,vals): ax.text(v+.7,yi,f'{v:.1f}',va='center',fontsize=7.5,weight='bold' if yi==y[0] else 'normal')
    # historical point on Cu-TDPAT row
    ax.scatter([historic_qst],[y[0]],marker='D',s=30,facecolors='white',edgecolors='#8B1E1E',lw=1.2,zorder=5)
    ax.text(historic_qst-1.0,y[0]-.42,'2012: 42.2',ha='right',va='center',fontsize=6.7,color='#8B1E1E')
    ax.set_yticks(y); ax.set_yticklabels(mats); ax.set_xlim(0,56); ax.set_xlabel(r'Low-/zero-coverage $Q_{st}$ (kJ mol$^{-1}$)'); ax.set_title('Cu-site affinity benchmark')
    ax.grid(axis='x',alpha=.18,lw=.5); ax.set_axisbelow(True)

def panel_f(ax):
    P=np.array([r[0] for r in f_rows]); d1=np.array([r[2] for r in f_rows]); d2=np.array([r[3] for r in f_rows]); rem=np.array([r[4] for r in f_rows]); total=np.array([r[1] for r in f_rows])
    ax.stackplot(P,d1,d2,rem,labels=['DMS1','DMS2','remaining sites'],colors=site_colors,alpha=.86)
    ax.plot(P,total,color='#1F2937',lw=1.2,label='total model')
    ax.axvline(.15,color='#374151',ls='--',lw=.8)
    c=tsl_components(.15,298,site_params); tot=sum(c); pct=[100*x/tot for x in c]
    ax.text(.98,.96,f'at 0.15 bar\nDMS1 {pct[0]:.0f}% | DMS2 {pct[1]:.0f}%\nremaining {pct[2]:.0f}%',transform=ax.transAxes,ha='right',va='top',fontsize=6.6,color='#374151',bbox=dict(boxstyle='round,pad=0.25',fc='white',ec='none',alpha=.82))
    c1=tsl_components(.001,298,site_params); p1=100*c1[0]/sum(c1)
    ax.text(.006,.25,f'DMS1 provides ~{p1:.0f}%\nof modeled uptake\nat 0.001 bar',fontsize=6.8,color='white',weight='bold',va='center')
    ax.set(xlim=(0,.20),xlabel='Pressure (bar)',ylabel=r'Modeled uptake contribution (mmol g$^{-1}$)',title='298 K site contribution decomposition')
    ax.legend(loc='upper left',fontsize=6.7,frameon=True,ncol=2); ax.grid(alpha=.12,lw=.4); ax.set_axisbelow(True)

# individual panels
panel_funcs=[panel_a,panel_b,panel_c,panel_d,panel_e,panel_f]
panel_dirs=['isotherms','isosteric_heat','site_schematic','site_thermodynamics','literature_comparison','site_contributions']
for i,(func,d) in enumerate(zip(panel_funcs,panel_dirs)):
    fig,ax=plt.subplots(figsize=(5.0,3.6)); func(ax); fig.tight_layout();
    fig.savefig(OUT/d/f'Figure2_panel_{chr(97+i)}_VALIDATED.png',dpi=350,bbox_inches='tight')
    fig.savefig(OUT/d/f'Figure2_panel_{chr(97+i)}_VALIDATED.pdf',bbox_inches='tight')
    plt.close(fig)

# composite
fig,axs=plt.subplots(3,2,figsize=(7.4,9.0),constrained_layout=False)
for i,(ax,func) in enumerate(zip(axs.flat,panel_funcs)):
    func(ax); ax.text(-.12,1.06,chr(97+i),transform=ax.transAxes,fontsize=12,weight='bold',va='top')
fig.suptitle(r'Figure 2. CO$_2$ adsorption thermodynamics and cooperative-site interpretation in Cu-TDPAT',fontsize=12.5,y=.995)
fig.tight_layout(rect=[0,.01,1,.975],h_pad=2.1,w_pad=1.2)
fig.savefig(OUT/'figures'/'Figure2_FINAL_REBUILT_VALIDATED.png',dpi=450,bbox_inches='tight')
fig.savefig(OUT/'figures'/'Figure2_FINAL_REBUILT_VALIDATED.pdf',bbox_inches='tight')
plt.close(fig)

