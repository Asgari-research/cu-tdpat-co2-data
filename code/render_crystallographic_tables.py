"""Render the SI crystallographic tables from audited open-format datasets."""
from pathlib import Path
import argparse,json,re,pandas as pd
ROOT=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);p.add_argument('--data',type=Path,default=ROOT/'data/crystallography/derived');args=p.parse_args();out=args.out;out.parent.mkdir(parents=True,exist_ok=True)
a=args.data
meta=pd.read_csv(a/'refinement_metadata.csv',dtype=str).fillna('');pop=pd.read_csv(a/'cell_populations.csv');atoms=pd.read_csv(a/'all_atomic_sites.csv',dtype=str).fillna('')
templates=json.loads((ROOT/'data/crystallography/si_table_templates.json').read_text());prefix=templates['prefix'];blocks=templates['blocks']
pretty=lambda s:s.replace('Lab L','Laboratory L').replace('Activated reference ','Ref. ')
def val(x):return '--' if pd.isna(x) or str(x) in ('','.','?','nan') else str(x)
def row(xs):return ' & '.join(val(x) for x in xs)+r'\\'+'\n'
def tab(template,rows):return template.split(r'\endlastfoot')[0]+r'\endlastfoot'+'\n'+''.join(rows)+r'\end{longtable}'+'\n'
parts=[prefix,'\\small\n',tab(blocks[0],[row([pretty(x.model),f'{x.CO2_per_cell:.3f}',f'{x.CO2_per_Cu:.4f}',f'{x.CO2_mmol_g_dry:.3f}',f'{x.water_O_equivalent_per_cell:.3f}',f'{x.water_O_equivalent_per_Cu:.4f}']) for x in pop.itertuples()]),'\\normalsize\n\\small\n']
parts.append(tab(blocks[1],[row([pretty(x['model']),x['_cell_measurement_temperature'] or x['_diffrn_ambient_temperature'],x['_diffrn_radiation_wavelength'],x['_cell_length_a'],x['_cell_length_c'],x['_cell_volume']]) for _,x in meta.iterrows()]));parts.append('\\normalsize\n\\small\n')
parts.append(tab(blocks[2],[row([pretty(x['model']),*[x[k] for k in ['_diffrn_reflns_number','_reflns_number_total','_diffrn_reflns_av_R_equivalents','_refine_ls_R_factor_gt','_refine_ls_wR_factor_ref','_refine_ls_goodness_of_fit_ref','_refine_ls_number_parameters']]]) for _,x in meta.iterrows() if not x['model'].startswith('Neutron')]))
parts.append('\\normalsize\n')
for x in pop.itertuples():
 caption=f'{pretty(x.model)}: complete asymmetric-unit atomic-site list. CO$_2$: {x.CO2_per_cell:.3f} per cell, {x.CO2_per_Cu:.4f} per Cu. Water-assigned oxygen equivalents: {x.water_O_equivalent_per_cell:.3f} per cell, {x.water_O_equivalent_per_Cu:.4f} per Cu. Coordinates, occupancy and displacement parameters include refinement standard uncertainties where reported; $m$ is the symmetry multiplicity. '
 template=re.sub(r'\\caption\{.*?\}\\\\',lambda _:r'\caption{'+caption+r'}\\',blocks[3],count=1,flags=re.S)
 parts.append('\\begingroup\\footnotesize\\setlength{\\tabcolsep}{4pt}\\renewcommand{\\arraystretch}{1.0}\n')
 parts.append(tab(template,[row([z['label'].replace('_',r'\_'),z['element'],z['x'],z['y'],z['z'],z['U'],z['occupancy'],z['multiplicity'],z['disorder_group'],{'CO2 C':'C','water-assigned O':'W'}.get(z['assignment'],'--')]) for _,z in atoms[atoms.model==x.model].iterrows()]));parts.append('\\endgroup\n')
parts.append(r'\noindent In the guest column, C denotes a CO$_2$ carbon site and W a water-assigned oxygen site. The remaining atoms include the framework and CO$_2$ oxygen sites. Full disorder identifiers and unrounded symmetry-weighted counts are available in the companion numerical repository.'+'\n');out.write_text(''.join(parts))
