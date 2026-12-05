from structure_io import read_block
"""Recalculate unit-cell composition from literal CIF symmetry and atom-site fractions.
Raw CIFs are never edited. Generates atom tables, metadata, guest counts and neutron profile.
"""
from pathlib import Path
import argparse, collections, csv, math
import gemmi, numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
H=ROOT/'historical_v3'
S=ROOT/'crystallography/source'
FILES=[('Activated',ROOT/'data/crystallography/activated_1950131.cif'),('Synchrotron 50 Torr',ROOT/'data/crystallography/synchrotron_50_torr.cif'),('Synchrotron L1',ROOT/'data/crystallography/synchrotron_l1.cif'),('Synchrotron L2',ROOT/'data/crystallography/synchrotron_l2.cif'),('Lab L1',ROOT/'data/crystallography/lab_l1_2307540.cif'),('Lab L2',ROOT/'data/crystallography/lab_l2_2307539.cif'),('Lab L3',ROOT/'data/crystallography/lab_l3_2307537.cif'),('Humid',ROOT/'data/crystallography/humid_co2_water.cif'),('Neutron bare',ROOT/'data/crystallography/neutron_activated.cif'),('Neutron loaded',ROOT/'data/crystallography/neutron_co2_2307533.cif'),('Activated reference 1950132',ROOT/'data/crystallography/activated_reference_1950132.cif'),('Activated reference 1950135',ROOT/'data/crystallography/activated_reference_1950135.cif')]
# Explicit guest carbon mapping: includes symmetry-centred and alternative carbon positions.
GC=[[], ['C01F', 'C11'], ['C01G', 'C01C', 'C3'], ['C1', 'C2', 'C3', 'C4', 'C5'], ['C01F', 'C01H'], ['C01E', 'C01G', 'C01L', 'C17', 'C1', 'C3', 'C5', 'C10', 'C2'], ['C01B', 'C01C', 'C01L', 'C01Q', 'C4', 'C10', 'C1', 'C2', 'C9', 'C5', 'C6'], ['C01K', 'C6', 'C0AA', 'C16', 'C2', 'C4AA'], [], ['C1a', 'C2a', 'C3a', 'C4a'], [], []]
# For deposited L2/L3, identify guest C by explicitly distinguishing full-occupancy guest labels below.
WATER={'O00D','O00R','O00X','O01H','O01M','O01N','O01S','O1','O2AA','O3AA','O4AA','O5AA','O6AA'}
M=sum(gemmi.Element(e).weight*n for e,n in [('C',27),('H',12),('Cu',3),('N',6),('O',12)])
META=['_cell_length_a','_cell_length_b','_cell_length_c','_cell_angle_alpha','_cell_angle_beta','_cell_angle_gamma','_cell_volume','_cell_formula_units_Z','_chemical_formula_sum','_diffrn_ambient_temperature','_cell_measurement_temperature','_diffrn_radiation_wavelength','_diffrn_radiation_probe','_diffrn_measurement_device_type','_exptl_absorpt_correction_type','_exptl_absorpt_process_details','_computing_structure_solution','_computing_structure_refinement','_diffrn_reflns_number','_reflns_number_total','_reflns_number_gt','_diffrn_reflns_av_R_equivalents','_refine_ls_R_factor_gt','_refine_ls_R_factor_all','_refine_ls_wR_factor_ref','_refine_ls_goodness_of_fit_ref','_refine_ls_number_parameters','_refine_ls_number_restraints','_pd_proc_ls_prof_R_factor','_pd_proc_ls_prof_wR_factor','_refine_ls_goodness_of_fit_all']
def read(b,k):
 v=b.find_value(k);return gemmi.cif.as_string(v) if v and v not in ('?','.') else ''
def run(out):
 out.mkdir(parents=True,exist_ok=True); allrows=[]; summaries=[]; meta=[]
 for i,(name,path) in enumerate(FILES):
  b=read_block(str(path))[0]; s=gemmi.make_small_structure_from_block(b); sg=gemmi.find_spacegroup_by_name(s.spacegroup_hm); ops=list(sg.operations()); rows=[]; counts=collections.defaultdict(float)
  loop=b.find_loop('_atom_site_label').get_loop(); tags=[x.lower() for x in loop.tags]; raw={}
  for j in range(0,len(loop.values),len(tags)):
   d=dict(zip(tags,loop.values[j:j+len(tags)]));raw[d['_atom_site_label']]=d
  for a in s.sites:
   v=[a.fract.x,a.fract.y,a.fract.z]; points=[]
   for op in ops:
    p=np.array(op.apply_to_xyz(v));p%=1
    if not any(np.max(abs((p-q)-np.rint(p-q)))<2e-5 for q in points):points.append(p)
   m=len(points);d=raw[a.label]; elem=a.element.name; n=m*a.occ;counts[elem]+=n
   declared=d.get('_atom_site_symmetry_multiplicity','');order=d.get('_atom_site_site_symmetry_order','');
   if declared not in ('','?','.') and int(declared)!=m:raise ValueError((name,a.label,declared,m))
   if order not in ('','?','.') and int(order)*m!=len(ops):raise ValueError((name,a.label,order,m))
   role='water-assigned O' if name=='Humid' and a.label in WATER else 'CO2 C' if a.label in GC[i] else ''
   rows.append(dict(model=name,source=str(path.relative_to(ROOT)),label=a.label,element=elem,x=d['_atom_site_fract_x'],y=d['_atom_site_fract_y'],z=d['_atom_site_fract_z'],U=d.get('_atom_site_u_iso_or_equiv',''),occupancy=d['_atom_site_occupancy'],multiplicity=m,atoms_per_cell=n,disorder_assembly=d.get('_atom_site_disorder_assembly',''),disorder_group=d.get('_atom_site_disorder_group',''),assignment=role))
  cu=counts['Cu']; nc=counts['C']-9*cu; no=counts['O']-4*cu; nw=no-2*nc
  assert abs(cu-48)<1e-7 and abs(counts['N']-96)<1e-7 and abs(counts['H']-192)<1e-7,(name,counts)
  if GC[i]:assert abs(sum(r['atoms_per_cell'] for r in rows if r['assignment']=='CO2 C')-nc)<1e-7,(name,nc)
  if name=='Humid':assert abs(sum(r['atoms_per_cell'] for r in rows if r['assignment']=='water-assigned O')-nw)<1e-7
  summaries.append(dict(model=name,source=str(path.relative_to(ROOT)),Cu_per_cell=cu,C_per_cell=counts['C'],O_per_cell=counts['O'],CO2_per_cell=nc,CO2_per_Cu=nc/cu,CO2_mmol_g_dry=1000*nc/(cu/3*M),water_O_equivalent_per_cell=nw if name=='Humid' else 0,water_O_equivalent_per_Cu=nw/cu if name=='Humid' else 0,O_residual_after_CO2=no-2*nc,framework_formula_units=cu/3,dry_formula_mass=M,atom_rows=len(rows),temperature_K=read(b,'_diffrn_ambient_temperature'),wavelength_A=read(b,'_diffrn_radiation_wavelength'),a_A=read(b,'_cell_length_a'),c_A=read(b,'_cell_length_c'),volume_A3=read(b,'_cell_volume')))
  meta.append(dict(model=name,source=str(path.relative_to(ROOT)),space_group=s.spacegroup_hm,**{k:read(b,k) for k in META})); allrows.extend(rows)
  pd.DataFrame(rows).to_csv(out/f'atomic_{i+1:02d}.csv',index=False)
 pd.DataFrame(allrows).to_csv(out/'all_atomic_sites.csv',index=False);pd.DataFrame(summaries).to_csv(out/'cell_populations.csv',index=False);pd.DataFrame(meta).to_csv(out/'refinement_metadata.csv',index=False)
 # Neutron profile: the CIF explicitly supplies observed, calculated, background and weights.
 b=read_block(str(FILES[9][1]))[0]; arr=np.array([[gemmi.cif.as_number(x) for x in row] for row in b.find(['_pd_meas_intensity_total','_pd_calc_intensity_total','_pd_proc_intensity_bkg_calc','_pd_proc_ls_weight'])]);x=gemmi.cif.as_number(b.find_value('_pd_proc_2theta_range_min'))+gemmi.cif.as_number(b.find_value('_pd_proc_2theta_range_inc'))*np.arange(len(arr)); diff=arr[:,0]-arr[:,1]; df=pd.DataFrame({'two_theta_deg':x,'observed':arr[:,0],'calculated':arr[:,1],'background':arr[:,2],'weight':arr[:,3],'difference':diff});df.to_csv(out/'neutron_profile.csv',index=False)
 mask=arr[:,3]>0
 rp=float(np.sum(abs(diff[mask]))/np.sum(abs(arr[mask,0]))); rwp=float(np.sqrt(np.sum(arr[mask,3]*diff[mask]**2)/np.sum(arr[mask,3]*arr[mask,0]**2)))
 pd.DataFrame([{'points_total':len(x),'points_used':int(mask.sum()),'points_excluded':int((~mask).sum()),'Rp_recomputed':rp,'Rwp_recomputed':rwp,'Rp_CIF':gemmi.cif.as_number(b.find_value('_pd_proc_ls_prof_R_factor')),'Rwp_CIF':gemmi.cif.as_number(b.find_value('_pd_proc_ls_prof_wR_factor'))}]).to_csv(out/'neutron_profile_audit.csv',index=False)
 assert abs(rp-0.02115)<5e-6 and abs(rwp-0.02432)<5e-6
 fig,ax=plt.subplots(figsize=(8,3.5)); ax.plot(x[mask],arr[mask,0],'.',ms=1.7,color='#242424',label='Observed');ax.plot(x,np.where(mask,arr[:,1],np.nan),lw=.9,color='#b04434',label='Calculated');offset=-max(arr[mask,0])*.12;ax.plot(x,np.where(mask,diff+offset,np.nan),lw=.65,color='#32678a',label='Difference (offset)');ax.axhline(offset,lw=.4,color='gray');ax.set(xlabel=r'$2\theta$ (degrees)',ylabel='Intensity (counts)',xlim=(x[mask][0],x[mask][-1]));ax.legend(frameon=False,ncol=3,loc='upper right');fig.tight_layout();fig.savefig(out/'neutron_profile.pdf');plt.close(fig)
 print(pd.DataFrame(summaries)[['model','CO2_per_cell','CO2_per_Cu','water_O_equivalent_per_cell','O_residual_after_CO2']].to_string(index=False))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=Path);run(p.parse_args().out)
