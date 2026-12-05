from structure_io import read_block
"""Extract literal humid refinement data and symmetry-aware central contact distances. No re-refinement."""
from pathlib import Path
import argparse,gemmi,numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1]
def run(out):
 out.mkdir(parents=True,exist_ok=True)
 b=read_block(str(ROOT/'data/crystallography/humid_co2_water.cif')).sole_block();s=gemmi.make_small_structure_from_block(b); a={x.label:x for x in s.sites};ops=list(s.spacegroup.operations()); cell=s.cell
 tags=['_cell_length_a','_cell_length_b','_cell_length_c','_cell_volume','_cell_formula_units_Z','_cell_measurement_temperature','_diffrn_ambient_temperature','_diffrn_radiation_wavelength','_diffrn_measurement_device_type','_exptl_absorpt_correction_type','_diffrn_reflns_number','_reflns_number_total','_reflns_number_gt','_diffrn_reflns_av_R_equivalents','_refine_ls_R_factor_gt','_refine_ls_R_factor_all','_refine_ls_wR_factor_ref','_refine_ls_goodness_of_fit_ref','_refine_ls_number_parameters','_refine_ls_number_restraints','_refine_diff_density_max','_refine_diff_density_min','_chemical_formula_sum','_chemical_formula_weight']
 pd.DataFrame([(t,b.find_value(t)) for t in tags],columns=['tag','literal_value']).to_csv(out/'humid_metadata.csv',index=False)
 labels=list(b.find_values('_atom_site_label')); oc=dict(zip(labels,b.find_values('_atom_site_occupancy'))); order=dict(zip(labels,b.find_values('_atom_site_site_symmetry_order')))
 pd.DataFrame([(x.label,x.element.name,*list(x.fract),oc[x.label],order[x.label],len(ops)//int(order[x.label])) for x in s.sites],columns=['label','element','fractional_x','fractional_y','fractional_z','cif_occupancy','site_symmetry_order','multiplicity']).to_csv(out/'humid_atom_sites.csv',index=False)
 pairs=[('Cu01','Cu01',13,'DMS1 candidate pair'),('Cu02','Cu02',3,'DMS2 candidate pair'),('O00D','Cu01',1,'axial oxygen'),('O00R','Cu03',1,'axial oxygen'),('O00X','Cu04',1,'axial oxygen'),('O1','Cu02',1,'mixed-site oxygen'),('O2','Cu02',1,'CO2 oxygen'),('O3','H019',5,'linker CO2 oxygen / riding H'),('O01H','H019',5,'linker water-assigned oxygen / riding H')]
 rows=[]
 for x,y,i,desc in pairs:
  op=ops[i-1];f=np.array(op.apply_to_xyz(list(a[y].fract)))-np.array(list(a[x].fract)); f-=np.round(f); p=cell.orthogonalize(gemmi.Fractional(*f)); d=p.length();rows.append((x,y,op.triplet(),d,oc[x],oc[y],desc))
 pd.DataFrame(rows,columns=['atom1','atom2','symmetry_atom2','distance_A','occupancy_atom1','occupancy_atom2','interpretation']).to_csv(out/'humid_contacts.csv',index=False)
 print(pd.DataFrame(rows).to_string(index=False,header=False))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);run(p.parse_args().out)
