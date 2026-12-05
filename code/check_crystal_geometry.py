from structure_io import read_block
"""Check printed Cu–Cu and Cu–guest O distances against all supplied CIFs.
Distances use symmetry-expanded sites and minimum image for these orthogonal cells.
This does not estimate distance e.s.d.s, determine final viewing matrices or certify site assignments.
"""
from pathlib import Path
import argparse
import gemmi,numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1]

def run(out):
    out.mkdir(parents=True,exist_ok=True);rows=[];guests=[]
    paths=[ROOT/'data/crystallography/activated_1950131.cif',*[ROOT/'data/crystallography'/x for x in ['lab_l1_2307540.cif','lab_l2_2307539.cif','lab_l3_2307537.cif']],ROOT/'data/crystallography/synchrotron_50_torr.cif',ROOT/'data/crystallography/humid_co2_water.cif']
    for path in paths:
        block=read_block(str(path)).sole_block();s=gemmi.make_small_structure_from_block(block)
        assert np.allclose([s.cell.alpha,s.cell.beta,s.cell.gamma],90), 'minimum image implementation assumes orthogonal axes'
        scale=np.array([s.cell.a,s.cell.b,s.cell.c]);cu=[x for x in s.get_all_unit_cell_sites() if x.element.name=='Cu'];fr=np.array([[x.fract.x,x.fract.y,x.fract.z] for x in cu]);d=fr[:,None,:]-fr[None,:,:];d-=np.rint(d);ds=np.linalg.norm(d*scale,axis=2)
        targets=([6.542,6.883] if path.name=='synchrotron_50_torr.cif' else [6.393,6.900] if path.name=='humid_co2_water.cif' else [6.547,6.903])
        for target in targets:
            i,j=np.unravel_index(np.argmin(abs(ds-target)),ds.shape);rows.append({'cif':path.name,'block':block.name,'artwork_target_A':target,'nearest_candidate_A':float(ds[i,j]),'absolute_difference_A':abs(float(ds[i,j])-target),'label1':cu[i].label,'label2':cu[j].label,'fractional1':str(fr[i].tolist()),'fractional2':str(fr[j].tolist()),'minimum_image_delta':str(d[i,j].tolist())})
        if path.name=='lab_l1_2307540.cif':
            for lab,target in [('O00Y',2.635),('O01G',2.933)]:
                o=next(x for x in s.sites if x.label==lab);dd=fr-np.array([o.fract.x,o.fract.y,o.fract.z]);dd-=np.rint(dd);dist=np.linalg.norm(dd*scale,axis=1);i=int(dist.argmin());guests.append({'cif':path.name,'O_label':lab,'Cu_label':cu[i].label,'occupancy':o.occ,'distance_A':dist[i],'printed_distance_A':target,'difference_A':abs(dist[i]-target)})
    pd.DataFrame(rows).to_csv(out/'Cu_Cu_candidate_distances.csv',index=False);pd.DataFrame(guests).to_csv(out/'L1_Cu_CO2_contact_distances.csv',index=False)
    print(pd.DataFrame(rows).to_string(index=False));print(pd.DataFrame(guests).to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path,required=True);run(p.parse_args().out)
