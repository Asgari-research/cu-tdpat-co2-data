#!/usr/bin/env python3
"""Rebuild Cu-TDPAT numerical evidence in an isolated output directory."""
from pathlib import Path
import argparse, json, hashlib, subprocess, sys, os, shutil
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np, pandas as pd
from PIL import Image
ROOT=Path(__file__).resolve().parent
TASKS=['audit_all_crystals','check_crystal_geometry','audit_humid_cif','rebuild_figure2','audit_original_fit','plot_adsorption_fits','rebuild_occupancies','update_figure4_panel','reconstruct_humid_spectra','rebuild_figure6','update_figure6_integral','redraw_final_tables']
def compare(a,b,category,rows):
    x,y=pd.read_csv(a),pd.read_csv(b)
    assert list(x.columns)==list(y.columns) and x.shape==y.shape,(a,b,x.shape,y.shape)
    numeric=x.select_dtypes(include='number').columns
    errors=[]
    for c in numeric:
        av,bv=x[c].to_numpy(float),y[c].to_numpy(float)
        assert np.allclose(av,bv,rtol=1e-10,atol=1e-8,equal_nan=True),(category,a,c)
        z=np.abs(av-bv);errors.extend(z[np.isfinite(z)].tolist())
    rows.append(dict(category=category,file=a.name,numeric_columns=len(numeric),max_abs_error=max(errors,default=0),passed=True))
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path,default=ROOT/'runs/full');p.add_argument('--figure',choices=['all','1','2','3','4','5','6'],default='all');p.add_argument('--workers',type=int,default=4);a=p.parse_args();o=a.out.resolve();o.mkdir(parents=True,exist_ok=False)
    subset={'1':['check_crystal_geometry','audit_all_crystals'],'2':['rebuild_figure2','audit_original_fit','plot_adsorption_fits'],'3':['audit_all_crystals','check_crystal_geometry','rebuild_occupancies'],'4':['update_figure4_panel'],'5':['audit_humid_cif','reconstruct_humid_spectra'],'6':['rebuild_figure6','update_figure6_integral']}
    tasks=TASKS if a.figure=='all' else subset[a.figure];status=[];rows=[]
    def execute(name):
        dest=o/name;log=o/(name+'.log');print('Running',name,flush=True)
        with log.open('w') as f:r=subprocess.run([sys.executable,str(ROOT/'code'/f'{name}.py'),'--out',str(dest)],stdout=f,stderr=subprocess.STDOUT,env={**os.environ,'MPLBACKEND':'Agg','OPENBLAS_NUM_THREADS':'1'})
        return name,r.returncode
    with ThreadPoolExecutor(max_workers=max(1,a.workers)) as pool:
        for future in as_completed([pool.submit(execute,name) for name in tasks]):
            name,rc=future.result();status.append({'task':name,'exit_code':rc});(o/'run_status.json').write_text(json.dumps(status,indent=2))
    if any(x['exit_code'] for x in status):raise RuntimeError('One or more tasks failed; see task logs.')
    if 'rebuild_figure2' in tasks:
        base=ROOT/'data/figure_02'; dest=o/'rebuild_figure2'
        for folder in ['isotherms','isosteric_heat','site_schematic','site_thermodynamics','literature_comparison','site_contributions','literature_sources']:
            for ref in sorted((base/folder).glob('*.csv')):
                if ref.name=='supplemental_context_sources.csv':continue # static bibliography, not generated
                compare(ref,dest/folder/ref.name,'figure_2',rows)
    if 'plot_adsorption_fits' in tasks:
        for f in ['adsorption_fit_points.csv','adsorption_fit_curves.csv','adsorption_fit_quality.csv']:compare(ROOT/'data/figure_02/si_fits'/f,o/'plot_adsorption_fits'/f,'si_adsorption_fits',rows)
    if 'update_figure4_panel' in tasks:compare(ROOT/'data/figure_04/relative_band_heights.csv',o/'update_figure4_panel/panel4d_candidate_recomputed.csv','figure_4',rows)
    if 'reconstruct_humid_spectra' in tasks:
        for f in ['air_dosing.csv','co2_after_hydration.csv','co2_after_hydration_plotted.csv']:compare(ROOT/'data/figure_05'/f,o/'reconstruct_humid_spectra'/f,'figure_5',rows)
        subprocess.run([sys.executable,str(ROOT/'code/annotate_figure5.py'),'--out',str(o/'figure_05.png')],check=True)
    if 'rebuild_figure6' in tasks:
        for f in ['dry_breakthrough.csv','humid_breakthrough.csv','co2_threshold_times.csv','dynamic_separation_delay.csv','fixed_time_outlet_protection.csv','retention.csv']:compare(ROOT/'data/figure_06'/f,o/'rebuild_figure6'/f,'figure_6',rows)
    if 'audit_all_crystals' in tasks:
        for f in ['cell_populations.csv','all_atomic_sites.csv','neutron_profile.csv','neutron_profile_audit.csv']:compare(ROOT/'data/crystallography/derived'/f,o/'audit_all_crystals'/f,'crystallography',rows)
    if 'rebuild_occupancies' in tasks:
        for f in ['occupancy_summary.csv','position_refinement_checks.csv']:compare(ROOT/'data/figure_03'/f,o/'rebuild_occupancies'/f,'figure_3f',rows)
    # exact pixel checks for regenerated composites (same renderer/fonts required)
    for name,generated in [('figure_03.png',o/'rebuild_occupancies/figure_03.png'),('figure_04.png',o/'update_figure4_panel/Figure4_revised.png'),('figure_05.png',o/'figure_05.png'),('figure_06.png',o/'update_figure6_integral/Figure6_revised.png')]:
        if generated.exists():
            y=Image.open(generated).convert('RGB'); expected=json.loads((ROOT/'provenance/composite_hashes.json').read_text())[name]; same=list(y.size)==expected['size'] and hashlib.sha256(y.tobytes()).hexdigest()==expected['rgb_sha256'];rows.append(dict(category='artwork_pixel_comparison',file=name,numeric_columns='',max_abs_error='',passed=same)); dest=o/'publication_figures';dest.mkdir(exist_ok=True);shutil.copy2(generated,dest/name)
            # Pixel differences on other platforms may be due to fonts/graphics backends; numeric comparisons above are the primary test.
    dest=o/'publication_figures';dest.mkdir(exist_ok=True)
    for source in (ROOT/'figures').glob('figure_0[12].jpg'):shutil.copy2(source,dest/source.name)
    pd.DataFrame(rows).to_csv(o/'numerical_comparison.csv',index=False);print('Complete:',o)
if __name__=='__main__':main()
