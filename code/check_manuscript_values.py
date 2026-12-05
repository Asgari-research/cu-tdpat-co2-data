"""Check principal reported values against the compact scientific tables.
Also evaluate the illustrative 313 K, 50 Torr TSL extrapolation in SI S4.5.
This checks reported central values, not new crystallographic refinements or DFT.
"""
import argparse, csv, math, statistics
from pathlib import Path
R=Path(__file__).resolve().parents[1]
def rows(name):
    with (R/'data'/name).open(newline='') as f:return list(csv.DictReader(f))
def main(out):
    results=[]
    def check(label, actual, expected, tol):
        actual=float(actual); expected=float(expected)
        passed=abs(actual-expected)<=tol
        results.append(dict(quantity=label,calculated=actual,reported=expected,tolerance=tol,passed=passed))
        assert passed,(label,actual,expected)
    pop={r['model']:r for r in rows('crystallography/derived/cell_populations.csv')}
    for model,n in [('Lab L1',9.112),('Lab L2',61.376),('Lab L3',93.840),('Synchrotron 50 Torr',7.684),('Humid',41.028),('Neutron loaded',18.608)]:
        r=pop[model];check(model+' CO2/cell',r['CO2_per_cell'],n,0.0005)
        check(model+' CO2/Cu',float(r['CO2_per_cell'])/48,r['CO2_per_Cu'],1e-10)
        check(model+' uptake',1000*n/(16*float(r['dry_formula_mass'])),r['CO2_mmol_g_dry'],1e-10)
    check('Humid water-assigned oxygen/cell',pop['Humid']['water_O_equivalent_per_cell'],110.072,0.0005)
    check('Synchrotron guest count from site fractions',8*.713+4*.495,7.684,.0005)
    check('Laboratory L1 DMS1 share percent',100*8*.862/(8*.862+4*.554),75.68,.01)
    geom=rows('figure_03/cu_pair_distances.csv')
    for filename, vals in [('lab_l1_2307540.cif',[6.547,6.903]),('activated_1950131.cif',[6.591,6.914]),('synchrotron_50_torr.cif',[6.542,6.883]),('humid_co2_water.cif',[6.393,6.900])]:
        subset=[r for r in geom if r['cif']==filename]
        for i,(r,expected) in enumerate(zip(subset,vals),1):check(filename+' DMS'+str(i)+' distance',r['nearest_candidate_A'],expected,.0005)
    for r,expected in zip(rows('figure_03/low_loading_cu_co2_contacts.csv'),[2.635,2.933]):check(r['O_label']+' Cu-O',r['distance_A'],expected,.0005)
    oc=rows('figure_03/individual_position_occupancies.csv')
    for stage,site,mean,sd in [('L2','Linker pocket',.488,.201),('L2','Isolated Cu',.379,.006),('L3','Linker pocket',.785,.220)]:
        x=[float(r['refined_fraction']) for r in oc if r['stage']==stage and r['site']==site]
        check(stage+' '+site+' mean',statistics.mean(x),mean,.000501)
        check(stage+' '+site+' sample SD',statistics.stdev(x),sd,.000501)
    qst=rows('figure_02/isosteric_heat/panel_b_Qst_vs_loading.csv')[0]
    check('Near-zero loading Qst',qst['Qst_kJ_mol'],49.4,.05)
    ts=rows('figure_02/site_thermodynamics/panel_d_site_thermodynamics.csv'); uptake=[]
    for i,(r,h) in enumerate(zip(ts,[50.5,40.3,24.6])):
        check(r['site']+' enthalpy magnitude',r['minus_deltaH_ads_kJ_mol'],h,.05)
        b=math.exp(float(r['deltaS_ads_J_mol_K'])/8.3144626+1000*h/(8.3144626*313)); z=b*(50*101325/760);theta=z/(1+z)
        if i<2:check(r['site']+' extrapolated saturation at 313 K, 50 Torr',theta,[.783,.070][i],.0005)
        uptake.append(float(r['qsat_mmol_g'])*theta)
    check('Extrapolated total uptake at 313 K, 50 Torr',sum(uptake),.725,.0005)
    h=rows('figure_04/relative_band_heights.csv')[-1];check('Last DMS band relative height',h['DMS_2335_relative_peak_height'],.664,.0005)
    e={(r['model'],r['quantity'],r['DMS']):r for r in rows('computations/adsorption_energetics.csv')}
    for i,exp,inc in [('1',-48.3,67.2),('2',-39.8,42.7)]:
        check('DMS'+i+' periodic enthalpy',e['periodic_partial','enthalpy',i]['CO2_kJ_mol'],exp,.05)
        check('DMS'+i+' additional water-pair stabilisation',float(e['cluster_dry','enthalpy',i]['two_H2O_total_kJ_mol'])-float(e['cluster_4water','enthalpy',i]['two_H2O_total_kJ_mol']),inc,.05)
    for r,expected in zip(rows('figure_06/retention.csv'),[74.02,97.42,72.08,66.18,89.32,61.99]):
        check(r['index']+' retention',100*float(r['Humid_value'])/float(r['Dry_value']),expected,.006)
    out.parent.mkdir(parents=True,exist_ok=True)
    with out.open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=results[0]);w.writeheader();w.writerows(results)
    print(f'{len(results)} manuscript-value checks passed; {out}')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path,required=True);main(p.parse_args().out)
