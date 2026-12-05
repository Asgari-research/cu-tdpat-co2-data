#!/usr/bin/env python3
"""Reconstruct Figure 5d/e from the supplied Origin OPJU internal graph previews.

Why this route exists
---------------------
The supplied v8 package normally extracts numerical columns through Origin/OriginPro
on Windows. In this Linux execution environment the Origin COM runtime is unavailable.
The OPJU nevertheless embeds raster previews of the exact graph pages Graph28 (5d)
and Graph30 (5e). This script extracts those previews directly from the OPJU and
numerically traces the colored curves on the known 0.5 cm^-1 spectral grid.

The resulting values are therefore *preview-reconstructed numerical values*, not a
claim of byte-exact recovery of the proprietary OPJU worksheet columns. The panel
figures are redrawn from those reconstructed values using the style/selection logic
of the supplied v8 plotting package.
"""
from __future__ import annotations

import math
import struct
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import AutoMinorLocator
from PIL import Image

import argparse
parser=argparse.ArgumentParser();parser.add_argument('--out',type=Path,required=True);args=parser.parse_args()
ROOT=Path(__file__).resolve().parents[1]; SOURCE=ROOT/'data/figure_05'
FIGDIR=args.out/'figures'; DATADIR=args.out; AUDITDIR=args.out/'audit'
for d in (FIGDIR,DATADIR,AUDITDIR): d.mkdir(parents=True,exist_ok=True)

PANEL_D = [
    ('Air_730 Torr', '#ff0000', 0.0, 114),
    ('Air_600 Torr', '#7f00ff', 0.75, 115),
    ('Air_280 Torr', '#ff00ff', 5/6, 115),
    ('Air_140 Torr', '#0000ff', 2/3, 115),
    ('Air_80 Torr', '#0099ee', 0.5625, 115),
    ('Air_40 Torr', '#00b52a', 1/3, 114),
    ('Activated_vacuum', '#000000', None, 114),
]
PANEL_E = [
    ('CO2_8.5 Torr', '#ff0000', 0.0, 107),
    ('CO2_7.0 Torr', '#7f00ff', 0.75, 108),
    ('CO2_6.0 Torr', '#ff00ff', 5/6, 108),
    ('CO2_4.8 Torr', '#f07f28', 0.075, 108),
    ('CO2_3.5 Torr', '#0000ff', 2/3, 108),
    ('CO2_2.5 Torr', '#0099ee', 0.5625, 109),
    ('CO2_1.5 Torr', '#22d6cf', 0.5, 109),
    ('CO2_1.0 Torr', '#4a4a4a', None, 109),
]

SOURCE_MAP = {
    'Air_730 Torr': 'CuTDPAT_Run3_Airexposed_Activated_Airfilling_16.ASC',
    'Air_600 Torr': 'CuTDPAT_Run3_Airexposed_Activated_Airfilling_13.ASC',
    'Air_280 Torr': 'CuTDPAT_Run3_Airexposed_Activated_Airfilling_9.ASC',
    'Air_140 Torr': 'CuTDPAT_Run3_Airexposed_Activated_Airfilling_6.ASC',
    'Air_80 Torr': 'CuTDPAT_Run3_Airexposed_Activated_Airfilling_3.ASC',
    'Air_40 Torr': 'CuTDPAT_Run3_Airexposed_Activated_Airfilling_1.ASC',
    'Activated_vacuum': 'CuTDPAT_Run3_Airexposed_RT_Vac_1.ASC',
    'CO2_8.5 Torr': 'CuTDPAT_Run3_Airexposed_150K_CO28poi5Torr.ASC',
    'CO2_7.0 Torr': 'CuTDPAT_Run3_Airexposed_150K_CO27poi0Torr.ASC',
    'CO2_6.0 Torr': 'CuTDPAT_Run3_Airexposed_150K_CO26poi0Torr.ASC',
    'CO2_4.8 Torr': 'CuTDPAT_Run3_Airexposed_150K_CO24poi8Torr.ASC',
    'CO2_3.5 Torr': 'CuTDPAT_Run3_Airexposed_150K_CO23poi5Torr.ASC',
    'CO2_2.5 Torr': 'CuTDPAT_Run3_Airexposed_150K_CO22poi5Torr.ASC',
    'CO2_1.5 Torr': 'CuTDPAT_Run3_Airexposed_150K_CO21poi5Torr.ASC',
    'CO2_1.0 Torr': 'CuTDPAT_Run3_Airexposed_150K_CO21poi0Torr.ASC',
}


def extract_png_after_marker(blob: bytes, marker: bytes) -> bytes:
    m = blob.find(marker)
    if m < 0:
        raise RuntimeError(f'Marker not found in OPJU: {marker!r}')
    sig = b'\x89PNG\r\n\x1a\n'
    s = blob.find(sig, m)
    if s < 0:
        raise RuntimeError(f'PNG after {marker!r} not found')
    pos = s + 8
    while pos + 12 <= len(blob):
        n = struct.unpack('>I', blob[pos:pos+4])[0]
        typ = blob[pos+4:pos+8]
        end = pos + 12 + n
        if end > len(blob):
            raise RuntimeError('Invalid embedded PNG chunk')
        if typ == b'IEND':
            return blob[s:end]
        pos = end
    raise RuntimeError('Embedded PNG has no IEND')


def rgb_to_hsv_arr(arr: np.ndarray):
    a = arr.astype(float) / 255.0
    mx = a.max(axis=2); mn = a.min(axis=2); diff = mx - mn
    h = np.zeros(mx.shape, float)
    mask = diff > 1e-8
    r, g, b = a[:,:,0], a[:,:,1], a[:,:,2]
    mr = (mx == r) & mask; mg = (mx == g) & mask; mb = (mx == b) & mask
    h[mr] = ((g[mr] - b[mr]) / diff[mr]) % 6
    h[mg] = (b[mg] - r[mg]) / diff[mg] + 2
    h[mb] = (r[mb] - g[mb]) / diff[mb] + 4
    h /= 6.0
    s = np.where(mx > 0, diff / mx, 0)
    return h, s, mx


def trace_curve(img_path: Path, hue: float | None, baseline_y: float,
                legend_mask: tuple[int,int,int,int], gray_value: float = 0.45):
    arr = np.array(Image.open(img_path).convert('RGB'))
    # Interior of the actual graph frame; border is at x=35/172, y=17/127.
    x0, x1, y0, y1 = 36, 171, 19, 125
    sub = arr[y0:y1+1, x0:x1+1, :]
    h, s, v = rgb_to_hsv_arr(sub)
    if hue is None:
        cost = 1.6*s + 1.3*np.abs(v-gray_value)
    else:
        dh = np.minimum(np.abs(h-hue), 1-np.abs(h-hue))
        cost = 5.0*dh + 0.9*(1-s) + 0.15*np.abs(v-0.9)

    lx0, lx1, ly0, ly1 = legend_mask
    xs = np.arange(x0, x1+1); ys = np.arange(y0, y1+1)
    xm = (xs >= lx0) & (xs <= lx1); ym = (ys >= ly0) & (ys <= ly1)
    cost[np.ix_(ym, xm)] += 3.0
    cost[:2,:] += 3.0; cost[-2:,:] += 3.0

    # Smooth dynamic-programming trace through the color-probability image.
    H, W = cost.shape; yy = np.arange(H)
    dp = np.full((H,W), np.inf); prev = np.empty((H,W), np.int16)
    dp[:,0] = cost[:,0] + 0.04*np.abs((yy+y0)-baseline_y)
    transition = 0.025
    for xx in range(1,W):
        mat = dp[:,xx-1][:,None] + transition*np.abs(yy[:,None]-yy[None,:])
        inds = np.argmin(mat, axis=0)
        dp[:,xx] = cost[:,xx] + mat[inds, yy]
        prev[:,xx] = inds
    last = np.argmin(dp[:,-1] + 0.04*np.abs((yy+y0)-baseline_y))
    path = np.empty(W, int); path[-1] = last
    for xx in range(W-1,0,-1):
        path[xx-1] = prev[path[xx],xx]
    return xs.astype(float), path.astype(float)+y0


def reconstruct_panel(img_path: Path, specs, panel: str) -> pd.DataFrame:
    xvals = np.arange(2345.0, 2329.999, -0.5)
    # Graph frame x calibration: 2345 at x=35, 2330 at x=172.
    xpix = 35.0 + (2345.0-xvals)/15.0*(172.0-35.0)
    out = {'Wavenumber_cm-1': xvals}

    # y-axis calibration from major tick centers in the embedded graph previews.
    if panel == '5d':
        # 0.00, 0.04, 0.08, 0.12 at pixel rows 114, 87, 60, 33.
        y_to_value = lambda yp: (114.0-yp)*(0.04/27.0)
        legend = (38,102,20,76)
    else:
        # Linear least-squares calibration of 0.00..0.30 major ticks.
        yp = np.array([17.5,33.5,49.5,66.5,83.5,99.5,116.5])
        vv = np.array([.30,.25,.20,.15,.10,.05,0.0])
        a,b = np.linalg.lstsq(np.vstack([np.ones_like(yp),yp]).T, vv, rcond=None)[0]
        y_to_value = lambda y: a + b*y
        legend = (38,102,20,83)

    for label, color, hue, baseline in specs:
        gray = 0.45 if panel == '5e' else 0.25
        tx, ty = trace_curve(img_path, hue, baseline, legend, gray_value=gray)
        sampled_y = np.interp(xpix, tx, ty)
        out[label] = y_to_value(sampled_y)
    return pd.DataFrame(out)


def decorate_axis(ax):
    ax.tick_params(which='major', length=5.5, width=1.25, labelsize=10.5)
    ax.tick_params(which='minor', length=3.2, width=0.85)
    ax.xaxis.set_minor_locator(AutoMinorLocator(2))
    ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    for spine in ax.spines.values():
        spine.set_linewidth(1.25)


def peak_x(df: pd.DataFrame, label: str) -> float:
    sub = df[(df['Wavenumber_cm-1'] >= 2334.0) & (df['Wavenumber_cm-1'] <= 2337.0)]
    return float(sub.loc[sub[label].idxmax(), 'Wavenumber_cm-1'])


def visible_ylim(df: pd.DataFrame, labels):
    arr = df[labels].to_numpy(float)
    ymin, ymax = float(np.nanmin(arr)), float(np.nanmax(arr))
    pad = 0.08*max(ymax-ymin, 1e-6)
    return ymin-pad, ymax+1.25*pad


def plot_panel(ax, df: pd.DataFrame, specs, letter: str):
    labels = [s[0] for s in specs]
    for label, color, _, _ in reversed(specs):
        ax.plot(df['Wavenumber_cm-1'], df[label], lw=1.85, color=color)
    ax.set_xlim(2345,2330)
    ax.set_ylim(*visible_ylim(df, labels))
    ax.set_xlabel(r'Wave number (cm$^{-1}$)', labelpad=7)
    ax.set_ylabel('Intensity (a.u.)', labelpad=7)
    xpk = peak_x(df, labels[0])
    ymin,ymax = ax.get_ylim()
    ax.axvline(xpk, color='0.55', lw=1.0, ls='--', zorder=0)
    ax.text(xpk, ymax-0.03*(ymax-ymin), rf'{xpk:.1f} cm$^{{-1}}$',
            ha='center', va='top', fontsize=8.6)
    handles = [Line2D([0],[0], lw=2.2, color=c, label=l) for l,c,_,_ in specs]
    ax.legend(handles=handles, loc='upper left', frameon=False,
              handlelength=2.0, handletextpad=0.35, borderaxespad=0.45, fontsize=8.7)
    decorate_axis(ax)
    ax.text(-0.17,1.04,letter,transform=ax.transAxes,fontsize=16,fontweight='bold')


def save_all(fig, base: Path):
    fig.savefig(base.with_suffix('.png'), dpi=600, bbox_inches='tight')
    fig.savefig(base.with_suffix('.pdf'), bbox_inches='tight')
    fig.savefig(base.with_suffix('.svg'), bbox_inches='tight')


def main():
    prev_d=SOURCE/'air_dosing_source_preview.png'
    prev_e=SOURCE/'co2_after_hydration_source_preview.png'

    dfd = reconstruct_panel(prev_d, PANEL_D, '5d')
    dfe = reconstruct_panel(prev_e, PANEL_E, '5e')
    dfd.to_csv(DATADIR/'air_dosing.csv', index=False)
    dfe.to_csv(DATADIR/'co2_after_hydration.csv', index=False)
    dfe_plot=dfe.drop(columns=['CO2_2.5 Torr'])
    dfe_plot.to_csv(DATADIR/'co2_after_hydration_plotted.csv', index=False)
    specs_e=[z for z in PANEL_E if z[0]!='CO2_2.5 Torr']

    # Curve-source mapping / peak audit.
    audit_rows=[]
    for panel,df,specs in [('5d',dfd,PANEL_D),('5e',dfe,PANEL_E)]:
        for label,color,_,_ in specs:
            sub=df[(df['Wavenumber_cm-1']>=2333)&(df['Wavenumber_cm-1']<=2338)]
            j=sub[label].idxmax()
            audit_rows.append({
                'panel':panel,'label':label,'color':color,'source_trace_label':SOURCE_MAP[label],
                'n_points':len(df),'peak_wavenumber_cm-1':float(df.loc[j,'Wavenumber_cm-1']),
                'peak_intensity_a.u.':float(df.loc[j,label])
            })
    pd.DataFrame(audit_rows).to_csv(AUDITDIR/'spectral_peak_summary.csv', index=False)

    plt.rcParams.update({
        'font.family':'DejaVu Sans','font.size':11,'axes.linewidth':1.25,
        'xtick.major.width':1.25,'ytick.major.width':1.25,
        'xtick.minor.width':0.85,'ytick.minor.width':0.85,
        'xtick.direction':'out','ytick.direction':'out','pdf.fonttype':42,'ps.fonttype':42,
    })
    fig,ax=plt.subplots(figsize=(4.85,3.70)); plot_panel(ax,dfd,PANEL_D,'d')
    save_all(fig, FIGDIR/'Figure5d_DRIFTS_air_dosing'); plt.close(fig)
    fig,ax=plt.subplots(figsize=(4.85,3.70)); plot_panel(ax,dfe_plot,specs_e,'e')
    save_all(fig, FIGDIR/'Figure5e_DRIFTS_CO2_dosing'); plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(9.6,3.85),constrained_layout=True)
    plot_panel(axes[0],dfd,PANEL_D,'d'); plot_panel(axes[1],dfe_plot,specs_e,'e')
    save_all(fig, FIGDIR/'Figure5de_DRIFTS_composite'); plt.close(fig)

    print('Wrote', args.out)

if __name__ == '__main__':
    main()
