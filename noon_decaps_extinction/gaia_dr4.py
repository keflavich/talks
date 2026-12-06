"""Gaia DR4 toward C1/C2: (1) which stars with Gaia spectra (RVS, XP) lie on the CO and are plausibly behind;
(2) bar-rotation proper motions to split near/far-side bulge giants; (3) XP reddening of far vs near giants on/off CO."""
import sys, json; sys.path.insert(0, '.')
import numpy as np, pandas as pd
from astropy.coordinates import SkyCoord; import astropy.units as u
from analyze import M, sample_map, AV_PER_NH
G4 = '/tmp/claude-0/s/147542632975/scratchpad/gdr4/'
EBPRP_PER_AV = 0.43
rng = np.random.default_rng(21); SHIFTS = [(rng.uniform(8, 16)/60, rng.uniform(0, 2*np.pi)) for _ in range(300)]
DCL = {'C1': 8.7, 'C2': 9.7}
def load(cl):
    d = pd.read_csv(G4 + f'{cl}_dr4.csv')
    c = SkyCoord(l=d.l.values*u.deg, b=d.b.values*u.deg, frame='galactic')
    eq = c.icrs; ce = SkyCoord(ra=eq.ra, dec=eq.dec, pm_ra_cosdec=d.pmra.values*u.mas/u.yr, pm_dec=d.pmdec.values*u.mas/u.yr, frame='icrs').galactic
    d['pml'] = ce.pm_l_cosb.to_value(u.mas/u.yr); d['pmb'] = ce.pm_b.to_value(u.mas/u.yr)
    d['nh2'] = np.nan_to_num(sample_map(cl, 'nh2', d.l.values, d.b.values)); d['nhi'] = sample_map(cl, 'nhi', d.l.values, d.b.values)
    d['inmap'] = np.isfinite(d.nhi); d['nhi'] = np.nan_to_num(d.nhi)
    return d
def onoff(d, sel, y, dl=0, db=0, thr=2e20):
    nh2 = np.nan_to_num(sample_map(CL, 'nh2', d.l.values - dl, d.b.values - db)); nhi = sample_map(CL, 'nhi', d.l.values - dl, d.b.values - db)
    inm = np.isfinite(nhi); nhi = np.nan_to_num(nhi)
    on = sel & inm & (nh2 > thr); off = sel & inm & (nh2 == 0) & (nhi < 0.2e20)
    if on.sum() < 5 or off.sum() < 20: return np.nan, on.sum()
    return np.mean(y[on]) - np.mean(y[off]), on.sum()
report = {}
for CL in ['C1', 'C2']:
    d = load(CL); R = report[CL] = {}
    good = (d.ruwe < 1.4)
    fg = (d.parallax - 2*d.parallax_error > 0.25)                       # confidently nearer than ~4 kpc
    notfg = (d.parallax < 0.25 + 2*d.parallax_error)
    giant = good & notfg & (d.teff > 3500) & (d.teff < 5600) & (d.logg < 3.3)
    G0 = d.phot_g_mean_mag - d.ag
    DM = 5*np.log10(DCL[CL]*1000) - 5
    rc = giant & (d.teff > 4300) & (d.teff < 5200) & (d.logg > 1.9) & (d.logg < 3.0) & (np.abs(G0 - (DM + 0.45)) < 1.0)
    # (2) bar rotation: mean pm_l vs dereddened magnitude for RC giants (fainter = farther)
    bins = np.arange(DM - 0.6, DM + 1.4, 0.25); mc = 0.5*(bins[1:] + bins[:-1])
    pm_vs_G0 = [float(np.median(d.pml[rc & (G0 >= a) & (G0 < bb)])) if (rc & (G0 >= a) & (G0 < bb)).sum() > 30 else np.nan for a, bb in zip(bins[:-1], bins[1:])]
    slope = np.polyfit(G0[rc], d.pml[rc], 1)[0]
    R['n_rc'] = int(rc.sum()); R['pml_vs_G0'] = dict(G0=[float(x) for x in mc], pml=pm_vs_G0); R['dpml_dG0'] = float(slope)
    pmed = np.median(d.pml[giant])
    far = giant & ((d.pml - pmed)*np.sign(slope) > 0.5); near = giant & ((d.pml - pmed)*np.sign(slope) < -0.5)
    # (3) XP reddening E(BP-RP) as A_V: far-PM minus near-PM giants, on-CO minus off, common shifts
    y = d.ebpminrp.values/EBPRP_PER_AV
    ok = np.isfinite(y)
    out = {}
    for name, s in [('giants_all', giant & ok), ('giants_farPM', far & ok), ('giants_nearPM', near & ok), ('fg_parallax', fg & good & ok & np.isfinite(d.ebpminrp))]:
        r0, n = onoff(d, s.values, y); nl = np.array([onoff(d, s.values, y, r*np.cos(t), r*np.sin(t))[0] for r, t in SHIFTS]); nl = nl[np.isfinite(nl)]
        out[name] = dict(dAV=float(r0 - np.median(nl)), err=float(1.4826*np.median(np.abs(nl - np.median(nl)))), n_on=int(n))
    def fn(dl, db):
        a, _ = onoff(d, (far & ok).values, y, dl, db); b, _ = onoff(d, (near & ok).values, y, dl, db); return a - b
    r0 = fn(0, 0); nl = np.array([fn(r*np.cos(t), r*np.sin(t)) for r, t in SHIFTS]); nl = nl[np.isfinite(nl)]
    out['far_minus_near'] = dict(dAV=float(r0 - np.median(nl)), err=float(1.4826*np.median(np.abs(nl - np.median(nl)))))
    meanNH = float(np.mean((2*d.nh2 + d.nhi)[d.inmap & (d.nh2 > 2e20)])); out['mean_NH_on'] = meanNH; out['AV_gal_on'] = meanNH*AV_PER_NH
    R['xp_reddening'] = out
    # (1) candidate background stars with Gaia spectra on the CO footprint
    onco = d.inmap & (d.nh2 > 2e20)
    rv = d.radial_velocity.notna()
    cand = d[onco & rv & notfg & good].copy()
    cand['bulge_like'] = (cand.teff < 5500) & (cand.logg < 3.0)
    cand['farPM'] = (cand.pml - pmed)*np.sign(slope) > 0
    R['n_onCO_total'] = int(onco.sum()); R['n_onCO_xpAP'] = int((onco & d.teff.notna()).sum()); R['n_onCO_RVS'] = int((onco & rv).sum())
    R['n_onCO_RVS_notfg_giant'] = int((cand.bulge_like).sum()); R['n_onCO_RVS_notfg_giant_farPM'] = int((cand.bulge_like & cand.farPM).sum())
    R['n_onCO_xp_giant_notfg'] = int((onco & giant).sum()); R['n_onCO_xp_giant_farPM'] = int((onco & far).sum())
    cols = ['source_id', 'l', 'b', 'phot_g_mean_mag', 'grvs_mag', 'bp_rp', 'parallax', 'parallax_error', 'pml', 'pmb', 'radial_velocity', 'radial_velocity_error',
            'rvs_spec_sig_to_noise', 'teff', 'logg', 'mh', 'distance_gspphot', 'ebpminrp', 'nh2', 'nhi', 'bulge_like', 'farPM']
    cand.sort_values('nh2', ascending=False)[cols].to_csv(f'gaia_dr4_rvs_on_CO_{CL}.csv', index=False)
    d[['source_id', 'l', 'b', 'phot_g_mean_mag', 'ag', 'teff', 'logg', 'pml', 'pmb', 'ebpminrp', 'parallax', 'parallax_error', 'ruwe', 'radial_velocity']].to_csv(f'gaia_dr4_slim_{CL}.csv', index=False)
    print(CL, json.dumps(R, indent=1, default=float))
json.dump(report, open('gaia_dr4_results.json', 'w'), indent=1, default=float)
