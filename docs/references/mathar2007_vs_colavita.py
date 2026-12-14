"""Mathar 2007 humid-air fit (Table I, 1.3-2.5 um) compared with the Colavita 2004 table in
`mircx_pycal.airindex`. Reference material, not part of the package (2026-12-13).

Run from the repository root: PYTHONPATH=src python docs/references/mathar2007_vs_colavita.py
Result and conclusion: docs/decisions.md, "Air refractivity", band-edge paragraph.
Coefficients: arXiv physics/0610256 v2 (the version with corrected exponents); T in K,
p in Pa, H in percent relative humidity, wavenumber in cm^-1, reference 1e4/2.25 cm^-1.
"""
import numpy as np
from mircx_pycal import airindex as ai
# Mathar 2007 Table I (arXiv physics/0610256 v2), 1.3-2.5 um
C = dict(
 ref=[0.200192e-3, 0.113474e-9, -0.424595e-14, 0.100957e-16, -0.293315e-20, 0.307228e-24],
 T=[0.588625e-1, -0.385766e-7, 0.888019e-10, -0.567650e-13, 0.166615e-16, -0.174845e-20],
 TT=[-3.01513, 0.406167e-3, -0.514544e-6, 0.343161e-9, -0.101189e-12, 0.106749e-16],
 H=[-0.103945e-7, 0.136858e-11, -0.171039e-14, 0.112908e-17, -0.329925e-21, 0.344747e-25],
 HH=[0.573256e-12, 0.186367e-16, -0.228150e-19, 0.150947e-22, -0.441214e-26, 0.461209e-30],
 p=[0.267085e-8, 0.135941e-14, 0.135295e-18, 0.818218e-23, -0.222957e-26, 0.249964e-30],
 pp=[0.609186e-17, 0.519024e-23, -0.419477e-27, 0.434120e-30, -0.122445e-33, 0.134816e-37],
 TH=[0.497859e-4, -0.661752e-8, 0.832034e-11, -0.551793e-14, 0.161899e-17, -0.169901e-21],
 Tp=[0.779176e-6, 0.396499e-12, 0.395114e-16, 0.233587e-20, -0.636441e-24, 0.716868e-28],
 Hp=[-0.206567e-15, 0.106141e-20, -0.149982e-23, 0.984046e-27, -0.288266e-30, 0.299105e-34])
C = {k: np.array(v) for k, v in C.items()}
def mathar(wave_um, T, p_pa, H):
    dT, dH, dp = 1/T - 1/290.65, H - 10.0, p_pa - 75000.0
    c = (C["ref"] + C["T"]*dT + C["TT"]*dT**2 + C["H"]*dH + C["HH"]*dH**2 + C["p"]*dp + C["pp"]*dp**2
         + C["TH"]*dT*dH + C["Tp"]*dT*dp + C["Hp"]*dH*dp)
    dnu = 1e4/np.asarray(wave_um, float) - 1e4/2.25
    return sum(c[i]*dnu**i for i in range(6))
def psat_pa(T):   # Buck 1981, over water
    t = T - 273.15
    return 611.21*np.exp((18.678 - t/234.5)*(t/(257.14+t)))
def rh_of_q(q, T):  # g m^-3 -> %
    return 100*q*461.5e-3*T/psat_pa(T)*1.0  # rho = e/(Rv T); Rv=461.5 J/kg/K; q in g -> 1e-3 kg
P, T, Q = 820.0, 290.0, 3.0
H = rh_of_q(Q, T)
print("RH for Q=3 at 290 K: %.1f %%" % H)
def curv(w, y):   # remove offset+slope in wavenumber, like the dispersion projector
    s = 1/w; A = np.stack([np.ones_like(s), s], 1)
    return y - A @ np.linalg.lstsq(A, y, rcond=None)[0]
for name, lo, hi in (("H", 1.50, 1.75), ("K", 2.00, 2.40)):
    w = np.linspace(lo, hi, 26)
    col_d = ai.dry_term(w, P, T); col_q = ai.vapour_term(w, Q)
    m_dry = mathar(w, T, P*100, 0.0); m_q = mathar(w, T, P*100, H) - m_dry
    print(f"\n{name} band, P=820 mbar T=290 K Q=3 g/m3")
    print("  dry  N: Colavita %.4e  Mathar %.4e  ratio-1 %.1e" % (col_d.mean(), m_dry.mean(), m_dry.mean()/col_d.mean()-1))
    print("  vap  N: Colavita %.3e  Mathar %.3e" % (col_q.mean(), m_q.mean()))
    # phase curvature per metre, degrees
    ph = lambda n: np.degrees(2*np.pi*1e6/w*n)
    for lab, a, b in (("dry", col_d, m_dry), ("vapour", col_q, m_q)):
        ca, cb = curv(w, ph(a)), curv(w, ph(b))
        print("  %-6s curvature deg/m: Colavita rms %.4f  Mathar rms %.4f  diff rms %.4f  (ratio %.3f)" % (
            lab, ca.std(), cb.std(), (ca-cb).std(), (ca@cb)/(ca@ca)))
# the gap
w = np.array([1.75, 1.80, 1.85, 1.90, 1.95, 1.97, 1.985, 2.00, 2.05])
print("\nvapour term 1e8 N_Q (Q=3, T=290): wave, Mathar, Colavita(where tabulated/extrapolated)")
mq = (mathar(w, T, P*100, H) - mathar(w, T, P*100, 0.0))*1e8
for x, m in zip(w, mq):
    try: c = "%.2f" % (ai.vapour_term(np.array([x]), Q)[0]*1e8)
    except ValueError: c = "gap"
    print("  %.3f  %8.2f  %s" % (x, m, c))
