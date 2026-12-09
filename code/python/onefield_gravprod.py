"""Production of the heavy Majorana quasi-particles by graviton exchange in the Standard Model plasma after inflation,
one-field set C, Python, standard library only.

Process: SM SM -> graviton (s channel) -> chi chi, chi a Majorana fermion of mass M (the quasi-particles L and R).
Amplitude  M = Ttilde_i^{mu nu} T_f,mu nu /(Mbar^2 s),  Ttilde = T - (1/2) eta tr T  (g = eta + 2h/Mbar, de Donder gauge).
Spin sums as tensors (metric (+,-,-,-)):
  final Dirac pair:   F^{mu nu a b} = (1/16) sum over (mu<->nu, a<->b) q^nu q^b W^{mu a},
                      W^{mu a} = 4 [p1^mu p2^a + p1^a p2^mu - eta^{mu a}(p1.p2 + M^2)],  q = p1 - p2;
  initial massless Dirac pair: the same with M = 0 and the initial momenta;
  initial real scalar (minimal coupling): T = k1 k2 + k2 k1 - eta k1.k2;
  initial gauge boson pair: T = f1^{mu a} f2^nu_a + f2^{mu a} f1^nu_a - (1/2) eta f1.f2, f = k eps - eps k, two
  transverse polarizations each.
A Majorana fermion has half the cross-section of a Dirac fermion of the same mass (half the degrees of freedom).
SM content above the electroweak scale: 4 real scalars, 45 Weyl fermions (22.5 Dirac pairs), 12 gauge bosons; identical
initial particles (scalars, gauge bosons) carry a factor 1/2. Thermal rate (Boltzmann statistics, Gondolo-Gelmini):
  gamma(T) = (T/(32 pi^4)) int ds s^{3/2} K1(sqrt(s)/T) sigma_tot(s).
Yield of one Majorana species, produced from instant reheating at T_rh onwards in radiation domination (g* = 106.75):
  dn/dt + 3 H n = 2 gamma_Majorana  ->  Y = (M/Mbar)^3 J(T_rh/M).

CHECKS (reports/onefield_gravprod_python.txt)
  GP01  the tensors: the initial tensor is symmetric; the scalar and fermion-pair tensors are conserved (contraction with
        the total momentum vanishes), and the scalar tensor has trace -2 k1.k2; the cross-section sigma(s) = (M^2/Mbar^4) g(s/M^2) is positive and vanishes at
        threshold
  GP02  high-temperature limit: gamma -> beta T^8/Mbar^4 for T >> M; beta for one Majorana fermion
  GP03  J(t_rh) at t_rh = T_rh/M = 0.05, 0.1, 0.2, 0.5, 1, 2
  GP04  the largest reheating temperature that inflation allows, T_max = (90/(pi^2 g*))^(1/4) sqrt(Mbar H_I), with the
        isocurvature bound on H_I, against the masses at the four axion masses of Stage 4; Omega h^2 of the two
        quasi-particles at T_rh = T_max, and the largest T_rh for which they make at most 1 per cent of the dark matter
  GP05  comparison with the published high-temperature rate; the T_rh limits barely move when the rate is scaled to it,
        because near T ~ M the yield is set by the Boltzmann factor exp(-2M/T)
  GP06  origin of the difference: the massless cross-section split by species (one real scalar, one Dirac pair, one gauge
        boson; ratios 1 : 6 : 12) agrees with the published squared amplitudes integrated over angle; the published
        coefficient is reproduced exactly with Bose-Einstein and Fermi-Dirac distributions AND a weight 45 on the
        spin-summed Dirac-pair amplitude, whereas this program weights it 22.5 (two Weyl fields make one Dirac pair, and
        each f fbar pair is counted once); the factor 1.47 is 1.48 from that weight times 0.99 from the statistics
  GP07  reheating by the decay of the inflaton (non-instantaneous): rho_phi = 3 Mbar^2 H_I^2 at the end of inflation decays
        at the rate Gamma_phi into radiation; T_rh is the temperature at which rho_R = rho_phi (interpolated in N).
        In N = ln a: dPhi/dN = -(Gamma/H) Phi, dR/dN = (Gamma/H) Phi a, dX/dN = a^3 gamma_D(T)/H, with Phi = rho_phi a^3,
        R = rho_R a^4, X = n_chi a^3 (adaptive Dormand-Prince 5(4)); after Gamma/H > 60 the radiation-era J finishes it.
        Error control on Phi and R; X follows with the same steps, at most 0.02 in N. Checks: two tolerances agree; for
        Gamma_phi << H_I the largest temperature equals the analytic (rho_R = (6/5)((3/8)^(3/5) - (3/8)^(8/5)) Gamma H_I);
        with Gamma_phi = H_I the plasma stays below the T_max of instantaneous thermalization
  GP08  with H_I at the isocurvature bound and Gamma_phi <= H_I, the largest T_rh (temperature when rho_R = rho_phi) for
        which the quasi-particles stay below 1 per cent of the dark matter, against instantaneous thermalization (GP04)
"""
import math
import os
import re

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = []


def check(cid, ok, msg):
    OUT.append(f"CHECK {cid} {'PASS' if ok else 'FAIL'}  {msg}")
    print(OUT[-1])


ETA = (1.0, -1.0, -1.0, -1.0)
MPL = 2.435e18          # reduced Planck mass (CI-PDG)
GS = 106.75             # g* = g*s above the electroweak scale (CI-GSTAR)
S0_RHOC = 2891.2 / 1.05375e-5   # s0/(rho_c/h^2) in 1/GeV (CI-PDG)
FA_LAM, DL, DR = 0.017616, 0.180901, 0.277806   # set C, CJT Feynman (OF-SF)


def dot(a, b):
    return sum(ETA[i] * a[i] * b[i] for i in range(4))


def w_tensor(p1, p2, m2):
    d = dot(p1, p2)
    return [[4 * (p1[m] * p2[a] + p1[a] * p2[m] - (ETA[m] if m == a else 0.0) * (d + m2)) for a in range(4)]
            for m in range(4)]


def ferm_tensor(p1, p2, m2):
    """sum over spins of T^{mu nu} T^{a b *} for a Dirac pair, all indices up."""
    q = [p1[i] - p2[i] for i in range(4)]
    w = w_tensor(p1, p2, m2)
    return [[[[(q[n] * q[b] * w[m][a] + q[n] * q[a] * w[m][b] + q[m] * q[b] * w[n][a] + q[m] * q[a] * w[n][b]) / 16.0
               for b in range(4)] for a in range(4)] for n in range(4)] for m in range(4)]


def contract4(A, B):
    """A^{mn ab} B_{mn ab}, both given with upper indices."""
    s = 0.0
    for m in range(4):
        for n in range(4):
            emn = ETA[m] * ETA[n]
            for a in range(4):
                for b in range(4):
                    s += A[m][n][a][b] * B[m][n][a][b] * emn * ETA[a] * ETA[b]
    return s


def ttilde(t):
    tr = sum(ETA[m] * t[m][m] for m in range(4))
    return [[t[m][n] - 0.5 * (ETA[m] if m == n else 0.0) * tr for n in range(4)] for m in range(4)]


def outer(t):
    return [[[[t[m][n] * t[a][b] for b in range(4)] for a in range(4)] for n in range(4)] for m in range(4)]


def add(A, B, c=1.0):
    return [[[[A[m][n][a][b] + c * B[m][n][a][b] for b in range(4)] for a in range(4)] for n in range(4)] for m in range(4)]


def ttilde4(T):
    """apply Ttilde = T - 1/2 eta tr T on both index pairs of a rank-4 sum tensor."""
    tr1 = [[sum(ETA[m] * T[m][m][a][b] for m in range(4)) for b in range(4)] for a in range(4)]
    R = [[[[T[m][n][a][b] - 0.5 * (ETA[m] if m == n else 0.0) * tr1[a][b] for b in range(4)] for a in range(4)]
          for n in range(4)] for m in range(4)]
    tr2 = [[sum(ETA[a] * R[m][n][a][a] for a in range(4)) for n in range(4)] for m in range(4)]
    return [[[[R[m][n][a][b] - 0.5 * (ETA[a] if a == b else 0.0) * tr2[m][n] for b in range(4)] for a in range(4)]
             for n in range(4)] for m in range(4)]


def initial_tensor(E):
    """sum over SM initial states (weights included) of Ttilde Ttilde^*, initial momenta along +-z with energy E each."""
    k1, k2 = [E, 0.0, 0.0, E], [E, 0.0, 0.0, -E]
    # scalars: 4 real, identical pair factor 1/2
    ts = [[k1[m] * k2[n] + k2[m] * k1[n] - (ETA[m] if m == n else 0.0) * dot(k1, k2) for n in range(4)] for m in range(4)]
    tot = outer(ttilde(ts))
    tot = [[[[4 * 0.5 * x for x in r3] for r3 in r2] for r2 in r1] for r1 in tot]
    # fermions: 22.5 Dirac pairs
    tot = add(tot, ttilde4(ferm_tensor(k1, k2, 0.0)), 22.5)
    # gauge bosons: 12, identical pair factor 1/2, transverse polarizations x, y each
    pols = ([0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0])
    vt = None
    for e1 in pols:
        for e2 in pols:
            f1 = [[k1[m] * e1[n] - k1[n] * e1[m] for n in range(4)] for m in range(4)]
            f2 = [[k2[m] * e2[n] - k2[n] * e2[m] for n in range(4)] for m in range(4)]
            ff = sum(f1[m][a] * f2[m][a] * ETA[m] * ETA[a] for m in range(4) for a in range(4))
            t = [[sum((f1[m][a] * f2[n][a] + f2[m][a] * f1[n][a]) * ETA[a] for a in range(4))
                  - 0.5 * (ETA[m] if m == n else 0.0) * ff for n in range(4)] for m in range(4)]
            o = outer(ttilde(t))
            vt = o if vt is None else add(vt, o)
    return add(tot, vt, 12 * 0.5)


GL8 = [(-0.9602898564975363, 0.1012285362903763), (-0.7966664774136267, 0.2223810344533745),
       (-0.5255324099163290, 0.3137066458778873), (-0.1834346424956498, 0.3626837833783620),
       (0.1834346424956498, 0.3626837833783620), (0.5255324099163290, 0.3137066458778873),
       (0.7966664774136267, 0.2223810344533745), (0.9602898564975363, 0.1012285362903763)]


def g_hat(x):
    """sigma_tot(s) for a Dirac final pair in units M^2/Mbar^4, x = s/M^2 > 4 (M = 1)."""
    E = math.sqrt(x) / 2
    I = initial_tensor(E)
    beta = math.sqrt(1 - 4 / x)
    pf = E * beta
    tot = 0.0
    for c, w in GL8:
        sn = math.sqrt(1 - c * c)
        p1 = [E, pf * sn, 0.0, pf * c]
        p2 = [E, -pf * sn, 0.0, -pf * c]
        tot += w * contract4(I, ferm_tensor(p1, p2, 1.0))
    # |M|^2 = contraction/(Mbar^4 s^2); sigma = (1/(2s)) beta/(32 pi^2) 2 pi int dcos |M|^2
    return tot / (x * x) / (2 * x) * beta / (32 * math.pi**2) * 2 * math.pi


def k1(z):
    """modified Bessel function K1(z) = int_0^inf exp(-z cosh u) cosh u du, trapezoid rule."""
    if z > 700:
        return 0.0
    umax = math.acosh(1 + 745.0 / z)
    n = max(60, int(umax / 0.02))
    h = umax / n
    s = 0.5 * math.exp(-z)
    for i in range(1, n + 1):
        u = i * h
        s += math.exp(-z * math.cosh(u)) * math.cosh(u) * (0.5 if i == n else 1.0)
    return s * h


# ---------------------------------------------------------------- tabulate g_hat on y = sqrt(x) = 2 + u
NU = 260
UMAX = 400.0
US = [UMAX * (k / NU) ** 3 for k in range(NU + 1)]
GT = [0.0] + [g_hat((2 + u) ** 2) for u in US[1:]]


def g_interp(y):
    u = y - 2
    if u <= 0:
        return 0.0
    k = min(NU - 1, int(NU * (u / UMAX) ** (1 / 3)))
    a, b = US[k], US[k + 1]
    return GT[k] + (GT[k + 1] - GT[k]) * (u - a) / (b - a)


def gamma_hat(t):
    """gamma for a Dirac final pair in units M^8/Mbar^4 at temperature t = T/M: (t/(32 pi^4)) int dx x^{3/2} K1 g."""
    ymax = 2 + min(UMAX, 80 * t)
    n = 400
    h = (ymax - 2) / n
    s = 0.0
    for i in range(n + 1):
        y = 2 + i * h
        f = 2 * y**4 * k1(y / t) * g_interp(y)
        s += f * (1 if i in (0, n) else (4 if i % 2 else 2))
    return t / (32 * math.pi**4) * s * h / 3


# ---------------------------------------------------------------- GP01
E0 = 3.0
I0 = initial_tensor(E0)
sym = max(abs(I0[m][n][a][b] - I0[n][m][a][b]) + abs(I0[m][n][a][b] - I0[a][b][m][n])
          for m in range(4) for n in range(4) for a in range(4) for b in range(4))
kz, k2z = [E0, 0.0, 0.0, E0], [E0, 0.0, 0.0, -E0]
P = [2 * E0, 0.0, 0.0, 0.0]
# conservation is a property of T (not of Ttilde): P_mu T^{mu nu} = 0 for the scalar and the fermion pair
tsc = [[kz[m] * k2z[n] + k2z[m] * kz[n] - (ETA[m] if m == n else 0.0) * dot(kz, k2z) for n in range(4)] for m in range(4)]
trsc = sum(ETA[m] * tsc[m][m] for m in range(4))
c_s = max(abs(sum(P[m] * ETA[m] * tsc[m][n] for m in range(4))) for n in range(4))
Fm = ferm_tensor(kz, k2z, 0.0)
c_f = max(abs(sum(P[m] * ETA[m] * Fm[m][n][a][b] for m in range(4))) for n in range(4) for a in range(4) for b in range(4))
imax = max(abs(v) for r1 in I0 for r2 in r1 for r3 in r2 for v in r3)
gvals = [g_hat(x) for x in (4.0001, 5.0, 10.0, 100.0)]
check("GP01", sym < 1e-9 and c_s < 1e-12 and c_f < 1e-9 and abs(trsc + 2 * dot(kz, k2z)) < 1e-12
      and all(v > 0 for v in gvals) and gvals[0] < 1e-3 * gvals[1],
      f"initial tensor symmetric to {sym:.1e} (largest entry {imax:.3e}); P_mu T^mu nu = {c_s:.1e} (scalar), "
      f"{c_f:.1e} (fermion pair); scalar trace {trsc} = -2 k1.k2; "
      f"sigma/(M^2/Mbar^4) at s/M^2 = 4.0001, 5, 10, 100: " + ", ".join(f"{v:.5e}" for v in gvals))

# ---------------------------------------------------------------- GP02
tb = [5.0, 10.0]
betas = [0.5 * gamma_hat(t) / t**8 for t in tb]   # Majorana: half of Dirac
check("GP02", abs(betas[1] / betas[0] - 1) < 0.05,
      f"gamma_Majorana T^-8 Mbar^4 = {betas[0]:.5e} at T = 5 M, {betas[1]:.5e} at T = 10 M (high-temperature limit beta)")

# ---------------------------------------------------------------- GP03
CH = math.sqrt(math.pi**2 * GS / 90) * (2 * math.pi**2 / 45) * GS


# J(t_rh) = int_0^t_rh 2 gamma_Maj/(H T s) dT in units, tabulated once as a cumulative trapezoid sum in ln t
NT = 600
LT0, LT1 = math.log(0.02), math.log(50.0)
LTS = [LT0 + (LT1 - LT0) * i / NT for i in range(NT + 1)]
FT = [2 * 0.5 * gamma_hat(math.exp(lt)) / (CH * math.exp(lt) ** 5) for lt in LTS]   # integrand in d ln t
JC = [0.0]
for i in range(NT):
    JC.append(JC[-1] + 0.5 * (FT[i] + FT[i + 1]) * (LTS[i + 1] - LTS[i]))


def J(trh):
    lt = math.log(trh)
    if lt <= LT0:
        return 0.0
    if lt >= LT1:
        return JC[-1]
    k = int((lt - LT0) / (LT1 - LT0) * NT)
    w = (lt - LTS[k]) / (LTS[k + 1] - LTS[k])
    # interpolate ln J (J grows roughly exponentially at small t)
    a, b = JC[k], JC[k + 1]
    if a > 0 and b > 0:
        return math.exp(math.log(a) + w * (math.log(b) - math.log(a)))
    return a + w * (b - a)


TR = [0.05, 0.1, 0.2, 0.5, 1.0, 2.0]
JV = {t: J(t) for t in TR}
check("GP03", all(JV[TR[i]] < JV[TR[i + 1]] for i in range(len(TR) - 1)),
      "J(T_rh/M) = " + ", ".join(f"{JV[t]:.4e} at {t}" for t in TR))

# ---------------------------------------------------------------- GP04
with open(os.path.join(ROOT, "reports", "onefield_dmde_python.txt")) as f:
    dm02 = [ln for ln in f if ln.startswith("CHECK DM02")][0]
FAS = [float(x) for x in re.findall(r"f_a = ([0-9.e+\-]+),", dm02)]
with open(os.path.join(ROOT, "reports", "onefield_iso_python.txt")) as f:
    is02 = [ln for ln in f if ln.startswith("CHECK IS02")][0]
HIS = [float(x) for x in re.findall(r"H_I < ([0-9.e+\-]+) GeV", is02)]
MAS = [2e-20, 1e-5, 1.0, 100.0]


def omega(trh_gev, lam, scale=1.0):
    om = 0.0
    for d in (DL, DR):
        m = d * lam
        om += scale * m * (m / MPL) ** 3 * J(trh_gev / m) * S0_RHOC
    return om


rows = []
for ma, fa, hi in zip(MAS, FAS, HIS):
    lam = fa / FA_LAM
    tmax = (90 / (math.pi**2 * GS)) ** 0.25 * math.sqrt(MPL * hi)
    om_max = omega(tmax, lam)
    # largest T_rh with Omega h^2 <= 0.0012 (1 per cent of the dark matter), bisection in log T_rh
    a, b = math.log(0.03 * DL * lam), math.log(3 * DL * lam)
    for _ in range(30):
        mid = 0.5 * (a + b)
        if omega(math.exp(mid), lam) > 0.0012:
            b = mid
        else:
            a = mid
    rows.append((ma, lam, tmax, tmax / (DL * lam), om_max, math.exp(a), math.exp(a) / (DL * lam)))
check("GP04", len(HIS) == 4 and len(FAS) == 4,
      "; ".join(f"m_a = {r[0]:.0e} eV: Lambda_UV = {r[1]:.3e} GeV, T_max = {r[2]:.3e} GeV = {r[3]:.3e} Delta_L, "
                f"Omega h^2 (T_rh = T_max) = {r[4]:.3e}, Omega h^2 <= 0.0012 needs T_rh <= {r[5]:.3e} GeV = {r[6]:.4f} Delta_L"
                for r in rows))

# ---------------------------------------------------------------- GP05
# published high-temperature rate for one Majorana fermion (CI-GRAVRATE):
# R = (1/2) beta_1/2 T^8/Mbar^4 particles per volume per time, beta_1/2 = 11351 pi^3/10368000; ours is 2 gamma_Majorana
lit = 0.5 * 11351 * math.pi**3 / 10368000
ours = 2 * betas[1]
sc = lit / ours
shifted = []
for ma, fa in zip(MAS, FAS):
    lam = fa / FA_LAM
    a, b = math.log(0.03 * DL * lam), math.log(3 * DL * lam)
    for _ in range(30):
        mid = 0.5 * (a + b)
        if omega(math.exp(mid), lam, sc) > 0.0012:
            b = mid
        else:
            a = mid
    shifted.append(math.exp(a))
moves = [shifted[i] / rows[i][5] for i in range(4)]
check("GP05", 1 < sc < 2 and all(0.9 < x <= 1.0 for x in moves),
      f"published (1/2) beta_1/2 = {lit:.5e}, ours 2 gamma_Majorana T^-8 Mbar^4 = {ours:.5e}, ratio {sc:.4f}; multiplying the rate by this ratio moves the T_rh limits by the factors "
      + ", ".join(f"{x:.4f}" for x in moves))

# ---------------------------------------------------------------- GP06
def a_species(which):
    """sigma/(s/Mbar^4) for a massless Dirac final pair from one initial species: 'S' one real scalar (identical, 1/2),
    'F' one Dirac pair, 'V' one gauge boson (identical, 1/2)."""
    E = 0.5
    k1, k2 = [E, 0.0, 0.0, E], [E, 0.0, 0.0, -E]
    if which == "S":
        ts = [[k1[m] * k2[n] + k2[m] * k1[n] - (ETA[m] if m == n else 0.0) * dot(k1, k2) for n in range(4)] for m in range(4)]
        I = [[[[0.5 * x for x in r3] for r3 in r2] for r2 in r1] for r1 in outer(ttilde(ts))]
    elif which == "F":
        I = ttilde4(ferm_tensor(k1, k2, 0.0))
    else:
        I = None
        pols = ([0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0])
        for e1 in pols:
            for e2 in pols:
                f1 = [[k1[m] * e1[n] - k1[n] * e1[m] for n in range(4)] for m in range(4)]
                f2 = [[k2[m] * e2[n] - k2[n] * e2[m] for n in range(4)] for m in range(4)]
                ff = sum(f1[m][a] * f2[m][a] * ETA[m] * ETA[a] for m in range(4) for a in range(4))
                t = [[sum((f1[m][a] * f2[n][a] + f2[m][a] * f1[n][a]) * ETA[a] for a in range(4))
                      - 0.5 * (ETA[m] if m == n else 0.0) * ff for n in range(4)] for m in range(4)]
                o = outer(ttilde(t))
                I = o if I is None else add(I, o)
        I = [[[[0.5 * x for x in r3] for r3 in r2] for r2 in r1] for r1 in I]
    tot = 0.0
    for c, w in GL8:
        sn = math.sqrt(1 - c * c)
        tot += w * contract4(I, ferm_tensor([E, E * sn, 0.0, E * c], [E, -E * sn, 0.0, -E * c], 0.0))
    return tot / 2 / (32 * math.pi**2) * 2 * math.pi


def ang(f, n=4000):
    """int dOmega_13 of a published squared amplitude at s = 1, t = (c - 1)/2"""
    return 2 * math.pi * sum(f(1.0, 0.5 * ((-1 + (i + 0.5) * 2 / n) - 1)) * 2 / n for i in range(n))


PUB = {"S": lambda s, t: (-t * (s + t)) * (s + 2 * t) ** 2 / (4 * s * s),
       "F": lambda s, t: (s**4 + 10 * s**3 * t + 42 * s * s * t * t + 64 * s * t**3 + 32 * t**4) / (8 * s * s),
       "V": lambda s, t: (-t * (s + t)) * (s * s + 2 * t * (s + t)) / (s * s)}
AS = {k: a_species(k) for k in "SFV"}
dev = max(abs(ang(PUB[k]) / (64 * math.pi**2 * AS[k]) - 1) for k in "SFV")
BEI, FDI, MBI = math.pi**4 / 15, 7 * math.pi**4 / 120, 6.0      # int_0^inf x^3 f(x) dx
PREF = (128 * math.pi**2 / 3) / (2 * math.pi) ** 6


def beta_dirac(nf, quantum):
    b, f = (BEI, FDI) if quantum else (MBI, MBI)
    return PREF * (4 * AS["S"] * b * b + nf * AS["F"] * f * f + 12 * AS["V"] * b * b)


pub = 11351 * math.pi**3 / 20736000
b45q, b22q, b45m, b22m = beta_dirac(45, True), beta_dirac(22.5, True), beta_dirac(45, False), beta_dirac(22.5, False)
check("GP06", dev < 1e-5 and abs(b45q / pub - 1) < 1e-9 and abs(b22m / (24 * (4 * AS["S"] + 22.5 * AS["F"] + 12 * AS["V"]) / math.pi**4) - 1) < 1e-12,
      f"per species a = {AS['S']:.6e} (real scalar), {AS['F']:.6e} (Dirac pair), {AS['V']:.6e} (gauge boson), ratios 1 : "
      f"{AS['F'] / AS['S']:.4f} : {AS['V'] / AS['S']:.4f}, published amplitudes agree to {dev:.1e}; reaction rate per Dirac final "
      f"pair beta = {b22m:.6e} (weight 22.5, Maxwell-Boltzmann, this program), {b22q:.6e} (22.5, quantum), {b45m:.6e} (45, "
      f"Maxwell-Boltzmann), {b45q:.9e} (45, quantum) = published 11351 pi^3/20736000 = {pub:.9e}; weight factor "
      f"{b45m / b22m:.4f}, statistics factor {b45q / b45m:.4f} with weight 45 and {b22q / b22m:.4f} with weight 22.5; "
      f"published / ours with quantum statistics = {b45q / b22q:.4f}")

# ---------------------------------------------------------------- GP07, GP08: reheating by inflaton decay (units Mbar = 1)
DP_C = [0.0, 1 / 5, 3 / 10, 4 / 5, 8 / 9, 1.0, 1.0]
DP_A = [[], [1 / 5], [3 / 40, 9 / 40], [44 / 45, -56 / 15, 32 / 9],
        [19372 / 6561, -25360 / 2187, 64448 / 6561, -212 / 729],
        [9017 / 3168, -355 / 33, 46732 / 5247, 49 / 176, -5103 / 18656],
        [35 / 384, 0.0, 500 / 1113, 125 / 192, -2187 / 6784, 11 / 84]]
DP_B5 = [35 / 384, 0.0, 500 / 1113, 125 / 192, -2187 / 6784, 11 / 84, 0.0]
DP_B4 = [5179 / 57600, 0.0, 7571 / 16695, 393 / 640, -92097 / 339200, 187 / 2100, 1 / 40]
LFT = [math.log(v) if v > 0 else -745.0 for v in FT]
BETA_D = gamma_hat(10.0) / 10.0**8


def gam_d(t):
    """Dirac reaction rate (= particles per Majorana species) in units M^8/Mbar^4 at t = T/M"""
    lt = math.log(t)
    if lt <= LT0:
        return 0.0
    if lt >= LT1:
        return BETA_D * t**8
    k = int((lt - LT0) / (LT1 - LT0) * NT)
    w = (lt - LTS[k]) / (LTS[k + 1] - LTS[k])
    return math.exp(LFT[k] + w * (LFT[k + 1] - LFT[k])) * CH * t**5


def reheat(m, hi, gam, rtol=1e-9, hmax=0.02):
    """one Majorana species of mass m, inflaton decay rate gam (units Mbar); returns (Y = n/s, T_peak, T_rh) with T_rh
    the temperature when rho_R first equals rho_phi"""
    c_r = math.pi**2 * GS / 30

    def f(n, y):
        a = math.exp(n)
        ph, r = max(y[0], 0.0), max(y[1], 0.0)
        h = math.sqrt((ph / a**3 + r / a**4) / 3)
        t = (r / a**4 / c_r) ** 0.25 if r > 0 else 0.0
        src = m**8 * gam_d(t / m) if t > 0 else 0.0
        return [-gam / h * ph, gam / h * ph * a, a**3 * src / h]

    n, y, h = 0.0, [3 * hi * hi, 0.0, 0.0], 1e-3
    tpk, trh = 0.0, None
    while True:
        a = math.exp(n)
        hub = math.sqrt((y[0] / a**3 + y[1] / a**4) / 3)
        if gam / hub > 60 and trh is not None:
            break
        k = []
        for i in range(7):
            yi = [y[j] + h * sum(DP_A[i][q] * k[q][j] for q in range(i)) for j in range(3)]
            k.append(f(n + DP_C[i] * h, yi))
        y5 = [y[j] + h * sum(DP_B5[q] * k[q][j] for q in range(7)) for j in range(3)]
        y4 = [y[j] + h * sum(DP_B4[q] * k[q][j] for q in range(7)) for j in range(3)]
        # error control on the background (Phi, R) only; X follows it with the same fifth-order steps, at most 0.02 in N
        err = max(abs(y5[j] - y4[j]) / (1e-300 + rtol * max(abs(y[j]), abs(y5[j]))) for j in range(2) if y5[j] != 0 or y[j] != 0)
        if err <= 1.0:
            n0, y0 = n, y
            n, y = n + h, y5
            a = math.exp(n)
            tnow = (y[1] / a**4 / c_r) ** 0.25
            tpk = max(tpk, tnow)
            if trh is None and y[1] / a >= y[0]:
                # interpolate ln(rho_R/rho_phi) and ln T linearly in N to the crossing
                a0 = math.exp(n0)
                t0 = (y0[1] / a0**4 / c_r) ** 0.25
                g0 = math.log(y0[1] / a0 / y0[0]) if y0[1] > 0 else -1e300
                g1 = math.log(y[1] / a / y[0])
                w = g0 / (g0 - g1) if y0[1] > 0 else 1.0
                trh = math.exp(math.log(t0) + w * (math.log(tnow) - math.log(t0))) if y0[1] > 0 else tnow
        h = min(hmax, h * min(5.0, max(0.2, 0.9 * (err + 1e-300) ** -0.2)))
    a = math.exp(n)
    tend = (y[1] / a**4 / c_r) ** 0.25
    s_end = (2 * math.pi**2 / 45) * GS * tend**3
    return y[2] / a**3 / s_end + m**3 * J(tend / m), tpk, trh


def omega_rh(gam, lam, hi):
    """Omega h^2 of both species and (T_peak, T_rh) in GeV, for decay rate gam and H_I = hi (units Mbar)"""
    om, out = 0.0, None
    for d in (DL, DR):
        y, tpk, trh = reheat(d * lam / MPL, hi, gam)
        om += d * lam * y * S0_RHOC
        out = out or (tpk * MPL, trh * MPL)
    return om, out[0], out[1]


# GP07 at m_a = 1 eV
lam1 = FAS[2] / FA_LAM
m1 = DL * lam1 / MPL
hi1 = HIS[2] / MPL
g_test = 1e-3 * hi1
ya, tpa, tra = reheat(m1, hi1, g_test, 1e-8)
yb, tpb, trb = reheat(m1, hi1, g_test, 1e-10)
yc = reheat(m1, hi1, g_test, 1e-10, 0.005)[0]
# analytic peak for Gamma << H_I: rho_R = (2/5)(Gamma/H_I) 3 H_I^2 (a^-3/2 - a^-4), largest at a^(5/2) = 8/3
rho_pk = 0.4 * 3 * g_test * hi1 * ((3 / 8) ** 0.6 - (3 / 8) ** 1.6)
tpk_an = (rho_pk / (math.pi**2 * GS / 30)) ** 0.25
yi, tpi, tri = reheat(m1, hi1, hi1, 1e-9)
tmax1 = rows[2][2] / MPL
yinst = m1**3 * J(tmax1 / m1)
check("GP07", abs(ya / yb - 1) < 1e-3 and abs(yc / yb - 1) < 1e-2 and abs(tpa / tpk_an - 1) < 0.01 and tpi < tmax1,
      f"m_a = 1 eV, lighter species, Gamma_phi = 1e-3 H_I: Y = {ya:.6e} (rtol 1e-8), {yb:.6e} (1e-10), {yc:.6e} (1e-10, steps of at most 0.005 instead of 0.02 in N); T_rh = "
      f"{tra / m1:.4f} M, largest temperature {tpa / m1:.5f} M, analytic {tpk_an / m1:.5f} M; Gamma_phi = H_I: largest "
      f"temperature {tpi / tmax1:.4f} T_max, Y = {yi:.4e}, {yi / yinst:.3f} of instantaneous thermalization at T_max")

# GP08: with H_I at the isocurvature bound, the decay rate (and T_rh) for which Omega h^2 = 0.0012
lim = []
for i in (1, 2, 3):
    lam = FAS[i] / FA_LAM
    hi = HIS[i] / MPL
    om_top = omega_rh(hi, lam, hi)[0]
    lo, up = math.log(1e-12 * hi), math.log(hi)
    for _ in range(30):
        mid = 0.5 * (lo + up)
        if omega_rh(math.exp(mid), lam, hi)[0] > 0.0012:
            up = mid
        else:
            lo = mid
    om, tpk, trh = omega_rh(math.exp(lo), lam, hi)
    lim.append((MAS[i], math.exp(lo) / hi, trh, tpk, DL * lam, rows[i][5], om_top))
check("GP08", lim[1][6] > 0.0012 and lim[0][6] < 0.0012 and lim[2][6] < 0.0012 and lim[1][2] < lim[1][5],
      "; ".join((f"m_a = {l[0]:.0e} eV: Omega h^2 = {l[6]:.3e} at Gamma_phi = H_I, so no limit for Gamma_phi <= H_I "
                 f"(T_rh up to {l[2]:.3e} GeV = {l[2] / l[4]:.4f} Delta_L)") if l[6] <= 0.0012 else
                (f"m_a = {l[0]:.0e} eV: Omega h^2 = {l[6]:.3e} at Gamma_phi = H_I; Omega h^2 <= 0.0012 needs Gamma_phi <= "
                 f"{l[1]:.3e} H_I, T_rh <= {l[2]:.3e} GeV = {l[2] / l[4]:.4f} Delta_L (largest temperature {l[3]:.3e} GeV; "
                 f"instantaneous thermalization allows {l[5]:.3e} GeV)") for l in lim))

with open(os.path.join(ROOT, "reports", "onefield_gravprod_python.txt"), "w") as f:
    f.write("Graviton-exchange production of the heavy quasi-particles, one-field set C, Python\n" + "\n".join(OUT) + "\n")
    f.write(f"{sum(x.split()[2] == 'PASS' for x in OUT)}/{len(OUT)} checks PASS\n")
