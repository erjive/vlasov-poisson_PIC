"""Pruebas de los invariantes de Casimir en las corridas de la nube (2026-12-10).

Motivación: Nastac, Ginat, Ewart, Barnes y Schekochihin, "Violent relaxation redux", arXiv:2611.09531. Allí la
relajación violenta conserva los invariantes de Casimir solo durante un tiempo del orden de tau_dyn log N, porque una
mezcla caótica lleva la estructura fina hasta la escala del ruido de partículas. Aquí se mide lo mismo en la nube,
con las corridas del PIC que ya existen:

  c2         C_2 de grano grueso y contenido de bolsas de agua de las nubes que se relajan (p2, anillo y meseta con
             Gamma = 0.1) en las retículas 3200 x 100 (H_) y 6400 x 200 (H2_) de VlasovPoisson_PIC_sp, frente a la
             mezcla de fases exacta de cada retícula.
  nucleo     el núcleo de I_M010, I_M020 e I_M100 (3200 x 200): densidad de grano grueso frente a F_max, llenado phi
             y uniformidad U de sus valores de f (D = phi U = fbar/<f>), composición y origen de sus partículas.
  reticulas  modelo epicíclico: separación entre las corridas largas R020_100 y R025_100 en las retículas 200 x 50,
             300 x 75 y 400 x 100 (exe/demo_eta/reducido, ya corridas).
  gemelas    modelo epicíclico: la corrida R020_100 de cada retícula repetida con las posiciones iniciales
             desplazadas DELTA hasta 100 tau_1 (18 min en total con cuatro núcleos); 'separaciones' mide la distancia
             a la corrida guardada y 'libre' la misma separación en la mezcla libre.
  celdas     D del núcleo de I_M020 en celdas más pequeñas que el disco.
  tiempos    las cifras del documento: tiempos de acuerdo y de divergencia, Gamma y origen del núcleo.
  filas_columnas  retículas 400 x 50 y 200 x 100 del modelo y sus gemelas: ¿manda N_J o N_Q? (unos 10 min).
  figura_origen   figura del origen del núcleo para la Sección V.D del artículo y sus cifras.

Resultados (2026-12-10) en el documento "Casimir diagnostics of the cloud simulations" (Claude Docs).

Definiciones. Cada partícula del PIC ocupa una celda de la retícula inicial, de área dJ dQ en el espacio de fases, y
lleva el valor fino f_i = m_i/(dJ dQ); la evolución conserva esas áreas. En una malla de grano grueso de celdas de
área A_b, fbar_b = M_b/A_b y C_2 = sum_b M_b^2/A_b, frente al fino sum_i m_i^2/(dJ dQ): R = C_2/C_2,fino <= 1 baja
cuando la estructura fina pasa bajo la celda. En una región de área A con N partículas, phi = N dJ dQ/A es la fracción
ocupada por gas y U = (sum m)^2/(N sum m^2) la uniformidad de sus valores de f; D = phi U = fbar/<f>_masa vale 1 solo
si la región está llena de gas de un solo valor de f (degenerada, en el lenguaje de Lynden-Bell).

    python3 casimires.py c2|nucleo|reticulas|gemelas|separaciones|libre|celdas|tiempos|filas_columnas|figura_origen|todo
"""
import os, sys, struct, zipfile, time
for _k, _v in (('OMP_NUM_THREADS', '4'), ('OMP_PLACES', 'cores'), ('OMP_PROC_BIND', 'close')):
    os.environ.setdefault(_k, _v)               # cuatro hilos en los núcleos físicos (modelo epicíclico)
import numpy as np

AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, AQUI)
import bulto as B
import reducido as R
from demo_eta import EXE

SAL = os.path.join(EXE, 'casimires')
SP = B.SP                                        # VlasovPoisson_PIC_sp/exe/rep/12_nube
SJ, SQ = 0.1, 0.1
DOSPI = 2*np.pi
C_ISO = R.fondo('isocrono')['c']
PERFIL = {'p2': None, 'anillo': ('anillo', (0.15, 0.03)), 'meseta': ('meseta', (0.05, 0.25))}
RETICULA = {'H_': (3200, 100), 'H2_': (6400, 200), 'I_': (3200, 200), 'I6_': (3200, 1600)}
DELTA = 1e-6                                     # desplazamiento inicial de la copia gemela, en unidades de zeta


def mapa(ruta, clave):
    """Arreglo clave de un .npz sin comprimir como memmap (nucleo_criterio.mapa con la ruta completa)."""
    with zipfile.ZipFile(ruta) as z:
        inf = z.getinfo(clave + '.npy')
    with open(ruta, 'rb') as f:
        f.seek(inf.header_offset)
        h = f.read(30)
        nl, xl = struct.unpack('<HH', h[26:30])
        f.seek(inf.header_offset + 30 + nl + xl)
        v = np.lib.format.read_magic(f)
        lee = np.lib.format.read_array_header_1_0 if v == (1, 0) else np.lib.format.read_array_header_2_0
        forma, fortran, tipo = lee(f)
        pos = f.tell()
    return np.memmap(ruta, dtype=tipo, mode='r', offset=pos, shape=forma, order='F' if fortran else 'C')


def familia(n):
    """La clave de RETICULA de la corrida n."""
    return n[:3] if n.startswith(('H2_', 'I6_')) else n[:2]


def celda(n):
    """Área dJ dQ de la celda de la retícula inicial de la corrida n (J en [0, 6 s_J], Q en [0, 2 pi))."""
    nj, nq = RETICULA[familia(n)]
    return 6*SJ/nj*DOSPI/nq


def reticula_exacta(forma, nj, nq):
    """Q, J y masa (suma 1) de la retícula de la forma, como la del PIC."""
    Q, J, F = R.reticula(nj, nq, sj=SJ, sq=SQ, perfil=PERFIL[forma])
    return Q, J, F/F.sum()


def aa_isocrono(r, p, L=2.0):
    """Q y J del isócrono desnudo (G = M = b = 1), con Q = 0 en el pericentro (reducido_pruebas.aa_isocrono)."""
    E = -1/(1 + np.sqrt(1 + r*r)) + 0.5*L*L/(r*r) + 0.5*p*p
    c = -0.5/E - 1.0
    e = np.sqrt(np.clip(1 - (L*L/c)*(1 + 1/c), 0, None))
    s = 1 + np.sqrt(1 + r*r)
    eta = np.arccos(np.clip((1 - (s - 2)/c)/np.where(e > 0, e, 1.0), -1, 1))
    eta = np.where(p >= 0, eta, 2*np.pi - eta)
    return np.mod(eta - e*c/(c + 1)*np.sin(eta), 2*np.pi), 1/np.sqrt(-2*E) - R.c_de_L(L)


def tau_forma(forma):
    return B.TAU1 if PERFIL[forma] is None else R.banda_perfil(PERFIL[forma], SJ)[3]


def masas_JQ(J, Q, m, dJb, nqb, njb):
    """Masa en cada celda de la malla de grano grueso (njb filas de alto dJb en J, nqb columnas en Q)."""
    ok = np.isfinite(J) & np.isfinite(Q)
    iJ = (J[ok]/dJb).astype(np.int64)
    iQ = ((np.mod(Q[ok], DOSPI))/(DOSPI/nqb)).astype(np.int64) % nqb
    d = iJ < njb
    return np.bincount(iJ[d]*nqb + iQ[d], weights=m[ok][d], minlength=njb*nqb)


# Mallas de grano grueso en (J, Q): (dJ_b, columnas). Alineadas con las dos retículas: dJ_b es un múltiplo de la fila de
# 3200 x 100 y las columnas reúnen 1 o 2 (gruesa) columnas de esa retícula.
MALLAS = {'gruesa': (6*SJ/100, 50), 'fina': (6*SJ/400, 100)}
JMAX = 12*SJ
TAGUA = (0.0, 1.0, 3.0, 10.0, 20.0, 30.0)        # instantes (en tau_1) del contenido de bolsas de agua
ETAS = np.logspace(-3, 0, 61)


def _c2_de(J, Q, m, fino):
    """R = C_2/C_2,fino en cada malla y la masa por celda en la gruesa."""
    res, Mg = {}, None
    for nombre, (dJb, nqb) in MALLAS.items():
        njb = int(round(JMAX/dJb))
        M = masas_JQ(J, Q, m, dJb, nqb, njb)
        res[nombre] = (M*M).sum()/(dJb*DOSPI/nqb)/fino
        if nombre == 'gruesa':
            Mg = M
    return res, Mg


def _agua(M, A, fmax):
    """Fracción de la masa en celdas con fbar > eta F_max, para eta en ETAS."""
    fb = M/A/fmax
    orden = np.argsort(fb)
    acum = np.cumsum(M[orden][::-1])[::-1]       # masa con fbar >= fb[orden][k]
    k = np.searchsorted(fb[orden], ETAS, side='right')
    return np.where(k < len(acum), acum[np.minimum(k, len(acum) - 1)], 0.0)/M.sum()


def c2(forzar=False):
    """C_2 de grano grueso en el tiempo y contenido de bolsas de agua: PIC H_ y H2_ y mezcla exacta de cada retícula."""
    os.makedirs(SAL, exist_ok=True)
    for forma in PERFIL:
        sal = os.path.join(SAL, f'c2_{forma}.npz')
        if os.path.exists(sal) and not forzar:
            continue
        tau = tau_forma(forma)
        out = {}
        for pre in ('H_', 'H2_'):
            n = f'{pre}{forma}_100'
            ruta = os.path.join(SP, n, 'bulto.npz')
            d = np.load(ruta)
            t, w = d['t'], d['w'].astype(float)
            J, Q = mapa(ruta, 'J'), mapa(ruta, 'Q')
            Rr, Pr = mapa(ruta, 'R'), mapa(ruta, 'P')
            m = w/w.sum(); A = celda(n)
            nj, nq = RETICULA[pre]
            Qr, Jr, mr = reticula_exacta(forma, nj, nq)
            assert len(mr) == len(m), (n, len(mr), len(m))
            assert np.allclose(mr, m, rtol=1e-6, atol=0), f'{n}: los pesos no son los de la retícula'
            fino = (m*m).sum()/A
            fmax = m.max()/A
            ks = np.unique([np.argmin(np.abs(t - x*tau)) for x in np.arange(0.0, t[-1]/tau + 1e-9, 0.25)])
            Rg, Rf, Rge, Rfe, Rgd, Rfd = (np.empty(len(ks)) for _ in range(6))
            agua, aguae = [], []
            dJg, nqg = MALLAS['gruesa']; Ag = dJg*DOSPI/nqg
            kagua = {int(np.argmin(np.abs(t - x*tau))) for x in TAGUA}
            t0 = time.time()
            for i, k in enumerate(ks):
                r, Mg = _c2_de(np.asarray(J[k], float), np.asarray(Q[k], float), m, fino)
                Rg[i], Rf[i] = r['gruesa'], r['fina']
                Qd, Jd = aa_isocrono(np.asarray(Rr[k], float), np.asarray(Pr[k], float))   # variables del isócrono desnudo
                rd, _ = _c2_de(Jd, Qd, m, fino)
                Rgd[i], Rfd[i] = rd['gruesa'], rd['fina']
                Om = (Jr + C_ISO)**-3                 # mezcla de fases exacta en el potencial externo
                re, Mge = _c2_de(Jr, Qr + Om*t[k], mr, fino)
                Rge[i], Rfe[i] = re['gruesa'], re['fina']
                if k in kagua:
                    agua.append(_agua(Mg, Ag, fmax)); aguae.append(_agua(Mge, Ag, fmax))
            out[pre] = dict(t=t[ks]/tau, Rg=Rg, Rf=Rf, Rge=Rge, Rfe=Rfe, Rgd=Rgd, Rfd=Rfd, agua=np.array(agua), aguae=np.array(aguae),
                            tagua=np.array(sorted(t[list(kagua)]/tau)), N=len(m), neff=1.0/(m*m).sum())
            print(f'  {n}: {len(ks)} instantes, N = {len(m)}, N_ef = {1/(m*m).sum():.0f} ({time.time()-t0:.0f} s)', flush=True)
        np.savez(sal, **{f'{p}{k}': v for p, o in out.items() for k, v in o.items()}, etas=ETAS, tau=tau)


def disco(x, y, m, rad):
    """Disco de radio rad en el plano de zeta centrado en el máximo de densidad (como reducido.medidas_plano)."""
    b = np.arange(-1.8, 1.8 + rad, 0.5*rad)
    h = np.histogram2d(x, y, bins=(b, b), weights=m)[0]
    q = h.copy(); q[1:] += h[:-1]; q[:-1] += h[1:]
    q2 = q.copy(); q2[:, 1:] += q[:, :-1]; q2[:, :-1] += q[:, 1:]
    i, j = np.unravel_index(np.argmax(q2), q2.shape)
    x0, y0 = 0.5*(b[i] + b[i + 1]), 0.5*(b[j] + b[j + 1])
    for _ in range(8):
        sel = (x - x0)**2 + (y - y0)**2 < rad**2
        if m[sel].sum() == 0:
            break
        x0, y0 = np.average(x[sel], weights=m[sel]), np.average(y[sel], weights=m[sel])
    return (x - x0)**2 + (y - y0)**2 < rad**2, (x0, y0)


NUCLEO = ('I_M010', 'I_M020', 'I_M100')


def nucleo(forzar=False):
    """Densidad, llenado, uniformidad, composición y origen del gas en el disco del núcleo (radio sqrt(0.1 s_J), el de
    m_c en el artículo) de las corridas NUCLEO, cada medio tau_1."""
    os.makedirs(SAL, exist_ok=True)
    rad = np.sqrt(2*0.05*SJ); area = np.pi*rad**2
    for n in NUCLEO:
        sal = os.path.join(SAL, f'nucleo_{n}.npz')
        if os.path.exists(sal) and not forzar:
            continue
        ruta = os.path.join(SP, n, 'bulto.npz')
        d = np.load(ruta)
        t, w = d['t'], d['w'].astype(float)
        J, Q = mapa(ruta, 'J'), mapa(ruta, 'Q')
        m = w/w.sum(); A = celda(n); fmax = m.max()/A
        fi = m/A/fmax                             # valor fino de cada partícula en unidades de F_max
        tau = B.TAU1
        ks = np.unique([np.argmin(np.abs(t - x*tau)) for x in np.arange(0.0, t[-1]/tau + 1e-9, 0.5)])
        filas = []
        for k in ks:
            j, q = np.asarray(J[k], float), np.asarray(Q[k], float)
            ok = np.isfinite(j) & np.isfinite(q)
            x, y = np.where(ok, np.sqrt(2*np.where(ok, j, 0.0))*np.cos(q), 9.0), np.where(ok, np.sqrt(2*np.where(ok, j, 0.0))*np.sin(q), 9.0)
            sel, (x0, y0) = disco(x, y, m, rad)
            md, nd, s2 = m[sel].sum(), sel.sum(), (m[sel]**2).sum()
            filas.append([t[k]/tau, md, md/area/fmax, nd*A/area, md*md/(nd*s2), (m[sel]*fi[sel]).sum()/md, np.hypot(x0, y0)])
        filas = np.array(filas)
        # origen: las partículas del disco en la última instantánea y en t = 20 tau_1, en la retícula inicial (variables del
        # isócrono desnudo, en las que se colocó; las del potencial del instante en t = 0 están deformadas por la propia nube)
        nj, nq = RETICULA['I_']
        q0, j0, ml = R.reticula(nj, nq, sj=SJ, sq=SQ)
        assert len(ml) == len(m) and np.allclose(ml/ml.sum(), m, rtol=1e-6, atol=0)
        q0 = np.angle(np.exp(1j*q0))
        orig = {}
        for etiqueta, k in (('fin', len(t) - 1), ('t20', int(np.argmin(np.abs(t - 20*tau))))):
            j, q = np.asarray(J[k], float), np.asarray(Q[k], float)
            ok = np.isfinite(j) & np.isfinite(q)
            x, y = np.where(ok, np.sqrt(2*np.where(ok, j, 0.0))*np.cos(q), 9.0), np.where(ok, np.sqrt(2*np.where(ok, j, 0.0))*np.sin(q), 9.0)
            sel, _ = disco(x, y, m, rad)
            orig[etiqueta] = sel
        np.savez(sal, filas=filas, sel_fin=orig['fin'], sel_t20=orig['t20'], j0=j0, q0=q0, m=m, fi=fi, area=area,
                 A=A, tau=tau)
        f = filas
        print(f'  {n}: t = 0: m_d = {f[0,1]:.4f}, fbar/F_max = {f[0,2]:.3f}, phi = {f[0,3]:.3f}, U = {f[0,4]:.3f};'
              f' t >= 20 tau_1: m_d = {f[f[:,0] >= 20, 1].mean():.4f}, fbar/F_max = {f[f[:,0] >= 20, 2].mean():.3f},'
              f' phi = {f[f[:,0] >= 20, 3].mean():.3f}, U = {f[f[:,0] >= 20, 4].mean():.3f}, <f>/F_max = {f[f[:,0] >= 20, 5].mean():.3f}', flush=True)


LARGAS = {0.02: ('R020_100c', 'R020_100m', 'R020_100'), 0.025: ('R025_100c', 'R025_100m', 'R025_100')}
HZ = 0.05                                        # celda de la malla en el plano de zeta del modelo


def _densidad(X, Y, m):
    b = np.arange(-1.25, 1.25 + 1e-9, HZ)
    return np.histogram2d(X, Y, bins=(b, b), weights=m)[0]


def reticulas(forzar=False):
    """Distancia de variación total entre las densidades de grano grueso del modelo epicíclico en dos retículas, y
    h_1 de cada una, en las corridas largas (hasta 100 tau_1)."""
    os.makedirs(SAL, exist_ok=True)
    sal = os.path.join(SAL, 'reticulas.npz')
    if os.path.exists(sal) and not forzar:
        return
    out = {}
    for masa, nombres in LARGAS.items():
        D = [np.load(os.path.join(R.DATOS, f'{n}.npz')) for n in nombres]
        t = D[0]['t']; tau = R.tau1()
        ms = [d['m']/d['m'].sum() for d in D]
        XY = [(d['X'], d['Y']) for d in D]       # una sola lectura de cada arreglo
        ks = np.arange(0, len(t), 5)
        tv = np.empty((len(ks), 3)); h1 = np.empty((len(ks), 3), complex)
        for i, k in enumerate(ks):
            rho = [_densidad(X[k].astype(float), Y[k].astype(float), m) for (X, Y), m in zip(XY, ms)]
            tv[i] = [0.5*np.abs(rho[0] - rho[2]).sum(), 0.5*np.abs(rho[1] - rho[2]).sum(), 0.5*np.abs(rho[0] - rho[1]).sum()]
            for j, ((X, Y), m) in enumerate(zip(XY, ms)):
                z = X[k].astype(float) + 1j*Y[k].astype(float)
                h1[i, j] = (m*np.conj(z)/(np.abs(z) + 1e-300)).sum()
        neff = [1.0/(m*m).sum() for m in ms]
        out[f'{masa:g}'] = dict(t=t[ks]/tau, tv=tv, h1=h1, neff=np.array(neff), N=np.array([len(m) for m in ms]))
        print(f'  M = {masa:g}: N_ef = {", ".join(f"{x:.0f}" for x in neff)}', flush=True)
    np.savez(sal, **{f'{k}_{c}': v for k, o in out.items() for c, v in o.items()})


GEMELAS = (('R020_100c', 200, 50), ('R020_100m', 300, 75), ('R020_100', 400, 100))


def gemelas(forzar=False, tfin=32730.0, lista=None):
    """Copia de cada corrida R020_100* con las posiciones iniciales desplazadas DELTA (dirección al azar, semilla fija),
    integrada con el mismo esquema (RK4, dt = 2.5, suma en precisión simple). Antes comprueba que la copia sin desplazar
    reproduce la corrida guardada."""
    os.makedirs(SAL, exist_ok=True)
    for nombre, nj, nq in (lista or GEMELAS):
        sal = os.path.join(SAL, f'gemela_{nombre}.npz')
        if os.path.exists(sal) and not forzar:
            continue
        A = np.load(os.path.join(R.DATOS, f'{nombre}.npz'))
        par = A['par']; masa, dt = float(par[0]), float(par[3])
        assert (int(par[1]), int(par[2])) == (nj, nq)
        Q, J, w = R.reticula(nj, nq, sj=SJ, sq=SQ)
        # la copia sin desplazar reproduce la corrida guardada en los primeros 50 instantes de salida?
        M = R.Modelo(Q, J, w, masa, esquema='rk4', simple=True)
        npas = int(round(R.SALIDA/dt))
        for k in range(1, 51):
            for _ in range(npas):
                M.paso(dt)
        err = max(np.abs(M.x.astype(np.float32) - A['X'][50]).max(), np.abs(M.y.astype(np.float32) - A['Y'][50]).max())
        print(f'  {nombre}: copia sin desplazar frente a la guardada en t = {50*R.SALIDA:.0f}: max |dzeta| = {err:.1e}', flush=True)
        M = R.Modelo(Q, J, w, masa, esquema='rk4', simple=True)
        rng = np.random.default_rng(20261210)
        fase = rng.uniform(0.0, DOSPI, M.n)
        M.x = M.x + DELTA*np.cos(fase); M.y = M.y + DELTA*np.sin(fase)
        nsal = int(round(tfin/R.SALIDA))
        XB = np.empty((nsal + 1, M.n), np.float32); YB = np.empty((nsal + 1, M.n), np.float32)
        XB[0], YB[0] = M.x, M.y
        t0 = time.time()
        for k in range(1, nsal + 1):
            for _ in range(npas):
                M.paso(dt)
            XB[k], YB[k] = M.x, M.y
        print(f'  {nombre}: gemela hasta t = {tfin:.0f} ({time.time()-t0:.0f} s)', flush=True)
        np.savez(sal, XB=XB, YB=YB, err_rep=err, delta=DELTA)


def separacion(nombre):
    """Separación entre la corrida guardada y su gemela: rms de |dzeta| con peso m, |dh_1| y distancia entre los centros
    de los discos del núcleo."""
    A = np.load(os.path.join(R.DATOS, f'{nombre}.npz')); G = np.load(os.path.join(SAL, f'gemela_{nombre}.npz'))
    XA, YA, XB, YB = A['X'], A['Y'], G['XB'], G['YB']
    m = A['m']/A['m'].sum(); t = A['t'][:len(XB)]; tau = R.tau1()
    rad = np.sqrt(2*0.05*SJ)
    d = np.empty(len(t)); dh = np.empty(len(t)); dc = np.full(len(t), np.nan)
    for k in range(len(t)):
        za = XA[k].astype(float) + 1j*YA[k].astype(float)
        zb = XB[k].astype(float) + 1j*YB[k].astype(float)
        d[k] = np.sqrt((m*np.abs(za - zb)**2).sum())
        dh[k] = np.abs((m*(np.conj(za)/np.abs(za) - np.conj(zb)/np.abs(zb))).sum())
        if k % 10 == 0:
            _, ca = disco(za.real, za.imag, m, rad); _, cb = disco(zb.real, zb.imag, m, rad)
            dc[k] = np.hypot(ca[0] - cb[0], ca[1] - cb[1])
    return t/tau, d, dh, dc, 1.0/(m*m).sum()


def separaciones(lista=None):
    """sep_<corrida>.npz: separación de cada corrida R020_100* respecto a su gemela (separacion())."""
    for nombre, _, _ in (lista or GEMELAS):
        t, d, dh, dc, neff = separacion(nombre)
        np.savez(os.path.join(SAL, f'sep_{nombre}.npz'), t=t, d=d, dh=dh, dc=dc, neff=neff)


def libre():
    """libre_<corrida>.npz: separación de dos copias en la mezcla libre (sin autogravedad) con el mismo desplazamiento
    inicial que las gemelas; crece linealmente en t."""
    tau, c = R.tau1(), R.fondo()['c']
    for nombre, nj, nq in GEMELAS:
        Q, J, w = R.reticula(nj, nq, sj=SJ, sq=SQ); m = w/w.sum()
        za = np.sqrt(2*J)*np.exp(1j*Q)
        fase = np.random.default_rng(20261210).uniform(0.0, DOSPI, len(Q))
        zb = za + DELTA*np.exp(1j*fase)
        Ja, Jb = 0.5*np.abs(za)**2, 0.5*np.abs(zb)**2
        t = np.arange(0.0, 32730.0 + 1, R.SALIDA)
        d = np.array([np.sqrt((m*np.abs(zb*np.exp(1j*(Jb + c)**-3*x) - za*np.exp(1j*(Ja + c)**-3*x))**2).sum()) for x in t])
        np.savez(os.path.join(SAL, f'libre_{nombre}.npz'), t=t/tau, d=d)


def celdas(n='I_M020', hs=(0.02, 0.05)):
    """D medio (con peso de masa) en celdas de lado h dentro del disco del núcleo, en t = 0 y en la última instantánea;
    las celdas con menos de 4 partículas quedan fuera. Con h < 0.02 las columnas de la retícula lo deforman."""
    ruta = os.path.join(SP, n, 'bulto.npz')
    d = np.load(ruta); m = d['w'].astype(float); m /= m.sum(); A = celda(n); t = d['t']
    J, Q = mapa(ruta, 'J'), mapa(ruta, 'Q'); rad = np.sqrt(2*0.05*SJ)
    for k in (0, len(t) - 1):
        j, q = np.asarray(J[k], float), np.asarray(Q[k], float); ok = np.isfinite(j) & np.isfinite(q)
        r = np.sqrt(2*np.where(ok, j, 0.0)); x, y = np.where(ok, r*np.cos(q), 9.0), np.where(ok, r*np.sin(q), 9.0)
        sel, (x0, y0) = disco(x, y, m, rad)
        for h in hs:
            clave = np.floor((x[sel] - x0)/h).astype(np.int64)*100000 + np.floor((y[sel] - y0)/h).astype(np.int64)
            _, inv = np.unique(clave, return_inverse=True)
            M, S2, N = np.bincount(inv, weights=m[sel]), np.bincount(inv, weights=m[sel]**2), np.bincount(inv)
            u = N >= 4
            print(f'  {n} t = {t[k]/B.TAU1:4.1f} tau_1, h = {h}: D = {(M[u]*M[u]*M[u]*A/(h*h*S2[u])).sum()/M[u].sum():.3f}')


def _cruce(t, y, umbral, ventana):
    """Primer t en el que la media móvil centrada de y (ventana en las mismas unidades que t) pasa de umbral."""
    k = max(1, int(round(ventana/(t[1] - t[0]))))
    s = np.where(np.convolve(y, np.ones(k)/k, mode='same') > umbral)[0]
    return t[s[0]] if len(s) else np.nan


def tiempos():
    """Las cifras del documento que no salen directamente de un paso: tiempos de acuerdo entre las retículas del PIC
    (|dR|/R > 5 % después de 1 tau_1), tiempos de divergencia de las gemelas (media de 5 tau_1 de |dh_1| > 1e-3,
    con instantáneas cada tau_1) y de separación entre retículas del modelo (media de 5 tau_1 de |dh_1| > 0.03)."""
    for forma in PERFIL:
        d = np.load(os.path.join(SAL, f'c2_{forma}.npz')); t = d['H_t']
        fila = []
        for k in ('Rgd', 'Rfd'):
            rel = np.abs(d['H_' + k] - d['H2_' + k])/d['H2_' + k]
            s = np.where((t >= 1.0) & (rel > 0.05))[0]
            fila.append(f'{k}: {t[s[0]]:.1f}' if len(s) else f'{k}: nunca')
        i10 = np.argmin(np.abs(t - 10))
        print(f'  {forma}: lattices difieren > 5 % desde {", ".join(fila)} tau_1; PIC/libre a 10 tau_1 = {d["H2_Rgd"][i10]/d["H2_Rge"][i10]:.2f}')
    for nombre, _, _ in GEMELAS:
        s = np.load(os.path.join(SAL, f'sep_{nombre}.npz'))
        k = np.unique([np.argmin(np.abs(s['t'] - x)) for x in np.arange(0, 100.5, 1.0)])
        print(f'  {nombre}: N_ef = {float(s["neff"]):.0f}, la gemela diverge en {_cruce(s["t"][k], s["dh"][k], 1e-3, 5.0):.0f} tau_1')
    d = np.load(os.path.join(SAL, 'reticulas.npz'))
    for masa in LARGAS:
        t, h1 = d[f'{masa:g}_t'], d[f'{masa:g}_h1']
        print(f'  M = {masa:g}: 200 x 50 y 300 x 75 se separan de 400 x 100 en '
              + ' y '.join(f'{_cruce(t, np.abs(h1[:, j] - h1[:, 2]), 0.03, 5.0):.1f}' for j in (0, 1)) + ' tau_1')
    for n in NUCLEO:
        d = np.load(os.path.join(SAL, f'nucleo_{n}.npz')); m, s, q0, j0 = d['m'], d['sel_fin'], d['q0'], d['j0']
        print(f'  {n}: Gamma = {R.gamma_prom(float(n[3:])/1000):.3f}; masa del núcleo con Q0 > 0: {m[s][q0[s] > 0].sum()/m[s].sum():.3f};'
              f' <J0> del núcleo/<J> = {(m[s]*j0[s]).sum()/m[s].sum()/(m*j0).sum():.2f}')


# Prueba del 2026-12-10: ¿fija el tiempo de divergencia el número de filas N_J o el de columnas N_Q? Las dos retículas tienen
# el mismo N_ef = 446. Predicción, escrita antes de correr: si manda N_J (tiempo de Nyquist de las filas,
# pi/(|Omega'(<J>)| dJ) = 0.22 N_J tau_1), 400 x 50 diverge cerca de 87 tau_1, como 400 x 100, y 200 x 100 cerca de 43 tau_1,
# como 200 x 50; si manda N_ef, las dos divergen al mismo tiempo, entre 45 y 72 tau_1.
FILAS_COLUMNAS = (('R020_100_400x50', 400, 50), ('R020_100_200x100', 200, 100))


def h1_corrida(nombre):
    """t/tau_1 y h_1(t) de una corrida guardada del modelo epicíclico."""
    d = np.load(os.path.join(R.DATOS, f'{nombre}.npz')); m = d['m']/d['m'].sum(); X, Y = d['X'], d['Y']
    h = np.array([(m*np.exp(-1j*np.arctan2(Y[k].astype(float), X[k].astype(float)))).sum() for k in range(len(d['t']))])
    return d['t']/R.tau1(), h


def filas_columnas():
    """Corre las retículas FILAS_COLUMNAS (M_gas/M = 0.02, RK4, dt = 2.5, hasta 100 tau_1, como R020_100) y sus gemelas, y
    compara los tiempos de divergencia con el de Nyquist de las filas."""
    for nombre, nj, nq in FILAS_COLUMNAS:
        if not os.path.exists(os.path.join(R.DATOS, f'{nombre}.npz')):
            t0 = time.time()
            R.correr(nombre, 0.02, nj, nq, 2.5, 32730.0, esquema='rk4', verboso=False)
            print(f'  {nombre}: corrida hasta 100 tau_1 ({time.time()-t0:.0f} s)', flush=True)
    gemelas(lista=FILAS_COLUMNAS)
    separaciones(lista=FILAS_COLUMNAS)
    c, tau, Jm = R.fondo()['c'], R.tau1(), R.J_promedio()
    tf, hf = h1_corrida('R020_100')
    for nombre, nj, nq in GEMELAS + FILAS_COLUMNAS:
        s = np.load(os.path.join(SAL, f'sep_{nombre}.npz'))
        k = np.unique([np.argmin(np.abs(s['t'] - x)) for x in np.arange(0, 100.5, 1.0)])
        tn = np.pi/(3*(Jm + c)**-4*6*SJ/nj)/tau
        fila = f'  {nombre:17} {nj}x{nq}: N_ef = {float(s["neff"]):4.0f}, Nyquist {tn:5.1f}, gemela diverge en {_cruce(s["t"][k], s["dh"][k], 1e-3, 5.0):5.1f} tau_1'
        if nombre != 'R020_100':
            t, h = h1_corrida(nombre); i = np.arange(0, len(t), 5)
            fila += f'; se separa de 400 x 100 en {_cruce(t[i], np.abs(h[i] - hf[i]), 0.03, 5.0):5.1f} tau_1'
        print(fila, flush=True)


def nucleo_articulo(n='I_M020'):
    """Partículas del núcleo con la definición del artículo (Sección V.D): las que en la última instantánea tienen la acción
    en las franjas [J_1, J_2] de m_ex (bulto.exceso), las mismas que definen r_c y a_c. Devuelve la máscara, la masa
    relativa de cada partícula, su lugar (Q0, J0) en la retícula inicial y el área de la región [J_1, J_2]."""
    e = B.exceso(n); sel = e['sel']; x = np.append(np.arange(401)*B.FRANJA, np.inf)
    d = B.fotos(n, os.path.join(SP, n)); m = d['w'].astype(float); m /= m.sum()      # fotos.npz o bulto.npz
    jf = np.asarray(d['J'][-1], float)/SJ
    k = np.searchsorted(x, jf, side='right') - 1
    parte = (k < len(sel)) & sel[np.minimum(k, len(sel) - 1)]
    q0, j0, ml = R.reticula(*RETICULA[familia(n)], sj=SJ, sq=SQ)
    assert np.allclose(ml/ml.sum(), m, rtol=1e-6, atol=0)
    a = np.where(sel)[0]
    return parte, m, np.angle(np.exp(1j*q0)), j0, 2*np.pi*(x[a[-1] + 1] - x[a[0]])*SJ


def figura_origen(n=None, destino=None, tam=0.1):
    """Figura de la Sección V.D del artículo (docs/articulo/figuras/nucleo_origen.pdf, 2026-12-10, rehecha el 2026-12-15):
    para M_gas/M = 0.02, las partículas en el plano (r, p_r) en seis tiempos, con el gas que al final está en el núcleo en
    naranja. Escribe también las cifras del texto. Corrida n: por omisión la de B.FIGURAS (I6_M020, 10^6 partículas,
    desde el 2026-12-18; antes I_M020). `destino`: la carpeta de salida (por omisión, la de las figuras del artículo).
    `tam`: área de los puntos (2026-12-18, elegida por Erik: 0.1 con 10^6 partículas; con 0.05, la misma tinta que 0.4
    con 124 384, queda moiré de las columnas de la retícula en el halo a t = 0; antes, con I_M020, era 0.4)."""
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from demo_eta import RAIZ
    n = n or B.FIGURAS['B02q']
    parte, m, q0, j0, area = nucleo_articulo(n)
    A = celda(n); W = m[parte].sum(); jm = (m*j0).sum()
    print(f'  núcleo de {n}: {W:.3f} del gas; con Q0 > 0: {m[parte][q0[parte] > 0].sum()/W:.3f}; con J0 < <J>: '
          f'{m[parte][j0[parte] < jm].sum()/W:.3f}; <J0> = {(m[parte]*j0[parte]).sum()/W/jm:.2f} <J>; '
          f'<F>/F_max = {(m[parte]**2).sum()/W/m.max():.3f} (nube {(m*m).sum()/m.max():.3f}); '
          f'área de las celdas / área de la región = {parte.sum()*A/area:.3f}')
    capa = (j0 < 0.05*SJ) & (np.abs(q0) < 0.25)
    print(f'  capa J0 < 0.05 sigma_J, |Q0| < 0.25: {m[capa].sum():.1e} del gas, en el núcleo {m[capa & parte].sum()/m[capa].sum():.3f}')
    # Desde el 2026-12-15 (pedido de Erik: la versión en (Q, J) no se entendía): las partículas en el plano (r, p_r), en
    # naranja las del núcleo y en gris el resto, en las instantáneas más cercanas a múltiplos del período radial
    # 2 pi/kappa_0 de la órbita circular (las instantáneas van cada 10 unidades: desfase de hasta 0.26 rad), para que no
    # se vea la oscilación radial común. Ejes con dp = kappa_0 dr: las órbitas cercanas a la órbita circular son círculos.
    d = B.fotos(n, os.path.join(SP, n)); t = d['t']; lw = B.colores(d['w'])
    Rr, Pp, Jt = d['R'], d['P'], d['J']
    e = B.exceso(n); a_ = np.where(e['sel'])[0]; J1, J2 = a_[0]*B.FRANJA*SJ, (a_[-1] + 1)*B.FRANJA*SJ
    # Sin espacio de fases vacío a todas las escalas en J (2026-12-15, cifra "about one percent" de V.D): las celdas de
    # las partículas del núcleo con J_1 <= J <= x al final cubren el área 2 pi (x - J_1) de esa franja. (Los huecos que se
    # ven entre las partículas son las columnas de la retícula, cuyas celdas son hasta 30 veces más anchas en ángulo que
    # en acción: 2 J dQ/dJ = 33.5 J/sigma_J con 3200 x 200.)
    jf = np.asarray(Jt[len(t) - 1], float)
    for x in (0.005, 0.01, 0.02, 0.03, 0.045, J2/SJ):
        cuantas = np.sum(parte & (jf <= x*SJ))
        print(f'  J_1 <= J <= {x:.3f} sigma_J: {cuantas} partículas, área de sus celdas / área de la franja = '
              f'{cuantas*A/(2*np.pi*(x*SJ - J1)):.3f}')
    R0, kap = 5.742, (0.5*(2.0 + np.sqrt(8.0)))**-3
    def rgba(base, a0, a1):
        c = np.zeros((len(lw), 4)); c[:, :3] = base; c[:, 3] = a0 + (a1 - a0)*np.clip((lw + 4)/4, 0, 1); return c
    GRIS, NAR = (0.5, 0.5, 0.5), (0.835, 0.369, 0.0)
    cg, cn = rgba(GRIS, 0.04, 0.55), rgba(NAR, 0.15, 1.0)
    dr = 3.2; dp = kap*dr
    plt.rcParams.update({'font.size': 9})
    fig, ax = plt.subplots(2, 3, figsize=(6.4, 4.6), layout='constrained', sharex=True, sharey=True)
    for a, vueltas in zip(ax.flat, (0, 1, 2, 4, 12, 113)):
        k = int(np.argmin(np.abs(t - vueltas*2*np.pi/kap)))
        r, p = np.asarray(Rr[k]), np.asarray(Pp[k])
        dentro = m[parte][np.asarray(Jt[k], float)[parte] <= J2].sum()/W
        print(f'  t/tau_1 = {t[k]/B.TAU1:6.2f}: desfase {kap*(t[k] - vueltas*2*np.pi/kap):+.2f} rad, gas del núcleo con J <= J_2 '
              f'= {dentro:.2f}')
        a.scatter(r[~parte], p[~parte], c=cg[~parte], s=tam, lw=0, rasterized=True)
        a.scatter(r[parte], p[parte], c=cn[parte], s=tam, lw=0, rasterized=True)
        a.plot(R0, 0, '+', color='k', ms=6, mew=0.9)
        a.set_xlim(R0 - dr, R0 + dr); a.set_ylim(-dp, dp); a.set_box_aspect(1)
        a.text(0.04, 0.95, f'$t/\\tau_1 = {t[k]/B.TAU1:.2f}$', transform=a.transAxes, va='top', fontsize=8)
    for a in ax[1]:
        a.set_xlabel('$r$')
    for a in ax[:, 0]:
        a.set_ylabel('$p_r$')
    from matplotlib.patches import Patch
    fig.legend(handles=[Patch(color=NAR, label='gas in the core at the end'),
                        Patch(color=GRIS, alpha=0.55, label='rest of the gas')],
               loc='outside upper center', ncol=2, frameon=False, fontsize=8)
    destino = destino or os.path.join(RAIZ, 'docs', 'articulo', 'figuras')
    fig.savefig(os.path.join(destino, 'nucleo_origen.pdf'), dpi=300); plt.close(fig)


if __name__ == '__main__':
    pasos = sys.argv[1:] or ['todo']
    if 'todo' in pasos:
        pasos = ['c2', 'nucleo', 'reticulas', 'gemelas', 'separaciones', 'libre', 'celdas', 'tiempos']
    for p in pasos:
        print(f'== {p}', flush=True)
        globals()[p]()
