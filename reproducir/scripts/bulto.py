"""El bulto: el dato inicial de 09_autogravedad a varias masas.

F0 = exp(-sin^2(Q/2)/sp^2) J^2 exp(-J^2/sr^2), sp = sr = 0.1, en la malla regular
(Q, J) del isócrono desnudo (state = aa_quad, dftype = gauss: lo genera el propio
código). No es un equilibrio más una perturbación: toda la masa está concentrada
en una fase orbital, con armónicos hasta k ~ 1/sp. La pregunta es si, al crecer
la masa, la autogravedad del bulto lo mantiene unido contra la cizalla de la
mezcla de fases.

Corridas: B0 sin autogravedad (la mezcla libre), B1..B5 con a0 = 1e-3 ... 0.3 y
Npc = 25 como el original, y B4q (a0 = 0.1, Npc = 100) para la resolución en Q.
Las tandas posteriores (transición en masa, otras anchuras, Kepler y las pruebas
numéricas en la transición) están comentadas junto a CORRIDAS.

Pasos: preparar, correr, analizar, figuras, videos (como demo_eta.py). Todo
queda en exe/demo_eta/bulto/; figuras en docs/demo_eta/figuras/bulto_*; videos en
reproducir/videos/demo_eta/bulto_*.mp4.

El mapa (Q, J) de cada instantánea se calcula en el potencial de ESE instante
(el dato no es estacionario y no hay un equilibrio fijo que sirva de marco).
"""
import os, sys, subprocess, time, argparse, warnings, numpy as np
AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, AQUI)
warnings.filterwarnings('ignore', category=RuntimeWarning)
from demo_eta import envolvente, norma, metadatos, RAIZ, EXE, FIGDIR, VIDDIR

BASE = os.path.join(EXE, 'demo_eta', 'bulto')
# Desde el 2026-12-08 las imágenes del espacio de fases del artículo (bulto_fase.pdf y rapidez_zeta.pdf) usan corridas de
# VlasovPoisson_PIC_sp con el mismo dato que B2q, B02q y B4q y más partículas: retícula 3200 x 200 recortada a 124 384
# (tanda "imagenes" de reproducir/scripts/nube_L.py, en el cluster). ruta() las busca en ese repositorio.
SP = os.path.join(os.environ.get('VP_PIC_SP', os.path.join(os.path.dirname(RAIZ), 'VlasovPoisson_PIC_sp')),
                  'exe', 'rep', '12_nube')
IMAGEN = {'B2q': 'I_M010', 'B02q': 'I_M020', 'B4q': 'I_M100'}
# Desde el 2026-12-18 las figuras del espacio de fases (fig_fase, casimires.figura_origen, colas.fase_rapidez) usan el
# mismo dato con 10^6 partículas: retícula 3200 x 1600 recortada a 1 004 640 (tanda "millon" de nube_L.py). Leen solo
# las instantáneas de las figuras, de fotos.npz (nube_L.py fotos, en el cluster) o del bulto.npz por memmap (fotos()).
FIGURAS = {'B2q': 'I6_M010', 'B02q': 'I6_M020', 'B4q': 'I6_M100'}
# Desde el 2026-12-19 la Fig. 3 (fig_series) usa las seis nubes con 10^6 partículas en esa misma retícula: |h_1| de
# <corrida>/armonicos.npz y D de <corrida>/campo.npz (nube_L.py medir, con campo_particulas), sin leer el bulto.npz. Con
# las retículas de antes (400 x 25 en B0 y B1, 400 x 100, 3200 x 100 en B025h) las colas de D tras ~15 tau_1 eran ruido.
SERIES = {'B0': 'I6_libre', 'B1': 'I6_M001', 'B2q': 'I6_M010', 'B02q': 'I6_M020', 'B025h': 'I6_M025', 'B4q': 'I6_M100'}
PARDIR = os.path.join(RAIZ, 'reproducir', 'corridas', '12_demo_eta')
PLANTILLA = os.path.join(RAIZ, 'reproducir', 'corridas', '09_autogravedad', 'sg__long_a0_1e-2.par')
TFIN, DT, SALIDA = 10000, 0.05, 200
RVENT = (3.0, 15.0)
# Banda del isócrono desnudo para J^2 exp(-J^2/0.1^2), umbral del 1 % (eta.py).
OM_MIN, OM_MAX, DJ_SOP = 0.0513, 0.0705, 0.270
TAU1 = 2*np.pi/(OM_MAX - OM_MIN)

CORRIDAS = [
    ('B0', 0.01, 25, False, 'no self-gravity: free mixing'),
    ('B1', 0.001, 25, True, r'$a_0=10^{-3}$'),
    ('B2', 0.01, 25, True, r'$a_0=10^{-2}$ (the largest in 09\_autogravedad)'),
    ('B3', 0.03, 25, True, r'$a_0=0.03$'),
    ('B4', 0.1, 25, True, r'$a_0=0.1$'),
    ('B5', 0.3, 25, True, r'$a_0=0.3$'),
    ('B4q', 0.1, 100, True, r'$a_0=0.1$, $N_{pc}=100$'),
]
# Segunda tanda (2026-10-19): la transición en masa entre a0 = 0.01 y 0.1, y la convergencia
# del residuo de B2 (|h1| ~ 3e-3, 40 veces la mezcla libre) y de un caso de la transición.
CORRIDAS += [
    ('B015', 0.015, 25, True, r'$a_0=0.015$'),
    ('B02', 0.02, 25, True, r'$a_0=0.02$'),
    ('B025', 0.025, 25, True, r'$a_0=0.025$'),
    ('B04', 0.04, 25, True, r'$a_0=0.04$'),
    ('B05', 0.05, 25, True, r'$a_0=0.05$'),
    ('B07', 0.07, 25, True, r'$a_0=0.07$'),
    ('B2q', 0.01, 100, True, r'$a_0=10^{-2}$, $N_{pc}=100$'),
    ('B2j', 0.01, 25, True, r'$a_0=10^{-2}$, $N_{rc}=800$'),
    ('B02q', 0.02, 100, True, r'$a_0=0.02$, $N_{pc}=100$'),
]
CAMBIOS = {'B2j': {'Nrc': '800'}}              # cambios en el .par fuera de los de preparar()
# Tercera tanda (2026-10-19): si la transición cae en el mismo mu cuando cambia el ancho del bulto
# en ángulo (sp = s_Q) o en acción (sr = s_J), y el mismo dato en el potencial de Kepler (el de
# Chaturvedi y Luk), con las partículas colocadas desde Python en sus variables de ángulo-acción.
for sq, npc, masas in ((0.2, 50, (0.01, 0.02, 0.04, 0.08)), (0.4, 25, (0.01, 0.02, 0.04, 0.08))):
    for m in masas:
        n = f'Q{int(sq*10)}_{m:g}'
        CORRIDAS.append((n, m, npc, True, rf'$s_Q={sq:g}$, $a_0={m:g}$'))
        CAMBIOS[n] = {'sp': str(sq)}
for sj, nrc, masas in ((0.05, 400, (0.005, 0.01, 0.02)), (0.2, 800, (0.02, 0.04, 0.08))):
    for m in masas:
        n = f'J{int(round(sj*100)):02d}_{m:g}'
        CORRIDAS.append((n, m, 25, True, rf'$s_J={sj:g}$, $a_0={m:g}$'))
        CAMBIOS[n] = {'sr': str(sj), 'Nrc': str(nrc)}
        if sj < 0.1:                           # banda más estrecha, tau_1 = 589: el doble de tiempo
            CAMBIOS[n]['Nt'] = str(2*int(round(TFIN/DT)))
FONDO = {}                                     # 'puntual': masa puntual (BGtype = sphere, r > 1)
for m in (0.01, 0.02, 0.04, 0.08):
    n = f'K_{m:g}'
    CORRIDAS.append((n, m, 25, True, rf'Kepler, $a_0={m:g}$'))
    CAMBIOS[n] = {'BGtype': 'sphere', 'state': 'checkpoint', 'checkpointfile': f'demo_eta/bulto/ic/{n}.dat'}
    FONDO[n] = 'puntual'

def recorte_reticula(nj, nq, umbral, sj=0.1, sq=0.1):
    """Filas J_a y columnas Q_b de la retícula de puntos medios con nj filas en [0, 6 s_J] y nq
    columnas en [0, 2 pi) cuyo factor del dato inicial, relativo a su máximo, no baja de umbral."""
    J = (np.arange(nj) + 0.5)*6*sj/nj
    Q = (np.arange(nq) + 0.5)*2*np.pi/nq
    fj = (J/sj)**2*np.exp(1 - (J/sj)**2)
    fq = np.exp(-np.sin(0.5*Q)**2/sq**2)
    return J[fj >= umbral], Q[fq >= umbral]


# Cuarta tanda (2026-11-11): pruebas numéricas a ambos lados de la transición, B02 (mu = 0.43) y
# B025 (mu = 0.48), con un solo cambio cada vez respecto a la corrida base: doble de filas (j),
# mitad del paso radial con el mismo paso de tiempo (r) y mitad del paso de tiempo (t). Además la
# retícula fina (h): filas con dJ = 6 s_J/3200 y columnas con dQ = 2 pi/100, sin las partículas cuyo
# peso es menor que 1e-7 del máximo en alguno de los dos factores (quedan 2379 x 26, colocadas desde
# Python). El número efectivo de partículas, (sum w)^2/sum w^2, es 243 con 400 x 25, 892 con
# 400 x 100 y unas 7000 con la retícula fina; la recurrencia de las filas se retrasa ocho veces.
RETICULA = {}                                  # corrida: (filas y columnas de la retícula completa, umbral)
for base, m in (('B02', 0.02), ('B025', 0.025)):
    CORRIDAS.append((base + 'j', m, 25, True, rf'$a_0={m:g}$, $N_{{rc}}=800$'))
    CAMBIOS[base + 'j'] = {'Nrc': '800'}
    CORRIDAS.append((base + 'r', m, 25, True, rf'$a_0={m:g}$, $\Delta r=0.05$'))
    CAMBIOS[base + 'r'] = {'dr': '0.05', 'courant': '2.0'}
    CORRIDAS.append((base + 't', m, 25, True, rf'$a_0={m:g}$, $\Delta t=0.025$'))
    CAMBIOS[base + 't'] = {'courant': '0.5', 'Nt': str(2*int(round(TFIN/DT))), 'time_output': str(2*SALIDA),
                           'spatial_output': str(2*SALIDA), 'field_output': str(2*SALIDA)}
    n = base + 'h'
    RETICULA[n] = (3200, 100, 1e-7)
    filas, columnas = recorte_reticula(*RETICULA[n])
    CORRIDAS.append((n, m, len(columnas), True, rf'$a_0={m:g}$, fine lattice ($3200\times 100$, truncated)'))
    CAMBIOS[n] = {'Nrc': str(len(filas)), 'state': 'checkpoint', 'checkpointfile': f'demo_eta/bulto/ic/{n}.dat'}
# Quinta tanda (2026-11-11): masas intermedias de la familia de referencia entre B02 (mu = 0.43) y
# B025 (mu = 0.48), para distinguir un umbral de un cruce continuo. Retícula de 400 filas y columnas
# con dQ = 2 pi/100, recortada como en la cuarta tanda (quedan 299 x 26): con a0 = 0.02 la retícula
# de 400 x 100 da lo mismo que la fina en tres cifras, y recortada cuesta lo que una corrida base.
for m in (0.021, 0.022, 0.023, 0.024):
    n = f'B{int(round(m*1000)):03d}'
    RETICULA[n] = (400, 100, 1e-7)
    filas, columnas = recorte_reticula(*RETICULA[n])
    CORRIDAS.append((n, m, len(columnas), True, rf'$a_0={m:g}$, lattice $400\times 100$, truncated'))
    CAMBIOS[n] = {'Nrc': str(len(filas)), 'state': 'checkpoint', 'checkpointfile': f'demo_eta/bulto/ic/{n}.dat'}
# Sexta tanda (2026-11-22): el inicio del núcleo entre a0 = 0.015 y 0.02, donde no había corridas, con la misma
# retícula recortada de la quinta tanda. B015 ya existe con 400 x 25, así que la de 0.015 se llama B015q.
for m in (0.015, 0.016, 0.017, 0.018, 0.019):
    n = 'B015q' if m == 0.015 else f'B{int(round(m*1000)):03d}'
    RETICULA[n] = (400, 100, 1e-7)
    filas, columnas = recorte_reticula(*RETICULA[n])
    CORRIDAS.append((n, m, len(columnas), True, rf'$a_0={m:g}$, lattice $400\times 100$, truncated'))
    CAMBIOS[n] = {'Nrc': str(len(filas)), 'state': 'checkpoint', 'checkpointfile': f'demo_eta/bulto/ic/{n}.dat'}
# Séptima tanda (2026-11-22): la sexta mostró un grupo persistente desde a0 = 0.015 y ninguno en 0.01. Estas corridas
# ubican su aparición, con la misma retícula recortada.
for m in (0.011, 0.012, 0.013, 0.014):
    n = f'B{int(round(m*1000)):03d}'
    RETICULA[n] = (400, 100, 1e-7)
    filas, columnas = recorte_reticula(*RETICULA[n])
    CORRIDAS.append((n, m, len(columnas), True, rf'$a_0={m:g}$, lattice $400\times 100$, truncated'))
    CAMBIOS[n] = {'Nrc': str(len(filas)), 'state': 'checkpoint', 'checkpointfile': f'demo_eta/bulto/ic/{n}.dat'}
info = {c[0]: dict(a0=c[1], npc=c[2], sg=c[3], desc=c[4]) for c in CORRIDAS}


def parametro(n, k, defecto):
    return type(defecto)(CAMBIOS.get(n, {}).get(k, defecto))


def banda(n):
    """(Omega_min, Omega_max, ancho del soporte en J, tau_1) del fondo desnudo para el bulto n.
    Con s_J = 0.1 en el isócrono son las constantes de siempre."""
    sr, fondo = parametro(n, 'sr', 0.1), FONDO.get(n, 'isocrono')
    if sr == 0.1 and fondo == 'isocrono':
        return OM_MIN, OM_MAX, DJ_SOP, TAU1
    from scipy.optimize import brentq
    g = lambda x: x*np.exp(1 - x) - 0.01                  # (J/s_J)^2 e^{1-(J/s_J)^2} = 0.01
    xlo, xhi = brentq(g, 1e-9, 1.0), brentq(g, 1.0, 50.0)
    jlo, jhi = sr*np.sqrt(xlo), sr*np.sqrt(xhi)
    c = 0.5*(2.0 + np.sqrt(8.0)) if fondo == 'isocrono' else 2.0   # Omega = (J + c)^-3, L = 2
    omin, omax = (jhi + c)**-3, (jlo + c)**-3
    return omin, omax, jhi - jlo, 2*np.pi/(omax - omin)


def dato_kepler(n):
    """Estado inicial del bulto en el potencial de Kepler (GM = 1, L = 2): la misma F0(Q, J) que
    aa_quad, en una retícula de puntos medios de las variables de ángulo-acción de Kepler,
    J en [0, 6 s_J] y Q en [0, 2 pi); anomalía media Q = eta - e sin(eta)."""
    nrc, npc = parametro(n, 'Nrc', 400), info[n]['npc']
    sr, sp, L = parametro(n, 'sr', 0.1), parametro(n, 'sp', 0.1), 2.0
    J = (np.arange(nrc) + 0.5)*6*sr/nrc
    Q = (np.arange(npc) + 0.5)*2*np.pi/npc
    JJ, QQ = np.meshgrid(J, Q, indexing='ij')
    a = (JJ + L)**2
    e = np.sqrt(np.clip(1 - L**2/a, 0, None))
    eta = QQ.copy()
    for _ in range(60):
        eta = eta - (eta - e*np.sin(eta) - QQ)/(1 - e*np.cos(eta))
    r = a*(1 - e*np.cos(eta))
    p = np.sqrt(a)*e*np.sin(eta)/r
    F = np.exp(-np.sin(0.5*QQ)**2/sp**2)*np.exp(-JJ**2/sr**2)*JJ**2
    return r.ravel(), p.ravel(), F.ravel(), QQ.ravel(), JJ.ravel()


def dato_isocrono(n, reticula=None):
    """Estado inicial del bulto en el isócrono (G = M = b = 1, L = 2) en la retícula recortada de la
    corrida n (RETICULA), o en la retícula (nj, nq, umbral) que se pase: la misma F0(Q, J) y la misma
    inversión que el estado aa_quad del código (Binney y Tremaine, sección 3.5.2):
    s = 2 + c (1 - e cos eta), r^2 = s (s - 2), Q = eta - e c/(c + 1) sin eta, c = (J + c_L)^2 - 1."""
    nj, nq, umbral = reticula or RETICULA[n]
    sr, sp, L = parametro(n, 'sr', 0.1), parametro(n, 'sp', 0.1), 2.0
    J, Q = recorte_reticula(nj, nq, umbral, sr, sp)
    JJ, QQ = np.meshgrid(J, Q, indexing='ij')
    E = -0.5/(JJ + 0.5*(L + np.sqrt(L*L + 4)))**2
    c = -0.5/E - 1.0
    e = np.sqrt(np.clip(1 - (L*L/c)*(1 + 1/c), 0, None))
    k = e*c/(c + 1)
    eta = QQ.copy()
    for _ in range(60):
        eta = eta - (eta - k*np.sin(eta) - QQ)/(1 - k*np.cos(eta))
    s_ = 2 + c*(1 - e*np.cos(eta))
    r = np.sqrt(s_*(s_ - 2))
    p = np.sqrt(np.clip(2*(E + 1/(1 + np.sqrt(1 + r*r)) - 0.5*L*L/(r*r)), 0, None))*np.where(np.sin(eta) >= 0, 1.0, -1.0)
    F = np.exp(-np.sin(0.5*QQ)**2/sp**2)*np.exp(-JJ**2/sr**2)*JJ**2
    return r.ravel(), p.ravel(), F.ravel(), QQ.ravel(), JJ.ravel()


def ruta(*p):
    if p and (p[0] in IMAGEN.values() or p[0] in FIGURAS.values() or p[0] in SERIES.values()):
        return os.path.join(SP, *p)
    return os.path.join(BASE, *p)


def preparar():
    os.makedirs(BASE, exist_ok=True)
    lineas0 = open(PLANTILLA).read().split('\n')
    for n, a0, npc, sg, _ in CORRIDAS:
        v = {'courant': '1.0', 'Nt': str(int(round(TFIN/DT))), 'Npc': str(npc),
             'time_output': str(SALIDA), 'spatial_output': str(SALIDA), 'field_output': str(SALIDA),
             'directory': f'demo_eta/bulto/{n}', 'a0': str(a0),
             'autointeraction': '.true.' if sg else '.false.'}
        v.update(CAMBIOS.get(n, {}))
        out = [f'# Bulto {n}: el dato de 09_autogravedad (aa_quad, gauss, sr = sp = 0.1),',
               f'# a0 = {a0}, Npc = {npc}, autogravedad = {sg}. Generado por bulto.py.']
        if n in CAMBIOS:
            out.append('# Cambios: ' + ', '.join(f'{k} = {x}' for k, x in CAMBIOS[n].items()) + '.')
        for l in lineas0:
            if l.startswith('#') or '=' not in l:
                continue
            k = l.split('=')[0].strip()
            out.append(f'{k:<16} = {v[k]}' if k in v else l)
        claves = {l.split('=')[0].strip() for l in lineas0 if '=' in l and not l.startswith('#')}
        out += [f'{k:<16} = {x}' for k, x in CAMBIOS.get(n, {}).items() if k not in claves]
        open(os.path.join(PARDIR, f'bulto__{n}.par'), 'w').write('\n'.join(out) + '\n')
    for n in FONDO:
        f = os.path.join(EXE, CAMBIOS[n]['checkpointfile'])
        if not os.path.exists(f):
            os.makedirs(os.path.dirname(f), exist_ok=True)
            r, p, F, _, _ = dato_kepler(n)
            np.savetxt(f, np.column_stack([r, p, F]), fmt='%.17e')
    for n in RETICULA:
        f = os.path.join(EXE, CAMBIOS[n]['checkpointfile'])
        if not os.path.exists(f):
            os.makedirs(os.path.dirname(f), exist_ok=True)
            r, p, F, _, _ = dato_isocrono(n)
            np.savetxt(f, np.column_stack([r, p, F]), fmt='%.17e')
    print('preparado:', len(CORRIDAS))


def correr(solo=None):
    env = dict(os.environ, OMP_NUM_THREADS='4', OMP_PLACES='cores', OMP_PROC_BIND='close')
    for n, *_ in CORRIDAS:
        if (solo and n not in solo) or os.path.exists(ruta(f'{n}.ok')):
            continue
        t0 = time.time()
        r = subprocess.run(['./VP_PIC', os.path.join(PARDIR, f'bulto__{n}.par')], cwd=EXE,
                           stdout=open(ruta(f'{n}.log'), 'w'), stderr=subprocess.STDOUT, env=env)
        print(f'{"OK" if r.returncode == 0 else "FALLO":5} {n} ({time.time()-t0:.0f} s)', flush=True)
        if r.returncode == 0:
            open(ruta(f'{n}.ok'), 'w').write('')
            metadatos(n, os.path.join(PARDIR, f'bulto__{n}.par'), ruta(f'{n}.meta'))


def _mapear(tarea):
    import h5py
    from aa_numerico import MapaAA, phi_iso
    h5, claves, sg, fondo = tarea
    f = h5py.File(h5, 'r')
    rg = f['grid']['r'][:]
    desnudo = MapaAA(L=2.0, fondo=fondo)
    # potencial de fondo del código: isócrono, o BGtype = sphere (esfera homogénea de radio 1)
    phib = phi_iso(rg) if fondo == 'isocrono' else np.where(np.abs(rg) < 1, 0.5*(rg**2 - 3), -1/np.maximum(np.abs(rg), 1e-12))
    sal = []
    for k in claves:
        g = f[k]
        r, p = g['r_part'][:], g['p_part'][:]
        ps = g['potential'][:] - phib if sg else np.zeros_like(rg)
        if fondo != 'isocrono':
            ps = np.where(rg < 1, ps[np.argmin(np.abs(rg - 1))], ps)   # las órbitas no bajan de r = 1
        Q, J, E = (MapaAA(rg, ps, L=2.0, fondo=fondo) if sg else desnudo)(r, p)
        Qd, Jd = (desnudo(r, p)[:2] if sg else (Q, J))
        sal.append((g.attrs['time'], r, p, Q, J, ps, Qd, Jd))
    f.close()
    return sal


def analizar(solo=None, procesos=4):
    import h5py
    from multiprocessing import Pool
    for n, *_ in CORRIDAS:
        if (solo and n not in solo) or os.path.exists(ruta(n, 'bulto.npz')):
            continue
        t0 = time.time()
        h5 = ruta(n, 'vlasov_output.h5')
        f = h5py.File(h5, 'r')
        pasos = sorted([k for k in f if k.startswith('step_')], key=lambda k: int(k.split('_')[1]))
        rg, w = f['grid']['r'][:], f[pasos[0]]['f'][:]
        f.close()
        grupos = [(h5, pasos[i:i+25], info[n]['sg'], FONDO.get(n, 'isocrono')) for i in range(0, len(pasos), 25)]
        # Las sumas h_k se hacen en doble precisión con cada instantánea y las partículas se guardan
        # en precisión simple al vuelo: con 6e4 partículas las mil instantáneas en doble precisión
        # no caben en la memoria.
        t, R, P, Q, J, ps, hk, hkd = ([] for _ in range(8))
        with Pool(procesos) as pool:
            for b in pool.imap(_mapear, grupos):
                for ti, r, p, q, j, pot, qd, jd in b:
                    t.append(ti); ps.append(pot)
                    hk.append([np.sum(w*np.exp(-1j*m*q)) for m in range(6)])
                    hkd.append([np.sum(w*np.exp(-1j*m*qd)) for m in range(6)])
                    R.append(r.astype(np.float32)); P.append(p.astype(np.float32))
                    Q.append(q.astype(np.float32)); J.append(j.astype(np.float32))
        t, ps, hk, hkd = np.array(t), np.array(ps), np.array(hk), np.array(hkd)
        hk = hk/hk[:, :1].real
        hkd = hkd/hkd[:, :1].real
        np.savez(ruta(n, 'bulto.npz'), t=t, hk=hk, hk_desnudo=hkd, phi_self=ps, r=rg, w=w,
                 R=np.array(R), P=np.array(P), Q=np.array(Q), J=np.array(J))
        print(f'  analizado {n}: {len(t)} instantáneas ({time.time()-t0:.0f} s)', flush=True)


def cargar(n):
    return np.load(ruta(n, 'bulto.npz'), mmap_mode='r')


def arreglo(n, clave):
    """El arreglo `clave` del bulto.npz de la corrida n sin leerlo entero: un memmap de solo lectura sobre su .npy dentro
    del zip (np.savez no comprime; como casimires.mapa). np.load no hace memmap de un .npz aunque se le pida (cargar): cada
    d['R'] lee el arreglo entero, 4 GB con 10^6 partículas y 1000 instantáneas (2026-12-18). Si el arreglo está
    comprimido, lo lee entero."""
    return _memmap(ruta(n, 'bulto.npz'), clave)


class _Filas:
    """Las instantáneas (filas) de un arreglo (instantánea, partícula), indexadas con su número en la corrida completa
    (negativo: desde la última), de un fotos.npz que tiene solo algunas o de un memmap del bulto.npz que las tiene todas.
    Pedir una que no está es un error."""
    def __init__(self, x, idx, nt):
        self.x, self.nt = x, nt
        self.pos = {int(m): i for i, m in enumerate(idx)}

    def __getitem__(self, m):
        m = int(m)
        m = m + self.nt if m < 0 else m
        if m not in self.pos:
            raise KeyError(f'la instantánea {m} no está en fotos.npz: rehágalo con nube_L.py fotos')
        return np.asarray(self.x[self.pos[m]])


def fotos(n, carpeta=None):
    """t, w, L y las filas R, P, Q, J (ver _Filas) de la corrida n, cuya carpeta es por omisión ruta(n) (2026-12-18): de
    fotos.npz, las instantáneas de las figuras extraídas donde está el bulto.npz (nube_L.py fotos), si existe; si no, del
    bulto.npz por memmap, sin leerlo entero."""
    carpeta = carpeta or ruta(n)
    f = os.path.join(carpeta, 'fotos.npz')
    if os.path.exists(f):
        d = np.load(f); t = d['t']
        filas = {k: _Filas(d[k], d['idx'], len(t)) for k in 'RPQJ'}
    else:
        npz = os.path.join(carpeta, 'bulto.npz'); d = np.load(npz); t = d['t']
        filas = {k: _Filas(_memmap(npz, k), range(len(t)), len(t)) for k in 'RPQJ'}
    return dict(t=t, w=d['w'], L=d['L'] if 'L' in d.files else None, **filas)


def _memmap(npz, clave):
    """El arreglo `clave` del .npz sin comprimir npz como memmap de solo lectura (arreglo con la ruta completa)."""
    import zipfile, struct
    with zipfile.ZipFile(npz) as z:
        inf = z.getinfo(clave + '.npy')
    if inf.compress_type != zipfile.ZIP_STORED:
        return np.load(npz)[clave]
    with open(npz, 'rb') as f:
        f.seek(inf.header_offset)
        nl, xl = struct.unpack('<HH', f.read(30)[26:30])
        f.seek(inf.header_offset + 30 + nl + xl)
        v = np.lib.format.read_magic(f)
        lee = np.lib.format.read_array_header_1_0 if v == (1, 0) else np.lib.format.read_array_header_2_0
        forma, fortran, tipo = lee(f)
        pos = f.tell()
    return np.memmap(npz, dtype=tipo, mode='r', offset=pos, shape=forma, order='F' if fortran else 'C')


def potencial(n):
    """Phi_self(r, t) en la ventana radial, su media en la segunda mitad y la
    fluctuación alrededor de ella, relativa a max|media|."""
    d = cargar(n)
    t, rg, ps = d['t'], d['r'], np.asarray(d['phi_self'])
    z = (rg >= RVENT[0]) & (rg <= RVENT[1])
    media = ps[len(t)//2:].mean(0)
    esc = np.abs(media[z]).max() if np.abs(media[z]).max() > 0 else 1.0
    return t, rg, ps, media, norma((ps - media)[:, z])/esc, esc


def escalas(n):
    """omega_b del bulto a partir de la oscilación de su potencial en la primera
    vuelta radial, y mu = omega_b/Delta Omega con la banda del isócrono."""
    t, rg, ps, media, fl, esc = potencial(n)
    omin, omax, djs, _ = banda(n)
    v = t <= 2*np.pi/omin
    z = (rg >= RVENT[0]) & (rg <= RVENT[1])
    A = 0.5*(ps[v][:, z].max(0) - ps[v][:, z].min(0)).max()
    wb = np.sqrt((omax - omin)/djs*A)
    return A, wb, wb/(omax - omin)


def _forma(n):
    return parametro(n, 'sr', 0.1), parametro(n, 'sp', 0.1), 'kepler' if FONDO.get(n) == 'puntual' else 'isocrono'


def mu_pasiva(n):
    """mu = (A/(Delta Omega Delta J))^(1/2) con la A de la nube que se mueve sola en el potencial externo
    (mu_convenciones.coef_pasivo). Lo fija el dato inicial: mu = c (M_gas/M)^(1/2), con c dado por la forma de la nube.
    Es la convención del artículo desde el 2026-11-22; escalas() sigue dando la A medida en la corrida."""
    if not info[n]['sg']:
        return 0.0
    import mu_convenciones as C
    sj, sq, pot = _forma(n)
    return C.coef_pasivo(None, sj, sq, pot)[1]*np.sqrt(info[n]['a0'])


def gamma(n):
    """Gamma = g M_gas/(|Omega_0'| <J>^(3/2)) de la nube n, con <J> el promedio de la acción sobre la masa."""
    if not info[n]['sg']:
        return 0.0
    import mu_convenciones as C
    sj, _, pot = _forma(n)
    return C.gamma_media(info[n]['a0'], None, sj, pot)


def resumen():
    with open(ruta('resumen.txt'), 'w') as fo:
        fo.write(f'tau_1 = {TAU1:.0f} (banda del isócrono desnudo [{OM_MIN}, {OM_MAX}])\n')
        for n in info:
            d = cargar(n); t = d['t']; hk = np.asarray(d['hk'])
            ln = f'{n:4} a0={info[n]["a0"]:<6g} Npc={info[n]["npc"]:<4}'
            if info[n]['sg']:
                A, wb, mu = escalas(n)
                ln += f' |dPhi|_1a vuelta={A:.2e} omega_b={wb:.2e} mu={mu:.2f}'
            fo.write(ln + '\n')
            for a, b in ((0, 1), (1, 3), (3, 10), (10, 20), (20, 31)):
                v = (t >= a*TAU1) & (t <= b*TAU1)
                fo.write(f'   [{a:>2},{b:>2}] tau1: ' + '  '.join(
                    f'|h{k}| {np.abs(hk[v, k]).mean():.3e}' for k in (1, 2, 3, 4)) + '\n')
            Jf = np.asarray(d['J'][-1]); J0 = np.asarray(d['J'][0]); w = np.asarray(d['w'])
            ok = np.isfinite(Jf)
            fo.write(f'   ligadas al final: {w[ok].sum()/w.sum():.4f} de la masa;'
                     f' <|J-J0|> = {np.average(np.abs(Jf-J0)[ok], weights=w[ok]):.3e}\n')
    print(open(ruta('resumen.txt')).read())


def transicion(solo=None):
    """Tabla de la transición: mu, |h1| tardío (potencial del instante y del isócrono desnudo) y
    fracción de la masa con J < 0.06 al final (el núcleo, con el mismo corte que la demo).
    Escribe exe/demo_eta/bulto/transicion.txt."""
    filas = []
    for n in info:
        if (solo and n not in solo) or not os.path.exists(ruta(n, 'bulto.npz')):
            continue
        d = cargar(n); t = d['t']; hk = np.asarray(d['hk']); hkd = np.asarray(d['hk_desnudo'])
        w = np.asarray(d['w']); Jf = np.asarray(d['J'][-1]); ok = np.isfinite(Jf)
        tau = banda(n)[3]
        v = (t >= 10*tau) & (t <= 20*tau); u = t >= 20*tau
        mu = mu_pasiva(n)
        nucleo = w[ok & (Jf < 0.06)].sum()/w.sum()
        filas.append((info[n]['a0'] if info[n]['sg'] else 0.0, n, mu, np.abs(hk[v, 1]).mean(), np.abs(hk[u, 1]).mean(),
                      np.abs(hkd[v, 1]).mean(), nucleo, info[n]['npc']))
    filas.sort()
    with open(ruta('transicion.txt'), 'w') as fo:
        fo.write('corrida   a0       Npc   mu     |h1| 10-20 tau1   |h1| desde 20 tau1   ídem desnudo 10-20   masa con J<0.06   tau1\n')
        for a0, n, mu, h1, h1b, h1d, nuc, npc in filas:
            fo.write(f'{n:8}  {a0:<7g}  {npc:<4}  {mu:5.2f}  {h1:14.3e}  {h1b:18.3e}  {h1d:18.3e}  {nuc:12.3f}   {banda(n)[3]:6.0f}\n')
    print(open(ruta('transicion.txt')).read())


# Familias de corridas para la Sección 7 de las notas (docs/articulo): nombre, corridas con la
# resolución por omisión y corridas de convergencia (N_Q = 100 o N_J = 800).
FAMILIAS = [
    (r'$\sigma_Q=\sigma_J=0.1$', ['B0', 'B1', 'B2', 'B015', 'B02', 'B025', 'B3', 'B04', 'B05', 'B07', 'B4', 'B5'],
     ['B2q', 'B2j', 'B011', 'B012', 'B013', 'B014', 'B015q', 'B016', 'B017', 'B018', 'B019', 'B02q', 'B021', 'B022', 'B023',
      'B024', 'B025h', 'B4q']),
    (r'$\sigma_J=0.05$', ['J05_0.005', 'J05_0.01', 'J05_0.02'], []),
    (r'$\sigma_J=0.2$', ['J20_0.02', 'J20_0.04', 'J20_0.08'], []),
    (r'$\sigma_Q=0.2$', ['Q2_0.01', 'Q2_0.02', 'Q2_0.04', 'Q2_0.08'], []),
    (r'$\sigma_Q=0.4$', ['Q4_0.01', 'Q4_0.02', 'Q4_0.04', 'Q4_0.08'], []),
    ('Kepler', ['K_0.01', 'K_0.02', 'K_0.04', 'K_0.08'], []),
]


def h1_ventana(n, a=10, b=20):
    """Media de |h_1| (mapa del potencial del instante) en a <= t/tau_1 <= b, con el tau_1 de la corrida."""
    d = cargar(n); t = d['t']; hk = np.asarray(d['hk'])
    tau = banda(n)[3]
    v = (t >= a*tau) & (t <= b*tau)
    return np.abs(hk[v, 1]).mean()


def campo_particulas(n):
    """Desviación del potencial que genera el gas respecto a su promedio en la segunda mitad,
    D(t) = ||Phi_gas(t) - <Phi_gas>|| / max|<Phi_gas>| en 3 <= r <= 15, con Phi_gas calculado desde
    las partículas (potencial exacto de cascarones, -sum_j m_j/max(r, r_j)). Sin autogravedad (B0)
    es el potencial que el gas generaría sin actuar sobre sí mismo. Coincide con el del código a
    1.5e-3 en las corridas con autogravedad. Se guarda en <n>/campo.npz."""
    sal = ruta(n, 'campo.npz')
    if not os.path.exists(sal):
        d = cargar(n); t = d['t']; w = np.asarray(d['w'], float); R = arreglo(n, 'R')     # R por instantánea
        r = np.linspace(RVENT[0], RVENT[1], 121)
        P = np.empty((len(t), len(r)))
        for m in range(len(t)):
            Rm = np.asarray(R[m], float)
            o = np.argsort(Rm); Rs, ws = Rm[o], w[o]
            mc = np.concatenate([[0], np.cumsum(ws)])                       # masa con r_j < r
            pc = np.concatenate([np.cumsum((ws/Rs)[::-1])[::-1], [0]])      # sum_{r_j >= r} m_j/r_j
            k = np.searchsorted(Rs, r)
            P[m] = -(mc[k]/r + pc[k])
        media = P[t >= t[-1]/2].mean(0)
        np.savez(sal, t=t, D=np.sqrt(np.mean((P - media)**2, axis=1))/np.abs(media).max())
    d = np.load(sal)
    return d['t'], d['D']


# Estado tardío junto a la órbita circular (Sección 6 de las notas). Franjas de J/sigma_J del perfil.
XPERFIL = (0, 0.0125, 0.025, 0.05, 0.1, 0.2, 0.4, 0.7, 1.0, 1.5, 2.0, 3.0)
VENTANAS = ((1, 2), (2, 4), (4, 7), (7, 10), (10, 15), (15, 20), (20, 1e9))
# Anchura de las franjas de J de la masa en exceso, en unidades de sigma_J: la separación 6/400 de las filas de la retícula
# más gruesa (N_J = 400). Las franjas empiezan en J = 0, así que cada una contiene filas enteras de todas las retículas
# (N_J = 400, 800 y 3200) y sin autogravedad la masa en exceso es exactamente cero. Es una resolución, no una escala: con
# el doble de anchura m_ex cambia a lo más 2 % desde M_gas/M = 0.016 (2026-11-29).
FRANJA = 0.015


def exceso(n):
    """Masa del gas por encima de la mayor densidad de un gas mezclado a acción fija, sin escala libre (2026-11-29; sustituye
    a la elipse de acción J_* = 0.05 sigma_J de nucleo). Con las acciones del potencial del instante se toma la masa en
    franjas de J de anchura FRANJA sigma_J, se promedia en t >= 20 tau_1 con una instantánea de cada cinco (las mismas que
    rho_c y m_c) y se suma el exceso de cada franja sobre la masa que tendría con la densidad Fbar_max, en el intervalo
    conexo de franjas con exceso que contiene la de mayor exceso (las franjas sueltas con exceso son ruido de la retícula;
    aportan a lo más 0.0012 y, si se incluyen, meten gas mezclado en la oscilación del núcleo). Se guarda en
    <n>/exceso.npz:
      x       bordes inferiores de las franjas, en unidades de sigma_J (la última recoge J > 6 sigma_J);
      perfil  masa de cada franja, fracción del total, media tardía;
      mex     masa en exceso en ese intervalo, fracción del total; mex_total, sumando todas las franjas con exceso;
      sel     franjas del intervalo (la región del núcleo en J);
      rc, dr  radio medio y ancho rms, en cada instante, de las partículas cuya acción está en esas franjas en la última
              instantánea: la oscilación del núcleo (vacíos si no hay exceso); rc20 y rc10, lo mismo con las partículas
              que están en esas franjas en t = 20 y 10 tau_1, para comprobar la selección;
      msel    masa de las partículas de rc, fracción del total."""
    sal = ruta(n, 'exceso.npz')
    if os.path.exists(sal):
        return np.load(sal)
    d = np.load(ruta(n, 'bulto.npz'))
    t, w = d['t'], d['w'].astype(float)
    J, R = arreglo(n, 'J'), arreglo(n, 'R')              # del disco, por instantánea
    W = w.sum()
    sj, tau = parametro(n, 'sr', 0.1), banda(n)[3]
    n0max = np.exp(-1.0)/(sj*np.sqrt(np.pi)/4)            # máximo de la masa por unidad de J del dato inicial
    tarde = np.where(t >= 20*tau)[0][::5]
    x = np.append(np.arange(401)*FRANJA, np.inf)
    H = np.mean([np.histogram(J[m].astype(float)/sj, bins=x, weights=w)[0] for m in tarde], axis=0)/W
    exc = H[:-1] - n0max*FRANJA*sj
    sel = np.zeros(len(exc), bool)
    if (exc > 0).any():
        a = b = int(np.argmax(exc))
        while a > 0 and exc[a - 1] > 0:
            a -= 1
        while b < len(exc) - 1 and exc[b + 1] > 0:
            b += 1
        sel[a:b + 1] = True

    def seguir(m):
        """Radio medio y ancho rms en cada instante de las partículas que están en la región del núcleo en la instantánea m."""
        k = np.searchsorted(x, J[m].astype(float)/sj, side='right') - 1
        part = (k < len(sel)) & sel[np.minimum(k, len(sel) - 1)]
        ms = w[part]
        if ms.sum() == 0:
            return np.zeros(0), np.zeros(0), 0.0
        rc = (R[:, part].astype(float) @ ms)/ms.sum()
        dr = np.sqrt((((R[:, part].astype(float) - rc[:, None])**2) @ ms)/ms.sum())
        return rc, dr, ms.sum()/W

    rc, dr, msel = seguir(len(t) - 1)
    rc20 = seguir(int(np.argmin(np.abs(t - 20*tau))))[0]
    rc10 = seguir(int(np.argmin(np.abs(t - 10*tau))))[0]
    np.savez(sal, t=t, x=x[:-2], perfil=H, mex=float(exc[sel].sum()), mex_total=float(exc[exc > 0].sum()), sel=sel,
             rc=rc, dr=dr, msel=msel, rc20=rc20, rc10=rc10)
    return np.load(sal)


def oscilacion_nucleo(rc, t, tau):
    """Envolvente a_c de la oscilación radial del radio medio rc del núcleo (desviación de su media en una ventana de +-45),
    su primer mínimo local en 2-30 tau_1 (el menor valor en +-2 tau_1; sin mínimo local, el menor valor hasta 30 tau_1) y
    cuándo, y su rango en t >= 25 tau_1."""
    k = int(round(45/(t[1] - t[0])))
    media = np.array([rc[max(0, i - k):i + k + 1].mean() for i in range(len(t))])
    env = envolvente(np.abs(rc - media), t)
    i = None
    for a in np.arange(2, 30, 0.5):
        z = (t >= a*tau) & (t < (a + 2)*tau)
        k = int(np.argmin(np.where(z, env, np.inf)))
        if env[k] <= env[(t >= t[k] - 2*tau) & (t <= t[k] + 2*tau)].min():
            i = k
            break
    if i is None:
        i = int(np.argmin(np.where((t >= 2*tau) & (t <= 30*tau), env, np.inf)))
    return dict(env=env, media=media, acmin=env[i], tmin=t[i]/tau, ac_lo=env[t >= 25*tau].min(),
                ac_hi=env[t >= 25*tau].max())


def nucleo(n):
    """Estado tardío de la corrida n junto a la órbita circular, con las acciones del potencial del
    instante. Se guarda en <n>/nucleo.npz:
      perfil   densidad promediada en ángulo, dm/(2 pi dJ), en las franjas XPERFIL sigma_J, media en
               t >= 20 tau_1, en unidades del máximo Fbar_max de la densidad promediada en ángulo del
               dato inicial (el mayor valor que puede alcanzar un gas que se mezcla sin cambiar de
               acción); un trozo de la nube sin mezclar puede llegar a f_max/Fbar_max = 1/(e^-z I_0(z));
      rho_c    lo mismo en J < 0.025 sigma_J, en cada instante;
      m02      masa con J < 0.2 sigma_J en cada instante (fracción del total);
      mnuc     masa dentro de una elipse del espacio de fases (r, p_r) de área 2 pi 0.05 sigma_J
               centrada en el máximo de densidad, media en t >= 20 tau_1; rho_p es la densidad media
               en esa elipse en unidades de Fbar_max (un gas mezclado da ~1, con ruido 0.8-1.2);
      rc, dr   radio medio y ancho rms, en cada instante, de las partículas que están en esa elipse
               en la última instantánea: la oscilación del núcleo."""
    sal = ruta(n, 'nucleo.npz')
    if os.path.exists(sal):
        return np.load(sal)
    d = np.load(ruta(n, 'bulto.npz'))
    t, w = d['t'], d['w'].astype(float)
    J, R, P = arreglo(n, 'J'), arreglo(n, 'R'), arreglo(n, 'P')     # del disco, por instantánea
    W = w.sum()
    sj, tau = parametro(n, 'sr', 0.1), banda(n)[3]
    n0max = np.exp(-1.0)/(sj*np.sqrt(np.pi)/4)            # máximo de la masa por unidad de J del dato inicial
    tarde = np.where(t >= 20*tau)[0]
    x = np.array(XPERFIL)*sj
    H = np.mean([np.histogram(J[m], bins=x, weights=w)[0] for m in tarde[::5]], axis=0)/W
    jc = 0.025*sj
    rho_c = np.array([w[J[m] < jc].sum() for m in range(len(t))])/W/jc/n0max
    m02 = np.array([w[J[m] < 0.2*sj].sum() for m in range(len(t))])/W
    # Elipse de acción 0.05 sigma_J alrededor del máximo de densidad en (r, p_r); kappa es la
    # frecuencia de la órbita circular del potencial externo.
    kappa = (0.5*(2.0 + np.sqrt(8.0)) if FONDO.get(n, 'isocrono') == 'isocrono' else 2.0)**-3
    ar, ap = np.sqrt(2*0.05*sj/kappa), np.sqrt(2*0.05*sj*kappa)
    br, bp = np.arange(2.0, 20.0 + ar, 0.5*ar), np.arange(-0.5, 0.5 + ap, 0.5*ap)

    def elipse(m):
        r, p = R[m].astype(float), P[m].astype(float)
        h = np.histogram2d(r, p, bins=(br, bp), weights=w)[0]
        k = h.copy()
        k[1:] += h[:-1]; k[:-1] += h[1:]                   # suma con las celdas vecinas en r
        k2 = k.copy()
        k2[:, 1:] += k[:, :-1]; k2[:, :-1] += k[:, 1:]     # y en p
        i, j = np.unravel_index(np.argmax(k2), k2.shape)
        r0, p0 = 0.5*(br[i] + br[i + 1]), 0.5*(bp[j] + bp[j + 1])
        for _ in range(8):
            sel = ((r - r0)/ar)**2 + ((p - p0)/ap)**2 < 1
            if w[sel].sum() == 0:
                break
            r0, p0 = np.average(r[sel], weights=w[sel]), np.average(p[sel], weights=w[sel])
        return ((r - r0)/ar)**2 + ((p - p0)/ap)**2 < 1, (r0, p0)

    mnuc = np.mean([w[elipse(m)[0]].sum() for m in tarde[::5]])/W
    sel, centro = elipse(len(t) - 1)
    ms = w[sel]
    rc = (R[:, sel].astype(float) @ ms)/ms.sum()
    dr = np.sqrt((((R[:, sel].astype(float) - rc[:, None])**2) @ ms)/ms.sum())
    np.savez(sal, t=t, x=np.array(XPERFIL), perfil=H/np.diff(x)/n0max, rho_c=rho_c, m02=m02, mnuc=mnuc, rc=rc, dr=dr,
             msel=ms.sum()/W, centro=np.array(centro), rho_p=mnuc/(0.05*sj*n0max))
    return np.load(sal)


def amplitudes(n):
    """Semiamplitud de la oscilación radial del núcleo en las ventanas VENTANAS (en tau_1)."""
    d = nucleo(n); t, rc = d['t'], d['rc']; tau = banda(n)[3]
    return [0.5*np.ptp(rc[(t >= a*tau) & (t <= b*tau)]) for a, b in VENTANAS]


def amortiguamiento(n, a=2.0, b=14.0):
    """Tiempo de caída a 1/e (en tau_1) de la oscilación radial del núcleo, de un ajuste exponencial
    de su envolvente en a <= t/tau_1 <= b, y el cociente entre la envolvente en b y en a."""
    d = nucleo(n); t = d['t']; tau = banda(n)[3]
    k = int(round(45/(t[1] - t[0])))
    media = np.array([d['rc'][max(0, i - k):i + k + 1].mean() for i in range(len(t))])
    env = envolvente(np.abs(d['rc'] - media), t)
    v = (t >= a*tau) & (t <= b*tau)
    p = np.polyfit(t[v]/tau, np.log(env[v]), 1)
    return -1/p[0], env[np.argmin(np.abs(t - b*tau))]/env[np.argmin(np.abs(t - a*tau))]


def estado(solo=None):
    """Tabla del estado tardío de todas las corridas: exe/demo_eta/bulto/estado.txt."""
    from scipy.special import ive
    filas = []
    for n in info:
        if (solo and n not in solo) or not os.path.exists(ruta(n, 'bulto.npz')):
            continue
        d = nucleo(n); t = d['t']; tau = banda(n)[3]
        u = t >= 20*tau
        mu = mu_pasiva(n)
        filas.append((FONDO.get(n, 'isocrono'), parametro(n, 'sp', 0.1), parametro(n, 'sr', 0.1), mu, n, info[n]['npc'],
                      h1_ventana(n), d['rho_c'][u].mean(), d['m02'][u].mean(), float(d['mnuc']), float(d['rho_p']), amplitudes(n),
                      d['dr'][u].mean(), 1/ive(0, 0.5/parametro(n, 'sp', 0.1)**2)))
    with open(ruta('estado.txt'), 'w') as fo:
        fo.write('Estado tardío (t >= 20 tau_1) de cada corrida. rho_c: densidad promediada en ángulo en J < 0.025 sigma_J,\n'
                 'en unidades de Fbar_max (un gas mezclado sin cambio de acción no pasa de 1; f_max/Fbar_max en la última\n'
                 'columna). m02: masa con J < 0.2 sigma_J. mnuc: masa en la elipse de acción 0.05 sigma_J alrededor del\n'
                 'máximo de densidad, y rho_p la densidad media en ella en unidades de Fbar_max. amp: semiamplitud de la oscilación radial del núcleo en las ventanas\n'
                 + ', '.join(f'[{a}, {b if b < 1e8 else "fin"}]' for a, b in VENTANAS) + ' tau_1. dr: ancho rms del núcleo.\n')
        fo.write(f'{"corrida":10} {"mu":>5} {"N_Q":>4} {"|h1|":>9} {"rho_c":>6} {"m02":>6} {"mnuc":>6} {"rho_p":>6}  '
                 + ' '.join(f'{"amp":>5}' for _ in VENTANAS) + f' {"dr":>5} {"fmax/Fb":>7}\n')
        for fondo, sq, sj, mu, n, npc, h1, rc, m02, mn, rp, amp, dr, cont in sorted(filas):
            fo.write(f'{n:10} {mu:5.2f} {npc:4d} {h1:9.2e} {rc:6.2f} {m02:6.3f} {mn:6.3f} {rp:6.2f}  '
                     + ' '.join(f'{x:5.2f}' for x in amp) + f' {dr:5.2f} {cont:7.1f}\n')
        fo.write('\nOscilación del núcleo en las corridas que se relajan con núcleo: tiempo de caída a 1/e de su envolvente\n'
                 '(ajuste en 2 <= t/tau_1 <= 14) y cociente entre la envolvente en 14 y en 2 tau_1.\n')
        for n in ('B02', 'B02q', 'Q2_0.02', 'J20_0.04', 'B025', 'B3', 'B04'):
            if os.path.exists(ruta(n, 'bulto.npz')) and (not solo or n in solo):
                te, q = amortiguamiento(n)
                fo.write(f'{n:10} mu = {mu_pasiva(n):4.2f}   tiempo = {te:6.2f} tau_1   cociente = {q:.3f}\n')
    print(open(ruta('estado.txt')).read())


def fig_fase(imagen=None, destino=None, tam=0.1, tam_zoom=0.3, dpi=300):
    """Fig. 2 del artículo (docs/articulo/figuras/bulto_fase.pdf): espacio de fases (r, p_r) de tres nubes de la familia
    de referencia: se mezcla (B2q), deja un núcleo en reposo (B02q) y deja un núcleo que oscila (B4q). Desde el
    2026-12-08, con las corridas de IMAGEN (el mismo dato en la retícula 3200 x 200, 124 384 partículas, en lugar de
    400 x 100); desde el 2026-12-18, con las de FIGURAS (10^6 partículas), o las de `imagen` si se da. La última columna
    amplía el entorno del núcleo en la última instantánea (centro de masa de las partículas de la región con exceso de
    exceso), o el de la órbita circular si no hay núcleo. Sin la elipse desde el 2026-11-29. `destino`: la carpeta de
    salida (por omisión, la de las figuras del artículo). `tam`, `tam_zoom`: área de los puntos (pt^2) en las cuatro
    primeras columnas y en la ampliación; desde el 2026-12-19, 0.1 a 300 dpi como las Figs. 1 y 7 (antes 0.3 y 1.5 a
    220 dpi, con 124 384 partículas)."""
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    imagen = imagen or FIGURAS
    destino = destino or os.path.join(RAIZ, 'docs', 'articulo', 'figuras')
    plt.rcParams.update({'font.size': 9})
    R0, kap = 5.742, (0.5*(2.0 + np.sqrt(8.0)))**-3        # órbita circular y su frecuencia (L = 2)
    fig = plt.figure(figsize=(7.2, 4.9), layout='constrained')
    gs = fig.add_gridspec(3, 5)
    for i, n in enumerate(('B2q', 'B02q', 'B4q')):
        d = fotos(imagen[n]); t = d['t']; c = colores(d['w']); orden = np.argsort(c)
        print(f'{n}: {imagen[n]}, {len(c)} partículas, Gamma = {gamma(n):.2f}')
        R, P = d['R'], d['P']
        gam = gamma(n)
        for k, x in enumerate((0, 0.5*TAU1, 3*TAU1, t[-1])):
            a = fig.add_subplot(gs[i, k])
            m = int(np.argmin(np.abs(t - x)))
            sc = a.scatter(R[m][orden], P[m][orden], c=c[orden], s=tam, cmap='magma_r', vmin=-4, vmax=0, lw=0,
                           rasterized=True)
            a.set_xlim(2, 16); a.set_ylim(-0.3, 0.3)
            if i == 0:
                a.set_title(f'$t/\\tau_1={t[m]/TAU1:.1f}$', fontsize=8)
            if i == 2:
                a.set_xlabel('$r$')
            else:
                a.set_xticklabels([])
            if k:
                a.set_yticklabels([])
            else:
                a.set_ylabel('$p_r$')
                a.text(0.97, 0.95, f'$\\Gamma={gam:.2f}$', transform=a.transAxes, fontsize=7, va='top', ha='right')
            a.plot(R0, 0, '+', color='#0072B2', ms=5, mew=0.8)     # la órbita circular
        ex = exceso(imagen[n])
        if ex['mex'] > 0.01:                               # hay núcleo: se amplía su entorno
            sj = parametro(n, 'sr', 0.1)
            k = np.searchsorted(np.append(ex['x'], 6.0), d['J'][-1].astype(float)/sj, side='right') - 1
            part = (k < len(ex['sel'])) & ex['sel'][np.minimum(k, len(ex['sel']) - 1)]
            ww = d['w'][part].astype(float)
            r0, p0 = np.average(R[-1][part], weights=ww), np.average(P[-1][part], weights=ww)
            print(f'  núcleo: m_ex = {float(ex["mex"]):.3f}, centro final (r, p_r) = ({r0:.2f}, {p0:.3f})')
        else:                                              # no lo hay: el entorno de la órbita circular
            r0, p0 = float(R[-1][np.argmin(d['J'][-1])]), 0.0
        a = fig.add_subplot(gs[i, 4])
        a.scatter(R[-1][orden], P[-1][orden], c=c[orden], s=tam_zoom, cmap='magma_r', vmin=-4, vmax=0, lw=0,
                  rasterized=True)
        a.plot(R0, 0, '+', color='#0072B2', ms=6, mew=0.9)
        a.set_xlim(r0 - 1.2, r0 + 1.2); a.set_ylim(p0 - 0.08, p0 + 0.08)
        a.tick_params(labelsize=6); a.yaxis.tick_right()
        if i == 0:
            a.set_title(f'$t/\\tau_1={t[-1]/TAU1:.1f}$, zoom', fontsize=8)
        if i == 2:
            a.set_xlabel('$r$')
    fig.colorbar(sc, ax=fig.axes, label='$\\log_{10}$ of the relative mass', shrink=0.7, pad=0.06)
    fig.savefig(os.path.join(destino, 'bulto_fase.pdf'), dpi=dpi); plt.close(fig)


def fig_transicion():
    """Fig. 8 del artículo (docs/articulo/figuras/bulto_transicion.pdf): cambio con la masa, todas las familias:
    |h_1| medio en 10 <= t/tau_1 <= 20 y masa en exceso m_ex (desde el 2026-11-29; antes m_c), frente a Gamma en
    escala logarítmica (m_ex en escala lineal: vale cero sin núcleo). Hasta el 2026-12-06 había un panel central con
    F_c, que repetía el inicio de m_ex y confundía a Gamma grande. Hasta el 2026-12-15 el panel (a) tenía, a alturas
    arbitrarias, segmentos con los intervalos de CRUCE_FAMILIAS; se quitaron porque parecían valores de |h_1| y
    mezclaban resoluciones distintas (la comparación está en el texto de V.E). La corrida sin autogravedad
    (Gamma = 0) no cabe en el eje. Devuelve las filas (corrida, Gamma, |h_1|) de articulo.txt."""
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    destino = os.path.join(RAIZ, 'docs', 'articulo', 'figuras')
    plt.rcParams.update({'font.size': 9})
    estilos = [('o', 'k'), ('v', '#0072B2'), ('^', '#009E73'), ('s', '#E69F00'), ('D', '#CC79A7'), ('*', '#D55E00')]
    fig, ax = plt.subplots(1, 2, figsize=(6.0, 3.0), layout='constrained')
    filas = []
    for (nombre, base, conv), (mk, col) in zip(FAMILIAS, estilos):
        bs = [n for n in base if info[n]['sg']]
        x = [gamma(n) for n in bs]
        xc = [gamma(n) for n in conv]
        for a, fun in zip(ax, (h1_ventana, lambda n: float(exceso(n)['mex']))):
            a.plot(x, [fun(n) for n in bs], mk, color=col, ms=5 if mk == '*' else 3.5, label=nombre, ls='-', lw=0.5)
            if conv:
                a.plot(xc, [fun(n) for n in conv], mk, color=col, mfc='none', ms=4.5, mew=0.6, ls='none',
                       label='finer lattices')
        filas += [(n, m, h1_ventana(n)) for n, m in zip(base + conv, [gamma(n) for n in base] + xc)]
    ax[0].set_ylabel('$|h_1|/h_0$ for $10\\leq t/\\tau_1\\leq 20$'); ax[0].set_ylim(5e-5, 2)
    ax[1].set_ylabel('$m_{ex}$ for $t\\geq 20\\tau_1$'); ax[1].set_ylim(-0.02, 0.7)
    ax[0].set_yscale('log')
    for a, l in zip(ax, 'ab'):
        a.set_xscale('log')
        a.set_xlabel('$\\Gamma$'); a.set_xlim(0.008, 5); a.grid(alpha=0.3); a.tick_params(labelsize=7)
        a.set_title(f'({l})', loc='left', fontsize=9)
    ax[0].legend(fontsize=5.6, loc='upper left', frameon=False)
    fig.savefig(os.path.join(destino, 'bulto_transicion.pdf')); plt.close(fig)
    return filas


def serie(n, millon=True):
    """(t, |h_1|/h_0, t de D, D) de la nube n de la Fig. 3: de su corrida con 10^6 partículas (SERIES: armonicos.npz y
    campo.npz) o, con millon=False, de la de esta carpeta (bulto.npz y campo_particulas)."""
    if millon and n in SERIES:
        a = np.load(ruta(SERIES[n], 'armonicos.npz')); c = np.load(ruta(SERIES[n], 'campo.npz'))
        return a['t'], np.abs(a['hk'][:, 1]/a['hk'][:, 0].real), c['t'], c['D']
    d = cargar(n); tc, Dc = campo_particulas(n)
    return d['t'], np.abs(np.asarray(d['hk'])[:, 1]), tc, Dc


def fig_series(destino=None, millon=True):
    """Fig. 3 del artículo (docs/articulo/figuras/bulto_series.pdf): envolvente de |h_1| y de la fluctuación D del
    potencial del gas para cinco masas de la familia de referencia y sin autogravedad. Desde el 2026-12-19 con las corridas
    de 10^6 partículas (SERIES); con millon=False, con las de antes (la mejor retícula de cada masa)."""
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    destino = destino or os.path.join(RAIZ, 'docs', 'articulo', 'figuras')
    plt.rcParams.update({'font.size': 9})
    sel = ['B1', 'B2q', 'B02q', 'B025h', 'B4q']
    gams = {n: gamma(n) for n in sel}
    cmap = plt.get_cmap('viridis')
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.4), layout='constrained')
    t, h1, tc, Dc = serie('B0', millon)
    ax[0].semilogy(t/TAU1, envolvente(h1, t), 'k--', lw=1.0, label='no self-gravity')
    ax[1].semilogy(tc/TAU1, envolvente(Dc, tc), 'k--', lw=1.0)
    tonos = dict(zip(sel, cmap(np.linspace(0.08, 0.86, len(sel)))))
    for n in sel:
        col = tonos[n]
        t, h1, tc, Dc = serie(n, millon)
        ax[0].semilogy(t/TAU1, envolvente(h1, t), color=col, lw=1.0, label=f'$\\Gamma={gams[n]:.2f}$')
        ax[1].semilogy(tc/TAU1, envolvente(Dc, tc), color=col, lw=1.0)
    ax[0].set_ylabel('$|h_1|/h_0$'); ax[0].set_ylim(1e-5, 2)
    ax[1].set_ylabel('$\\|\\Phi_{gas}-\\langle\\Phi_{gas}\\rangle\\|/\\max|\\langle\\Phi_{gas}\\rangle|$')
    ax[1].set_ylim(1e-5, 0.3)
    for a in ax:
        a.set_xlabel('$t/\\tau_1$'); a.set_xlim(0, TFIN/TAU1); a.grid(alpha=0.3)
    ley = fig.legend(*ax[0].get_legend_handles_labels(), loc='outside upper center', ncol=6, fontsize=7, frameon=False,
                     handlelength=1.6, columnspacing=1.0)
    for l in ley.get_lines():
        l.set_linewidth(2.0)
    for a, l in zip(ax, 'ab'):
        a.text(0.97, 0.95, f'({l})', transform=a.transAxes, ha='right', va='top')
    fig.savefig(os.path.join(destino, 'bulto_series.pdf')); plt.close(fig)


def articulo():
    """Figuras de la Sección 6 de las notas, en docs/articulo/figuras/: bulto_fase.pdf (fig_fase), bulto_series.pdf
    (|h_1| y fluctuación del potencial de la familia de referencia), bulto_estado.pdf (fig_estado) y bulto_transicion.pdf
    (|h_1| tardío y densidad máxima frente a mu, todas las familias)."""
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    destino = os.path.join(RAIZ, 'docs', 'articulo', 'figuras')
    plt.rcParams.update({'font.size': 9})
    # 1. Espacio de fases (r, p_r) de tres nubes.
    fig_fase()
    # 2. |h_1| y fluctuación del potencial propio, cinco masas de la familia de referencia (fig_series).
    fig_series()
    # 3. Estado tardío: perfil de densidad promediada en ángulo junto a la órbita circular.
    fig_estado()
    # 4. Cambio con la masa, todas las familias (Fig. 8).
    filas = fig_transicion()
    with open(ruta('articulo.txt'), 'w') as fo:
        fo.write('corrida      Gamma  |h1| en 10-20 tau_1\n')
        for n, x, y in sorted(filas, key=lambda r: (r[1], r[0])):
            fo.write(f'{n:10} {x:5.2f}  {y:.3e}\n')
        fo.write('\nRelajación del potencial que genera el gas (campo_particulas): primera vez que la envolvente\n'
                 '(ventana de +-50) de D baja de 1e-2, 1e-3 y 3e-4, en unidades de tau_1, y media de D en 10-20 tau_1.\n')
        for n in ['B0', 'B1', 'B2', 'B2q', 'B015', 'B02', 'B02q', 'B025', 'B3', 'B04', 'B05', 'B07', 'B4', 'B4q', 'B5']:
            tc, Dc = campo_particulas(n)
            k = int(round(50/(tc[1] - tc[0])))
            env = np.array([Dc[max(0, i - k):i + k + 1].max() for i in range(len(Dc))])
            cruces = [f'{tc[np.argmax(env < x)]/TAU1:6.2f}' if (env < x).any() else f'{"--":>6}' for x in (1e-2, 1e-3, 3e-4)]
            v = (tc >= 10*TAU1) & (tc <= 20*TAU1)
            fo.write(f'{n:6} Gamma = {gamma(n):4.2f}  ' + ' '.join(cruces) + f'   D en 10-20 tau_1: {Dc[v].mean():.2e}\n')
    print('figuras en', destino)


def densidad_central(n):
    """Densidad promediada en ángulo en J < 0.025 sigma_J, en unidades de Fhat_max, media en t >= 20 tau_1 con una
    instantánea de cada cinco (las mismas que m_c)."""
    d = nucleo(n)
    return d['rho_c'][np.where(d['t'] >= 20*banda(n)[3])[0][::5]].mean()


def medidas_articulo(n):
    """Las medidas de la corrida n que usan el texto y las tablas de la Sección 6 del artículo: mu, |h_1| en
    10-20 tau_1, masa con J < 0.2 s_J y m_c (t >= 20 tau_1), m_c/m_mix, semiamplitud del radio del núcleo en
    [1, 2] y desde 20 tau_1 (amplitudes), D en 10-20 tau_1, y de la envolvente a_c de la oscilación del núcleo
    su primer mínimo local en 2-30 tau_1 (el menor valor en +-2 tau_1; y cuándo) y su rango en t >= 25 tau_1. Con
    mu >= 0.47 la envolvente tiene un segundo mínimo de valor parecido, así que el mínimo global salta de uno a
    otro entre retículas; el primero no."""
    d = nucleo(n); t = d['t']; tau = banda(n)[3]
    ex = exceso(n)
    tc, Dc = campo_particulas(n)
    amp = amplitudes(n)
    M = dict(mu=mu_pasiva(n), gamma=gamma(n), h1=h1_ventana(n), m02=d['m02'][t >= 20*tau].mean(),
             rho_c=densidad_central(n), mc=float(d['mnuc']), rho_p=float(d['rho_p']), mex=float(ex['mex']), a12=amp[0],
             a20=amp[-1], D=Dc[(tc >= 10*tau) & (tc <= 20*tau)].mean(), t=t/tau)
    # Oscilación del núcleo: las partículas que al final están en las franjas con exceso (exceso). Sin exceso no hay núcleo
    # que seguir. Hasta el 2026-11-29 se usaban las de la elipse de nucleo.
    if len(ex['rc']) == 0:
        return dict(M, acmin=np.nan, tmin=np.nan, ac_lo=np.nan, ac_hi=np.nan, env=None, rc=None)
    o = oscilacion_nucleo(ex['rc'], t, tau)
    return dict(M, acmin=o['acmin'], tmin=o['tmin'], ac_lo=o['ac_lo'], ac_hi=o['ac_hi'], env=o['env'],
                rc=ex['rc'] - o['media'])


def _sci(x):
    if x >= 0.0995:
        return f'${x:.2f}$'
    e = int(np.floor(np.log10(x))); a = x/10.0**e
    if round(a, 1) >= 10:
        a, e = a/10, e + 1
    return rf'${a:.1f}\times 10^{{{e}}}$'


def _macro(nombre, archivo, filas):
    """Las filas de una tabla como la macro \\<nombre> en docs/articulo/<archivo>: main.tex la carga en el
    preámbulo (un \\input dentro de tabular deja una fila vacía)."""
    cuerpo = '%\n'.join(filas)
    open(os.path.join(RAIZ, 'docs', 'articulo', archivo), 'w').write(
        '% Escrito por reproducir/scripts/bulto.py tablas; no editar a mano.\n\\newcommand{\\' + nombre + '}{%\n' + cuerpo + '%\n}\n')


# Filas de las tablas de la Sección 6: estado tardío de la familia de referencia (la mejor retícula de cada
# masa), la serie fina entre mu = 0.43 y 0.48, y la ubicación del cambio en cada familia.
ESTADO = [('B0', 0), ('B1', 0.001), ('B2q', 0.01), ('B015', 0.015), ('B02q', 0.02), ('B025h', 0.025), ('B3', 0.03),
          ('B04', 0.04), ('B05', 0.05), ('B07', 0.07), ('B4q', 0.1), ('B5', 0.3)]
CRUCE = [('B02q', 0.02), ('B021', 0.021), ('B022', 0.022), ('B023', 0.023), ('B024', 0.024), ('B025h', 0.025)]
# Filas que se publican. Desde el 2026-11-29 la masa del núcleo es la masa en exceso m_ex (exceso), que vale cero sin
# núcleo; a_c sigue a las partículas de la región con exceso y la tabla deja el guion donde no la hay.
FILAS_ESTADO = [('B0', 0), ('B1', 0.001), ('B2q', 0.01), ('B015q', 0.015), ('B02q', 0.02), ('B025h', 0.025), ('B3', 0.03),
                ('B05', 0.05), ('B4q', 0.1), ('B5', 0.3)]
FILAS_CRUCE = [('B2q', 0.01), ('B012', 0.012), ('B014', 0.014), ('B015q', 0.015), ('B016', 0.016), ('B018', 0.018),
               ('B02q', 0.02), ('B022', 0.022), ('B024', 0.024), ('B025h', 0.025)]
CRUCE_FAMILIAS = [('isochrone', r'$\sigma_Q = \sigma_J = 0.1$', 'B02q', 'B025h'),
                  ('', r'$\sigma_J = 0.05$', 'J05_0.005', 'J05_0.01'), ('', r'$\sigma_J = 0.2$', 'J20_0.04', 'J20_0.08'),
                  ('', r'$\sigma_Q = 0.2$', 'Q2_0.02', 'Q2_0.04'), ('', r'$\sigma_Q = 0.4$', 'Q4_0.04', 'Q4_0.08'),
                  ('Kepler', r'$\sigma_Q = \sigma_J = 0.1$', 'K_0.02', 'K_0.04')]


def fig_oscilacion():
    """Figura de la Sección V.D (docs/articulo/figuras/bulto_oscilacion.pdf), desde el 2026-12-06: amplitud a_c(t) de la
    oscilación radial del núcleo (oscilacion_nucleo, con las partículas que al final están en el intervalo [J1, J2] de
    m_ex) para las masas con núcleo de la Tabla II; el punto marca el primer mínimo. Sustituye las dos columnas de a_c que
    tenía esa tabla."""
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    destino = os.path.join(RAIZ, 'docs', 'articulo', 'figuras')
    plt.rcParams.update({'font.size': 9})
    sel = [(n, m) for n, m in FILAS_CRUCE if m in (0.015, 0.018, 0.02, 0.022, 0.025)]   # 0.016 y 0.024 se confunden con sus vecinas
    tonos = plt.get_cmap('viridis')(np.linspace(0.0, 0.85, len(sel)))
    fig, a = plt.subplots(figsize=(4.8, 3.2), layout='constrained')
    for (n, m), c in zip(sel, tonos):
        e = exceso(n); tau = banda(n)[3]
        o = oscilacion_nucleo(e['rc'], e['t'], tau)
        x = e['t']/tau
        z = x >= 1
        a.semilogy(x[z], o['env'][z], color=c, lw=1.1, label=f'${m:g}$')
        if o['tmin'] < 29.9:
            a.plot(o['tmin'], o['acmin'], 'o', color=c, ms=4, mec='k', mew=0.5)
        print(f'{n:6} M = {m:g}  primer mínimo {o["tmin"]:.1f} tau_1 (a_c = {o["acmin"]:.4f}),  t >= 25 tau_1: '
              f'{o["ac_lo"]:.3f}-{o["ac_hi"]:.3f}')
    a.set_xlim(0, 30); a.set_ylim(3e-3, 1)
    a.set_xlabel('$t/\\tau_1$'); a.set_ylabel('$a_c$'); a.grid(alpha=0.3); a.tick_params(labelsize=7.5)
    a.legend(title='$M_{gas}/M$', fontsize=7, title_fontsize=7.5, frameon=False, loc='lower left')
    fig.savefig(os.path.join(destino, 'bulto_oscilacion.pdf')); plt.close(fig)


def fig_estado():
    """Fig. 4 del artículo (docs/articulo/figuras/bulto_estado.pdf): promedio en ángulo de la FD a tiempos largos,
    Fhat(J)/Fhat_max, media en t >= 20 tau_1 (nucleo, franjas XPERFIL), de cinco masas de la familia de referencia y de la
    corrida sin autogravedad, en escala log-log. El 2026-12-08 se probaron J lineal y los dos ejes lineales; Erik prefirió
    volver a log-log."""
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from scipy.special import ive
    destino = os.path.join(RAIZ, 'docs', 'articulo', 'figuras')
    plt.rcParams.update({'font.size': 9})
    cmap = plt.get_cmap('viridis')
    fig, a = plt.subplots(figsize=(4.8, 3.3), layout='constrained')
    xs = np.geomspace(1e-2, 3, 200)
    a.loglog(xs, xs**2*np.exp(1 - xs**2), color='0.6', lw=2.5, label='initial')
    perfiles = ('B2q', 'B015q', 'B02q', 'B3', 'B05')
    tonos = dict(zip(perfiles, cmap(np.linspace(0.08, 0.86, len(perfiles)))))
    for n in ('B0',) + perfiles:
        d = nucleo(n); gam = gamma(n)
        xc = 0.5*(d['x'][1:] + d['x'][:-1])
        a.loglog(xc, d['perfil'], marker='o', ms=2.5, lw=1.0, color='k' if n == 'B0' else tonos[n],
                 ls='--' if n == 'B0' else '-', label='no self-gravity' if n == 'B0' else f'$\\Gamma={gam:.2f}$')
    a.axhline(1, color='k', lw=0.6, ls=':'); a.axhline(1/ive(0, 50.0), color='k', lw=0.6, ls=':')
    a.text(2.8, 1.15, '$\\hat{F}_{max}$', fontsize=7, ha='right'); a.text(2.8, 20.5, '$F_{max}$', fontsize=7, ha='right')
    a.set_xlim(5e-3, 3); a.set_ylim(1e-3, 40); a.grid(alpha=0.3)
    a.set_xlabel('$J/\\sigma_J$'); a.set_ylabel('$\\hat{F}/\\hat{F}_{max}$')
    a.legend(fontsize=6.5, frameon=False, loc='lower right')
    fig.savefig(os.path.join(destino, 'bulto_estado.pdf')); plt.close(fig)


def fig_zeta():
    """Figura de la Sección VI (docs/articulo/figuras/rapidez_zeta.pdf), desde el 2026-12-07: la nube de referencia en
    el plano zeta = sqrt(2J) exp(i(Q - kappa_0 t)) en t = 0, 1, 3 y 10 tau_1, sin autogravedad (mezcla libre exacta de
    las mismas partículas en el potencial externo, Q = Q_0 + Omega(J) t) y con Gamma = 0.11 (variables del potencial
    de cada instante). El color es la masa por unidad de área, proporcional a la FD porque el mapa conserva áreas.
    Desde el 2026-12-08 con I_M010 (el dato de B2q en la retícula 3200 x 200, 124 384 partículas; ver IMAGEN) en lugar
    de B2q (400 x 100), y 160 franjas por eje como rapidez_formas.pdf (colas.zeta_formas)."""
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    import reducido as R
    destino = os.path.join(RAIZ, 'docs', 'articulo', 'figuras')
    plt.rcParams.update({'font.size': 9})
    c = R.c_de_L(2.0); kappa = c**-3
    Jm = R.J_promedio(0.1)                                        # <J> = 1.128 sigma_J
    Q0, J0, w0 = R.reticula(3200, 200)[:3]
    d = np.load(ruta(IMAGEN['B2q'], 'bulto.npz'), mmap_mode='r'); t = d['t']; w = d['w'].astype(float)
    assert len(w) == len(w0) and np.allclose(w/w.sum(), w0/w0.sum(), rtol=1e-6)
    tiempos = (0, 1, 3, 10)
    from scipy.ndimage import gaussian_filter
    lim, nb = 2.6, 160
    bins = np.linspace(-lim, lim, nb + 1); area = (bins[1] - bins[0])**2
    def mapa(J, Q, tt, pesos):
        # sin los puntos de peso menor que 1e-7 del mayor, como en las corridas recortadas; suavizado de una franja
        m = pesos >= 1e-7*pesos.max()
        z = np.sqrt(2*J[m]/Jm)*np.exp(1j*(Q[m] - kappa*tt))
        h = np.histogram2d(z.real, z.imag, bins=(bins, bins), weights=pesos[m])[0]/pesos.sum()/area
        return gaussian_filter(h, 0.7)
    filas = []
    for k in tiempos:
        tt = k*TAU1
        filas.append(mapa(J0, Q0 + (J0 + c)**-3*tt, tt, w0))
    filas2 = []
    for k in tiempos:
        i = int(np.argmin(np.abs(t - k*TAU1)))
        filas2.append(mapa(np.asarray(d['J'][i], float), np.asarray(d['Q'][i], float), t[i], w))
    vmax = max(h.max() for h in filas + filas2)
    norma = LogNorm(vmin=1e-3*vmax, vmax=vmax)
    fig, ax = plt.subplots(2, 4, figsize=(7.2, 3.9), layout='constrained', sharex=True, sharey=True)
    for fila, (mapas, nombre) in enumerate(((filas, 'no self-gravity'), (filas2, r'$\Gamma = 0.11$'))):
        for col, (h, k) in enumerate(zip(mapas, tiempos)):
            a = ax[fila, col]
            im = a.pcolormesh(bins, bins, np.where(h > 1e-3*vmax, h, np.nan).T, cmap='magma_r', norm=norma, rasterized=True)
            a.plot(0, 0, '+', color='#0072B2', ms=6, mew=0.9)
            a.set_aspect('equal'); a.set_xlim(-lim, lim); a.set_ylim(-lim, lim); a.tick_params(labelsize=6.5)
            if fila == 0:
                a.set_title(f'$t = {k}\\tau_1$' if k else '$t = 0$', fontsize=8.5)
            if col == 0:
                a.set_ylabel(nombre + '\n' + r'Im $\zeta/\langle J\rangle^{1/2}$', fontsize=8)
            if fila == 1:
                a.set_xlabel(r'Re $\zeta/\langle J\rangle^{1/2}$', fontsize=8)
    fig.colorbar(im, ax=ax, label='mass per unit area (relative)', shrink=0.8, pad=0.02)
    fig.savefig(os.path.join(destino, 'rapidez_zeta.pdf'), dpi=220); plt.close(fig)
    for k, h0, h1 in zip(tiempos, filas, filas2):
        r = np.hypot(*np.meshgrid(0.5*(bins[1:] + bins[:-1]), 0.5*(bins[1:] + bins[:-1])))
        print(f't = {k} tau_1: masa con |zeta| < 0.5 <J>^(1/2): libre {(h0*area)[r < 0.5].sum():.4f}, Gamma = 0.11 {(h1*area)[r < 0.5].sum():.4f}')


def tablas():
    """Escribe las tablas de la Sección 6 del artículo (docs/articulo/tab_estado.tex, tab_cruce.tex y
    tab_familias.tex) e imprime las cifras del texto que no están en ellas: las pruebas de resolución de la
    cuarta tanda a mu = 0.43 y 0.48 y el salto de fase de la oscilación del núcleo en su mínimo. Desde el 2026-12-06
    el artículo no usa tab_familias.tex (la Tabla III se quitó; sus intervalos son los segmentos de bulto_transicion.pdf)."""
    from scipy.signal import hilbert
    filas = []
    for n, m in FILAS_ESTADO:
        M = medidas_articulo(n)
        filas.append(f'${m:g}$ & ${M["gamma"]:.2f}$ & {_sci(M["h1"])} & ${M["m02"]:.3f}$ & {_sci(M["rho_c"])} & '
                     f'{_mex(M["mex"])} \\\\')
    _macro('TabEstado', 'tab_estado.tex', filas)
    filas = []
    for n, m in FILAS_CRUCE:
        M = medidas_articulo(n)
        nuc = _mex(M['mex'])          # sin las columnas de a_c desde el 2026-12-06: están en bulto_oscilacion.pdf
        filas.append(f'${m:g}$ & ${M["gamma"]:.2f}$ & {_sci(M["h1"])} & {_sci(M["D"])} & {_sci(M["rho_c"])} & {nuc} \\\\')
    _macro('TabCruce', 'tab_cruce.tex', filas)
    filas = []
    for pot, anchos, a, b in CRUCE_FAMILIAS:
        A, B_ = medidas_articulo(a), medidas_articulo(b)
        filas.append(f'{pot} & {anchos} & ${A["gamma"]:.2f}$ & {_sci(A["h1"])} & {_sci(A["rho_c"])} & '
                     f'${B_["gamma"]:.2f}$ & {_sci(B_["h1"])} & {_sci(B_["rho_c"])} \\\\')
    _macro('TabFamilias', 'tab_familias.tex', filas)
    print('tablas escritas en docs/articulo/tab_*.tex')
    print('\nDensidad central frente a Fhat_max por familia: última corrida por debajo y primera por encima, en Gamma.')
    for nombre, base, conv in FAMILIAS:
        v = sorted((gamma(n), densidad_central(n), n) for n in base + conv if info[n]['sg'] and info[n]['a0'] < 0.09)
        ab = [x for x in v if x[1] <= 1]; ar = [x for x in v if x[1] > 1]
        print(f'  {nombre:28} debajo {ab[-1][2]} Gamma {ab[-1][0]:.3f} ({ab[-1][1]:.2f}); encima {ar[0][2]} Gamma {ar[0][0]:.3f} ({ar[0][1]:.2f})')
    print('\nPruebas de resolución (cuarta tanda). a_c: mínimo de la envolvente en 2-30 tau_1 (cuándo) y rango en t >= 25 tau_1.')
    for n in ('B02', 'B02q', 'B02j', 'B02t', 'B02r', 'B02h', 'B025', 'B025j', 'B025t', 'B025r', 'B025h'):
        if os.path.exists(ruta(n, 'nucleo.npz')) or os.path.exists(ruta(n, 'bulto.npz')):
            M = medidas_articulo(n)
            print(f'  {n:6} mu {M["mu"]:.3f}  |h1| {M["h1"]:.3e}  m_ex {M["mex"]:.4f}  F_c {M["rho_c"]:.2f}  D {M["D"]:.2e}  a_c mín {M["acmin"]:.4f} '
                  f'({M["tmin"]:.1f})  tarde {M["ac_lo"]:.3f}-{M["ac_hi"]:.3f}')
    print('\nFase de la oscilación del núcleo antes y después del mínimo (señal analítica de r_c - media).')
    for n in ('B02q', 'B02h', 'B02j'):
        M = medidas_articulo(n); t, x = M['t'], M['rc']
        fase = np.unwrap(np.angle(hilbert(x)))
        antes = (t >= M['tmin'] - 8) & (t <= M['tmin'] - 2); despues = (t >= M['tmin'] + 2) & (t <= M['tmin'] + 8)
        p1, p2 = np.polyfit(t[antes], fase[antes], 1), np.polyfit(t[despues], fase[despues], 1)
        salto = np.angle(np.exp(1j*(np.polyval(p2, M['tmin']) - np.polyval(p1, M['tmin']))))
        print(f'  {n:5} mínimo en {M["tmin"]:.1f} tau_1; frecuencia antes {p1[0]/TAU1:.5f} y después {p2[0]/TAU1:.5f};'
              f' salto de fase {salto/np.pi:+.2f} pi')
    print('\nm_ex de las otras familias con Gamma >= 0.27 frente a la familia de referencia al mismo Gamma (interpolación'
          '\nlineal), y Gamma al que la referencia alcanza ese m_ex (Sección 5E).')
    from scipy.special import i0e
    ref = [n for n, m in ESTADO if n != 'B0'] + [n for n, m in CRUCE if n not in dict(ESTADO)]
    g_r, mc_r = np.array(sorted((gamma(n), float(exceso(n)['mex'])) for n in ref)).T
    k = (g_r >= 0.2) & (g_r <= 1.2)                          # tramo en que m_c crece con Gamma
    for nombre, base, conv in FAMILIAS:
        if 'B0' in base:
            continue
        for n in base:
            g = gamma(n)
            if g >= 0.27:
                mc = float(exceso(n)['mex']); mr = np.interp(g, g_r, mc_r)
                print(f'  {nombre:28} {n:10} Gamma {g:.3f}  m_ex {mc:.3f}  referencia {mr:.3f}  cociente {mc/mr:.2f}'
                      f'  Gamma equivalente {np.interp(mc, mc_r[k], g_r[k]):.3f}')
    for sq in (0.1, 0.2, 0.4):
        print(f'  F_max/Fhat_max para s_Q = {sq}: {1/i0e(1/(2*sq*sq)):.2f}')


def _mex(x):
    """m_ex en las tablas: cero exacto sin exceso."""
    return '$0$' if x == 0 else (f'${x:.4f}$' if x < 0.01 else f'${x:.3f}$')


def colores(w):
    return np.log10(np.maximum(w/w.max(), 1e-4))


def figuras():
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 9, 'axes.titlesize': 9})
    for n in info:
        d = cargar(n); t = d['t']; c = colores(np.asarray(d['w'])); orden = np.argsort(c)
        cols = [int(np.argmin(np.abs(t - x))) for x in (0, 0.5*TAU1, 3*TAU1, t[-1])]
        fig, ax = plt.subplots(2, 4, figsize=(11, 5.4), constrained_layout=True)
        Jtop = max(0.62, float(np.nanmax(np.asarray(d['J'])[cols])) + 0.01)
        for k, m in enumerate(cols):
            R, P = np.asarray(d['R'][m])[orden], np.asarray(d['P'][m])[orden]
            Q, J = np.asarray(d['Q'][m])[orden], np.asarray(d['J'][m])[orden]
            ax[0, k].scatter(R, P, c=c[orden], s=0.8, cmap='magma_r', vmin=-4, vmax=0, lw=0, rasterized=True)
            sc = ax[1, k].scatter(Q, J, c=c[orden], s=0.8, cmap='magma_r', vmin=-4, vmax=0, lw=0,
                                  rasterized=True)
            ax[0, k].set_title(f'$t={t[m]:.0f}$ ($t/\\tau_1={t[m]/TAU1:.1f}$)')
            ax[0, k].set_xlim(0, 16); ax[0, k].set_ylim(-0.45, 0.45); ax[0, k].set_xlabel('$r$')
            ax[1, k].set_xlim(0, 2*np.pi); ax[1, k].set_ylim(0, Jtop); ax[1, k].set_xlabel('$Q$')
            ax[1, k].set_xticks([0, np.pi, 2*np.pi], ['0', r'$\pi$', r'$2\pi$'])
            if k:
                ax[0, k].set_yticklabels([]); ax[1, k].set_yticklabels([])
        ax[0, 0].set_ylabel('$p_r$'); ax[1, 0].set_ylabel('$J$ (instantaneous potential)')
        fig.colorbar(sc, ax=ax, label=r'$\log_{10}$ of the relative weight', shrink=0.8)
        fig.suptitle(f'{n}: ' + info[n]['desc'].replace('\\_', '_'), fontsize=10)
        fig.savefig(os.path.join(FIGDIR, f'bulto_fase_{n}.jpg'), dpi=130, pil_kwargs={'quality': 88})
        plt.close(fig)
    # Series: |h_1|, |h_2| y la fluctuación del potencial para toda la serie en masa.
    fig, ax = plt.subplots(1, 3, figsize=(11, 3.4), constrained_layout=True)
    for i, n in enumerate(['B0', 'B1', 'B2', 'B3', 'B4', 'B5', 'B4q']):
        d = cargar(n); t = d['t']; hk = np.asarray(d['hk'])
        ls = ':' if n == 'B4q' else ('--' if n == 'B0' else '-')
        col = 'k' if n == 'B0' else ('C3' if n == 'B4q' else f'C{i-1}')
        lab = 'no self-gravity' if n == 'B0' else f'{n}: $a_0={info[n]["a0"]:g}$' + (', $N_{pc}=100$' if n == 'B4q' else '')
        for j, k in enumerate((1, 2)):
            ax[j].semilogy(t/TAU1, envolvente(np.abs(hk[:, k]), t), ls=ls, color=col, lw=1.0, label=lab)
        if info[n]['sg']:
            tt, _, _, _, fl, _ = potencial(n)
            ax[2].semilogy(tt/TAU1, envolvente(fl, tt), ls=ls, color=col, lw=1.0, label=lab)
    ax[0].set_ylabel('$|h_1|$ (envelope)'); ax[1].set_ylabel('$|h_2|$ (envelope)')
    ax[2].set_ylabel(r'$\|\Phi_{\rm self}-\overline{\Phi}_{\rm self}\|/\max|\overline{\Phi}_{\rm self}|$')
    for a in ax:
        a.grid(alpha=0.3); a.set_xlabel(r'$t/\tau_1$'); a.set_xlim(0, TFIN/TAU1)
    ax[0].legend(fontsize=7, loc='lower left')
    fig.savefig(os.path.join(FIGDIR, 'bulto_series.pdf'))
    plt.close(fig)
    resumen()


def _video(n):
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.animation import FFMpegWriter
    plt.rcParams.update({'font.size': 9})
    d = cargar(n); t = d['t']; hk = np.asarray(d['hk']); c = colores(np.asarray(d['w'])); orden = np.argsort(c)
    tt, rg, ps, media, fl, esc = potencial(n)
    z = (rg >= RVENT[0]) & (rg <= RVENT[1])
    fig = plt.figure(figsize=(12.8, 7.2), dpi=100)
    g = fig.add_gridspec(2, 2, height_ratios=[1.35, 1], hspace=0.38, wspace=0.2,
                         left=0.06, right=0.98, top=0.86, bottom=0.08)
    a_rp, a_qj = fig.add_subplot(g[0, 0]), fig.add_subplot(g[0, 1])
    a_pr, a_ts = fig.add_subplot(g[1, 0]), fig.add_subplot(g[1, 1])
    kw = dict(c=c[orden], s=1.5, cmap='magma_r', vmin=-4, vmax=0, lw=0)
    sc1 = a_rp.scatter(np.asarray(d['R'][0])[orden], np.asarray(d['P'][0])[orden], **kw)
    sc2 = a_qj.scatter(np.asarray(d['Q'][0])[orden], np.asarray(d['J'][0])[orden], **kw)
    a_rp.set_xlim(0, 16); a_rp.set_ylim(-0.45, 0.45); a_rp.set_xlabel('$r$'); a_rp.set_ylabel('$p_r$')
    a_rp.set_title(r'phase space $(r,p_r)$')
    Jtop = max(0.62, float(np.nanmax(np.asarray(d['J'][::20]))) + 0.01)
    a_qj.set_xlim(0, 2*np.pi); a_qj.set_ylim(0, Jtop); a_qj.set_xlabel('$Q$'); a_qj.set_ylabel('$J$')
    a_qj.set_xticks([0, np.pi/2, np.pi, 1.5*np.pi, 2*np.pi], ['0', r'$\pi/2$', r'$\pi$', r'$3\pi/2$', r'$2\pi$'])
    a_qj.set_title(r'angle-action $(Q,J)$ in the instantaneous potential')
    lp, = a_pr.plot(rg[z], ps[0][z], lw=1.3, color='C0', label=r'$\Phi_{\rm self}(r,t)$')
    a_pr.plot(rg[z], media[z], color='k', ls='--', lw=0.9, label='late-time mean')
    lo, hi = ps[:, z].min(), ps[:, z].max()
    a_pr.set_ylim(lo - 0.05*(hi - lo) - 1e-12, hi + 0.05*(hi - lo) + 1e-12); a_pr.set_xlim(*RVENT)
    a_pr.set_xlabel('$r$'); a_pr.set_title('self-potential'); a_pr.legend(fontsize=8, loc='lower right')
    a_pr.grid(alpha=0.3)
    for k in (1, 2, 3):
        a_ts.semilogy(t/TAU1, np.abs(hk[:, k]), lw=0.7, label=f'$|h_{k}|$')
    marca = a_ts.axvline(0, color='C3', lw=0.9)
    a_ts.set_xlim(0, t[-1]/TAU1); a_ts.set_xlabel(r'$t/\tau_1$'); a_ts.grid(alpha=0.3)
    a_ts.set_title(r'harmonics of the blob, $h_k=\sum f e^{-ikQ}/\sum f$'); a_ts.legend(fontsize=8, loc='lower left')
    fig.text(0.06, 0.955, f'{n}: blob of 09_autogravedad, ' + info[n]['desc'].replace('\\_', '_'),
             fontsize=12, ha='left', va='center')
    reloj = fig.text(0.98, 0.955, '', fontsize=12, ha='right', va='center')
    fig.text(0.06, 0.918, r'colour: $\log_{10}$ of the particle weight (dark = where the mass is)',
             fontsize=9, ha='left', va='center', color='0.3')
    os.makedirs(VIDDIR, exist_ok=True)
    w = FFMpegWriter(fps=30, bitrate=3000, codec='libx264', extra_args=['-pix_fmt', 'yuv420p'])
    with w.saving(fig, os.path.join(VIDDIR, f'bulto_{n}.mp4'), dpi=100):
        for m in range(len(t)):
            sc1.set_offsets(np.c_[np.asarray(d['R'][m])[orden], np.asarray(d['P'][m])[orden]])
            sc2.set_offsets(np.c_[np.asarray(d['Q'][m])[orden], np.asarray(d['J'][m])[orden]])
            lp.set_ydata(ps[m][z]); marca.set_xdata([t[m]/TAU1]*2)
            reloj.set_text(f'$t={t[m]:.0f}$  ($t/\\tau_1={t[m]/TAU1:.1f}$)')
            w.grab_frame()
    plt.close(fig)
    return n


def videos(solo=None, procesos=4):
    from multiprocessing import Pool
    pend = [n for n in info if (not solo or n in solo)
            and not os.path.exists(os.path.join(VIDDIR, f'bulto_{n}.mp4'))]
    with Pool(procesos) as pool:
        for n in pool.imap_unordered(_video, pend):
            print(f'  video {n}', flush=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('paso', choices=['preparar', 'correr', 'analizar', 'figuras', 'videos', 'transicion', 'estado', 'articulo',
                                     'fig_oscilacion', 'fig_zeta', 'fig_estado', 'fig_fase',
                                     'tablas'])
    ap.add_argument('--solo', nargs='*')
    a = ap.parse_args()
    os.makedirs(BASE, exist_ok=True)
    print(f'=== {a.paso}', flush=True)
    globals()[a.paso](a.solo) if a.paso in ('correr', 'analizar', 'videos', 'transicion', 'estado') else globals()[a.paso]()
