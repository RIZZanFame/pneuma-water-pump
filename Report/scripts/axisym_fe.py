"""Independent axisymmetric finite element check of the actuating rod and piston.

Six-node triangles, linear elasticity, numpy + matplotlib only (N, mm, MPa).
1. rod        : released geometry (D21 x 164.7), three ways to load the spigot.
2. stop       : released air piston, supported by the rod shoulder.
Run:  python axisym_fe.py          prints the tables, writes ../figures/fem/joint-check.pdf
"""
import numpy as np
from matplotlib.tri import Triangulation, LinearTriInterpolator
from matplotlib.path import Path

# ---------------------------------------------------------------- geometry
def arc(cx, cy, r, a0, a1, n):
    a = np.radians(np.linspace(a0, a1, n))
    return [(cx + r*np.cos(t), cy + r*np.sin(t)) for t in a]

def rod():
    """(r, z). z = 0 at the coupling face, 164.7 at the spigot tip."""
    L, sh = 164.7, 157.7
    c118 = np.tan(np.radians(59))
    p = [(5.25, 0), (10.5, 0), (10.5, sh-0.5), (10.0, sh)]
    p += arc(6.5, sh+0.5, 0.5, 270, 180, 13)            # R0.5 at the spigot root
    p += [(6, L), (3.025, L), (2.5, L-0.525), (2.5, L-15), (0, L-15-2.5/c118)]
    p += [(0, 28.5+5.25/c118), (5.25, 28.5)]
    return np.array(p, float)

def stop():
    """(r, z). Web between z = 11 and z = 19, rod shoulder on z = 19."""
    p = [(6, 11.5), (6.5, 11), (34.5, 11), (35, 10.5), (35, 0.5), (35.5, 0), (36.75, 0)]
    p += arc(36.75, 0.25, 0.25, 270, 360, 4)[1:]
    p += arc(37, 3, 1.325, 270, 90, 19)                 # O-ring groove
    p += arc(37, 27, 1.325, 270, 90, 19)
    p += arc(36.75, 29.75, 0.25, 0, 90, 4)
    p += [(35.5, 30), (35, 29.5), (35, 19.5), (34.5, 19), (6.5, 19), (6, 18.5)]
    return np.array(p, float)

def volume(p):
    q = np.roll(p, -1, 0); cr = p[:, 0]*q[:, 1]-q[:, 0]*p[:, 1]
    return abs(np.pi*np.sum((p[:, 0]+q[:, 0])*cr)/3)

# ---------------------------------------------------------------- meshing
def segdist(x, p):
    a, b = p, np.roll(p, -1, 0); d = b-a; L2 = (d**2).sum(1)
    t = np.clip(((x[:, None]-a[None])*d[None]).sum(2)/L2, 0, 1)
    c = a[None]+t[..., None]*d[None]
    e = np.sqrt(((x[:, None]-c)**2).sum(2)); k = e.argmin(1)
    return e[np.arange(len(x)), k], c[np.arange(len(x)), k]

def mesh(poly, h, seed=1, it=60):
    """Graded Delaunay mesh. h(x) returns the target edge length."""
    P = Path(np.vstack([poly, poly[:1]])); B = []
    for a, b in zip(poly, np.roll(poly, -1, 0)):
        L = np.hypot(*(b-a)); s = [0.0]
        while s[-1] < L:
            s.append(s[-1]+h(np.array([a+(b-a)*min(s[-1]/L, 1)]))[0])
        s = np.array(s)/s[-1]
        B += [a+(b-a)*t for t in s[:-1]]
    B = np.array(B); rng = np.random.default_rng(seed)
    lo, hi = poly.min(0), poly.max(0); I = []
    hmin = h(B).min()                                  # quadtree seeding
    cells = [(lo[0], lo[1], max(hi-lo))]
    while cells:
        C = np.array(cells); c = C[:, :2]+C[:, 2:]/2; hh = h(c); new = []
        for (x, y, s), k in zip(C, hh):
            if x > hi[0] or y > hi[1]: continue
            if s > 1.0*k:
                q = s/2; new += [(x, y, q), (x+q, y, q), (x, y+q, q), (x+q, y+q, q)]
            else: I.append((x+s/2, y+s/2))
        cells = new
    I = np.array(I)+rng.uniform(-.05, .05, (len(I), 2))*h(np.array(I))[:, None]
    I = I[P.contains_points(I)]
    I = I[np.concatenate([segdist(c, poly)[0] for c in np.array_split(I, len(I)//2000+1)]) > .45*h(I)]
    for k in range(it):                                # Laplacian smoothing
        X = np.vstack([B, I]); T = Triangulation(X[:, 0], X[:, 1]).triangles
        T = T[P.contains_points(X[T].mean(1))]
        e = np.vstack([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]]); e = np.vstack([e, e[:, ::-1]])
        n = np.bincount(e[:, 0], minlength=len(X)); w = 1/h(X)**1
        num = np.stack([np.bincount(e[:, 0], w[e[:, 1]]*X[e[:, 1], j], len(X)) for j in (0, 1)], 1)
        den = np.bincount(e[:, 0], w[e[:, 1]], len(X)); Y = num/np.maximum(den, 1e-30)[:, None]
        nb = len(B); M = I+.6*(Y[nb:]-I); ok = P.contains_points(M) & (n[nb:] > 0); I[ok] = M[ok]
    X = np.vstack([B, I]); T = Triangulation(X[:, 0], X[:, 1]).triangles
    a = X[T]; ar = .5*((a[:, 1, 0]-a[:, 0, 0])*(a[:, 2, 1]-a[:, 0, 1])-(a[:, 2, 0]-a[:, 0, 0])*(a[:, 1, 1]-a[:, 0, 1]))
    T = T[P.contains_points(a.mean(1)) & (ar > 1e-9)]
    e = np.sort(np.vstack([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]]), 1)
    u, inv = np.unique(e, axis=0, return_inverse=True); inv = inv.ravel(); m = len(T)
    X6 = np.vstack([X, X[u].mean(1)]); N = len(X)
    T6 = np.column_stack([T, N+inv[:m], N+inv[m:2*m], N+inv[2*m:]])
    cnt = np.bincount(inv); be = np.where(cnt == 1)[0]
    used = np.unique(T6); mp = -np.ones(len(X6), int); mp[used] = np.arange(len(used))
    return X6[used], mp[T6], np.column_stack([mp[u[be]], mp[N+be]])

# ---------------------------------------------------------------- elements
GP = [(1/3, 1/3, .1125)]
for a, w in ((.470142064105115, .066197076394253), (.101286507323456, .0629695902724135)):
    GP += [(a, a, w), (1-2*a, a, w), (a, 1-2*a, w)]

def shape(x, y):
    l = 1-x-y
    N = np.array([l*(2*l-1), x*(2*x-1), y*(2*y-1), 4*l*x, 4*x*y, 4*l*y])
    D = np.array([[1-4*l, 4*x-1, 0, 4*(l-x), 4*y, -4*y], [1-4*l, 0, 4*y-1, -4*x, 4*x, 4*(l-y)]])
    return N, D

def Bmat(X, T, x, y):
    N, D = shape(x, y); C = X[T]; J = np.einsum('ia,eaj->eij', D, C)
    det = J[:, 0, 0]*J[:, 1, 1]-J[:, 0, 1]*J[:, 1, 0]
    Ji = np.stack([np.stack([J[:, 1, 1], -J[:, 0, 1]], 1), np.stack([-J[:, 1, 0], J[:, 0, 0]], 1)], 1)/det[:, None, None]
    G = np.einsum('eij,ja->eia', Ji, D); r = C[:, :, 0]@N
    B = np.zeros((len(T), 4, 12)); B[:, 0, ::2] = G[:, 0]; B[:, 1, 1::2] = G[:, 1]
    B[:, 2, ::2] = N/np.maximum(r, 1e-12)[:, None]; B[:, 3, ::2] = G[:, 1]; B[:, 3, 1::2] = G[:, 0]
    return B, r, det

def Dmat(E, nu):
    c = E/((1+nu)*(1-2*nu)); D = np.full((4, 4), nu*c); D[[0, 1, 2], [0, 1, 2]] = (1-nu)*c
    D[3] = D[:, 3] = 0; D[3, 3] = E/(2*(1+nu)); return D

def solve(X, T, E, nu, F, fixed, tol=1e-10):
    D = Dmat(E, nu); K = np.zeros((len(T), 12, 12))
    for x, y, w in GP:
        B, r, d = Bmat(X, T, x, y)
        K += np.einsum('eki,kl,elj->eij', B, D, B)*(2*np.pi*r*d*w)[:, None, None]
    dof = np.stack([2*T, 2*T+1], 2).reshape(len(T), 12); n = 2*len(X)
    i = np.repeat(dof, 12, 1).ravel(); j = np.tile(dof, (1, 12)).ravel()
    key, inv = np.unique(i*n+j, return_inverse=True); v = np.bincount(inv.ravel(), K.ravel())
    i, j = key//n, key % n; free = np.ones(n, bool); free[fixed] = False
    k = free[i] & free[j]; A = (i[k], j[k], v[k])
    diag = np.ones(n); s = i == j; diag[i[s]] = v[s]; Mi = np.where(free, 1/diag, 0)
    mul = lambda u: np.bincount(A[0], A[2]*u[A[1]], n)
    u = np.zeros(n); res = np.where(free, F, 0); z = Mi*res; p = z.copy(); rz = res@z; r0 = np.linalg.norm(res)
    for it in range(60000):
        Ap = mul(p); al = rz/(p@Ap); u += al*p; res -= al*Ap
        if np.linalg.norm(res) < tol*r0: break
        z = Mi*res; rn = res@z; p = z+rn/rz*p; rz = rn
    else:
        raise RuntimeError(f"CG did not converge: relative residual {np.linalg.norm(res)/r0:g}")
    R = np.bincount(i, v*u[j], n)-F
    if not np.isclose(R[1::2].sum(), -F[1::2].sum(), rtol=1e-7, atol=1e-6):
        raise ArithmeticError("Axial reaction does not balance the applied load")
    return u, R

def stress(X, T, u, E, nu):
    """Nodal von Mises stress: element values at the nodes, then averaged."""
    D = Dmat(E, nu); dof = np.stack([2*T, 2*T+1], 2).reshape(len(T), 12); ue = u[dof]
    S = np.zeros((len(X), 4)); c = np.zeros(len(X))
    for a, (x, y) in enumerate([(0, 0), (1, 0), (0, 1), (.5, 0), (.5, .5), (0, .5)]):
        B, r, d = Bmat(X, T, x, y)
        ax = r < 1e-9
        if ax.any(): B[ax, 2] = B[ax, 0]
        s = np.einsum('ij,ejk,ek->ei', D, B, ue)
        for q in range(4): S[:, q] += np.bincount(T[:, a], s[:, q], len(X))
        c += np.bincount(T[:, a], minlength=len(X))
    S /= c[:, None]; a, b, t, q = S.T
    return np.sqrt(.5*((a-b)**2+(b-t)**2+(t-a)**2)+3*q**2), S

def pressure(X, edges, sel, p):
    """Consistent nodal load of a pressure on the selected boundary edges."""
    F = np.zeros(2*len(X)); g = np.array([-np.sqrt(.6), 0, np.sqrt(.6)]); w = np.array([5, 8, 5])/9
    for a, b, m in edges:
        if not sel(X[m]): continue
        P = X[[a, b, m]]; t = P[1]-P[0]; n = np.array([t[1], -t[0]])   # oriented inward by orient()
        for s, ww in zip(g, w):
            N = np.array([s*(s-1)/2, s*(s+1)/2, 1-s*s]); r = N@P[:, 0]
            f = p*n*2*np.pi*r*ww/2
            for k, q in zip((a, b, m), N): F[2*k] += q*f[0]; F[2*k+1] += q*f[1]
    return F

def orient(X, T, E):
    """Order boundary edges so that (t_z, -t_r) points into the material."""
    own = {}
    for t in T:
        for a, b, m, o in ((t[0], t[1], t[3], t[2]), (t[1], t[2], t[4], t[0]), (t[2], t[0], t[5], t[1])): own[m] = o
    out = []
    for a, b, m in E:
        t = X[b]-X[a]; n = np.array([t[1], -t[0]])
        out.append((a, b, m) if n@(X[own[m]]-X[m]) > 0 else (b, a, m))
    return out

# ---------------------------------------------------------------- cases
def grading(pts, hmin, hmax, g=.35):
    pts = np.array(pts, float)
    return lambda x: np.clip(hmin+g*np.sqrt(((x[:, None]-pts[None])**2).sum(2)).min(1), hmin, hmax)

def pick(X, f): return np.where(f(X))[0]

def rod_case(poly, load, E, nu, h, F0):
    """F0 in N, lower end face fixed. load: tip face, shoulder or M6 thread."""
    L = poly[:, 1].max(); sh = L-7.
    X, T, Ed = mesh(poly, grading([(6.15, sh+.15)], h, 2.)); Ed = orient(X, T, Ed)
    if load == 'tip':
        F = pressure(X, Ed, lambda x: abs(x[1]-L) < 1e-6, F0/(np.pi*(36-3.025**2)))
    elif load == 'shoulder':
        F = pressure(X, Ed, lambda x: abs(x[1]-sh) < 1e-6 and 6.5 < x[0] < 10, F0/(np.pi*(100-6.5**2)))
    elif load == 'thread':                             # tension spread over the engaged thread
        i = pick(X, lambda x: (abs(x[:, 0]-2.5) < 1e-6) & (x[:, 1] >= sh) & (x[:, 1] <= L-.52))
        i = i[np.argsort(X[i, 1])]; w = np.gradient(X[i, 1]); F = np.zeros(2*len(X)); F[2*i+1] = F0*w/w.sum()
    else:
        raise ValueError(f"Unknown rod load case: {load}")
    expected = F0 if load == 'thread' else -F0  # positive z points to the tip
    if not np.isclose(F[1::2].sum(), expected):
        raise ArithmeticError("Check the loaded face or the load sign")
    b = pick(X, lambda x: abs(x[:, 1]) < 1e-9); a = pick(X, lambda x: x[:, 0] < 1e-9)
    u, _ = solve(X, T, E, nu, F, np.concatenate([2*b, 2*b+1, 2*a])); vm, S = stress(X, T, u, E, nu)
    k = pick(X, lambda x: (abs(x[:, 1]-sh-.25) < .75) & (x[:, 0] > 5.8)); k = k[vm[k].argmax()]
    return dict(X=X, T=T, vm=vm, el=len(T), F=F[1::2].sum(), peak=vm[k], disp=np.hypot(u[::2], u[1::2]).max()*1e3, energy=.5*F@u)

def stop_case(h, bonded, E=69e3, nu=.33, p=.6):
    """Delivery: air on the chamber-A faces, carried by the rod shoulder (r < 10)."""
    poly = stop(); foc = [(6, 11.5), (6, 18.5), (6.5, 11), (6.5, 19), (10, 19), (34.5, 11), (34.5, 19)]
    X, T, Ed = mesh(poly, grading(foc, h, 1.)); Ed = orient(X, T, Ed)
    F = pressure(X, Ed, lambda x: (x[1] < 11.001 and 6.49 < x[0] < 36.8) or (x[0] > 36.5 and x[1] < 3.), p)
    w = pressure(X, Ed, lambda x: abs(x[1]-11) < 1e-6 and x[0] < 12, 1.)
    g = pressure(X, Ed, lambda x: 35.6 < x[0] < 36.99 and 3. < x[1] < 4.4, 1.)
    need = p*np.pi*37.5**2-F[1::2].sum(); hub = p*np.pi*6.5**2          # screw head and O-ring gap
    F += w*hub/w[1::2].sum(); F[1::2] += g[1::2]*(need-hub)/g[1::2].sum()
    s = pick(X, lambda x: (abs(x[:, 1]-19) < 1e-6) & (x[:, 0] < 10+1e-6))
    u, _ = solve(X, T, E, nu, F, np.concatenate([2*s, 2*s+1]) if bonded else 2*s+1); vm, S = stress(X, T, u, E, nu)
    f = LinearTriInterpolator(Triangulation(X[:, 0], X[:, 1], T[:, :3]), vm)
    return dict(F=F[1::2].sum(), peak=vm.max(), at11=max(float(f(11, 18.999)), float(f(11, 11.001))), disp=np.hypot(u[::2], u[1::2]).max())

def figure(path):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    plt.rcParams.update({'font.family': 'Times New Roman', 'mathtext.fontset': 'stix', 'font.size': 9.5})
    cm = LinearSegmentedColormap.from_list('b', ['#eef5fd', '#9dc8f7', '#519ced', '#1b64be', '#0e3d7e'])
    ink, red = '#1d2733', '#9B1C31'
    fig, ax = plt.subplots(1, 2, figsize=(6.1, 2.65), constrained_layout=True, sharey=True)
    for a, load, F0, t in ((ax[0], 'shoulder', 2651, '(a) Delivery: 2651 N on the shoulder'), (ax[1], 'thread', 2443, '(b) Return: 2443 N through the M6 thread')):
        d = rod_case(rod(), load, 69e3, .33, .05, F0); X, T, vm = d['X'], d['T'], d['vm']
        T3 = np.vstack([T[:, [0, 3, 5]], T[:, [3, 1, 4]], T[:, [5, 4, 2]], T[:, [3, 4, 5]]])
        for s in (1, -1):
            c = a.tricontourf(Triangulation(s*X[:, 0], X[:, 1], T3), vm, levels=np.linspace(0, 50, 26), cmap=cm, extend='max')
        P = rod(); q = np.vstack([P, P[:1]])
        for s in (1, -1): a.plot(s*q[:, 0], q[:, 1], color=ink, lw=.9)
        pk = d['peak']; a.annotate(f'{pk:.0f} MPa', (6.05, 157.9), (11.4, 161.6), color=ink, fontsize=10, va='center', arrowprops=dict(arrowstyle='-', color=ink, lw=.7))
        ar = dict(arrowstyle='-|>', color=red, lw=1.3, mutation_scale=9)
        if load == 'shoulder':
            for x in (-9, -7.4, 7.4, 9): a.annotate('', (x, 157.8), (x, 160.7), arrowprops=ar)
        else:
            for x in (-2.5, 2.5): a.annotate('', (x, 167.6), (x, 162.2), arrowprops=ar)
        a.set(xlim=(-17.5, 17.5), ylim=(146.5, 168), aspect='equal', title=t, xlabel='signed radial coordinate (mm)'); a.title.set_fontsize(9.5)
        a.spines[['top', 'right']].set_visible(False); a.tick_params(length=2.5)
    ax[0].set_ylabel('distance from the coupling end (mm)')
    cb = fig.colorbar(c, ax=ax, shrink=1., ticks=range(0, 51, 10), pad=.015); cb.set_label('von Mises stress (MPa)'); cb.outline.set_visible(False)
    fig.savefig(path)

if __name__ == '__main__':
    import pathlib
    print(f'released rod, 6061-T6, volume {volume(rod())/1e3:.4f} cm3 (SOLIDWORKS 52.0514)')
    print('Positive axial force is tension. Peak is the local fillet maximum, not the thread peak.')
    for load, applied in [('tip', -2443.), ('shoulder', 2651.), ('thread', 2443.)]:
        for h in (.2, .1, .05):
            d = rod_case(rod(), load, 69e3, .33, h, applied)
            print(f"  {load:9s} F={d['F']:+.0f} N h={h:4.2f} el={d['el']:5d} peak={d['peak']:6.2f} MPa  disp={d['disp']:.3f} um  energy={d['energy']:.3f} mJ")
    print(f'piston, volume {volume(stop())/1e3:.4f} cm3 (SOLIDWORKS 42.1753)')
    for b in (False, True):
        for h in (.4, .2, .1):
            d = stop_case(h, b); print(f"  {'bonded' if b else 'sliding':8s} h={h:4.2f} F={d['F']:.0f} N  contact edge={d['peak']:6.1f}  1 mm outside={d['at11']:5.1f} MPa  disp={d['disp']*1e3:.1f} um")
    out = pathlib.Path(__file__).resolve().parent.parent / 'figures' / 'fem'
    out.mkdir(parents=True, exist_ok=True)
    figure(str(out / 'joint-check.pdf'))
