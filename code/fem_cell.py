"""Axisymmetric quasi-static finite-element model of a shelled cell
(interphase sphere or dividing 'hourglass' cell) in a uniform AC field.

Governing equation (quasi-static, complex conductivity):
    div( sigma* grad phi ) = 0,   sigma* = sigma + j omega eps0 eps_r
solved in cylindrical coordinates (r, z) with the weak form
    int sigma* grad(phi).grad(v) r dr dz = 0 .
The field is applied along the symmetry (division) axis z:
phi = -E0*z on z = +/-L, natural (zero normal current) on r = L and on the axis.

The membrane is a thin layer of thickness d_eff with conductivity and
permittivity scaled to preserve the specific capacitance Cm and conductance
Gm of the real 5-nm bilayer (eps_eff = Cm d_eff / eps0, sigma_eff = Gm d_eff).
The error of this standard thin-layer substitution is O(d_eff/R); it is
checked against the exact analytical shelled-sphere solution in
`validate_sphere()`.

Cell shapes: Cassini ovals, rho^2 = c^2 cos(2 th) + sqrt(b^4 - c^4 sin^2(2 th))
(th measured from the z axis). c = 0 gives a sphere of radius b; c -> b gives
a deeply constricted, smooth hourglass. b and c are chosen so that the
enclosed volume equals that of a sphere of the requested radius R (the
mother cell), i.e. the volume is conserved during division.
"""
import numpy as np
import gmsh
from scipy.sparse.linalg import spsolve
from scipy.optimize import brentq
from skfem import (MeshTri, Basis, ElementTriP2, BilinearForm, asm,
                   condense, solve)
from skfem.helpers import dot, grad

from ttf_model import EPS0


# ------------------------------------------------------------------ geometry
def cassini_rho(th, b, c):
    return np.sqrt(c**2 * np.cos(2 * th) + np.sqrt(b**4 - c**4 * np.sin(2 * th) ** 2))


def cassini_volume(b, c, n=4000):
    th = np.linspace(0, np.pi, n)
    rho = cassini_rho(th, b, c)
    # V = (2 pi / 3) int rho^3 sin th dth
    return 2 * np.pi / 3 * np.trapezoid(rho**3 * np.sin(th), th)


def shape_for(R, neck_ratio):
    """Return (b, c) of a Cassini oval with volume 4/3 pi R^3 and
    neck radius / end-to-end half length = neck_ratio (0 < neck_ratio <= 1;
    1 -> sphere)."""
    if neck_ratio >= 0.999:
        return R, 0.0

    def neck(kappa):  # kappa = c/b
        b = 1.0
        c = kappa
        return np.sqrt(b**2 - c**2) / np.sqrt(b**2 + c**2) - neck_ratio

    kappa = brentq(neck, 1e-6, 1 - 1e-9)
    V1 = cassini_volume(1.0, kappa)
    b = (4 / 3 * np.pi * R**3 / V1) ** (1 / 3)
    return b, kappa * b


def outline(b, c, n):
    th = np.linspace(0, np.pi, n)
    rho = cassini_rho(th, b, c)
    return rho * np.sin(th), rho * np.cos(th)          # (r, z)


def offset_inward(r, z, d):
    dr, dz = np.gradient(r), np.gradient(z)
    nrm = np.hypot(dr, dz)
    # tangent (dr,dz); outward normal for a curve running from +z to -z
    # through r>0 is (dz, -dr)/|t| rotated -> (-dz, dr)?  choose sign so
    # that the normal points away from the origin.
    nr, nz = dz / nrm, -dr / nrm
    sgn = np.sign(nr * r + nz * z)
    sgn[sgn == 0] = 1
    nr, nz = nr * sgn, nz * sgn
    ri, zi = r - d * nr, z - d * nz
    ri[0] = ri[-1] = 0.0
    return ri, zi


# ------------------------------------------------------------------ mesh
def build_mesh(R, neck_ratio, d_eff=50e-9, Lfac=6.0, h_mem=None, h_cyt=None,
               h_far=None, n_outline=400):
    """Return skfem MeshTri (coordinates in metres) and subdomain labels
    0 = cytoplasm, 1 = membrane, 2 = extracellular."""
    b, c = shape_for(R, neck_ratio)
    zmax = np.sqrt(b**2 + c**2)
    L = Lfac * zmax
    h_mem = h_mem or d_eff * 0.6
    h_cyt = h_cyt or R / 40
    h_far = h_far or L / 8
    ro, zo = outline(b, c, n_outline)
    ri, zi = offset_inward(ro, zo, d_eff)
    s = 1e6  # mesh in micrometres for numerical conditioning
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("cell")
    geo = gmsh.model.geo

    def pts(rr, zz):
        return [geo.addPoint(a * s, bb * s, 0) for a, bb in zip(rr, zz)]

    po = pts(ro, zo)
    pi = pts(ri, zi)
    so = geo.addSpline(po)             # outer membrane surface, top->bottom
    si = geo.addSpline(pi)             # inner membrane surface
    # axis pieces
    a_top_mem = geo.addLine(pi[0], po[0])
    a_bot_mem = geo.addLine(po[-1], pi[-1])
    a_cyt = geo.addLine(pi[-1], pi[0])
    # outer box
    B1 = geo.addPoint(0, -L * s, 0)
    B2 = geo.addPoint(L * s, -L * s, 0)
    B3 = geo.addPoint(L * s, L * s, 0)
    B4 = geo.addPoint(0, L * s, 0)
    l_bot = geo.addLine(B1, B2)
    l_right = geo.addLine(B2, B3)
    l_top = geo.addLine(B3, B4)
    l_ax_top = geo.addLine(B4, po[0])
    l_ax_bot = geo.addLine(po[-1], B1)
    cl_cyt = geo.addCurveLoop([si, a_cyt])
    cl_mem = geo.addCurveLoop([so, a_bot_mem, -si, a_top_mem])
    cl_ext = geo.addCurveLoop([l_bot, l_right, l_top, l_ax_top, so, l_ax_bot])
    s_cyt = geo.addPlaneSurface([cl_cyt])
    s_mem = geo.addPlaneSurface([cl_mem])
    s_ext = geo.addPlaneSurface([cl_ext])
    geo.synchronize()
    gmsh.model.addPhysicalGroup(2, [s_cyt], 1)
    gmsh.model.addPhysicalGroup(2, [s_mem], 2)
    gmsh.model.addPhysicalGroup(2, [s_ext], 3)
    # size field: fine near membrane
    fd = gmsh.model.mesh.field.add("Distance")
    gmsh.model.mesh.field.setNumbers(fd, "CurvesList", [so, si])
    gmsh.model.mesh.field.setNumber(fd, "Sampling", 4000)
    ft = gmsh.model.mesh.field.add("Threshold")
    gmsh.model.mesh.field.setNumber(ft, "InField", fd)
    gmsh.model.mesh.field.setNumber(ft, "SizeMin", h_mem * s)
    gmsh.model.mesh.field.setNumber(ft, "SizeMax", h_far * s)
    gmsh.model.mesh.field.setNumber(ft, "DistMin", 2 * d_eff * s)
    gmsh.model.mesh.field.setNumber(ft, "DistMax", 0.6 * zmax * s)
    fc = gmsh.model.mesh.field.add("Constant")  # cap inside cytoplasm
    gmsh.model.mesh.field.setNumber(fc, "VIn", h_cyt * s)
    gmsh.model.mesh.field.setNumber(fc, "VOut", h_far * s)
    gmsh.model.mesh.field.setNumbers(fc, "SurfacesList", [s_cyt])
    fm = gmsh.model.mesh.field.add("Min")
    gmsh.model.mesh.field.setNumbers(fm, "FieldsList", [ft, fc])
    gmsh.model.mesh.field.setAsBackgroundMesh(fm)
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
    gmsh.option.setNumber("Mesh.Algorithm", 6)
    gmsh.model.mesh.generate(2)
    node_tags, coords, _ = gmsh.model.mesh.getNodes()
    xy = coords.reshape(-1, 3)[:, :2] / s
    idx = {t: i for i, t in enumerate(node_tags)}
    tris, labels = [], []
    for lab, surf in ((0, s_cyt), (1, s_mem), (2, s_ext)):
        et, _, en = gmsh.model.mesh.getElements(2, surf)
        conn = np.array([idx[t] for t in en[0]]).reshape(-1, 3)
        tris.append(conn)
        labels.append(np.full(len(conn), lab))
    gmsh.finalize()
    tris = np.vstack(tris)
    labels = np.concatenate(labels)
    used = np.unique(tris)
    remap = -np.ones(len(xy), int)
    remap[used] = np.arange(len(used))
    mesh = MeshTri(xy[used].T, remap[tris].T)
    geom = dict(R=R, b=b, c=c, zmax=zmax, L=L, d_eff=d_eff,
                neck=np.sqrt(max(b**2 - c**2, 0.0)), outline=(ro, zo),
                inner=(ri, zi))
    return mesh, labels, geom



def fast_probes(basis, pts):
    """Sparse interpolation matrix for a P2 field at points (2, N).
    Point location with matplotlib's trapezoid map (memory O(N)); P2 shape
    functions written in barycentric coordinates. Points outside the mesh
    get a zero row."""
    from matplotlib.tri import Triangulation
    from scipy.sparse import coo_matrix
    mesh = basis.mesh
    tri = Triangulation(mesh.p[0], mesh.p[1], mesh.t.T)
    it = tri.get_trifinder()(pts[0], pts[1])
    ok = it >= 0
    idx = np.where(ok)[0]
    t = mesh.t[:, it[ok]]
    x0, y0 = mesh.p[:, t[0]]
    x1, y1 = mesh.p[:, t[1]]
    x2, y2 = mesh.p[:, t[2]]
    det = (y1 - y2) * (x0 - x2) + (x2 - x1) * (y0 - y2)
    px, py = pts[0, ok], pts[1, ok]
    l0 = ((y1 - y2) * (px - x2) + (x2 - x1) * (py - y2)) / det
    l1 = ((y2 - y0) * (px - x2) + (x0 - x2) * (py - y2)) / det
    l2 = 1 - l0 - l1
    # skfem ElementTriP2 local order: v0, v1, v2, e(0,1), e(1,2), e(0,2)
    N = [l0 * (2 * l0 - 1), l1 * (2 * l1 - 1), l2 * (2 * l2 - 1),
         4 * l0 * l1, 4 * l1 * l2, 4 * l0 * l2]
    dofs = basis.element_dofs[:, it[ok]]
    rows = np.tile(idx, 6)
    cols = np.concatenate([dofs[k] for k in range(6)])
    vals = np.concatenate(N)
    return coo_matrix((vals, (rows, cols)), shape=(pts.shape[1], basis.N)).tocsr()


# ------------------------------------------------------------------ solver
@BilinearForm
def _stiff_axi(u, v, w):
    return dot(grad(u), grad(v)) * w.x[0] * w.coef


@BilinearForm
def _mass_axi(u, v, w):
    return u * v * w.x[0]


class CellFEM:
    def __init__(self, mesh, labels, geom, p, d_eff=None):
        self.mesh, self.labels, self.geom, self.p = mesh, labels, geom, p
        d_eff = geom["d_eff"]
        self.basis = Basis(mesh, ElementTriP2())
        sig_el = np.empty(mesh.t.shape[1])
        eps_el = np.empty(mesh.t.shape[1])
        Gm = p["sig_mem"] / p["d"]
        sig_el[labels == 0], eps_el[labels == 0] = p["sig_cyt"], p["eps_cyt"]
        sig_el[labels == 1], eps_el[labels == 1] = Gm * d_eff, p["Cm"] * d_eff / EPS0
        sig_el[labels == 2], eps_el[labels == 2] = p["sig_ext"], p["eps_ext"]
        ones_q = np.ones((mesh.t.shape[1], self.basis.default_parameters()["x"].shape[2]))
        self.Ks = asm(_stiff_axi, self.basis, coef=sig_el[:, None] * ones_q)
        self.Ke = asm(_stiff_axi, self.basis, coef=EPS0 * eps_el[:, None] * ones_q)
        self.M = asm(_mass_axi, self.basis)
        L = geom["L"]
        dofs = self.basis.get_dofs(lambda x: np.abs(np.abs(x[1]) - L) < 1e-12 * max(L, 1))
        self.D = dofs.all()
        self.cyt_elems = np.where(labels == 0)[0]

    def solve(self, f, E0=1.0):
        w = 2 * np.pi * f
        A = (self.Ks + 1j * w * self.Ke).tocsr()
        x = np.zeros(self.basis.N, complex)
        zD = self.basis.doflocs[1, self.D]
        x[self.D] = -E0 * zD
        return solve(*condense(A, x=x, D=self.D))

    def field_on_points(self, phi, pts):
        """E = -grad(phi) evaluated by L2-projection of the elementwise
        gradient (restricted to the cytoplasm, so membrane jumps do not
        smear in) followed by interpolation at points (2, N)."""
        if not hasattr(self, "_cyt_basis"):
            cb = Basis(self.mesh, ElementTriP2(), elements=self.cyt_elems)
            self._cyt_basis = cb
            Mc = asm(_mass_axi, cb).tocsr()
            keep = np.unique(cb.element_dofs)
            self._keep = keep
            self._Mc = Mc[keep][:, keep].tocsc()
        cb = self._cyt_basis
        ph = cb.interpolate(phi)
        r = cb.default_parameters()["x"][0]
        from scipy.sparse.linalg import splu
        if not hasattr(self, "_Mlu"):
            self._Mlu = splu(self._Mc)
        out = []
        for comp in (0, 1):
            g = -ph.grad[comp]
            # rhs_i = int g * phi_i * r dx
            rhs = np.zeros(self.basis.N, complex)
            for j in range(cb.Nbfun):
                vals = (g * cb.basis[j][0].value * r * cb.dx).sum(axis=1)
                np.add.at(rhs, cb.element_dofs[j], vals)
            sol = np.zeros(self.basis.N, complex)
            rk = rhs[self._keep]
            sol[self._keep] = self._Mlu.solve(rk.real) + 1j * self._Mlu.solve(rk.imag)
            out.append(sol)
        Pr = fast_probes(self.basis, pts)
        return Pr @ out[0], Pr @ out[1]


def _inside_cyt(geom, pts, margin):
    """True for points inside the cytoplasm at least `margin` from the
    membrane inner surface."""
    from matplotlib.path import Path
    ri, zi = geom["inner"]
    poly = np.column_stack([np.concatenate([ri, [0]]), np.concatenate([zi, [zi[0]]])])
    path = Path(poly)
    inside = path.contains_points(pts.T)
    # distance to inner outline
    dmin = np.full(pts.shape[1], np.inf)
    for k in range(0, len(ri)):
        dmin = np.minimum(dmin, np.hypot(pts[0] - ri[k], pts[1] - zi[k]))
    return inside & (dmin > margin)


def furrow_metrics(fem, freqs, E0=100.0, h=None, margin=None, zwin=None):
    """For each frequency return: mean |E_cyt|/E0 in the cytoplasm,
    max |E|/E0 at the furrow, and max |grad |E|^2| (V^2/m^3) inside the
    cytoplasm within |z| < zwin of the equatorial plane (furrow region),
    excluding a band of width `margin` next to the membrane.
    E0 is RMS (V/m); results are therefore RMS-based."""
    g = fem.geom
    R = g["R"]
    h = h or R / 120
    margin = margin or max(0.25e-6, 4 * g["d_eff"])
    zwin = zwin or 0.5 * R
    rr = np.arange(h / 2, g["zmax"], h)
    zz = np.arange(-g["zmax"], g["zmax"], h)
    Rg, Zg = np.meshgrid(rr, zz, indexing="ij")
    pts = np.vstack([Rg.ravel(), Zg.ravel()])
    ok = _inside_cyt(g, pts, margin)
    okg = ok.reshape(Rg.shape)
    res = []
    for f in freqs:
        phi = fem.solve(f, E0)
        Er, Ez = np.full(pts.shape[1], np.nan, complex), np.full(pts.shape[1], np.nan, complex)
        er, ez = fem.field_on_points(phi, pts[:, ok])
        Er[ok], Ez[ok] = er, ez
        E2 = (np.abs(Er) ** 2 + np.abs(Ez) ** 2).reshape(Rg.shape)
        gr, gz = np.gradient(E2, h, h)
        G = np.hypot(gr, gz)
        # gradient valid only where all stencil neighbours are inside
        valid = okg.copy()
        valid[1:-1, 1:-1] &= okg[2:, 1:-1] & okg[:-2, 1:-1] & okg[1:-1, 2:] & okg[1:-1, :-2]
        valid[[0, -1], :] = False
        valid[:, [0, -1]] = False
        fur = valid & (np.abs(Zg) < zwin)
        Gf = np.where(fur, G, np.nan)
        k = np.nanargmax(Gf)
        Emag = np.sqrt(E2)
        res.append(dict(
            f=f,
            Ecyt_mean=np.nanmean(np.where(okg, Emag, np.nan)) / E0,
            Efurrow_max=np.nanmax(np.where(fur, Emag, np.nan)) / E0,
            gradE2_max=np.nanmax(Gf),
            gradE2_at=(Rg.ravel()[k], Zg.ravel()[k]),
            E2_map=E2 if len(freqs) == 1 else None,
            grid=(Rg, Zg) if len(freqs) == 1 else None,
            valid=okg if len(freqs) == 1 else None,
        ))
    return res


def validate_sphere(p, freqs=(1e4, 1e5, 2e5, 5e5, 1e6, 1e7), d_eff=50e-9):
    """Compare FE |E_cyt|/E0 at the cell centre with the exact formula."""
    from ttf_model import core_field_ratio
    mesh, lab, geom = build_mesh(p["R"], 1.0, d_eff=d_eff)
    fem = CellFEM(mesh, lab, geom, p)
    out = []
    for f in freqs:
        phi = fem.solve(f, 1.0)
        er, ez = fem.field_on_points(phi, np.array([[p["R"] * 0.05], [0.0]]))
        out.append((f, abs(ez[0]), core_field_ratio(2 * np.pi * f, p)))
    return out, mesh.t.shape[1]
