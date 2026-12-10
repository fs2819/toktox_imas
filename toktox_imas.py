#!/usr/bin/env python3
"""Export a TokaMaker+TORAX (TMTX) pulse to IMAS.

Standalone: it reads a ``TokaMaker_TORAX`` instance's in-memory state and needs only
numpy plus ``imas`` (the IMAS-Python package). Nothing here imports the plotting code,
and **nothing here reads gEQDSK files** -- every equilibrium quantity comes from the
live TokaMaker equilibrium objects in ``_state['equil']``.

What IMAS is, in one paragraph
------------------------------
IMAS is ITER's standard data model. Physics quantities live in **IDSs** (Interface Data
Structures) -- ``equilibrium``, ``core_profiles``, ``core_transport``, ``pf_active``,
``wall``, ``summary`` -- whose field names and units are fixed by a versioned **Data
Dictionary** (this writes whatever DD your ``imas`` package defaults to). IMAS-Python
can serialise a set of IDSs to a **single netCDF file**, which is the portable,
self-describing form used here: one ``.nc`` per run, no database, no MDSplus, readable
by any IMAS tool or by plain ``xarray``/``netCDF4``.

Usage::

    from toktox_imas import save_toktox_imas
    tmtx.fly()
    save_toktox_imas(tmtx, "runs/v4c.nc")

or bind it once so it reads as a method, without touching OpenFUSIONToolkit::

    from OpenFUSIONToolkit.TokaMaker.pulse_design import TokaMaker_TORAX
    from toktox_imas import save_toktox_imas
    TokaMaker_TORAX.save_outputs_imas = save_toktox_imas
    tmtx.save_outputs_imas("runs/v4c.nc")

What maps where
---------------
=========================  ==============================================================
IDS                        contents
=========================  ==============================================================
``equilibrium``            per time slice: solve status (convergence.result), Ip, q95/q0, psi axis/boundary, magnetic axis,
                           boundary contour + shape, X-points, strike points, the G-S
                           source profiles (F, FF', p, p') and the flux-surface averages
                           from ``equil.get_fsa()`` -- q, F, <1/R>, <1/R^2>, dV/dpsi,
                           per-surface R_inboard/R_outboard, elongation, triangularity
                           -- plus the **2-D (R,Z) maps**: psi, B_r/B_phi/B_z, j_phi
``core_profiles``          occurrence 0, at the TokaMaker timepoints on psi_N (what the
                           coupling used), and occurrence 1, at every TORAX output time
                           on TORAX's rho_norm. TORAX: Te/Ti/ne/ni, q, pressure, psi(rho), toroidal current
                           density j_phi, parallel conductivity, Z_eff, radial E field;
                           ion[0] the bundled main ion (mass A_i, charge, toroidal
                           rotation, neoclassical poloidal velocity), ion[1:] each
                           impurity species (density, average charge, A, Z); and global
                           Ip/V_loop/li_3/beta and TORAX's volume-averaged Te, ne
``core_transport``         TORAX transport coefficients, one model per channel:
                           turbulent (chi_e, chi_i, D_e), neoclassical, ITG, TEM, ETG
``pf_active``              per-coil current traces **and coil geometry** (one element per
                           mesh region, with turns and the configured current limits)
``wall``                   limiter contour(s) and the conducting structures (vacuum
                           vessel), taken from the TokaMaker mesh
``summary``                TORAX scalars at TORAX's own time resolution -- Q, H98,
                           tau_E, powers, Greenwald fraction, line/volume averages,
                           on-axis values, boundary shape
=========================  ==============================================================

The 2-D maps
------------
Each time slice carries ``profiles_2d[0]`` on a rectangular (R,Z) grid (DD ``grid_type``
index 1), sized by ``n_2d`` and spanning the limiter's bounding box (or ``box_2d``) plus a 2% margin. ``psi`` and the
three field components are sampled from the finite-element solution itself with
``equil.get_field_eval()``, so they are the real high-order solution rather than a
tri-interpolation of the nodal values. ``j_phi`` is reconstructed from the G-S source
profiles, ``j_phi = R p'(psi) + F F'(psi) / (mu0 R)``, and masked to the inside of the
traced boundary so the private-flux region does not pick up a spurious current (checked
against ``equil.calc_jtor_plasma()`` to ~5e-5 relative).

At the default 129x257 all five maps cost about 0.4 s and 0.8 MB per time slice -- so a
150-slice run grows by roughly 120 MB. 129x257 is the coarsest map on which GPEC's Delta' is
converged (within ~1 of 257x513 on the ARC V3A paper pulse); 65x65 is not. Pass ``n_2d=None`` to skip the 2-D block entirely,
or trim ``fields_2d`` to just ``("psi",)`` for a fifth of that.

Unit conversions applied on the way in, all easy to get wrong
------------------------------------------------------------
* **Poloidal flux: Wb/rad -> Wb.** TokaMaker works in Wb/rad ("psi_bounds", get_fsa),
  which is what ``_state['psi_axis_tm']`` and ``psi_lcfs_tm`` store. The IMAS DD
  defines ``psi`` as the full poloidal flux, so everything flux-valued is multiplied
  by 2*pi -- and anything differentiated *with respect to* psi is divided by it
  (``dpressure_dpsi``, ``f_df_dpsi``, ``dvolume_dpsi``).
* **Temperature: keV -> eV.** TMTX and TORAX work in keV; the DD specifies eV.
* **beta: percent -> fraction.** ``equil.get_stats()`` returns ``beta_pol`` and
  ``beta_tor`` in percent; the DD defines both as fractions, so they are divided by 100.
  ``beta_tor_norm`` is *not* rescaled -- the DD's normalised beta is already the usual
  percent-based number, which is what ``get_stats()['beta_n']`` returns.
* **Coil currents: A per winding.** ``pf_active.coil.current.data`` is the DD's
  per-conductor current, which is what ``get_coil_currents()`` returns. TMTX itself
  works in A-turns; multiply by ``coil.element[].turns_with_sign`` to get back there.

TMTX maps every TORAX profile onto normalised poloidal flux (``_psi_N``). That is
written to ``grid.rho_pol_norm`` as ``sqrt(psi_N)``, which is what the DD defines that
coordinate to be, and ``grid.rho_tor_norm`` is TORAX's rho_norm on the same points. TORAX's
psi_norm = 1 is TokaMaker's psi_N = ``last_surface_factor``.

Every IDS's ``code`` carries the OFT version, commit and repository, the TORAX version
(``code.library[0]``), and in ``code.parameters`` the run's ``tmtx_dict`` and ``torax_dict``
as ``save_tmtx_config`` writes them, inside ``<tmtx_config_py>``. Missing values are NaN or
left unset, never 0.

Outside the IDSs
----------------
The L-H threshold powers have no Data Dictionary home (DD 4.1.1 ``summary`` has only the
``h_mode`` flag), so for a ``.nc`` output they go in a separate, non-IMAS netCDF group
``tmtx`` on TORAX's time grid: ``P_LH_martin`` (TORAX ``P_LH``: Martin et al. 2008 with
TORAX's (2/M_eff) isotope factor) and ``P_LH_delabie``. The same group holds TORAX's
toroidal current components ``j_ohmic``, ``j_bootstrap`` and ``j_non_inductive``
(``<j_phi/R>/<1/R>``, on ``time_tm`` x ``psi_norm``): the DD's slots of those names are
parallel currents (``<j.B>/B0``), and only the toroidal total has a home, as
``core_profiles`` ``j_phi``. It also holds TORAX's bundled impurity (``n_impurity_total``,
``Z_impurity_average``, ``A_impurity``, ``n_impurity_bundled``, ``Z_impurity_bundled``),
which its transport equations carry as one species, and the main-ion isotope fractions
``main_ion_fraction_<ion>`` and ``P_fusion`` on TORAX's time grid. The current components
are repeated at full time resolution as ``j_*_tx`` on ``time`` x ``rho_norm``. On
``time_tm`` it holds the coupling diagnostics: ``tm_solved``, the ``flattop`` mask, the
scheduled shape (``target_*``), ``v_loop_tm``, ``coupling_cost`` and every ``err_*``; per
coil, the configured limits ``coil_limit_min/max`` and the rate-limited bounds of each
solve ``coil_bound_min/max`` (A-turns); per loop, ``coupling_cost_mean/max``. IMAS readers ignore the group; read it with ``netCDF4.Dataset(path)['tmtx']`` or ``xarray.open_dataset(path, group='tmtx')``.

What is still not written
-------------------------
The isoflux, X-point and strike-point targets (``pulse_schedule``), and the
ECRH and generic driven-current profiles: per-actuator currents would need a
``core_sources`` IDS. Everything the physics plots in
``pulse_design.py`` draw -- scalars, profiles, coil traces, LCFS evolution, and the R-Z
equilibrium picture -- comes out of this file.
"""

import pathlib

import numpy as np

__all__ = ["save_toktox_imas", "toktox_to_ids", "equil_snapshot"]

_KEV_TO_EV = 1.0e3
_TWO_PI = 2.0 * np.pi
_MU0 = 4.0e-7 * np.pi
_PERCENT = 100.0

# Tracing exactly at the separatrix is singular for a diverted equilibrium, so fall
# through successive inner surfaces -- the same ladder pulse_design.py uses when it
# records lcfs_geo_tm.
_LCFS_PSI_TRY = (1.0, 0.99, 0.98, 0.97)

# 2-D fields written into equilibrium.time_slice.profiles_2d[0]. "b_field" is the three
# components together, since one field_eval call returns all of them.
_FIELDS_2D_ALL = ("psi", "b_field", "j_phi")


def _first_finite(*values):
    """The first finite value, or NaN. Lets a better estimate fall back to a rougher one
    without an unset field swallowing the fallback."""
    for v in values:
        f = _finite(v)
        if np.isfinite(f):
            return f
    return np.nan


def _finite(v, default=np.nan):
    try:
        f = float(v)
    except (TypeError, ValueError):
        return default
    return f if np.isfinite(f) else default


# ---------------------------------------------------------------------------
# Pulling arrays out of TokaMaker_TORAX._state / ._results
# ---------------------------------------------------------------------------

def _column(state, key, n_t):
    """A (n_t,) scalar column from _state, NaN-padded when the run stopped early."""
    v = np.asarray(state.get(key, []), dtype=float).ravel()
    out = np.full(n_t, np.nan)
    k = min(n_t, v.size)
    out[:k] = v[:k]
    return out


def _psi_grid(tmtx, npsi=None):
    """The normalised-poloidal-flux grid every exported profile is sampled on."""
    grid = np.asarray(getattr(tmtx, "_psi_N", np.linspace(0.0, 1.0, 101)), dtype=float)
    if npsi:
        grid = np.linspace(float(grid[0]), float(grid[-1]), int(npsi))
    return grid


def _profile_matrix(store, n_t, grid):
    """{time_index: {'x','y'}} -> (n_t, len(grid)) interpolated onto ``grid``.

    Timepoints the run never filled stay NaN rather than shifting later rows onto the
    wrong time.
    """
    out = np.full((n_t, len(grid)), np.nan)
    if not isinstance(store, dict):
        return out
    for i in range(n_t):
        d = store.get(i)
        if not isinstance(d, dict):
            continue
        x = np.asarray(d.get("x", []), dtype=float).ravel()
        y = np.asarray(d.get("y", []), dtype=float).ravel()
        n = min(x.size, y.size)
        if n < 2:
            continue
        x, y = x[:n], y[:n]
        m = np.isfinite(x) & np.isfinite(y)
        if m.sum() < 2:
            continue
        order = np.argsort(x[m])
        out[i] = np.interp(grid, x[m][order], y[m][order], left=np.nan, right=np.nan)
    return out


# TORAX profiles that TMTX does not keep in _state, read straight off the run's TORAX data
# tree. Species-resolved ones (dim impurity_symbol) come back once per species.
_TX_PROFILES = ("Z_eff", "Z_i", "n_impurity_total", "Z_impurity_average", "A_impurity",
                "n_impurity_bundled", "Z_impurity_bundled", "n_impurity_species",
                "Z_impurity_species", "toroidal_angular_velocity", "poloidal_velocity",
                "radial_electric_field")


def _tx_profiles(tmtx, grid):
    """TORAX profiles absent from _state, as {name or (name, species): (n_t, len(grid))}.

    Sampled exactly as TMTX samples T_e into _state: at each timepoint's sawtooth sample
    time, through TMTX's own rho -> psi_N mapping. Timepoints _state never filled stay NaN.
    """
    from types import SimpleNamespace

    dt = tmtx._data_tree
    times = np.asarray(tmtx._tm_times, dtype=float)
    filled = tmtx._state.get("T_e") or {}
    out = {}
    for name in _TX_PROFILES:
        if not hasattr(dt.profiles, name):
            continue
        var = getattr(dt.profiles, name)
        if "impurity_symbol" in var.dims:
            srcs = {(name, str(s)): var.sel(impurity_symbol=s) for s in var.coords["impurity_symbol"].values}
        else:
            srcs = {name: var}
        for key, da in srcs.items():
            # _extract_tx_profile reads only profiles.<var>, profiles.psi and profiles.psi_norm
            tree = SimpleNamespace(profiles=SimpleNamespace(v=da, psi=dt.profiles.psi, psi_norm=dt.profiles.psi_norm))
            m = np.full((times.size, len(grid)), np.nan)
            for i, t in enumerate(times):
                if i not in filled:
                    continue
                y = tmtx._extract_tx_profile(tree, "v", tmtx._sawtooth_sample_time(dt, t), load_into_state=None)
                m[i] = np.interp(grid, tmtx._psi_N, y)
            out[key] = m
    return out


def _tx_on_rho_norm(var, rho_norm):
    """A TORAX profile as (time, rho_norm). rho_norm is TORAX's widest radial grid (cell
    centres plus axis and edge); face- and cell-grid profiles are interpolated linearly in rho,
    a fixed coordinate in TORAX, holding their end values beyond their own grid."""
    src = next(c for c in ("rho_norm", "rho_face_norm", "rho_cell_norm") if c in var.dims)
    y = var.transpose("time", src).to_numpy()
    if src == "rho_norm":
        return y
    x = var.coords[src].to_numpy()
    return np.stack([np.interp(rho_norm, x, row) for row in y])


def _rho_tor_on_grid(tmtx, grid):
    """rho_tor_norm at each psi_N grid point and TokaMaker timepoint, as (n_t, len(grid)).

    TORAX's radial coordinate is the normalised toroidal-flux radius and it carries psi_norm on
    its face grid, so inverting that map gives rho_tor_norm(psi_N). TORAX's psi_norm = 1 is
    TokaMaker's psi_N = last_surface_factor. Sampled when TMTX sampled T_e (see _tx_profiles).
    """
    dt = tmtx._data_tree
    psi_norm = dt.profiles.psi_norm
    rho_face = psi_norm.coords["rho_face_norm"].to_numpy()
    times = np.asarray(tmtx._tm_times, dtype=float)
    filled = tmtx._state.get("T_e") or {}
    out = np.full((times.size, len(grid)), np.nan)
    for i, t in enumerate(times):
        if i not in filled:
            continue
        pn = psi_norm.sel(time=tmtx._sawtooth_sample_time(dt, t), method="nearest").to_numpy()
        out[i] = np.interp(np.asarray(grid) / tmtx._last_surface_factor, pn, rho_face)
    return out


def _contour(store, i, min_rows=4):
    """The (N,2) point set at one time index, NaN-free, or None.

    ``min_rows`` is 4 for a contour that has to enclose something and 1 for a bare list
    of points (X-point or strike-point targets).
    """
    if not isinstance(store, dict):
        return None
    c = store.get(i)
    if c is None:
        return None
    c = np.asarray(c, dtype=float)
    if c.ndim != 2 or c.shape[0] < min_rows or c.shape[1] < 2:
        return None
    c = c[np.isfinite(c[:, :2]).all(axis=1)]
    return c if c.shape[0] >= min_rows else None


def _resample(series, times):
    """A _results {'x','y'} timeseries onto ``times``; NaN outside its own range."""
    if not isinstance(series, dict):
        return None
    x = np.asarray(series.get("x", []), dtype=float).ravel()
    y = np.asarray(series.get("y", []), dtype=float).ravel()
    n = min(x.size, y.size)
    if n < 1:
        return None
    x, y = x[:n], y[:n]
    m = np.isfinite(x) & np.isfinite(y)
    if m.sum() < 1:
        return None
    if m.sum() == 1:
        return np.full(len(times), float(y[m][0]))
    order = np.argsort(x[m])
    return np.interp(times, x[m][order], y[m][order], left=np.nan, right=np.nan)


def _shape_from_outline(r, z):
    """(R_geo, a, kappa, delta_upper, delta_lower) from a boundary contour."""
    rmax, rmin = float(np.max(r)), float(np.min(r))
    zmax, zmin = float(np.max(z)), float(np.min(z))
    a = 0.5 * (rmax - rmin)
    r_geo = 0.5 * (rmax + rmin)
    if a <= 0:
        return r_geo, a, np.nan, np.nan, np.nan
    kappa = 0.5 * (zmax - zmin) / a
    d_up = (r_geo - float(r[np.argmax(z)])) / a
    d_lo = (r_geo - float(r[np.argmin(z)])) / a
    return r_geo, a, kappa, d_up, d_lo


def _interp_to(x_src, y_src, x_dst, clamp=False):
    """Interpolate onto ``x_dst``, tolerating a descending or unsorted source grid.

    ``clamp`` holds the end values beyond the source range instead of returning NaN.
    Use it for flux-surface averages: ``get_fsa`` pads its grid away from the axis and
    the separatrix because tracing is singular there, so the missing endpoints are a
    sampling artefact, not absent physics -- and leaving them NaN means they get
    zeroed on write, which reads as a real dip to zero at the axis.
    """
    x = np.asarray(x_src, dtype=float).ravel()
    y = np.asarray(y_src, dtype=float).ravel()
    n = min(x.size, y.size)
    if n < 2:
        return np.full(len(x_dst), np.nan)
    x, y = x[:n], y[:n]
    m = np.isfinite(x) & np.isfinite(y)
    if m.sum() < 2:
        return np.full(len(x_dst), np.nan)
    order = np.argsort(x[m])
    xs, ys = x[m][order], y[m][order]
    if clamp:
        return np.interp(x_dst, xs, ys)  # numpy clamps to the end values by default
    return np.interp(x_dst, xs, ys, left=np.nan, right=np.nan)


# ---------------------------------------------------------------------------
# The TokaMaker mesh: limiter, coil and conductor geometry
# ---------------------------------------------------------------------------
# The equilibrium objects in _state['equil'] are snapshots of the solution; the machine
# they were solved on lives on the parent TokaMaker object, reachable either from the
# TMTX instance (``_tm``) or from any equilibrium (``_tMaker``). Note that the limiter is
# *not* an attribute of the equilibrium object, which is why an earlier version of this
# exporter silently wrote no wall IDS at all.

def _polygon_area(r, z):
    """|Shoelace| area of a closed contour."""
    return 0.5 * abs(float(np.dot(r, np.roll(z, -1)) - np.dot(z, np.roll(r, -1))))


def _inside_polygon(rr, zz, poly, max_edges=400):
    """Boolean mask of the points (rr, zz) inside the closed polygon ``poly``.

    Crossing-number ray cast, vectorised over points and looped over edges. The traced
    LCFS can carry thousands of points; at the resolutions used here a few hundred is
    already far finer than the grid, so the polygon is decimated first to keep this a
    small cost rather than a millions-of-comparisons one.
    """
    p = np.asarray(poly, dtype=float)
    if p.ndim != 2 or p.shape[0] < 3:
        return np.ones(rr.shape, dtype=bool)
    if p.shape[0] > max_edges:
        p = p[np.linspace(0, p.shape[0] - 1, max_edges).astype(int)]
    if not np.allclose(p[0], p[-1]):
        p = np.vstack([p, p[:1]])
    inside = np.zeros(rr.shape, dtype=bool)
    r1, z1 = p[:-1, 0], p[:-1, 1]
    r2, z2 = p[1:, 0], p[1:, 1]
    for a_r, a_z, b_r, b_z in zip(r1, z1, r2, z2):
        if a_z == b_z:
            continue
        straddles = (a_z > zz) != (b_z > zz)
        with np.errstate(divide="ignore", invalid="ignore"):
            r_cross = a_r + (zz - a_z) * (b_r - a_r) / (b_z - a_z)
        inside ^= straddles & (rr < r_cross)
    return inside


def _machine(tmtx=None, equils=None):
    """The parent TokaMaker object, from the TMTX instance or any equilibrium."""
    tm = getattr(tmtx, "_tm", None)
    if tm is not None:
        return tm
    for _i, eq in sorted((equils or {}).items()):
        tm = getattr(eq, "_tMaker", None)
        if tm is not None:
            return tm
    return None


def _limiter_contours(tm):
    """Every limiter loop as an (N,2) array. ``lim_contours`` holds them all; older
    objects only carry the longest one in ``lim_contour``."""
    out = []
    for c in (getattr(tm, "lim_contours", None) or []):
        c = np.asarray(c, dtype=float)
        if c.ndim == 2 and c.shape[0] >= 3 and c.shape[1] >= 2:
            out.append(c[:, :2])
    if not out:
        c = getattr(tm, "lim_contour", None)
        if c is not None:
            c = np.asarray(c, dtype=float)
            if c.ndim == 2 and c.shape[0] >= 3 and c.shape[1] >= 2:
                out.append(c[:, :2])
    return out


def _region_loops(tm, reg_id):
    """Every closed boundary loop of one mesh region, largest enclosed area first.

    Coils and conducting structures are mesh regions, not stored shapes, so their outline
    has to come from the triangulation: an edge on the region boundary belongs to exactly
    one of the region's triangles, and those edges chain into closed loops. A solid coil
    gives one loop; an annular vacuum vessel gives two, outer then inner.
    """
    reg = getattr(tm, "reg", None)
    lc = getattr(tm, "lc", None)
    r = getattr(tm, "r", None)
    if reg is None or lc is None or r is None or reg_id is None:
        return []
    mask = np.asarray(reg) == reg_id
    if not mask.any():
        return []
    tris = np.asarray(lc)[mask]
    edges = np.concatenate([tris[:, [0, 1]], tris[:, [1, 2]], tris[:, [2, 0]]])
    keys = np.sort(edges, axis=1)
    _uniq, idx, counts = np.unique(keys, axis=0, return_index=True, return_counts=True)
    border = edges[idx[counts == 1]]
    if border.shape[0] < 3:
        return []
    neighbours = {}
    for a, b in border:
        neighbours.setdefault(int(a), []).append(int(b))
        neighbours.setdefault(int(b), []).append(int(a))
    seen, loops = set(), []
    for start in neighbours:
        if start in seen:
            continue
        loop, node, prev = [start], start, None
        seen.add(start)
        while True:
            step = [n for n in neighbours.get(node, ()) if n != prev and n not in seen]
            if not step:
                break
            prev, node = node, step[0]
            seen.add(node)
            loop.append(node)
        if len(loop) >= 3:
            pts = np.asarray(r)[loop, :2]
            loops.append(np.vstack([pts, pts[:1]]))  # closed
    loops.sort(key=lambda c: _polygon_area(c[:, 0], c[:, 1]), reverse=True)
    return loops


def _region_outline(tm, reg_id):
    """The outer boundary polygon of one mesh region, as an (N,2) array, or None."""
    loops = _region_loops(tm, reg_id)
    return loops[0] if loops else None


def _split_annulus(loops):
    """(outer, inner) when the region is a shell, else (outer, None).

    A second loop that lies *inside* the first is a hole -- the vacuum vessel is an
    annulus, and drawing only its outer loop would fill the machine with metal.
    """
    if len(loops) < 2:
        return (loops[0] if loops else None), None
    outer, cand = loops[0], loops[1]
    if _inside_polygon(cand[:1, 0], cand[:1, 1], outer)[0]:
        return outer, cand
    return outer, None


# ---------------------------------------------------------------------------
# 2-D (R,Z) sampling
# ---------------------------------------------------------------------------

def _rz_grid(tm, n_2d, box=None, pad=0.02):
    """(R, Z) axes for the 2-D maps. ``box`` is None for the limiter's bounding box (the whole
    mesh when there is no limiter), "mesh" for the mesh's, or an explicit (R0, R1, Z0, Z1).

    ``pad`` widens the box by a fraction of its own size. It is not cosmetic: a limited
    plasma sits against the wall, so with the box drawn exactly on the limiter its
    boundary contour lands microns outside the grid and any strict-bounds interpolation
    of the 2-D maps along that contour fails.
    """
    if n_2d is None:
        return None
    nr, nz = (int(n_2d), int(n_2d)) if np.ndim(n_2d) == 0 else (int(n_2d[0]), int(n_2d[1]))
    if nr < 2 or nz < 2:
        return None
    if box is None or box == "mesh":
        lims = _limiter_contours(tm) if (tm is not None and box is None) else []
        box = None
        if lims:
            allpts = np.vstack(lims)
            box = (allpts[:, 0].min(), allpts[:, 0].max(), allpts[:, 1].min(), allpts[:, 1].max())
        elif tm is not None and getattr(tm, "r", None) is not None:
            r = np.asarray(tm.r)
            box = (r[:, 0].min(), r[:, 0].max(), r[:, 1].min(), r[:, 1].max())
        if box is None:
            return None
    r0, r1, z0, z1 = box
    dr, dz = pad * (r1 - r0), pad * (z1 - z0)
    return np.linspace(r0 - dr, r1 + dr, nr), np.linspace(z0 - dz, z1 + dz, nz)


def _sample_2d(equil, r_axis, z_axis, fields, boundary=None, npsi=257):
    """The 2-D maps at one time slice, as {field: (nr, nz) array}, in IMAS units.

    ``psi`` is the full poloidal flux in Wb (TokaMaker's Wb/rad times 2*pi), so it lines
    up with ``psi_axis``/``psi_boundary`` and ``profiles_1d.psi`` in the same file.
    """
    want = set(fields or ())
    out = {}
    rr, zz = np.meshgrid(np.asarray(r_axis, dtype=float),
                         np.asarray(z_axis, dtype=float), indexing="ij")
    pts = np.column_stack([rr.ravel(), zz.ravel()])

    psi_flat = None
    if want & {"psi", "j_phi"}:
        fe = equil.get_field_eval("PSI")
        psi_flat = np.array([fe.eval(pt)[0] for pt in pts])
        if "psi" in want:
            out["psi"] = (psi_flat * _TWO_PI).reshape(rr.shape)

    if "b_field" in want:
        fe = equil.get_field_eval("B")
        b = np.array([fe.eval(pt) for pt in pts])  # (n, 3) = (B_r, B_phi, B_z)
        out["b_field_r"] = b[:, 0].reshape(rr.shape)
        out["b_field_phi"] = b[:, 1].reshape(rr.shape)
        out["b_field_z"] = b[:, 2].reshape(rr.shape)

    if "j_phi" in want and psi_flat is not None:
        # G-S source form, valid wherever the G-S equation holds -- i.e. inside the
        # plasma. Normalised flux alone does not say that: in a diverted equilibrium the
        # private-flux region and the far side of the X-point legs also fall in [0,1], so
        # the traced boundary is what actually defines "inside".
        psi_n_grid = np.asarray(equil.abspsi_to_normalized(psi_flat), dtype=float)
        psi_n, f, fp, _p, pp = equil.get_profiles(psi=np.linspace(1e-8, 1.0 - 1e-8, npsi))
        psi_n = np.asarray(psi_n, dtype=float)
        order = np.argsort(psi_n)
        clipped = np.clip(psi_n_grid, 0.0, 1.0)
        ffp_g = np.interp(clipped, psi_n[order], (np.asarray(f) * np.asarray(fp))[order])
        pp_g = np.interp(clipped, psi_n[order], np.asarray(pp)[order])
        r_flat = pts[:, 0]
        with np.errstate(divide="ignore", invalid="ignore"):
            j = r_flat * pp_g + ffp_g / (_MU0 * np.where(r_flat > 0, r_flat, np.nan))
        inside = (psi_n_grid >= 0.0) & (psi_n_grid <= 1.0) & np.isfinite(j)
        if boundary is not None:
            inside &= _inside_polygon(rr, zz, boundary).ravel()
        out["j_phi"] = np.where(inside, j, 0.0).reshape(rr.shape)
    return out


# ---------------------------------------------------------------------------
# Reading one TokaMaker equilibrium object
# ---------------------------------------------------------------------------

# equil.get_fsa() key -> (IMAS equilibrium.profiles_1d field, psi-power).
# psi_power is the number of times the quantity is differentiated with respect to psi,
# used to convert TokaMaker's Wb/rad basis to the DD's Wb (divide by 2*pi per order).
# F is not taken from here: get_profiles gives it on the full output grid, consistent with
# FF', while this table's values are linearly interpolated from the traced surfaces, which
# leaves kinks in F^2 at every surface.
_FSA_TO_IMAS = [
    ("q", "q", 0),
    ("<1/R>", "gm9", 0),
    ("<1/R^2>", "gm1", 0),
    ("dV/dPsi", "dvolume_dpsi", 1),
    ("R_min", "r_inboard", 0),
    ("R_max", "r_outboard", 0),
]


def _trace_boundary(equil):
    """The LCFS contour as an (N,2) array, stepping inwards until a trace succeeds."""
    for psi in _LCFS_PSI_TRY:
        try:
            surf = equil.trace_surf(psi)
        except Exception:
            continue
        if surf is None:
            continue
        surf = np.asarray(surf, dtype=float)
        if surf.ndim == 2 and surf.shape[0] >= 4 and surf.shape[1] >= 2:
            return surf[:, :2]
    return None


def _fsa_grid(npsi_fsa, psi_pad):
    """Normalised-flux surfaces to trace: uniform over [psi_pad, 1 - psi_pad], plus 16 surfaces clustered
    geometrically towards the edge, where q and the other averages change fastest approaching the separatrix."""
    psi = np.linspace(psi_pad, 1.0 - psi_pad, int(npsi_fsa))
    if psi_pad < 0.05:
        psi = np.union1d(psi, 1.0 - np.geomspace(0.05, psi_pad, 16))
    return psi


def equil_snapshot(equil, grid, npsi_fsa=64, psi_pad=0.02, grid_2d=None, fields_2d=_FIELDS_2D_ALL):
    """Everything this exporter needs from one TokaMaker equilibrium object.

    All 1-D results are returned on ``grid`` (normalised poloidal flux, 0 at the axis
    to 1 at the boundary) and all flux quantities are already converted to full Wb.

    Flux-surface averages come from ``equil.get_fsa()``, which traces each surface once
    and accumulates every average in the same quadrature. It is called on its own grid
    (:func:`_fsa_grid`), padded by ``psi_pad`` from the axis and the separatrix -- tracing
    exactly there is singular -- and interpolated onto ``grid``, holding the end values
    over the padding.

    Args:
        equil: one TokaMaker equilibrium object (a value of ``_state['equil']``).
        grid: normalised poloidal flux points for the 1-D output.
        npsi_fsa: uniformly spaced surfaces traced for the flux-surface averages.
        psi_pad: normalised-flux padding of the traced surfaces from the axis and the
            separatrix. Over the edge padding q is held at its last traced value, so this
            should be the run's own edge (``1 - last_surface_factor``), as TORAX uses.
        grid_2d: ``(R, Z)`` axes for the 2-D maps, or None to skip them.
        fields_2d: which 2-D maps to sample; see ``_FIELDS_2D_ALL``.

    Returns a dict, with any piece the object could not supply simply absent.
    """
    out = {}
    if equil is None:
        return out
    grid = np.asarray(grid, dtype=float)
    # Each block is guarded because a single unconverged timepoint should not abort the
    # export -- but failures are recorded, never swallowed: a silent `except: pass` here
    # would drop every pressure profile in the run without a word.
    errors = out.setdefault("_errors", {})

    # --- G-S source profiles: analytic in psi_norm, safe to sample anywhere ---
    try:
        psi_n, f, fp, p, pp = equil.get_profiles(psi=np.clip(grid, 1e-8, 1.0 - 1e-8))
        psi_n = np.asarray(psi_n, dtype=float)
        out["f"] = _interp_to(psi_n, f, grid, clamp=True)
        # F' and p' are d/dpsi with psi in Wb/rad; the DD wants d/d(Wb).
        out["f_df_dpsi"] = _interp_to(psi_n, np.asarray(f) * np.asarray(fp), grid,
                                      clamp=True) / _TWO_PI
        out["pressure"] = _interp_to(psi_n, p, grid, clamp=True)
        out["dpressure_dpsi"] = _interp_to(psi_n, pp, grid, clamp=True) / _TWO_PI
    except Exception as exc:
        errors["get_profiles"] = f"{type(exc).__name__}: {exc}"

    # --- flux-surface averages ---
    try:
        fsa = equil.get_fsa(psi=_fsa_grid(npsi_fsa, psi_pad))
    except Exception as exc:
        errors["get_fsa"] = f"{type(exc).__name__}: {exc}"
        fsa = None
    if isinstance(fsa, dict):
        src = np.asarray(fsa.get("psi_norm"), dtype=float)
        for key, field, psi_power in _FSA_TO_IMAS:
            if key in fsa:
                v = _interp_to(src, fsa[key], grid, clamp=True)
                out[field] = v / (_TWO_PI ** psi_power)
        # Per-surface shape, from the traced bounding box.
        r_min, r_max = fsa.get("R_min"), fsa.get("R_max")
        z_min, z_max = fsa.get("Z_min"), fsa.get("Z_max")
        if all(v is not None for v in (r_min, r_max, z_min, z_max)):
            a = 0.5 * (np.asarray(r_max) - np.asarray(r_min))
            with np.errstate(divide="ignore", invalid="ignore"):
                kappa = np.where(a > 0, 0.5 * (np.asarray(z_max) - np.asarray(z_min)) / a, np.nan)
                r_geo = 0.5 * (np.asarray(r_max) + np.asarray(r_min))
                d_up = np.where(a > 0, (r_geo - np.asarray(fsa.get("R_at_Zmax", np.nan))) / a, np.nan)
                d_lo = np.where(a > 0, (r_geo - np.asarray(fsa.get("R_at_Zmin", np.nan))) / a, np.nan)
            out["elongation"] = _interp_to(src, kappa, grid, clamp=True)
            out["triangularity_upper"] = _interp_to(src, d_up, grid, clamp=True)
            out["triangularity_lower"] = _interp_to(src, d_lo, grid, clamp=True)
        for key, name in (("psi_axis", "psi_axis"), ("psi_boundary", "psi_boundary")):
            if key in fsa:
                out[name] = _finite(fsa[key]) * _TWO_PI  # Wb/rad -> Wb
        for key, name in (("R_axis", "r_axis"), ("Z_axis", "z_axis")):
            if key in fsa:
                out[name] = _finite(fsa[key])
        if "diverted" in fsa:
            out["diverted"] = bool(fsa["diverted"])
        if "F0" in fsa:
            out["f0"] = _finite(fsa["F0"])

    # --- globals: Ip and the enclosed volume ---
    try:
        ip, centroid, vol, pvol, dflux, tflux, _bp_vol = equil.get_globals()
        out["ip"] = _finite(ip)
        out["volume"] = _finite(vol)
        out["diamagnetic_flux"] = _finite(dflux)
        out["toroidal_flux"] = _finite(tflux)
        if centroid is not None and len(centroid) >= 2:
            out["current_centre"] = (_finite(centroid[0]), _finite(centroid[1]))
    except Exception as exc:
        errors["get_globals"] = f"{type(exc).__name__}: {exc}"

    # --- X-points ---
    try:
        xpts, diverted = equil.get_xpoints()
        out["diverted"] = bool(diverted)
        if xpts is not None:
            xpts = np.asarray(xpts, dtype=float)
            if xpts.ndim == 2 and xpts.shape[1] >= 2:
                out["x_points"] = xpts[np.isfinite(xpts[:, :2]).all(axis=1)][:, :2]
    except Exception as exc:
        errors["get_xpoints"] = f"{type(exc).__name__}: {exc}"

    # --- boundary contour ---
    try:
        surf = _trace_boundary(equil)
        if surf is not None:
            out["boundary"] = surf
            out["area"] = _polygon_area(surf[:, 0], surf[:, 1])
            out["length_pol"] = float(
                np.sum(np.hypot(np.diff(surf[:, 0]), np.diff(surf[:, 1]))))
    except Exception as exc:
        errors["trace_surf"] = f"{type(exc).__name__}: {exc}"

    # --- stats (li, beta, shape) ---
    # li_normalization='iter' is the DD's li_3 (2/(R0 mu0^2 Ip^2) int(Bp^2 dV)) and is
    # also what TMTX itself records, so the two agree. get_stats reports beta_pol and
    # beta_tor in percent; the DD wants fractions. beta_n is already the percent-based
    # normalised beta the DD defines, so it passes through unscaled.
    try:
        stats = equil.get_stats(li_normalization="iter")
        if isinstance(stats, dict):
            for src_key, name, scale in (("l_i", "li_3", 1.0),
                                         ("beta_pol", "beta_pol", 1.0 / _PERCENT),
                                         ("beta_tor", "beta_tor", 1.0 / _PERCENT),
                                         ("beta_n", "beta_tor_norm", 1.0),
                                         ("q_0", "q_axis", 1.0),
                                         ("q_95", "q_95", 1.0),
                                         ("W_MHD", "energy_mhd", 1.0),
                                         ("R_geo", "r_geo", 1.0),
                                         ("a_geo", "a_geo", 1.0),
                                         ("kappa", "kappa", 1.0),
                                         ("kappaU", "kappa_upper", 1.0),
                                         ("kappaL", "kappa_lower", 1.0),
                                         ("delta", "delta", 1.0),
                                         ("deltaU", "delta_upper", 1.0),
                                         ("deltaL", "delta_lower", 1.0)):
                if src_key in stats:
                    out[name] = _finite(stats[src_key]) * scale
    except Exception as exc:
        errors["get_stats"] = f"{type(exc).__name__}: {exc}"

    # --- 2-D maps ---
    if grid_2d is not None and fields_2d:
        try:
            maps = _sample_2d(equil, grid_2d[0], grid_2d[1], fields_2d,
                              boundary=out.get("boundary"))
            if maps:
                out["profiles_2d"] = maps
        except Exception as exc:
            errors["get_field_eval"] = f"{type(exc).__name__}: {exc}"
    return out


# ---------------------------------------------------------------------------
# IDS construction
# ---------------------------------------------------------------------------

def _new_factory():
    try:
        import imas
    except ImportError as exc:  # pragma: no cover
        raise ImportError(
            "Writing IMAS needs the IMAS-Python package: `pip install imas-python`. "
            f"({exc})"
        ) from exc
    return imas, imas.IDSFactory()


def _stamp(ids, comment, homogeneous=1):
    """Fill the ids_properties every IDS must carry to be valid."""
    import datetime

    ids.ids_properties.homogeneous_time = homogeneous
    ids.ids_properties.comment = comment
    ids.ids_properties.creation_date = datetime.datetime.now().isoformat()
    ids.ids_properties.provider = "TokaMaker_TORAX via toktox_imas.py"


def _set(node, name, value):
    """Assign a scalar only when it is finite -- IMAS treats unset as 'not provided',
    which is more honest than storing a NaN that downstream tools will plot."""
    v = _finite(value)
    if np.isfinite(v):
        node[name] = v


def _put_profile(node, name, arr):
    """Assign a 1-D profile when it has any finite content. Points with no value stay NaN:
    a zero would read as real data."""
    if arr is None:
        return
    a = np.asarray(arr, dtype=float)
    if a.size and np.isfinite(a).any():
        node[name] = np.where(np.isfinite(a), a, np.nan)


def _fill_constraints(ts, state, snap, i, xpts_achieved, ip_target):
    """What the solve was asked for next to what it achieved, in the DD's own slots.

    ``constraints`` is nominally for reconstructions from measurements, but its
    measured/reconstructed pairing is exactly the target/achieved pairing a pulse design
    run cares about, so it is used that way here: ``position_measured`` is the shape
    target handed to TokaMaker, ``position_reconstructed`` what came back.
    """
    c = ts.constraints
    _set(c.ip, "measured", ip_target)       # TORAX Ip, the target for the G-S solve
    _set(c.ip, "reconstructed", snap.get("ip"))
    _set(c.diamagnetic_flux, "reconstructed", snap.get("diamagnetic_flux"))

    targets = _contour(state.get("saddle_targets"), i, min_rows=1)
    achieved = np.asarray(xpts_achieved, dtype=float) if xpts_achieved is not None \
        else np.zeros((0, 2))
    if targets is not None and len(targets):
        c.x_point.resize(len(targets))
        for k, (tr, tz) in enumerate(targets[:, :2]):
            node = c.x_point[k]
            node.position_measured.r = float(tr)
            node.position_measured.z = float(tz)
            if len(achieved):
                near = achieved[np.argmin(np.hypot(achieved[:, 0] - tr,
                                                   achieved[:, 1] - tz))]
                node.position_reconstructed.r = float(near[0])
                node.position_reconstructed.z = float(near[1])
    elif len(achieved):
        c.x_point.resize(len(achieved))
        for k, (ar, az) in enumerate(achieved[:, :2]):
            c.x_point[k].position_reconstructed.r = float(ar)
            c.x_point[k].position_reconstructed.z = float(az)

    strike = _contour(state.get("strike_pts"), i, min_rows=1)
    if strike is not None and len(strike):
        c.strike_point.resize(len(strike))
        for k, (sr, sz) in enumerate(strike[:, :2]):
            c.strike_point[k].position_reconstructed.r = float(sr)
            c.strike_point[k].position_reconstructed.z = float(sz)


def _fill_profiles_2d(ts, maps, grid_2d):
    """The (R,Z) maps for one time slice, on the DD's rectangular grid type."""
    if not maps or grid_2d is None:
        return
    ts.profiles_2d.resize(1)
    p2 = ts.profiles_2d[0]
    p2.type.index = 0
    p2.type.name = "total"
    p2.type.description = "Total fields"   # DD equilibrium_profiles_2d_identifier
    # grid_type index 1 is the eqdsk-style rectangular grid: dim1 is R, dim2 is Z, and
    # the r/z position arrays are left empty because they would only repeat the axes.
    p2.grid_type.index = 1
    p2.grid_type.name = "rectangular"
    p2.grid_type.description = "Cylindrical R,Z ala eqdsk (R=dim1, Z=dim2)"
    p2.grid.dim1 = np.asarray(grid_2d[0], dtype=float)
    p2.grid.dim2 = np.asarray(grid_2d[1], dtype=float)
    for name, arr in maps.items():
        a = np.asarray(arr, dtype=float)
        if a.size and np.isfinite(a).any():
            p2[name] = np.where(np.isfinite(a), a, np.nan)


def _build_equilibrium(f, state, times, grid, comment, snaps, r0, b0, solved, grid_2d=None):
    eq = f.new("equilibrium")
    _stamp(eq, comment)
    n_t = len(times)
    eq.time = np.asarray(times, dtype=float)
    eq.vacuum_toroidal_field.r0 = float(r0) if np.isfinite(r0) else 0.0
    eq.vacuum_toroidal_field.b0 = np.asarray(b0, dtype=float)

    # _state fallbacks, used only where the equilibrium object gave nothing.
    cols = {k: _column(state, k, n_t) for k in
            ("Ip_tm", "Ip_tx", "q95_tm", "q0_tm", "psi_axis_tm", "psi_lcfs_tm", "R0_mag",
             "Z", "a", "kappa", "delta", "beta_N_tm", "l_i_tm")}

    eq.time_slice.resize(n_t)
    for i in range(n_t):
        ts = eq.time_slice[i]
        ts.time = float(times[i])
        # Whether the coupling's last TokaMaker loop solved this slice. When it did not, the
        # equilibrium object still holds an earlier loop's solve or the unconverged iterate.
        ts.convergence.result.name = "converged" if solved[i] else "unconverged"
        ts.convergence.result.index = 1 if solved[i] else 10
        ts.convergence.result.description = ("Converged case with plasma" if solved[i]
                                             else "Unconverged case with plasma")
        s = snaps.get(i, {})
        g = ts.global_quantities

        # psi_*_tm are TokaMaker's Wb/rad; the DD wants full Wb.
        _set(g, "ip", s.get("ip", cols["Ip_tm"][i]))
        _set(g, "q_95", s.get("q_95", cols["q95_tm"][i]))
        _set(g, "q_axis", s.get("q_axis", cols["q0_tm"][i]))
        _set(g, "psi_axis", s.get("psi_axis", cols["psi_axis_tm"][i] * _TWO_PI))
        _set(g, "psi_boundary", s.get("psi_boundary", cols["psi_lcfs_tm"][i] * _TWO_PI))
        _set(g, "beta_pol", s.get("beta_pol"))
        _set(g, "beta_tor_norm", s.get("beta_tor_norm", cols["beta_N_tm"][i]))
        _set(g, "beta_tor", s.get("beta_tor"))
        _set(g, "li_3", s.get("li_3", cols["l_i_tm"][i]))
        _set(g, "volume", s.get("volume"))
        _set(g, "area", s.get("area"))
        _set(g, "length_pol", s.get("length_pol"))
        _set(g, "energy_mhd", s.get("energy_mhd"))
        r_axis = s.get("r_axis", cols["R0_mag"][i])
        _set(g.magnetic_axis, "r", r_axis)
        _set(g.magnetic_axis, "z", s.get("z_axis", cols["Z"][i]))
        # B_phi on axis is F(axis)/R_axis; F0 = R*B_phi is a machine constant here.
        f_axis = s.get("f0", np.nan)
        f_prof = s.get("f")
        if not np.isfinite(_finite(f_axis)) and f_prof is not None and len(f_prof):
            f_axis = f_prof[0]
        if np.isfinite(_finite(f_axis)) and np.isfinite(_finite(r_axis)) and _finite(r_axis) > 0:
            _set(g.magnetic_axis, "b_field_phi", _finite(f_axis) / _finite(r_axis))
        cc = s.get("current_centre")
        if cc is not None:
            _set(g.current_centre, "r", cc[0])
            _set(g.current_centre, "z", cc[1])

        outline = s.get("boundary")
        if outline is None:
            outline = _contour(state.get("lcfs_geo_tm") or state.get("lcfs_geo"), i)
        b = ts.boundary
        if outline is not None:
            b.outline.r = outline[:, 0]
            b.outline.z = outline[:, 1]
            r_geo, a, kappa, d_up, d_lo = _shape_from_outline(outline[:, 0], outline[:, 1])
            # get_stats' shape parameters win where they exist: for a diverted plasma it
            # measures the height to the X-point, which the traced contour stops short of.
            _set(b.geometric_axis, "r", _first_finite(s.get("r_geo"), r_geo))
            _set(b.geometric_axis, "z", 0.5 * (outline[:, 1].max() + outline[:, 1].min()))
            _set(b, "minor_radius", _first_finite(s.get("a_geo"), a))
            _set(b, "elongation", _first_finite(s.get("kappa"), kappa))
            _set(b, "triangularity_upper", _first_finite(s.get("delta_upper"), d_up))
            _set(b, "triangularity_lower", _first_finite(s.get("delta_lower"), d_lo))
            _set(b, "triangularity", _first_finite(s.get("delta"), 0.5 * (d_up + d_lo)))
        else:
            _set(b, "minor_radius", cols["a"][i])
            _set(b, "elongation", cols["kappa"][i])
            _set(b, "triangularity", cols["delta"][i])
        _set(b, "psi", s.get("psi_boundary", cols["psi_lcfs_tm"][i] * _TWO_PI))

        # DD 4.x has no boundary_separatrix; field nulls are contour_tree nodes with
        # critical_type 1 (saddle). 0 is a minimum and 2 a maximum.
        xpts = s.get("x_points")
        if xpts is None:
            raw = state.get("x_pts_tm")
            xpts = raw.get(i) if isinstance(raw, dict) else None
            if xpts is not None:
                xpts = np.asarray(xpts, dtype=float)
                xpts = xpts[np.isfinite(xpts[:, :2]).all(axis=1)][:, :2] \
                    if xpts.ndim == 2 and xpts.shape[1] >= 2 else None
        if xpts is not None and len(xpts):
            ts.contour_tree.node.resize(len(xpts))
            for k, (rr, zz) in enumerate(xpts):
                ts.contour_tree.node[k].critical_type = 1
                ts.contour_tree.node[k].r = float(rr)
                ts.contour_tree.node[k].z = float(zz)
        _set(b, "phi", s.get("toroidal_flux"))

        _fill_constraints(ts, state, s, i, xpts, cols["Ip_tx"][i])
        _fill_profiles_2d(ts, s.get("profiles_2d"), grid_2d)

        p1 = ts.profiles_1d
        p1.psi_norm = grid
        psi_ax = s.get("psi_axis", cols["psi_axis_tm"][i] * _TWO_PI)
        psi_bd = s.get("psi_boundary", cols["psi_lcfs_tm"][i] * _TWO_PI)
        if np.isfinite(psi_ax) and np.isfinite(psi_bd):
            p1.psi = psi_ax + grid * (psi_bd - psi_ax)
        for field in ("q", "f", "f_df_dpsi", "pressure", "dpressure_dpsi", "gm1", "gm9",
                      "dvolume_dpsi", "r_inboard", "r_outboard", "elongation",
                      "triangularity_upper", "triangularity_lower"):
            _put_profile(p1, field, s.get(field))
        # Fall back to the profiles TMTX cached when the object could not be read.
        if not s:
            for field, key in (("q", "q_prof_tm"), ("pressure", "p_prof_tm"),
                               ("dpressure_dpsi", "pp_prof"), ("f_df_dpsi", "ffp_prof")):
                store = state.get(key)
                if store:
                    _put_profile(p1, field, _profile_matrix(store, n_t, grid)[i])
    return eq


def _build_core_profiles(f, state, results, times, grid, comment, tx, a_i, rho_tor, vol_avg):
    """``tx`` is :func:`_tx_profiles`; ``a_i`` the main-ion mass (amu) at each timepoint;
    ``rho_tor`` (n_t, len(grid)) is :func:`_rho_tor_on_grid`; ``vol_avg`` maps a
    global_quantities name to TORAX's own volume average at each timepoint."""
    cp = f.new("core_profiles")
    _stamp(cp, comment)
    n_t = len(times)
    cp.time = np.asarray(times, dtype=float)
    rho_pol = np.sqrt(np.clip(grid, 0.0, None))

    mats = dict(tx)
    for key in ("T_e", "T_i", "n_e", "n_i", "q_prof_tx", "p_prof_tx", "j_tot",
                "eta_prof", "psi_tx"):
        if state.get(key):
            mats[key] = _profile_matrix(state[key], n_t, grid)
    species = sorted(k[1] for k in tx if isinstance(k, tuple) and k[0] == "n_impurity_species")
    if species:
        from torax._src.constants import ION_PROPERTIES_DICT

    cp.profiles_1d.resize(n_t)
    for i in range(n_t):
        p = cp.profiles_1d[i]
        p.time = float(times[i])
        p.grid.rho_pol_norm = rho_pol
        if np.isfinite(rho_tor[i]).any():
            p.grid.rho_tor_norm = rho_tor[i]
        # TORAX's own psi, so the TORAX and TokaMaker flux ladders can be compared
        # directly. TMTX stores it in TokaMaker's Wb/rad basis; the DD wants Wb.
        psi_tx = mats.get("psi_tx")
        if psi_tx is not None and np.isfinite(psi_tx[i]).any():
            p.grid.psi = psi_tx[i] * _TWO_PI

        def put(node, name, key, scale=1.0):
            m = mats.get(key)
            if m is not None and np.isfinite(m[i]).any():
                node[name] = m[i] * scale

        # IMAS specifies temperature in eV; TMTX/TORAX carry keV.
        put(p.electrons, "temperature", "T_e", _KEV_TO_EV)
        put(p.electrons, "density", "n_e")
        put(p, "zeff", "Z_eff")
        put(p.e_field, "radial", "radial_electric_field")
        if "T_i" in mats or "n_i" in mats:
            # ion[0] is TORAX's bundled main ion (D/T/H mix, fractions in the tmtx group);
            # ion[1:] are the impurity species, which TORAX takes to be at T_i.
            p.ion.resize(1 + len(species))
            p.ion[0].name = "DT"
            put(p.ion[0], "temperature", "T_i", _KEV_TO_EV)
            put(p.ion[0], "density", "n_i")
            put(p.ion[0], "z_ion_1d", "Z_i")
            put(p.ion[0], "rotation_frequency_tor", "toroidal_angular_velocity")
            put(p.ion[0].velocity, "poloidal", "poloidal_velocity")
            if np.isfinite(a_i[i]):
                p.ion[0].element.resize(1)
                p.ion[0].element[0].a = float(a_i[i])
                p.ion[0].element[0].z_n = 1.0
            for k, s in enumerate(species):
                ion = p.ion[1 + k]
                ion.name = s
                put(ion, "temperature", "T_i", _KEV_TO_EV)
                put(ion, "density", ("n_impurity_species", s))
                put(ion, "z_ion_1d", ("Z_impurity_species", s))
                props = ION_PROPERTIES_DICT[s]
                ion.element.resize(1)
                ion.element[0].a = props.A
                ion.element[0].z_n = props.Z
            if "T_i" in mats and np.isfinite(mats["T_i"][i]).any():
                p.t_i_average = mats["T_i"][i] * _KEV_TO_EV
        put(p, "q", "q_prof_tx")
        put(p, "pressure_thermal", "p_prof_tx")
        # TORAX j_total is <j_phi/R>/<1/R> (Felici 2011 eq. 6.20), the DD's j_phi. The
        # DD's j_total/j_ohmic/j_bootstrap/j_non_inductive are parallel (<j.B>/B0), so
        # TORAX's toroidal components go in the non-IMAS tmtx group instead.
        put(p, "j_phi", "j_tot")
        eta = mats.get("eta_prof")
        if eta is not None and np.isfinite(eta[i]).any():
            with np.errstate(divide="ignore", invalid="ignore"):
                sigma = np.where(eta[i] > 0, 1.0 / eta[i], np.nan)
            p.conductivity_parallel = sigma

    g = cp.global_quantities
    for name, key in (("ip", "Ip_tx"), ("v_loop", "vloop_tx"), ("li_3", "l_i_tx"),
                      ("beta_tor_norm", "beta_N_tx"), ("beta_pol", "beta_pol"),
                      ("current_non_inductive", "Ip_ni_tx")):
        arr = _column(state, key, n_t)
        if np.isfinite(arr).any():
            g[name] = arr
    for name, arr in vol_avg.items():
        if arr is not None and np.isfinite(arr).any():
            g[name] = arr
    return cp


def _build_core_profiles_tx(f, dt, last_surface_factor, comment):
    """core_profiles occurrence 1: TORAX's profiles at every TORAX output time.

    Occurrence 0 holds what TMTX sampled at each TokaMaker timepoint, the profiles the coupling
    used. This one is the full time resolution, for playback and for whatever happens between
    equilibria (sawteeth, transients). It sits on TORAX's own grid, rho_norm, which is
    rho_tor_norm; rho_pol_norm and psi are given at each time. As in occurrence 0, rho_pol_norm
    is sqrt of TokaMaker's psi_N, which is TORAX's psi_norm times last_surface_factor, and psi
    carries TokaMaker's sign (minus TORAX's COCOS 11 psi; see TMTX _tx_update).
    """
    prof = dt.profiles
    rho = dt["rho_norm"].to_numpy()
    times = prof.T_e.coords["time"].to_numpy().astype(float)
    m = {name: _tx_on_rho_norm(getattr(prof, name), rho)
         for name in ("T_e", "T_i", "n_e", "n_i", "psi", "psi_norm", "q", "pressure_thermal_total",
                      "j_toroidal_total", "sigma_parallel", "Z_eff")
         if hasattr(prof, name)}
    rho_pol = np.sqrt(np.clip(m["psi_norm"], 0.0, None) * last_surface_factor)

    cp = f.new("core_profiles")
    _stamp(cp, comment)
    cp.time = times
    cp.profiles_1d.resize(times.size)
    for i, t in enumerate(times):
        p = cp.profiles_1d[i]
        p.time = float(t)
        p.grid.rho_tor_norm = rho
        p.grid.rho_pol_norm = rho_pol[i]
        p.grid.psi = -m["psi"][i]
        p.electrons.temperature = m["T_e"][i] * _KEV_TO_EV
        p.electrons.density = m["n_e"][i]
        p.t_i_average = m["T_i"][i] * _KEV_TO_EV
        p.ion.resize(1)
        p.ion[0].name = "DT"   # TORAX's bundled main ion, as ion[0] of occurrence 0
        p.ion[0].temperature = m["T_i"][i] * _KEV_TO_EV
        p.ion[0].density = m["n_i"][i]
        p.q = m["q"][i]
        p.pressure_thermal = m["pressure_thermal_total"][i]
        p.j_phi = m["j_toroidal_total"][i]   # <j_phi/R>/<1/R>, as in occurrence 0
        p.conductivity_parallel = m["sigma_parallel"][i]
        if "Z_eff" in m:
            p.zeff = m["Z_eff"][i]
    return cp


# TORAX transport channel -> (IMAS core_transport model identifier, index, keys).
# Index 5 is "neoclassical" and 6 "anomalous" in the DD's core_transport_identifier
# table; the mode-resolved channels are all turbulent, so they share index 6 and are
# told apart by name.
_TRANSPORT_MODELS = [
    ("anomalous", 6, "TORAX turbulent transport (total), as run by TokaMaker_TORAX",
     {"chi_e": "chi_turb_e", "chi_i": "chi_turb_i", "d_e": "D_turb_e"}),
    ("neoclassical", 5, "TORAX neoclassical transport",
     {"chi_e": "chi_neo_e", "chi_i": "chi_neo_i", "d_e": "D_neo_e"}),
    ("anomalous_itg", 6, "TORAX turbulent transport, ITG branch",
     {"chi_e": "chi_itg_e", "chi_i": "chi_itg_i", "d_e": "D_itg_e"}),
    ("anomalous_tem", 6, "TORAX turbulent transport, TEM branch",
     {"chi_e": "chi_tem_e", "chi_i": "chi_tem_i", "d_e": "D_tem_e"}),
    ("anomalous_etg", 6, "TORAX turbulent transport, ETG branch",
     {"chi_e": "chi_etg_e"}),
]


def _build_core_transport(f, state, times, grid, comment):
    """One core_transport model per TORAX transport channel that the run recorded."""
    present = [(name, index, desc, {k: v for k, v in chans.items() if state.get(v)})
               for name, index, desc, chans in _TRANSPORT_MODELS]
    present = [m for m in present if m[3]]
    if not present:
        return None
    ct = f.new("core_transport")
    _stamp(ct, comment)
    n_t = len(times)
    ct.time = np.asarray(times, dtype=float)
    rho_pol = np.sqrt(np.clip(grid, 0.0, None))
    mats = {key: _profile_matrix(state[key], n_t, grid)
            for _n, _i, _d, chans in present for key in chans.values()}

    ct.model.resize(len(present))
    for k, (name, index, desc, chans) in enumerate(present):
        model = ct.model[k]
        model.identifier.name = name
        model.identifier.index = index
        model.identifier.description = desc
        model.profiles_1d.resize(n_t)
        for i in range(n_t):
            m = model.profiles_1d[i]
            m.time = float(times[i])
            m.grid_d.rho_pol_norm = rho_pol
            for channel, key in chans.items():
                row = mats[key][i]
                if not np.isfinite(row).any():
                    continue
                vals = row
                if channel == "chi_e":
                    m.electrons.energy.d = vals
                elif channel == "d_e":
                    m.electrons.particles.d = vals
                elif channel == "chi_i":
                    m.ion.resize(1)
                    m.ion[0].energy.d = vals
    return ct


def _build_pf_active(f, tm, equils, times, comment, coil_bounds=None):
    """Coil current traces plus the coil geometry they act through.

    The DD's ``coil.current.data`` is the current in one winding, which is exactly what
    ``get_coil_currents()`` returns; ``element[].turns_with_sign`` carries the turns, so
    the A-turns TMTX works in are ``current.data * turns_with_sign`` summed over
    elements. Each element is one mesh region of the coil set, outlined from the
    triangulation.
    """
    n_t = len(times)
    names, cur = [], None
    for i in range(n_t):
        e = equils.get(i)
        if e is None:
            continue
        try:
            coils, _ = e.get_coil_currents()
        except Exception:
            continue
        if not isinstance(coils, dict) or not coils:
            continue
        if not names:
            names = sorted(coils)
            cur = np.full((len(names), n_t), np.nan)
        for k, nm in enumerate(names):
            if nm in coils:
                cur[k, i] = float(coils[nm])
    if not names:
        return None
    pf = f.new("pf_active")
    _stamp(pf, comment)
    pf.time = np.asarray(times, dtype=float)
    pf.coil.resize(len(names))
    coil_sets = getattr(tm, "coil_sets", None) or {}
    for k, nm in enumerate(names):
        coil = pf.coil[k]
        coil.name = nm
        coil.current.data = cur[k]
        info = coil_sets.get(nm, {})
        subs = info.get("sub_coils") or []
        elements = [(sub.get("name", nm), float(sub.get("nturns", 1.0)),
                     _region_outline(tm, sub.get("reg_id")) if tm is not None else None)
                    for sub in subs]
        elements = [(en, et, eo) for en, et, eo in elements if eo is not None or et]
        if elements:
            coil.element.resize(len(elements))
            for j, (el_name, turns, outline) in enumerate(elements):
                el = coil.element[j]
                el.name = str(el_name)
                el.turns_with_sign = turns
                if outline is not None:
                    el.geometry.geometry_type = 1  # outline
                    el.geometry.outline.r = outline[:, 0]
                    el.geometry.outline.z = outline[:, 1]
                    el.area = _polygon_area(outline[:, 0], outline[:, 1])
        # The bound TMTX enforced during the solve. TMTX states it on the A-turns total,
        # while the DD's limit is per winding, so it is divided back down by the net
        # turns. current_limit_max is a table over (b_field_max, temperature); this is a
        # single design bound with no such dependence, so it goes in as a 1x1 table with
        # both coordinates left at zero to mark them as unused rather than measured.
        bound = (coil_bounds or {}).get(nm)
        net_turns = float(info.get("net_turns", 1.0)) or 1.0
        if bound is not None and len(bound) == 2:
            lim = max(abs(_finite(bound[0], 0.0)), abs(_finite(bound[1], 0.0)))
            if np.isfinite(lim) and lim > 0:
                coil.b_field_max = np.zeros(1)
                coil.temperature = np.zeros(1)
                coil.current_limit_max = np.full((1, 1), lim / net_turns)
    return pf


def _build_wall(f, tm, comment):
    """Limiter contour(s) and the conducting structures, straight off the mesh.

    Every R-Z plot in ``pulse_design.py`` draws these, and they are what makes an
    exported equilibrium readable as a machine rather than a floating flux map.
    """
    if tm is None:
        return None
    limiters = _limiter_contours(tm)
    cond_dict = getattr(tm, "_cond_dict", None) or {}
    vessels = []
    for name, reg in cond_dict.items():
        outer, inner = _split_annulus(_region_loops(tm, reg.get("reg_id")))
        if outer is not None:
            vessels.append((name, outer, inner, _finite(reg.get("eta"))))
    if not limiters and not vessels:
        return None
    w = f.new("wall")
    _stamp(w, comment, homogeneous=2)  # the machine is time-independent
    w.description_2d.resize(1)
    d2 = w.description_2d[0]
    if limiters:
        d2.limiter.unit.resize(len(limiters))
        for k, c in enumerate(limiters):
            d2.limiter.unit[k].name = "limiter" if len(limiters) == 1 else f"limiter_{k}"
            d2.limiter.unit[k].outline.r = c[:, 0]
            d2.limiter.unit[k].outline.z = c[:, 1]
    if vessels:
        d2.vessel.unit.resize(len(vessels))
        for k, (name, outer, inner, eta) in enumerate(vessels):
            unit = d2.vessel.unit[k]
            unit.name = str(name)
            if inner is not None:
                # A shell, so it goes in as an annulus: writing only the outer loop as a
                # filled element would bury the plasma under the vessel.
                unit.annular.outline_outer.r = outer[:, 0]
                unit.annular.outline_outer.z = outer[:, 1]
                unit.annular.outline_inner.r = inner[:, 0]
                unit.annular.outline_inner.z = inner[:, 1]
                _set(unit.annular, "resistivity", eta)
            else:
                unit.element.resize(1)
                unit.element[0].name = str(name)
                unit.element[0].outline.r = outer[:, 0]
                unit.element[0].outline.z = outer[:, 1]
                _set(unit.element[0], "resistivity", eta)
    return w


# TORAX trace -> summary field. The key is looked up in ``_results`` first and then in
# the raw TORAX data tree, so scalars TMTX post-processes and scalars it merely passes
# through both land in the same place. Paths are relative to the summary IDS and always
# end at a node with a ``.value``. These stay on TORAX's own time grid, which is much
# finer than tm_times.
_SUMMARY_MAP = [
    # (source key, summary path, scale)
    ("Ip", "global_quantities.ip", 1.0),
    ("I_ni", "global_quantities.current_non_inductive", 1.0),
    ("v_loop_lcfs", "global_quantities.v_loop", 1.0),
    ("li3", "global_quantities.li_3", 1.0),
    ("beta_pol", "global_quantities.beta_pol", 1.0),
    ("beta_N", "global_quantities.beta_tor_norm", 1.0),
    ("q95", "global_quantities.q_95", 1.0),
    ("Q", "global_quantities.fusion_gain", 1.0),
    ("H98", "global_quantities.h_98", 1.0),
    ("tau_E", "global_quantities.tau_energy", 1.0),
    ("W_thermal", "global_quantities.energy_thermal", 1.0),
    ("E_fusion", "global_quantities.fusion_fluence", 1.0),
    ("f_GW", "global_quantities.greenwald_fraction", 1.0),
    ("P_ohmic_e", "global_quantities.power_ohm", 1.0),
    ("P_SOL_total", "global_quantities.power_loss", 1.0),
    ("P_aux_total", "heating_current_drive.power_additional", 1.0),
    ("P_alpha_total", "fusion.power", 1.0),
    ("n_e_line_avg", "line_average.n_e", 1.0),
    ("n_i_line_avg", "line_average.n_i_total", 1.0),
    ("n_e_volume_avg", "volume_average.n_e", 1.0),
    ("T_e_volume_avg", "volume_average.t_e", _KEV_TO_EV),
    ("T_i_volume_avg", "volume_average.t_i_average", _KEV_TO_EV),
    ("n_e_core", "local.magnetic_axis.n_e", 1.0),
    ("n_i_core", "local.magnetic_axis.n_i_total", 1.0),
    ("T_e_core", "local.magnetic_axis.t_e", _KEV_TO_EV),
    ("T_i_core", "local.magnetic_axis.t_i_average", _KEV_TO_EV),
    ("R_major", "boundary.geometric_axis_r", 1.0),
    ("a_minor", "boundary.minor_radius", 1.0),
]


def _tx_series(tmtx, name):
    """A raw TORAX scalar as an ``{'x','y'}`` series, or None.

    ``_results`` only carries the scalars TMTX chose to post-process; the rest are still
    on the run's TORAX data tree, which is where the pulse_design plots read them from.
    """
    dt = getattr(tmtx, "_data_tree", None)
    scalars = getattr(dt, "scalars", None) if dt is not None else None
    if scalars is None or not hasattr(scalars, name):
        return None
    try:
        var = getattr(scalars, name)
        return {"x": np.asarray(var.coords["time"].values, dtype=float).ravel(),
                "y": np.asarray(var.to_numpy(), dtype=float).ravel()}
    except Exception:
        return None


def _summary_node(s, path):
    """Walk a dotted summary path, e.g. 'local.magnetic_axis.t_e'."""
    node = s
    for part in path.split("."):
        node = node[part]
    return node


def _put_summary(s, path, values):
    """Assign a time trace to ``<path>.value``; False when the DD has no such node."""
    try:
        _summary_node(s, path).value = np.asarray(values, dtype=float)
        return True
    except (AttributeError, KeyError, TypeError):
        return False


def _build_summary(f, tmtx, results, comment, r0, b0_scalar):
    series = {k: v for k, v in results.items()
              if isinstance(v, dict) and "x" in v and "y" in v}
    if not series:
        return None
    base_key = max(series, key=lambda k: np.asarray(series[k]["x"], dtype=float).size)
    t = np.asarray(series[base_key]["x"], dtype=float).ravel()
    if t.size < 2:
        return None
    s = f.new("summary")
    _stamp(s, comment)
    s.time = t

    def trace(key):
        """The named trace resampled onto ``t``, from _results or the TORAX data tree."""
        src = results.get(key)
        if not (isinstance(src, dict) and "x" in src and "y" in src):
            src = _tx_series(tmtx, key)
        y = _resample(src, t)
        return y if (y is not None and np.isfinite(y).any()) else None

    written = 0
    for key, path, scale in _SUMMARY_MAP:
        y = trace(key)
        if y is not None and _put_summary(s, path, y * scale):
            written += 1

    # Total radiated power: TORAX reports each radiation sink separately (P_radiation_e is
    # impurity line radiation only), so sum whichever of them the run had switched on.
    # Magnitudes: TMTX's _results carries P_radiation_e as a positive loss while the TORAX
    # data tree carries the other sinks as negative sources.
    p_rad = [np.abs(y) for y in (trace(k) for k in ("P_radiation_e", "P_bremsstrahlung_e", "P_cyclotron_radiation_e"))
             if y is not None]
    if p_rad and _put_summary(s, "global_quantities.power_radiated", np.sum(p_rad, axis=0)):
        written += 1

    # The DD's fusion.power is the power coupled to the plasma, i.e. the alpha power; the rest
    # of TORAX's P_fusion leaves as neutrons.
    p_fus, p_alpha = trace("P_fusion"), trace("P_alpha_total")
    if p_fus is not None and p_alpha is not None:
        written += _put_summary(s, "fusion.neutron_power_total", p_fus - p_alpha)

    # Current decomposition: TORAX reports the bootstrap fraction, the DD wants the
    # current itself, and the ohmic current is what the transformer still has to drive.
    ip = trace("Ip")
    if ip is not None:
        f_bs = trace("f_bootstrap")
        if f_bs is not None:
            written += _put_summary(s, "global_quantities.current_bootstrap", f_bs * ip)
        i_ni = trace("I_ni")
        if i_ni is not None:
            written += _put_summary(s, "global_quantities.current_ohm", ip - i_ni)

    # r0/b0 are 0-D in summary (machine constants) while the rest are time traces, so
    # let the DD's own rank decide the shape rather than assuming.
    b0_trace = trace("B0")
    for field, val, series_val in (("r0", r0, None), ("b0", b0_scalar, b0_trace)):
        if not np.isfinite(val) and series_val is None:
            continue
        try:
            node = s.global_quantities[field].value
            ndim = getattr(node.metadata, "ndim", 0)
            if ndim == 0:
                s.global_quantities[field].value = float(val)
            elif series_val is not None:
                s.global_quantities[field].value = series_val
            else:
                s.global_quantities[field].value = np.full(t.size, float(val))
        except (AttributeError, KeyError, TypeError):
            continue
    return s if written else None


# TORAX trace -> variable in the non-IMAS ``tmtx`` group: (TORAX name, written name, units, description)
_TMTX_GROUP_SCALARS = [
    ("P_LH_martin", "P_LH_martin", "W", "L-H threshold power, Martin et al. 2008 scaling with TORAX's (2/M_eff) isotope factor"),
    ("P_LH_delabie", "P_LH_delabie", "W", "L-H threshold power, Delabie et al. 2026 scaling"),
    ("P_fusion", "P_fusion", "W", "Total fusion power, alpha plus neutron (TORAX P_fusion); "
                                  "summary fusion.power is the alpha part"),
]

# TMTX state profile -> variable in the ``tmtx`` group: (state key, written name, description).
# TORAX's current components are toroidal, <j_phi/R>/<1/R>, while the DD's matching
# core_profiles slots are parallel, <j.B>/B0. The toroidal total is core_profiles j_phi.
_TMTX_GROUP_PROFILES = [
    ("j_ohmic", "j_ohmic", "Ohmic toroidal current density <j_phi/R>/<1/R> (TORAX j_ohmic)"),
    ("j_bootstrap", "j_bootstrap", "Bootstrap toroidal current density <j_phi/R>/<1/R> (TORAX j_bootstrap)"),
    ("j_ni", "j_non_inductive", "Non-inductive (incl. bootstrap) toroidal current density "
                                "<j_phi/R>/<1/R> (TORAX j_non_inductive)"),
]

# The same components at TORAX's full time resolution, on its rho_norm grid as core_profiles
# occurrence 1: (TORAX name, written name)
_TMTX_GROUP_TX_CURRENTS = [
    ("j_toroidal_ohmic", "j_ohmic_tx"),
    ("j_toroidal_bootstrap", "j_bootstrap_tx"),
    ("j_toroidal_non_inductive", "j_non_inductive_tx"),
    ("j_toroidal_external", "j_external_tx"),
]

# TORAX's bundled impurity: the single effective species its transport equations carry, which
# the DD's per-species core_profiles ions cannot hold. (TORAX name, units, description)
_TMTX_GROUP_TX_PROFILES = [
    ("n_impurity_total", "m^-3", "Total impurity density, all species (TORAX n_impurity_total)"),
    ("Z_impurity_average", "", "Density-weighted average impurity charge (TORAX Z_impurity_average)"),
    ("A_impurity", "amu", "Average impurity mass (TORAX A_impurity)"),
    ("n_impurity_bundled", "m^-3", "Bundled impurity density that preserves Z_eff and n_e (TORAX n_impurity_bundled)"),
    ("Z_impurity_bundled", "", "Charge of the bundled impurity (TORAX Z_impurity_bundled)"),
]

# TMTX per-timepoint state with no DD home: (state key, written name, units, description).
# The shape targets are what pulse_design's movie frames print; the equilibrium IDS holds the
# shape TokaMaker achieved.
_TMTX_GROUP_TM_SERIES = [
    ("a", "target_minor_radius", "m", "Scheduled minor radius (TMTX state a)"),
    ("kappa", "target_elongation", "", "Scheduled elongation (TMTX state kappa)"),
    ("delta", "target_triangularity", "", "Scheduled triangularity (TMTX state delta)"),
    ("vloop_tm", "v_loop_tm", "V", "Loop voltage from TokaMaker's flux evolution (TMTX state vloop_tm)"),
    ("coupling_cost", "coupling_cost", "", "Coupling-convergence cost of the last loop (TMTX state coupling_cost)"),
]


def _final_loop(tmtx):
    """The last coupling loop that solved any TokaMaker slice, as TMTX itself takes it."""
    return max((k[0] for k in tmtx._tm_stats), default=tmtx._current_loop)


def _write_tmtx_group(tmtx, path, grid):
    """Append TMTX/TORAX outputs with no DD home to a non-IMAS ``tmtx`` group of a written .nc."""
    import netCDF4

    dt = tmtx._data_tree
    series = {out: (_tx_series(tmtx, name), units, doc) for name, out, units, doc in _TMTX_GROUP_SCALARS}
    # Main-ion mix (TORAX bundles it into core_profiles ion[0]), one trace per isotope
    fr = getattr(dt.scalars, "main_ion_fractions", None)
    if fr is not None:
        for ion in fr.coords["main_ion"].values:
            series[f"main_ion_fraction_{ion}"] = (
                {"x": fr.coords["time"].values, "y": fr.sel(main_ion=ion).to_numpy()}, "",
                f"Fraction of the main-ion density that is {ion} (TORAX main_ion_fractions)")
    series = {out: v for out, v in series.items() if v[0] is not None}
    t_tx = dt.profiles.T_e.coords["time"].to_numpy().astype(float)
    rho = dt["rho_norm"].to_numpy()
    tx_currents = {out: _tx_on_rho_norm(getattr(dt.profiles, name), rho)
                   for name, out in _TMTX_GROUP_TX_CURRENTS if hasattr(dt.profiles, name)}

    times = np.asarray(tmtx._tm_times, dtype=float)
    n_t = times.size
    profiles = {out: (_profile_matrix(tmtx._state.get(key), n_t, grid), "A/m^2", doc)
                for key, out, doc in _TMTX_GROUP_PROFILES}
    tx = _tx_profiles(tmtx, grid)
    profiles.update({name: (tx[name], units, doc) for name, units, doc in _TMTX_GROUP_TX_PROFILES if name in tx})
    profiles = {out: v for out, v in profiles.items() if np.isfinite(v[0]).any()}

    loop = _final_loop(tmtx)
    tm_series = {
        "tm_solved": (np.array([(loop, i) in tmtx._tm_stats for i in range(n_t)], dtype="i1"), "",
                      f"1 where the last TokaMaker loop ({loop}) solved this timepoint, as in "
                      "equilibrium time_slice convergence.result"),
        "flattop": (np.asarray(tmtx._flattop, dtype="i1"), "", "1 inside the flattop window (TMTX _flattop)"),
    }
    for key, out, units, doc in _TMTX_GROUP_TM_SERIES:
        tm_series[out] = (_column(tmtx._state, key, n_t), units, doc)
    for key in sorted(k for k in tmtx._state if k.startswith("err_")):
        tm_series[key] = (_column(tmtx._state, key, n_t), "",
                          f"TokaMaker vs TORAX mismatch at the last loop (TMTX state {key})")

    # Coil bounds in A-turns: the configured limit, and the per-solve box the rate limiter
    # applied in the last loop (the "tunnel"; NaN where no rate limit was active)
    static = getattr(tmtx, "_coil_bounds_global", None) or {}   # unset when bounds were never configured
    history = tmtx._coil_bounds_history
    coils = sorted(set(static) | {c for b in history.values() for c in b})
    tunnel = np.full((2, n_t, len(coils)), np.nan)
    for i, bounds in history.items():
        for k, c in enumerate(coils):
            if c in bounds:
                tunnel[:, i, k] = bounds[c]
    cost = tmtx._coupling_cost_history

    with netCDF4.Dataset(str(path), "a") as ds:
        g = ds.createGroup("tmtx")
        g.description = ("Non-IMAS TokaMaker+TORAX outputs with no Data Dictionary home. "
                         "Scalars and *_tx profiles are on TORAX's time grid (time, = core_profiles "
                         "occurrence 1 time) and rho_norm; the rest are on the TokaMaker_TORAX "
                         "timepoints (time_tm, = core_profiles occurrence 0 time) and normalised "
                         "poloidal flux (psi_norm).")
        g.final_loop = int(loop)

        g.createDimension("time", t_tx.size)
        tv = g.createVariable("time", "f8", ("time",))
        tv[:] = t_tx
        tv.units = "s"
        for out, (src, units, doc) in series.items():
            v = g.createVariable(out, "f8", ("time",))
            v[:] = _resample(src, t_tx)
            v.units = units
            v.description = doc
        g.createDimension("rho_norm", rho.size)
        rv = g.createVariable("rho_norm", "f8", ("rho_norm",))
        rv[:] = rho
        rv.description = "TORAX rho_norm, = rho_tor_norm"
        for out, m in tx_currents.items():
            v = g.createVariable(out, "f8", ("time", "rho_norm"))
            v[:] = m
            v.units = "A/m^2"
            v.description = f"{out[:-3]} toroidal current density <j_phi/R>/<1/R> at every TORAX time"

        g.createDimension("time_tm", n_t)
        g.createDimension("psi_norm", grid.size)
        tv = g.createVariable("time_tm", "f8", ("time_tm",))
        tv[:] = times
        tv.units = "s"
        pv = g.createVariable("psi_norm", "f8", ("psi_norm",))
        pv[:] = grid
        pv.description = "Normalised poloidal flux; core_profiles grid.rho_pol_norm is sqrt(psi_norm)"
        # Timepoints the run never filled stay NaN, as in _profile_matrix
        for out, (m, units, doc) in profiles.items():
            v = g.createVariable(out, "f8", ("time_tm", "psi_norm"))
            v[:] = m
            v.units = units
            v.description = doc
        for out, (y, units, doc) in tm_series.items():
            v = g.createVariable(out, y.dtype, ("time_tm",))
            v[:] = y
            v.units = units
            v.description = doc

        g.createDimension("coil", len(coils))
        cv = g.createVariable("coil_name", str, ("coil",))
        for k, c in enumerate(coils):
            cv[k] = c
        for j, side in enumerate(("min", "max")):
            v = g.createVariable(f"coil_limit_{side}", "f8", ("coil",))
            v[:] = [static[c][j] if c in static else np.nan for c in coils]
            v.units = "A-turns"
            v.description = f"Configured coil current {side}imum (TMTX _coil_bounds_global)"
            v = g.createVariable(f"coil_bound_{side}", "f8", ("time_tm", "coil"))
            v[:] = tunnel[j]
            v.units = "A-turns"
            v.description = (f"Rate-limited coil current {side}imum each solve of the last loop "
                             "used (TMTX _coil_bounds_history)")

        g.createDimension("loop", len(cost))
        lv = g.createVariable("loop", "i4", ("loop",))
        lv[:] = [c["loop"] for c in cost]
        for key in ("cost_mean", "cost_max"):
            v = g.createVariable(f"coupling_{key}", "f8", ("loop",))
            v[:] = [c[key] for c in cost]
            v.description = f"Coupling-convergence cost per loop, {key[5:]} over timepoints"


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def _code_info(tmtx):
    """``code`` fields for every IDS: OFT version and commit, TORAX version, and the run's
    config (tmtx_dict, torax_dict as save_tmtx_config writes them) as the DD's XML parameters."""
    import subprocess
    import tempfile
    import OpenFUSIONToolkit
    import torax

    oft_dir = pathlib.Path(OpenFUSIONToolkit.__file__).parent

    def git(*args):
        r = subprocess.run(["git", "-C", str(oft_dir), *args], capture_output=True, text=True)
        return r.stdout.strip() if r.returncode == 0 else ""

    with tempfile.TemporaryDirectory() as d:
        cfg = pathlib.Path(tmtx.save_tmtx_config(save_path=str(pathlib.Path(d) / "tmtx_config.py")))
        config_py = cfg.read_text()
    assert "]]>" not in config_py
    return {"name": "TokaMaker_TORAX",
            # A source-tree install leaves the CMake placeholder unfilled; the commit then says it all
            "version": "" if "@" in OpenFUSIONToolkit.__version__ else OpenFUSIONToolkit.__version__,
            "commit": git("describe", "--always", "--dirty", "--abbrev=40"),
            "repository": git("remote", "get-url", "origin"),
            "parameters": f"<parameters><tmtx_config_py><![CDATA[{config_py}]]></tmtx_config_py></parameters>",
            "torax_version": str(torax.__version__)}


def toktox_to_ids(tmtx, *, npsi=None, npsi_fsa=64, n_2d=(129, 257), box_2d=None,
                  fields_2d=_FIELDS_2D_ALL, comment=None, verbose=True):
    """Build the IDS set for a completed ``TokaMaker_TORAX`` run.

    Returns ``{ids_name: ids}``, with ``"core_profiles:1"`` for the second occurrence. Use :func:`save_toktox_imas` to write them to a file;
    this is the entry point if you want to inspect or post-process them first.

    Every equilibrium quantity is read from the live TokaMaker objects in
    ``_state['equil']`` -- profiles, flux-surface averages, the 2-D (R,Z) maps, boundary
    contour, X-points and coil currents -- and the machine geometry from the TokaMaker
    object those equilibria were solved on. No gEQDSK file is read.

    Args:
        tmtx: a ``TokaMaker_TORAX`` instance that has completed ``fly()``.
        npsi: number of normalised-flux points for the output profiles. Defaults to the
            run's own ``_psi_N`` grid, which is what the TORAX side already uses.
        npsi_fsa: surfaces traced per timepoint for the flux-surface averages. Each is
            a real trace, so this is the main cost of the export.
        n_2d: ``(nR, nZ)`` size of the 2-D maps, spanning the limiter's bounding box
            plus a small margin. ``None`` writes no ``profiles_2d`` at all.
        box_2d: extent of the 2-D maps: None for the limiter's bounding box, "mesh" for the
            whole mesh's, or (R0, R1, Z0, Z1) in metres.
        fields_2d: which 2-D maps to sample -- any of ``("psi", "b_field", "j_phi")``.
        comment: free text stored in every IDS's ``ids_properties.comment``.
        verbose: report how many timepoints yielded a usable equilibrium.
    """
    state = getattr(tmtx, "_state", None)
    if not isinstance(state, dict):
        raise TypeError("Expected a TokaMaker_TORAX instance with a _state dict; "
                        "call this after fly().")
    results = getattr(tmtx, "_results", {}) or {}
    times = np.asarray(getattr(tmtx, "_tm_times", []), dtype=float)
    if times.size == 0:
        raise RuntimeError("TokaMaker_TORAX has no _tm_times; run fly() first.")
    n_t = times.size
    grid = _psi_grid(tmtx, npsi)
    run_name = str(getattr(tmtx, "_run_name", None) or getattr(tmtx, "run_name", None) or "tmtx")
    comment = comment or f"TokaMaker_TORAX run {run_name}"

    equils = state.get("equil") or {}
    tm = _machine(tmtx, equils)
    grid_2d = _rz_grid(tm, n_2d, box_2d) if fields_2d else None
    if verbose and n_2d is not None and fields_2d and grid_2d is None:
        print("  [warn] no limiter or mesh found, so no 2-D (R,Z) maps are written")
    # Trace the flux-surface averages out to the run's own edge surface, the one TORAX's geometry and
    # TokaMaker_TORAX's q profiles stop at; the default 0.02 padding held q flat over the last 2 % of flux
    psi_pad = 1.0 - float(tmtx._last_surface_factor)
    snaps, failures = {}, {}
    for i in range(n_t):
        s = equil_snapshot(equils.get(i), grid, npsi_fsa=npsi_fsa, psi_pad=psi_pad,
                           grid_2d=grid_2d, fields_2d=fields_2d)
        for call, msg in s.pop("_errors", {}).items():
            failures.setdefault((call, msg), []).append(i)
        if s:
            snaps[i] = s
    if verbose:
        print(f"  equilibrium objects read: {len(snaps)}/{n_t} timepoints"
              + ("" if len(snaps) == n_t else " (rest fall back to cached _state values)"))
        # A method that fails at every timepoint silently removes a whole family of
        # profiles from the export, so say so rather than shipping a quietly thinner file.
        for (call, msg), idx in sorted(failures.items()):
            scope = "all timepoints" if len(idx) == n_t else f"{len(idx)}/{n_t} timepoints"
            print(f"  [warn] equil.{call} failed at {scope}: {msg}")

    b0 = _column(state, "B0", n_t)
    r0_col = _column(state, "R0_mag", n_t)
    r0 = float(np.nanmedian(r0_col)) if np.isfinite(r0_col).any() else np.nan
    if not np.isfinite(b0).any():
        b0 = np.zeros(n_t)
    b0_scalar = float(np.nanmedian(b0)) if np.isfinite(b0).any() else np.nan

    # The configured limits, not _coil_bounds, which the rate limiter rewrites every solve
    coil_bounds = getattr(tmtx, "_coil_bounds_global", None)
    loop = _final_loop(tmtx)
    solved = [(loop, i) in tmtx._tm_stats for i in range(n_t)]
    if verbose and not all(solved):
        print(f"  {n_t - sum(solved)}/{n_t} timepoints unsolved in loop {loop}: "
              f"t = {', '.join(f'{t:.4g}' for t, ok in zip(times, solved) if not ok)}")
    _imas, f = _new_factory()
    tx = _tx_profiles(tmtx, grid)
    a_i = _resample(_tx_series(tmtx, "A_i"), times)
    # TORAX's own volume averages (dV-weighted), at the TokaMaker timepoints
    vol_avg = {}
    for name, key, scale in (("t_e_volume_average", "T_e_volume_avg", _KEV_TO_EV),
                             ("n_e_volume_average", "n_e_volume_avg", 1.0)):
        y = _resample(_tx_series(tmtx, key), times)
        vol_avg[name] = None if y is None else y * scale
    out = {"equilibrium": _build_equilibrium(f, state, times, grid, comment, snaps, r0, b0,
                                             solved, grid_2d=grid_2d),
           "core_profiles": _build_core_profiles(f, state, results, times, grid, comment, tx,
                                                 np.full(n_t, np.nan) if a_i is None else a_i,
                                                 _rho_tor_on_grid(tmtx, grid), vol_avg),
           "core_profiles:1": _build_core_profiles_tx(f, tmtx._data_tree, tmtx._last_surface_factor,
                                                      comment)}
    for name, ids in (("core_transport", _build_core_transport(f, state, times, grid, comment)),
                      ("pf_active", _build_pf_active(f, tm, equils, times, comment,
                                                     coil_bounds=coil_bounds)),
                      ("wall", _build_wall(f, tm, comment)),
                      ("summary", _build_summary(f, tmtx, results, comment, r0, b0_scalar))):
        if ids is not None:
            out[name] = ids

    code = _code_info(tmtx)
    for ids in out.values():
        for field in ("name", "version", "commit", "repository", "parameters"):
            ids.code[field] = code[field]
        ids.code.library.resize(1)
        ids.code.library[0].name = "torax"
        ids.code.library[0].version = code["torax_version"]
    return out


def save_toktox_imas(tmtx, path, *, npsi=None, npsi_fsa=64, n_2d=(129, 257), box_2d=None,
                     fields_2d=_FIELDS_2D_ALL, comment=None, validate=True, verbose=True):
    """Write a completed TokaMaker+TORAX run to a single IMAS netCDF file.

    Call it after ``fly()``. It reads the run's in-memory state -- including the live
    TokaMaker equilibrium objects -- and does not re-run anything or touch any eqdsk.

    Args:
        tmtx: a ``TokaMaker_TORAX`` instance that has completed ``fly()``.
        path: output path; ``.nc`` selects IMAS-Python's netCDF backend, which is the
            portable single-file form. Any other suffix is passed to ``imas.DBEntry``
            as-is, so a URI like ``imas:hdf5?path=...`` also works.
        npsi: number of normalised-flux points; see :func:`toktox_to_ids`.
        npsi_fsa: surfaces traced per timepoint for the flux-surface averages.
        n_2d: ``(nR, nZ)`` size of the 2-D (R,Z) maps, or None to omit them.
        box_2d: extent of the 2-D maps; see :func:`toktox_to_ids`.
        fields_2d: which 2-D maps to write; see :func:`toktox_to_ids`.
        comment: stored in every IDS's ``ids_properties.comment``.
        validate: run each IDS through the DD validator before writing.

    Returns:
        The path written.
    """
    imas, _ = _new_factory()
    ids_set = toktox_to_ids(tmtx, npsi=npsi, npsi_fsa=npsi_fsa, n_2d=n_2d, box_2d=box_2d,
                            fields_2d=fields_2d, comment=comment, verbose=verbose)
    out = pathlib.Path(path).expanduser()
    if out.suffix == ".nc":
        out.parent.mkdir(parents=True, exist_ok=True)
        if out.exists():
            out.unlink()  # the netCDF backend will not overwrite in place
    if validate:
        for name, ids in ids_set.items():
            try:
                ids.validate()
            except Exception as exc:
                print(f"  [warn] {name} failed DD validation: {exc}")
    with imas.DBEntry(str(out), "w") as entry:
        for key, ids in ids_set.items():
            entry.put(ids, int(key.partition(":")[2] or 0))
    if out.suffix == ".nc":
        _write_tmtx_group(tmtx, out, _psi_grid(tmtx, npsi))
    size = out.stat().st_size / 1e6 if out.exists() else float("nan")
    print(f"wrote {out}  ({size:.2f} MB, IDSs: {', '.join(sorted(ids_set))})")
    return out


if __name__ == "__main__":
    import sys

    print(__doc__)
    if "--dd" in sys.argv:
        _imas, _f = _new_factory()
        print(f"\nData Dictionary version in use: {_f.dd_version}")
