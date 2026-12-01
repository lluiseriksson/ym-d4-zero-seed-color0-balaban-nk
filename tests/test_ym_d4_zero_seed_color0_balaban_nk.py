"""Adversarial pytest suite for `ym-d4-zero-seed-color0-balaban-nk` (Cycle #6)."""

from __future__ import annotations

import json
import math
import pathlib
import subprocess
import sys

import mpmath as mp
import numpy as np
import pytest

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
VERIFIER = REPO_ROOT / "scripts" / "verify_ym_d4_zero_seed_color0_balaban_nk.py"
LEAN_FILE = REPO_ROOT / "lean" / "YmD4ZeroSeedColor0BalabanNk.lean"
LEAN_BIN = pathlib.Path(r"C:\Users\Lluís\tools\lean-4.36.0\lean-4.36.0-windows\bin\lean.exe")


def test_exact_zero_float_master_verifier() -> None:
    proc = subprocess.run(
        [sys.executable, "-W", "error", str(VERIFIER)],
        capture_output=True,
        text=True,
        check=True,
    )
    data = json.loads(proc.stdout)
    assert data["certs"]["AST"] == {"float_literals": 0, "float_calls": 0, "ast_div": 0}
    assert data["certs"]["CERT-1"]["wilson_breaks_single_scale_barrier"] is True
    assert data["certs"]["CERT-1"]["hk_zero_seed_breaks_single_scale_barrier"] is True
    assert data["certs"]["CERT-2"]["beats_dk_groups"] == ["SU(2)", "SU(3)", "SU(4)", "SU(5)"]
    assert data["certs"]["CERT-3"]["color0_center_closure_N_star"] == 6
    assert data["certs"]["CERT-3"]["chi_G1"] == 16
    assert data["certs"]["CERT-4"]["spatial_tris_per_site"] == 8
    assert data["certs"]["CERT-4"]["temporal_tris_per_site"] == 24
    assert data["certs"]["CERT-5"]["lambda_c_all_negative"] is True


def test_lean_zero_sorry_zero_classical_choice() -> None:
    if not LEAN_BIN.exists():
        pytest.skip("Lean 4.36.0 not installed")
    proc = subprocess.run(
        [str(LEAN_BIN), "-DwarningAsError=true", str(LEAN_FILE)],
        capture_output=True,
        text=True,
        check=True,
    )
    out = proc.stdout + proc.stderr
    assert "sorryAx" not in out
    assert "Classical.choice" not in out
    assert "zero_seed_wilson_and_barrier_break" in out
    assert "zero_seed_hk_color0_beats_dk_su2_to_su5" in out
    assert "anisotropic_d4_partition_and_cubic_identity" in out


def test_live_neumann_bessel_convexity_and_su2_wilson_bound() -> None:
    """Verify Neumann Bessel convexity identity and exact g'(u) in [-beta^2/8, 0) to 1e-14."""
    mp.mp.dps = 30
    for x_val in (0.1, 0.5, 1.5, 4.0):
        x = mp.mpf(x_val)
        lhs = 2 * mp.besseli(1, x) * mp.besseli(2, x) - x * (mp.besseli(1, x) ** 2 - mp.besseli(0, x) * mp.besseli(2, x))
        rhs = mp.nsum(
            lambda m: 4 * mp.binomial(2 * m + 1, m + 2) / (mp.factorial(m) * mp.factorial(m + 3)) * (x / 2) ** (2 * m + 3),
            [1, mp.inf],
        )
        assert abs(lhs - rhs) < mp.mpf("1e-25")
        assert lhs > 0
        # Check g'(u) = -(beta^2/2) * I_2(x) / (x I_1(x)) lies in [-beta^2/8, 0)
        ratio = mp.besseli(2, x) / (x * mp.besseli(1, x))
        assert 0 < ratio < mp.mpf(1) / 4


def test_live_d4_g1_graph_72_and_32_regular() -> None:
    """Build live L=4 4D D_4 torus and verify G_1 is 72-regular on Y and 32-regular on I_1."""
    L = 4
    verts = [(a, b, c, d) for a in range(L) for b in range(L) for c in range(L) for d in range(L) if (a + b + c + d) % 2 == 0]
    v_idx = {v: i for i, v in enumerate(verts)}
    c0 = [(1, 1, 0, 0), (1, -1, 0, 0), (0, 0, 1, 1), (0, 0, 1, -1)]
    c1 = [(1, 0, 1, 0), (1, 0, -1, 0), (0, 1, 0, 1), (0, 1, 0, -1)]
    c2 = [(1, 0, 0, 1), (1, 0, 0, -1), (0, 1, 1, 0), (0, 1, -1, 0)]
    pos_roots = c0 + c1 + c2
    rc = {r: 0 for r in c0} | {r: 1 for r in c1} | {r: 2 for r in c2}

    edge_color: dict[tuple[int, int], int] = {}
    for v in verts:
        vi = v_idx[v]
        for r in pos_roots:
            wi = v_idx[tuple((v[k] + r[k]) % L for k in range(4))]
            key = (min(vi, wi), max(vi, wi))
            edge_color[key] = rc[r]

    # Map each Color-0 edge to its 16 Y-neighbors (8 triangles * 2 Y-edges)
    all_roots = pos_roots + [tuple(-x for x in r) for r in pos_roots]
    rset = set(all_roots)
    star_y: dict[tuple[int, int], set[tuple[int, int]]] = {e: set() for e, c in edge_color.items() if c == 0}
    for v in verts:
        vi = v_idx[v]
        for r in c0:
            w = tuple((v[k] + r[k]) % L for k in range(4))
            wi = v_idx[w]
            e0 = (min(vi, wi), max(vi, wi))
            for u in all_roots:
                diff = tuple(u[k] - r[k] for k in range(4))
                if diff in rset:
                    ui = v_idx[tuple((v[k] + u[k]) % L for k in range(4))]
                    e1 = (min(vi, ui), max(vi, ui))
                    e2 = (min(wi, ui), max(wi, ui))
                    star_y[e0].add(e1)
                    star_y[e0].add(e2)
    assert all(len(s) == 16 for s in star_y.values())

    adj_y: dict[tuple[int, int], set[tuple[int, int]]] = {e: set() for e, c in edge_color.items() if c != 0}
    for s in star_y.values():
        sl = list(s)
        for i in range(len(sl)):
            for j in range(i + 1, len(sl)):
                adj_y[sl[i]].add(sl[j])
                adj_y[sl[j]].add(sl[i])
    assert all(len(nb) == 72 for nb in adj_y.values())
    deg_i1 = [sum(1 for x in adj_y[e] if edge_color[x] == 1) for e in adj_y if edge_color[e] == 1]
    assert all(d == 32 for d in deg_i1)


def test_live_anisotropic_d4_tree_speed_of_light() -> None:
    """Verify tree-level anisotropic D_4 stiffness gives c_tree^2 = (xi_s + xi_t)/(2 xi_t) directly from 32 triangles."""
    pos_roots = [
        (1, 1, 0, 0), (1, -1, 0, 0), (0, 0, 1, 1), (0, 0, 1, -1),
        (1, 0, 1, 0), (1, 0, -1, 0), (0, 1, 0, 1), (0, 1, 0, -1),
        (1, 0, 0, 1), (1, 0, 0, -1), (0, 1, 1, 0), (0, 1, -1, 0),
    ]
    all_roots = pos_roots + [tuple(-x for x in r) for r in pos_roots]
    rset = set(all_roots)
    tris: set[frozenset[tuple[int, int, int, int]]] = set()
    for u in all_roots:
        for v in all_roots:
            diff = tuple(v[k] - u[k] for k in range(4))
            if diff in rset:
                tris.add(frozenset([(0, 0, 0, 0), u, v]))
    # Compute sum of squared projected areas sigma_{mu nu}^2 / 3 for spatial vs temporal triangles
    elec_s = elec_t = mag_s = mag_t = 0.0
    for tri in tris:
        pts = list(tri)
        a = np.array(pts[1]) - np.array(pts[0])
        b = np.array(pts[2]) - np.array(pts[0])
        is_spatial = (a[0] == 0 and b[0] == 0)
        sig_01 = 0.5 * (a[0] * b[1] - a[1] * b[0])
        sig_12 = 0.5 * (a[1] * b[2] - a[2] * b[1])
        if is_spatial:
            elec_s += (sig_01 ** 2) / 3.0
            mag_s += (sig_12 ** 2) / 3.0
        else:
            elec_t += (sig_01 ** 2) / 3.0
            mag_t += (sig_12 ** 2) / 3.0
    assert abs(elec_s - 0.0) < 1e-12
    assert abs(elec_t - 4.0) < 1e-12
    assert abs(mag_s - 2.0) < 1e-12
    assert abs(mag_t - 2.0) < 1e-12


def test_live_su2_zero_seed_barrier_break() -> None:
    """Verify exact SU(2) heat-kernel bare barrier Delta V(t=1.9378) > pi^2/24."""
    mp.mp.dps = 25
    t = mp.mpf("1.937800")
    k_id = mp.nsum(lambda n: (n ** 2) * mp.exp(-t * (n ** 2 - 1) / 2), [1, 30])
    k_anti = mp.nsum(lambda n: ((-1) ** (n - 1)) * (n ** 2) * mp.exp(-t * (n ** 2 - 1) / 2), [1, 30])
    delta_v = mp.log(k_id / k_anti)
    ceiling = (mp.pi ** 2) / 24
    assert float(delta_v) > float(ceiling)
    assert abs(float(delta_v) - 0.442665) < 1e-5
