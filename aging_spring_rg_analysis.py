#!/usr/bin/env python3
"""
Generalized Aging Spring (Krisner & Troy, 2026) vs. Critical Slowing Down (Scheffer et al., 2009)
=================================================================================================
Reproducible analytical and numerical study accompanying Steven Strogatz's aging-spring challenge:
    x'' + exp(-eps * t^p) * x = 0,   t >= 0, eps > 0, p > 0.

Contents:
  1. Exact Lambert-W adiabatic breakdown scale t*(eps, p) where |omega'|/omega^2 = 1
     (W_0 for p > 1; W_{-1} for late-time breakdown and W_0 for the t -> 0+ singular-slope
     boundary layer when 0 < p < 1).
  2. Goldenfeld perturbative Renormalization Group (RG) / WKB uniform adiabatic solution
     and exact total accumulated phase Phi_inf(eps, p) = Gamma(1 + 1/p) * (2/eps)^(1/p).
  3. Universal local Bessel crossover around t*(eps, p) via matched asymptotics, predicting:
     - Asymptotic ballistic velocity v = lim_{t->inf} |x'(t)| (Krisner & Troy Theorem (ii))
     - Unit-energy bounded freezing solutions (Krisner & Troy Theorem (iii))
  4. Direct quantitative contrast against a dissipative stochastic fold-bifurcation tipping model
     driven by the exact same decaying local stiffness k(t) = exp(-eps * t^p):
         x'' + gamma * x' + k(t) * x - beta * x^2 = sigma * xi(t)

Default outputs:
  - figures/fig1_rg_bessel_crossover.png
  - figures/fig2_aging_spring_vs_csd.png
  - results/verification_table.csv
  - results/verification_summary.json
"""

import argparse
import csv
import json
import os
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import j0, y0, gammainc, gamma, lambertw
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

plt.rcParams["mathtext.fontset"] = "dejavusans"
plt.rcParams["font.family"] = "DejaVu Sans"
plt.rcParams["axes.spines.top"] = False
plt.rcParams["axes.spines.right"] = False


# =============================================================================
# 1. ANALYTICAL FUNCTIONS (WKB / GOLDENFELD RG / LAMBERT-W / BESSEL CROSSOVER)
# =============================================================================

def stiffness(t, eps, p):
    """Time-dependent spring stiffness k(t) = exp(-eps * t^p)."""
    return np.exp(-eps * np.power(t, p))


def omega(t, eps, p):
    """Instantaneous frequency omega(t) = sqrt(k(t)) = exp(-0.5 * eps * t^p)."""
    return np.exp(-0.5 * eps * np.power(t, p))


def delta_adiabatic(t, eps, p):
    """Adiabaticity parameter delta(t) = |omega'(t)| / omega(t)^2."""
    return 0.5 * eps * p * np.power(t, p - 1.0) * np.exp(0.5 * eps * np.power(t, p))


def t_star_lambert(eps, p):
    """Exact solution of delta_adiabatic(t*) = 1 using the Lambert W function."""
    if np.isclose(p, 1.0):
        u_star = np.log(2.0 / eps)
    elif p > 1.0:
        arg = (1.0 / (p - 1.0)) * np.power(2.0 / (p * eps), 1.0 / (p - 1.0))
        u_star = ((p - 1.0) / p) * np.real(lambertw(arg, k=0))
    else:
        arg = -(1.0 / (1.0 - p)) * np.power((p * eps) / 2.0, 1.0 / (1.0 - p))
        u_star = -((1.0 - p) / p) * np.real(lambertw(arg, k=-1))
    return float(np.power(2.0 * u_star / eps, 1.0 / p))


def phi_accumulated(t, eps, p):
    """Exact accumulated phase Phi(t) = int_0^t exp(-0.5 * eps * s^p) ds."""
    a = 1.0 / p
    z = 0.5 * eps * np.power(t, p)
    return (1.0 / p) * np.power(2.0 / eps, 1.0 / p) * gamma(a) * gammainc(a, z)


def phi_total(eps, p):
    """Total finite accumulated phase Phi_inf = Gamma(1 + 1/p) * (2/eps)^(1/p)."""
    return float(np.power(2.0 / eps, 1.0 / p) * gamma(1.0 + 1.0 / p))


def integrate_aging_spring(eps, p, t_max, y0_vec):
    """High-precision DOP853 numerical integration of x'' + exp(-eps*t^p) x = 0."""
    def rhs(t, y):
        return [y[1], -np.exp(-eps * (t ** p)) * y[0]]
    return solve_ivp(rhs, [0.0, t_max], y0_vec, method="DOP853",
                     rtol=1e-11, atol=1e-13, dense_output=True)


def find_bounded_solution_unit_energy(eps, p, t_max):
    """
    Find the unique (up to sign) bounded freezing solution (Krisner & Troy Theorem (iii))
    normalized to unit initial energy E(0) = 0.5 * (x(0)^2 + x'(0)^2) = 0.5,
    matching the initial energy of the generic solution x(0)=1, x'(0)=0.
    """
    sol1 = integrate_aging_spring(eps, p, t_max, [1.0, 0.0])
    sol2 = integrate_aging_spring(eps, p, t_max, [0.0, 1.0])
    s_bound = float(-sol1.y[1, -1] / sol2.y[1, -1])
    norm = float(np.hypot(1.0, s_bound))
    y0_unit = [1.0 / norm, s_bound / norm]
    sol_b = integrate_aging_spring(eps, p, t_max, y0_unit)
    if sol_b.y[0, -1] < 0:
        y0_unit = [-y0_unit[0], -y0_unit[1]]
        sol_b = integrate_aging_spring(eps, p, t_max, y0_unit)
    return s_bound, y0_unit, sol_b


def extract_rg_wkb_and_bessel(sol, eps, p, ts):
    """
    Extract Goldenfeld RG / WKB constants (C_amp, phi0) in the deep adiabatic zone
    and construct the matched local Bessel crossover x_B(t) = cJ J_0(z) + cY Y_0(z).
    """
    t_mid = 0.25 * ts
    xm, xpm = sol.sol(t_mid)
    wm = omega(t_mid, eps, p)
    wpm = -0.5 * eps * p * (t_mid ** (p - 1.0)) * wm
    phim = phi_accumulated(t_mid, eps, p)

    u1 = xm * np.sqrt(wm)
    u2 = (xpm + 0.5 * (wpm / wm) * xm) / np.sqrt(wm)
    C1 = u1 * np.cos(phim) - u2 * np.sin(phim)
    C2 = u1 * np.sin(phim) + u2 * np.cos(phim)
    C_amp = float(np.hypot(C1, C2))
    phi0 = float(np.arctan2(C2, C1))

    alpha = float(eps * p * (ts ** (p - 1.0)))
    ph_tot = phi_total(eps, p)

    Delta = float(ph_tot - phi0 - 0.25 * np.pi)
    cJ = float(C_amp * np.sqrt(np.pi / alpha) * np.cos(Delta))
    cY = float(C_amp * np.sqrt(np.pi / alpha) * np.sin(Delta))
    v_pred = float(-(alpha / np.pi) * cY)

    return {
        "C_amp": C_amp,
        "phi0": phi0,
        "alpha": alpha,
        "cJ": cJ,
        "cY": cY,
        "v_pred": v_pred,
        "Delta": Delta,
    }


# =============================================================================
# 2. FIGURE 1: RG/WKB + UNIVERSAL BESSEL CROSSOVER + LAMBERT-W SCALING
# =============================================================================

def generate_fig1(filename="figures/fig1_rg_bessel_crossover.png"):
    fig = plt.figure(figsize=(14.5, 9.2), dpi=220, facecolor="#FFFFFF")
    gs = GridSpec(2, 2, figure=fig, hspace=0.35, wspace=0.24,
                  left=0.065, right=0.97, top=0.90, bottom=0.08)

    fig.suptitle(
        r"Goldenfeld RG, Universal Bessel Crossover, and Lambert-$W$ Scaling of $x'' + e^{-\varepsilon t^p}x = 0$",
        fontsize=14.5, fontweight="bold", color="#0F2942", y=0.965
    )

    cases = [
        (0.5, 0.25, "A. Decelerated Degradation ($p = 0.5, \\varepsilon = 0.25$)", gs[0, 0]),
        (1.0, 0.05, "B. Classical Aging Spring ($p = 1.0, \\varepsilon = 0.05$)", gs[0, 1]),
        (2.0, 0.002, "C. Accelerated Degradation ($p = 2.0, \\varepsilon = 0.002$)", gs[1, 0]),
    ]

    summary_rows = []

    for p, eps, title, slot in cases:
        ax = fig.add_subplot(slot)
        ts = t_star_lambert(eps, p)
        t_max = 1.85 * ts if p >= 1.0 else 1.75 * ts
        sol = integrate_aging_spring(eps, p, t_max, [1.0, 0.0])
        s_bound, _, sol_b = find_bounded_solution_unit_energy(eps, p, max(t_max, 2.5 * ts))
        info = extract_rg_wkb_and_bessel(sol, eps, p, ts)

        t_grid = np.linspace(0.0, t_max, 2500)
        x_num = sol.sol(t_grid)[0]
        x_bnd = sol_b.sol(t_grid)[0]

        t_wkb = t_grid[t_grid <= 0.92 * ts]
        w_wkb = omega(t_wkb, eps, p)
        env_wkb = info["C_amp"] / np.sqrt(w_wkb)

        t_bes = t_grid[t_grid >= 0.45 * ts]
        z_bes = np.exp(-0.5 * info["alpha"] * (t_bes - ts))
        x_bes = info["cJ"] * j0(z_bes) + info["cY"] * y0(z_bes)

        dt_layer = 1.0 / info["alpha"]
        ax.axvspan(max(0, ts - dt_layer), min(t_max, ts + dt_layer),
                   color="#FEF3C7", alpha=0.55, zorder=0, label=r"Transition layer $t^* \pm \alpha^{-1}$")
        ax.axvline(ts, color="#D97706", linestyle="--", linewidth=1.3, zorder=1)

        ax.plot(t_wkb, env_wkb, color="#94A3B8", linestyle=":", linewidth=1.2, label=r"RG/WKB envelope $\pm C k^{-1/4}$")
        ax.plot(t_wkb, -env_wkb, color="#94A3B8", linestyle=":", linewidth=1.2)
        ax.plot(t_grid, x_bnd, color="#0D9488", linewidth=1.35, alpha=0.88,
                label="Bounded freeze (Thm. iii, same $E_0$)")
        ax.plot(t_grid, x_num, color="#0F2942", linewidth=1.6, label="Exact ODE (DOP853)")
        ax.plot(t_bes, x_bes, color="#DC2626", linestyle="--", linewidth=1.4, alpha=0.92,
                label=r"Matched Bessel $c_J J_0(z)+c_Y Y_0(z)$")

        v_num = float(sol.y[1, -1])
        rel_err = abs(info["v_pred"] - v_num) / abs(v_num) * 100.0
        summary_rows.append({
            "p": p,
            "eps": eps,
            "t_star": round(ts, 6),
            "alpha": round(info["alpha"], 6),
            "dt_tr_over_t_star": round(dt_layer / ts, 6),
            "phi_inf": round(phi_total(eps, p), 6),
            "v_num": round(v_num, 6),
            "v_rg_bessel": round(info["v_pred"], 6),
            "rel_error_pct": round(rel_err, 4),
            "s_bound": round(s_bound, 6),
        })

        ann = (f"$t^* = {ts:.1f}$,  $\\Delta t_{{\\mathrm{{tr}}}}/t^* = {dt_layer/ts:.2f}$\n"
               f"$v_{{\\mathrm{{num}}}} = {v_num:.4f}$,  $v_{{\\mathrm{{RG-B}}}} = {info['v_pred']:.4f}$ ({rel_err:.1f}% err)")
        ax.text(0.03, 0.05, ann, transform=ax.transAxes, fontsize=8.3,
                bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8FAFC", edgecolor="#CBD5E1", alpha=0.95),
                va="bottom", ha="left", color="#1E293B")

        ax.set_title(title, fontsize=10.8, fontweight="bold", color="#0F2942", pad=8)
        ax.set_xlabel("Time $t$", fontsize=9.5)
        ax.set_ylabel("$x(t)$", fontsize=9.5)
        ax.grid(True, alpha=0.22)
        if p == 0.5:
            ax.legend(loc="upper left", fontsize=7.6, frameon=True, facecolor="white", framealpha=0.93)

    ax_d = fig.add_subplot(gs[1, 1])
    eps_vals = np.logspace(-4, -1, 120)
    p_list = [0.5, 0.75, 1.0, 1.5, 2.0]
    colors = ["#0D9488", "#0284C7", "#0F2942", "#D97706", "#DC2626"]

    for p_val, col in zip(p_list, colors):
        ts_arr = np.array([t_star_lambert(e, p_val) for e in eps_vals])
        ax_d.loglog(eps_vals, ts_arr, color=col, linewidth=2.0, label=f"$p = {p_val}$")

    ax_d.set_title(r"D. Exact Lambert-$W$ Breakdown Scale $t^*(\varepsilon, p)$",
                   fontsize=10.8, fontweight="bold", color="#0F2942", pad=8)
    ax_d.set_xlabel(r"Degradation rate $\varepsilon$", fontsize=9.5)
    ax_d.set_ylabel(r"Adiabatic breakdown time $t^*(\varepsilon, p)$", fontsize=9.5)
    ax_d.grid(True, which="both", alpha=0.22)
    ax_d.legend(loc="lower left", fontsize=8.5, frameon=True, facecolor="white", title="Exponent $p$", title_fontsize=8.5)
    ax_d.text(0.97, 0.94,
              r"Asymptotic scaling ($\varepsilon \to 0^+$):" "\n"
              r"$t^*(\varepsilon,p) \sim \left[\frac{2}{p\varepsilon}\ln\left(\frac{2}{\varepsilon}\right)\right]^{1/p}$" "\n"
              r"$\Delta t_{\mathrm{tr}} / t^* \sim \frac{1}{2\ln(2/\varepsilon)}$",
              transform=ax_d.transAxes, fontsize=8.4, ha="right", va="top",
              bbox=dict(boxstyle="round,pad=0.38", facecolor="#EEF4FA", edgecolor="#93C5FD"))

    os.makedirs(os.path.dirname(filename) or ".", exist_ok=True)
    plt.savefig(filename, dpi=220, facecolor=fig.get_facecolor())
    plt.close(fig)
    return summary_rows


# =============================================================================
# 3. FIGURE 2: CONSERVATIVE AGING SPRING vs. DISSIPATIVE STOCHASTIC TIPPING
# =============================================================================

def rolling_ews_raw(x, win, lag=1):
    """Rolling mean-square and rolling lag-1 autocorrelation (zero-mean oscillatory signal)."""
    n = len(x)
    var_arr = np.full(n, np.nan)
    ac1_arr = np.full(n, np.nan)
    for i in range(win, n):
        seg = x[i - win:i]
        var_arr[i] = np.mean(seg ** 2)
        s0, s1 = seg[:-lag], seg[lag:]
        denom = np.sqrt(np.sum(s0 ** 2) * np.sum(s1 ** 2))
        ac1_arr[i] = np.sum(s0 * s1) / denom if denom > 1e-14 else np.nan
    return var_arr, ac1_arr


def generate_fig2(filename="figures/fig2_aging_spring_vs_csd.png"):
    p = 1.5
    eps = 0.0025
    ts = t_star_lambert(eps, p)

    # ---- Left Column: Conservative Generalized Aging Spring ----
    t_end_L = 1.45 * ts
    dt_sample = 0.50
    t_L = np.arange(0.0, t_end_L, dt_sample)
    sol_L = integrate_aging_spring(eps, p, t_end_L, [1.0, 0.0])
    _, _, sol_Lb = find_bounded_solution_unit_energy(eps, p, 2.3 * ts)
    x_L = sol_L.sol(t_L)[0]
    x_Lb = sol_Lb.sol(t_L)[0]

    win_L = 36
    var_L, ac1_L = rolling_ews_raw(x_L, win_L, lag=1)
    t_L_mid = t_L - 0.5 * win_L * dt_sample
    ac1_geom = np.cos(omega(t_L, eps, p) * dt_sample)
    var_adiab = 0.5 * np.power(stiffness(t_L, eps, p), -0.5)

    # ---- Right Column: Dissipative Stochastic Fold-Bifurcation Model ----
    rng = np.random.default_rng(2026)
    gamma_d = 3.0
    beta_nl = 0.40
    sigma_n = 0.14
    dt_sim = 0.005
    t_end_R = 165.0
    n_steps = int(t_end_R / dt_sim)
    stride = int(round(dt_sample / dt_sim))
    t_R = np.arange(0, n_steps, stride) * dt_sim
    n_sub = len(t_R)
    n_ens = 120

    X_ens = np.full((n_ens, n_sub), np.nan)
    tip_times = np.full(n_ens, np.nan)

    x_cur = np.zeros(n_ens)
    v_cur = np.zeros(n_ens)
    tipped = np.zeros(n_ens, dtype=bool)
    sqrt_dt = np.sqrt(dt_sim)

    for i in range(n_steps):
        if i % stride == 0:
            idx = i // stride
            if idx < n_sub:
                X_ens[:, idx] = x_cur
        kt = np.exp(-eps * ((i * dt_sim) ** p))
        active = ~tipped
        if np.any(active):
            dw = rng.normal(0.0, sqrt_dt, size=np.sum(active))
            xa = x_cur[active]
            va = v_cur[active]
            a_det = -gamma_d * va - kt * xa + beta_nl * (xa ** 2)
            v_next = va + a_det * dt_sim + sigma_n * dw
            x_next = xa + v_next * dt_sim
            escaped = x_next > 3.2
            if np.any(escaped):
                active_indices = np.where(active)[0]
                esc_indices = active_indices[escaped]
                tipped[esc_indices] = True
                tip_times[esc_indices] = i * dt_sim
                x_next[escaped] = 3.2
                v_next[escaped] = 0.0
            x_cur[active] = x_next
            v_cur[active] = v_next
        if np.any(tipped):
            x_cur[tipped] = 3.2 + rng.normal(0.0, 0.03, size=np.sum(tipped))

    median_tip = float(np.nanmedian(tip_times))
    rep_idx = int(np.nanargmin(np.abs(tip_times - median_tip)))

    var_ens = np.full(n_sub, np.nan)
    ac1_ens = np.full(n_sub, np.nan)
    k_R = stiffness(t_R, eps, p)
    xb_R = k_R / beta_nl

    for j in range(1, n_sub):
        alive = (X_ens[:, j] < 0.90 * xb_R[j]) & (X_ens[:, j - 1] < 0.90 * xb_R[j - 1])
        if np.sum(alive) >= int(0.85 * n_ens):
            x_now = X_ens[alive, j]
            x_prev = X_ens[alive, j - 1]
            var_ens[j] = np.var(x_now)
            c0 = x_prev - np.mean(x_prev)
            c1 = x_now - np.mean(x_now)
            denom = np.sqrt(np.sum(c0 ** 2) * np.sum(c1 ** 2))
            ac1_ens[j] = np.sum(c0 * c1) / denom if denom > 1e-14 else np.nan

    def smooth(arr, w=5):
        out = np.full_like(arr, np.nan)
        for j in range(len(arr)):
            seg = arr[max(0, j - w + 1):j + 1]
            valid = seg[~np.isnan(seg)]
            if len(valid) >= 3 and not np.isnan(arr[j]):
                out[j] = np.mean(valid)
        return out

    var_ens_sm = smooth(var_ens, 5)
    ac1_ens_sm = smooth(ac1_ens, 5)
    valid_R = (~np.isnan(var_ens_sm)) & (t_R >= 4.0)

    disc = np.sqrt(np.maximum(gamma_d ** 2 - 4.0 * k_R, 0.0))
    lam_plus = 0.5 * (-gamma_d + disc)
    lam_minus = 0.5 * (-gamma_d - disc)
    ac1_exact_2nd = (lam_minus * np.exp(lam_plus * dt_sample) - lam_plus * np.exp(lam_minus * dt_sample)) / (lam_minus - lam_plus)
    ac1_overdamped_1st = np.exp(lam_plus * dt_sample)
    var_fdt = (sigma_n ** 2) / (2.0 * gamma_d * k_R)

    fig = plt.figure(figsize=(14.5, 10.2), dpi=220, facecolor="#FFFFFF")
    gs = GridSpec(3, 2, figure=fig, hspace=0.36, wspace=0.22,
                  left=0.07, right=0.97, top=0.90, bottom=0.065)

    fig.suptitle(
        r"Identical Decaying Stiffness $V''(0) = k(t) = e^{-\varepsilon t^p}$ ($p=1.5, \varepsilon=0.0025$), Different Physics",
        fontsize=14.2, fontweight="bold", color="#0F2942", y=0.965
    )

    ax1L = fig.add_subplot(gs[0, 0])
    ax1L.axvline(ts, color="#D97706", linestyle="--", linewidth=1.3, label=f"$t^* = {ts:.1f}$")
    ax1L.plot(t_L, x_Lb, color="#0D9488", linestyle="--", linewidth=1.4, label="Bounded freeze (Thm. iii, same $E_0$)")
    ax1L.plot(t_L, x_L, color="#0F2942", linewidth=1.55, label="Generic solution (ballistic drift)")
    ax1L.set_title(r"Conservative Aging Spring: $x'' + k(t)x = 0$", fontsize=11.0, fontweight="bold", color="#1E3A5F")
    ax1L.set_ylabel("State $x(t)$", fontsize=9.5)
    ax1L.set_ylim(-6.8, 8.2)
    ax1L.grid(True, alpha=0.22)
    ax1L.legend(loc="lower left", fontsize=8.0, frameon=True, facecolor="white")

    ax1R = fig.add_subplot(gs[0, 1])
    for m in range(12):
        if m != rep_idx:
            ax1R.plot(t_R, X_ens[m], color="#D97706", alpha=0.18, linewidth=0.9)
    ax1R.plot(t_R, xb_R, color="#D97706", linestyle=":", linewidth=1.5, label=r"Unstable barrier $x_b(t) = k(t)/\beta$")
    ax1R.axvline(median_tip, color="#DC2626", linestyle="--", linewidth=1.35, label=f"Median tipping $t_{{\\mathrm{{tip}}}} \\approx {median_tip:.1f}$")
    ax1R.plot(t_R, X_ens[rep_idx], color="#7C2D12", linewidth=1.4, label="Representative run (120-run ens.)")
    ax1R.set_title(r"Dissipative Stochastic Tipping: $x'' + \gamma x' + k(t)x - \beta x^2 = \sigma\xi(t)$",
                   fontsize=10.5, fontweight="bold", color="#7C2D12")
    ax1R.set_ylabel("State $x(t)$", fontsize=9.5)
    ax1R.set_ylim(-0.9, 3.8)
    ax1R.grid(True, alpha=0.22)
    ax1R.legend(loc="upper left", fontsize=7.9, frameon=True, facecolor="white")

    ax2L = fig.add_subplot(gs[1, 0])
    ax2L.axvline(ts, color="#D97706", linestyle="--", linewidth=1.3)
    mask_L = (t_L_mid >= 0) & (t_L_mid <= 0.88 * ts)
    ax2L.plot(t_L_mid[mask_L], var_L[mask_L], color="#0F2942", linewidth=1.6, label=r"Rolling mean-square $\langle x^2 \rangle$")
    ax2L.plot(t_L[t_L <= 0.88 * ts], var_adiab[t_L <= 0.88 * ts], color="#2563EB", linestyle="--", linewidth=1.5,
              label=r"Adiabatic theory $\frac{1}{2}k(t)^{-1/2}$")
    ax2L.set_ylabel("Variance / Mean-Square", fontsize=9.5)
    ax2L.set_title("Deterministic Amplitude Growth (Adiabatic Invariant $E/\\omega$)", fontsize=9.8, color="#1E293B")
    ax2L.set_xlim(0, t_end_L)
    ax2L.set_ylim(0, 10.5)
    ax2L.grid(True, alpha=0.22)
    ax2L.legend(loc="upper left", fontsize=8.0, frameon=True, facecolor="white")

    ax2R = fig.add_subplot(gs[1, 1])
    ax2R.axvline(median_tip, color="#DC2626", linestyle="--", linewidth=1.35)
    ax2R.plot(t_R[valid_R], var_ens_sm[valid_R], color="#7C2D12", linewidth=1.7, label="Pre-tipping ensemble variance (surv. >= 85%)")
    ax2R.plot(t_R[valid_R], var_fdt[valid_R], color="#EA580C", linestyle="--", linewidth=1.5,
              label=r"FDT theory $\sigma^2 / (2\gamma k(t))$")
    ax2R.set_ylabel("Variance", fontsize=9.5)
    ax2R.set_title("Stochastic Noise Diffusion in Flattening Well (Scheffer EWS)", fontsize=9.8, color="#1E293B")
    ax2R.set_xlim(0, t_end_R)
    ax2R.set_ylim(0, max(np.nanmax(var_ens_sm[valid_R]) * 1.35, 0.032))
    ax2R.grid(True, alpha=0.22)
    ax2R.legend(loc="upper left", fontsize=7.9, frameon=True, facecolor="white")

    ax3L = fig.add_subplot(gs[2, 0])
    ax3L.axvline(ts, color="#D97706", linestyle="--", linewidth=1.3)
    mask_acL = t_L_mid >= 0
    ax3L.plot(t_L_mid[mask_acL], ac1_L[mask_acL], color="#0F2942", linewidth=1.6, label=r"Empirical lag-1 corr. ($\Delta t = 0.50$)")
    ax3L.plot(t_L, ac1_geom, color="#0284C7", linestyle="--", linewidth=1.5,
              label=r"Geometric sampling $\cos(\omega(t)\Delta t)$")
    ax3L.set_ylabel("Lag-1 Autocorrelation", fontsize=9.5)
    ax3L.set_xlabel("Time $t$", fontsize=9.5)
    ax3L.set_title(r"Geometric Curve-Flattening Effect ($\pm i\sqrt{k(t)} \to 0$)", fontsize=9.8, color="#1E293B")
    ax3L.set_xlim(0, t_end_L)
    ax3L.set_ylim(0.84, 1.015)
    ax3L.grid(True, alpha=0.22)
    ax3L.legend(loc="lower right", fontsize=8.0, frameon=True, facecolor="white")

    ax3R = fig.add_subplot(gs[2, 1])
    ax3R.axvline(median_tip, color="#DC2626", linestyle="--", linewidth=1.35)
    ax3R.plot(t_R[valid_R], ac1_ens_sm[valid_R], color="#7C2D12", linewidth=1.7, label=r"Empirical pre-tipping AR(1) ($\Delta t = 0.50$)")
    ax3R.plot(t_R[valid_R], ac1_exact_2nd[valid_R], color="#EA580C", linestyle="--", linewidth=1.5,
              label=r"Exact damped theory $\rho(\Delta t)$")
    ax3R.plot(t_R[valid_R], ac1_overdamped_1st[valid_R], color="#94A3B8", linestyle=":", linewidth=1.3,
              label=r"1st-order limit $e^{\mathrm{Re}(\lambda_+)\Delta t}$")
    ax3R.set_ylabel("Lag-1 Autocorrelation", fontsize=9.5)
    ax3R.set_xlabel("Time $t$", fontsize=9.5)
    ax3R.set_title(r"True Critical Slowing Down ($\mathrm{Re}(\lambda_+) \to 0^-$)", fontsize=9.8, color="#1E293B")
    ax3R.set_xlim(0, t_end_R)
    ax3R.set_ylim(0.80, 1.015)
    ax3R.grid(True, alpha=0.22)
    ax3R.legend(loc="lower right", fontsize=7.8, frameon=True, facecolor="white")

    os.makedirs(os.path.dirname(filename) or ".", exist_ok=True)
    plt.savefig(filename, dpi=220, facecolor=fig.get_facecolor())
    plt.close(fig)
    return {
        "p": p,
        "eps": eps,
        "t_star": round(ts, 6),
        "n_ensemble": n_ens,
        "gamma": gamma_d,
        "beta": beta_nl,
        "sigma": sigma_n,
        "median_tipping_time": round(median_tip, 6),
        "tipped_fraction": round(float(np.mean(~np.isnan(tip_times))), 4),
    }


def export_results(rows, csd_summary, resdir="results"):
    os.makedirs(resdir, exist_ok=True)
    csv_path = os.path.join(resdir, "verification_table.csv")
    fieldnames = list(rows[0].keys())
    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    json_path = os.path.join(resdir, "verification_summary.json")
    payload = {
        "model": "x'' + exp(-eps * t^p) * x = 0",
        "rg_bessel_verification": rows,
        "stochastic_csd_comparison": csd_summary,
    }
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)
    return csv_path, json_path


def main():
    parser = argparse.ArgumentParser(description="Generalized Aging Spring RG + CSD Analysis")
    parser.add_argument("--figdir", default="figures", help="Output directory for PNG figures")
    parser.add_argument("--resdir", default="results", help="Output directory for CSV/JSON tables")
    args = parser.parse_args()

    print("Running full generalized aging spring RG + CSD analysis...")
    fig1_path = os.path.join(args.figdir, "fig1_rg_bessel_crossover.png")
    fig2_path = os.path.join(args.figdir, "fig2_aging_spring_vs_csd.png")

    rows = generate_fig1(fig1_path)
    print("\n=== Quantitative Verification Table (Fig. 1) ===")
    print(f"{'p':>4} | {'eps':>6} | {'t*':>8} | {'alpha':>7} | {'dt_tr/t*':>8} | {'v_num':>9} | {'v_RG_B':>9} | {'err%':>6} | {'s_bound':>9}")
    print("-" * 82)
    for r in rows:
        print(
            f"{r['p']:4.1f} | {r['eps']:6.4f} | {r['t_star']:8.2f} | {r['alpha']:7.4f} | "
            f"{r['dt_tr_over_t_star']:8.3f} | {r['v_num']:9.5f} | {r['v_rg_bessel']:9.5f} | "
            f"{r['rel_error_pct']:5.2f}% | {r['s_bound']:9.5f}"
        )

    csd_summary = generate_fig2(fig2_path)
    csv_path, json_path = export_results(rows, csd_summary, args.resdir)
    print(f"\n=== Stochastic CSD Comparison (Fig. 2, p={csd_summary['p']}, eps={csd_summary['eps']}) ===")
    print(f"Adiabatic breakdown scale t* = {csd_summary['t_star']:.2f} | Median tipping time t_tip = {csd_summary['median_tipping_time']:.2f}")
    print(f"Saved: {fig1_path}, {fig2_path}, {csv_path}, {json_path}")


if __name__ == "__main__":
    main()
