import numpy as np
from scipy.optimize import minimize
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401

# Parametry modelu mikroserwisu API z warstwą pamięci podręcznej
W0 = 0.012        # bazowa praca CPU przy trafieniu w cache [vCPU*s]
A_CACHE = 0.24    # narzut obliczeniowy przy chybieniach cache [vCPU*s*GB]
ALPHA = 1.0       # wykładnik krzywej chybień pamięci podręcznej

# Stawki chmurowe w proporcji 8:1 zbliżonej do AWS Fargate i GKE Autopilot
P_C = 0.040       # USD za vCPU na godzinę
P_M = 0.005       # USD za GB RAM na godzinę

# Parametry punktu analizy oraz progu SLA
LAMBDA_0 = 150.0  # natężenie ruchu odniesienia [żądań/s]
T_SLA = 0.030     # wymagany średni czas odpowiedzi: 30 ms
GAMMA = 0.50      # waga opóźnienia w funkcji skalarnej J [USD/(h*s)]

# Jasna paleta akademicka
NAVY = "#1b365d"
TEAL = "#0d7377"
TERRA = "#c84b31"
GOLD = "#d97706"
SLATE = "#64748b"
LIGHT_BG = "#f8fafc"


def work_per_req(m):
    """Praca CPU na jedno żądanie w(m) w funkcji pamięci RAM m."""
    return W0 + A_CACHE / (m ** ALPHA)


def work_deriv(m):
    """Pierwsza pochodna funkcji w(m)."""
    return -ALPHA * A_CACHE / (m ** (ALPHA + 1.0))


def work_deriv2(m):
    """Druga pochodna funkcji w(m)."""
    return ALPHA * (ALPHA + 1.0) * A_CACHE / (m ** (ALPHA + 2.0))


def latency(c, m, lam):
    """Średni czas odpowiedzi T(c, m; lam) w modelu kolejkowym M/M/1-PS."""
    w = np.asarray(work_per_req(m), dtype=float)
    c_arr = np.asarray(c, dtype=float)
    denom = c_arr - lam * w
    out = np.full(np.broadcast_shapes(w.shape, denom.shape), np.nan, dtype=float)
    np.divide(w, denom, out=out, where=(denom > 1e-9))
    return out if out.ndim > 0 else float(out)


def cost_hourly(c, m):
    """Godzinowy koszt przydzielonych zasobów K(c, m) w dolarach."""
    return P_C * c + P_M * m


def objective_J(c, m, lam, gamma=GAMMA):
    """Funkcja skalarna łącząca karę za opóźnienie i koszt infrastruktury."""
    return gamma * latency(c, m, lam) + cost_hourly(c, m)


def grad_and_hessian_J(c, m, lam, gamma=GAMMA):
    """Analityczny gradient i macierz Hessego funkcji J(c, m)."""
    w = work_per_req(m)
    wp = work_deriv(m)
    wpp = work_deriv2(m)
    d = c - lam * w

    tc = -w / (d ** 2)
    tm = (c * wp) / (d ** 2)

    tcc = (2.0 * w) / (d ** 3)
    tmm = (c * wpp * d + 2.0 * lam * c * (wp ** 2)) / (d ** 3)
    tcm = -(wp * (c + lam * w)) / (d ** 3)

    grad = np.array([gamma * tc + P_C, gamma * tm + P_M])
    hess = gamma * np.array([[tcc, tcm], [tcm, tmm]])
    return grad, hess


def solve_lagrange_sla(lam, t_sla=T_SLA):
    """Rozwiązanie analityczne minimalizacji kosztu przy ograniczeniu T <= t_sla."""
    rate_eff = lam + 1.0 / t_sla
    m_star = ((ALPHA * A_CACHE * P_C / P_M) * rate_eff) ** (1.0 / (ALPHA + 1.0))
    w_star = work_per_req(m_star)
    c_star = rate_eff * w_star
    k_star = cost_hourly(c_star, m_star)
    mu_star = P_C * w_star / (t_sla ** 2)
    return c_star, m_star, k_star, mu_star


def solve_unconstrained_J(lam, gamma=GAMMA):
    """Numeryczne wyznaczenie minimum bezwarunkowego J(c, m) metodą BFGS."""
    c0, m0, _, _ = solve_lagrange_sla(lam, T_SLA)
    x0 = np.array([c0 * 1.25, m0])

    def fun(x):
        c, m = x
        if m <= 0.1 or c <= lam * work_per_req(m) + 1e-4:
            return 1e9
        return float(objective_J(c, m, lam, gamma))

    def jac(x):
        c, m = x
        if m <= 0.1 or c <= lam * work_per_req(m) + 1e-4:
            return np.array([0.0, 0.0])
        g, _ = grad_and_hessian_J(c, m, lam, gamma)
        return g

    res = minimize(fun, x0, jac=jac, method="BFGS", options={"gtol": 1e-11})
    return res.x[0], res.x[1], res.fun


# 1. Obliczenia dla punktu odniesienia LAMBDA_0
c_unc, m_unc, j_unc = solve_unconstrained_J(LAMBDA_0, GAMMA)
grad_unc, hess_unc = grad_and_hessian_J(c_unc, m_unc, LAMBDA_0, GAMMA)
delta1 = hess_unc[0, 0]
delta2 = np.linalg.det(hess_unc)
t_unc = float(latency(c_unc, m_unc, LAMBDA_0))
k_unc = float(cost_hourly(c_unc, m_unc))

c_sla, m_sla, k_sla, mu_sla = solve_lagrange_sla(LAMBDA_0, T_SLA)
res_slsqp = minimize(
    lambda x: cost_hourly(x[0], x[1]),
    x0=[c_sla * 1.3, m_sla * 1.2],
    bounds=[(0.5, 100.0), (0.5, 200.0)],
    constraints={
        "type": "ineq",
        "fun": lambda x: T_SLA - float(latency(x[0], x[1], LAMBDA_0))
        if x[0] > LAMBDA_0 * work_per_req(x[1]) + 1e-5 else -1e3,
    },
    method="SLSQP",
    options={"ftol": 1e-12},
)

# 2. Front Pareto i losowe konfiguracje zdominowane
t_grid = np.geomspace(0.005, 0.120, 200)
pareto_c, pareto_m, pareto_k, pareto_mu = solve_lagrange_sla(LAMBDA_0, t_grid)

rng = np.random.default_rng(42)
rand_m = rng.uniform(3.0, 45.0, 2500)
rand_c = rng.uniform(2.5, 15.0, 2500)
rand_t = latency(rand_c, rand_m, LAMBDA_0)
valid = np.isfinite(rand_t) & (rand_t <= 0.125)
rand_k = cost_hourly(rand_c[valid], rand_m[valid])
rand_t_ms = rand_t[valid] * 1000.0

# 3. Symulacja 24-godzinna z wieczornym pikiem o 20:00
hours = np.linspace(0, 24, 289)
dt_h = hours[1] - hours[0]
lam_trace = (
    145.0
    - 95.0 * np.cos(2 * np.pi * (hours - 3.5) / 24.0)
    + 35.0 * np.exp(-0.5 * ((hours - 13.0) / 2.2) ** 2)
    + 215.0 * np.exp(-0.5 * ((hours - 20.0) / 0.65) ** 2)
)
lam_trace = np.clip(lam_trace, 35.0, None)

c_2d, m_2d, k_2d, _ = solve_lagrange_sla(lam_trace, T_SLA)
t_2d = latency(c_2d, m_2d, lam_trace)

idx_peak = int(np.argmax(lam_trace))
c_stat = np.full_like(hours, c_2d[idx_peak])
m_stat = np.full_like(hours, m_2d[idx_peak])

M_LOW, M_HIGH = 6.0, 32.0
c_hpa_low = (lam_trace + 1.0 / T_SLA) * work_per_req(M_LOW)
c_hpa_high = (lam_trace + 1.0 / T_SLA) * work_per_req(M_HIGH)

# Rozbicie kosztów dobowych na składową CPU i RAM
cpu_2d = float(np.trapezoid(P_C * c_2d, hours))
ram_2d = float(np.trapezoid(P_M * m_2d, hours))
daily_2d = cpu_2d + ram_2d

cpu_stat = float(np.trapezoid(P_C * c_stat, hours))
ram_stat = float(np.trapezoid(P_M * m_stat, hours))
daily_stat = cpu_stat + ram_stat

cpu_low = float(np.trapezoid(P_C * c_hpa_low, hours))
ram_low = float(np.trapezoid(np.full_like(hours, P_M * M_LOW), hours))
daily_hpa_low = cpu_low + ram_low

cpu_high = float(np.trapezoid(P_C * c_hpa_high, hours))
ram_high = float(np.trapezoid(np.full_like(hours, P_M * M_HIGH), hours))
daily_hpa_high = cpu_high + ram_high

slack_stat_cpu = float(np.mean((c_stat - c_2d) / c_stat)) * 100.0

# 4. Próba kontrolna: reaktywny autoskaler z opóźnieniem 15 min i 5% zapasem CPU
lag_steps = 3
c_lag = 1.05 * np.concatenate([np.full(lag_steps, c_2d[0]), c_2d[:-lag_steps]])
m_lag = np.concatenate([np.full(lag_steps, m_2d[0]), m_2d[:-lag_steps]])
t_lag = latency(c_lag, m_lag, lam_trace)
t_lag_ms = np.where(np.isfinite(t_lag), np.minimum(t_lag * 1000.0, 220.0), 220.0)
sla_violations_min = int(np.sum(t_lag_ms > T_SLA * 1000.0) * (dt_h * 60))

# Raport tekstowy
print(f"1. Minimum bezwarunkowe J(c, m) przy lambda = {LAMBDA_0:.0f} RPS, gamma = {GAMMA}")
print(f"   c* = {c_unc:.4f} vCPU, m* = {m_unc:.4f} GB, T* = {t_unc*1000:.2f} ms, K* = ${k_unc:.4f}/h")
print(f"   ||grad J(c*, m*)|| = {np.linalg.norm(grad_unc):.2e}")
print(f"   Minory Sylvestera: Delta_1 = {delta1:.5f} > 0, Delta_2 = {delta2:.7f} > 0")

print(f"\n2. Minimum warunkowe Lagrange'a dla SLA = {T_SLA*1000:.0f} ms")
print(f"   Analitycznie: c* = {c_sla:.4f} vCPU, m* = {m_sla:.4f} GB, K* = ${k_sla:.4f}/h")
print(f"   Numerycznie SLSQP: c = {res_slsqp.x[0]:.4f} vCPU, m = {res_slsqp.x[1]:.4f} GB, roznica = {np.hypot(c_sla-res_slsqp.x[0], m_sla-res_slsqp.x[1]):.2e}")
print(f"   Mnoznik Lagrange'a: mu* = ${mu_sla/1000:.5f}/(h*ms), czyli ${mu_sla:.3f}/(h*s)")
print(f"   Wykorzystanie CPU w optimum: rho* = {LAMBDA_0 * work_per_req(m_sla) / c_sla:.1%}")

print(f"\n3. Symulacja dobowa dla ruchu od {lam_trace.min():.0f} do {lam_trace.max():.0f} RPS")
print(f"   Statyczny przydzial pod szczyt: ${daily_stat:.2f}/dobe | CPU: ${cpu_stat:.2f}, RAM: ${ram_stat:.2f}, zapas CPU: {slack_stat_cpu:.1f}%")
print(f"   1D HPA przy RAM = {M_LOW:.0f} GB:       ${daily_hpa_low:.2f}/dobe | CPU: ${cpu_low:.2f}, RAM: ${ram_low:.2f}, +{(daily_hpa_low/daily_2d - 1)*100:.1f}% vs 2D")
print(f"   1D HPA przy RAM = {M_HIGH:.0f} GB:      ${daily_hpa_high:.2f}/dobe | CPU: ${cpu_high:.2f}, RAM: ${ram_high:.2f}, +{(daily_hpa_high/daily_2d - 1)*100:.1f}% vs 2D")
print(f"   Dynamiczna optymalizacja 2D:    ${daily_2d:.2f}/dobe | CPU: ${cpu_2d:.2f}, RAM: ${ram_2d:.2f}, oszczednosc {(1 - daily_2d/daily_stat)*100:.1f}%")
print(f"   Kontrola z opoznieniem 15 min:  przekroczenie SLA przez {sla_violations_min} min/dobe, szczyt T = {np.max(t_lag_ms):.1f} ms")


# ======================== WIZUALIZACJA ========================
plt.rcParams.update({
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.edgecolor": "#cbd5e1",
    "axes.linewidth": 0.9,
    "axes.labelcolor": "#1e293b",
    "xtick.color": "#334155",
    "ytick.color": "#334155",
})


def clean_axes(ax, title):
    ax.set_title(title, fontsize=10.8, fontweight="bold", color=NAVY, loc="left", pad=9)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(True, linestyle="--", linewidth=0.55, color="#cbd5e1", alpha=0.75)


# -------- RYSUNEK 1: Analiza matematyczna funkcji wielu zmiennych --------
fig1 = plt.figure(figsize=(13.6, 9.6))
gs1 = GridSpec(2, 2, figure=fig1, hspace=0.34, wspace=0.28,
               left=0.06, right=0.93, top=0.90, bottom=0.07)

# Panel A: Gładka powierzchnia 3D funkcji J(c, m) dopasowana do brzegu dziedziny
ax_3d = fig1.add_subplot(gs1[0, 0], projection="3d")
m3_vec = np.linspace(9.0, 34.0, 65)
margin_vec = np.geomspace(0.14, 4.6, 65)
M3, MARG = np.meshgrid(m3_vec, margin_vec)
C3 = LAMBDA_0 * work_per_req(M3) + MARG
J3 = objective_J(C3, M3, LAMBDA_0, GAMMA)

ax_3d.plot_surface(M3, C3, J3, cmap="YlGnBu_r", edgecolor="none",
                   alpha=0.90, antialiased=True, rstride=2, cstride=2)
ax_3d.contour(M3, C3, J3, zdir="z", offset=0.20, levels=12, cmap="YlGnBu_r", linewidths=0.85)
ax_3d.scatter([m_unc], [c_unc], [j_unc + 0.008], color=TERRA, s=80, edgecolor="white",
              linewidth=1.1, zorder=10, label=f"min globalne: {m_unc:.1f} GB, {c_unc:.2f} vCPU")
ax_3d.plot([m_unc, m_unc], [c_unc, c_unc], [0.20, j_unc], color=TERRA, ls="--", lw=1.4)
ax_3d.set_zlim(0.20, 0.65)
ax_3d.view_init(elev=26, azim=-126)
ax_3d.set_xlabel("RAM m [GB]", labelpad=6, fontsize=9)
ax_3d.set_ylabel("CPU c [vCPU]", labelpad=6, fontsize=9)
ax_3d.set_zlabel("J(c, m) [USD/h]", labelpad=5, fontsize=9)
ax_3d.set_title("A. Powierzchnia 3D funkcji celu J(c, m)", fontsize=10.8,
                fontweight="bold", color=NAVY, loc="left", pad=8)
ax_3d.xaxis.pane.fill = False
ax_3d.yaxis.pane.fill = False
ax_3d.zaxis.pane.fill = False
ax_3d.legend(loc="upper right", fontsize=8.0, frameon=True, facecolor="white", framealpha=0.92)

# Panel B: Metoda mnożników Lagrange'a na płaszczyźnie zasobów (m, c)
ax_lag = fig1.add_subplot(gs1[0, 1])
clean_axes(ax_lag, "B. Mnożniki Lagrange'a: styczność izokosztu i krzywej SLA")
m_ln = np.linspace(6.0, 38.0, 220)
c_stab = LAMBDA_0 * work_per_req(m_ln)
c_sla_ln = (LAMBDA_0 + 1.0 / T_SLA) * work_per_req(m_ln)

ax_lag.fill_between(m_ln, 2.0, np.minimum(c_stab, 10.5), color="#fee2e2", alpha=0.85,
                    label="strefa niestabilności kolejki: ρ ≥ 1")
ax_lag.plot(m_ln, c_stab, color=TERRA, lw=1.4, ls=":")
ax_lag.fill_between(m_ln, c_sla_ln, 10.5, color="#e0f2fe", alpha=0.45,
                    label="obszar dopuszczalny: T ≤ 30 ms")
ax_lag.plot(m_ln, c_sla_ln, color=NAVY, lw=2.4, label="granica SLA: T(c, m) = 30 ms")

for k_val, style in [(k_sla * 0.85, ":"), (k_sla, "-"), (k_sla * 1.25, "--")]:
    c_iso = (k_val - P_M * m_ln) / P_C
    lbl = f"izokoszt optymalny K* = ${k_sla:.3f}/h" if np.isclose(k_val, k_sla) else None
    ax_lag.plot(m_ln, c_iso, color=GOLD, ls=style, lw=2.2 if lbl else 1.2, label=lbl)

dm_v, dc_v = 2.6, 2.0
ax_lag.annotate("", xy=(m_sla + dm_v, c_sla + dc_v), xytext=(m_sla, c_sla),
                arrowprops=dict(arrowstyle="->", color=GOLD, lw=2.3))
ax_lag.annotate("", xy=(m_sla - dm_v, c_sla - dc_v), xytext=(m_sla, c_sla),
                arrowprops=dict(arrowstyle="->", color=TERRA, lw=2.3))
ax_lag.text(m_sla + dm_v + 0.6, c_sla + dc_v - 0.15, "∇K", color="#b45309", fontweight="bold", fontsize=10.5)
ax_lag.text(m_sla - dm_v - 2.3, c_sla - dc_v - 0.15, "∇T", color=TERRA, fontweight="bold", fontsize=10.5)

ax_lag.scatter([m_sla], [c_sla], s=95, color=TEAL, edgecolor="white", linewidth=1.3, zorder=6,
               label=f"optimum SLA: {m_sla:.1f} GB, {c_sla:.2f} vCPU")
ax_lag.set_xlim(6, 38)
ax_lag.set_ylim(2.0, 10.5)
ax_lag.set_xlabel("Przydzielona pamięć RAM m [GB]")
ax_lag.set_ylabel("Moc obliczeniowa c [vCPU]")
ax_lag.legend(loc="upper right", fontsize=7.8, frameon=True, facecolor="white", framealpha=0.92)

# Panel C: Front Pareto w przestrzeni kryteriów (K, T)
ax_par = fig1.add_subplot(gs1[1, 0])
clean_axes(ax_par, "C. Front Pareto: konflikt kosztu i czasu odpowiedzi")
ax_par.scatter(rand_k, rand_t_ms, s=11, color="#94a3b8", alpha=0.35, edgecolors="none",
               label="losowe konfiguracje zdominowane")
ax_par.plot(pareto_k, t_grid * 1000.0, color=TEAL, lw=2.8, label="front Pareto")
ax_par.scatter([k_sla], [T_SLA * 1000.0], s=105, color=NAVY, edgecolor="white", linewidth=1.2,
               zorder=6, label=f"punkt SLA 30 ms, ${k_sla:.3f}/h")
ax_par.scatter([k_unc], [t_unc * 1000.0], s=95, color=TERRA, marker="D", edgecolor="white",
               linewidth=1.1, zorder=6, label=f"min J dla γ = {GAMMA}: {t_unc*1000:.1f} ms")
ax_par.annotate("punkt kolankowy\nfrontu Pareto", xy=(k_sla + 0.015, 27), xytext=(0.42, 54),
                arrowprops=dict(arrowstyle="->", color=NAVY, lw=1.3),
                fontsize=8.6, color=NAVY, fontweight="bold")
ax_par.set_xlim(0.20, 0.78)
ax_par.set_ylim(0, 115)
ax_par.set_xlabel("Koszt chmury K(c, m) [USD/h]")
ax_par.set_ylabel("Średni czas odpowiedzi T [ms]")
ax_par.legend(loc="upper right", fontsize=8.0, frameon=True, facecolor="white", framealpha=0.92)

# Panel D: Cena dualna SLA w funkcji T_max
ax_mu = fig1.add_subplot(gs1[1, 1])
clean_axes(ax_mu, "D. Koszt optymalny i cena dualna SLA μ*")
ax_mu.plot(t_grid * 1000.0, pareto_k, color=NAVY, lw=2.4, label="koszt optymalny K* [USD/h]")
ax_mu.axvline(T_SLA * 1000.0, color=SLATE, ls=":", lw=1.3)
ax_mu.text(T_SLA * 1000.0 + 1.8, 0.405, "SLA = 30 ms", fontsize=8.4, color=SLATE, fontweight="bold")
ax_mu.set_xlabel("Wymagany próg SLA T_max [ms]")
ax_mu.set_ylabel("Koszt optymalny K* [USD/h]", color=NAVY)
ax_mu.tick_params(axis="y", labelcolor=NAVY)
ax_mu.set_xlim(5, 100)

ax_mu_r = ax_mu.twinx()
ax_mu_r.spines["top"].set_visible(False)
ax_mu_r.plot(t_grid * 1000.0, pareto_mu / 1000.0, color=TERRA, lw=2.2, ls="--",
             label="cena dualna μ* [USD/(h·ms)]")
ax_mu_r.set_ylabel("Cena dualna μ* [USD/(h·ms)], skala log", color=TERRA)
ax_mu_r.tick_params(axis="y", labelcolor=TERRA)
ax_mu_r.set_yscale("log")

h1, l1 = ax_mu.get_legend_handles_labels()
h2, l2 = ax_mu_r.get_legend_handles_labels()
ax_mu.legend(h1 + h2, l1 + l2, loc="center right", fontsize=8.0, frameon=True, facecolor="white", framealpha=0.92)

fig1.suptitle("Analiza matematyczna optymalizacji zasobów chmury dla λ₀ = 150 żądań/s",
              fontsize=13.5, fontweight="bold", color=NAVY, y=0.965)
fig1.savefig("wykres_analiza_2d.png", dpi=160, facecolor="white")
plt.close(fig1)


# -------- RYSUNEK 2: Symulacja dobowa i porównanie strategii --------
fig2 = plt.figure(figsize=(13.6, 8.8))
gs2 = GridSpec(2, 2, figure=fig2, height_ratios=[1.05, 1.0], hspace=0.38, wspace=0.28,
               left=0.105, right=0.93, top=0.895, bottom=0.08)

# Panel A (pełna szerokość): Dobowe obciążenie i optymalny przydział 2D
ax_top = fig2.add_subplot(gs2[0, :])
clean_axes(ax_top, "A. Przebieg dobowy obciążenia oraz dynamiczny przydział CPU i RAM")
ax_top.fill_between(hours, 0, lam_trace / 50.0, color="#e2e8f0", alpha=0.75,
                    label="obciążenie λ(t) [skala: 1 jedn. = 50 RPS]")
ax_top.plot(hours, c_2d, color=NAVY, lw=2.5, label="optymalna moc obliczeniowa c*(t) [vCPU]")
ax_top.set_xlim(0, 24)
ax_top.set_xticks(range(0, 25, 2))
ax_top.set_xlabel("Godzina doby")
ax_top.set_ylabel("CPU c*(t) [vCPU]  /  λ(t) ÷ 50", color=NAVY)
ax_top.tick_params(axis="y", labelcolor=NAVY)

ax_top_r = ax_top.twinx()
ax_top_r.spines["top"].set_visible(False)
ax_top_r.plot(hours, m_2d, color=TEAL, lw=2.4, ls="--", label="optymalna pamięć RAM m*(t) [GB]")
ax_top_r.set_ylabel("Pamięć RAM m*(t) [GB]", color=TEAL)
ax_top_r.tick_params(axis="y", labelcolor=TEAL)

ax_top.annotate(f"pik wieczorny: {lam_trace.max():.0f} RPS\n{c_2d[idx_peak]:.2f} vCPU, {m_2d[idx_peak]:.1f} GB RAM",
                xy=(20.0, c_2d[idx_peak]), xytext=(14.0, 7.6),
                arrowprops=dict(arrowstyle="->", color=TERRA, lw=1.5),
                fontsize=8.6, color=TERRA, fontweight="bold")

ht1, lt1 = ax_top.get_legend_handles_labels()
ht2, lt2 = ax_top_r.get_legend_handles_labels()
ax_top.legend(ht1 + ht2, lt1 + lt2, loc="upper left", fontsize=8.3, frameon=True, facecolor="white", framealpha=0.92)

# Panel B (lewy dół): Poziomy wykres skumulowany kosztów CPU vs RAM
ax_bar = fig2.add_subplot(gs2[1, 0])
clean_axes(ax_bar, "B. Dobowy koszt strategii w podziale na CPU i RAM")
strat_labels = [
    "Optymalny 2D\nc* oraz m*",
    f"1D HPA\nRAM {M_HIGH:.0f} GB",
    f"1D HPA\nRAM {M_LOW:.0f} GB",
    "Statyczny\npod szczyt",
]
cpu_parts = np.array([cpu_2d, cpu_high, cpu_low, cpu_stat])
ram_parts = np.array([ram_2d, ram_high, ram_low, ram_stat])
totals = cpu_parts + ram_parts
y_pos = np.arange(len(strat_labels))

ax_bar.barh(y_pos, cpu_parts, height=0.55, color=NAVY, alpha=0.90, label="koszt CPU")
ax_bar.barh(y_pos, ram_parts, left=cpu_parts, height=0.55, color=TEAL, alpha=0.82, label="koszt RAM")
for y, tot in zip(y_pos, totals):
    diff_pct = (tot / daily_2d - 1.0) * 100.0
    suffix = "baza" if np.isclose(tot, daily_2d) else f"+{diff_pct:.0f}%"
    ax_bar.text(tot + 0.24, y, f"${tot:.2f}, {suffix}", va="center", ha="left",
                fontsize=8.6, fontweight="bold", color="#1e293b")

ax_bar.set_yticks(y_pos)
ax_bar.set_yticklabels(strat_labels, fontsize=8.7)
ax_bar.set_xlim(0, max(totals) * 1.30)
ax_bar.set_xlabel("Koszt dobowy [USD / 24h]")
ax_bar.legend(loc="lower right", fontsize=8.2, frameon=True, facecolor="white", framealpha=0.92)

# Panel C (prawy dół): Próba kontrolna z 15-minutowym opóźnieniem autoskalera
ax_ctrl = fig2.add_subplot(gs2[1, 1])
clean_axes(ax_ctrl, "C. Próba kontrolna: 15-minutowe opóźnienie reakcji")
ax_ctrl.plot(hours, t_2d * 1000.0, color=TEAL, lw=2.2, label="idealny przydział 2D: stałe 30 ms")
ax_ctrl.plot(hours, t_lag_ms, color=TERRA, lw=2.2, label="reaktywny autoskaler z buforem 5%")
ax_ctrl.axhline(T_SLA * 1000.0, color=SLATE, ls=":", lw=1.1)
ax_ctrl.fill_between(hours, T_SLA * 1000.0, t_lag_ms, where=(t_lag_ms > T_SLA * 1000.0),
                     color=TERRA, alpha=0.20, label=f"przekroczenie SLA: {sla_violations_min} min")
ax_ctrl.annotate(f"szczyt opóźnienia: {np.max(t_lag_ms):.1f} ms",
                 xy=(19.5, np.max(t_lag_ms)), xytext=(16.1, 155),
                 arrowprops=dict(arrowstyle="->", color=TERRA, lw=1.3),
                 fontsize=8.5, color=TERRA, fontweight="bold")
ax_ctrl.set_xlim(15.5, 23.5)
ax_ctrl.set_ylim(0, 195)
ax_ctrl.set_xlabel("Godzina doby, okno wieczornego piku")
ax_ctrl.set_ylabel("Średni czas odpowiedzi T(t) [ms]")
ax_ctrl.legend(loc="upper right", fontsize=8.0, frameon=True, facecolor="white", framealpha=0.92)

fig2.suptitle("Symulacja 24-godzinnego obciążenia chmury: porównanie strategii alokacji zasobów",
              fontsize=13.5, fontweight="bold", color=NAVY, y=0.962)
fig2.savefig("wykres_symulacja_24h.png", dpi=160, facecolor="white")
plt.close(fig2)

try:
    from IPython.display import Image, display
    display(Image(filename="wykres_analiza_2d.png"))
    display(Image(filename="wykres_symulacja_24h.png"))
except ImportError:
    pass
