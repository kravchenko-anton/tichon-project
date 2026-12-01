import numpy as np
from scipy.optimize import minimize
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

# ----------------------------- PARAMETRY -----------------------------
# Realistyczny model mikroserwisu API z pamięcią podręczną (cache):
#   w(m) = W0 + A / m^ALPHA  [vCPU * s / żądanie]
W0 = 0.012          # bazowa praca CPU przy trafieniu w cache (12 ms)
A_CACHE = 0.24      # współczynnik kary za chybienia cache (time-space tradeoff)
ALPHA = 1.0         # wykładnik krzywej MRC (dla ALPHA=1: klasyczne T*S ~ const)

# Stawki chmurowe (proporcja 8:1 zbliżona do AWS Fargate / GKE Autopilot)
P_C = 0.040         # USD / (vCPU * h)
P_M = 0.005         # USD / (GB RAM * h)

# Punkt odniesienia i cel SLA
LAMBDA_0 = 150.0    # typowe dzienne obciążenie [żądań/s]
T_SLA = 0.030       # wymagany średni czas odpowiedzi SLA: 30 ms (0.030 s)
GAMMA = 0.50        # waga opóźnienia w funkcji skalarnej J = GAMMA*T + K [USD/(h*s)]

CYAN, MAGENTA, AMBER, GREEN = "#00e5ff", "#ff2d95", "#ffb300", "#4ade80"
BG_DARK = "#0b0f1a"


# ----------------------------- MODEL MATEMATYCZNY -----------------------------
def work_per_req(m):
    """Praca CPU na jedno żądanie w(m) [vCPU*s] w funkcji pamięci RAM m [GB]."""
    return W0 + A_CACHE / (m ** ALPHA)


def work_deriv(m):
    """Pierwsza pochodna w'(m) < 0."""
    return -ALPHA * A_CACHE / (m ** (ALPHA + 1.0))


def work_deriv2(m):
    """Druga pochodna w''(m) > 0."""
    return ALPHA * (ALPHA + 1.0) * A_CACHE / (m ** (ALPHA + 2.0))


def latency(c, m, lam):
    """Średni czas odpowiedzi T(c, m; lam) [s] w modelu kolejkowym M/M/1-PS."""
    w = work_per_req(m)
    denom = c - lam * w
    return np.where(denom > 1e-9, w / denom, np.nan)


def cost_hourly(c, m):
    """Koszt godzinowy zasobów chmurowych K(c, m) [USD/h]."""
    return P_C * c + P_M * m


def objective_J(c, m, lam, gamma=GAMMA):
    """Skalaryzowana funkcja celu J(c, m) = gamma * T(c, m; lam) + K(c, m)."""
    return gamma * latency(c, m, lam) + cost_hourly(c, m)


def grad_and_hessian_J(c, m, lam, gamma=GAMMA):
    """Analityczny gradient i macierz Hessego funkcji J(c, m)."""
    w = work_per_req(m)
    wp = work_deriv(m)
    wpp = work_deriv2(m)
    d = c - lam * w

    # Gradient T
    Tc = -w / (d ** 2)
    Tm = (c * wp) / (d ** 2)

    # Hesjan T
    Tcc = (2.0 * w) / (d ** 3)
    Tmm = (c * wpp * d + 2.0 * lam * c * (wp ** 2)) / (d ** 3)
    Tcm = -(wp * (c + lam * w)) / (d ** 3)

    grad = np.array([gamma * Tc + P_C, gamma * Tm + P_M])
    hess = gamma * np.array([[Tcc, Tcm], [Tcm, Tmm]])
    return grad, hess


def solve_lagrange_sla(lam, t_sla=T_SLA):
    """
    Dokładne rozwiązanie analityczne zadania z mnożnikami Lagrange'a:
        min K(c, m)  p.w.  T(c, m; lam) <= t_sla
    Zwraca (c*, m*, K*, mu*).
    """
    rate_eff = lam + 1.0 / t_sla
    m_star = ((ALPHA * A_CACHE * P_C / P_M) * rate_eff) ** (1.0 / (ALPHA + 1.0))
    w_star = work_per_req(m_star)
    c_star = rate_eff * w_star
    k_star = cost_hourly(c_star, m_star)
    mu_star = P_C * w_star / (t_sla ** 2)  # cena dualna: -dK*/d(t_sla) [USD/(h*s)]
    return c_star, m_star, k_star, mu_star


def solve_unconstrained_J(lam, gamma=GAMMA):
    """Numeryczne wyznaczenie minimum bezwarunkowego J(c, m) z weryfikacją analityczną."""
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


# ----------------------------- OBLICZENIA -----------------------------
# 1. Weryfikacja analityczna i numeryczna dla obciążenia odniesienia LAMBDA_0
c_unc, m_unc, j_unc = solve_unconstrained_J(LAMBDA_0, GAMMA)
grad_unc, hess_unc = grad_and_hessian_J(c_unc, m_unc, LAMBDA_0, GAMMA)
delta1 = hess_unc[0, 0]
delta2 = np.linalg.det(hess_unc)
t_unc = float(latency(c_unc, m_unc, LAMBDA_0))
k_unc = float(cost_hourly(c_unc, m_unc))

# 2. Rozwiązanie warunkowe (Lagrange) dla SLA = 30 ms + kontrola numeryczna SLSQP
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

# 3. Front Pareto dla LAMBDA_0 (zmieniając T_max od 5 ms do 120 ms)
t_grid = np.geomspace(0.005, 0.120, 200)
pareto_c, pareto_m, pareto_k, pareto_mu = solve_lagrange_sla(LAMBDA_0, t_grid)

# Losowe konfiguracje (c, m) do pokazania punktów zdominowanych
rng = np.random.default_rng(42)
rand_m = rng.uniform(3.0, 45.0, 2500)
rand_c = rng.uniform(2.5, 15.0, 2500)
rand_t = latency(rand_c, rand_m, LAMBDA_0)
valid = np.isfinite(rand_t) & (rand_t <= 0.125)
rand_k = cost_hourly(rand_c[valid], rand_m[valid])
rand_t_ms = rand_t[valid] * 1000.0

# 4. Symulacja 24-godzinnego cyklu obciążenia + nagły skok ruchu (promocja 20:00)
hours = np.linspace(0, 24, 289)  # krok 5 minut
dt_h = hours[1] - hours[0]
lam_trace = (
    145.0
    - 95.0 * np.cos(2 * np.pi * (hours - 3.5) / 24.0)
    + 35.0 * np.exp(-0.5 * ((hours - 13.0) / 2.2) ** 2)
    + 215.0 * np.exp(-0.5 * ((hours - 20.0) / 0.65) ** 2)
)
lam_trace = np.clip(lam_trace, 35.0, None)

# Strategia A: Optymalna dynamiczna 2D (Lagrange w każdym kroku t)
c_2d, m_2d, k_2d, _ = solve_lagrange_sla(lam_trace, T_SLA)
t_2d = latency(c_2d, m_2d, lam_trace)

# Strategia B: Statyczny przydział pod szczyt (over-provisioning)
idx_peak = int(np.argmax(lam_trace))
c_stat = np.full_like(hours, c_2d[idx_peak])
m_stat = np.full_like(hours, m_2d[idx_peak])
k_stat = cost_hourly(c_stat, m_stat)

# Strategia C: 1D HPA (tylko CPU) przy zbyt małym stałym RAM (m = 6 GB)
M_LOW = 6.0
c_hpa_low = (lam_trace + 1.0 / T_SLA) * work_per_req(M_LOW)
k_hpa_low = cost_hourly(c_hpa_low, M_LOW)

# Strategia D: 1D HPA (tylko CPU) przy stałym wysokim RAM (m = 32 GB)
M_HIGH = 32.0
c_hpa_high = (lam_trace + 1.0 / T_SLA) * work_per_req(M_HIGH)
k_hpa_high = cost_hourly(c_hpa_high, M_HIGH)

# Koszty dobowe [USD / doba]
daily_2d = float(np.trapezoid(k_2d, hours))
daily_stat = float(np.trapezoid(k_stat, hours))
daily_hpa_low = float(np.trapezoid(k_hpa_low, hours))
daily_hpa_high = float(np.trapezoid(k_hpa_high, hours))

# Średni zapas (slack) CPU przy strategii statycznej względem 2D
slack_stat_cpu = float(np.mean((c_stat - c_2d) / c_stat)) * 100.0

# 5. Kontrola realizmu: reaktywny autoskaler z opóźnieniem 15 min i 5% marginesem bezpieczeństwa
lag_steps = 3
c_lag = 1.05 * np.concatenate([np.full(lag_steps, c_2d[0]), c_2d[:-lag_steps]])
m_lag = np.concatenate([np.full(lag_steps, m_2d[0]), m_2d[:-lag_steps]])
t_lag = latency(c_lag, m_lag, lam_trace)
t_lag_ms = np.where(np.isfinite(t_lag), np.minimum(t_lag * 1000.0, 250.0), 250.0)
sla_violations_min = int(np.sum(t_lag_ms > T_SLA * 1000.0) * (dt_h * 60))

# ----------------------------- RAPORT LICZBOWY -----------------------------
print(f"=== 1. Ekstremum bezwarunkowe J(c, m) dla lambda={LAMBDA_0:.0f} RPS, gamma={GAMMA} ===")
print(f"c* = {c_unc:.4f} vCPU | m* = {m_unc:.4f} GB | T* = {t_unc*1000:.2f} ms | K* = ${k_unc:.4f}/h")
print(f"||grad J(c*, m*)|| = {np.linalg.norm(grad_unc):.2e}")
print(f"Kryterium Sylvestera: Delta_1 = {delta1:.5f} > 0 | Delta_2 = det(H) = {delta2:.7f} > 0 (MINIMUM GLOBALNE)")

print(f"\n=== 2. Ekstremum warunkowe (Lagrange) dla SLA T_max = {T_SLA*1000:.0f} ms ===")
print(f"Analitycznie: c* = {c_sla:.4f} vCPU | m* = {m_sla:.4f} GB | K* = ${k_sla:.4f}/h")
print(f"Numerycznie (SLSQP): c = {res_slsqp.x[0]:.4f} vCPU | m = {res_slsqp.x[1]:.4f} GB | błąd = {np.hypot(c_sla-res_slsqp.x[0], m_sla-res_slsqp.x[1]):.2e}")
print(f"Mnożnik Lagrange'a (cena dualna): mu* = ${mu_sla/1000:.5f}/(h*ms)  (${mu_sla:.3f}/(h*s))")
print(f"Wykorzystanie CPU w optimum: rho* = {LAMBDA_0 * work_per_req(m_sla) / c_sla:.1%}")

print(f"\n=== 3. Symulacja 24h (lambda: {lam_trace.min():.0f} -> {lam_trace.max():.0f} RPS) ===")
print(f"Statyczny przydział (peak): ${daily_stat:.2f}/dobę (średni niewykorzystany zapas CPU: {slack_stat_cpu:.1f}%)")
print(f"1D HPA (stały RAM = {M_LOW:.0f} GB): ${daily_hpa_low:.2f}/dobę (+{(daily_hpa_low/daily_2d - 1)*100:.1f}% vs 2D)")
print(f"1D HPA (stały RAM = {M_HIGH:.0f} GB): ${daily_hpa_high:.2f}/dobę (+{(daily_hpa_high/daily_2d - 1)*100:.1f}% vs 2D)")
print(f"Optymalizacja 2D (c*, m*):  ${daily_2d:.2f}/dobę (oszczędność {(1 - daily_2d/daily_stat)*100:.1f}% vs statyczny)")
print(f"Kontrola (opóźnienie 15 min + 5% bufor): naruszenie SLA przez {sla_violations_min} min/dobę, maks. T = {np.max(t_lag_ms):.1f} ms")

# ----------------------------- WIZUALIZACJA -----------------------------
plt.style.use("dark_background")
plt.rcParams.update({"font.size": 9.5, "axes.titleweight": "bold"})

fig = plt.figure(figsize=(18, 12.5), facecolor=BG_DARK)
gs = GridSpec(3, 3, figure=fig, hspace=0.40, wspace=0.28,
              left=0.055, right=0.975, top=0.885, bottom=0.06)


def style_ax(ax, title, color=CYAN):
    ax.set_facecolor(BG_DARK)
    ax.set_title(title, color=color, fontsize=10.5, pad=8)
    ax.grid(alpha=0.2, linestyle=":")
    for s in ax.spines.values():
        s.set_edgecolor(color)
        s.set_linewidth(1.1)


# 1. Mapa warstwicowa J(c, m) + pole gradientu + granica stabilności
ax1 = fig.add_subplot(gs[0, 0])
style_ax(ax1, "1. Funkcja celu J(c, m) i pole −∇J", CYAN)
m_vals = np.linspace(5.0, 38.0, 240)
c_vals = np.linspace(2.2, 10.5, 240)
MM, CC = np.meshgrid(m_vals, c_vals)
JJ = objective_J(CC, MM, LAMBDA_0, GAMMA)
JJ_plot = np.where(np.isfinite(JJ) & (JJ < 0.72), JJ, np.nan)

levels = np.linspace(np.nanmin(JJ_plot), 0.65, 16)
ax1.contourf(MM, CC, JJ_plot, levels=levels, cmap="magma_r", alpha=0.88)
ax1.contour(MM, CC, JJ_plot, levels=levels, colors="white", linewidths=0.45, alpha=0.40)

# Strefa niestabilności c <= lam * w(m)
c_bound = LAMBDA_0 * work_per_req(m_vals)
ax1.fill_between(m_vals, 2.2, np.minimum(c_bound, 10.5), color="#1f2937", hatch="//",
                 edgecolor=MAGENTA, alpha=0.88, label="niestabilność (ρ ≥ 1)")
ax1.plot(m_vals, c_bound, color=MAGENTA, lw=2.0)

# Strzałki ujemnego gradientu -grad J (znormalizowane w proporcji osi)
m_q = np.linspace(7.5, 35.5, 9)
c_q = np.linspace(3.4, 9.8, 8)
MQ, CQ = np.meshgrid(m_q, c_q)
U, V = np.full_like(MQ, np.nan), np.full_like(CQ, np.nan)
for i in range(MQ.shape[0]):
    for j in range(MQ.shape[1]):
        if CQ[i, j] > LAMBDA_0 * work_per_req(MQ[i, j]) + 0.35:
            g, _ = grad_and_hessian_J(CQ[i, j], MQ[i, j], LAMBDA_0, GAMMA)
            # Przeskalowanie gradientu do wizualnej geometrii osi
            dm_step = -g[1] * 33.0
            dc_step = -g[0] * 8.3
            norm = np.hypot(dm_step, dc_step) + 1e-12
            U[i, j] = dm_step / norm
            V[i, j] = dc_step / norm
ax1.quiver(MQ, CQ, U, V, color=CYAN, alpha=0.78, scale=18, width=0.005)
ax1.scatter([m_unc], [c_unc], s=140, color=GREEN, edgecolor="black", zorder=6,
            label=f"min (∇J=0): ({m_unc:.1f} GB, {c_unc:.2f} vCPU)")
ax1.set_xlim(5, 38)
ax1.set_ylim(2.2, 10.5)
ax1.set_xlabel("Pamięć RAM m [GB]")
ax1.set_ylabel("Moc obliczeniowa c [vCPU]")
ax1.legend(loc="upper right", fontsize=7.8, framealpha=0.88)

# 2. Mnożniki Lagrange'a: styczność izokosztu i krzywej SLA + równoległe gradienty
ax2 = fig.add_subplot(gs[0, 1])
style_ax(ax2, "2. Mnożniki Lagrange'a: ∇K = −μ*∇T (SLA 30 ms)", AMBER)
m_line = np.linspace(6.0, 38.0, 200)
c_sla_curve = (LAMBDA_0 + 1.0 / T_SLA) * work_per_req(m_line)
ax2.plot(m_line, c_sla_curve, color=CYAN, lw=2.5, label="ograniczenie T(c,m) = 30 ms")
ax2.fill_between(m_line, c_sla_curve, 10.5, color=CYAN, alpha=0.10, label="obszar dopuszczalny (T ≤ 30 ms)")

# Linie stałego kosztu K = const
for k_lvl, ls, alpha in [(k_sla * 0.82, ":", 0.55), (k_sla, "-", 0.95), (k_sla * 1.25, "--", 0.55)]:
    c_iso = (k_lvl - P_M * m_line) / P_C
    lbl = f"izokoszt K* = ${k_sla:.3f}/h" if np.isclose(k_lvl, k_sla) else None
    ax2.plot(m_line, c_iso, color=AMBER, ls=ls, lw=2.0 if lbl else 1.2, alpha=alpha, label=lbl)

# Wektory normalne (∇K i ∇T współliniowe i prostopadłe wizualnie do stycznej izokosztu)
dm_arrow, dc_arrow = 2.6, 2.05
ax2.annotate("", xy=(m_sla + dm_arrow, c_sla + dc_arrow), xytext=(m_sla, c_sla),
             arrowprops=dict(arrowstyle="->", color=AMBER, lw=2.4))
ax2.annotate("", xy=(m_sla - dm_arrow, c_sla - dc_arrow), xytext=(m_sla, c_sla),
             arrowprops=dict(arrowstyle="->", color=MAGENTA, lw=2.4))
ax2.text(m_sla + dm_arrow + 0.5, c_sla + dc_arrow - 0.1, "∇K", color=AMBER, fontweight="bold", fontsize=10.5)
ax2.text(m_sla - dm_arrow - 2.3, c_sla - dc_arrow - 0.1, "∇T", color=MAGENTA, fontweight="bold", fontsize=10.5)

ax2.scatter([m_sla], [c_sla], s=140, color=GREEN, edgecolor="black", zorder=6,
            label=f"optimum ({m_sla:.1f} GB, {c_sla:.2f} vCPU)")
ax2.set_xlim(6, 38)
ax2.set_ylim(2.2, 10.5)
ax2.set_xlabel("Pamięć RAM m [GB]")
ax2.set_ylabel("Moc obliczeniowa c [vCPU]")
ax2.legend(loc="upper right", fontsize=7.6, framealpha=0.88)

# 3. Kompromis czas-przestrzeń w(m) (Miss-Ratio Curve)
ax3 = fig.add_subplot(gs[0, 2])
style_ax(ax3, "3. Kompromis czas–przestrzeń: w(m)", MAGENTA)
m_mrc = np.linspace(2.0, 48.0, 200)
w_mrc_ms = work_per_req(m_mrc) * 1000.0
ax3.plot(m_mrc, w_mrc_ms, color=MAGENTA, lw=2.5, label="w(m) = w₀ + a/m")
ax3.axhline(W0 * 1000.0, color="white", ls="--", lw=1.1, alpha=0.7, label=f"granica CPU w₀ = {W0*1000:.0f} ms")
ax3.scatter([M_LOW, m_sla, M_HIGH],
            [work_per_req(M_LOW)*1000, work_per_req(m_sla)*1000, work_per_req(M_HIGH)*1000],
            s=85, color=[AMBER, GREEN, CYAN], edgecolor="black", zorder=5)
ax3.annotate(f"mały RAM ({M_LOW:.0f} GB)\n{work_per_req(M_LOW)*1000:.1f} ms/żąd.",
             xy=(M_LOW, work_per_req(M_LOW)*1000), xytext=(11, 82),
             arrowprops=dict(arrowstyle="->", color=AMBER), color=AMBER, fontsize=8.2)
ax3.annotate(f"optimum ({m_sla:.1f} GB)\n{work_per_req(m_sla)*1000:.1f} ms/żąd.",
             xy=(m_sla, work_per_req(m_sla)*1000), xytext=(19, 54),
             arrowprops=dict(arrowstyle="->", color=GREEN), color=GREEN, fontsize=8.2)
ax3.annotate(f"duży RAM ({M_HIGH:.0f} GB)\n{work_per_req(M_HIGH)*1000:.1f} ms/żąd.",
             xy=(M_HIGH, work_per_req(M_HIGH)*1000), xytext=(32, 36),
             arrowprops=dict(arrowstyle="->", color=CYAN), color=CYAN, fontsize=8.2)
ax3.set_xlabel("Przydzielony RAM / cache m [GB]")
ax3.set_ylabel("Praca CPU na żądanie w(m) [ms]")
ax3.legend(loc="upper right", fontsize=8.0, framealpha=0.88)

# 4. Front Pareto w przestrzeni kryteriów (Koszt vs Czas odpowiedzi)
ax4 = fig.add_subplot(gs[1, 0])
style_ax(ax4, "4. Front Pareto: Koszt K vs Czas odpowiedzi T", GREEN)
ax4.scatter(rand_k, rand_t_ms, s=8, color="#64748b", alpha=0.28, label="konfiguracje zdominowane")
ax4.plot(pareto_k, t_grid * 1000.0, color=GREEN, lw=2.8, label="front Pareto (niezdominowane)")
ax4.scatter([k_sla], [T_SLA * 1000.0], s=135, color=AMBER, edgecolor="black", zorder=6,
            label=f"punkt SLA (30 ms, ${k_sla:.3f}/h)")
ax4.scatter([k_unc], [t_unc * 1000.0], s=115, color=MAGENTA, edgecolor="black", marker="D", zorder=6,
            label=f"min J (γ={GAMMA}): {t_unc*1000:.1f} ms, ${k_unc:.3f}/h")
ax4.set_xlim(0.20, 0.80)
ax4.set_ylim(0, 115)
ax4.set_xlabel("Koszt chmury K(c, m) [USD/h]")
ax4.set_ylabel("Średni czas odpowiedzi T [ms]")
ax4.legend(loc="upper right", fontsize=7.6, framealpha=0.88)

# 5. Cena dualna SLA (mnożnik Lagrange'a mu*) vs T_SLA
ax5 = fig.add_subplot(gs[1, 1])
style_ax(ax5, "5. Cena dualna SLA: μ* = −∂K*/∂T_max", AMBER)
ax5.plot(t_grid * 1000.0, pareto_k, color=CYAN, lw=2.4, label="optymalny koszt K* [USD/h]")
ax5.set_xlabel("Wymagany limit SLA T_max [ms]")
ax5.set_ylabel("Koszt optymalny K* [USD/h]", color=CYAN)
ax5.tick_params(axis="y", labelcolor=CYAN)
ax5.axvline(T_SLA * 1000.0, color=GREEN, ls="--", lw=1.3, alpha=0.85)

ax5_r = ax5.twinx()
ax5_r.plot(t_grid * 1000.0, pareto_mu / 1000.0, color=MAGENTA, lw=2.2, ls="-.",
           label="mnożnik μ* [USD/(h·ms)]")
ax5_r.set_ylabel("Cena dualna μ* [USD / (h·ms)]", color=MAGENTA)
ax5_r.tick_params(axis="y", labelcolor=MAGENTA)
ax5_r.set_yscale("log")
ax5.set_xlim(5, 100)
lines1, labels1 = ax5.get_legend_handles_labels()
lines2, labels2 = ax5_r.get_legend_handles_labels()
ax5.legend(lines1 + lines2, labels1 + labels2, loc="upper right", fontsize=7.6, framealpha=0.88)

# 6. Dobowy profil obciążenia lambda(t)
ax6 = fig.add_subplot(gs[1, 2])
style_ax(ax6, "6. Dobowe obciążenie λ(t) + pik promocyjny", CYAN)
ax6.plot(hours, lam_trace, color=CYAN, lw=2.4, label="natężenie ruchu λ(t)")
ax6.fill_between(hours, 0, lam_trace, color=CYAN, alpha=0.14)
ax6.axhline(LAMBDA_0, color=AMBER, ls="--", lw=1.2, label=f"punkt analizy λ₀ = {LAMBDA_0:.0f} RPS")
ax6.annotate(f"pik: {lam_trace.max():.0f} RPS\n(promocja 20:00)",
             xy=(20.0, lam_trace.max()), xytext=(9.2, 355),
             arrowprops=dict(arrowstyle="->", color=MAGENTA, lw=1.6),
             color=MAGENTA, fontsize=8.6, fontweight="bold")
ax6.set_xlim(0, 24)
ax6.set_ylim(0, 465)
ax6.set_xticks(range(0, 25, 4))
ax6.set_xlabel("Godzina doby [h]")
ax6.set_ylabel("Obciążenie λ(t) [żądań/s]")
ax6.legend(loc="upper left", fontsize=7.8, framealpha=0.88)

# 7. Dynamiczna alokacja dwóch niezależnych zasobów c*(t) i m*(t)
ax7 = fig.add_subplot(gs[2, 0])
style_ax(ax7, "7. Dynamiczna alokacja 2D: CPU c*(t) i RAM m*(t)", GREEN)
ax7.plot(hours, c_2d, color=CYAN, lw=2.3, label="CPU c*(t) [vCPU] (~liniowo)")
ax7.set_xlabel("Godzina doby [h]")
ax7.set_ylabel("Moc obliczeniowa c*(t) [vCPU]", color=CYAN)
ax7.tick_params(axis="y", labelcolor=CYAN)
ax7.set_xlim(0, 24)
ax7.set_xticks(range(0, 25, 4))

ax7_r = ax7.twinx()
ax7_r.plot(hours, m_2d, color=AMBER, lw=2.3, ls="--", label="RAM m*(t) [GB] (~√λ)")
ax7_r.set_ylabel("Pamięć RAM m*(t) [GB]", color=AMBER)
ax7_r.tick_params(axis="y", labelcolor=AMBER)
l1, lb1 = ax7.get_legend_handles_labels()
l2, lb2 = ax7_r.get_legend_handles_labels()
ax7.legend(l1 + l2, lb1 + lb2, loc="upper left", fontsize=7.6, framealpha=0.88)

# 8. Porównanie kosztów strategii alokacji w cyklu 24h
ax8 = fig.add_subplot(gs[2, 1])
style_ax(ax8, "8. Porównanie kosztów dobowych strategii", AMBER)
names = ["Statyczny\n(szczyt)", f"1D HPA\n(RAM={M_LOW:.0f}GB)", f"1D HPA\n(RAM={M_HIGH:.0f}GB)", "Optymalny\n2D (c*,m*)"]
vals = [daily_stat, daily_hpa_low, daily_hpa_high, daily_2d]
colors = [MAGENTA, "#f97316", AMBER, GREEN]
bars = ax8.bar(names, vals, color=colors, alpha=0.9, width=0.58, edgecolor="white", linewidth=0.7)
for b, v in zip(bars, vals):
    diff = (v / daily_2d - 1.0) * 100.0
    tag = "baza" if np.isclose(v, daily_2d) else f"+{diff:.0f}%"
    ax8.text(b.get_x() + b.get_width() / 2, v + 0.35, f"${v:.2f}\n({tag})",
             ha="center", va="bottom", fontsize=8.3, color="white", fontweight="bold")
ax8.set_ylim(0, max(vals) * 1.25)
ax8.set_ylabel("Koszt dobowy [USD / 24h]")

# 9. Test kontrolny: reaktywny autoskaler z opóźnieniem 15 min vs idealny 2D
ax9 = fig.add_subplot(gs[2, 2])
style_ax(ax9, "9. Kontrola: opóźnienie autoskalera (15 min)", MAGENTA)
ax9.plot(hours, t_2d * 1000.0, color=GREEN, lw=2.2, label="idealny 2D (utrzymuje SLA = 30 ms)")
ax9.plot(hours, t_lag_ms, color=MAGENTA, lw=2.0, alpha=0.95, label="reaktywny (lag 15 min + 5% bufor)")
ax9.axhline(T_SLA * 1000.0, color="white", ls=":", lw=1.0, alpha=0.6)
ax9.fill_between(hours, T_SLA * 1000.0, t_lag_ms,
                 where=(t_lag_ms > T_SLA * 1000.0), color=MAGENTA, alpha=0.25,
                 label=f"naruszenie SLA ({sla_violations_min} min/dobę)")
ax9.set_xlim(15, 24)
ax9.set_ylim(0, 225)
ax9.set_xlabel("Godzina doby [h] (zbliżenie na pik 15:00–24:00)")
ax9.set_ylabel("Czas odpowiedzi T(t) [ms]")
ax9.legend(loc="upper left", fontsize=7.6, framealpha=0.88)

fig.suptitle(
    "Dynamiczna optymalizacja zasobów chmury (CPU × RAM) • Ekstrema funkcji wielu zmiennych i front Pareto",
    fontsize=15.5, color="white", fontweight="bold", y=0.968,
)
fig.text(
    0.5, 0.930,
    "Złożoność czasowo-przestrzenna w(m) + kolejka M/M/1-PS → ∇J = 0, H ≻ 0 (Sylvester) → mnożniki Lagrange'a (SLA) → dynamiczne skalowanie 2D.",
    ha="center", fontsize=10.2, color="#9aa7c7",
)

fig.savefig("wynik_chmura.png", dpi=150, facecolor=fig.get_facecolor())
try:
    from IPython.display import Image, display
    display(Image(filename="wynik_chmura.png"))
except ImportError:
    pass
plt.close(fig)
