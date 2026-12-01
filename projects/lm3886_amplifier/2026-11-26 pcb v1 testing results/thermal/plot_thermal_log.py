# -*- coding: utf-8 -*-
"""
Post-process thermistor logs from ntc_pulsed_monitor.py.

Single figure: raw temperature vs time for each channel, with the step-response
fit on the heatsink channel. The title carries the log file name, the amplifier
dissipation, the temperature rise and the heatsink thermal resistance.
Settling time, fit terms, R_th and the LM3886 junction estimate are printed.

Step model: sum of N exponentials (Foster network) + dead time
    T(t) = T0                                              t < t0 + theta
    T(t) = T0 + sum_i K_i * (1 - exp(-s / tau_i))          s = t - t0 - theta
    T_inf = T0 + sum_i K_i
The K_i are free in sign, so N = 2 also covers the series 2nd-order (S-shaped)
response; N = 1 is plain 1st order. A sensor close to the heat source shows a
fast term (package/local spreading) on top of the slow heatsink term.

Edit SETTINGS, run with F5.
"""
import os
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
import csv
import datetime

try:
    from scipy.optimize import least_squares
except ImportError:          # falls back to grid search only
    least_squares = None

# =============================== SETTINGS ===================================
LOG_FILES = ["thermistor_log_2026_11_27_articmx6.csv"]   # one or more logs to overlay
CHANNELS  = ["heatsink", "board"]    # columns are <name>_C in the log
TIME_AXIS = "elapsed"     # "elapsed" (minutes from first sample) or "clock"
T_START_MIN, T_END_MIN = None, None  # crop window in minutes (None = all)

SMOOTH_S  = 10            # moving-average window [s] (used for prints / dT/dt only)
DTDT_SMOOTH_S = 60        # extra smoothing for dT/dt [s]
STEADY_RATE_C_PER_MIN = 0.1   # mark where |dT/dt| stays below this ...
STEADY_HOLD_MIN = 5           # ... for at least this many minutes

# Step-response fit
FIT_CHANNEL = "heatsink"  # None to skip
FIT_FROM_MIN, FIT_TO_MIN = None, None   # fit window (None = cropped range)
                          # set FIT_FROM_MIN to the moment power was switched on,
                          # so the dead time is measured from the real step
FIT_TERMS     = 2         # number of exponential terms (1, 2 or 3)
FIT_DEAD_TIME = True      # fit a dead time theta (False = step at window start)
FIT_EXTEND    = True      # draw the fitted curve on to 95 % settling
POWER_W   = "amp"         # heating power in the fit window -> R_th = dT/P
                          # number [W], "amp" = compute from AMP settings below, or None
AMBIENT_C = None          # ambient temperature; None = use fitted T0
TITLE_RISE = "fit"        # temp rise in title: "fit" (T_inf - ambient, same as R_th)
                          # or "measured" (end - start of the smoothed trace)

# Amplifier dissipation during the test (sine drive, class AB output stage)
AMP_VPP       = 14.293    # output voltage, peak-to-peak [V]
AMP_IPP       = 2.48      # output current, peak-to-peak [A]
AMP_PHASE_DEG = 52.1      # phase between V and I [deg]
RAIL_POS_V, RAIL_NEG_V = 30.35, -30.22   # supply rails [V]
AMP_IQ_A      = 0.050     # quiescent supply current [A]

# LM3886 junction estimate:  Tj = T_heatsink + P * (THETA_SENSOR + THETA_CS + THETA_JC)
THETA_JC     = 2.0        # LM3886TF isolated ~2 C/W (AN-1192); LM3886T 1 C/W (datasheet)
THETA_CS     = 0.2        # case-to-sink, thermal compound: datasheet "0.2 C/W or less"
THETA_SENSOR = 0.0        # sink under the IC -> thermistor spot (spreading)
TJ_MAX, TJ_SHUTDOWN = 150.0, 165.0     # datasheet max operating / thermal shutdown [C]

# Plot
SHOW_FIT  = True          # dashed black fit curve on the fit channel
SHOW_TJ   = False         # also draw the Tj estimate trace
COLORS    = ["C2", "C3", "C4", "C5"]   # per channel: 3rd, 4th palette colors first
FIG_SIZE_IN = (6.4, 3.6)  # same proportions/text scale as the Bode plots on the page
FONT_PT     = 14
DPI         = 200         # 6.4 x 3.6 in @ 200 dpi -> 1280 x 720 px
LEGEND_LOC = "best"       # e.g. "lower right", "center right"
SAVE_PNG  = "auto"        # "auto" = <log name>_temp.png, a file name, or None
# ===========================================================================

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "STIXGeneral", "DejaVu Serif"],
    "mathtext.fontset": "stix",
    "font.size": FONT_PT,
    "axes.titlesize": FONT_PT - 1,
    "axes.labelsize": FONT_PT,
    "xtick.labelsize": FONT_PT - 1,
    "ytick.labelsize": FONT_PT - 1,
    "legend.fontsize": FONT_PT - 1,
    "axes.linewidth": 1.0,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True,
    "axes.grid": True, "grid.linestyle": ":", "grid.linewidth": 0.8,
    "grid.color": "0.6", "grid.alpha": 1.0,
    "legend.frameon": True, "legend.fancybox": False,
    "legend.edgecolor": "black", "legend.framealpha": 1.0,
    "savefig.dpi": DPI,
})


def load(path):
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    ts = np.array([datetime.datetime.fromisoformat(r["timestamp"]) for r in rows])
    el = np.array([float(r["elapsed_s"]) for r in rows])
    data = {c: np.array([float(r[f"{c}_C"]) for r in rows]) for c in CHANNELS
            if f"{c}_C" in rows[0]}
    return ts, el, data


def movavg(x, t_s, win_s):
    if win_s is None or win_s <= 0 or len(x) < 3:
        return x
    dt = np.median(np.diff(t_s))
    n = max(1, int(round(win_s / dt)))
    if n < 2:
        return x
    k = np.ones(n) / n
    pad = np.pad(x, (n // 2, n - 1 - n // 2), mode="edge")
    return np.convolve(pad, k, mode="valid")


def crop(t_min, *arrs):
    m = np.ones_like(t_min, dtype=bool)
    if T_START_MIN is not None:
        m &= t_min >= T_START_MIN
    if T_END_MIN is not None:
        m &= t_min <= T_END_MIN
    return [a[m] for a in (t_min,) + arrs]


# ----------------------------- step-response fit ----------------------------
def basis(t, taus, theta):
    """Columns [1, 1-exp(-s/tau_1), ...] with s = max(t - theta, 0)."""
    s = np.clip(t - theta, 0.0, None)
    return np.column_stack([np.ones_like(t)] + [1 - np.exp(-s / tau) for tau in taus])


def solve_amps(t, y, taus, theta):
    """Best T0, K_i for given taus/theta (linear least squares)."""
    A = basis(t, taus, theta)
    c, *_ = np.linalg.lstsq(A, y, rcond=None)
    return c, y - A @ c


def fit_step(t_s, y, n_terms=2, dead_time=True):
    """Fit T0, K_i, tau_i, theta. Terms are added one at a time by a grid
    search over the new tau (theta is gridded with the first term), and all
    nonlinear parameters are refined together after each addition. The
    amplitudes are solved linearly at every trial (variable projection)."""
    t = t_s - t_s[0]
    span = t[-1]
    dt = np.median(np.diff(t))
    step = max(1, len(t) // 500)
    tg, yg = t[::step], y[::step]
    tau_grid = np.logspace(np.log10(max(dt, span / 2000)), np.log10(span * 10), 50)
    theta_grid = np.linspace(0, 0.2 * span, 31) if dead_time else [0.0]

    taus, theta = [], 0.0
    for k in range(n_terms):
        best = None
        for tau in tau_grid:
            if any(abs(np.log(tau / x)) < 0.2 for x in taus):
                continue
            for th in (theta_grid if k == 0 else [theta]):
                sse = np.sum(solve_amps(tg, yg, taus + [tau], th)[1] ** 2)
                if best is None or sse < best[0]:
                    best = (sse, tau, th)
        taus, theta = taus + [best[1]], best[2]

        if least_squares is not None:
            def unpack(p):
                return list(np.exp(p[:len(taus)])), (p[-1] if dead_time else 0.0)

            def resid(p):
                tt_, th_ = unpack(p)
                return solve_amps(t, y, tt_, th_)[1]

            p0 = list(np.log(taus)) + ([theta] if dead_time else [])
            lo = [np.log(dt / 10)] * len(taus) + ([0.0] if dead_time else [])
            hi = [np.log(span * 1000)] * len(taus) + ([0.5 * span] if dead_time else [])
            p0 = np.clip(p0, np.array(lo) + 1e-9, np.array(hi) - 1e-9)
            sol = least_squares(resid, p0, bounds=(lo, hi), x_scale="jac",
                                diff_step=1e-4)
            taus, theta = unpack(sol.x)

    c, r = solve_amps(t, y, taus, theta)
    order = np.argsort(taus)[::-1]                       # slowest term first
    taus = [taus[i] for i in order]
    Ks = [c[1 + i] for i in order]
    return dict(T0=c[0], Ks=Ks, taus=taus, theta=theta, K=sum(Ks),
                T_inf=c[0] + sum(Ks), rms=np.sqrt(np.mean(r ** 2)), span=span)


def model_eval(f, t):
    """Fitted temperature at times t [s] after window start."""
    c = np.r_[f["T0"], f["Ks"]]
    return basis(t, f["taus"], f["theta"]) @ c


def time_to_fraction(f, frac):
    """First time after window start where the rise reaches frac of K."""
    tt = np.linspace(0, f["theta"] + 10 * max(f["taus"]), 50001)
    rise = (model_eval(f, tt) - f["T0"]) / f["K"]
    i = np.argmax(rise >= frac)
    return tt[i] if rise[i] >= frac else np.nan
# ---------------------------------------------------------------------------


def amp_dissipation(vpp, ipp, phase_deg, v_pos, v_neg, iq):
    """Power dissipated in a class AB amplifier driving a sine into a
    (reactive) load. Each rail supplies a half-wave of the output current
    (average Ipk/pi per rail), regardless of phase; only the in-phase part
    of V*I leaves the amp as real power into the load."""
    vpk, ipk = vpp / 2, ipp / 2
    v_span = v_pos - v_neg                          # e.g. +30 - (-30) = 60 V
    p_supply_out = v_span * ipk / np.pi             # rails -> output stage
    p_load = 0.5 * vpk * ipk * np.cos(np.radians(phase_deg))
    p_q = iq * v_span                               # quiescent, rail to rail
    p_amp = p_supply_out - p_load + p_q
    z = vpk / ipk
    print(f"Amp test: {vpk:.2f} V pk, {ipk:.3f} A pk, {phase_deg:.0f} deg, "
          f"rails {v_pos:+.0f}/{v_neg:+.0f} V, Iq {iq*1000:.0f} mA")
    print(f"  load |Z| {z:.2f} ohm = {z*np.cos(np.radians(phase_deg)):.2f} R "
          f"+ j{z*np.sin(np.radians(phase_deg)):.2f} X")
    print(f"  supply {p_supply_out + p_q:.2f} W  (output {p_supply_out:.2f} + quiescent "
          f"{p_q:.2f}),  load {p_load:.2f} W real / {0.5*vpk*ipk:.2f} VA apparent")
    print(f"  amp dissipation = {p_supply_out:.2f} - {p_load:.2f} + {p_q:.2f} "
          f"= {p_amp:.2f} W")
    return p_amp


def junction_estimate(p, amb, t_sink_inf, r_sa, t_sink_max):
    """LM3886 junction temperature from the heatsink reading. The package time
    constant is seconds, so on the heatsink's minutes scale Tj just follows the
    sink: Tj(t) = T_sink(t) + P * theta_chain. Returns the Tj offset."""
    th = THETA_SENSOR + THETA_CS + THETA_JC
    dtj = p * th
    tj_inf = t_sink_inf + dtj
    print(f"  LM3886 junction: theta sensor->J = {THETA_SENSOR:.2f} + {THETA_CS:.2f} "
          f"+ {THETA_JC:.2f} = {th:.2f} C/W  ->  Tj = T_sink + {dtj:.1f} C")
    print(f"    Tj at max measured sink {t_sink_max:.1f} C: {t_sink_max + dtj:.1f} C,   "
          f"steady state (T_inf {t_sink_inf:.1f} C): {tj_inf:.1f} C")
    print(f"    margin to {TJ_MAX:.0f} C max: {TJ_MAX - tj_inf:+.1f} C,   "
          f"to {TJ_SHUTDOWN:.0f} C shutdown: {TJ_SHUTDOWN - tj_inf:+.1f} C")
    r_total = r_sa + th
    print(f"    ambient -> junction {r_total:.2f} C/W:  max ambient at this power "
          f"{TJ_MAX - p * r_total:.1f} C,  max power at {amb:.1f} C ambient "
          f"{(TJ_MAX - amb) / r_total:.1f} W")
    return dtj


if POWER_W == "amp":
    POWER_W = amp_dissipation(AMP_VPP, AMP_IPP, AMP_PHASE_DEG,
                              RAIL_POS_V, RAIL_NEG_V, AMP_IQ_A)

fig, ax = plt.subplots(figsize=FIG_SIZE_IN)
summary = []              # (file, rise_fit, rise_meas, r_th) for the fit channel
for path in LOG_FILES:
    ts, el, data = load(path)
    t_min = (el - el[0]) / 60
    fname = os.path.basename(path)
    label_pre = "" if len(LOG_FILES) == 1 else f"{os.path.splitext(fname)[0]}: "
    for ci, (ch, temp) in enumerate(data.items()):
        tm, tsc, tt = crop(t_min, ts, temp)
        if len(tm) < 3:
            continue
        x = tsc if TIME_AXIS == "clock" else tm
        color = COLORS[ci % len(COLORS)]
        ax.plot(x, tt, lw=1.2, color=color, label=f"{label_pre}{ch}")

        sm = movavg(tt, tm * 60, SMOOTH_S)
        dtdt = np.gradient(movavg(sm, tm * 60, DTDT_SMOOTH_S), tm)   # C/min
        below = (np.abs(dtdt) < STEADY_RATE_C_PER_MIN) & (tm > tm[0] + 1)
        n_hold = max(1, int(round(STEADY_HOLD_MIN / np.median(np.diff(tm)))))
        run = np.convolve(below.astype(int), np.ones(n_hold, int), "valid") == n_hold
        settled = np.where(run)[0]
        if settled.size:
            i = settled[0]
            print(f"{label_pre}{ch}: |dT/dt| < {STEADY_RATE_C_PER_MIN} C/min from "
                  f"{tm[i]:.1f} min, T = {sm[i]:.2f} C")
        print(f"{label_pre}{ch}: start {sm[0]:.2f} C, end {sm[-1]:.2f} C, "
              f"max {tt.max():.2f} C, rise {sm[-1]-sm[0]:+.2f} C")

        if FIT_CHANNEL != ch:
            continue
        rise_meas, rise_fit, r_th, c_eff = sm[-1] - sm[0], None, None, None
        mfit = np.ones_like(tm, dtype=bool)
        if FIT_FROM_MIN is not None:
            mfit &= tm >= FIT_FROM_MIN
        if FIT_TO_MIN is not None:
            mfit &= tm <= FIT_TO_MIN
        if mfit.sum() > 10:
            tf, yf = tm[mfit] * 60, tt[mfit]
            f = fit_step(tf, yf, FIT_TERMS, FIT_DEAD_TIME)
            t63, t95 = time_to_fraction(f, 0.632), time_to_fraction(f, 0.95)
            name = f"{FIT_TERMS}-term" + (" + dead time" if FIT_DEAD_TIME else "")

            if SHOW_FIT:
                t_end = max(f["span"], t95) if (FIT_EXTEND and np.isfinite(t95)) else f["span"]
                t_mod = np.linspace(0, t_end, 2000)
                if TIME_AXIS == "clock":
                    xm = [tsc[mfit][0] + datetime.timedelta(seconds=float(s)) for s in t_mod]
                else:
                    xm = tm[mfit][0] + t_mod / 60
                ax.plot(xm, model_eval(f, t_mod), "k--", lw=1.0,
                        label=f"{label_pre}{ch} fit")

            print(f"  fit ({name}): T0 {f['T0']:.2f} C, T_inf {f['T_inf']:.2f} C, "
                  f"K {f['K']:+.2f} C, dead time {f['theta']:.0f} s, "
                  f"rms resid {f['rms']*1000:.0f} mC")
            for k_i, tau_i in zip(f["Ks"], f["taus"]):
                print(f"    term: K {k_i:+7.2f} C   tau {tau_i/60:8.2f} min")
            print(f"    t63 {t63/60:.1f} min, t95 {t95/60:.1f} min after window start "
                  f"(data covers {f['span']/t95:.2f} x t95)")
            if max(f["taus"]) > f["span"] / 2:
                print(f"    WARNING: slowest tau ({max(f['taus'])/60:.0f} min) is longer than "
                      f"half the data ({f['span']/60:.0f} min) -> T_inf is an "
                      f"extrapolation; log longer for a reliable R_th")
            amb = AMBIENT_C if AMBIENT_C is not None else f["T0"]
            rise_fit = f["T_inf"] - amb
            if POWER_W:
                r_th = rise_fit / POWER_W
                t_mean = f["theta"] + np.dot(f["Ks"], f["taus"]) / f["K"]
                c_eff = t_mean / r_th
                print(f"  R_th = (T_inf - {amb:.2f}) / {POWER_W:.2f} W = {r_th:.3f} C/W,   "
                      f"C_eff = mean response time / R_th = {t_mean / r_th:.0f} J/C")
                dtj = junction_estimate(POWER_W, amb, f["T_inf"], r_th, yf.max())
                if SHOW_TJ:
                    xf = tsc[mfit] if TIME_AXIS == "clock" else tm[mfit]
                    ax.plot(xf, movavg(yf, tf, SMOOTH_S) + dtj, lw=1.2,
                            color=COLORS[(len(data)) % len(COLORS)],
                            label=f"{label_pre}{ch} $\\rightarrow T_j$ estimate")
        summary.append((fname, rise_fit, rise_meas, r_th, c_eff))

# ------------------------------- title -------------------------------------
lines = [", ".join(os.path.basename(p) for p in LOG_FILES)]
for fname, rise_fit, rise_meas, r_th, c_eff in summary:
    use_fit = TITLE_RISE == "fit" and rise_fit is not None
    rise = rise_fit if use_fit else rise_meas
    parts = []
    if POWER_W:
        parts.append(f"$P$ = {POWER_W:.2f} W")
    parts.append(f"$\\Delta T$ = {rise:.1f} °C" + (" (fit)" if use_fit else ""))
    if r_th is not None:
        parts.append(f"$R_\\mathrm{{th}}$ = {r_th:.2f} °C/W")
    if c_eff is not None:
        parts.append(f"$C_\\mathrm{{th}}$ = {c_eff:.0f} J/°C")
    pre = "" if len(summary) == 1 else f"{os.path.splitext(fname)[0]}: "
    lines.append(pre + f"{FIT_CHANNEL}: " + ",  ".join(parts))
ax.set_title("\n".join(lines))

ax.set_ylabel("Temperature [°C]")
if TIME_AXIS == "clock":
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%H:%M"))
    ax.set_xlabel("Time of day")
else:
    ax.set_xlabel("Elapsed [min]")
    ax.set_xlim(left=0 if T_START_MIN is None else T_START_MIN)
ax.legend(loc=LEGEND_LOC)
fig.tight_layout()

if SAVE_PNG:
    out = (os.path.splitext(LOG_FILES[0])[0] + "_temp.png") if SAVE_PNG == "auto" else SAVE_PNG
    fig.savefig(out, dpi=DPI)
    print(f"saved {out}")
plt.show()