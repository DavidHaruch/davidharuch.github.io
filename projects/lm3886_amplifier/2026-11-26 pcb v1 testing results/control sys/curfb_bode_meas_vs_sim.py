import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator, MultipleLocator, NullFormatter

# =============================================================================
# USER SETTINGS  (edit here, then F5)
# =============================================================================
csv_filename = r"C:\Users\david\Documents\GitHub\davidharuch.github.io\projects\lm3886_amplifier\2026-11-26 pcb v1 testing results\control sys\cuurfb bode 11_26_20260.csv"

FIG_WIDTH_IN  = 3.5
FIG_HEIGHT_IN = 3.0

SHOW_TITLE  = True
plot_title  = "Current sense amplifier (U2, OPA192), G = 10"

LABEL       = "Measurement"
LINE_COLOR  = "#0072BD"       # MATLAB blue
LINE_WIDTH  = 1.0
SHOW_DOTS   = True
MARKER_SIZE = 2.0

WRAP_PHASE  = True
PHASE_STEP  = None            # [deg]; None = auto
MAG_STEP    = None            # [dB];  None = auto
REF_FREQ    = 1e3             # [Hz] mid-band frequency used as the gain reference
F_MAX_PLOT  = None            # [Hz] crop the plot (e.g. 1e7 to hide the noisy top end); None = all

SAVE_PDF    = False
SAVE_PNG    = True

# -----------------------------------------------------------------------------
# Circuit: U2 (OPA192) current-sense amplifier, from lm3886_servo_amp_v2
#
#   motor --[shunt]--+-- R3 1k --+--(+IN 3)                         R1 = 0.1 Ω shunt to GND
#                    |           |           U2 --(6)--[curr_fb]--+  gain = R5/(R3+R5)·(1+R6/R4)
#                   R1 0.1      R5 10k                            |       = 10 V/V -> 1 V/A
#                    |           |    +--(-IN 2)--- R6 10k (||C6)-+
#                   GND         GND   |
#                                    R4 1k
#                                     |
#                                    GND
#
#   The Bode plot is V(curr_fb)/V(shunt node): Rigol CH1 on the top of R1, CH2 on curr_fb.
#   DRIVE = "-" would instead drive the R4 end with the R3 end grounded.
# -----------------------------------------------------------------------------
DRIVE = "+"

R_SRC = 50.0        # [Ω]  generator output impedance (CH1 is after it, so it barely matters)
R3    = 1e3         # [Ω]  shunt -> +IN
R5    = 10e3        # [Ω]  +IN -> GND
R4    = 1e3         # [Ω]  -IN -> GND
R6    = 10e3        # [Ω]  feedback, out -> -IN
C6    = None        # [F]  cap across R6 (not on the board)
C5    = None        # [F]  cap across R5 (not on the board)
C_OUT = None        # [F]  load on curr_fb (cable + scope input, R16 to U5 is resistive)
R_OUT_LOAD = 1e3    # [Ω]  R16 (1 kΩ) to the virtual ground of U5 loads curr_fb
R_SHUNT = 0.1       # [Ω]  R1, only used to print the transimpedance in V/A

# -----------------------------------------------------------------------------
# Op-amp model:  A(s) = A0 / ((1 + s/wp1)(1 + s/wp2)) · exp(-s·TD),  wp1 = 2π·GBW/A0
#   Defaults are OPA192 datasheet typicals; F_P2 / TD are estimates.
# -----------------------------------------------------------------------------
SHOW_SIM    = True
SIM_LABEL   = "Simulation (OPA192 typ.)"
SIM_COLOR   = "#D95319"       # MATLAB orange
SIM_STYLE   = "--"
A0_DB    = 134.0     # open-loop gain [dB]  (OPA192 typ., RL = 2 kΩ)
GBW      = 10e6      # gain-bandwidth [Hz]  (OPA192 typ.)
F_P2     = 30e6      # second pole [Hz]     (estimate)
TD       = 0.0       # excess delay [s]
R_OUT_OL = 375.0     # open-loop output impedance [Ω] (OPA192 typ. at 1 MHz)

# Fit GBW and F_P2 to the measurement (needs scipy). Shows a second sim curve.
FIT_OPAMP   = False
FIT_F_MAX   = 5e6     # [Hz] only fit below this (the top end is near the noise floor)
FIT_LABEL   = "Simulation (fitted op-amp)"
FIT_COLOR   = "#77AC30"       # MATLAB green
FIT_STYLE   = "-."

SIM_POINTS  = 1000

# Slew-rate check: above f_slew = SR / (2π·Vout_pk) the measurement is large-signal,
# not small-signal, and a linear model cannot match it. A line marks f_slew.
SLEW_RATE     = 20e6    # [V/s] OPA192 typ. 20 V/µs
GEN_AMPL_VPP  = 0.2     # [Vpp] Rigol generator amplitude used for the sweep (EDIT)
SHOW_SLEW     = False

# =============================================================================
# 1. TU/e precision-mechatronics style
# =============================================================================
plt.rcParams.update({
    "font.family":           "serif",
    "font.serif":            ["Times New Roman", "DejaVu Serif"],
    "mathtext.fontset":      "stix",
    "font.size":             9,
    "axes.labelsize":        9,
    "axes.titlesize":        9,
    "legend.fontsize":       8,
    "xtick.labelsize":       8,
    "ytick.labelsize":       8,
    "axes.linewidth":        0.6,
    "axes.grid":             True,
    "axes.grid.which":       "both",
    "grid.linestyle":        ":",
    "grid.linewidth":        0.4,
    "grid.color":            "#9a9a9a",
    "axes.axisbelow":        True,
    "xtick.direction":       "in",
    "ytick.direction":       "in",
    "xtick.top":             True,
    "ytick.right":           True,
    "xtick.minor.visible":   True,
    "xtick.major.size":      3.0,
    "xtick.minor.size":      1.5,
    "ytick.major.size":      3.0,
    "ytick.minor.size":      1.5,
    "xtick.major.width":     0.5,
    "ytick.major.width":     0.5,
    "xtick.minor.width":     0.4,
    "ytick.minor.width":     0.4,
    "lines.linewidth":       LINE_WIDTH,
    "legend.frameon":        True,
    "legend.fancybox":       False,
    "legend.edgecolor":      "black",
    "legend.framealpha":     1.0,
    "patch.linewidth":       0.5,
    "figure.figsize":        (FIG_WIDTH_IN, FIG_HEIGHT_IN),
    "savefig.bbox":          "tight",
    "savefig.pad_inches":    0.02,
    "pdf.fonttype":          42,
})

# =============================================================================
# 2. Helpers
# =============================================================================
def load_rigol_bode(filename):
    if not os.path.exists(filename):
        raise FileNotFoundError(f"Could not find the file: {filename}")
    df = pd.read_csv(filename, skiprows=4)
    df.columns = df.columns.str.strip()
    freq  = pd.to_numeric(df.iloc[:, 0], errors="coerce").values
    mag   = pd.to_numeric(df.iloc[:, 1], errors="coerce").values
    phase = pd.to_numeric(df.iloc[:, 2], errors="coerce").values
    mask = ~np.isnan(freq) & ~np.isnan(mag) & ~np.isnan(phase)
    return freq[mask], mag[mask], phase[mask]


def fmt_freq(f):
    if f is None: return "-"
    if f >= 1e6: return f"{f/1e6:.3f} MHz"
    if f >= 1e3: return f"{f/1e3:.3f} kHz"
    return f"{f:.3f} Hz"


def decade_limits(f):
    lo, hi = np.log10(f.min()), np.log10(f.max())
    lo_s = np.floor(lo) if lo - np.floor(lo) < 0.05 else lo
    hi_s = np.ceil(hi)  if np.ceil(hi) - hi  < 0.05 else hi
    return 10**lo_s, 10**hi_s


def wrap180(p):
    return (p + 180) % 360 - 180


def characterise(f, mag):
    """Mid-band gain at REF_FREQ, upper -3 dB frequency, peaking above REF_FREQ."""
    lf = np.log10(f)
    g_ref = np.interp(np.log10(REF_FREQ), lf, mag)
    above = f >= REF_FREQ
    f_3db = None
    idx = np.where(above & (mag < g_ref - 3.0))[0]
    if idx.size and idx[0] > 0:
        i2, i1 = idx[0], idx[0] - 1
        x = lf[i1] + (g_ref - 3.0 - mag[i1]) * (lf[i2] - lf[i1]) / (mag[i2] - mag[i1])
        f_3db = 10**x
    k = np.argmax(np.where(above, mag, -np.inf))
    return dict(g_ref=g_ref, f_3db=f_3db, f_pk=f[k], peak=mag[k] - g_ref)

# =============================================================================
# 3. Circuit model: AC nodal analysis with a 2-pole op-amp
# =============================================================================
def build_elements():
    el = [("R", "src", "in", R_SRC)]
    a_in, a_gnd = ("in", "0") if DRIVE == "+" else ("0", "in")
    el += [("R", a_in, "inp", R3), ("R", "inp", "0", R5),
           ("R", a_gnd, "inn", R4), ("R", "inn", "out", R6)]
    if C6:          el.append(("C", "inn", "out", C6))
    if C5:          el.append(("C", "inp", "0", C5))
    if C_OUT:       el.append(("C", "out", "0", C_OUT))
    if R_OUT_LOAD:  el.append(("R", "out", "0", R_OUT_LOAD))
    el.append(("R", "oi", "out", R_OUT_OL))
    return el


def simulate(f, gbw=GBW, f_p2=F_P2, td=TD):
    el = build_elements()
    nodes = sorted({n for e in el for n in e[1:3]} - {"0"})
    ix = {n: i for i, n in enumerate(nodes)}
    N = len(nodes)
    a0 = 10**(A0_DB / 20)
    wp1, wp2 = 2 * np.pi * gbw / a0, 2 * np.pi * f_p2

    h = np.zeros(len(f), dtype=complex)
    for k, fk in enumerate(f):
        s = 2j * np.pi * fk
        M = np.zeros((N + 2, N + 2), dtype=complex)
        rhs = np.zeros(N + 2, dtype=complex)
        for typ, a, b, val in el:
            y = 1 / val if typ == "R" else s * val
            for p, q, sg in ((a, a, 1), (b, b, 1), (a, b, -1), (b, a, -1)):
                if p != "0" and q != "0":
                    M[ix[p], ix[q]] += sg * y
        M[ix["src"], N] += 1; M[N, ix["src"]] = 1; rhs[N] = 1         # V(src) = 1
        A = a0 / ((1 + s / wp1) * (1 + s / wp2)) * np.exp(-s * td)    # V(oi) = A·(V+ − V−)
        M[ix["oi"], N + 1] += 1
        M[N + 1, ix["oi"]] = 1
        M[N + 1, ix["inp"]] = -A
        M[N + 1, ix["inn"]] = A
        x = np.linalg.solve(M, rhs)
        h[k] = x[ix["out"]] / x[ix["in"]]
    return h


def fit_opamp(freq, mag, phase):
    """Fit GBW and F_P2 (log-parameterised) on the complex log error."""
    from scipy.optimize import least_squares
    sel = freq <= FIT_F_MAX
    f, h_meas = freq[sel], 10**(mag[sel] / 20) * np.exp(1j * np.radians(phase[sel]))

    def resid(p):
        e = np.log(h_meas / simulate(f, 10**p[0], 10**p[1]))
        return np.concatenate([e.real, wrap180(np.degrees(e.imag)) * np.pi / 180])

    p0 = [np.log10(GBW), np.log10(F_P2)]
    res = least_squares(resid, p0, bounds=([5, 5], [9, 10]))
    return 10**res.x[0], 10**res.x[1]

# =============================================================================
# 4. Execution
# =============================================================================
try:
    freq, mag, phase = load_rigol_bode(csv_filename)
    if F_MAX_PLOT:
        keep = freq <= F_MAX_PLOT
        freq, mag, phase = freq[keep], mag[keep], phase[keep]
    if WRAP_PHASE:
        phase = wrap180(phase)

    f_sim = np.logspace(np.log10(freq.min()), np.log10(freq.max()), SIM_POINTS)
    curves = []   # (label, f, mag, phase, color, style)

    def add_curve(label, h, color, style):
        ph = np.degrees(np.unwrap(np.angle(h)))
        curves.append((label, f_sim, 20 * np.log10(np.abs(h)),
                       wrap180(ph) if WRAP_PHASE else ph, color, style))

    g_ideal = R5 / (R3 + R5) * (1 + R6 / R4) if DRIVE == "+" else -R6 / R4
    print("\n" + "=" * 72)
    print(f"Ideal gain: {g_ideal:+.3f} V/V ({20*np.log10(abs(g_ideal)):.2f} dB), "
          f"noise gain 1 + R6/R4 = {1 + R6/R4:.2f}, "
          f"transimpedance {g_ideal * R_SHUNT:.3f} V/A")
    print(f"Single-pole estimate of bandwidth: GBW / noise gain = {fmt_freq(GBW / (1 + R6/R4))}")
    v_out_pk = abs(g_ideal) * GEN_AMPL_VPP / 2
    f_slew = SLEW_RATE / (2 * np.pi * v_out_pk)
    print(f"Slew limit: {GEN_AMPL_VPP:g} Vpp in -> {v_out_pk:.2f} Vpk out, "
          f"slew-limited above ~{fmt_freq(f_slew)}")

    if SHOW_SIM:
        add_curve(SIM_LABEL, simulate(f_sim), SIM_COLOR, SIM_STYLE)

    if FIT_OPAMP:
        try:
            gbw_fit, fp2_fit = fit_opamp(freq, mag, phase)
            print(f"Fitted op-amp: GBW = {fmt_freq(gbw_fit)}, second pole = {fmt_freq(fp2_fit)}"
                  f"  (fit below {fmt_freq(FIT_F_MAX)})")
            add_curve(FIT_LABEL, simulate(f_sim, gbw_fit, fp2_fit), FIT_COLOR, FIT_STYLE)
        except ImportError:
            print("Fit skipped: scipy not installed.")
        except Exception as fit_err:
            print(f"Fit skipped: {fit_err}")

    print("-" * 72)
    print(f"{'':28s}{'Gain @ ' + fmt_freq(REF_FREQ):>16s}{'-3 dB':>14s}{'Peaking':>11s}")
    for lab, f, m in [(LABEL or "Measurement", freq, mag)] + [(c[0], c[1], c[2]) for c in curves]:
        c = characterise(f, m)
        print(f"{lab:28s}{c['g_ref']:13.2f} dB{fmt_freq(c['f_3db']):>14s}{c['peak']:8.2f} dB")
    lim = freq <= FIT_F_MAX
    for lab, f, m, p, *_ in curves:
        m_at = np.interp(np.log10(freq), np.log10(f), m)
        p_at = np.interp(np.log10(freq), np.log10(f), np.unwrap(p, period=360))
        em, ep = (mag - m_at)[lim], wrap180(phase - p_at)[lim]
        print(f"  meas - {lab} (f <= {fmt_freq(FIT_F_MAX)}): "
              f"mag max |{np.abs(em).max():.2f}| dB, phase max |{np.abs(ep).max():.1f}|°")
    print("=" * 72 + "\n")

    # -------------------------------------------------------------------------
    # Plot
    # -------------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(
        2, 1, sharex=True,
        gridspec_kw={"height_ratios": [1.0, 1.0], "hspace": 0.08},
    )
    mk = dict(marker="o", markersize=MARKER_SIZE, markeredgewidth=0) if SHOW_DOTS else {}

    ax1.semilogx(freq, mag, color=LINE_COLOR, label=LABEL, zorder=3, **mk)
    ax2.semilogx(freq, phase, color=LINE_COLOR, zorder=3, **mk)
    for lab, f, m, p, col, sty in curves:
        ax1.semilogx(f, m, color=col, linestyle=sty, label=lab, zorder=4)
        ax2.semilogx(f, p, color=col, linestyle=sty, zorder=4)

    mag_all = np.concatenate([mag] + [c[2] for c in curves])
    span = max(np.ptp(mag_all), 1.0)
    ax1.set_ylim(mag_all.min() - 0.08 * span, mag_all.max() + 0.08 * span)
    ax1.set_ylabel("Magnitude [dB]")
    if MAG_STEP:
        ax1.yaxis.set_major_locator(MultipleLocator(MAG_STEP))
    if SHOW_TITLE and plot_title:
        ax1.set_title(plot_title)
    if LABEL or curves:
        ax1.legend(loc="lower left", handlelength=1.8, borderpad=0.3)

    ph_all = np.concatenate([phase] + [c[3] for c in curves])
    step = PHASE_STEP or (45 if np.ptp(ph_all) <= 180 else 90)
    p_lo = step * np.floor(ph_all.min() / step)
    p_hi = step * np.ceil(ph_all.max() / step)
    if p_hi - p_lo < step:
        p_hi = p_lo + step
    ax2.set_ylim(p_lo, p_hi)
    ax2.yaxis.set_major_locator(MultipleLocator(step))
    ax2.set_xlabel("Frequency [Hz]")
    ax2.set_ylabel("Phase [°]")

    xlo, xhi = decade_limits(freq)
    for ax in (ax1, ax2):
        ax.set_xlim(xlo, xhi)
        ax.xaxis.set_major_locator(LogLocator(base=10, numticks=20))
        ax.xaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10), numticks=100))
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.grid(True, which="major", linestyle=":", linewidth=0.5)
        ax.grid(True, which="minor", linestyle=":", linewidth=0.3, alpha=0.6)
        ax.yaxis.grid(False, which="minor")
        if SHOW_SLEW and xlo <= f_slew <= xhi:
            ax.axvline(f_slew, color="0.35", linewidth=0.5, linestyle="-.", zorder=1)
    if SHOW_SLEW and xlo <= f_slew <= xhi:
        ax1.annotate(r"$f_\mathrm{slew}$", xy=(f_slew, 1.0), xycoords=("data", "axes fraction"),
                     xytext=(2, -2), textcoords="offset points",
                     ha="left", va="top", fontsize=7, color="0.25")

    fig.align_ylabels((ax1, ax2))

    base = os.path.splitext(csv_filename)[0] + ("_bode_vs_sim" if curves else "_bode")
    try:
        if SAVE_PDF:
            fig.savefig(base + ".pdf")
            print(f"Saved: {base}.pdf")
        if SAVE_PNG:
            fig.savefig(base + ".png", dpi=300)
            print(f"Saved: {base}.png")
    except Exception as save_error:
        print(f"Skipping save. (Reason: {save_error})")

    plt.show()

except Exception as e:
    print(f"Error reading or plotting data: {e}")
