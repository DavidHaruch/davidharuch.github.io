import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator, MultipleLocator, NullFormatter

# =============================================================================
# USER SETTINGS  (edit here, then F5)
# =============================================================================
csv_filename = r"C:\Users\david\Documents\GitHub\davidharuch.github.io\projects\lm3886_amplifier\2026-11-26 pcb v1 testing results\control sys\cca coi pl bode 11_26_20260.csv"

FIG_WIDTH_IN  = 3.5
FIG_HEIGHT_IN = 3.0

SHOW_TITLE  = True
plot_title  = "Coil + shunt plant (R1 = 0.1 Ω)"

LABEL       = "Measurement"
LINE_COLOR  = "#0072BD"       # MATLAB blue
LINE_WIDTH  = 1.0
SHOW_DOTS   = True
MARKER_SIZE = 2.0

WRAP_PHASE  = True
PHASE_STEP  = None            # [deg]; None = auto
MAG_STEP    = None            # [dB];  None = auto
F_MAX_PLOT  = None            # [Hz] crop the plot; None = all

# What to plot:
#   "V/V" -> raw Rigol ratio V(shunt) / V(coil top)
#   "A/V" -> plant admittance I / V = (V(shunt)/R_SHUNT) / V(coil top), what the current loop sees
PLOT_AS     = "A/V"

SAVE_PDF    = False
SAVE_PNG    = True

# -----------------------------------------------------------------------------
# Circuit: coil (R + L) in series with the current shunt R1 to GND
#
#   drive (LM3886 out / generator) --+-- [ R_coil + L ] --+-- R_SHUNT --- GND
#                                    |                    |
#                                  Rigol CH1            Rigol CH2
#
#   H = V(CH2)/V(CH1) = R_sh / (R_coil + R_sh + s·L)
#   I/V = 1 / (R_coil + R_sh + s·L),  tau = L / (R_coil + R_sh),  pole = 1 / (2π·tau)
# -----------------------------------------------------------------------------
R_SHUNT = 0.1        # [Ω]  R1

# Identification of R_coil and L (least squares on the measurement, needs scipy).
# Set IDENTIFY = False to use R_COIL / L_COIL as entered instead.
IDENTIFY    = True
R_COIL      = None    # [Ω]  used when IDENTIFY = False (None = quick estimate from the data)
L_COIL      = None    # [H]
FIT_F_MIN   = None    # [Hz] fit band; None = start of sweep
FIT_F_MAX   = None    # [Hz] None = 10x the R-L pole (above that eddy currents / ESL show up)
FIT_MAG_WEIGHT = 0.3  # <1 trusts phase more than magnitude (Rigol range switches put
                      # ~0.1-0.8 dB steps in the magnitude; the phase is unaffected)

SHOW_MODEL  = True
MODEL_LABEL = "R-L model"
MODEL_COLOR = "#D95319"       # MATLAB orange
MODEL_STYLE = "--"

SHOW_PARAMS = True            # box with R, L, tau, pole in the magnitude plot
PARAMS_LOC  = "lower left"    # "upper right", "lower left", ...

SIM_POINTS  = 1000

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
    if f >= 1e6: return f"{f/1e6:.3g} MHz"
    if f >= 1e3: return f"{f/1e3:.3g} kHz"
    return f"{f:.3g} Hz"


def fmt_si(v, unit, digits=3):
    if v is None: return "-"
    for scale, pre in ((1e-12, "p"), (1e-9, "n"), (1e-6, "µ"), (1e-3, "m"), (1, ""), (1e3, "k")):
        if abs(v) < scale * 1000:
            return f"{v/scale:.{digits}g} {pre}{unit}"
    return f"{v:.{digits}g} {unit}"


def decade_limits(f):
    lo, hi = np.log10(f.min()), np.log10(f.max())
    lo_s = np.floor(lo) if lo - np.floor(lo) < 0.05 else lo
    hi_s = np.ceil(hi)  if np.ceil(hi) - hi  < 0.05 else hi
    return 10**lo_s, 10**hi_s


def wrap180(p):
    return (p + 180) % 360 - 180


def corner_3db(f, mag):
    """First -3 dB point below the low-frequency level (log-f interpolation)."""
    lf = np.log10(f)
    g0 = mag[0]
    idx = np.where(mag < g0 - 3.0)[0]
    if idx.size and idx[0] > 0:
        i2, i1 = idx[0], idx[0] - 1
        x = lf[i1] + (g0 - 3.0 - mag[i1]) * (lf[i2] - lf[i1]) / (mag[i2] - mag[i1])
        return 10**x
    return None

# =============================================================================
# 3. R-L plant model and identification
# =============================================================================
def plant(f, r_coil, l_coil):
    """H = V(shunt)/V(coil top)."""
    s = 2j * np.pi * np.asarray(f)
    return R_SHUNT / (r_coil + R_SHUNT + s * l_coil)


def estimate_rl(freq, mag_vv):
    """Quick estimate: R from the low-frequency ratio, L from the -3 dB corner."""
    r_tot = R_SHUNT / 10**(mag_vv[0] / 20)
    fc = corner_3db(freq, mag_vv)
    return max(r_tot - R_SHUNT, 1e-3), (r_tot / (2 * np.pi * fc) if fc else 1e-3)


def identify_rl(freq, mag_vv, phase, r0, l0):
    """Least squares on the complex log error, log-parameterised."""
    from scipy.optimize import least_squares
    f_hi = FIT_F_MAX or 10 * (r0 + R_SHUNT) / (2 * np.pi * l0)
    sel = freq <= f_hi
    if FIT_F_MIN:
        sel &= freq >= FIT_F_MIN
    f = freq[sel]
    h_meas = 10**(mag_vv[sel] / 20) * np.exp(1j * np.radians(phase[sel]))

    def resid(x):
        e = np.log(h_meas / plant(f, 10**x[0], 10**x[1]))
        return np.concatenate([FIT_MAG_WEIGHT * e.real,
                               wrap180(np.degrees(e.imag)) * np.pi / 180])

    res = least_squares(resid, [np.log10(r0), np.log10(l0)])
    return 10**res.x[0], 10**res.x[1], (FIT_F_MIN or freq.min(), min(f_hi, freq.max()))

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

    # Plot quantity: V/V as measured, or A/V (divide by R_SHUNT)
    to_plot_db = 0.0 if PLOT_AS == "V/V" else -20 * np.log10(R_SHUNT)
    mag_unit   = "dB" if PLOT_AS == "V/V" else "dB A/V"

    # --- R and L ---------------------------------------------------------------
    r_est, l_est = estimate_rl(freq, mag)
    r_coil, l_coil, source = R_COIL or r_est, L_COIL or l_est, "entered / estimated"
    if IDENTIFY:
        try:
            r_coil, l_coil, band = identify_rl(freq, mag, phase, r_est, l_est)
            source = f"identified {fmt_freq(band[0])} - {fmt_freq(band[1])}"
        except ImportError:
            print("Identification skipped: scipy not installed, using the quick estimate.")
        except Exception as fit_err:
            print(f"Identification skipped ({fit_err}), using the quick estimate.")

    r_tot = r_coil + R_SHUNT
    tau   = l_coil / r_tot
    f_p   = 1 / (2 * np.pi * tau)

    f_sim = np.logspace(np.log10(freq.min()), np.log10(freq.max()), SIM_POINTS)
    h_mod = plant(f_sim, r_coil, l_coil)
    mag_mod = 20 * np.log10(np.abs(h_mod))
    ph_mod = np.degrees(np.unwrap(np.angle(h_mod)))
    ph_mod = wrap180(ph_mod) if WRAP_PHASE else ph_mod

    m_at = np.interp(np.log10(freq), np.log10(f_sim), mag_mod)
    p_at = np.interp(np.log10(freq), np.log10(f_sim), np.unwrap(ph_mod, period=360))

    print("\n" + "=" * 64)
    print(f"R-L plant ({source}):")
    print(f"  R_coil         = {fmt_si(r_coil, 'Ω', 4)}   (R_coil + R_shunt = {fmt_si(r_tot, 'Ω', 4)})")
    print(f"  L              = {fmt_si(l_coil, 'H', 4)}")
    print(f"  tau            = {fmt_si(tau, 's', 4)}")
    print(f"  Plant pole     = {fmt_freq(f_p)}")
    print(f"  DC admittance  = {1 / r_tot:.4g} A/V ({-20 * np.log10(r_tot):.2f} dB A/V)")
    print(f"  meas - model   : mag max |{np.abs(mag - m_at).max():.2f}| dB, "
          f"phase max |{np.abs(wrap180(phase - p_at)).max():.1f}|°")
    print("=" * 64 + "\n")

    # -------------------------------------------------------------------------
    # Plot
    # -------------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(
        2, 1, sharex=True,
        gridspec_kw={"height_ratios": [1.0, 1.0], "hspace": 0.08},
    )
    mk = dict(marker="o", markersize=MARKER_SIZE, markeredgewidth=0) if SHOW_DOTS else {}

    ax1.semilogx(freq, mag + to_plot_db, color=LINE_COLOR, label=LABEL, zorder=3, **mk)
    ax2.semilogx(freq, phase, color=LINE_COLOR, zorder=3, **mk)
    if SHOW_MODEL:
        ax1.semilogx(f_sim, mag_mod + to_plot_db, color=MODEL_COLOR, linestyle=MODEL_STYLE,
                     label=MODEL_LABEL, zorder=4)
        ax2.semilogx(f_sim, ph_mod, color=MODEL_COLOR, linestyle=MODEL_STYLE, zorder=4)

    mag_all = np.concatenate([mag] + ([mag_mod] if SHOW_MODEL else [])) + to_plot_db
    span = max(np.ptp(mag_all), 1.0)
    ax1.set_ylim(mag_all.min() - 0.08 * span, mag_all.max() + 0.08 * span)
    ax1.set_ylabel("Magnitude [dB]" if PLOT_AS == "V/V" else "Magnitude [dB A/V]")
    if MAG_STEP:
        ax1.yaxis.set_major_locator(MultipleLocator(MAG_STEP))
    if SHOW_TITLE and plot_title:
        ax1.set_title(plot_title)
    if LABEL or SHOW_MODEL:
        h, l = ax1.get_legend_handles_labels()
        ax2.legend(h, l, loc="lower left", handlelength=1.8, borderpad=0.3)

    if SHOW_PARAMS:
        txt = "\n".join([
            rf"$R_\mathrm{{coil}}$ = {fmt_si(r_coil, 'Ω')}",
            rf"$L$ = {fmt_si(l_coil, 'H')}",
            rf"$\tau = L/(R_\mathrm{{coil}}+R_1)$ = {fmt_si(tau, 's')}",
            rf"$f_\mathrm{{p}} = 1/(2\pi\tau)$ = {fmt_freq(f_p)}",
        ])
        loc = {"upper right": (0.97, 0.94, "right", "top"),
               "upper left":  (0.03, 0.94, "left",  "top"),
               "lower right": (0.97, 0.06, "right", "bottom"),
               "lower left":  (0.03, 0.05, "left",  "bottom")}[PARAMS_LOC]
        ax1.text(loc[0], loc[1], txt, transform=ax1.transAxes, ha=loc[2], va=loc[3],
                 fontsize=7, linespacing=1.35, zorder=6,
                 bbox=dict(boxstyle="square,pad=0.35", facecolor="white",
                           edgecolor="black", linewidth=0.5))
        ax2.axvline(f_p, color="0.35", linewidth=0.5, linestyle=":", zorder=2)
        ax1.axvline(f_p, color="0.35", linewidth=0.5, linestyle=":", zorder=2)

    ph_all = np.concatenate([phase] + ([ph_mod] if SHOW_MODEL else []))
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

    fig.align_ylabels((ax1, ax2))

    base = os.path.splitext(csv_filename)[0] + ("_plant_vs_rl" if SHOW_MODEL else "_plant")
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
