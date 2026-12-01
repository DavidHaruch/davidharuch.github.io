import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator, MultipleLocator, NullFormatter

# =============================================================================
# USER SETTINGS  (edit here, then F5)
# =============================================================================
csv_filename = r"C:\Users\david\Documents\GitHub\davidharuch.github.io\projects\lm3886_amplifier\2026-11-26 pcb v1 testing results\control sys\pi bode11_25_20260.csv"

# Figure size: TU/e papers are mostly IEEE / IFAC two-column -> single column
# width ~3.5 in (8.8 cm). Use ~7.0 in for a full-width figure.
FIG_WIDTH_IN  = 3.5
FIG_HEIGHT_IN = 3.0

SHOW_TITLE  = True   # papers put this in the caption; True for lab notes / website
plot_title  = "Controller Filter, R15 = 33kΩ, C17 = 47nF, C18 = 20pF"

LABEL       = "Measurement"   # legend entry; set to None to hide the legend
LINE_COLOR  = "#0072BD"    # MATLAB default blue, the de-facto TU/e/DCT colour
LINE_WIDTH  = 1.0
SHOW_DOTS   = True         # mark each measured frequency point
MARKER_SIZE = 2.0          # dot size [pt]

WRAP_PHASE  = True         # wrap phase to [-180, 180)
PHASE_STEP  = None         # phase tick spacing [deg]; None = auto (45 if span <= 180, else 90)
MAG_STEP    = None         # magnitude tick spacing [dB]; None = auto

SAVE_PDF    = True         # vector, for \includegraphics in LaTeX
SAVE_PNG    = True         # 300 dpi raster, for website / slides

# -----------------------------------------------------------------------------
# Simulation: inverting op-amp PI controller
#
#            Zf = (R15 + 1/sC17) || (1/sC18)
#   Vin --[R_IN]--+--[ Zf ]--+
#                 |          |
#                 +---(-)    |
#                     OPAMP--+-- Vout        H(s) = -Zf/R_IN  (ideal)
#                 +---(+)
#                 GND
#
#   Zero   f_z ≈ 1/(2π R15 C17)        (PI corner)
#   Pole   f_p ≈ 1/(2π R15 C18)        (HF roll-off, C18 << C17)
# -----------------------------------------------------------------------------
SHOW_SIM    = True
SIM_LABEL   = "Simulation"
SIM_COLOR   = "#D95319"    # MATLAB default orange
SIM_STYLE   = "--"
SIM_POINTS  = 1000

R15 = 33e3                 # [Ω]  feedback resistor (sets proportional gain)
C17 = 47e-9                # [F]  feedback series cap (integrator)
C18 = 20e-12               # [F]  feedback parallel cap (HF pole)

R_IN = None                # [Ω]  input resistor. None = fit from measured magnitude
                           #      (the gain offset only; zero/pole come from R15, C17, C18)
INVERTING = True           # True: include the 180° of the inverting stage

# Op-amp non-idealities (set OPAMP_GBW = None for an ideal op-amp)
OPAMP_A0  = 1.8e6          # open-loop DC gain [V/V]  (OP27 typ. ~1.8 MV/V)
OPAMP_GBW = 8e6            # gain-bandwidth product [Hz] (OP27 typ. 8 MHz)

SHOW_CORNERS = True        # thin vertical lines at the zero and pole frequencies

# =============================================================================
# 1. TU/e precision-mechatronics style
#    Serif (Times New Roman), full box, ticks inward on all four sides,
#    major + minor grid on the log axis (MATLAB "grid on" look), no titles.
# =============================================================================
plt.rcParams.update({
    # Times New Roman ships with Windows and has Ω, µ, °, − glyphs.
    # DejaVu Serif (bundled with matplotlib) is the fallback on other machines.
    "font.family":           "serif",
    "font.serif":            ["Times New Roman", "DejaVu Serif"],
    "mathtext.fontset":      "stix",   # Times-like, bundled; only used for 10^x tick labels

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
    "pdf.fonttype":          42,   # embed TrueType -> editable text, journal-safe
})

# =============================================================================
# 2. Rigol-specific parser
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
    if f >= 1e6: return f"{f/1e6:.3f} MHz"
    if f >= 1e3: return f"{f/1e3:.3f} kHz"
    return f"{f:.3f} Hz"


def fmt_ohm(r):
    if r >= 1e6: return f"{r/1e6:.3g} MΩ"
    if r >= 1e3: return f"{r/1e3:.3g} kΩ"
    return f"{r:.3g} Ω"


def decade_limits(f):
    """Snap x-limits to full decades only if the data nearly spans them."""
    lo, hi = np.log10(f.min()), np.log10(f.max())
    lo_s = np.floor(lo) if lo - np.floor(lo) < 0.05 else lo
    hi_s = np.ceil(hi)  if np.ceil(hi) - hi  < 0.05 else hi
    return 10**lo_s, 10**hi_s


def wrap180(p):
    return (p + 180) % 360 - 180

# =============================================================================
# 3. PI controller model
# =============================================================================
def pi_response(f, r_in, inverting=True, a0=None, gbw=None):
    """Complex response of the op-amp PI stage at frequencies f [Hz]."""
    s  = 2j * np.pi * f
    zs = R15 + 1.0 / (s * C17)              # R15 + C17 in series
    zf = zs / (1.0 + s * C18 * zs)          # ... in parallel with C18
    ratio = zf / r_in
    h = -ratio if inverting else ratio      # ideal inverting gain
    if gbw:                                 # finite single-pole op-amp A(s)
        wp = 2 * np.pi * gbw / a0
        A  = a0 / (1.0 + s / wp)
        beta_inv = 1.0 + ratio              # 1/β (noise gain)
        h = h / (1.0 + beta_inv / A)
    return h


def fit_r_in(f, mag_db):
    """R_IN that best matches the measured magnitude (log least squares).
    With an ideal op-amp R_IN is a pure dB offset, so this is closed-form."""
    h1 = pi_response(f, 1.0, INVERTING)     # ideal model with R_IN = 1 Ω
    offset = np.mean(20 * np.log10(np.abs(h1)) - mag_db)
    return 10**(offset / 20.0)

# =============================================================================
# 4. Execution
# =============================================================================
try:
    freq, mag, phase = load_rigol_bode(csv_filename)
    if WRAP_PHASE:
        phase = wrap180(phase)

    # -------------------------------------------------------------------------
    # Characterisation of the measurement
    # -------------------------------------------------------------------------
    dc_gain = mag[0]
    target_3db = dc_gain - 3.0

    f_3db = None
    below = np.where(mag < target_3db)[0]
    if below.size and below[0] > 0:
        i2, i1 = below[0], below[0] - 1
        lf1, lf2 = np.log10(freq[i1]), np.log10(freq[i2])
        lf = lf1 + (target_3db - mag[i1]) * (lf2 - lf1) / (mag[i2] - mag[i1])
        f_3db = 10**lf

    peak_idx   = np.argmax(mag)
    f_peak     = freq[peak_idx]
    max_mag    = mag[peak_idx]
    peaking_db = max_mag - dc_gain

    zeta_est = pm_est = None
    if peaking_db > 0.05:
        M_p = 10**(peaking_db / 20.0)
        inside = max(0.0, 1.0 - 1.0 / M_p**2)
        zeta_est = np.sqrt((1.0 - np.sqrt(inside)) / 2.0)
        pm_est = zeta_est * 100.0   # rule of thumb, valid for zeta < ~0.6

    print("\n" + "=" * 50)
    print("BODE ANALYSIS RESULTS (measurement):")
    print(f"  First-point gain:   {dc_gain:.3f} dB")
    if f_3db:
        print(f"  -3 dB frequency:    {fmt_freq(f_3db)}")
    print(f"  Peak magnitude:     {max_mag:.3f} dB at {fmt_freq(f_peak)}")
    print(f"  Relative peaking:   {peaking_db:.3f} dB")
    if zeta_est is not None:
        print(f"  Estimated damping:  {zeta_est:.3f}")
        print(f"  Estimated PM:       {pm_est:.1f} deg")
    else:
        print("  Estimated damping:  > 0.707 (no significant peaking)")

    # -------------------------------------------------------------------------
    # Simulation
    # -------------------------------------------------------------------------
    if SHOW_SIM:
        r_in_fitted = R_IN is None
        r_in = fit_r_in(freq, mag) if r_in_fitted else R_IN

        f_sim = np.logspace(np.log10(freq.min()), np.log10(freq.max()), SIM_POINTS)
        h_sim = pi_response(f_sim, r_in, INVERTING, OPAMP_A0, OPAMP_GBW)
        mag_sim   = 20 * np.log10(np.abs(h_sim))
        phase_sim = np.degrees(np.unwrap(np.angle(h_sim)))
        if WRAP_PHASE:
            phase_sim = wrap180(phase_sim)

        # Model error at the measured points
        h_at = pi_response(freq, r_in, INVERTING, OPAMP_A0, OPAMP_GBW)
        err_mag = mag - 20 * np.log10(np.abs(h_at))
        err_ph  = wrap180(phase - np.degrees(np.angle(h_at)))

        f_z = 1.0 / (2 * np.pi * R15 * C17)
        f_p = 1.0 / (2 * np.pi * R15 * C18 * C17 / (C17 + C18))
        kp_db = 20 * np.log10(R15 / r_in)

        print("-" * 50)
        print("SIMULATION (op-amp PI model):")
        print(f"  R_IN:               {fmt_ohm(r_in)}" + ("  (fitted)" if r_in_fitted else ""))
        print(f"  Kp = R15/R_IN:      {R15/r_in:.3f} V/V ({kp_db:.2f} dB)")
        print(f"  PI zero f_z:        {fmt_freq(f_z)}")
        print(f"  HF pole f_p:        {fmt_freq(f_p)}")
        print(f"  Mag error  (meas-sim): mean {err_mag.mean():+.2f} dB, "
              f"max |err| {np.abs(err_mag).max():.2f} dB")
        print(f"  Phase error(meas-sim): mean {err_ph.mean():+.1f} deg, "
              f"max |err| {np.abs(err_ph).max():.1f} deg")
    print("=" * 50 + "\n")

    # -------------------------------------------------------------------------
    # Plot
    # -------------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(
        2, 1, sharex=True,
        gridspec_kw={"height_ratios": [1.0, 1.0], "hspace": 0.08},
    )

    # Magnitude
    mk = dict(marker="o", markersize=MARKER_SIZE, markeredgewidth=0) if SHOW_DOTS else {}
    ax1.semilogx(freq, mag, color=LINE_COLOR, label=LABEL, zorder=3, **mk)
    if SHOW_SIM:
        ax1.semilogx(f_sim, mag_sim, color=SIM_COLOR, linestyle=SIM_STYLE,
                     label=SIM_LABEL, zorder=4)
    ax1.set_ylabel("Magnitude [dB]")
    mag_all = np.concatenate([mag, mag_sim]) if SHOW_SIM else mag
    span = max(np.ptp(mag_all), 1.0)
    ax1.set_ylim(mag_all.min() - 0.08 * span, mag_all.max() + 0.08 * span)
    if MAG_STEP:
        ax1.yaxis.set_major_locator(MultipleLocator(MAG_STEP))
    if SHOW_TITLE and plot_title:
        ax1.set_title(plot_title)
    if LABEL or (SHOW_SIM and SIM_LABEL):
        ax1.legend(loc="best", handlelength=1.8, borderpad=0.3)

    # Phase: limits snapped to multiples of PHASE_STEP around the data
    ax2.semilogx(freq, phase, color=LINE_COLOR, zorder=3, **mk)
    if SHOW_SIM:
        ax2.semilogx(f_sim, phase_sim, color=SIM_COLOR, linestyle=SIM_STYLE, zorder=4)
    ax2.set_xlabel("Frequency [Hz]")
    ax2.set_ylabel("Phase [°]")
    ph_all = np.concatenate([phase, phase_sim]) if SHOW_SIM else phase
    step = PHASE_STEP or (45 if np.ptp(ph_all) <= 180 else 90)
    p_lo = step * np.floor(ph_all.min() / step)
    p_hi = step * np.ceil(ph_all.max() / step)
    if p_hi - p_lo < step:
        p_hi = p_lo + step
    ax2.set_ylim(p_lo, p_hi)
    ax2.yaxis.set_major_locator(MultipleLocator(step))

    # Shared axis styling
    xlo, xhi = decade_limits(freq)
    for ax in (ax1, ax2):
        ax.set_xlim(xlo, xhi)
        ax.xaxis.set_major_locator(LogLocator(base=10, numticks=20))
        ax.xaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10), numticks=100))
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.grid(True, which="major", linestyle=":", linewidth=0.5)
        ax.grid(True, which="minor", linestyle=":", linewidth=0.3, alpha=0.6)
        ax.yaxis.grid(False, which="minor")
        if SHOW_SIM and SHOW_CORNERS:
            for fc in (f_z, f_p):
                if xlo <= fc <= xhi:
                    ax.axvline(fc, color="0.35", linewidth=0.5, linestyle="-.", zorder=1)

    if SHOW_SIM and SHOW_CORNERS:
        for fc, txt in ((f_z, r"$f_z$"), (f_p, r"$f_p$")):
            if xlo <= fc <= xhi:
                ax1.annotate(txt, xy=(fc, 1.0), xycoords=("data", "axes fraction"),
                             xytext=(2, -2), textcoords="offset points",
                             ha="left", va="top", fontsize=7, color="0.25")

    fig.align_ylabels((ax1, ax2))

    # Save
    base = os.path.splitext(csv_filename)[0] + ("_bode_vs_sim" if SHOW_SIM else "_bode")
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
