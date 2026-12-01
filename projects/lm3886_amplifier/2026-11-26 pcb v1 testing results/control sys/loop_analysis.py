import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator, MultipleLocator, NullFormatter

# =============================================================================
# USER SETTINGS  (edit here, then F5)
# =============================================================================
DATA_DIR = r"C:\Users\david\Documents\GitHub\davidharuch.github.io\projects\lm3886_amplifier\2026-11-26 pcb v1 testing results\control sys"

# Measured blocks around the current loop (Rigol Bode CSVs in DATA_DIR)
#   C: PI controller (U5)              PI input   -> PI output
#   A: LM3886 power stage              LM input   -> LM output (coil top)
#   P: coil + shunt plant              coil top   -> shunt (R1) voltage
#   H: current-sense amplifier (U2)    shunt      -> curr_fb
CSV_PI     = "pi bode11_25_20260.csv"
CSV_LM     = "lm3886 stage bode 11_26_20260.csv"
CSV_PLANT  = "cca coi pl bode 11_26_20260.csv"
CSV_FB     = "cuurfb bode 11_26_20260.csv"

# Measured closed loop (command -> curr_fb). None until you have the CSV.
CSV_CL     = "cca coi cl bode 11_26_20261.csv"    # e.g. "cca coi cl bode 11_26_20260.csv"

# Frequency grid for the analysis
F_MIN      = 100.0   # [Hz] lowest frequency all blocks cover (LM3886 sweep starts at 100 Hz)
F_MAX      = 0.5e6     # [Hz]
N_POINTS   = 800

# Plant outside its measured range (sweep ends at 100 kHz):
#   "rl"   -> use an R-L model identified from the plant data, scaled to join the last
#             measured point without a step
#   "hold" -> hold the last measured value (not physical, only for checking)
PLANT_EXTEND = "rl"
R_SHUNT      = 0.1     # [Ω] R1
FIT_F_MAX    = None    # [Hz] R-L fit band; None = 10x the pole
FIT_MAG_WEIGHT = 0.3   # <1 trusts phase more than magnitude (Rigol range steps)

# Despike: replace isolated glitches (Rigol range switches) by interpolation.
# A point is a spike if it sits further than these limits from the median of its
# DESPIKE_WIN neighbours. The removed points are printed.
DESPIKE       = False
DESPIKE_WIN   = 5
DESPIKE_DEG   = 5.0     # [deg]
DESPIKE_DB    = 0.5     # [dB]

# Loop sign and scaling
#   L = LOOP_SIGN * FB_PATH_SCALE * C * A * P * H
#   LOOP_SIGN "auto": the inverting PI makes the product ~180° at low frequency, so the
#   negative feedback is already inside the measurement -> L = -C*A*P*H.
#   FB_PATH_SCALE: if the PI was measured from the command input but curr_fb enters
#   through a different resistor, put R_cmd / R_fb here (1.0 = same resistor).
LOOP_SIGN     = "auto"
FB_PATH_SCALE = 1.0
# Closed loop command -> curr_fb = REF_SCALE * T, with T = L/(1+L).
# Inverting PI with equal input resistors -> -1.
REF_SCALE     = -1.0

SHOW_BLOCKS   = True    # figure with the four measured blocks
SHOW_L_FROM_CL = True   # with CSV_CL: also plot L back-calculated from the measured CL

FIG_WIDTH_IN  = 3.5
FIG_HEIGHT_IN = 3.0
SHOW_TITLE    = True
SAVE_PDF      = False
SAVE_PNG      = True
OUT_PREFIX    = "current_loop"   # files: <OUT_PREFIX>_oltf.png, _cltf.png, _sens.png, _blocks.png

# Colours (MATLAB order)
C_BLUE, C_ORANGE, C_YELLOW, C_PURPLE, C_GREEN = "#0072BD", "#D95319", "#EDB120", "#7E2F8E", "#77AC30"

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
    "lines.linewidth":       1.0,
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
    path = filename if os.path.isabs(filename) else os.path.join(DATA_DIR, filename)
    if not os.path.exists(path):
        raise FileNotFoundError(f"Could not find the file: {path}")
    df = pd.read_csv(path, skiprows=4)
    freq  = pd.to_numeric(df.iloc[:, 0], errors="coerce").values
    mag   = pd.to_numeric(df.iloc[:, 1], errors="coerce").values
    phase = pd.to_numeric(df.iloc[:, 2], errors="coerce").values
    mask = ~np.isnan(freq) & ~np.isnan(mag) & ~np.isnan(phase)
    return freq[mask], mag[mask], phase[mask]


def despike(freq, mag, phase, name):
    """Replace isolated outliers (vs. a running median) by log-f interpolation."""
    if not DESPIKE or len(freq) < DESPIKE_WIN:
        return mag, phase
    k = DESPIKE_WIN // 2
    ph = np.degrees(np.unwrap(np.radians(phase)))
    bad = np.zeros(len(freq), dtype=bool)
    for i in range(k, len(freq) - k):
        med_m = np.median(mag[i - k:i + k + 1])
        med_p = np.median(ph[i - k:i + k + 1])
        bad[i] = abs(mag[i] - med_m) > DESPIKE_DB or abs(ph[i] - med_p) > DESPIKE_DEG
    if bad.any():
        lf = np.log10(freq)
        mag = mag.copy(); ph = ph.copy()
        mag[bad] = np.interp(lf[bad], lf[~bad], mag[~bad])
        ph[bad] = np.interp(lf[bad], lf[~bad], ph[~bad])
        print(f"  Despiked {name}: " + ", ".join(fmt_freq(x) for x in freq[bad]))
    return mag, ph


def frf_on_grid(freq, mag, phase, f_grid):
    """Complex FRF on f_grid: dB and unwrapped phase interpolated vs log f.
    Outside the measured range the edge values are held."""
    ph = np.unwrap(np.radians(phase))
    lf = np.log10(f_grid)
    m = np.interp(lf, np.log10(freq), mag)
    p = np.interp(lf, np.log10(freq), ph)
    return 10**(m / 20) * np.exp(1j * p)


def fmt_freq(f):
    if f is None or not np.isfinite(f): return "-"
    if f >= 1e6: return f"{f/1e6:.3g} MHz"
    if f >= 1e3: return f"{f/1e3:.3g} kHz"
    return f"{f:.3g} Hz"


def fmt_si(v, unit, digits=3):
    for scale, pre in ((1e-12, "p"), (1e-9, "n"), (1e-6, "µ"), (1e-3, "m"), (1, ""), (1e3, "k")):
        if abs(v) < scale * 1000:
            return f"{v/scale:.{digits}g} {pre}{unit}"
    return f"{v:.{digits}g} {unit}"


def db(h):
    return 20 * np.log10(np.abs(h))


def phase_deg(h, f, ref_band=None):
    """Unwrapped phase in degrees, shifted by 360° so the low-frequency value is in (-180, 180]."""
    p = np.degrees(np.unwrap(np.angle(h)))
    p0 = p[0]
    return p - 360 * np.round((p0 - ((p0 + 180) % 360 - 180)) / 360)


def log_interp_cross(f, y, level, start=0, falling=True):
    """First frequency (index >= start) where y crosses level; log-f interpolation."""
    y = np.asarray(y)
    idx = np.where((y[start:] < level) if falling else (y[start:] > level))[0]
    if not idx.size:
        return None, None
    i2 = start + idx[0]
    if i2 == 0:
        return f[0], 0
    i1 = i2 - 1
    lf = np.log10(f)
    x = lf[i1] + (level - y[i1]) * (lf[i2] - lf[i1]) / (y[i2] - y[i1])
    return 10**x, i2

# =============================================================================
# 3. R-L plant identification (for the plant above its measured range)
# =============================================================================
def rl_plant(f, r_coil, l_coil):
    s = 2j * np.pi * np.asarray(f)
    return R_SHUNT / (r_coil + R_SHUNT + s * l_coil)


def identify_rl(freq, mag, phase):
    r_tot = R_SHUNT / 10**(mag[0] / 20)
    fc, _ = log_interp_cross(freq, mag, mag[0] - 3.0)
    r0, l0 = max(r_tot - R_SHUNT, 1e-3), (r_tot / (2 * np.pi * fc) if fc else 1e-3)
    try:
        from scipy.optimize import least_squares
    except ImportError:
        print("scipy not installed: R-L from the -3 dB estimate only.")
        return r0, l0
    f_hi = FIT_F_MAX or 10 * (r0 + R_SHUNT) / (2 * np.pi * l0)
    sel = freq <= f_hi
    h_meas = 10**(mag[sel] / 20) * np.exp(1j * np.radians(phase[sel]))

    def resid(x):
        e = np.log(h_meas / rl_plant(freq[sel], 10**x[0], 10**x[1]))
        return np.concatenate([FIT_MAG_WEIGHT * e.real,
                               ((np.degrees(e.imag) + 180) % 360 - 180) * np.pi / 180])

    res = least_squares(resid, [np.log10(r0), np.log10(l0)])
    return 10**res.x[0], 10**res.x[1]

# =============================================================================
# 4. Plot helpers (shared TU/e axis styling)
# =============================================================================
def style_freq_axes(axes, f_lo, f_hi):
    for ax in axes:
        ax.set_xscale("log")
        ax.set_xlim(f_lo, f_hi)
        ax.xaxis.set_major_locator(LogLocator(base=10, numticks=20))
        ax.xaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10), numticks=100))
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.grid(True, which="major", linestyle=":", linewidth=0.5)
        ax.grid(True, which="minor", linestyle=":", linewidth=0.3, alpha=0.6)
        ax.yaxis.grid(False, which="minor")


def phase_limits(ax, ph_all, step=None):
    step = step or (45 if np.ptp(ph_all) <= 180 else 90)
    lo = step * np.floor(np.nanmin(ph_all) / step)
    hi = step * np.ceil(np.nanmax(ph_all) / step)
    ax.set_ylim(lo, max(hi, lo + step))
    ax.yaxis.set_major_locator(MultipleLocator(step))


def mag_limits(ax, mag_all, margin=0.08):
    span = max(np.nanmax(mag_all) - np.nanmin(mag_all), 1.0)
    ax.set_ylim(np.nanmin(mag_all) - margin * span, np.nanmax(mag_all) + margin * span)


def bode_fig(title):
    fig, (ax1, ax2) = plt.subplots(2, 1, sharex=True,
                                   gridspec_kw={"height_ratios": [1.0, 1.0], "hspace": 0.08})
    if SHOW_TITLE and title:
        ax1.set_title(title)
    ax1.set_ylabel("Magnitude [dB]")
    ax2.set_ylabel("Phase [°]")
    ax2.set_xlabel("Frequency [Hz]")
    return fig, ax1, ax2


def info_box(ax, lines, loc="lower left"):
    pos = {"upper right": (0.97, 0.94, "right", "top"), "upper left": (0.03, 0.94, "left", "top"),
           "lower right": (0.97, 0.05, "right", "bottom"), "lower left": (0.03, 0.05, "left", "bottom")}[loc]
    ax.text(pos[0], pos[1], "\n".join(lines), transform=ax.transAxes, ha=pos[2], va=pos[3],
            fontsize=7, linespacing=1.35, zorder=6,
            bbox=dict(boxstyle="square,pad=0.35", facecolor="white", edgecolor="black", linewidth=0.5))


def shade_model_region(axes, f_from, f_to, label=True):
    if 0:
        if f_from >= f_to:
            return
        for ax in axes:
            ax.axvspan(f_from, f_to, color="0.92", zorder=0, linewidth=0)
        if label:
            axes[-1].text(np.sqrt(f_from * f_to), 0.96, "plant: R-L model", transform=axes[-1].get_xaxis_transform(),
                         ha="center", va="top", fontsize=6.5, color="0.35")


def save(fig, name):
    base = os.path.join(DATA_DIR if os.path.isdir(DATA_DIR) else ".", f"{OUT_PREFIX}_{name}")
    try:
        if SAVE_PDF:
            fig.savefig(base + ".pdf"); print(f"Saved: {base}.pdf")
        if SAVE_PNG:
            fig.savefig(base + ".png", dpi=300); print(f"Saved: {base}.png")
    except Exception as err:
        print(f"Skipping save of {name}. (Reason: {err})")

# =============================================================================
# 5. Execution
# =============================================================================
try:
    f = np.logspace(np.log10(F_MIN), np.log10(F_MAX), N_POINTS)

    print("\n" + "=" * 70)
    blocks = {}
    for key, fn in (("C", CSV_PI), ("A", CSV_LM), ("P", CSV_PLANT), ("H", CSV_FB)):
        fr, mg, ph = load_rigol_bode(fn)
        mg, ph = despike(fr, mg, ph, fn)
        blocks[key] = dict(raw=(fr, mg, ph), h=frf_on_grid(fr, mg, ph, f), fmin=fr.min(), fmax=fr.max())

    for key, name in (("C", "PI controller"), ("A", "LM3886 stage"), ("P", "Coil + shunt"), ("H", "Current sense")):
        b = blocks[key]
        note = "" if (b["fmin"] <= F_MIN * 1.001 and b["fmax"] >= F_MAX * 0.999) else "  <- outside sweep: edge held"
        if key == "P" and PLANT_EXTEND == "rl" and note:
            note = "  <- outside sweep: R-L model"
        print(f"  {key} {name:14s} measured {fmt_freq(b['fmin']):>9s} - {fmt_freq(b['fmax']):>9s}{note}")

    # Plant extension with an R-L model
    fp, mp, pp = blocks["P"]["raw"]
    if PLANT_EXTEND == "rl":
        r_coil, l_coil = identify_rl(fp, mp, pp)
        # scale the model at each end so it joins the measurement without a step
        h_edge = frf_on_grid(fp, mp, pp, np.array([fp.min(), fp.max()]))
        k_lo, k_hi = h_edge / rl_plant(np.array([fp.min(), fp.max()]), r_coil, l_coil)
        h_rl = rl_plant(f, r_coil, l_coil)
        blocks["P"]["h"] = np.where(f > fp.max(), k_hi * h_rl,
                                    np.where(f < fp.min(), k_lo * h_rl, blocks["P"]["h"]))
        tau = l_coil / (r_coil + R_SHUNT)
        print(f"  Plant R-L: R_coil = {fmt_si(r_coil, 'Ω', 4)}, L = {fmt_si(l_coil, 'H', 4)}, "
              f"tau = {fmt_si(tau, 's', 4)}, pole = {fmt_freq(1 / (2 * np.pi * tau))}")
        print(f"  R-L model joined at {fmt_freq(fp.max())}: x{abs(k_hi):.3f}, "
              f"{np.degrees(np.angle(k_hi)):+.1f}° correction")

    # Open loop
    prod = FB_PATH_SCALE * blocks["C"]["h"] * blocks["A"]["h"] * blocks["P"]["h"] * blocks["H"]["h"]
    if LOOP_SIGN == "auto":
        ph_lf = np.degrees(np.angle(prod[:5])).mean()
        sign = -1.0 if abs(abs(ph_lf) - 180) < 90 else 1.0
    else:
        sign = float(LOOP_SIGN)
    L = sign * prod
    T = L / (1 + L)
    S = 1 / (1 + L)

    # --- Margins -------------------------------------------------------------
    L_db, L_ph = db(L), phase_deg(L, f)
    fc, ic = log_interp_cross(f, L_db, 0.0)
    pm = None
    if fc:
        ph_c = np.interp(np.log10(fc), np.log10(f), L_ph)
        pm = 180 + ((ph_c + 180) % 360 - 180) if ph_c > -180 else 180 + ph_c
    f180, i180 = log_interp_cross(f, L_ph, -180.0)
    gm = -np.interp(np.log10(f180), np.log10(f), L_db) if f180 else None
    s_max = np.abs(S).max(); f_smax = f[np.argmax(np.abs(S))]
    T_db = db(T)
    f_bw, _ = log_interp_cross(f, T_db, T_db[0] - 3.0)
    t_peak = T_db.max() - T_db[0]; f_tpk = f[np.argmax(T_db)]

    print("-" * 70)
    print(f"  Loop sign: {'-' if sign < 0 else '+'}C·A·P·H  (FB_PATH_SCALE = {FB_PATH_SCALE:g})")
    print(f"  Crossover fc          = {fmt_freq(fc)}")
    print(f"  Phase margin          = {pm:.1f}°" if pm is not None else "  Phase margin          = -")
    print(f"  Gain margin           = {gm:.1f} dB at {fmt_freq(f180)}" if gm is not None
          else f"  Gain margin           = > {-L_db[-1]:.1f} dB (no -180° crossing below {fmt_freq(F_MAX)})")
    print(f"  |S| max               = {db(s_max):.2f} dB at {fmt_freq(f_smax)}  "
          f"(modulus margin 1/|S|max = {1/s_max:.2f})")
    print(f"  CL bandwidth (-3 dB)  = {fmt_freq(f_bw)},  peaking {t_peak:.2f} dB at {fmt_freq(f_tpk)}")
    if PLANT_EXTEND == "rl":
        pf = blocks["P"]["fmax"]
        if fc and fc > pf:
            print("  Note: crossover is above the plant sweep end -> PM relies on the R-L plant model.")
        if f180 and f180 > pf:
            print("  Note: the -180° crossing is above the plant sweep end -> GM relies on the R-L plant model.")
        if s_max and f_smax > pf:
            print("  Note: |S|max is above the plant sweep end -> it relies on the R-L plant model.")

    # --- Measured closed loop (optional) ----------------------------------------
    cl = None
    if CSV_CL:
        try:
            fcl, mcl, pcl = load_rigol_bode(CSV_CL)
            h_cl = 10**(mcl / 20) * np.exp(1j * np.radians(pcl))
            T_meas = h_cl / REF_SCALE
            cl = dict(f=fcl, h=h_cl, L=T_meas / (1 - T_meas))
            fc_m, _ = log_interp_cross(fcl, db(cl["L"]), 0.0)
            if fc_m:
                ph_m = np.interp(np.log10(fc_m), np.log10(fcl), phase_deg(cl["L"], fcl))
                print(f"  From measured CL: fc = {fmt_freq(fc_m)}, PM = {180 + ph_m:.1f}°")
        except Exception as err:
            print(f"  Measured CL skipped: {err}")
    print("=" * 70 + "\n")

    f_model_from = blocks["P"]["fmax"] if PLANT_EXTEND == "rl" else F_MAX

    # -------------------------------------------------------------------------
    # Figure: blocks
    # -------------------------------------------------------------------------
    if SHOW_BLOCKS:
        fig, ax1, ax2 = bode_fig("Measured loop blocks")
        mags, phs = [], []
        for key, lab, col in (("C", "PI controller", C_BLUE), ("A", "LM3886 stage", C_ORANGE),
                              ("P", "Coil + shunt", C_YELLOW), ("H", "Current sense", C_PURPLE)):
            h = blocks[key]["h"]
            m, p = db(h), phase_deg(h, f)
            ax1.plot(f, m, color=col, label=lab)
            ax2.plot(f, p, color=col)
            mags.append(m); phs.append(p)
        shade_model_region((ax1, ax2), f_model_from, F_MAX)
        mag_limits(ax1, np.concatenate(mags))
        phase_limits(ax2, np.concatenate(phs))
        ax1.legend(loc="lower left", handlelength=1.8, borderpad=0.3, ncol=2, fontsize=7)
        style_freq_axes((ax1, ax2), F_MIN, F_MAX)
        fig.align_ylabels((ax1, ax2))
        save(fig, "blocks")

    # -------------------------------------------------------------------------
    # Figure: open loop L
    # -------------------------------------------------------------------------
    fig, ax1, ax2 = bode_fig("Open-loop transfer function L")
    ax1.plot(f, L_db, color=C_BLUE, label="From blocks L=−C·A·P·H", zorder=4)
    ax2.plot(f, L_ph, color=C_BLUE, label="From blocks L=−C·A·P·H", zorder=4)
    mags, phs = [L_db], [L_ph]
    if cl is not None and SHOW_L_FROM_CL:
        sel = (cl["f"] >= F_MIN) & (cl["f"] <= F_MAX)
        m_cl, p_cl = db(cl["L"])[sel], phase_deg(cl["L"][sel], cl["f"][sel])
        ax1.plot(cl["f"][sel], m_cl, color=C_ORANGE, linestyle="--", marker="o", markersize=2,
                 markeredgewidth=0, label="From measured CL", zorder=3)
        ax2.plot(cl["f"][sel], p_cl, color=C_ORANGE, linestyle="--", marker="o", markersize=2,
                 markeredgewidth=0, label="From measured CL", zorder=3)
    ax1.axhline(0, color="black", linewidth=0.5, zorder=2)
    ax2.axhline(-180, color="black", linewidth=0.5, zorder=2)
    if fc:
        for ax in (ax1, ax2):
            ax.axvline(fc, color="0.35", linewidth=0.5, linestyle=":", zorder=2)
        ph_c = np.interp(np.log10(fc), np.log10(f), L_ph)
        ax2.annotate("", xy=(fc, -180), xytext=(fc, ph_c),
                     arrowprops=dict(arrowstyle="<->", linewidth=0.6, color=C_ORANGE, shrinkA=0, shrinkB=0))
    lines = [rf"$f_\mathrm{{c}}$ = {fmt_freq(fc)}",
             f"PM = {pm:.1f}°" if pm is not None else "PM = -",
             f"GM = {gm:.1f} dB" if gm is not None else f"GM > {-L_db[-1]:.0f} dB"]
    info_box(ax1, lines, "lower left")
    shade_model_region((ax1, ax2), f_model_from, F_MAX)
    mag_limits(ax1, np.concatenate(mags))
    phase_limits(ax2, np.concatenate(phs + [[-180]]))
    if cl is not None and SHOW_L_FROM_CL:
        ax2.legend(loc="lower left", handlelength=1.8, borderpad=0.3)
    style_freq_axes((ax1, ax2), F_MIN, F_MAX)
    fig.align_ylabels((ax1, ax2))
    save(fig, "oltf")

    # -------------------------------------------------------------------------
    # Figure: closed loop (command -> curr_fb)
    # -------------------------------------------------------------------------
    T_ref = REF_SCALE * T
    fig, ax1, ax2 = bode_fig("Closed-loop transfer function (command → curr_fb)\n Small Signal Response (10mA pk2pk)")
    m_t, p_t = db(T_ref), phase_deg(T_ref, f)
    mags, phs = [m_t], [p_t]
    if cl is not None:
        sel = (cl["f"] >= F_MIN) & (cl["f"] <= F_MAX)
        m_m = db(cl["h"])[sel]
        p_m = phase_deg(cl["h"][sel], cl["f"][sel])
        p_m += 360 * np.round((np.interp(np.log10(cl["f"][sel][0]), np.log10(f), p_t) - p_m[0]) / 360)
        ax1.plot(cl["f"][sel], m_m, color=C_BLUE, marker="o", markersize=2, markeredgewidth=0,
                 label="Measurement", zorder=3)
        ax2.plot(cl["f"][sel], p_m, color=C_BLUE, marker="o", markersize=2, markeredgewidth=0, zorder=3)
        mags.append(m_m); phs.append(p_m)
    ax1.plot(f, m_t, color=C_ORANGE, linestyle="--", label="From blocks T=L/(1+L)", zorder=4)
    ax2.plot(f, p_t, color=C_ORANGE, linestyle="--", zorder=4)
    info_box(ax1, [rf"$f_\mathrm{{-3dB}}$ = {fmt_freq(f_bw)}",
                   f"Peaking = {t_peak:.2f} dB"], "lower left")
    shade_model_region((ax1, ax2), f_model_from, F_MAX)
    mag_limits(ax1, np.concatenate(mags))
    phase_limits(ax2, np.concatenate(phs))
    ax2.legend(*ax1.get_legend_handles_labels(), loc="lower left", handlelength=1.8, borderpad=0.3)
    style_freq_axes((ax1, ax2), F_MIN, F_MAX)
    fig.align_ylabels((ax1, ax2))
    save(fig, "cltf")

    # -------------------------------------------------------------------------
    # Figure: sensitivity S and complementary sensitivity T (magnitudes)
    # -------------------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(FIG_WIDTH_IN, FIG_HEIGHT_IN * 0.62))
    if SHOW_TITLE:
        ax.set_title("Sensitivity S and complementary sensitivity T")
    ax.plot(f, db(S), color=C_BLUE, label=r"$|S| = |1/(1+L)|$", zorder=4)
    ax.plot(f, db(T), color=C_ORANGE, linestyle="--", label=r"$|T| = |L/(1+L)|$", zorder=4)
    if cl is not None:
        sel = (cl["f"] >= F_MIN) & (cl["f"] <= F_MAX)
        S_meas = 1 - cl["h"][sel] / REF_SCALE
        ax.plot(cl["f"][sel], db(S_meas), color=C_BLUE, linestyle="none", marker="o", markersize=2,
                markeredgewidth=0, label=r"$|S|$ from measured CL", zorder=3)
    ax.axhline(db(s_max), color="0.35", linewidth=0.5, linestyle=":", zorder=2)
    ax.annotate(rf"$|S|_\mathrm{{max}}$ = {db(s_max):.1f} dB", xy=(f_smax, db(s_max)),
                xytext=(-6, 2), textcoords="offset points", ha="right", va="bottom", fontsize=7)
    ax.set_ylabel("Magnitude [dB]")
    ax.set_xlabel("Frequency [Hz]")
    lo = max(min(db(S).min(), db(T).min()), -60)
    ax.set_ylim(lo - 3, db(s_max) + 6)
    ax.yaxis.set_major_locator(MultipleLocator(20 if db(s_max) - lo > 40 else 10))
    shade_model_region((ax,), f_model_from, F_MAX, label=False)
    ax.legend(loc="lower left", handlelength=1.8, borderpad=0.3)
    style_freq_axes((ax,), F_MIN, F_MAX)
    save(fig, "sens")

    plt.show()

except Exception as e:
    import traceback
    traceback.print_exc()
    print(f"Error: {e}")
