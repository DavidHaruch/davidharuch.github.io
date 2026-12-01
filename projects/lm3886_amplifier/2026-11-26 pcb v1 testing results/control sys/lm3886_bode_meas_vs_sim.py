import os
import re
import shutil
import subprocess
import tempfile
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator, MultipleLocator, NullFormatter

# =============================================================================
# USER SETTINGS  (edit here, then F5)
# =============================================================================
csv_filename = r"C:\Users\david\Documents\GitHub\davidharuch.github.io\projects\lm3886_amplifier\2026-11-26 pcb v1 testing results\control sys\lm3886 stage bode 11_26_20260.csv"

FIG_WIDTH_IN  = 3.5
FIG_HEIGHT_IN = 3.0

SHOW_TITLE  = True
plot_title  = "LM3886 power stage, Rf = 20kΩ, Ri = 1kΩ"

LABEL       = "Measurement"   # legend entry; None hides the measurement legend entry
LINE_COLOR  = "#0072BD"       # MATLAB blue
LINE_WIDTH  = 1.0
SHOW_DOTS   = True
MARKER_SIZE = 2.0

WRAP_PHASE  = True            # wrap phase to [-180, 180)
PHASE_STEP  = None            # [deg]; None = auto
MAG_STEP    = None            # [dB];  None = auto
REF_FREQ    = 1e3             # [Hz] mid-band frequency used as the gain reference

SAVE_PDF    = True
SAVE_PNG    = True

# -----------------------------------------------------------------------------
# Circuit  (EDIT to the PCB v1 values; None = component not fitted / shorted)
#
#  Non-inverting (INVERTING = False), LM3886 datasheet-style:
#
#   gen --R_SRC--[in]--C_IN--+--R_B------------(+IN)
#                            |                        LM3886 --[out]--+-- L_O||R_O --[load]-- R_LOAD -- L_LOAD -- GND
#                          R_BIAS        +---(-IN)          |         |
#                            |           |                  |       R_SN
#                           GND          +----- R_F --------+       C_SN
#                                        |                           GND
#                                       R_I -- C_I -- GND     (C_F across R_F, optional)
#
#  Inverting (INVERTING = True):  [in]--C_IN--R_I--(-IN),  R_F (||C_F) out->-IN,
#                                 (+IN)--R_B--GND,  R_BIAS and C_I unused.
#
#  The Bode plot is V(OUT_NODE) / V(in), i.e. Rigol CH1 on "in", CH2 on OUT_NODE.
# -----------------------------------------------------------------------------
INVERTING = False

R_SRC  = 50.0       # [Ω] generator output impedance (only matters if CH1 is before it)
C_IN   = None       # [F] input DC-block cap
R_BIAS = None       # [Ω] +IN bias resistor to ground (needed if C_IN is fitted)
R_B    = 1e3        # [Ω] series resistor into +IN (inverting: +IN to GND)
R_F    = 20e3       # [Ω] feedback resistor
C_F    = None       # [F] cap across R_F
R_I    = 1e3        # [Ω] feedback-leg resistor (inverting: input resistor)
C_I    = None       # [F] feedback-leg DC-block cap (non-inverting only)

R_SN   = 2.7        # [Ω] Zobel resistor   (None = no Zobel)
C_SN   = 100e-9     # [F] Zobel capacitor
L_O    = None       # [H] output inductor  (None = short)
R_O    = None       # [Ω] resistor across L_O (or series isolation R if L_O is None)
R_LOAD = 8.0        # [Ω] load / coil resistance (+ shunt)   (None = open)
L_LOAD = None       # [H] load / coil inductance              (None = 0)

OUT_NODE = "out"    # "out" = LM3886 pin 3, "load" = after L_O/R_O

VS     = 35.0       # [V] ±supply (SPICE only, sets the operating point)
R_MUTE = 10e3       # [Ω] mute pin to V- (draws >0.5 mA to un-mute)

# -----------------------------------------------------------------------------
# Simulation 1: TI LM3886 SPICE model, run in LTspice (or ngspice) in batch mode
# -----------------------------------------------------------------------------
SHOW_SPICE   = True
SPICE_LABEL  = "SPICE (TI model)"
SPICE_COLOR  = "#D95319"      # MATLAB orange
SPICE_STYLE  = "--"
SPICE_ENGINE = "ltspice"      # "ltspice" or "ngspice"
SPICE_LIB    = r"C:\Users\david\Documents\GitHub\davidharuch.github.io\projects\lm3886_amplifier\LM3886.lib"
SUBCKT_NAME  = None           # None = first .SUBCKT found in SPICE_LIB
SPICE_PTS_PER_DEC = 100
KEEP_NETLIST = True           # copy the netlist (lm3886_ac.cir) next to the CSV for inspection

LTSPICE_EXE = None            # None = try the usual install paths
NGSPICE_EXE = "ngspice"

# Subcircuit pin -> circuit net. Keys are the pin names on the .SUBCKT line
# (the script prints them). TI's model uses the TO-220 pin numbers:
#   1,5 = V+   3 = OUT   4 = V-   7 = GND   8 = MUTE   9 = -IN   10 = +IN   2,6,11 = NC
# Any pin not listed here is tied to ground through 1 GΩ (avoids "node 11 floating").
PIN_MAP = {
    "1": "vcc", "5": "vcc", "4": "vee", "3": "out",
    "7": "0", "8": "mute", "9": "inn", "10": "inp",
}

# -----------------------------------------------------------------------------
# Simulation 2 (optional): linear datasheet model of the LM3886 solved in Python
#   A(s) = A0 / ((1 + s/wp1)(1 + s/wp2)) * exp(-s*TD),  wp1 = 2π·GBW/A0
#   A0 and GBW are datasheet typicals; F_P2 and TD are estimates to tune.
# -----------------------------------------------------------------------------
SHOW_MODEL  = False
MODEL_LABEL = "Datasheet model"
MODEL_COLOR = "#7E2F8E"       # MATLAB purple
MODEL_STYLE = ":"
A0_DB    = 115.0     # open-loop gain [dB] (datasheet typ.)
GBW      = 8e6       # gain-bandwidth [Hz] (datasheet typ.)
F_P2     = 1.5e6     # second pole [Hz]  (estimate; LM3886 is only stable for gain >= 10)
TD       = 0.0       # excess delay [s]
R_OUT_OL = 0.5       # open-loop output resistance [Ω] (estimate)

SHOW_SUMMARY = True  # print gain / bandwidth / peaking table for all curves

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
    """Mid-band gain at REF_FREQ, upper -3 dB frequency, peaking above it."""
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
# 3. Circuit description (shared by the SPICE netlist and the Python model)
#    Each element: (name, type, node1, node2, value). Value None -> 1 mΩ short.
# =============================================================================
SHORT = 1e-3

def build_elements():
    el = []
    def add(name, typ, a, b, val, short_if_none=True):
        if val is None:
            if short_if_none:
                el.append((name, "R", a, b, SHORT))
            return
        el.append((name, typ, a, b, val))

    add("RSRC", "R", "src", "in", R_SRC)
    add("CIN",  "C", "in", "nb", C_IN)
    if INVERTING:
        add("RI", "R", "nb", "inn", R_I)
        add("RB", "R", "inp", "0", R_B)
    else:
        add("RBIAS", "R", "nb", "0", R_BIAS, short_if_none=False)
        add("RB",    "R", "nb", "inp", R_B)
        add("RI",    "R", "inn", "nci", R_I)
        add("CI",    "C", "nci", "0", C_I)
    add("RF", "R", "out", "inn", R_F)
    add("CF", "C", "out", "inn", C_F, short_if_none=False)

    if R_SN is not None and C_SN is not None:
        add("RSN", "R", "out", "nsn", R_SN)
        add("CSN", "C", "nsn", "0", C_SN)

    if L_O is None and R_O is None:
        add("RO", "R", "out", "load", None)
    else:
        add("LO", "L", "out", "load", L_O, short_if_none=False)
        add("RO", "R", "out", "load", R_O, short_if_none=False)

    if R_LOAD is not None:
        add("RL", "R", "load", "nll", R_LOAD)
        add("LL", "L", "nll", "0", L_LOAD)
    return el

# =============================================================================
# 4. Simulation 1: SPICE
# =============================================================================
def find_ltspice():
    if LTSPICE_EXE:
        return LTSPICE_EXE
    cands = [
        r"C:\Program Files\ADI\LTspice\LTspice.exe",
        os.path.expandvars(r"%LOCALAPPDATA%\Programs\ADI\LTspice\LTspice.exe"),
        r"C:\Program Files\LTC\LTspiceXVII\XVIIx64.exe",
        r"C:\Program Files (x86)\LTC\LTspiceIV\scad3.exe",
    ]
    for c in cands:
        if os.path.exists(c):
            return c
    return shutil.which("LTspice") or shutil.which("ltspice")


def read_subckt_pins(lib_path, name=None):
    """Return (subckt name, [pins]) from the .SUBCKT line (handles '+' continuations)."""
    with open(lib_path, "r", errors="ignore") as fh:
        lines = fh.read().splitlines()
    for i, ln in enumerate(lines):
        tok = ln.strip().split()
        if len(tok) >= 2 and tok[0].upper() == ".SUBCKT" and (name is None or tok[1].upper() == name.upper()):
            words = tok[1:]
            j = i + 1
            while j < len(lines) and lines[j].lstrip().startswith("+"):
                words += lines[j].lstrip()[1:].split()
                j += 1
            pins = []
            for w in words[1:]:
                if "=" in w or w.upper() in ("PARAMS:", "OPTIONAL:"):
                    break
                pins.append(w)
            return words[0], pins
    raise ValueError(f"No .SUBCKT{(' ' + name) if name else ''} line found in {lib_path} "
                     "(the model may be encrypted -- set SUBCKT_NAME and check the pin order "
                     "in the matching .asy symbol)")


def spice_value(v):
    return f"{v:.6g}"


def build_netlist(f_lo, f_hi):
    sub, pins = read_subckt_pins(SPICE_LIB, SUBCKT_NAME)
    nets, nc = [], []
    for p in pins:
        net = PIN_MAP.get(p)
        if net is None:
            net = f"nc_{re.sub(r'[^A-Za-z0-9]', '_', p)}"
            nc.append(net)
        nets.append(net)

    lines = [f"* LM3886 stage AC sweep (auto-generated)",
             f'.include "{os.path.abspath(SPICE_LIB)}"',
             "V1 src 0 DC 0 AC 1",
             f"VCC vcc 0 DC {VS}",
             f"VEE vee 0 DC {-VS}",
             f"RMUTE mute vee {spice_value(R_MUTE)}"]
    for name, typ, a, b, val in build_elements():
        lines.append(f"{typ}_{name} {a} {b} {spice_value(val)}")
    for k, net in enumerate(nc):
        lines.append(f"RNC{k} {net} 0 1G")
    lines.append(f"X1 {' '.join(nets)} {sub}")
    lines.append(f".ac dec {SPICE_PTS_PER_DEC} {f_lo:.6g} {f_hi:.6g}")
    lines.append(".end")
    return "\n".join(lines) + "\n", sub, pins, nets


def read_raw(path):
    """Minimal LTspice / ngspice binary .raw reader (AC = complex data)."""
    with open(path, "rb") as fh:
        b = fh.read()
    utf16 = len(b) > 1 and b[1] == 0
    enc = "utf-16-le" if utf16 else "latin-1"
    marker = "Binary:\n".encode(enc)
    idx = b.find(marker)
    if idx < 0:
        raise ValueError("Only binary .raw files are supported")
    header = b[:idx].decode(enc)
    nvar = int(re.search(r"No\. Variables:\s*(\d+)", header).group(1))
    npts = int(re.search(r"No\. Points:\s*(\d+)", header).group(1))
    flags = re.search(r"Flags:\s*(.*)", header).group(1).lower()
    if "complex" not in flags:
        raise ValueError("Expected complex (AC) data in .raw file")
    vblock = re.split(r"^Variables:\s*$", header, flags=re.M)[1].strip().splitlines()[:nvar]
    names = [ln.split()[1].lower() for ln in vblock]
    data = np.frombuffer(b[idx + len(marker):], dtype=np.complex128, count=nvar * npts)
    data = data.reshape(npts, nvar)
    return {n: data[:, k] for k, n in enumerate(names)}


def run_spice(f_lo, f_hi, save_dir):
    netlist, sub, pins, nets = build_netlist(f_lo, f_hi)
    print(f"SPICE: subcircuit {sub}, pins " +
          ", ".join(f"{p}->{n}" for p, n in zip(pins, nets)))

    work = tempfile.mkdtemp(prefix="lm3886_")
    cir = os.path.join(work, "lm3886_ac.cir")
    raw = os.path.join(work, "lm3886_ac.raw")
    with open(cir, "w") as fh:
        fh.write(netlist)
    if KEEP_NETLIST:
        with open(os.path.join(save_dir, "lm3886_ac.cir"), "w") as fh:
            fh.write(netlist)

    if SPICE_ENGINE.lower() == "ltspice":
        exe = find_ltspice()
        if not exe:
            raise FileNotFoundError("LTspice not found -- set LTSPICE_EXE")
        cmd = [exe, "-b", cir]
    else:
        cmd = [NGSPICE_EXE, "-b", "-r", raw, cir]
    res = subprocess.run(cmd, cwd=work, capture_output=True, text=True, timeout=300)

    if not os.path.exists(raw):
        log = os.path.join(work, "lm3886_ac.log")
        msg = open(log, errors="ignore").read() if os.path.exists(log) else res.stdout + res.stderr
        raise RuntimeError(f"SPICE run produced no .raw file. Log:\n{msg[-2000:]}")

    v = read_raw(raw)
    f = np.real(v["frequency"])
    h = v[f"v({OUT_NODE})"] / v["v(in)"]
    return f, h

# =============================================================================
# 5. Simulation 2: linear datasheet model, AC nodal analysis in Python
# =============================================================================
def run_model(f):
    el = build_elements()
    nodes = sorted(({n for e in el for n in e[2:4]} | {"inp", "inn", "out", "oi"}) - {"0"})
    ix = {n: i for i, n in enumerate(nodes)}
    N = len(nodes)
    a0 = 10**(A0_DB / 20)
    wp1, wp2 = 2 * np.pi * GBW / a0, 2 * np.pi * F_P2
    el = el + [("ROUT", "R", "oi", "out", R_OUT_OL)]

    h = np.zeros(len(f), dtype=complex)
    for k, fk in enumerate(f):
        s = 2j * np.pi * fk
        M = np.zeros((N + 2, N + 2), dtype=complex)
        rhs = np.zeros(N + 2, dtype=complex)
        for _, typ, a, b, val in el:
            y = 1 / val if typ == "R" else (s * val if typ == "C" else 1 / (s * val))
            for p, q, sg in ((a, a, 1), (b, b, 1), (a, b, -1), (b, a, -1)):
                if p != "0" and q != "0":
                    M[ix[p], ix[q]] += sg * y
        # V1: V(src) = 1   (extra row/col N)
        M[ix["src"], N] += 1; M[N, ix["src"]] = 1; rhs[N] = 1
        # Op-amp VCVS: V(oi) = A(s) (V(inp) - V(inn))   (extra row/col N+1)
        A = a0 / ((1 + s / wp1) * (1 + s / wp2)) * np.exp(-s * TD)
        M[ix["oi"], N + 1] += 1
        M[N + 1, ix["oi"]] = 1
        M[N + 1, ix["inp"]] = -A
        M[N + 1, ix["inn"]] = A
        x = np.linalg.solve(M, rhs)
        h[k] = x[ix[OUT_NODE]] / x[ix["in"]]
    return h

# =============================================================================
# 6. Execution
# =============================================================================
try:
    freq, mag, phase = load_rigol_bode(csv_filename)
    if WRAP_PHASE:
        phase = wrap180(phase)
    save_dir = os.path.dirname(os.path.abspath(csv_filename))

    curves = []   # (label, f, mag, phase, color, style)

    if SHOW_SPICE:
        try:
            f_sp, h_sp = run_spice(freq.min(), freq.max(), save_dir)
            ph = np.degrees(np.unwrap(np.angle(h_sp)))
            curves.append((SPICE_LABEL, f_sp, 20 * np.log10(np.abs(h_sp)),
                           wrap180(ph) if WRAP_PHASE else ph, SPICE_COLOR, SPICE_STYLE))
        except Exception as sp_err:
            print(f"SPICE simulation skipped: {sp_err}")

    if SHOW_MODEL:
        f_m = np.logspace(np.log10(freq.min()), np.log10(freq.max()), 800)
        h_m = run_model(f_m)
        ph = np.degrees(np.unwrap(np.angle(h_m)))
        curves.append((MODEL_LABEL, f_m, 20 * np.log10(np.abs(h_m)),
                       wrap180(ph) if WRAP_PHASE else ph, MODEL_COLOR, MODEL_STYLE))

    # -------------------------------------------------------------------------
    # Summary table
    # -------------------------------------------------------------------------
    if SHOW_SUMMARY:
        print("\n" + "=" * 72)
        print(f"{'':20s}{'Gain @ ' + fmt_freq(REF_FREQ):>16s}{'-3 dB':>14s}"
              f"{'Peaking':>10s}{'at':>12s}")
        for lab, f, m in [(LABEL or "Measurement", freq, mag)] + [(c[0], c[1], c[2]) for c in curves]:
            c = characterise(f, m)
            print(f"{lab:20s}{c['g_ref']:13.2f} dB{fmt_freq(c['f_3db']):>14s}"
                  f"{c['peak']:7.2f} dB{fmt_freq(c['f_pk']):>12s}")
        for lab, f, m, p, *_ in curves:
            m_at = np.interp(np.log10(freq), np.log10(f), m)
            p_at = np.interp(np.log10(freq), np.log10(f), np.unwrap(p, period=360))
            em, ep = mag - m_at, wrap180(phase - p_at)
            print(f"  meas - {lab}: mag mean {em.mean():+.2f} dB (max |{np.abs(em).max():.2f}|), "
                  f"phase mean {ep.mean():+.1f}° (max |{np.abs(ep).max():.1f}|)")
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
        ax1.legend(loc="best", handlelength=1.8, borderpad=0.3)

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
