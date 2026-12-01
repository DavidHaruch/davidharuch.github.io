# -*- coding: utf-8 -*-
"""
Pulsed NTC thermistor monitor for the LM3886 servo amp (J4) using a LabJack T4/T7.

The divider excitation (DAC0 -> J4 pin 4) is switched on only for a few ms per
reading, so the thermistors' average self-heating drops by roughly
PERIOD / pulse-on-time (typically 100-500x at 1 Hz).

Wiring:
    DAC0 -> J4 pin 4 (divider supply)     GND  -> J4 pin 1 (thermistor common)
    AIN0 -> J4 pin 2 (heatsink, TH2/R28)  AIN1 -> J4 pin 3 (board, TH1/R29)
    AIN2 -> J4 pin 4 (reads actual excitation for ratiometric conversion)

Edit SETTINGS, run with F5. Ctrl+C (or Spyder's stop button) to end.
"""
import csv
import datetime
import math
import time

# =============================== SETTINGS ===================================
PERIOD_S   = 1.0              # measurement period
V_EXC      = 3.3              # excitation voltage applied during the pulse
SETTLE_US  = 1000             # wait after excitation on, before sampling
N_SAMPLES  = 4                # samples per channel per pulse (averaged)

DAC        = "DAC0"
EXC_CH     = "AIN2"
CHANNELS   = {                # name: (AIN, divider top resistor in ohms)
    "heatsink": ("AIN0", 3000.0),
    "board":    ("AIN1", 10000.0),
}

# NTC model (check your thermistor's datasheet)
R0_OHM, BETA, T0_C = 10000.0, 3950.0, 25.0

ALARM_C    = {"heatsink": 80.0, "board": 60.0}   # print a warning above these
# LOG_FILE   = "thermistor_log_2026_11_27_articmx6.csv"                # None to disable logging
LOG_FILE   = None                # None to disable logging
RESOLUTION_INDEX = 8          # T7: 0 = default; higher = slower, quieter
SIMULATE   = False            # True: run without hardware (fake readings)
# ===========================================================================


def ntc_temp_c(v_node, v_exc, r_top):
    ratio = min(max(v_node / v_exc, 1e-5), 1 - 1e-5)
    r = r_top * ratio / (1 - ratio)
    inv_t = 1 / (T0_C + 273.15) + math.log(r / R0_OHM) / BETA
    return 1 / inv_t - 273.15


# ---------------- hardware / simulation layer ----------------
if SIMULATE:
    class _Sim:
        WRITE, READ = 1, 0
        def __init__(self):
            self.dac = 0.0
        def eNames(self, h, n, names, writes, nvals, vals):
            out = []
            for nm, w, v in zip(names, writes, vals):
                if w:
                    if nm == DAC:
                        self.dac = v
                    out.append(v)
                elif nm == EXC_CH:
                    out.append(self.dac)
                else:
                    key = [k for k, c in CHANNELS.items() if c[0] == nm][0]
                    t = 45.0 if key == "heatsink" else 30.0
                    r = R0_OHM * math.exp(BETA * (1/(t+273.15) - 1/(T0_C+273.15)))
                    rt = CHANNELS[key][1]
                    out.append(self.dac * r / (rt + r))
            return out
    sim = _Sim()
    WRITE, READ = sim.WRITE, sim.READ
else:
    from labjack import ljm
    WRITE, READ = ljm.constants.WRITE, ljm.constants.READ


def open_device():
    if SIMULATE:
        return None
    h = ljm.openS("ANY", "ANY", "ANY")
    ljm.eWriteName(h, DAC, 0.0)
    ains = [c[0] for c in CHANNELS.values()] + [EXC_CH]
    for a in ains:                       # T7 only; harmless to skip on T4
        for reg, val in ((f"{a}_RANGE", 10.0),
                         (f"{a}_RESOLUTION_INDEX", RESOLUTION_INDEX),
                         (f"{a}_SETTLING_US", 0)):
            try:
                ljm.eWriteName(h, reg, val)
            except ljm.LJMError:
                pass
    return h


def e_names(h, names, writes, vals):
    n = len(names)
    if SIMULATE:
        return sim.eNames(h, n, names, writes, [1] * n, vals)
    return ljm.eNames(h, n, names, writes, [1] * n, vals)


USE_DEVICE_WAIT = True   # use WAIT_US_BLOCKING in the same packet if supported

def pulse_read(h):
    """Excitation on -> settle -> sample -> excitation off. Returns
    (dict of averaged node voltages, excitation V, on-time s)."""
    global USE_DEVICE_WAIT
    read_names = [c[0] for c in CHANNELS.values()] + [EXC_CH]
    reads = read_names * N_SAMPLES
    t0 = time.perf_counter()
    if USE_DEVICE_WAIT:
        names = [DAC, "WAIT_US_BLOCKING"] + reads + [DAC]
        writes = [WRITE, WRITE] + [READ] * len(reads) + [WRITE]
        vals = [V_EXC, SETTLE_US] + [0] * len(reads) + [0.0]
        try:
            res = e_names(h, names, writes, vals)[2:-1]
        except Exception:
            USE_DEVICE_WAIT = False   # fall back to host-timed pulse
            _safe_dac_off(h)
            return pulse_read(h)
    else:
        try:
            e_names(h, [DAC], [WRITE], [V_EXC])
            time.sleep(SETTLE_US / 1e6)
            res = e_names(h, reads, [READ] * len(reads), [0] * len(reads))
        finally:
            _safe_dac_off(h)
    t_on = time.perf_counter() - t0

    k = len(read_names)
    avg = [sum(res[i::k]) / N_SAMPLES for i in range(k)]
    v_nodes = {name: avg[i] for i, name in enumerate(CHANNELS)}
    return v_nodes, avg[-1], t_on


def _safe_dac_off(h):
    try:
        e_names(h, [DAC], [WRITE], [0.0])
    except Exception:
        pass


# ---------------- main loop ----------------
h = open_device()
log = None
if LOG_FILE:
    log_fh = open(LOG_FILE, "a", newline="")
    log = csv.writer(log_fh)
    if log_fh.tell() == 0:
        log.writerow(["timestamp", "elapsed_s"] + [f"{k}_C" for k in CHANNELS]
                     + ["v_exc", "pulse_ms"])

print(f"Pulsed NTC monitor: {PERIOD_S:g} s period, settle {SETTLE_US} us, "
      f"{N_SAMPLES} samples/channel")
t_start = time.monotonic()
next_t = t_start
first = True
try:
    while True:
        v_nodes, v_exc, t_on = pulse_read(h)
        if v_exc < 0.5 * V_EXC:
            print(f"warning: excitation read {v_exc:.3f} V - check DAC0/AIN2 wiring")
            v_exc = max(v_exc, 1e-3)
        temps = {k: ntc_temp_c(v, v_exc, CHANNELS[k][1]) for k, v in v_nodes.items()}

        if first:
            mode = "in-device wait" if USE_DEVICE_WAIT else "host-timed"
            print(f"pulse on-time {t_on*1e3:.1f} ms ({mode}) -> average "
                  f"self-heating reduced ~{PERIOD_S/t_on:.0f}x vs continuous")
            first = False

        elapsed = time.monotonic() - t_start
        line = "  ".join(f"{k} {t:6.2f} C" for k, t in temps.items())
        alarms = [k for k, t in temps.items() if t > ALARM_C.get(k, 1e9)]
        print(f"{elapsed:8.1f} s  {line}" + ("   ** OVER TEMP: " + ", ".join(alarms)
                                             if alarms else ""))
        if log:
            log.writerow([datetime.datetime.now().isoformat(timespec="seconds"),
                          f"{elapsed:.2f}"] + [f"{temps[k]:.3f}" for k in CHANNELS]
                         + [f"{v_exc:.4f}", f"{t_on*1e3:.2f}"])
            log_fh.flush()

        next_t += PERIOD_S
        delay = next_t - time.monotonic()
        if delay > 0:
            time.sleep(delay)
        else:
            next_t = time.monotonic()   # fell behind; resync
        if SIMULATE and elapsed > 3 * PERIOD_S:
            break
except KeyboardInterrupt:
    pass
finally:
    if h is not None:
        _safe_dac_off(h)
        ljm.close(h)
    if log:
        log_fh.close()
    print("stopped, excitation off")