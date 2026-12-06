"""
chladni.py - frequency sweep of a mechanical wave driver (Chladni plates, wire rings).

    python chladni.py          # Keysight DSO-X 2000 via VISA
    python chladni.py --sim    # built-in simulator, no hardware needed

Requires: numpy, matplotlib, PyQt5, pyvisa (+ Keysight IO Libraries Suite),
optional scipy (peak search).

Hardware chain
    DSO-X 2000 WaveGen -> power amplifier -> mechanical wave driver
    CH1 : differential probe 1 across the shunt R_sh (low side)  -> current
    CH2 : differential probe 2 across the driver                 -> voltage

Measurement principle
    Both channels are digitised simultaneously (:DIGitize CHAN1,CHAN2) and a sine of
    the KNOWN generator frequency  y = a*cos(wt) + b*sin(wt) + c  is least-squares
    fitted to each record (digital lock-in). This gives the amplitudes of U and I and
    the phase between them, hence |Z|, R = Re Z, X = Im Z.
"""

import sys
import os
import csv
import json
import math
import time
import threading
from datetime import datetime
from collections import OrderedDict
from dataclasses import dataclass, asdict

import numpy as np

__version__ = "2.6.0"

# =============================================================================
#  Instrument control and analysis (no GUI)
# =============================================================================

_BASE_SCALES = [1e-3, 2e-3, 5e-3, 1e-2, 2e-2, 5e-2, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0]


def scale_list(probe_ratio):
    """1-2-5 V/div sequence at the probe tip."""
    return [s * probe_ratio for s in _BASE_SCALES]


def pick_scale(peak_volts, probe_ratio, target_div=3.0):
    for s in scale_list(probe_ratio):
        if peak_volts / s <= target_div:
            return s
    return scale_list(probe_ratio)[-1]


@dataclass
class MeasConfig:
    r_shunt: float = 1.0          # Ohm
    probe1: float = 10.0          # CH1: differential probe across the shunt
    probe2: float = 10.0          # CH2: differential probe across the driver
    invert_current: bool = False  # flip the sign of CH1 (probe-1 leads swapped)
    wgen_vpp: float = 0.5         # generator amplitude, Vpp (Hi-Z load)
    wgen_max_vpp: float = 2.0     # never exceed this generator amplitude
    i_max_rms: float = 0.7        # current limit, A rms (driver fuse 1 A)
    n_periods: float = 10.0       # periods in the acquisition window
    averages: int = 1             # scope averaging (1 = normal acquisition)
    points: int = 2000            # waveform points per channel
    settle_s: float = 0.4         # wait after a frequency change


def fit_sine(t, y, f):
    """Fit y = A*cos(2*pi*f*t + phi) + c. Returns (A, phi_rad, c, resid_rms)."""
    w = 2 * math.pi * f
    M = np.column_stack([np.cos(w * t), np.sin(w * t), np.ones_like(t)])
    coef, *_ = np.linalg.lstsq(M, y, rcond=None)
    a, b, c = coef
    resid = y - M @ coef
    return math.hypot(a, b), math.atan2(-b, a), c, float(np.sqrt(np.mean(resid ** 2)))


def wrap_deg(x):
    return (x + 180.0) % 360.0 - 180.0


def analyse(t, v_shunt, v_drv, f, cfg: MeasConfig):
    sgn = -1.0 if cfg.invert_current else 1.0
    i = sgn * v_shunt / cfg.r_shunt
    Ia, Iph, _, _ = fit_sine(t, i, f)
    Ua, Uph, _, _ = fit_sine(t, v_drv, f)
    phi = wrap_deg(math.degrees(Uph - Iph))      # >0: voltage leads current
    Z = Ua / Ia if Ia > 0 else float("nan")
    return dict(f=f, Vpp=2 * Ua, Ipp=2 * Ia, phase=phi, Z=Z,
                R=Z * math.cos(math.radians(phi)), X=Z * math.sin(math.radians(phi)),
                Irms=Ia / math.sqrt(2))


class DSOX2000:
    """Keysight / Agilent DSO-X 2000 with WaveGen."""

    def __init__(self, resource_name=None, rm=None):
        import pyvisa
        log = []
        if rm is None:
            try:
                rm = pyvisa.ResourceManager()
            except Exception as e:
                log.append(f"system VISA: {e}")
                rm = pyvisa.ResourceManager("@py")
        self.rm, self.inst = rm, None
        try:
            log.append(f"VISA library: {self.rm.visalib}")
        except Exception:
            pass
        names = [resource_name] if resource_name else list(self.rm.list_resources())
        if not names:
            log.append("list_resources() returned nothing (rear USB-B port? Keysight IO Libraries? scope on?)")
        names.sort(key=lambda r: (not r.upper().startswith("USB"), r.upper().startswith("ASRL")))
        for r in names:
            try:
                dev = self.rm.open_resource(r)
                dev.timeout = 3000
                idn = dev.query("*IDN?").strip()
                if any(k in idn.upper() for k in ("DSO-X", "DSOX", "KEYSIGHT", "AGILENT")):
                    self.inst, self.idn, self.resource = dev, idn, r
                    break
                log.append(f"{r}: not a DSO-X ({idn})")
                dev.close()
            except Exception as e:
                log.append(f"{r}: {type(e).__name__}: {e}")
        if self.inst is None:
            raise RuntimeError("Keysight DSO-X oscilloscope not found.\n" + "\n".join(log))
        self.inst.timeout = 30000
        self.lock = threading.RLock()
        self.scale = {1: None, 2: None}

    def w(self, cmd):
        with self.lock:
            self.inst.write(cmd)

    def q(self, cmd):
        with self.lock:
            return self.inst.query(cmd).strip()

    def errors(self):
        errs = []
        for _ in range(20):
            e = self.q(":SYST:ERR?")
            if e.startswith("+0") or e.startswith("0"):
                break
            errs.append(e)
        return errs

    def setup(self, cfg: MeasConfig):
        with self.lock:
            self.w("*RST")
            time.sleep(2.0)
            self.w("*CLS")
            for ch, pr in ((1, cfg.probe1), (2, cfg.probe2)):
                self.w(f":CHAN{ch}:DISP ON")
                self.w(f":CHAN{ch}:PROB {pr}")
                self.w(f":CHAN{ch}:COUP DC")     # AC coupling would add phase error at low f
                self.w(f":CHAN{ch}:BWL ON")
                self.w(f":CHAN{ch}:OFFS 0")
                self.set_scale(ch, scale_list(pr)[8])
            self.w(":TIM:REF CENT")
            self.w(":TRIG:MODE EDGE")
            self.w(":TRIG:SWE AUTO")
            self.errors()
            self.w(":TRIG:EDGE:SOUR WGEN")       # both channels busy -> trigger on generator
            if self.errors():
                self.w(":TRIG:EDGE:SOUR CHAN2")
                self.w(":TRIG:EDGE:LEV 0")
            self.set_averaging(cfg.averages)
            self._waveform_format()
            self.w(":WGEN:OUTP OFF")
            self.w(":WGEN:FUNC SIN")
            self.w(":WGEN:OUTP:LOAD ONEM")
            self.w(f":WGEN:VOLT {cfg.wgen_vpp:.4f}")
            self.w(":WGEN:VOLT:OFFS 0")
            self.errors()

    def _waveform_format(self):
        self.inst.write(":WAV:POIN:MODE NORM")
        self.inst.write(":WAV:FORM WORD")
        self.inst.write(":WAV:BYT LSBF")
        self.inst.write(":WAV:UNS 1")

    def probe_readback(self):
        return float(self.q(":CHAN1:PROB?")), float(self.q(":CHAN2:PROB?"))

    def set_averaging(self, n):
        if n and n > 1:
            self.w(":ACQ:TYPE AVER")
            self.w(f":ACQ:COUN {int(n)}")
        else:
            self.w(":ACQ:TYPE NORM")

    def set_scale(self, ch, volts_per_div):
        self.w(f":CHAN{ch}:SCAL {volts_per_div:.6g}")
        self.scale[ch] = volts_per_div

    def wgen_on(self, on=True):
        self.w(f":WGEN:OUTP {'ON' if on else 'OFF'}")

    def set_amplitude(self, vpp):
        self.w(f":WGEN:VOLT {vpp:.4f}")

    def set_frequency(self, f, n_periods=10.0):
        self.w(f":WGEN:FREQ {f:.6f}")
        self.w(f":TIM:SCAL {n_periods / f / 10.0:.6g}")

    def _read_channel(self, ch, points):
        self.inst.write(f":WAV:SOUR CHAN{ch}")
        self.inst.write(f":WAV:POIN {int(points)}")
        pre = self.inst.query(":WAV:PRE?").strip().split(",")
        xinc, xorg, xref = float(pre[4]), float(pre[5]), float(pre[6])
        yinc, yorg, yref = float(pre[7]), float(pre[8]), float(pre[9])
        raw = self.inst.query_binary_values(":WAV:DATA?", datatype="H",
                                            is_big_endian=False, container=np.array)
        v = (raw.astype(float) - yref) * yinc + yorg
        t = (np.arange(len(v)) - xref) * xinc + xorg
        return t, v

    def acquire(self, points=2000):
        with self.lock:
            self.inst.write(":DIG CHAN1,CHAN2")
            self.inst.query("*OPC?")
            t, v1 = self._read_channel(1, points)
            _, v2 = self._read_channel(2, points)
        n = min(len(v1), len(v2))
        return t[:n], v1[:n], v2[:n]

    def reconnect(self):
        """Re-open the VISA session after a USB glitch (the scope keeps its settings)."""
        with self.lock:
            try:
                self.inst.close()
            except Exception:
                pass
            time.sleep(1.0)
            self.inst = self.rm.open_resource(self.resource)
            self.inst.timeout = 30000
            try:
                self.inst.clear()
            except Exception:
                pass
            self.inst.write("*CLS")
            self._waveform_format()
            for ch in (1, 2):
                if self.scale[ch]:
                    self.inst.write(f":CHAN{ch}:SCAL {self.scale[ch]:.6g}")
            self.inst.query("*OPC?")

    def run(self):
        self.w(":RUN")

    def close(self):
        try:
            self.wgen_on(False)
            self.run()
            self.inst.close()
        except Exception:
            pass


class SimulatedScope:
    """Same interface; moving-coil driver with a suspension resonance plus 'plate' modes."""
    fail_prob = 0.0                    # >0: inject random VISA-like errors (testing)

    def __init__(self, seed=0):
        self.idn = "SIMULATED,DSO-X 2002A,SIM0001,0.0"
        self.resource = "SIM"
        self.lock = threading.RLock()
        self.rng = np.random.default_rng(seed)
        self.scale = {1: 0.05, 2: 1.0}
        self.probe = (10.0, 10.0)
        self.f, self.vpp, self.on, self.np_ = 1000.0, 0.5, False, 10.0
        self.gain, self.r_out, self.r_shunt = 10.0, 0.05, 1.0
        self.Re, self.L = 3.4, 0.6e-3
        self.modes = [(45.0, 3.0)] + [(f0, 60 + 0.02 * f0) for f0 in
                                      (29.5, 113.3, 236.0, 410, 612, 788, 1043, 1260, 1590)]

    def setup(self, cfg):
        self.probe = (cfg.probe1, cfg.probe2)
        self.r_shunt, self.vpp = cfg.r_shunt, cfg.wgen_vpp
        self.scale = {1: scale_list(cfg.probe1)[8], 2: scale_list(cfg.probe2)[8]}

    def probe_readback(self): return self.probe
    def set_averaging(self, n): pass
    def set_scale(self, ch, s): self.scale[ch] = s
    def wgen_on(self, on=True): self.on = on
    def set_amplitude(self, vpp): self.vpp = vpp
    def set_frequency(self, f, n_periods=10.0): self.f, self.np_ = f, n_periods
    def run(self): pass
    def close(self): pass
    def reconnect(self): self.reconnects = getattr(self, "reconnects", 0) + 1

    def impedance(self, f):
        Z = self.Re + 2j * math.pi * f * self.L
        for k, (f0, Q) in enumerate(self.modes):
            A = 15.0 if k == 0 else 2.0 + 4.0 * ((k * 7) % 5) / 4
            Z += A / (1 + 1j * Q * (f / f0 - f0 / f))
        return Z

    def acquire(self, points=2000):
        if self.fail_prob and self.rng.random() < self.fail_prob:
            raise RuntimeError("VI_ERROR_SYSTEM_ERROR (simulated)")
        f = self.f
        t = np.linspace(-self.np_ / f / 2, self.np_ / f / 2, points)
        U0 = (self.vpp / 2) * self.gain if self.on else 0.0
        Z = self.impedance(f)
        Ic = U0 / (Z + self.r_shunt + self.r_out)
        w = 2 * math.pi * f
        i = abs(Ic) * np.cos(w * t + np.angle(Ic))
        u = abs(Ic * Z) * np.cos(w * t + np.angle(Ic * Z))
        v1 = i * self.r_shunt + self.rng.normal(0, 3e-4, points)
        v2 = u + self.rng.normal(0, 5e-3, points)
        lim1, lim2 = 4.2 * self.scale[1], 4.2 * self.scale[2]
        return t, np.clip(v1, -lim1, lim1), np.clip(v2, -lim2, lim2)


def autorange_acquire(scope, cfg: MeasConfig, max_iter=6):
    """Acquire, adjusting V/div of both channels until the signals use 1..3.6 div."""
    for _ in range(max_iter):
        t, v1, v2 = scope.acquire(cfg.points)
        changed = False
        for ch, v, pr in ((1, v1, cfg.probe1), (2, v2, cfg.probe2)):
            s = scope.scale[ch] or scale_list(pr)[8]
            peak = float(np.max(np.abs(v))) if len(v) else 0.0
            div = peak / s
            sl = scale_list(pr)
            if div >= 3.9:                                   # clipped -> two steps up
                idx = min(sl.index(min(sl, key=lambda x: abs(x - s))) + 2, len(sl) - 1)
                new = sl[idx]
            elif div > 3.6 or div < 1.0:
                new = pick_scale(peak, pr, 3.0)
            else:
                new = s
            if not math.isclose(new, s, rel_tol=1e-6):
                scope.set_scale(ch, new)
                changed = True
        if not changed:
            return t, v1, v2, False
    return t, v1, v2, True


def measure_point(scope, f, cfg: MeasConfig, state):
    """Set frequency, wait, measure (with auto-ranging and current limit)."""
    vpp = state.get("vpp", cfg.wgen_vpp)
    scope.set_frequency(f, cfg.n_periods)
    time.sleep(cfg.settle_s)
    flags = []
    for _ in range(6):
        t, v1, v2, unsettled = autorange_acquire(scope, cfg)
        if unsettled:
            flags.append("range")
        res = analyse(t, v1, v2, f, cfg)
        if res["Irms"] > cfg.i_max_rms:
            vpp = max(vpp * 0.7 * cfg.i_max_rms / res["Irms"], 0.01)
            scope.set_amplitude(vpp)
            flags.append("I-limit")
            time.sleep(min(cfg.settle_s, 0.3))
            continue
        break
    state["vpp"] = vpp
    res["flags"] = ";".join(sorted(set(flags)))
    return res


def measure_point_robust(scope, f, cfg, state, retries=3, log=print):
    """measure_point() with automatic VISA reconnect and repeat after a USB glitch."""
    for attempt in range(retries + 1):
        try:
            r = measure_point(scope, f, cfg, state)
            if attempt:
                r["flags"] = ";".join(x for x in (r["flags"], f"retry{attempt}") if x)
            return r
        except Exception as e:
            if attempt == retries:
                raise
            log(f"VISA error at {f:.2f} Hz: {e} -> reconnect, attempt {attempt + 1}/{retries}")
            time.sleep(1.0 + attempt)
            try:
                scope.reconnect()
                scope.set_amplitude(state.get("vpp", cfg.wgen_vpp))
                scope.wgen_on(True)
            except Exception as e2:
                log(f"reconnect failed: {e2}")


def frequency_list(f_start, f_stop, step):
    n = int(math.floor((f_stop - f_start) / step + 1e-9)) + 1
    return [round(f_start + k * step, 6) for k in range(n)]


# ---------------------------------------------------------------- file format
COLUMNS = [  # (csv column, internal key, format, description)
    ("run",           "run",   "{}",     "name of the sweep"),
    ("f_Hz",          "f",     "{:.4f}", "generator frequency, Hz"),
    ("Vpp_driver_V",  "Vpp",   "{:.6g}", "peak-to-peak voltage across the driver (CH2, diff. probe 2), V"),
    ("Ipp_shunt_A",   "Ipp",   "{:.6g}", "peak-to-peak current = Vpp(shunt)/R_shunt (CH1, diff. probe 1), A"),
    ("phase_deg",     "phase", "{:.3f}", "phase of the voltage relative to the current, deg (>0: voltage leads)"),
    ("Z_ohm",         "Z",     "{:.6g}", "|Z| = Vpp_driver/Ipp_shunt, Ohm (derived)"),
    ("R_ohm",         "R",     "{:.6g}", "Re Z = |Z|*cos(phase), Ohm (derived)"),
    ("X_ohm",         "X",     "{:.6g}", "Im Z = |Z|*sin(phase), Ohm (derived)"),
    ("flags",         "flags", "{}",     "quality flags: range = auto-ranging did not settle; I-limit = generator "
                                         "amplitude reduced by the current limit; retryN = point repeated after N "
                                         "USB reconnects; empty = OK"),
]


def write_csv(fn, runs, meta):
    with open(fn, "w", newline="", encoding="utf-8") as fh:
        fh.write("# Chladni / mechanical resonance - frequency sweep of the wave driver\n")
        fh.write("# Amplitudes and phase: least-squares sine fit at the generator frequency,\n")
        fh.write("# both channels sampled simultaneously by the oscilloscope.\n#\n# Columns:\n")
        w = max(len(c[0]) for c in COLUMNS)
        for col, _, _, desc in COLUMNS:
            fh.write(f"#   {col:<{w}}  {desc}\n")
        fh.write("#\n# Settings of each run (JSON):\n")
        for name in runs:
            fh.write(f"# run: {name} | {json.dumps(meta.get(name, {}), ensure_ascii=False)}\n")
        # text fields are quoted, so run names like "#1" are not taken for comments
        # (e.g. pandas.read_csv(fn, comment="#") reads this file correctly)
        wr = csv.writer(fh, quoting=csv.QUOTE_NONNUMERIC)
        wr.writerow([c[0] for c in COLUMNS])
        for name, rows in runs.items():
            for r in rows:
                out = []
                for _, key, fmt, _ in COLUMNS:
                    if key == "run":
                        out.append(str(name))
                    elif key == "flags":
                        out.append(str(r.get("flags", "") or ""))
                    else:
                        v = r.get(key, float("nan"))
                        out.append(float(fmt.format(v)) if np.isfinite(v) else "nan")
                out and wr.writerow(out)


def read_csv(fn):
    """Returns (runs, meta). Reads this format and the older chladni.py format."""
    with open(fn, newline="", encoding="utf-8") as fh:
        lines = fh.readlines()
    meta = {}
    for ln in lines:
        if ln.startswith("# run:"):
            try:
                n, m = ln[6:].split(" | ", 1)
                meta[n.strip()] = json.loads(m)
            except Exception:
                pass
    # comment lines are only those above the header row
    k = 0
    while k < len(lines) and lines[k].startswith("#"):
        k += 1
    runs = OrderedDict()
    for row in csv.DictReader(lines[k:]):
        def num(k):
            try:
                return float(row[k])
            except (KeyError, TypeError, ValueError):
                return float("nan")
        if "Z_ohm" in row:
            r = dict(f=num("f_Hz"), Vpp=num("Vpp_driver_V"), Ipp=num("Ipp_shunt_A"),
                     phase=num("phase_deg"), Z=num("Z_ohm"), R=num("R_ohm"), X=num("X_ohm"))
        else:                                                    # old format
            k = 2 * math.sqrt(2)
            r = dict(f=num("f"), Vpp=num("Urms") * k, Ipp=num("Irms") * k, phase=num("phase"),
                     Z=num("Z"), R=num("R"), X=num("X"))
        r["flags"] = row.get("flags", "") or ""
        runs.setdefault(row.get("run") or os.path.basename(fn), []).append(r)
    return runs, meta


# =============================================================================
#  GUI
# =============================================================================
from PyQt5.QtWidgets import (
    QApplication, QMainWindow, QWidget, QVBoxLayout, QHBoxLayout, QGridLayout,
    QPushButton, QLabel, QDoubleSpinBox, QTabWidget, QFileDialog, QMessageBox,
    QComboBox, QGroupBox, QCheckBox, QListWidget, QListWidgetItem, QDialog,
    QDialogButtonBox, QFormLayout, QProgressBar, QLineEdit, QSizePolicy, QInputDialog,
    QMenu, QShortcut, QAbstractItemView, QAbstractSpinBox)
from PyQt5.QtCore import Qt, QObject, QThread, pyqtSignal, QTimer, QSettings
from PyQt5.QtGui import QCursor, QKeySequence
from matplotlib.backends.backend_qt5agg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.figure import Figure

try:
    from scipy.signal import find_peaks
    from scipy.ndimage import median_filter
except Exception:
    find_peaks = None


def find_dips(f, R, thr=8.0, base_hz=2.0, min_sep_hz=0.3, rel=0.015):
    """Anti-resonances: local minima of R that stand out from the local noise.
    A dip is kept if its depth below the running median (over base_hz) exceeds
    thr x the local noise AND rel x the local level of R (1.5 % by default)."""
    o = np.argsort(f); f, R = f[o], R[o]
    good = np.isfinite(R); f, R = f[good], R[good]
    if len(f) < 15:
        return np.array([])
    step = np.median(np.diff(f))
    w = max(11, int(round(base_hz / step)) | 1)
    base = median_filter(R, size=w, mode="nearest")
    res = R - base
    jump = np.abs(np.diff(res, prepend=res[0]))
    noise = 1.4826 * median_filter(jump, size=w, mode="nearest") / np.sqrt(2)
    noise = np.maximum(noise, 1e-9)
    pk, pr = find_peaks(-res, prominence=0, width=1.5, distance=max(1, int(round(min_sep_hz / step))))
    keep = (pr["prominences"] > thr * noise[pk]) & (pr["prominences"] > rel * np.abs(base[pk]))
    return f[pk[keep]]


SIM = "--sim" in sys.argv
import matplotlib.patches as mp


def draw_wiring(ax, r_shunt=1.0, probe1=10, probe2=10, invert=False):
    """Wiring diagram of the set-up, drawn without crossing lines.
    Power loop: amplifier OUT+ -> A -[driver]- B -> N -[R_sh]- G -> OUT-.
    Probe 2 sits above the driver (A, B), probe 1 right of the shunt (N, G)."""
    ax.clear()
    ax.set_xlim(0, 128); ax.set_ylim(-1, 82); ax.set_aspect("equal"); ax.axis("off")
    INK, MUTED = "#222222", "#666666"
    RED, BLUE, ORANGE, GREEN = "#d62728", "#1565c0", "#e08a00", "#2e7d32"

    def box(x, y, w, h, fc, ec, title, sub=None):
        ax.add_patch(mp.FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.3,rounding_size=1.5",
                                       fc=fc, ec=ec, lw=1.5, zorder=3))
        ty = y + h / 2 + (1.6 if sub else 0)
        ax.text(x + w / 2, ty, title, ha="center", va="center", fontsize=9, weight="bold",
                color=INK, zorder=5)
        if sub:
            ax.text(x + w / 2, ty - 3.4, sub, ha="center", va="center", fontsize=7.5,
                    color=MUTED, zorder=5)

    def wire(xs, ys, c=INK, lw=2.2):
        ax.plot(xs, ys, color=c, lw=lw, solid_capstyle="round", solid_joinstyle="round", zorder=2)

    def term(x, y, c, label=None, dx=0.0, dy=0.0, ha="center", va="center"):
        ax.add_patch(mp.Circle((x, y), 1.1, fc=c, ec=INK, lw=1, zorder=6))
        if label:
            ax.text(x + dx, y + dy, label, ha=ha, va=va, fontsize=8, weight="bold", zorder=6)

    def node(x, y, label, dx, dy, ha="left"):
        ax.add_patch(mp.Circle((x, y), 0.9, fc=INK, ec=INK, zorder=6))
        ax.text(x + dx, y + dy, label, ha=ha, va="center", fontsize=9, weight="bold", zorder=6)

    def lead(x, y, text, color, ha="left"):
        ax.text(x, y, text, ha=ha, va="center", fontsize=8, weight="bold", color=color, zorder=6)

    # ---------------- oscilloscope (top) -------------------------------------
    box(30, 66, 60, 14, "#eef3fb", "#2b5797", "Oscilloscope DSO-X 2000")
    term(30, 72, "#dddddd", "Gen Out", dx=2.2, ha="left")
    term(60, 66, "#c9f0d0", "CH2", dy=2.6)
    term(90, 72, "#ffe2a8", "CH1", dx=-2.2, ha="right")

    # ---------------- amplifier (left) ---------------------------------------
    box(2, 18, 22, 26, "#f4f4f4", "#555555", "Power\namplifier")
    term(8, 44, "#dddddd", "IN", dx=1.8, dy=2.2, ha="left")
    term(24, 34, RED, "OUT+", dx=1.6, dy=-2.4, ha="left")
    term(12, 18, INK, "OUT−", dx=1.8, dy=-3.2, ha="left")
    wire([28.9, 8, 8], [72, 72, 45.1], BLUE, 2.6)                    # Gen Out -> IN
    ax.text(9.5, 56, "coax", rotation=90, fontsize=7, color=BLUE, va="center")

    # ---------------- driver with plate (centre) -----------------------------
    box(50, 28, 20, 10, "#fff5e6", ORANGE, "Wave driver")
    ax.plot([60, 60], [38.3, 43], color=MUTED, lw=3, zorder=2)
    ax.add_patch(mp.Rectangle((53, 43), 14, 1.4, fc="#bbbbbb", ec=MUTED, zorder=3))
    ax.text(60, 46.2, "plate / ring", ha="center", fontsize=7, color=MUTED)
    term(46, 34, RED, "A", dy=-3)
    term(76, 34, INK, "B", dy=-3)
    wire([47.1, 50], [34, 34]); wire([70, 74.9], [34, 34])

    # ---------------- power loop ---------------------------------------------
    wire([25.1, 44.9], [34, 34], RED)                                  # OUT+ -> A
    ax.annotate("", xy=(42, 36.2), xytext=(32, 36.2),
                arrowprops=dict(arrowstyle="-|>", color=RED, lw=1.4))
    ax.text(37, 38.6, "I > 0", color=RED, fontsize=8, ha="center", style="italic")
    wire([77.1, 96, 96], [34, 34, 27])                                 # B -> N
    node(96, 27, "N", -1.8, 0, ha="right")
    wire([96, 96], [27, 24])
    ax.add_patch(mp.Rectangle((93.8, 14), 4.4, 10, fc="white", ec=INK, lw=2, zorder=3))
    ax.text(91.5, 20.5, "R$_{sh}$", fontsize=10, weight="bold", ha="right", va="center")
    ax.text(91.5, 16.8, f"{r_shunt:g} Ω", fontsize=8, color=MUTED, ha="right", va="center")
    wire([96, 96], [14, 8])
    node(96, 8, "G", -1.8, 2.0, ha="right")
    wire([96, 12, 12], [8, 8, 16.9])                                   # G -> OUT-

    # ---------------- probe 2 across the driver (above it) -------------------
    box(50, 50, 20, 9, "#e8f5e9", GREEN, "diff. probe 2", f"×{probe2:g}")
    wire([50, 46, 46], [54.5, 54.5, 35.1], GREEN, 1.6)                 # + -> A
    lead(44.5, 48, "+", GREEN, ha="right")
    wire([70, 76, 76], [54.5, 54.5, 35.1], GREEN, 1.6)                 # - -> B
    lead(77.5, 48, "−", GREEN)
    wire([60, 60], [59.3, 64.9], GREEN, 2)                             # -> CH2

    # ---------------- probe 1 across the shunt (right of it) -----------------
    box(104, 13, 16, 9, "#fff8e1", ORANGE, "diff. probe 1", f"×{probe1:g}")
    wire([112, 112, 96.9], [22.3, 27, 27], ORANGE, 1.6)                # + -> N
    lead(113.5, 25, "+", "#a06000")
    wire([112, 112, 96.9], [12.7, 8, 8], ORANGE, 1.6)                  # - -> G
    lead(113.5, 10, "−", "#a06000")
    wire([120.3, 124, 124, 91.1], [17.5, 17.5, 72, 72], ORANGE, 2)     # -> CH1

    # ---------------- formulas ------------------------------------------------
    cur = "I = −CH1 / R$_{sh}$  (invert current sign: ON)" if invert else "I = CH1 / R$_{sh}$"
    ax.text(64, 1.5, f"{cur}        U = CH2        Z = U / I", ha="center", fontsize=8.5, color=INK)


COLORS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]


def dspin(lo, hi, val, dec=2, step=None, suffix=""):
    s = QDoubleSpinBox()
    s.setRange(lo, hi)
    s.setDecimals(dec)
    s.setValue(val)
    if step:
        s.setSingleStep(step)
    if suffix:
        s.setSuffix(suffix)
    s.setMinimumHeight(26)
    s.setButtonSymbols(QAbstractSpinBox.NoButtons)     # plain input field, no arrows
    return s


class ConnectDialog(QDialog):
    def __init__(self):
        super().__init__()
        self.setWindowTitle(f"Connect oscilloscope — chladni.py v{__version__}")
        lay = QFormLayout(self)
        self.combo = QComboBox()
        self.combo.setMinimumWidth(380)
        self.combo.addItem("Auto-detect Keysight DSO-X", None)
        try:
            import pyvisa
            for r in pyvisa.ResourceManager().list_resources():
                self.combo.addItem(r, r)
        except Exception as e:
            self.combo.addItem(f"(VISA not available: {e})", None)
        self.combo.addItem("SIMULATOR (no hardware)", "SIM")
        if SIM:
            self.combo.setCurrentIndex(self.combo.count() - 1)
        lay.addRow("VISA resource:", self.combo)
        self.status = QLabel("")
        lay.addRow(self.status)
        bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        bb.button(QDialogButtonBox.Ok).setText("Connect")
        bb.accepted.connect(self.try_connect)
        bb.rejected.connect(self.reject)
        lay.addRow(bb)
        self.scope = None

    def try_connect(self):
        res = self.combo.currentData()
        self.status.setText("Connecting...")
        QApplication.processEvents()
        try:
            self.scope = SimulatedScope() if res == "SIM" else DSOX2000(res)
            self.accept()
        except Exception as e:
            self.status.setText("<font color=red>Connection failed</font>")
            QMessageBox.critical(self, "Connection error", str(e))


class SweepWorker(QObject):
    configured = pyqtSignal()
    point = pyqtSignal(dict)
    message = pyqtSignal(str)
    finished = pyqtSignal(bool)

    def __init__(self, scope, freqs, cfg, setup_needed):
        super().__init__()
        self.scope, self.freqs, self.cfg, self.setup_needed = scope, freqs, cfg, setup_needed
        self._run = True

    def stop(self):
        self._run = False

    def run(self):
        ok = True
        try:
            if self.setup_needed:
                self.message.emit("Configuring oscilloscope...")
                self.scope.setup(self.cfg)
                self.configured.emit()
            self.scope.set_averaging(self.cfg.averages)
            self.scope.set_amplitude(self.cfg.wgen_vpp)
            self.scope.set_frequency(self.freqs[0], self.cfg.n_periods)
            self.scope.wgen_on(True)
            time.sleep(max(1.0, self.cfg.settle_s))
            state = {"vpp": self.cfg.wgen_vpp}
            for k, f in enumerate(self.freqs):
                if not self._run:
                    ok = False
                    break
                r = measure_point_robust(self.scope, f, self.cfg, state, log=self.message.emit)
                r["index"] = k
                self.point.emit(r)
        except Exception as e:
            self.message.emit(f"ERROR: {e}")
            ok = False
        finally:
            try:
                self.scope.wgen_on(False)
                self.scope.run()
            except Exception:
                pass
        self.finished.emit(ok)


class MainWindow(QMainWindow):
    PERSIST = ("r_shunt", "probe1", "probe2", "invert_i", "i_max", "wgen_max", "averages",
               "wgen_vpp", "f_start", "f_stop", "f_step", "settle", "n_periods")

    def __init__(self, scope):
        super().__init__()
        self.scope = scope
        self.scope_configured = False
        self.setWindowTitle(f"Chladni / mechanical resonance — frequency sweep   v{__version__}")
        self.resize(1400, 820)
        self.runs = OrderedDict()
        self.run_meta = {}
        self.peaks = OrderedDict()          # run -> sorted list of peak frequencies
        self.run_counter = 0
        self._user_view = False             # True after the user zoomed / panned
        self._drag = None
        self.current_run = None
        self.thread = self.worker = None
        self._redraw_timer = QTimer(singleShot=True, interval=150, timeout=self.redraw)
        self.tabs = QTabWidget()
        self.setCentralWidget(self.tabs)
        self.tabs.addTab(self._build_sweep_tab(), "Sweep")
        self.tabs.addTab(self._build_settings_tab(), "Settings")
        self._defaults = {n: self._get(getattr(self, n)) for n in self.PERSIST}
        self._load_settings()
        self._name_in_use = None
        for wd in (self.wgen_vpp, self.f_start, self.f_stop, self.f_step, self.settle, self.n_periods):
            wd.valueChanged.connect(self._params_changed)
        self.update_npts()
        self.statusBar().showMessage(f"Connected: {scope.idn}")

    # ------------------------------------------------------------ settings tab
    def _build_settings_tab(self):
        w = QWidget()
        lay = QVBoxLayout(w)

        g = QGroupBox("Circuit: two differential probes")
        f = QFormLayout(g)
        note = QLabel("CH1 ← diff. probe 1:  + to N, − to G (across R<sub>sh</sub>, low side)<br>"
                      "CH2 ← diff. probe 2:  + to A, − to B (across the driver)<br>"
                      "Enter the ratios <u>exactly as switched on the probes</u>.")
        f.addRow(note)
        self.r_shunt = dspin(0.001, 100, 1.0, 4, 0.1, " Ω")
        self.probe1 = dspin(0.1, 1000, 10, 1, 1, "")
        self.probe2 = dspin(0.1, 1000, 10, 1, 1, "")
        self.probe1.setPrefix("×"); self.probe2.setPrefix("×")
        self.invert_i = QCheckBox("invert current sign")
        inv_help = QLabel(
            "<small>The driver is a passive load, so R = Re Z ≥ 0 and the phase must stay within "
            "±90°. If the phase comes out near ±180° (R &lt; 0), one probe is connected the other "
            "way round (+ and − swapped). Tick this box to flip the sign of the current in the "
            "program instead of re-wiring; |Z| is not affected.</small>")
        inv_help.setWordWrap(True)
        f.addRow("Shunt R:", self.r_shunt)
        f.addRow("CH1: diff. probe 1 (shunt):", self.probe1)
        f.addRow("CH2: diff. probe 2 (driver):", self.probe2)
        f.addRow(self.invert_i)
        f.addRow(inv_help)
        self.probe_status = QLabel("<small>scope probe setting: not configured yet</small>")
        f.addRow(self.probe_status)
        for wd in (self.r_shunt, self.probe1, self.probe2):
            wd.valueChanged.connect(self._circuit_changed)
        lay.addWidget(g)

        g = QGroupBox("Generator")
        f = QFormLayout(g)
        self.wgen_vpp = dspin(0.02, 5, 0.5, 3, 0.05, " Vpp")
        f.addRow("Generator amplitude:", self.wgen_vpp)
        lay.addWidget(g)

        g = QGroupBox("Safety")
        f = QFormLayout(g)
        self.i_max = dspin(0.01, 2, 0.7, 2, 0.05, " A rms")
        self.wgen_max = dspin(0.02, 5, 2.0, 3, 0.1, " Vpp")
        f.addRow("Current limit (driver fuse 1 A):", self.i_max)
        f.addRow("Max generator amplitude:", self.wgen_max)
        lay.addWidget(g)

        g = QGroupBox("Acquisition")
        f = QFormLayout(g)
        self.averages = QComboBox()
        self.averages.addItems(["1", "2", "4", "8", "16", "32"])
        self.averages.setToolTip("Scope averaging per point: less noise, slower sweep")
        f.addRow("Scope averages:", self.averages)
        self.averages.currentIndexChanged.connect(self.update_npts)
        lay.addWidget(g)

        g = QGroupBox("Instrument")
        f = QFormLayout(g)
        f.addRow("Oscilloscope:", QLabel(self.scope.idn))
        f.addRow("VISA resource:", QLabel(str(getattr(self.scope, "resource", "?"))))
        lay.addWidget(g)

        b = QPushButton("Restore default settings")
        b.clicked.connect(self.restore_defaults)
        lay.addWidget(b)
        lay.addStretch()
        outer = QWidget()
        h = QHBoxLayout(outer)
        h.addWidget(w)
        w.setMaximumWidth(520)
        g = QGroupBox("Wiring")
        v = QVBoxLayout(g)
        self.wiring_fig = Figure(figsize=(8, 5.4))
        self.wiring_fig.subplots_adjust(0, 0, 1, 1)
        self.wiring_ax = self.wiring_fig.add_subplot(111)
        self.wiring_canvas = FigureCanvas(self.wiring_fig)
        self.wiring_canvas.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)
        v.addWidget(self.wiring_canvas)
        h.addWidget(g, 1)
        for wd in (self.r_shunt, self.probe1, self.probe2):
            wd.valueChanged.connect(self.update_wiring)
        self.invert_i.toggled.connect(self.update_wiring)
        self.update_wiring()
        return outer

    def update_wiring(self, *_):
        draw_wiring(self.wiring_ax, self.r_shunt.value(), self.probe1.value(),
                    self.probe2.value(), self.invert_i.isChecked())
        self.wiring_canvas.draw_idle()

    def _circuit_changed(self, *_):
        self.scope_configured = False
        self.probe_status.setText("<small><font color=#b06000>changed — will be sent to the "
                                  "scope at the next start</font></small>")

    def show_probe_readback(self):
        try:
            rb = self.scope.probe_readback()
        except Exception as e:
            self.probe_status.setText(f"<small><font color=red>read-back failed: {e}</font></small>")
            return
        want = (self.probe1.value(), self.probe2.value())
        ok = all(abs(a - b) < 1e-6 * max(1, b) for a, b in zip(rb, want))
        self.probe_status.setText(
            f"<small><font color={'green' if ok else 'red'}>scope: CH1 ×{rb[0]:g}, CH2 ×{rb[1]:g}"
            f"{'' if ok else '  — MISMATCH!'}</font></small>")

    # ---------------------------------------------------------------- sweep tab
    def _build_sweep_tab(self):
        w = QWidget()
        lay = QHBoxLayout(w)

        # left: sweep parameters and control
        left = QVBoxLayout()
        g = QGroupBox("Sweep")
        # large, easy-to-read input fields
        g.setStyleSheet("QDoubleSpinBox, QLineEdit {font-size: 15pt; min-height: 38px; padding: 0 4px;}"
                        "QLabel {font-size: 12pt;}"
                        "QGroupBox {font-size: 12pt; font-weight: bold;}")
        f = QFormLayout(g)
        f.setVerticalSpacing(10)
        self.f_start = dspin(1, 20000, 20, 2, 10, " Hz")
        self.f_stop = dspin(1, 20000, 300, 2, 10, " Hz")
        self.f_step = dspin(0.01, 1000, 0.5, 2, 0.1, " Hz")
        self.settle = dspin(0, 10, 0.4, 2, 0.1, " s")
        self.n_periods = dspin(2, 200, 10, 0, 1, "")
        self.run_name = QLineEdit("#1")
        self.npts_label = QLabel()
        f.addRow("Start frequency:", self.f_start)
        f.addRow("Stop frequency:", self.f_stop)
        f.addRow("Step:", self.f_step)
        f.addRow("Settle time:", self.settle)
        f.addRow("Periods in window:", self.n_periods)
        f.addRow(self.npts_label)
        f.addRow("Run name:", self.run_name)
        for wd in (self.f_start, self.f_stop, self.f_step, self.settle, self.n_periods):
            wd.valueChanged.connect(self.update_npts)
        left.addWidget(g)

        self.btn_start = QPushButton("▶  START")
        self.btn_start.setStyleSheet("QPushButton{background:#4CAF50;color:white;font-weight:bold;padding:8px}")
        self.btn_stop = QPushButton("■  STOP")
        self.btn_stop.setEnabled(False)
        self.btn_stop.setStyleSheet("QPushButton:enabled{background:#f44336;color:white;font-weight:bold;padding:8px}")
        self.btn_start.clicked.connect(self.start_sweep)
        self.btn_stop.clicked.connect(self.stop_sweep)
        h = QHBoxLayout()
        h.addWidget(self.btn_start); h.addWidget(self.btn_stop)
        left.addLayout(h)
        self.progress = QProgressBar()
        left.addWidget(self.progress)
        self.live_label = QLabel("—")
        self.live_label.setStyleSheet("QLabel{font-family:Consolas,monospace;font-size:12pt;background:#f4f4f4;padding:6px}")
        left.addWidget(self.live_label)
        left.addStretch()
        lw = QWidget(); lw.setLayout(left); lw.setFixedWidth(380)
        lay.addWidget(lw)

        # centre: |Z| and phase
        mid = QVBoxLayout()
        self.fig = Figure(figsize=(9, 7), tight_layout=True)
        self.ax1 = self.fig.add_subplot(211)
        self.ax2 = self.fig.add_subplot(212, sharex=self.ax1)
        self.canvas = FigureCanvas(self.fig)
        self.canvas.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)
        bar = QHBoxLayout()
        b = QPushButton("Reset zoom")
        b.clicked.connect(self.reset_zoom)
        bar.addWidget(b)
        bar.addWidget(QLabel("<small>wheel: zoom frequency (Shift+wheel: vertical) · drag: move · "
                             "double-click: add dip · right-click: delete dip</small>"))
        bar.addStretch()
        mid.addLayout(bar)
        mid.addWidget(self.canvas, 1)
        self.canvas.mpl_connect("scroll_event", self.on_scroll)
        self.canvas.mpl_connect("button_press_event", self.on_press)
        self.canvas.mpl_connect("motion_notify_event", self.on_motion)
        self.canvas.mpl_connect("button_release_event", self.on_release)
        lay.addLayout(mid, 1)

        # right: results
        right = QVBoxLayout()
        g = QGroupBox("Runs")
        v = QVBoxLayout(g)
        self.run_list = QListWidget()
        self.run_list.itemChanged.connect(self._runs_changed)
        v.addWidget(self.run_list)
        for text, slot in (("Rename...", self.rename_selected), ("Delete selected", self.delete_run),
                           ("Save CSV...", self.save_csv),
                           ("Load CSV...", self.load_csv)):
            b = QPushButton(text); b.clicked.connect(slot); v.addWidget(b)
        right.addWidget(g)

        g = QGroupBox("Dips (minima of R)")
        v = QVBoxLayout(g)
        h = QHBoxLayout()
        bf = QPushButton("Auto-find")
        bf.setToolTip("add local minima of R = Re Z (anti-resonances) for the visible runs (also done after each sweep)")
        bf.clicked.connect(self.auto_find_visible)
        bf.setEnabled(find_peaks is not None)
        self.peak_prom = dspin(2, 100, 8, 0, 1, "")
        self.peak_prom.setToolTip("threshold: a dip must be deeper than this many times the local noise "
                                  "(and deeper than 1.5 % of R). Larger = fewer, only clear dips.")
        h.addWidget(bf); h.addWidget(QLabel("threshold ×noise:")); h.addWidget(self.peak_prom)
        v.addLayout(h)
        self.peak_list = QListWidget()
        self.peak_list.setSelectionMode(QAbstractItemView.ExtendedSelection)
        self.peak_list.setContextMenuPolicy(Qt.CustomContextMenu)
        self.peak_list.customContextMenuRequested.connect(self.peak_list_menu)
        QShortcut(QKeySequence.Delete, self.peak_list, activated=self.delete_selected_peaks)
        v.addWidget(self.peak_list)
        h = QHBoxLayout()
        b = QPushButton("Clear"); b.clicked.connect(self.clear_peaks_visible); h.addWidget(b)
        b = QPushButton("Save list..."); b.clicked.connect(self.save_peaks); h.addWidget(b)
        v.addLayout(h)
        right.addWidget(g)
        rw = QWidget(); rw.setLayout(right); rw.setFixedWidth(260)
        lay.addWidget(rw)
        return w

    # ----------------------------------------------------------- persistence
    def _get(self, wd):
        if isinstance(wd, QCheckBox):
            return wd.isChecked()
        if isinstance(wd, QComboBox):
            return wd.currentText()
        return wd.value()

    def _set(self, wd, v):
        try:
            if isinstance(wd, QCheckBox):
                wd.setChecked(v in (True, "true", "True", 1, "1"))
            elif isinstance(wd, QComboBox):
                i = wd.findText(str(v))
                if i >= 0:
                    wd.setCurrentIndex(i)
            else:
                wd.setValue(float(v))
        except Exception:
            pass

    def _load_settings(self):
        st = QSettings("TechnionPhysicsLab", "Chladni")
        for n in self.PERSIST:
            v = st.value(n)
            if v is not None:
                self._set(getattr(self, n), v)

    def _save_settings(self):
        st = QSettings("TechnionPhysicsLab", "Chladni")
        for n in self.PERSIST:
            st.setValue(n, self._get(getattr(self, n)))

    def restore_defaults(self):
        for n, v in self._defaults.items():
            self._set(getattr(self, n), v)

    # ------------------------------------------------------------------ sweep
    def config(self):
        return MeasConfig(
            r_shunt=self.r_shunt.value(), probe1=self.probe1.value(), probe2=self.probe2.value(),
            invert_current=self.invert_i.isChecked(),
            wgen_vpp=min(self.wgen_vpp.value(), self.wgen_max.value()),
            wgen_max_vpp=self.wgen_max.value(), i_max_rms=self.i_max.value(),
            n_periods=self.n_periods.value(), averages=int(self.averages.currentText()),
            settle_s=self.settle.value())

    def freq_list(self):
        a, b, s = self.f_start.value(), self.f_stop.value(), self.f_step.value()
        return frequency_list(a, b, s) if b > a else []

    def update_npts(self, *_):
        fl = self.freq_list()
        if not fl:
            self.npts_label.setText("<font color=red>stop must be above start</font>")
            return
        av = int(self.averages.currentText())
        t = sum(self.settle.value() + 0.35 + av * self.n_periods.value() / f for f in fl)
        self.npts_label.setText(f"<b>{len(fl)}</b> points, ≈ {t / 60:.1f} min")

    def _next_default_name(self):
        import re
        used = [int(m.group(1)) for n in self.runs for m in [re.match(r"#(\d+)", n)] if m]
        n = max(used + [0]) + 1
        while f"#{n}" in self.runs:
            n += 1
        return f"#{n}"

    def _params_changed(self, *_):
        """The run name is kept until a measurement parameter changes; then the next number."""
        if self._name_in_use is not None and self.run_name.text() == self._name_in_use:
            self.run_name.setText(self._next_default_name())
        self._name_in_use = None

    def start_sweep(self):
        freqs = self.freq_list()
        if not freqs:
            QMessageBox.warning(self, "Sweep", "Stop frequency must be above start frequency.")
            return
        cfg = self.config()
        base = self.run_name.text().strip() or self._next_default_name()
        name, k = base, 2
        while name in self.runs:
            name = f"{base} ({k})"; k += 1
        self.run_counter += 1
        self.current_run = name
        self.runs[name] = []
        self.run_meta[name] = dict(asdict(cfg), program_version=__version__, started=datetime.now().isoformat(timespec="seconds"),
                                   f_start=freqs[0], f_stop=freqs[-1], f_step=self.f_step.value(),
                                   scope=self.scope.idn)
        self._add_run_item(name)
        if not self.run_name.text().strip():
            self.run_name.setText(base)
        self._name_in_use = self.run_name.text()      # kept until a parameter changes
        self.progress.setRange(0, len(freqs)); self.progress.setValue(0)

        self.thread = QThread()
        self.worker = SweepWorker(self.scope, freqs, cfg, not self.scope_configured)
        self.worker.moveToThread(self.thread)
        self.thread.started.connect(self.worker.run)
        self.worker.configured.connect(self.show_probe_readback)
        self.worker.point.connect(self.on_point)
        self.worker.message.connect(self.on_message)
        self.worker.finished.connect(self.thread.quit, Qt.DirectConnection)
        self.worker.finished.connect(self.on_done)
        self.scope_configured = True
        self.set_running(True)
        self.thread.start()

    def stop_sweep(self):
        if self.worker:
            self.worker.stop()
            self.btn_stop.setEnabled(False)

    def set_running(self, running):
        self.btn_start.setEnabled(not running)
        self.btn_stop.setEnabled(running)
        self.tabs.setTabEnabled(1, not running)

    def on_point(self, r):
        self.runs[self.current_run].append(r)
        self.progress.setValue(r["index"] + 1)
        self.live_label.setText(
            f"f     = {r['f']:9.2f} Hz\n"
            f"R     = {r['R']:9.3f} Ω\n"
            f"X     = {r['X']:+9.3f} Ω\n"
            f"phase = {r['phase']:+9.2f}°\n"
            f"Vpp   = {r['Vpp']:9.4f} V\n"
            f"Ipp   = {1e3 * r['Ipp']:9.3f} mA"
            + (f"\nflags: {r['flags']}" if r["flags"] else ""))
        self.schedule_redraw()

    def on_message(self, m):
        print(m)
        self.statusBar().showMessage(m, 10000)
        if m.startswith("ERROR"):
            self.scope_configured = False
            QMessageBox.critical(self, "Error", m)

    def on_done(self, ok):
        if self.thread is None:
            return
        self.thread.quit(); self.thread.wait()
        self.thread = self.worker = None
        self.set_running(False)
        self.statusBar().showMessage(
            f"Run '{self.current_run}' {'completed' if ok else 'stopped'} — generator OFF", 15000)
        if find_peaks is not None:
            self.auto_find(self.current_run)
        self._autosave(self.current_run)
        self._check_phase(self.current_run)
        self.redraw()

    def _check_phase(self, name):
        """Passive load: |phase| <= 90 deg. Most points beyond that -> probe polarity."""
        ph = np.array([r["phase"] for r in self.runs.get(name, [])], float)
        ph = ph[np.isfinite(ph)]
        if len(ph) > 5 and np.mean(np.abs(ph) > 90) > 0.5:
            QMessageBox.warning(
                self, "Check probe polarity",
                f"In run '{name}' the phase is beyond ±90° (R < 0) at most points.\n"
                "This is impossible for a passive driver: one of the probes is connected the other "
                "way round. Swap its leads, or switch 'invert current sign' in Settings "
                f"(now {'ON' if self.invert_i.isChecked() else 'OFF'}).")

    def _autosave(self, name):
        if not self.runs.get(name):
            return
        os.makedirs("data", exist_ok=True)
        safe = "".join(c if c.isalnum() or c in "-_." else "_" for c in name)
        write_csv(os.path.join("data", f"{datetime.now():%Y%m%d_%H%M%S}_{safe}.csv"),
                  {name: self.runs[name]}, self.run_meta)

    # ------------------------------------------------------------------- runs
    def _add_run_item(self, name):
        it = QListWidgetItem(name)
        it.setFlags(it.flags() | Qt.ItemIsUserCheckable | Qt.ItemIsEditable)
        it.setCheckState(Qt.Checked)
        it.setData(Qt.UserRole, name)              # current name, to detect renaming
        it.setToolTip("double-click (or F2) to rename; tick to show / hide")
        self.run_list.blockSignals(True)
        self.run_list.addItem(it)
        self.run_list.blockSignals(False)

    def _runs_changed(self, item=None):
        """Called on show/hide (check box) and on renaming in the list."""
        if item is not None:
            old, new = item.data(Qt.UserRole), item.text().strip()
            if old is not None and new != old:
                self.rename_run(item, old, new)
                return
        self.schedule_redraw()

    def rename_run(self, item, old, new):
        if not new or new in self.runs:
            QMessageBox.warning(self, "Rename", f"A run named '{new}' already exists."
                                if new else "The name cannot be empty.")
            self.run_list.blockSignals(True)
            item.setText(old)
            self.run_list.blockSignals(False)
            return
        self.runs = OrderedDict((new if k == old else k, v) for k, v in self.runs.items())
        if old in self.run_meta:
            self.run_meta[new] = self.run_meta.pop(old)
        self.peaks = OrderedDict((new if k == old else k, v) for k, v in self.peaks.items())
        if self.current_run == old:
            self.current_run = new
        self.run_list.blockSignals(True)
        item.setText(new)
        item.setData(Qt.UserRole, new)
        self.run_list.blockSignals(False)
        self.statusBar().showMessage(f"Run '{old}' renamed to '{new}'", 8000)
        self.redraw()

    def rename_selected(self):
        items = self.run_list.selectedItems() or ([self.run_list.currentItem()] if self.run_list.currentItem() else [])
        if not items:
            QMessageBox.information(self, "Rename", "Select a run in the list first.")
            return
        item = items[0]
        old = item.data(Qt.UserRole)
        new, ok = QInputDialog.getText(self, "Rename run", "New name:", QLineEdit.Normal, old)
        if ok and new.strip() and new.strip() != old:
            self.rename_run(item, old, new.strip())

    def visible_runs(self):
        out = []
        for i in range(self.run_list.count()):
            it = self.run_list.item(i)
            if it.checkState() == Qt.Checked and it.text() in self.runs:
                out.append(it.text())
        return out

    def delete_run(self):
        for it in self.run_list.selectedItems():
            if it.text() == self.current_run and self.thread is not None:
                continue
            self.runs.pop(it.text(), None)
            self.peaks.pop(it.text(), None)
            self.run_list.takeItem(self.run_list.row(it))
        self.redraw()

    def save_csv(self):
        names = self.visible_runs() or list(self.runs)
        if not names:
            QMessageBox.warning(self, "Save", "No data.")
            return
        fn, _ = QFileDialog.getSaveFileName(self, "Save runs",
                                            f"chladni_{datetime.now():%Y%m%d_%H%M}.csv", "CSV (*.csv)")
        if fn:
            write_csv(fn, OrderedDict((n, self.runs[n]) for n in names), self.run_meta)
            self.statusBar().showMessage(f"Saved {len(names)} run(s) to {fn}", 8000)

    def load_csv(self):
        fn, _ = QFileDialog.getOpenFileName(self, "Load runs", "", "CSV (*.csv)")
        if not fn:
            return
        try:
            runs, meta = read_csv(fn)
        except Exception as e:
            QMessageBox.critical(self, "Load", str(e))
            return
        for n, rows in runs.items():
            name, k = n, 2
            while name in self.runs:
                name = f"{n} (loaded {k})"; k += 1
            self.runs[name] = rows
            if n in meta:
                self.run_meta[name] = meta[n]
            self._add_run_item(name)
        self.redraw()

    # ------------------------------------------------------------------ peaks
    def _curve(self, run):
        rows = self.runs[run]
        f = np.array([r["f"] for r in rows], float)
        o = np.argsort(f)
        # plotted quantities: R = Re Z (top, absorbed power) and X = Im Z (bottom)
        return (f[o], np.array([r["R"] for r in rows], float)[o],
                np.array([r["X"] for r in rows], float)[o])

    def _value_at(self, run, f0):
        f, z, ph = self._curve(run)
        i = int(np.argmin(np.abs(f - f0)))
        return z[i], ph[i]

    def add_peak(self, run, f0):
        lst = self.peaks.setdefault(run, [])
        if not any(abs(f0 - x) < 1e-9 for x in lst):
            lst.append(float(f0)); lst.sort()

    def delete_peak(self, run, f0):
        lst = self.peaks.get(run, [])
        self.peaks[run] = [x for x in lst if abs(x - f0) > 1e-9]

    def auto_find(self, run):
        if find_peaks is None or not self.runs.get(run) or len(self.runs[run]) < 15:
            return
        f, R, _ = self._curve(run)
        for f0 in find_dips(f, R, thr=self.peak_prom.value()):
            self.add_peak(run, f0)

    def auto_find_visible(self):
        for n in self.visible_runs():
            self.auto_find(n)
        self.redraw()

    def clear_peaks_visible(self):
        for n in self.visible_runs():
            self.peaks.pop(n, None)
        self.redraw()

    def delete_selected_peaks(self):
        for it in self.peak_list.selectedItems():
            run, f0 = it.data(Qt.UserRole)
            self.delete_peak(run, f0)
        self.redraw()

    def peak_list_menu(self, pos):
        if not self.peak_list.selectedItems():
            it = self.peak_list.itemAt(pos)
            if it is None:
                return
            it.setSelected(True)
        menu = QMenu(self)
        n = len(self.peak_list.selectedItems())
        menu.addAction(f"Delete {'dip' if n == 1 else f'{n} dips'}", self.delete_selected_peaks)
        menu.exec_(self.peak_list.mapToGlobal(pos))

    def save_peaks(self):
        rows = [(n, f) for n in self.peaks for f in self.peaks[n] if n in self.runs]
        if not rows:
            return
        fn, _ = QFileDialog.getSaveFileName(self, "Save dips", "chladni_dips.csv", "CSV (*.csv)")
        if fn:
            with open(fn, "w", newline="", encoding="utf-8") as fh:
                fh.write("# dips (anti-resonances) marked in chladni.py: auto-found minima of R = Re Z and/or set by hand\n")
                fh.write("# run: name of the sweep; f_Hz: frequency; R_ohm, X_ohm, Z_ohm, phase_deg: values at that point\n")
                w = csv.writer(fh, quoting=csv.QUOTE_NONNUMERIC)
                w.writerow(["run", "f_Hz", "R_ohm", "X_ohm", "Z_ohm", "phase_deg"])
                for n, f in rows:
                    rr = min(self.runs[n], key=lambda r: abs(r["f"] - f))
                    w.writerow([n, round(f, 4)] + [float(f"{rr[k]:.6g}") for k in ("R", "X", "Z")]
                               + [round(float(rr["phase"]), 3)])

    # ---------------------------------------------------------- mouse on plot
    def _nearest_point(self, ev):
        """Nearest measured point (in screen pixels) on the axes under the cursor."""
        best = None
        ax = ev.inaxes
        for n in self.visible_runs():
            if not self.runs.get(n):
                continue
            f, z, ph = self._curve(n)
            y = z if ax is self.ax1 else ph
            pts = ax.transData.transform(np.column_stack([f, y]))
            d = np.hypot(pts[:, 0] - ev.x, pts[:, 1] - ev.y)
            i = int(np.nanargmin(d))
            if best is None or d[i] < best[0]:
                best = (d[i], n, f[i])
        return best

    def _nearest_peak(self, ev, max_px=15):
        best = None
        ax = ev.inaxes
        for n in self.visible_runs():
            for f0 in self.peaks.get(n, []):
                z, ph = self._value_at(n, f0)
                x, y = ax.transData.transform((f0, z if ax is self.ax1 else ph))
                d = math.hypot(x - ev.x, y - ev.y)
                if d <= max_px and (best is None or d < best[0]):
                    best = (d, n, f0)
        return best

    def on_press(self, ev):
        if ev.inaxes not in (self.ax1, self.ax2):
            return
        if ev.button == 1 and ev.dblclick:
            self._drag = None
            p = self._nearest_point(ev)
            if p is not None:
                self.add_peak(p[1], p[2])
                self.redraw()
            return
        if ev.button == 1:
            ax = ev.inaxes
            self._drag = (ax, ev.x, ev.y, ax.get_xlim(), ax.get_ylim())
        elif ev.button == 3:
            menu = QMenu(self)
            pk = self._nearest_peak(ev)
            if pk is not None:
                _, n, f0 = pk
                menu.addAction(f"Delete dip {f0:.2f} Hz  [{n}]",
                               lambda: (self.delete_peak(n, f0), self.redraw()))
                menu.addSeparator()
            menu.addAction("Reset zoom", self.reset_zoom)
            menu.addAction("Save image...", self.save_image)
            menu.exec_(QCursor.pos())

    def on_motion(self, ev):
        if self._drag is None or ev.x is None:
            return
        ax, x0, y0, xl, yl = self._drag
        bb = ax.bbox
        dx = (ev.x - x0) * (xl[1] - xl[0]) / bb.width
        dy = (ev.y - y0) * (yl[1] - yl[0]) / bb.height
        ax.set_xlim(xl[0] - dx, xl[1] - dx)
        ax.set_ylim(yl[0] - dy, yl[1] - dy)
        self._user_view = True
        self.canvas.draw_idle()

    def on_release(self, ev):
        self._drag = None

    def on_scroll(self, ev):
        ax = ev.inaxes
        if ax not in (self.ax1, self.ax2) or ev.xdata is None:
            return
        k = 1 / 1.25 if ev.button == "up" else 1.25
        if ev.key == "shift":
            lo, hi = ax.get_ylim(); c = ev.ydata
            ax.set_ylim(c - (c - lo) * k, c + (hi - c) * k)
        else:
            lo, hi = ax.get_xlim(); c = ev.xdata
            ax.set_xlim(c - (c - lo) * k, c + (hi - c) * k)     # x is shared by both plots
        self._user_view = True
        self.canvas.draw_idle()

    def reset_zoom(self):
        self._user_view = False
        self.redraw()

    def save_image(self):
        fn, _ = QFileDialog.getSaveFileName(self, "Save image", f"chladni_{datetime.now():%Y%m%d_%H%M}.png",
                                            "PNG (*.png);;PDF (*.pdf);;SVG (*.svg)")
        if fn:
            self.fig.savefig(fn, dpi=150)

    # ------------------------------------------------------------------- plot
    def schedule_redraw(self, *_):
        self._redraw_timer.start()

    def redraw(self):
        ax1, ax2 = self.ax1, self.ax2
        keep = self._user_view and bool(ax1.lines)          # keep the user's zoom
        lims = (ax1.get_xlim(), ax1.get_ylim(), ax2.get_ylim())
        ax1.clear(); ax2.clear()
        visible = self.visible_runs()
        listing = []
        for i, n in enumerate(self.runs):
            if n not in visible or not self.runs[n]:
                continue
            col = COLORS[i % len(COLORS)]
            f, z, ph = self._curve(n)
            ms = 2 if len(f) > 300 else 3
            ax1.plot(f, z, "-", color=col, lw=0.8, marker=".", ms=ms, label=n)
            ax2.plot(f, ph, "-", color=col, lw=0.8, marker=".", ms=ms)
            pk = self.peaks.get(n, [])
            if pk:
                idx = [int(np.argmin(np.abs(f - f0))) for f0 in pk]
                ax1.plot(f[idx], z[idx], "^", color=col, ms=9, mfc="none", mew=1.6)
                ax2.plot(f[idx], ph[idx], "o", color=col, ms=7, mfc="none", mew=1.4)
                listing += [(n, f0, z[j]) for f0, j in zip(pk, idx)]
        ax1.set_ylabel("R = Re Z, Ω")
        ax2.set_ylabel("X = Im Z, Ω")
        ax2.axhline(0, color="#999999", lw=0.8)
        ax2.set_xlabel("frequency, Hz")
        for ax in (ax1, ax2):
            ax.grid(True, alpha=0.3)
        if ax1.lines:
            ax1.legend(loc="best", fontsize=8)
        if keep:
            ax1.set_xlim(lims[0]); ax1.set_ylim(lims[1]); ax2.set_ylim(lims[2])
        self.canvas.draw_idle()
        self.peak_list.clear()
        for n, f0, zz in sorted(listing, key=lambda t: (t[1], t[0])):
            it = QListWidgetItem(f"{f0:9.2f} Hz   {zz:8.3g} Ω   [{n}]")
            it.setData(Qt.UserRole, (n, f0))
            self.peak_list.addItem(it)

    # ------------------------------------------------------------------ close
    def closeEvent(self, ev):
        self._save_settings()
        if self.worker is not None:
            self.worker.stop()
            self.thread.wait(15000)
        unsaved = any(self.runs.values())
        if unsaved and QMessageBox.question(self, "Exit", "Save all runs before exit?") == QMessageBox.Yes:
            self.save_csv()
        self.scope.close()
        ev.accept()


def main():
    app = QApplication(sys.argv)
    dlg = ConnectDialog()
    if dlg.exec_() != QDialog.Accepted or dlg.scope is None:
        sys.exit(0)
    win = MainWindow(dlg.scope)
    win.show()
    sys.exit(app.exec_())


if __name__ == "__main__":
    main()
