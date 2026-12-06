# Chladni plates and wire rings: electrical detection of mechanical resonances

A single-file Python/PyQt5 program for a teaching-lab experiment on mechanical
resonance. A Keysight DSO-X 2000 oscilloscope drives a mechanical wave driver through a
power amplifier, sweeps the frequency, and measures the voltage across the driver and the
current through it. Resonances of the plate or ring attached to the driver show up as
sharp features in the driver's electrical impedance |Z| and in the phase between voltage
and current.

The idea follows Tuan *et al.*, *J. Acoust. Soc. Am.* **137**, 2113 (2015),
[doi:10.1121/1.4916704](https://doi.org/10.1121/1.4916704).

![Example: steel wire ring, D = 21 cm, d = 1 mm](docs/example_steel_ring.png)

---

## Hardware

| Item | Notes |
|---|---|
| Keysight / Agilent **DSO-X 2002A** (any 2000 X-series with WaveGen) | USB to the PC via the **rear** USB-B port |
| Audio / power amplifier | any type, including bridge (BTL) outputs |
| Mechanical wave driver (Arbor Scientific) | 1 A fuse: the program limits the current to 0.7 A rms by default |
| 2 × **differential probes** | ×10 / ×20 / ×50; active probes need their own supply |
| Shunt resistor R<sub>sh</sub> ≈ 1 Ω, ≥ 1 W, low inductance | on the low side of the driver |
| Plates, wire rings, fine sand or salt | |

## Wiring

![Wiring diagram](docs/chladni_wiring.png)

* **Gen Out** → amplifier input (BNC coax).
* Amplifier **OUT+ → driver A**, driver **B → N → R<sub>sh</sub> → G → amplifier OUT−**.
* **Diff. probe 1** (+ to N, − to G) → **CH1**: shunt voltage, i.e. current.
* **Diff. probe 2** (+ to A, − to B) → **CH2**: voltage across the driver only.

Because both channels are measured differentially, there is no ground loop through the
oscilloscope and the amplifier output does not need to be grounded.
The editable source of the diagram is [`docs/chladni_wiring.svg`](docs/chladni_wiring.svg).

## Installation

```bash
pip install -r requirements.txt
```

A VISA library is also required. On Windows, install **Keysight IO Libraries Suite**
(free) and check that the scope appears in *Keysight Connection Expert*.

## Running

```bash
python chladni.py          # with the oscilloscope
python chladni.py --sim    # built-in simulator, no hardware needed
```

At start-up, choose the VISA resource (or *Auto-detect*). If the connection fails, the
program lists every resource it found and why each one was rejected.

## How to use it

### Settings tab (once per set-up)
* **Shunt R** and the ratios of **both differential probes**, exactly as switched on the
  probes. After the scope has been configured, the ratios actually set in the scope are
  read back and shown in green, or in red if they do not match.
* **invert current sign**: the driver is a passive load, so R = Re Z ≥ 0 and the phase
  must stay within ±90°. A phase near ±180° means that one probe is connected the other way
  round; this box flips the sign of the current in the program instead of re-wiring
  (|Z| is not affected). After each sweep the program warns if the phase is beyond ±90°
  at most points.
* The **wiring diagram** on the right shows what is connected where, with the values
  entered (R<sub>sh</sub>, probe ratios).
* **Generator amplitude** (Vpp).
* **Safety**: current limit (A rms) and maximum generator amplitude.
* **Scope averages**: less noise, slower sweep.

All settings are remembered between sessions; **Restore default settings** resets them.

### Sweep tab
1. Set the **start / stop frequency**, **step**, **settle time** (wait after each
   frequency change) and **periods in window**. The number of points and the estimated
   duration are shown below.
2. **Run name**: by default the runs are numbered `#1`, `#2`, … You can type any name.
   The name is kept until a measurement parameter (frequencies, step, settle time,
   periods, generator amplitude) is changed; then the next free number is offered.
   Repeating a run with the same name gives `name (2)`, `name (3)`, …
3. Press **START**. |Z| and the phase are plotted while the sweep runs.
4. The **Runs** list on the right shows or hides runs (tick box), renames them
   (double-click the name, F2, or **Rename…**), deletes them, and saves them as CSV (or loads
   saved files back). Every finished run is also auto-saved to `./data/`.
5. **Peaks**: after each sweep the local maxima of |Z| are marked automatically
   (*prom.* sets the sensitivity; **Auto-find** repeats it for the visible runs, **Clear**
   removes their marks). The list can be saved as CSV.

### Working with the plot
| Action | Mouse |
|---|---|
| zoom frequency (both plots) | mouse wheel |
| zoom vertically | Shift + wheel |
| move | drag with the left button |
| mark a peak | double-click on a point of either plot |
| delete a peak | right-click near its mark → *Delete peak*; or right-click / Delete key in the *Peaks* list |
| back to the full view | **Reset zoom** button (or right-click → *Reset zoom*); otherwise the zoom is kept, also when a new sweep starts |
| save the figure | right-click → *Save image…* (PNG, PDF, SVG) |

## What is measured

Both channels are digitised simultaneously (`:DIGitize CHAN1,CHAN2`). Then a sine at the
known generator frequency, *y = a·cos ωt + b·sin ωt + c*, is least-squares fitted to each
record, which works like a digital lock-in amplifier. Any DC offset of the probes drops out.

### CSV file format
The file starts with comment lines (`#`) that describe every column and the settings of
each run (JSON), followed by the data:

| Column | Meaning |
|---|---|
| `run` | name of the sweep |
| `f_Hz` | generator frequency, Hz |
| `Vpp_driver_V` | peak-to-peak voltage across the driver, V |
| `Ipp_shunt_A` | peak-to-peak current through the driver, A |
| `phase_deg` | phase of the voltage relative to the current, deg (> 0: voltage leads) |
| `Z_ohm`, `R_ohm`, `X_ohm` | \|Z\| = V/I, Re Z, Im Z, Ω (derived from the columns above) |
| `flags` | `range` = auto-ranging did not settle, `I-limit` = amplitude reduced by the current limit, `retryN` = point repeated after N USB reconnects; empty = OK |

Text fields are quoted, so the file can be read with
`pandas.read_csv(fn, comment="#")` even when run names start with `#`.

### A note on physics
The driver is a moving coil. Near a mechanical resonance the motion of the coil adds a
*motional impedance*, so **|Z| rises and the phase swings** through a characteristic
peak–dip shape. Even without a load, |Z| changes smoothly with frequency because of the
suspension resonance of the driver itself and the coil inductance; a run without the
plate or ring is a useful reference.

## Checking the set-up

Replace the driver with an ordinary power resistor (4–8 Ω) and run a short sweep. You
should get **φ ≈ 0°** and **|Z| = R** over the whole band. This checks the probe ratios,
the shunt value and the polarity.

## Troubleshooting

| Symptom | Cause / fix |
|---|---|
| Resource list is empty | Cable in the front USB-A port (that one is for flash drives): use the rear USB-B port. Or Keysight IO Libraries is missing. Check `python -c "import pyvisa; rm=pyvisa.ResourceManager(); print(rm.visalib, rm.list_resources())"` |
| `VI_ERROR_RSRC_BUSY` / timeout | Another program (BenchVue, Connection Expert, another script) is holding the scope |
| `VI_ERROR_SYSTEM_ERROR` during a sweep | USB glitch. The program reconnects and repeats the point automatically (flag `retryN`). If it happens often: disable *USB selective suspend* in Windows power options, connect without a hub, keep the USB cable away from the amplifier leads |
| φ ≈ ±180° | Probe 1 reversed: swap its leads or tick *invert current sign* |
| \|Z\| wrong by a factor of 10 | Probe ratio in Settings differs from the switch on the probe |
| Many `I-limit` flags | Reduce the generator amplitude |

## Scripting without the GUI

```python
import chladni as c
cfg = c.MeasConfig(r_shunt=1.0, probe1=10, probe2=10, settle_s=0.5)
scope = c.DSOX2000()            # or c.SimulatedScope()
scope.setup(cfg); scope.wgen_on()
state = {}
rows = [c.measure_point_robust(scope, f, cfg, state) for f in c.frequency_list(20, 300, 0.5)]
scope.close()
c.write_csv("ring.csv", {"ring": rows}, {"ring": vars(cfg)})
```

## Repository layout

```
chladni.py                  the program (GUI + instrument control + analysis)
requirements.txt
docs/chladni_wiring.svg     wiring diagram (editable) and .png
docs/example_steel_ring.png example measurement
data/                       auto-saved runs (git-ignored)
```

## Reference

P. H. Tuan, C. P. Wen, P. Y. Chiang, Y. T. Yu, H. C. Liang, K. F. Huang, Y. F. Chen,
"Exploring the resonant vibration of thin plates: Reconstruction of Chladni patterns and
determination of resonant wave numbers", *J. Acoust. Soc. Am.* **137**(4), 2113–2123 (2015).
