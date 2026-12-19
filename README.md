# Observer-based control for wireless EV charging

**MATLAB · Simulink · State-space control · Power electronics**

How much can coil coupling weaken before a wireless charger exceeds its electrical limits? I designed an observer-based voltage controller for a series-series resonant link and tested it against a five-state switching circuit.

At nominal coupling, feedback reduced the integrated absolute voltage error by **87.5%** compared with fixed drive. At weaker coupling, the controller still tracked the requested voltage, but the extra current pushed the circuit beyond its design limits.

![The output follows a 100 to 105 to 95 V command. Peak primary current crosses 8 A at coupling coefficients 0.12 and 0.08.](results/response.png)

## What the simulations showed

- **Reference tracking.** At k = 0.20, the output settled in 3.16 ms after the 100 → 105 V step and 3.10 ms after the 105 → 95 V step. The settling band was ±2% of each step size. Integrated absolute error fell from 0.17274 to 0.02163 V·s over 40 ms.
- **Disturbance rejection.** With a 100 V target, the output returned to within 1% in 3.92 ms after the load changed from 100 to 80 Ω and in 3.24 ms after the DC bus fell from 200 to 180 V.
- **Coupling sensitivity.** The same feedback design met both tracking and electrical criteria at two of the four tested coupling values. Voltage error alone would have missed the failures.

| Coupling k | Peak primary current | Peak secondary capacitor voltage | Study limits |
|---:|---:|---:|:---|
| 0.20 | 4.24 A | 1,061 V | Pass |
| 0.16 | 6.02 A | 1,454 V | Pass |
| 0.12 | 9.30 A | 2,148 V | Exceeded |
| 0.08 | 15.36 A | 3,184 V | Exceeded |

The study caps primary current at 8 A and capacitor voltage at 2,000 V. Each case starts from the warmed nominal state and holds coupling fixed after a step. The four points do not establish a continuous operating range. Component ratings, moving coils and hardware performance remain unverified.

## Control design

1. Derive a [three-state envelope model](wpt_model.m) for the two resonant current components and output voltage.
2. Check controllability and observability, then [place feedback and observer poles](wpt_design.m). Integral action corrects sustained voltage error. The controller adjusts the inverter phase shift.
3. Test the design with a [switching plant](wpt_simulate.m) that resolves switching events and dead time. Compare fixed drive, three gain choices, sensor noise, disturbances and reduced coupling.
4. [Evaluate](wpt_analyze.m) tracking, electrical stress and sampled-loop stability.

## Run in MATLAB

Open the repository folder in MATLAB R2020b or later. The MATLAB simulation uses base MATLAB. Run each command separately as needed.

```matlab
main('build')       % Model and gain checks plus one switching period
out = main('all')   % Run all 15 cases, including the nominal case
disp(out.directory)
```

The [entry point](main.m) writes to a new timestamped folder. It recomputes every case and reads only the supplied noise sequence as input data. Some scenarios deliberately test conditions outside the limits, so a completed batch can report failed criteria.

### Optional Simulink models

With Simulink installed, the [builder](build_wpt_simulink.m) generates the diagrams locally from source. No prebuilt model is needed.

```matlab
build_wpt_simulink('run')               % Nominal tracking
build_wpt_simulink('run','load_bus')    % Load and DC bus steps
```

## Evidence and attribution

The [15-case results](results/metrics.csv) combine a nominal Simulink run in R2025b with MATLAB R2024a simulations for the other cases. See the [case record](results/case_backends.csv), [nominal trace](results/tracking.csv) and [separate Simulink disturbance check](results/load_bus_simulink.csv). The chart uses the saved nominal trace and feedback peak currents. The public MATLAB entry point runs the nominal case afresh, so small numerical differences are possible.

The [external circuit reference](https://github.com/Kpsamal7/wireless-ev-charging-simulink/tree/5101cc250d9831a06707cb814dde33e6f1c7b3b8) informed the topology and starting parameters. The controller and simulation code use a revised circuit with coupling-based mutual inductance, retuned compensation and a phase-shift drive. The fixed-drive comparison uses this same revised circuit. See [parameter sources and assumptions](docs/parameter_provenance.csv). No external model files or course slides are included.
