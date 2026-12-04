# Laminar to turbulent: measuring friction losses in a 3 mm pipe

*M2 International Master in Transportation and Energy, INSA Hauts-de-France · Fluid Mechanics lab (Lab 2) · October 2026*

How much pressure does water lose as it flows through a thin straight pipe, and does that loss follow the textbook laws? We pushed water through a 3 mm pipe at ten flow rates, measured the pressure drop with U-tube manometers and the flow rate with a stopwatch and a balance, and compared the results with Poiseuille's law (laminar) and Blasius' law (turbulent).

This page is my own write-up of our group lab. All the numbers can be regenerated from the raw readings with a short Python script ([`analysis/analyse.py`](analysis/analyse.py)).

| | |
|---|---|
| **Team** | Nirav Prajapati, Ashikur Rahaman, Dhiman Chandra Sarker, Hamza Bassou |
| **Supervisor** | Jérémy Basley |
| **Measurements** | 9 October 2026 (room at 17.5 °C) |
| **Deliverables** | Technical note and a reverse-lecture presentation |
| **Tools** | Hydraulic bench, two U-tube manometers, balance, stopwatch, Excel, Python |

## In short

- Below Re ≈ 1,100 our data follow **Poiseuille's law within 2.7 % on average**. The fitted exponent is −0.978 against a theoretical −1.
- Somewhere **between Re ≈ 1,070 and 1,590** the points leave the laminar line. Ten points can bracket the transition, not pin it down.
- Above that, the points sit near the Blasius curve but **rise again** instead of following its gentle decline. The flow was most likely still transitional, not fully turbulent.
- While writing this page I re-analysed one reading the group had excluded (see [Re-analysis](#re-analysis-of-the-excluded-mercury-reading)). Once converted correctly, it fits the same picture.

## Why it matters

Every metre of pipe costs pumping power. Wall friction turns part of the flow's mechanical energy into heat, and the pressure drop it causes (the *major head loss*, or *pertes de charge régulières* in French) has to be supplied by a pump. How that loss grows with flow rate depends on the regime:

- in laminar flow it is roughly **proportional to velocity**;
- in turbulent flow it grows roughly with **velocity to the power 7/4** (for smooth pipes).

Knowing which regime you are in, and where the switch happens, is what lets engineers size pumps, cooling circuits and fuel lines.

## The rig

![Simplified sketch of the test rig](figures/rig_schematic.svg)

*Figure 1. My simplified drawing of the bench (the original handout sketch is not reproduced here). A constant-head tank feeds a horizontal 3 mm pipe. Two pressure taps 524 mm apart connect to a water/air and a mercury/water U-tube manometer. A valve at the outlet sets the flow, and the water is collected in a beaker on a balance.*

Two manometers are there to cover two ranges. For the same pressure difference, the mercury column moves about **12.6 times less** than the water column, because

$$\Delta p = \rho_w\thinspace g\thinspace \Delta h_{water} = (\rho_{Hg} - \rho_w)\thinspace g\thinspace \Delta h_{Hg} \quad\Rightarrow\quad \frac{\Delta h_{water}}{\Delta h_{Hg}} = \frac{13\thinspace 600 - 1\thinspace 000}{1\thinspace 000} \approx 12.6$$

So the water/air manometer gives fine resolution for small losses, and the mercury one takes over when the water column would overflow.

### How we measured

1. Checked that the tank level was steady, then purged both manometers until the menisci matched with no flow.
2. Opened the valve to its smallest setting and waited until the manometer levels stopped drifting.
3. Read both water-column heights (A and B), and at the same time collected water for a timed interval and weighed it.
4. Repeated for larger openings, from the smallest flow rate to the largest.
5. At the largest flow rate the water column ran out of scale, so that point was read on the mercury manometer.
6. Re-checked the tank level and the manometer zero at the end.

The height of the outlet tube also matters: it sets the available head between the tank and the outlet, so it has to stay fixed during a run.

## The physics in six lines

| Quantity | Formula |
|---|---|
| Volume flow rate | $Q = \dfrac{m}{\rho\thinspace t}$ |
| Mean velocity | $U = \dfrac{Q}{S}, \quad S = \dfrac{\pi D^2}{4}$ |
| Reynolds number | $Re_D = \dfrac{U D}{\nu}$ |
| Linear head loss | $i = \dfrac{\Delta h}{L}$ |
| Head-loss coefficient | $\psi = \dfrac{2 g D\thinspace i}{U^2}$ (the Darcy friction factor in most textbooks) |
| Theory | Poiseuille $\psi = 64/Re_D$ · Blasius $\psi = 0.316\thinspace Re_D^{-1/4}$ |

On log-log axes both laws are straight lines: slope −1 for Poiseuille and −1/4 for Blasius. That is the easiest way to see which law the data follow.

Constants: D = 3 mm, L = 524 mm, ρ = 999 kg/m³, g = 9.81 m/s², ν = 1.0 × 10⁻⁶ m²/s, atmospheric pressure 101,500 Pa.

## Raw readings

All readings are in [`data/measurements.csv`](data/measurements.csv).

| # | Water collected (g) | Time (s) | Column A (mm) | Column B (mm) | Δh (mm water) |
|---|---|---|---|---|---|
| 1 | 429 | 1012 | 326.75 | 315.25 | 11.5 |
| 2 | 290 | 392 | 334.75 | 316.25 | 18.5 |
| 3 | 311 | 287 | 342.75 | 314.25 | 28.5 |
| 4 | 331 | 226 | 350.75 | 311.25 | 39.5 |
| 5 | 508 | 264 | 359.75 | 305.25 | 54.5 |
| 6 | 689 | 273 | 366.75 | 299.25 | 67.5 |
| 7 | 787 | 210 | 388.75 | 271.25 | 117.5 |
| 8 | 825 | 179 | 412.75 | 240.25 | 172.5 |
| 9 | 935 | 168 | 468.75 | 173.25 | 295.5 |
| 10 | 904 | 138 | 522.75 | 101.25 | 421.5 |
| 11* | 651 | 87 | 317.25 (Hg) | 356.75 (Hg) | 39.5 mm **mercury** |

\* Point 11 was read on the mercury manometer and left out of the submitted report. See the re-analysis below.

## Results

| # | U (m/s) | Re_D | ψ measured | ψ Poiseuille | ψ Blasius | Gap to Poiseuille |
|---|---|---|---|---|---|---|
| 1 | 0.060 | 180 | 0.3585 | 0.3557 | 0.0863 | +0.8 % |
| 2 | 0.105 | 314 | 0.1893 | 0.2038 | 0.0751 | −7.1 % |
| 3 | 0.153 | 460 | 0.1359 | 0.1392 | 0.0682 | −2.3 % |
| 4 | 0.207 | 622 | 0.1031 | 0.1030 | 0.0633 | +0.2 % |
| 5 | 0.272 | 817 | 0.0824 | 0.0784 | 0.0591 | +5.2 % |
| 6 | 0.357 | 1071 | 0.0594 | 0.0597 | 0.0552 | −0.7 % |
| 7 | 0.531 | 1591 | 0.0469 | 0.0402 | 0.0500 | +16.5 % |
| 8 | 0.653 | 1956 | 0.0455 | 0.0327 | 0.0475 | +39 % |
| 9 | 0.788 | 2362 | 0.0534 | 0.0271 | 0.0453 | +97 % |
| 10 | 0.928 | 2780 | 0.0550 | 0.0230 | 0.0435 | +139 % |

![Friction coefficient against Reynolds number](figures/psi_vs_reynolds.svg)

*Figure 2. ψ against Re on log-log axes. The first six points sit on the Poiseuille line. From point 7 they bend away and level out near 0.05, close to but not on the Blasius line. The hollow marker is the corrected mercury reading.*

![Head loss against velocity](figures/head_loss_vs_velocity.svg)

*Figure 3. The same data seen as head loss against velocity. The laminar points follow a slope of 1 (loss proportional to velocity). The fast points climb more steeply, like the 7/4 slope of turbulent flow.*

For comparison, here is the chart we made in Excel for the submitted report:

![Original Excel charts from the group report](figures/original_group_excel_plots.png)

*Figure 4. Our original Excel charts: ψ against Re on linear axes (left) and log-log axes (right), with the Poiseuille and Blasius curves.*

### Power-law fits

Fitting a straight line to ln ψ against ln Re gives ψ = K·Reⁿ:

| Points | Fitted law | R² | What it tells us |
|---|---|---|---|
| 1–6 (Re 180–1,071) | ψ = 55.3 · Re^−0.978 | 0.996 | Almost exactly Poiseuille (64 · Re^−1) |
| 7–10 (Re 1,591–2,780) | ψ = 0.0037 · Re^+0.34 | 0.76 | Not a turbulent law: ψ goes *up* at the last points. Descriptive only |

## What we found

**The laminar regime is confirmed.** Points 1–6 sit on Poiseuille's line within 2.7 % on average (worst case 7.1 % at Re ≈ 314). That is the same size as our reading uncertainty (next section), so the agreement is as good as this setup can show.

**The transition is bracketed, not located.** Point 6 (Re ≈ 1,071) is still laminar. Point 7 (Re ≈ 1,591) is already 16 % above Poiseuille. Everything we can honestly say is that the departure starts somewhere between those two. The often-quoted value of about 2,000–2,300 is a guide, not a constant: inlet disturbances, wall roughness and the length the flow needs to develop all shift it.

**The upper points are not fully turbulent.** ψ reaches a minimum of about 0.045 near Re ≈ 1,960 and then rises. A smooth pipe in fully developed turbulence would show ψ slowly *decreasing* (Blasius). Three explanations are possible, and our data cannot separate them:

1. the flow is still **transitional**: intermittent puffs of turbulence add losses;
2. the flow is **not fully developed** between the taps. A rough rule for laminar entrance length is $L_e \approx 0.06\thinspace Re\thinspace D$, which gives about 0.19 m at Re = 1,071 and 0.50 m at Re = 2,780. That is the same order as our 0.524 m tap spacing. We did not record how far the first tap is from the inlet, so this stays a hypothesis;
3. at 3 mm diameter, small **wall roughness or imperfections** are not negligible relative to D.

## Re-analysis of the excluded mercury reading

The last point (651 g in 87 s) was read on the mercury manometer: 39.5 mm. In the group workbook this 39.5 mm was used directly as if it were a water column. That gave ψ ≈ 0.004, an obviously wrong value, so the point was excluded from the report.

The reading itself was fine; only the conversion was missing. A mercury column must be multiplied by about 12.6 to get the equivalent water column:

$$\Delta h_{water} = 39.5 \times \frac{13\thinspace 600 - 999}{999} \approx 498 \text{ mm} \quad\Rightarrow\quad Re \approx 3\thinspace 180,\ \ \psi \approx 0.050$$

This point lands right next to points 9 and 10, about 18 % above Blasius (0.042). It does not change any conclusion, but it extends the data to Re ≈ 3,200 and supports the reading that the flow was still transitional there. This correction is mine, made while writing this page; it was not part of the submitted report.

## How sure are we?

We had no instrument specifications, so we assumed ±1 mm per meniscus reading, ±1 g on the balance and ±1 s on the stopwatch. Because ψ ∝ Δh / U² and U ∝ m / t:

$$\frac{\delta\psi}{\psi} = \sqrt{\left(\frac{\sqrt{2}\cdot 1\thinspace \text{mm}}{\Delta h}\right)^2 + \left(\frac{2\thinspace \delta m}{m}\right)^2 + \left(\frac{2\thinspace \delta t}{t}\right)^2}$$

| Point | Δh (mm) | Relative uncertainty on ψ |
|---|---|---|
| 1 | 11.5 | ≈ 12 % |
| 4 | 39.5 | ≈ 4 % |
| 7 | 117.5 | ≈ 2 % |
| 10 | 421.5 | ≈ 1.5 % |

The manometer reading dominates at low flow, where the whole loss is only about a centimetre of water. The laminar deviations (2.7 % average) are well inside these bands, while the +16 % to +139 % departures at high Re are far outside them. They are real.

Two other limits worth knowing:
- **Water temperature.** We used ν ≈ 1.0 × 10⁻⁶ m²/s (water at about 20 °C), but the room was at 17.5 °C and we did not measure the water itself. At 17.5 °C, ν is about 6–7 % higher, which would lower every Re by the same amount. ψ itself does not depend on ν, but its comparison with 64/Re does.
- **Ten points.** Only two points fall in the interesting range between Re 1,100 and 2,000.

## If I ran it again

- Put five or six extra points **between Re 1,100 and 2,000**, where the transition happens.
- **Repeat each flow rate** two or three times to measure scatter instead of assuming it.
- Measure the **water temperature** in the tank.
- Note the **distance from the inlet to the first tap**, to test the developing-flow explanation.
- Convert the mercury readings in the spreadsheet from the start.

## Reproduce the numbers

You only need Python 3. No extra packages are required.

```bash
python analysis/analyse.py
```

This prints the results table and fits, writes [`data/results.csv`](data/results.csv) and redraws Figures 2 and 3 in [`figures/`](figures/).

```
├── README.md                 this report
├── data/
│   ├── measurements.csv      raw readings (mass, time, manometer columns)
│   └── results.csv           computed U, Re, i, psi, theory, uncertainty
├── analysis/
│   └── analyse.py            the full calculation, standard library only
└── figures/                  SVG charts, rig sketch, original Excel charts
```

## References

1. O. Reynolds (1883). *An experimental investigation of the circumstances which determine whether the motion of water shall be direct or sinuous, and of the law of resistance in parallel channels.* Philosophical Transactions of the Royal Society of London, 174, 935–982.
2. H. Blasius (1913). *Das Ähnlichkeitsgesetz bei Reibungsvorgängen in Flüssigkeiten.* Forschungsheft 131, VDI, Berlin.
3. L. F. Moody (1944). *Friction factors for pipe flow.* Transactions of the ASME, 66, 671–684.
4. F. M. White. *Fluid Mechanics.* McGraw-Hill (chapter on viscous flow in ducts).
5. INSA Hauts-de-France, *Lab II: Major head losses and transition from laminar to turbulent regimes*, lab handout and spreadsheet guide (course material, not reproduced here).

---
*Lab work done as a team of four; this write-up, the Python re-analysis and the figures are by Ashikur Rahaman.*
