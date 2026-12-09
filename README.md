# 2.4 GHz Chebyshev Bandpass Filter

This repository holds the design scripts, fabrication files, and results for a third-order Chebyshev bandpass filter built as the final project for ENGR 3183 (Electromagnetic Fields) at the University of Central Oklahoma. The filter is an edge-coupled (parallel half-wave) microstrip design centered at 2.4 GHz with a 5% fractional bandwidth, 0.1 dB passband ripple, and 50 Ω ports. The same design was laid out on two Rogers substrates, RO4350B and RO4003C, milled in-house on a Makera Carvera Air, fitted with edge-launch SMA connectors, and measured on a vector network analyzer so the two materials could be compared.

![Finished RO4003C and RO4350B filters with SMA connectors](images/report/fig7-finished-filters.jpg)

## Design specification

| Parameter | Value |
|---|---|
| Center frequency | 2.4 GHz |
| Fractional bandwidth | 5% |
| Response | Chebyshev, 0.1 dB ripple, N = 3 (four coupled sections) |
| Port impedance | 50 Ω |
| RO4350B | εr = 3.66, h = 0.762 mm, 17.5 µm (½ oz) copper |
| RO4003C | εr = 3.55, h = 0.813 mm, 17.5 µm (½ oz) copper |
| Smallest milled feature | 0.2 mm bit, design rule ≥ 0.22 mm |

The admittance-inverter values come from the 0.1 dB Chebyshev prototype (g1 = g3 = 1.0316, g2 = 1.1474), which gives even- and odd-mode impedances of 67.60/40.01 Ω for the outer sections and 53.87/46.65 Ω for the inner sections. The script then solves for the strip width and gap that produce those impedances on each substrate, sets each section to a quarter guided wavelength, and shortens it for open-end fringing. On RO4350B the outer sections come out at W = 1.363 mm, S = 0.236 mm, L = 18.515 mm and the inner sections at W = 1.617 mm, S = 1.304 mm, L = 18.164 mm, with a 1.645 mm wide 50 Ω feed. The RO4003C board is slightly wider and longer (outer gap 0.248 mm, feed 1.795 mm). The full tables are in [`design/results-ro4350b.txt`](design/results-ro4350b.txt) and [`design/results-ro4003c.txt`](design/results-ro4003c.txt), and the equations are written out step by step in [`docs/coupled-line-filter-equations.docx`](docs/coupled-line-filter-equations.docx).

## Repository layout

```
design/                 Python design and Gerber-generation scripts, plus their printed output
gerbers/ro4350b/        Top copper, ground plane, outline, and a zip for a PCB fab (RO4350B)
gerbers/ro4003c/        The same set for RO4003C
gerbers/alternates/     Exploratory layouts that were not built: FR-4, and 3% bandwidth versions
milling/ro4350b/        The exact files loaded into Makera Studio for the RO4350B board
milling/ro4003c/        The exact files loaded into Makera Studio for the RO4003C board
images/report/          Figures from the report: simulation, milling, finished boards, VNA plots
images/previews/        Rendered previews of each Gerber set
docs/                   Final report (PDF) and the worked design equations
archive/                Superseded Gerbers kept for reference (see archive/README.md)
```

## Running the scripts

The design script uses only the Python standard library, so it runs on any Python 3 install. The Gerber scripts use [shapely](https://pypi.org/project/shapely/) to merge each conductor into a single outline, which Makera Studio needs to avoid "shapes intersect" errors. Install it with `pip install -r requirements.txt`, then run everything from the `design/` folder.

```bash
cd design
python coupled_line_filter.py          # prints the synthesis table for RO4350B
python make_gerbers.py                 # writes gerbers/ro4350b/ and prints the layout and mill check
python make_clear_layer.py             # writes milling/ro4350b/ro4350b-copper-to-remove.gbr
```

Every substrate and design parameter can be changed with environment variables, so no code edits are needed for a different board. `ER`, `H_MM`, and `T_MM` set the dielectric constant, substrate height, and copper thickness, `FBW` sets the fractional bandwidth, `MIN_FEATURE` sets the mill check limit, and `TAG` names the output folder. `OUT_DIR` overrides where `make_gerbers.py` writes. For example, the RO4003C files were made with:

```bash
TAG=ro4003c ER=3.55 H_MM=0.813 python make_gerbers.py
TAG=ro4003c ER=3.55 H_MM=0.813 python make_clear_layer.py
```

Running the scripts as committed reproduces the RO4350B and RO4003C Gerbers and milling files in this repository byte for byte. The files in `gerbers/alternates/` were generated with an earlier version of the layout that ran the feeds all the way to the board edge, so regenerating them now gives a 0.5 mm edge gap instead.

## Fabrication

The boards were milled on a Makera Carvera Air with two bits, a 0.8 mm corn bit and a 0.2 mm flute bit. For each substrate, `milling/<substrate>/` holds the top copper (`*-top-copper.gbr`, identical to the `F_Cu` Gerber), the board outline, and an inverted "copper to remove" layer, since Makera Studio's copper operation pockets the inside of closed shapes. The feeds stop 0.5 mm short of the board edge so copper never touches the outline.

The first attempts did not clear the copper fully, so the end depth in Makera Studio was raised from 0.05 mm to 0.1 mm, and double-sided tape under the board fixed most of the leveling problem. The two narrowest gaps (the 0.236 mm and 0.248 mm outer coupling gaps) still did not cut through and were finished by hand with a knife, and some stray outer copper was removed by hand on the RO4003C board to break unwanted continuity.

| Figure 5: Makera Studio toolpath | Figure 6: Early attempt with uncleared copper |
|---|---|
| ![](images/report/fig5-makera-studio-toolpath.png) | ![](images/report/fig6-early-milling-attempt.jpg) |

## Results

Both filters were measured on a VNA and performed close to the design. The RO4003C board landed closest in frequency, centered at about 2.42 GHz (1% high), while the RO4350B board was centered at about 2.47 GHz (3% high) but was better matched, with a best S11 of about −23 dB against −17 dB for RO4003C. Both met the −16.4 dB return loss implied by the 0.1 dB ripple specification. The main gap between design and measurement was insertion loss: both boards peaked at about −4 dB of S21 rather than the ideal 0 dB. This is most likely from the fabrication itself (uneven milling depth, hand-cut gaps, and hand-soldered connectors) along with conductor and dielectric loss that the lossless design ignores.

| | Design | RO4350B | RO4003C |
|---|---|---|---|
| Center frequency | 2.40 GHz | ≈ 2.47 GHz (+3%) | ≈ 2.42 GHz (+1%) |
| Peak S21 | ≈ 0 dB | ≈ −4 dB | ≈ −4 dB |
| Best S11 | < −16.4 dB | ≈ −23 dB | ≈ −17 dB |

| Figure 8: RO4350B measured on the VNA | Figure 9: RO4003C measured on the VNA |
|---|---|
| ![](images/report/fig8-vna-ro4350b.png) | ![](images/report/fig9-vna-ro4003c.png) |

Before fabrication the design was checked in MATLAB and as a lumped-element equivalent in Multisim, whose S-parameters agreed with MATLAB and whose Smith chart showed the tight double loop around 50 Ω expected of a third-order Chebyshev passband.

**Figure 1: MATLAB filter specifications and simulated S-parameters**

![MATLAB filter design](images/report/fig1-matlab-design.png)

**Figure 2: Coupled-line filter circuit in Multisim**

![Multisim circuit](images/report/fig2-multisim-circuit.png)

| Figure 3: Simulated S11 and S22 on the Smith chart | Figure 4: Simulated S-parameter magnitude and phase |
|---|---|
| ![Multisim Smith chart](images/report/fig3-multisim-smith-chart.png) | ![Multisim S-parameters](images/report/fig4-multisim-s-parameters.png) |

The full write-up, including the calculations and discussion, is in [`docs/ENGR3183-final-report.pdf`](docs/ENGR3183-final-report.pdf).

## AI use

Claude (Anthropic) was used during this project to calculate the microstrip dimensions, write the Python scripts that generate the Gerber files, help interpret the simulation results, edit the wording of the final report, and organize this repository. All design decisions, simulations, fabrication, and measurements were done by Sophia Riggs.

## References

D. M. Pozar, *Microwave Engineering*, 4th ed., Wiley, 2012 (coupled-line bandpass design). J.-S. Hong and M. J. Lancaster, *Microstrip Filters for RF/Microwave Applications*, Wiley, 2001, ch. 5. E. Hammerstad and Ø. Jensen, "Accurate models for microstrip computer-aided design," IEEE MTT-S, 1980. M. Kirschning and R. H. Jansen, "Accurate wide-range design equations for the frequency-dependent characteristic of parallel coupled microstrip lines," IEEE Trans. MTT, 1984. M. Kirschning, R. H. Jansen, and N. H. L. Koster, "Accurate model for open end effect of microstrip lines," Electronics Letters, 1981.
