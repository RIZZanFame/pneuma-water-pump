# PNEUMA — Pneumatic Water Pump
### CAD, FEA and CAM in SOLIDWORKS 2025

![Exploded view of the pneumatic water pump assembly](Report/figures/cad/assembly-exploded.png)

Course project for **040510 – Digital Technology in MME**, Tongji University (PoliTong double degree, Politecnico di Torino), autumn 2026.

Author: **Matteo Rizzolio**

The question behind the project: can one SOLIDWORKS model carry a pressure-intensifying pump from sizing through FEA and CAM to a design that can actually be built? This project does that, and records where the model, the drawings and the posted toolpath disagree.

## The pump

A Ø75 mm air piston drives a Ø50 mm water piston through a two-piece rod. The 2.25 area ratio raises a 0.60 MPa supply to an ideal stall pressure of 1.35 MPa. The 89 mm stroke sweeps 0.175 L per delivery stroke, or 5.24 L/min at 30 complete cycles per minute in the ideal case.

- 22 BOM items and 76 component instances; 12 items modelled for the project
- 6.20 kg assembly, 526 × 100 mm overall envelope
- transparent acrylic barrels, AISI 304 caps, 6061-T6 pistons and rods
- no prototype: all results come from the CAD model, hand calculations and SOLIDWORKS Simulation/CAM

## What is in the repository

| Folder | Content |
|---|---|
| `Report/` | Final 34-page report (`main.pdf`), XeLaTeX source, figures and Python checks |
| `CAD/` | Custom SOLIDWORKS parts, subassemblies, complete assembly, 2D drawings and exploded animation |
| `FEM/` | SOLIDWORKS reports for the rod tension, rod buckling and air-piston studies, with the solver record and plots |
| `CAM/` | Posted FANUC-style NC programme `O0001`, nine-tool setup sheet, toolpath simulation video and STL |

## Main results

- **Actuating rod, return stroke (6061-T6, 2443 N):** peak von Mises stress 61.5 MPa at the R0.5 fillet, yield factor 4.47; maximum displacement 21.3 µm.
- **Actuating rod, linear buckling (2651 N reference load):** first eigenvalue 20.75, elastic buckling load 55.0 kN, about 21 times the delivery thrust.
- **Air piston, static at 0.60 MPa:** the native fixed-boundary study reports 1.24 MPa, but carries only 2163.96 N (81.6 % of the nominal full-bore load). The independent axisymmetric check gives 24–29 MPa at 1 mm outside the sharp support edge; contact and preload remain open.
- **CAM, AISI 304 guide cap:** 14 programmed operations, nine tools and 43.60 min of feed and dwell. The posted path cuts the barrel seat 10.00 mm deep against 9.90 mm nominal, leaves the guide bore at Ø20.80 mm for reaming without a posted reaming cycle, and changes from G54 to G55 without a stop. The report sets out the corrected sequence.
- **Design review:** the outlet tee cannot be retained because the cap has only a plain Ø21 H7 guide bore, with no R1/2 thread; the tee is also rated to 1.0 MPa against an ideal 1.35 MPa stall pressure. The modelled piston O-ring squeeze is 31 % in the air cylinder and 62 % in the water cylinder, and the space behind the water piston has no vent.

## Before opening the files

To open the CAD, keep the `CAD/` folder structure intact and use SOLIDWORKS 2025 or newer. The assembly also references four SOLIDWORKS Toolbox families; another computer may need the matching configurations. The raw supplier CAD models downloaded from CADENAS (SMC valve, tee and fitting; SKF seal) are excluded because the download terms restrict onward copying; the report's exported catalogue drawing sheets are retained for reference. Obtain the models from the manufacturers' catalogues and relink them if you need the complete assembly tree. Original file names and spellings are retained so internal references still resolve.

The standard-library checks in `Report/scripts/` can be run with `python3 design_checks.py` and `python3 nc_checks.py`; `axisym_fe.py` also requires NumPy and Matplotlib.
