# Material data

Conductivity, expansion, E and yield stress against temperature for Ti-6Al-4V, AlSi10Mg, 6061-T6, 7075-T6 and Inconel 718. Every value has its source and page (`sources.csv`), and what was not found is in `gaps.csv`:
nothing is guessed. These are the numbers of others, from documents that were opened and read. Nothing was measured by us. The program itself uses only the few values at room temperature in `caldera/problem.py`.

## What was corrected in the program

| Built-in value | Before | Now | Change | Source |
|---|---|---|---|---|
| Ti-6Al-4V, yield stress | 880 MPa | 827 MPa | -6.0% | MIL-HDBK-5J, PDF page 945, table 5.4.1.0(b): annealed plate of 0.19 to 2 in, A basis along, S basis across |
| 6061-T6, yield stress | 276 MPa | 241 MPa | -12.7% | MIL-HDBK-5J, PDF pages 566 and 567, table 3.6.2.0: sheet, and plate up to 3 in, across, A basis |
| 7075-T6, yield stress | 503 MPa | 462 MPa | -8.2% | MIL-HDBK-5J, PDF page 673, table 3.7.6.0(b1): plate of 1 to 2 in, across, A basis. No A value of plate up to 2 in is lower |
| 7075-T6, density | 2.81 g/cm3 | 2.796 g/cm3 | -0.5% | MIL-HDBK-5J, 0.101 lb/in3 (`7075-t6.csv`), a typical value. Dexter's decision of 27 December 2026 |
| Ti-6Al-4V, expansion | 8.6e-6 per K | 9.0e-6 per K | +4.7% | TIMET data sheet TMC-0150, page 1, table 2, up to 100 C. MIL-HDBK-5J, PDF page 952, says the same |
| 6061-T6, expansion | 23.6e-6 per K | 23.4e-6 per K | -0.8% | MIL-HDBK-5J, PDF page 575, figure 3.6.2.0, and NASA-CR-123772, PDF page 82 |

- **The old yield stresses were typical values, the new ones are minimums.** An A value is one that 99% of all pieces reach (with 95% confidence), an S value is the minimum of the specification.
- **Thick 7075-T6 plate is much weaker through its thickness:** 407 MPa at 2 to 2.5 in and 345 MPa at 3.5 to 4 in. The built-in 462 MPa does not cover that.
- **Not changed**, because the value lies between the sources: E (113.8, 68.9 and 71.7 GPa), Poisson's ratio, the conductivity (6.7, 167 and 130 W/(m K)) and the expansion of 7075-T6.
- **Parts of 7075-T6 weigh 0.5% less than before:** the engine mount 97.7 instead of 98.1 g. The part is the same, only its weight on paper changes.
- No calculated stress changes, and no other mass. The program uses the yield stress to refuse a limit above it, and for the safety factor in the report.
- Saved steps of earlier runs with a built-in material are not found again after this change, because their code contains the yield stress. Finished parts and their reports stay as they are.


## Scalmalloy, printed and heat-treated (325 C, 4 h), added on 31 December 2026

- **Yield stress 475 MPa:** the lowest value of a maker's data sheet, 490 +- 15 (95% of the specimens, 95% confidence). A university measured 476 +- 2 upright and 490 +- 2 lying. Density 2.67 g/cm3.
- **Fatigue depends on the surface.** Highest stress that 1e7 pulls from 10% to 100% do not break: about 90 MPa as printed, 193 turned, 209 shot peened (`scalmalloy.csv`, read from a curve, few specimens, high scatter).
- So a limit of 160 MPa is far below yield, but for endless load cycles it needs a turned or shot-peened surface. Loads that change their direction are harder on the metal, and nobody tested that here. The program does not calculate fatigue.

914 rows from 35 opened sources. Nothing is averaged, interpolated or extrapolated between sources. Gaps are in gaps.csv.

## How to read the tables
- MIL-HDBK-5J gives hot yield and E in percent of the room temperature value. `original_value` is that percentage; `value` = percentage x ONE room temperature value, named in the note. For another product form, multiply the percentage by the value of that form.
- "Room temperature" without a number is entered as 20 C (my convention). `original_temperature` = "not stated" means the page gives no temperature at all.
- `basis` says "typical" only where the source says so. "Not stated" means the page does not say what kind of value it is.
- `expansion_mean` (from a reference temperature to T) and `expansion_at_T` are different things. Do not put them into one curve.
- From MIL-HDBK-5J only sheet, plate, bar and tube (and 718 forgings) are entered. Extrusions, castings, clad sheet and the forgings of Ti, 6061 and 7075 have their own tables, not entered.

## Most important for safety
- The yield numbers that the program had before lay ABOVE the A basis of every entry read from MIL-HDBK-5J: Ti-6Al-4V 880 against 786 to 869 MPa, 6061-T6 276 against 241 to 248, 7075-T6 503 against 345 to 490. NACA TM 1419 (Table II) prints 276 MPa (40 ksi) as the TYPICAL value of 6061-T6.
- 7075-T6 plate is weakest through the thickness (short transverse): A basis 407 MPa at 2 to 2.5 in, 345 MPa at 3.5 to 4 in.
- Time at temperature decides for aluminium. MIL at 204 C: 6061-T6 keeps 69 % after 0.5 h, 60 % after 100 h, 40 % after 10,000 h; 7075-T6 keeps 50 %, 24 % and 17 %.
- Printed AlSi10Mg (T6R) tested at 200 C (30 min heating + 30 min at temperature): 129 MPa, but only 88 MPa if it was held at 210 C for 41 h before.

## Sources that disagree by more than about 10 % (not decided)
- Ti-6Al-4V conductivity: at 649 C 13.4 (TIMET manual), 14.9 (TIMET 1968), 17.5 W/(m K) (TIMET data sheet), all one maker. At 20 C 6.6 (TIMET) against 7.3 (MIL). Printed, as built: 5.4 to 5.5.
- Ti-6Al-4V E at 427 C: 82 (MIL; also dynamic, 1968), 88 (TIMET bar), 94 to 113 GPa (TIMET sheet band). Poisson 0.31 (MIL, TIMET sheet) against 0.342 (TIMET manual, mean of ten tests from 0.287 to 0.391).
- 6061-T6 conductivity at 20 to 25 C: 152 (MIL), 167 (1972 handbook), 174 W/(m K) (measured, SUMMERS-2015).
- 6061-T6 yield after 0.5 h: the 1972 handbook keeps 53 % at 260 C and 27 % at 316 C (of its own 38 C value), MIL 44 % and 19 %.
- 7075-T6 yield at 204 C after 0.5 h: 220 (1972 handbook), 231 (MIL, A basis), 271 to 278 MPa (NACA TN 3462, measured). E at 316 C: 35.6 (MIL) against 39.2 to 41.4 GPa.
- Inconel 718 conductivity at 21 to 25 C: 9.9 (AGAZHANOV-2019, measured) against 11.4 (SMC-045, calculated) and 11.7 W/(m K) (MIL). E at 871 C: 125 (Carpenter) against 139 and 142 GPa (dynamic). Yield at 538 C: 924 (MIL, S basis) to 1069 MPa (Carpenter), by product form.
- AlSi10Mg conductivity at 20 to 25 C, as built: 98 to 136 in most sources, 155 to 174 on a 150 C plate, 183 on a 200 C plate. Stress relieved at 270 to 300 C: 145 to 170, but 206 W/(m K) in YANG-2018.
- AlSi10Mg mean expansion: 27e-6/K for 25 to 300 C (EOS) against 23.5e-6/K up to 350 C (YANG-2018, after a first heating).
- AlSi10Mg yield at room temperature depends on the treatment: 206 to 275 as built, 160 to 211 stress relieved at 270 to 300 C, 145 to 169 at 350 C, 221 to 260 MPa for T6. Never mix heat treatments in one curve.

## Strong and weak sources
- Strong: MIL-HDBK-5J (basis stated, but hot values only as curves), SMC-045 (tables for 718), EOS-ALSI10MG-2022 (numbers of samples), LEHMHUS-2022 (hot tests of AlSi10Mg), NACA TN 3462 and TM 1419 (time at temperature stated, few specimens).
- Weak: the 1972 NASA handbooks (old data collected from others, poor scans), data sheets without basis, JUNE-2024 for E (small specimens).
- Not independent: HAYNES-H-3055D and SMC-045 (same conductivity and dynamic modulus, entered once); HAYNES and CARPENTER (same expansion); TIMET and NASA-CR-123775; 3DS-ALSI10MG and VANCAUWENBERGH-2021; the two DIEGIDIO sources; NASA-CR-123773 Figure 9.2111 and MIL-HDBK-5J (older issue); EOS-TI64-GRADE5 prints the three expansion numbers of the TIMET sheet for other temperature ranges.

## Values I trust least
- 7075 conductivity above 149 C (NASA-CR-123773 Figure 9.2111): temper not stated, rises by 30 % between 100 and 500 F without explanation.
- Ti-6Al-4V conductivity above about 480 C, see above.
- TIMET-MANUAL `expansion_at_T`: derivative of a printed formula; the curve on the same page lies 2 to 10 % lower.
- NASA-CR-123773 Figures 7.225 and 7.4131: the filling of the symbols is lost in the scan, the exposure times are assigned by order. The curve drawn for 1000 h at 149 C lies at about 159 MPa, the point I entered at 190 MPa.
- LEHMHUS-2022 at 450 C: two specimens per direction, 16 to 38 MPa. CARPENTER-718 at 760 C: yield printed equal to the tensile strength.
- SMC-045 Table 3 prints a lower E at 70 F (29.0) than at 100 F (29.8 x 1e3 ksi): copied as printed; Table 4 has the heat treatment stated.

## Left out on purpose
- SUMMERS-2015 yield of 6061: the yield figure and the ultimate strength figure show the same numbers, and the text gives another value.
- MAHMUD-2021: E of the stress relieved X and Y specimens (average does not fit the single values). AGAZHANOV-2019: conductivity at 1100 and 1400 K (outside the range of the paper's own equation).
- A paper that prints 1.3 to 5.4e-6/K for the expansion of Ti-6Al-4V, and an ATI sheet with two different densities in one line.
