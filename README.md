# Window functions for a CHORD-like polyphase filter bank

**[Read the report (PDF)](report/paper.pdf)**

What changes when a spectrometer keeps the same four-tap polyphase filter
bank (PFB) but replaces its Hamming window with Hann or Dolph–Chebyshev?
The report compares leakage into other channels, power accuracy after
splitting a channel into finer bins, and the FPGA resources each window uses.

## Main findings

- **Channel isolation:** With 18-bit Q1.17 coefficients, Chebyshev-60 improves
  worst-case far-channel rejection by 9.91 dB over Hamming. With Q2.16
  coefficients, the improvement is 2.48 dB.
- **Fine-bin power:** Hamming gives the smallest mean absolute power error
  across the tone sweep. Chebyshev-60 gives the smallest error at the
  boundary between coarse channels.
- **FPGA cost:** All three windows use 32 multipliers in the 1,024-branch
  FIR comparison. This measurement covers the filter front end only.

## Report guide

| Section | Question |
| --- | --- |
| 2. Instrument parameters and filter comparison | How are the windows compared at equal cost, and how does coefficient precision affect their ranking? |
| 3. Output requantization | Is leakage still measurable after rounding each output component to four bits? |
| 4. Eightfold upchannelization | How closely does fine-bin power agree with a direct FFT of the same input? |
| 5. Scaled FPGA comparison | What changes in resource use and clock frequency when only the coefficient ROM changes? |

## Repository layout

- [`code/`](code/) — Python experiments and the scaled FPGA implementation.
- [`report/paper.pdf`](report/paper.pdf) — compiled report.
- [`report/src/paper.tex`](report/src/paper.tex) — LaTeX entry point.
- [`report/src/sections/`](report/src/sections/) — report text and tables.
- [`report/src/assets/`](report/src/assets/) — figures included in the report.
- [`report/src/references.bib`](report/src/references.bib) — bibliography.

## Run the experiments

From the repository root, install the Python dependencies and enter `code/`:

```sh
python -m pip install -r requirements.txt
cd code
```

Run the desired experiment below. Results go to `simulation_results/`.

| Report experiment | Command |
| --- | --- |
| Floating-point filter ranking | `python main_experiments.py` |
| Four-tap coefficient precision and peak scaling | `python quantized_18bit_comparison.py` |
| Four-bit output, isolated tone | `python quantized_4plus4_output_comparison.py` |
| Four-bit output, tone plus noise | `python noisy_leakage_comparison.py` |
| Eightfold upchannelization | `python secondary_fft_8x_comparison.py` |

For the FPGA comparison, run `make -C fpga_pfb sim` from `code/` to generate
the coefficient ROMs and check all three windows with Icarus Verilog.
`make -C fpga_pfb timing-sweep` synthesizes with Yosys and routes each window
with five seeds using `nextpnr-ecp5`, writing `fpga_pfb/reports/timing_seeds.csv`.

## Build the report

With `latexmk`, pdfLaTeX, and Biber installed, run from the repository root:

```sh
cd report/src
latexmk -pdf paper.tex
```

The build uses the figures in `report/src/assets/` and writes the PDF to
`report/paper.pdf`.

## License

[MIT](LICENSE)
