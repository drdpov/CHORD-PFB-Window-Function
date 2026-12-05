"""Four-tap coefficient-only response sweep at the paper's real-input dimensions."""

import csv
from pathlib import Path

import main_experiments as exp
import matplotlib.pyplot as plt
import numpy as np

OUT = Path("simulation_results/chord_four_tap")
FILTERS = {"Hamming": "hamming", "Chebyshev-60": ("chebwin", 60), "Hann": "hann"}
M = exp.N_CHAN
K = exp.N_BINS // 2


def prototype(window, frac=None, peak_scale=False):
    h = exp.generate_win_coeffs(4, M, window)
    h /= np.linalg.norm(h)
    if frac is not None:
        scale = 2**frac
        gain = 131071 / (scale * np.max(abs(h))) if peak_scale else 1.
        h = np.clip(np.rint(h * gain * scale), -131072, 131071) / (scale * gain)
    return h


def save_rows(name, rows):
    OUT.mkdir(exist_ok=True, parents=True)
    with (OUT / name).open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def main():
    rows = []
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    for name, window in FILTERS.items():
        for fmt, frac in (("float64", None), ("Q1.17", 17), ("Q2.16", 16),
                          ("18-bit peak-scaled", 17)):
            h = prototype(window, frac, fmt == "18-bit peak-scaled")
            metrics = exp.measure_response(h, exp.prepare_response_sampling(K))
            checks = exp.validate_real_tones(h, 4)
            rows.append(dict(window=name, format=fmt, branches=M,
                             **metrics, validation_max_power_error=max(
                                 c["max_absolute_power_error"] for c in checks)))
            if fmt == "Q1.17":
                power = exp.prototype_power(h)
                for ax, span, floor in zip(axes, (1.5, 12), (-60, -125)):
                    n = int(span * exp.RESPONSE_FFT_SIZE / M) + 1
                    ax.plot(np.arange(n)*M/exp.RESPONSE_FFT_SIZE,
                            exp.db_power(power[:n]), label=name)
                    ax.set(xlim=(0, span), ylim=(floor, 2),
                           xlabel="Offset (channel spacings)")
                    ax.grid(alpha=0.25)
    axes[0].set_ylabel("Power relative to channel center (dB)")
    axes[1].legend()
    save_rows("coefficients.csv", rows)
    fig.savefig(OUT / "prototype_response.pdf")
    plt.close(fig)


if __name__ == "__main__":
    main()
