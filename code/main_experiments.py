"""Floating-point prototype comparison at the paper's CHORD dimensions.

A critically sampled 16384-phase PFB processes real samples at 3.2 GSPS and
retains 8192 bins (DC included, Nyquist excluded). Response metrics describe
phase-averaged real tones in an interior channel, including the negative-
frequency image. Separate time-domain checks cover interior and band-edge
tones. This is not a fixed-point or cycle-accurate FPGA simulation.
"""

from __future__ import annotations

import csv
import json
import platform
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy
import scipy.signal


# N_CHAN remains the number of polyphase branches / FFT length for callers
# importing the FIR helpers. It is NOT the number of retained real-input bins.
N_CHAN = 16384
N_BINS = N_CHAN // 2
F_S = 3.2e9
CHANNEL_SPACING_HZ = F_S / N_CHAN
TAPS = (2, 4, 8, 16)
TONE_OFFSETS = np.linspace(-0.5, 0.5, 1001)
RESPONSE_FFT_SIZE = N_CHAN * 256
RESPONSE_BATCH_SIZE = 32
BENCHMARK_SPECTRA = 256
BENCHMARK_REPEATS = 15
RESULTS_DIR = Path("simulation_results/chord_real_float")

WINDOWS = (
    ("boxcar", "boxcar"),
    ("hann", "hann"),
    ("hamming", "hamming"),
    ("blackman", "blackman"),
    ("blackmanharris", "blackmanharris"),
    ("nuttall", "nuttall"),
    ("kaiser_5.0", ("kaiser", 5.0)),
    ("kaiser_8.6", ("kaiser", 8.6)),
    ("kaiser_12.0", ("kaiser", 12.0)),
    ("chebwin_60", ("chebwin", 60.0)),
    ("chebwin_80", ("chebwin", 80.0)),
    ("chebwin_100", ("chebwin", 100.0)),
)

# Application-specific preference: favor low scalloping and adjacent isolation.
# CPU runtime is retained as a diagnostic, not an FPGA-cost ranking objective.
# Its former 10% weight is split equally between these two spectral metrics.
WEIGHTS = {
    "scalloping_loss_db": 0.25,
    "adjacent_rejection_db": 0.20,
    "far_rejection_db": 0.15,
    "integrated_far_rejection_db": 0.10,
    "enbw_channels": 0.10,
    "fir_macs_per_sample": 0.10,
    "latency_us": 0.10,
}

LOWER_IS_BETTER = {
    "scalloping_loss_db",
    "enbw_channels",
    "fir_macs_per_sample",
    "latency_us",
}

# A weighted sum must not allow low cost to compensate for unusable channel
# isolation. These gates are relative to the 4-tap Hamming baseline.
QUALITY_GATE_DELTAS = {
    "scalloping_loss_db": 0.5,
    "adjacent_rejection_db": -6.0,
    "far_rejection_db": -3.0,
    "integrated_far_rejection_db": -3.0,
}


def generate_win_coeffs(M, P, window_fn="hamming"):
    win_coeffs = scipy.signal.get_window(window_fn, M * P)
    sinc = scipy.signal.firwin(
        M * P,
        cutoff=1.0 / P,
        window="rectangular",
    )
    win_coeffs *= sinc
    return win_coeffs


def pfb_fir_frontend(x, win_coeffs, M, P):
    W = x.shape[0] // M // P
    x_p = x.reshape((W * M, P)).T
    h_p = win_coeffs.reshape((M, P)).T
    output_len = M * W - M + 1
    output_dtype = np.result_type(x.dtype, win_coeffs.dtype)
    x_summed = np.zeros((P, output_len), dtype=output_dtype)
    for t in range(output_len):
        x_weighted = x_p[:, t:t + M] * h_p
        x_summed[:, t] = x_weighted.sum(axis=1)
    return x_summed.T


def pfb_filterbank(x, win_coeffs, M, P):
    """Return valid spectra; retain full FFT behavior for complex-input callers."""
    x = x[:int(len(x) // (M * P)) * M * P]
    if len(x) < M * P:
        raise ValueError("Input must contain at least one complete prototype.")
    x_fir = pfb_fir_frontend(x, win_coeffs, M, P)
    if not np.iscomplexobj(x_fir):
        # Match the paper's P/2 bins; rfft's extra Nyquist bin is not retained.
        return np.fft.rfft(x_fir, P, axis=1)[:, :P // 2]
    return np.fft.fft(x_fir, P, axis=1)


def db_power(value):
    return 10.0 * np.log10(np.maximum(value, np.finfo(float).tiny))


def prepare_response_sampling(tone_channel=None):
    """Describe a real tone swept around a retained bin.

    Only indices are cached: constructing full interpolation-index matrices at
    CHORD dimensions would use hundreds of megabytes unnecessarily.
    """
    if tone_channel is None:
        tone_channel = N_BINS // 2
    if not 1 <= tone_channel < N_BINS - 1:
        raise ValueError("The swept channel must have two retained neighbors.")
    relative_channels = np.arange(N_BINS) - tone_channel
    channel_zero_idx = int(np.where(relative_channels == 0)[0][0])
    channel_minus_one_idx = int(np.where(relative_channels == -1)[0][0])
    channel_plus_one_idx = int(np.where(relative_channels == 1)[0][0])
    center_offset_idx = int(np.argmin(np.abs(TONE_OFFSETS)))
    positive_boundary_idx = int(np.argmin(np.abs(TONE_OFFSETS - 0.5)))

    return {
        "tone_channel": tone_channel,
        "relative_channels": relative_channels,
        "channel_zero_idx": channel_zero_idx,
        "channel_minus_one_idx": channel_minus_one_idx,
        "channel_plus_one_idx": channel_plus_one_idx,
        "center_offset_idx": center_offset_idx,
        "positive_boundary_idx": positive_boundary_idx,
    }


def prototype_power(h):
    """Sample the real FIR response without truncating long prototypes."""
    if RESPONSE_FFT_SIZE < len(h):
        raise ValueError("Response FFT must not truncate the prototype.")
    response_power = np.abs(np.fft.rfft(h, RESPONSE_FFT_SIZE)) ** 2
    response_power /= response_power[0]
    return response_power


def sample_response_power(response_power, channel_offsets):
    """Interpolate |H|^2 using periodicity and real-FIR conjugate symmetry."""
    wrapped = np.mod(channel_offsets, N_CHAN)
    folded = np.minimum(wrapped, N_CHAN - wrapped)
    positions = folded * RESPONSE_FFT_SIZE / N_CHAN
    lower_indices = np.floor(positions).astype(np.int64)
    upper_indices = np.minimum(lower_indices + 1, len(response_power) - 1)
    fractions = positions - lower_indices
    lower = response_power[lower_indices]
    upper = response_power[upper_indices]
    return lower + fractions * (upper - lower)


def real_tone_channel_powers(response_power, tone_channels, output_channels):
    """Phase-averaged output power for unit-amplitude real cosine tones.

    Averaging over input phase cancels interference between the two tone
    images, including at DC and Nyquist. These are raw FFT powers, not a
    one-sided PSD with doubled interior bins.
    """
    tones = np.asarray(tone_channels)[..., None]
    channels = np.asarray(output_channels)
    positive = sample_response_power(response_power, tones - channels)
    negative = sample_response_power(response_power, -tones - channels)
    return 0.25 * (positive + negative)


def interpolate_channel_powers(h, sampling):
    response_power = prototype_power(h)
    tone_channel = sampling["tone_channel"]
    center_reference = float(
        real_tone_channel_powers(response_power, tone_channel, tone_channel)[0]
    )
    powers = np.empty((len(TONE_OFFSETS), N_BINS))
    for start in range(0, len(TONE_OFFSETS), RESPONSE_BATCH_SIZE):
        stop = start + RESPONSE_BATCH_SIZE
        tones = tone_channel + TONE_OFFSETS[start:stop]
        powers[start:stop] = real_tone_channel_powers(
            response_power, tones, np.arange(N_BINS)
        ) / center_reference
    return powers


def measure_response(h, sampling):
    powers = interpolate_channel_powers(h, sampling)
    relative_channels = sampling["relative_channels"]
    zero_channel = sampling["channel_zero_idx"]
    minus_one_channel = sampling["channel_minus_one_idx"]
    plus_one_channel = sampling["channel_plus_one_idx"]
    center_offset = sampling["center_offset_idx"]
    boundary_offset = sampling["positive_boundary_idx"]

    target_power = powers[:, zero_channel]
    scalloping_loss_db = -float(np.min(db_power(target_power)))

    adjacent_power_at_center = max(
        powers[center_offset, minus_one_channel],
        powers[center_offset, plus_one_channel],
    )
    adjacent_rejection_db = -float(db_power(adjacent_power_at_center))

    desired_power = target_power.copy()
    negative_offsets = TONE_OFFSETS < 0
    positive_offsets = TONE_OFFSETS > 0
    desired_power[negative_offsets] += powers[negative_offsets, minus_one_channel]
    desired_power[positive_offsets] += powers[positive_offsets, plus_one_channel]

    far_mask = np.abs(relative_channels) >= 4
    far_ratios = powers[:, far_mask] / desired_power[:, None]
    far_rejection_db = -float(db_power(np.max(far_ratios)))
    integrated_far_rejection_db = -float(
        db_power(np.max(np.sum(far_ratios, axis=1)))
    )

    boundary_pair_power = (
        powers[boundary_offset, zero_channel]
        + powers[boundary_offset, plus_one_channel]
    )
    boundary_pair_gain_db = float(db_power(boundary_pair_power))

    enbw_channels = float(
        N_CHAN * np.sum(np.abs(h) ** 2) / np.abs(np.sum(h)) ** 2
    )

    positive_response = prototype_power(h)
    below_half_power = np.flatnonzero(positive_response <= 0.5)
    if len(below_half_power):
        half_width_channels = below_half_power[0] * N_CHAN / RESPONSE_FFT_SIZE
        bandwidth_3db_channels = float(2.0 * half_width_channels)
    else:
        bandwidth_3db_channels = float("nan")

    return {
        "scalloping_loss_db": scalloping_loss_db,
        "adjacent_rejection_db": adjacent_rejection_db,
        "far_rejection_db": far_rejection_db,
        "integrated_far_rejection_db": integrated_far_rejection_db,
        "boundary_pair_gain_db": boundary_pair_gain_db,
        "enbw_channels": enbw_channels,
        "enbw_mhz": enbw_channels * CHANNEL_SPACING_HZ / 1e6,
        "bandwidth_3db_channels": bandwidth_3db_channels,
    }


def validate_real_tones(h, taps):
    """Check analytic powers against the actual real-input PFB.

    Cosine and sine runs give an exact two-phase ensemble average, avoiding
    finite-record cross terms between positive and negative tone images.
    The edge cases are diagnostics, not additional ranking objectives.
    """
    response_power = prototype_power(h)
    samples = np.arange(N_CHAN * (2 * taps))
    cases = (
        ("dc", 0.0),
        ("low_edge", 0.25),
        ("low_interior", 1.17),
        ("interior", N_BINS // 2 + 0.17),
        ("high_edge", N_BINS - 0.25),
        ("nyquist", float(N_BINS)),
    )
    diagnostics = []
    gain_squared = float(np.abs(np.sum(h)) ** 2)
    for name, tone in cases:
        phase = 2.0 * np.pi * tone * samples / N_CHAN
        actual = np.zeros(N_BINS)
        for signal in (np.cos(phase), np.sin(phase)):
            output = pfb_filterbank(signal, h, taps, N_CHAN)
            actual += 0.5 * np.mean(np.abs(output) ** 2, axis=0) / gain_squared
        predicted = real_tone_channel_powers(
            response_power, tone, np.arange(N_BINS)
        )
        error = float(np.max(np.abs(actual - predicted)))
        # The analytic response uses linear power interpolation on a grid.
        if error > 5e-4:
            raise RuntimeError(f"Real-tone validation failed: {name}: {error}")
        nearest_bin = min(int(np.floor(tone + 0.5)), N_BINS - 1)
        diagnostics.append({
            "case": name,
            "tone_channel": tone,
            "tone_frequency_hz": tone * CHANNEL_SPACING_HZ,
            "nearest_retained_bin": nearest_bin,
            "nearest_bin_power_relative_to_prototype_dc": float(actual[nearest_bin]),
            "max_absolute_power_error": error,
        })
    return diagnostics


def benchmark_filterbank(h, taps, benchmark_signal):
    pfb_filterbank(benchmark_signal, h, taps, N_CHAN)
    elapsed = []
    for _ in range(BENCHMARK_REPEATS):
        start = time.perf_counter()
        pfb_filterbank(benchmark_signal, h, taps, N_CHAN)
        elapsed.append(time.perf_counter() - start)

    median_seconds = float(np.median(elapsed))
    runtime_ms = median_seconds * 1e3
    throughput_msps = benchmark_signal.size / median_seconds / 1e6
    return runtime_ms, throughput_msps


def normalize_scores(rows):
    utilities = {metric: np.empty(len(rows), dtype=float) for metric in WEIGHTS}
    for metric in WEIGHTS:
        values = np.array([row[metric] for row in rows], dtype=float)
        low = float(np.min(values))
        high = float(np.max(values))
        if np.isclose(low, high):
            utilities[metric].fill(1.0)
        elif metric in LOWER_IS_BETTER:
            utilities[metric] = (high - values) / (high - low)
        else:
            utilities[metric] = (values - low) / (high - low)

    spectral_metrics = (
        "scalloping_loss_db",
        "adjacent_rejection_db",
        "far_rejection_db",
        "integrated_far_rejection_db",
        "enbw_channels",
    )
    spectral_weight = sum(WEIGHTS[metric] for metric in spectral_metrics)

    for idx, row in enumerate(rows):
        row["weighted_score"] = 100.0 * sum(
            WEIGHTS[metric] * utilities[metric][idx] for metric in WEIGHTS
        )
        row["spectral_score"] = 100.0 * sum(
            WEIGHTS[metric] * utilities[metric][idx]
            for metric in spectral_metrics
        ) / spectral_weight


def apply_quality_gates(rows):
    baseline = next(
        row for row in rows if row["window"] == "hamming" and row["taps"] == 4
    )
    thresholds = {
        "scalloping_loss_db": (
            baseline["scalloping_loss_db"]
            + QUALITY_GATE_DELTAS["scalloping_loss_db"]
        ),
        "adjacent_rejection_db": (
            baseline["adjacent_rejection_db"]
            + QUALITY_GATE_DELTAS["adjacent_rejection_db"]
        ),
        "far_rejection_db": (
            baseline["far_rejection_db"]
            + QUALITY_GATE_DELTAS["far_rejection_db"]
        ),
        "integrated_far_rejection_db": (
            baseline["integrated_far_rejection_db"]
            + QUALITY_GATE_DELTAS["integrated_far_rejection_db"]
        ),
    }
    for row in rows:
        row["quality_gate_pass"] = bool(
            row["scalloping_loss_db"] <= thresholds["scalloping_loss_db"]
            and row["adjacent_rejection_db"] >= thresholds["adjacent_rejection_db"]
            and row["far_rejection_db"] >= thresholds["far_rejection_db"]
            and row["integrated_far_rejection_db"]
            >= thresholds["integrated_far_rejection_db"]
        )
    return thresholds


def mark_pareto_front(rows):
    objectives = np.array(
        [
            [
                row["scalloping_loss_db"],
                -row["adjacent_rejection_db"],
                -row["far_rejection_db"],
                -row["integrated_far_rejection_db"],
                row["enbw_channels"],
                row["fir_macs_per_sample"],
                row["latency_us"],
            ]
            for row in rows
        ]
    )
    for idx, row in enumerate(rows):
        dominated = False
        for other_idx in range(len(rows)):
            if other_idx == idx:
                continue
            no_worse = np.all(objectives[other_idx] <= objectives[idx])
            strictly_better = np.any(objectives[other_idx] < objectives[idx])
            if no_worse and strictly_better:
                dominated = True
                break
        row["pareto_optimal"] = not dominated


def write_csv(rows):
    output_path = RESULTS_DIR / "pfb_filter_comparison.csv"
    columns = list(rows[0].keys())
    with output_path.open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)
    return output_path


def format_markdown_row(row):
    return (
        f"| {row['rank']} | {row['window']} | {row['taps']} | "
        f"{row['weighted_score']:.2f} | {row['scalloping_loss_db']:.2f} | "
        f"{row['adjacent_rejection_db']:.2f} | {row['far_rejection_db']:.2f} | "
        f"{row['enbw_channels']:.3f} | "
        f"{'yes' if row['quality_gate_pass'] else 'no'} | "
        f"{'yes' if row['pareto_optimal'] else 'no'} |"
    )


def write_summary(rows, quality_thresholds):
    baseline = next(
        row for row in rows if row["window"] == "hamming" and row["taps"] == 4
    )
    eligible = [row for row in rows if row["quality_gate_pass"]]
    best_by_taps = {
        taps: max(
            (row for row in eligible if row["taps"] == taps),
            key=lambda row: row["weighted_score"],
            default=None,
        )
        for taps in TAPS
    }
    unconstrained_winner = max(rows, key=lambda row: row["weighted_score"])
    best_overall = max(eligible, key=lambda row: row["weighted_score"])
    best_spectral = max(eligible, key=lambda row: row["spectral_score"])

    lines = [
        "# PFB filter comparison",
        "",
        f"- Real-input FFT length / polyphase branches: {N_CHAN}",
        f"- Retained bins: {N_BINS} (DC included, Nyquist excluded)",
        f"- Sampling frequency: {F_S / 1e9:.3f} GHz",
        f"- Channel spacing: {CHANNEL_SPACING_HZ / 1e3:.4f} kHz",
        f"- Input bandwidth: 0 to {F_S / 2e9:.3f} GHz",
        "- Arithmetic: floating point; no FPGA resource or timing simulation",
        f"- Response tone center: bin {N_BINS // 2} (interior, phase-averaged real tone)",
        f"- Tone offsets: {len(TONE_OFFSETS)} points from -0.5 to +0.5 channel",
        f"- Eligible balanced winner: **{best_overall['window']}, {best_overall['taps']} taps** ({best_overall['weighted_score']:.2f})",
        f"- Eligible spectral-only winner: **{best_spectral['window']}, {best_spectral['taps']} taps** ({best_spectral['spectral_score']:.2f})",
        f"- Unconstrained weighted winner: **{unconstrained_winner['window']}, {unconstrained_winner['taps']} taps**, but quality gate pass is **{unconstrained_winner['quality_gate_pass']}**",
        "",
        "Quality gates relative to the 4-tap Hamming baseline:",
        f"scalloping <= {quality_thresholds['scalloping_loss_db']:.2f} dB; "
        f"adjacent rejection >= {quality_thresholds['adjacent_rejection_db']:.2f} dB; "
        f"far rejection >= {quality_thresholds['far_rejection_db']:.2f} dB; "
        f"integrated far rejection >= {quality_thresholds['integrated_far_rejection_db']:.2f} dB.",
        "",
        "Metric conventions:",
        "- Adjacent rejection is measured at the channel center, not across the offset sweep.",
        "- Far rejection uses retained bins separated by at least four bins.",
        "- Far leakage is relative to target power plus the neighbor toward the tone offset.",
        "- Integrated far rejection sums those leakage ratios before taking the worst offset.",
        "- Real-tone powers include both spectral images; band edges are checked separately in real_tone_validation.json.",
        "- Runtime is a CPU benchmark of a real-input Hamming PFB, reused by tap count; it is not FPGA latency.",
        "- Latency is the nominal FIR midpoint delay, excluding FFT and hardware pipeline delays.",
        "- CPU runtime is diagnostic only and is excluded from scores and Pareto objectives.",
        "- Application-specific weights give 25% to scalloping and 20% to adjacent rejection.",
        "- These preferences favor Chebyshev-60 over Hann at four taps; they do not establish universal superiority.",
        "- Quality-gate deltas are unchanged; normalization uses all candidates.",
        "",
        "## Baseline",
        "",
        "| Rank | Window | Taps | Score | Scalloping dB | Adjacent rejection dB | Far rejection dB | ENBW channels | Eligible | Pareto |",
        "|---:|---|---:|---:|---:|---:|---:|---:|---|---|",
        format_markdown_row(baseline),
        "",
        "## Best eligible balanced score by tap count",
        "",
        "| Rank | Window | Taps | Score | Scalloping dB | Adjacent rejection dB | Far rejection dB | ENBW channels | Eligible | Pareto |",
        "|---:|---|---:|---:|---:|---:|---:|---:|---|---|",
    ]
    for taps in TAPS:
        if best_by_taps[taps] is not None:
            lines.append(format_markdown_row(best_by_taps[taps]))
        else:
            lines.append(f"| - | no eligible candidate | {taps} | - | - | - | - | - | no | - |")
    lines.extend(
        [
            "",
            "## Top 15 eligible balanced results",
            "",
            "| Rank | Window | Taps | Score | Scalloping dB | Adjacent rejection dB | Far rejection dB | ENBW channels | Eligible | Pareto |",
            "|---:|---|---:|---:|---:|---:|---:|---:|---|---|",
        ]
    )
    lines.extend(format_markdown_row(row) for row in eligible[:15])

    summary_path = RESULTS_DIR / "summary.md"
    summary_path.write_text("\n".join(lines) + "\n")
    return summary_path


def make_plots(rows):
    eligible = [row for row in rows if row["quality_gate_pass"]]
    top = eligible[:15][::-1]
    labels = [f"{row['window']} / {row['taps']}" for row in top]
    scores = [row["weighted_score"] for row in top]
    plt.figure(figsize=(10, 7))
    plt.barh(labels, scores)
    plt.xlabel("Balanced weighted score")
    plt.title("Top eligible PFB prototype configurations")
    plt.tight_layout()
    plt.savefig(RESULTS_DIR / "weighted_scores.png", dpi=160)
    plt.close()

    markers = {2: "o", 4: "s", 8: "^", 16: "D"}
    plt.figure(figsize=(10, 7))
    for taps in TAPS:
        selected = [row for row in rows if row["taps"] == taps]
        plt.scatter(
            [row["scalloping_loss_db"] for row in selected],
            [row["far_rejection_db"] for row in selected],
            marker=markers[taps],
            s=60,
            label=f"{taps} taps",
        )
    baseline = next(
        row for row in rows if row["window"] == "hamming" and row["taps"] == 4
    )
    plt.scatter(
        [baseline["scalloping_loss_db"]],
        [baseline["far_rejection_db"]],
        marker="*",
        s=220,
        color="black",
        label="4-tap Hamming baseline",
    )
    plt.xlabel("Worst target-channel scalloping loss (dB, lower is better)")
    plt.ylabel("Worst far-out rejection (dB, higher is better)")
    plt.title("Spectral trade-off")
    plt.grid(True, alpha=0.3)
    plt.legend()
    plt.tight_layout()
    plt.savefig(RESULTS_DIR / "spectral_tradeoff.png", dpi=160)
    plt.close()

    windows = [name for name, _ in WINDOWS]
    score_grid = np.empty((len(windows), len(TAPS)))
    for window_idx, window in enumerate(windows):
        for tap_idx, taps in enumerate(TAPS):
            row = next(
                row for row in rows
                if row["window"] == window and row["taps"] == taps
            )
            score_grid[window_idx, tap_idx] = row["weighted_score"]
    plt.figure(figsize=(8, 8))
    image = plt.imshow(score_grid, aspect="auto", cmap="viridis")
    plt.xticks(range(len(TAPS)), TAPS)
    plt.yticks(range(len(windows)), windows)
    plt.xlabel("Taps per channel")
    plt.ylabel("Prototype window")
    plt.title("Balanced weighted score")
    plt.colorbar(image, label="Score")
    plt.tight_layout()
    plt.savefig(RESULTS_DIR / "score_heatmap.png", dpi=160)
    plt.close()


def main():
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    sampling = prepare_response_sampling()
    rng = np.random.default_rng(20250308)
    benchmark_signal = rng.standard_normal(N_CHAN * BENCHMARK_SPECTRA)

    benchmark_by_taps = {}
    for taps in TAPS:
        print(f"Benchmarking {taps}-tap PFB", flush=True)
        benchmark_h = generate_win_coeffs(taps, N_CHAN, "hamming")
        benchmark_h /= np.linalg.norm(benchmark_h)
        benchmark_by_taps[taps] = benchmark_filterbank(
            benchmark_h,
            taps,
            benchmark_signal,
        )

    rows = []
    real_tone_validation = {}
    total = len(WINDOWS) * len(TAPS)
    completed = 0
    for window_name, window_spec in WINDOWS:
        for taps in TAPS:
            completed += 1
            print(f"[{completed:02d}/{total}] {window_name}, {taps} taps", flush=True)
            h = generate_win_coeffs(taps, N_CHAN, window_spec)
            response_metrics = measure_response(h, sampling)
            # Normalize for numerical conditioning without changing power ratios.
            h /= np.sum(h)
            real_tone_validation[f"{window_name}/{taps}"] = validate_real_tones(h, taps)
            runtime_ms, throughput_msps = benchmark_by_taps[taps]
            coefficient_count = taps * N_CHAN
            latency_us = (coefficient_count - 1) / (2.0 * F_S) * 1e6
            row = {
                "window": window_name,
                "taps": taps,
                **response_metrics,
                "coefficient_count": coefficient_count,
                "fir_macs_per_sample": taps,
                "latency_us": latency_us,
                "runtime_ms": runtime_ms,
                "throughput_msps": throughput_msps,
            }
            rows.append(row)

    normalize_scores(rows)
    quality_thresholds = apply_quality_gates(rows)
    mark_pareto_front(rows)
    rows.sort(key=lambda row: row["weighted_score"], reverse=True)
    eligible_rank = 0
    for rank, row in enumerate(rows, start=1):
        row["rank"] = rank
        if row["quality_gate_pass"]:
            eligible_rank += 1
            row["eligible_rank"] = eligible_rank
        else:
            row["eligible_rank"] = None

    csv_path = write_csv(rows)
    summary_path = write_summary(rows, quality_thresholds)
    make_plots(rows)
    validation_path = RESULTS_DIR / "real_tone_validation.json"
    validation_path.write_text(json.dumps(real_tone_validation, indent=2) + "\n")
    metadata = {
        "channels": N_BINS,
        "fft_length": N_CHAN,
        "polyphase_branches": N_CHAN,
        "input_type": "real",
        "arithmetic": "float64",
        "retained_bins": "0 through fft_length/2 - 1; Nyquist excluded",
        "sampling_frequency_hz": F_S,
        "nyquist_frequency_hz": F_S / 2,
        "channel_spacing_hz": CHANNEL_SPACING_HZ,
        "tap_counts": TAPS,
        "tone_offset_count": len(TONE_OFFSETS),
        "response_fft_size": RESPONSE_FFT_SIZE,
        "benchmark_spectra": BENCHMARK_SPECTRA,
        "benchmark_repeats": BENCHMARK_REPEATS,
        "benchmark_input_samples": int(benchmark_signal.size),
        "benchmark_scope": "CPU real-input PFB; Hamming timings reused by tap count",
        "response_tone_channel": sampling["tone_channel"],
        "response_power_convention": "phase-averaged real cosine, both images",
        "response_scope": "interior channel; separate real-tone band-edge checks",
        "far_minimum_bin_separation": 4,
        "window_convention": "scipy.signal.get_window default periodic (fftbins=True), as in main.py",
        "latency_convention": "nominal FIR midpoint delay, not FPGA pipeline latency",
        "python_version": platform.python_version(),
        "numpy_version": np.__version__,
        "scipy_version": scipy.__version__,
        "platform": platform.platform(),
        "machine": platform.machine(),
        "weights": WEIGHTS,
        "weight_rationale": "Application-specific: CPU runtime excluded; its former 10% split between scalloping and adjacent rejection",
        "pareto_objectives": list(WEIGHTS),
        "quality_gate_deltas_from_baseline": QUALITY_GATE_DELTAS,
        "quality_gate_thresholds": quality_thresholds,
    }
    (RESULTS_DIR / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")

    print(f"Wrote {csv_path}")
    print(f"Wrote {summary_path}")
    print(f"Wrote {validation_path}")
    print("Top five eligible configurations:")
    eligible = [row for row in rows if row["quality_gate_pass"]]
    for row in eligible[:5]:
        print(
            f"  {row['rank']:2d}. {row['window']:18s} {row['taps']:2d} taps "
            f"score={row['weighted_score']:.2f}, "
            f"scallop={row['scalloping_loss_db']:.2f} dB, "
            f"far={row['far_rejection_db']:.2f} dB"
        )


if __name__ == "__main__":
    main()
