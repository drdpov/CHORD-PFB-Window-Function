#!/usr/bin/env python3
"""Generate Q2.16 PFB coefficients and bit-exact RTL test vectors."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import scipy.signal


ROOT = Path(__file__).resolve().parents[1]
N_CHAN = 1024
N_TAPS = 4
LANES = 8
GROUPS_PER_FRAME = N_CHAN // LANES
INPUT_BITS = 14
COEFF_BITS = 18
COEFF_FRAC_BITS = 16
OUTPUT_BITS = 18
INPUT_FRAC_BITS = 13
OUTPUT_FRAC_BITS = 16
OUTPUT_SHIFT = INPUT_FRAC_BITS + COEFF_FRAC_BITS - OUTPUT_FRAC_BITS
N_FRAMES = 6
RNG_SEED = 20250308

FILTERS = {
    "hamming": "hamming",
    "hann": "hann",
    "chebwin60": ("chebwin", 60.0),
}


def prototype(window_spec):
    length = N_CHAN * N_TAPS
    window = scipy.signal.get_window(window_spec, length)
    sinc = scipy.signal.firwin(
        length,
        cutoff=1.0 / N_CHAN,
        window="rectangular",
    )
    coefficients = window * sinc
    coefficients /= np.linalg.norm(coefficients)
    return coefficients


def quantize_coefficients(coefficients):
    scale = 1 << COEFF_FRAC_BITS
    minimum = -(1 << (COEFF_BITS - 1))
    maximum = (1 << (COEFF_BITS - 1)) - 1
    integers = np.rint(coefficients * scale).astype(np.int64)
    return np.clip(integers, minimum, maximum)


def twos_complement(value, bits):
    return int(value) & ((1 << bits) - 1)


def pack_values(values, bits):
    packed = 0
    for index, value in enumerate(values):
        packed |= twos_complement(value, bits) << (index * bits)
    return packed


def write_hex_words(path, words, width_bits):
    width_hex = (width_bits + 3) // 4
    path.write_text(
        "".join(f"{word:0{width_hex}x}\n" for word in words)
    )


def round_and_saturate(accumulator):
    half = 1 << (OUTPUT_SHIFT - 1)
    if accumulator >= 0:
        rounded = (accumulator + half) >> OUTPUT_SHIFT
    else:
        rounded = -(((-accumulator) + half) >> OUTPUT_SHIFT)
    minimum = -(1 << (OUTPUT_BITS - 1))
    maximum = (1 << (OUTPUT_BITS - 1)) - 1
    return min(max(rounded, minimum), maximum)


def generate_input_samples():
    rng = np.random.default_rng(RNG_SEED)
    count = N_FRAMES * N_CHAN
    indices = np.arange(count)
    signal = (
        2300.0 * np.sin(2.0 * np.pi * 37.25 * indices / N_CHAN)
        + 900.0 * np.sin(2.0 * np.pi * 201.0 * indices / N_CHAN + 0.4)
        + rng.normal(0.0, 700.0, count)
    )
    samples = np.rint(signal).astype(np.int64)
    minimum = -(1 << (INPUT_BITS - 1))
    maximum = (1 << (INPUT_BITS - 1)) - 1
    samples = np.clip(samples, minimum, maximum)
    samples[0:LANES] = np.array(
        [maximum, minimum, maximum, minimum, 0, 1, -1, maximum],
        dtype=np.int64,
    )
    return samples.reshape(N_FRAMES, N_CHAN)


def expected_outputs(samples, coefficient_integers):
    coefficients = coefficient_integers.reshape(N_TAPS, N_CHAN)
    outputs = []
    for frame in range(N_TAPS - 1, N_FRAMES):
        for group in range(GROUPS_PER_FRAME):
            group_outputs = []
            for lane in range(LANES):
                phase = group * LANES + lane
                accumulator = 0
                for tap in range(N_TAPS):
                    sample_frame = frame - (N_TAPS - 1) + tap
                    accumulator += int(samples[sample_frame, phase]) * int(
                        coefficients[tap, phase]
                    )
                group_outputs.append(round_and_saturate(accumulator))
            outputs.append(pack_values(group_outputs, OUTPUT_BITS))
    return outputs


def coefficient_rom_words(coefficient_integers):
    coefficients = coefficient_integers.reshape(N_TAPS, N_CHAN)
    words = []
    for group in range(GROUPS_PER_FRAME):
        values = []
        for lane in range(LANES):
            phase = group * LANES + lane
            for tap in range(N_TAPS):
                values.append(coefficients[tap, phase])
        words.append(pack_values(values, COEFF_BITS))
    return words


def main():
    (ROOT / "coeffs").mkdir(exist_ok=True)
    (ROOT / "vectors").mkdir(exist_ok=True)

    samples = generate_input_samples()
    input_words = [
        pack_values(
            samples[frame, group * LANES:(group + 1) * LANES],
            INPUT_BITS,
        )
        for frame in range(N_FRAMES)
        for group in range(GROUPS_PER_FRAME)
    ]
    write_hex_words(
        ROOT / "vectors" / "input_samples.mem",
        input_words,
        LANES * INPUT_BITS,
    )

    metadata = {
        "channels": N_CHAN,
        "taps": N_TAPS,
        "lanes": LANES,
        "groups_per_frame": GROUPS_PER_FRAME,
        "input_bits": INPUT_BITS,
        "input_format": "signed Q1.13",
        "coefficient_bits": COEFF_BITS,
        "coefficient_format": "signed Q2.16",
        "output_bits": OUTPUT_BITS,
        "output_format": "signed Q2.16",
        "output_shift": OUTPUT_SHIFT,
        "input_frames": N_FRAMES,
        "input_groups": len(input_words),
        "expected_output_groups": (N_FRAMES - N_TAPS + 1)
        * GROUPS_PER_FRAME,
        "filters": {},
    }

    for name, window_spec in FILTERS.items():
        floating = prototype(window_spec)
        quantized = quantize_coefficients(floating)
        rom_words = coefficient_rom_words(quantized)
        expected = expected_outputs(samples, quantized)
        write_hex_words(
            ROOT / "coeffs" / f"{name}_q2_16.mem",
            rom_words,
            LANES * N_TAPS * COEFF_BITS,
        )
        write_hex_words(
            ROOT / "vectors" / f"expected_{name}.mem",
            expected,
            LANES * OUTPUT_BITS,
        )
        reconstructed = quantized.astype(float) / (1 << COEFF_FRAC_BITS)
        error = reconstructed - floating
        metadata["filters"][name] = {
            "coefficient_l2_norm": float(np.linalg.norm(reconstructed)),
            "coefficient_sum": float(np.sum(reconstructed)),
            "maximum_integer_coefficient": int(np.max(np.abs(quantized))),
            "zero_coefficients": int(np.count_nonzero(quantized == 0)),
            "coefficient_sqnr_db": float(
                20.0
                * np.log10(
                    np.linalg.norm(floating) / np.linalg.norm(error)
                )
            ),
        }

    (ROOT / "vectors" / "metadata.json").write_text(
        json.dumps(metadata, indent=2) + "\n"
    )
    print(json.dumps(metadata, indent=2))


if __name__ == "__main__":
    main()
