"""Upchannelize real CHORD-size PFB outputs and compare with a direct real FFT."""

import matplotlib.pyplot as plt
import numpy as np

from noisy_leakage_comparison import SCALE, quantize
from quantized_18bit_comparison import FILTERS, K, M, OUT, prototype, save_rows

FINE = 8
BLOCK = FINE*M
START = 3*M//2  # center the rectangular reference on the same input interval
GROUPS, RECORDS = 64, 32
OFFSETS = np.linspace(0, 1, 33)  # K to K+1
AMP = 2*np.sqrt(10**(8.676/10) / BLOCK)


def direct(x):
    return np.fft.rfft(x[..., START:START+BLOCK], axis=-1)[..., K*FINE:K*FINE+9]


def coarse(x, h):
    frames = x.reshape(-1, FINE+3, M)
    fir = sum(frames[:, t:t+FINE] * v for t, v in enumerate(h.reshape(4, M)))
    return np.fft.rfft(fir, axis=-1)[..., K:K+2]


def errors(on, ref, axis=0):
    return 10*np.log10(on.sum(axis=axis)/ref.sum(axis=axis))


def main():
    hs = [prototype(w, 17) for w in FILTERS.values()]
    sample = np.arange((FINE+3)*M)
    tones = []
    for offset in OFFSETS:
        phase = 2*np.pi*(K+offset)*sample/M
        quadratures = AMP*np.stack((np.cos(phase), -np.sin(phase)))
        # Ties go to the higher RF bin, identically for PFB and direct FFT.
        idx = int(np.floor(offset*FINE + 0.5))
        owner = int(offset >= 0.5)
        tones.append((idx, owner, direct(quadratures)[:, idx],
                      [coarse(quadratures, h)[:, :, owner] for h in hs]))

    rng = np.random.default_rng(60328)
    powers = np.empty((GROUPS, len(hs), len(tones)))
    refs = np.empty((GROUPS, 1, len(tones)))
    for g in range(GROUPS):
        x = rng.standard_normal((RECORDS, len(sample)))
        phase = rng.uniform(0, 2*np.pi, RECORDS)
        rotation = np.column_stack((np.cos(phase), np.sin(phase)))
        reference = direct(x)
        noise = [coarse(x, h) for h in hs]
        for j, (idx, owner, ref_tone, channel_tones) in enumerate(tones):
            refs[g, 0, j] = np.mean(abs(reference[:, idx] + rotation @ ref_tone)**2)/BLOCK
            for i, h in enumerate(hs):
                z = quantize(noise[i][:, :, owner] + rotation @ channel_tones[i])/SCALE
                fine = np.fft.fft(z, axis=-1)[:, idx % FINE]
                # Equal coherent gain for a tone at a coarse-channel center.
                powers[g, i, j] = (np.mean(abs(fine)**2)/FINE)*M/h.sum()**2

    e = errors(powers, refs)
    rows, summaries = [], []
    # Delete-one-group jackknife preserves pairing of windows, offsets and reference.
    leave = 10*np.log10((powers.sum(0)-powers)/(refs.sum(0)-refs))
    mae = np.mean(abs(e), axis=-1)
    jmae = np.mean(abs(leave), axis=-1)
    for i, name in enumerate(FILTERS):
        se = np.sqrt(GROUPS-1)*np.std(jmae[:, i]-jmae[:, 0])
        summaries.append(dict(window=name, mean_absolute_error_db=mae[i],
                              rms_error_db=np.sqrt(np.mean(e[i]**2)),
                              boundary_error_db=e[i, len(tones)//2],
                              mae_minus_hamming_db=mae[i]-mae[0], paired_se_db=se))
        for offset, error in zip(OFFSETS, e[i]):
            rows.append(dict(window=name, offset_from_boundary=offset-0.5,
                             nearest_total_power_error_db=error))
        plt.plot(OFFSETS-0.5, e[i], label=name)
    save_rows("upchannelization.csv", rows)
    save_rows("upchannelization_summary.csv", summaries)
    plt.xlabel("Tone offset from coarse boundary (channel spacings)")
    plt.ylabel("Nearest fine-bin power / direct FFT (dB)")
    plt.legend()
    plt.grid(alpha=0.25)
    plt.tight_layout()
    plt.savefig(OUT / "upchannelization.pdf")
    plt.close()


if __name__ == "__main__":
    main()
