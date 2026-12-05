"""Measure integrated victim-bin excess power after 4+4-bit requantization."""

from itertools import product

import numpy as np

from quantized_18bit_comparison import FILTERS, K, M, prototype, save_rows

# Unit variance white real input, unit L2 prototypes: bin noise power = 1,
# and each interior I/Q component has approximately 1/sqrt(2) RMS.
SCALE = 2 * np.sqrt(2)


def quantize(z):
    return (np.clip(np.rint(SCALE*z.real), -8, 7)
            + 1j*np.clip(np.rint(SCALE*z.imag), -8, 7))


def main():
    hs = np.array([prototype(w, 17) for w in FILTERS.values()])
    n = np.arange(4*M)
    batches, draws = 64, 16384
    rng = np.random.default_rng(60327)
    rows = []
    for separation in (4, 8, 16):
        weights = hs * np.exp(-2j*np.pi*(K + separation)*n/M)
        projection = np.vstack([weights.real, weights.imag])
        # Outputs from the same white real ADC record are jointly Gaussian:
        # sample the exact projected covariance instead of generating 4M
        # time samples per independent record. Includes inter-window correlation.
        root = np.linalg.cholesky(projection @ projection.T)

        def draw_noise():
            v = root @ rng.standard_normal((root.shape[1], draws))
            a, b = np.split(v, 2)
            return a + 1j*b

        for offset, cnr in product((0., 0.375, 0.5), (55, 70)):
            tone = np.exp(2j*np.pi*(K + offset)*n/M)
            pos = weights @ tone
            neg = weights @ tone.conj()
            # Identical input amplitude; reference is a centered Hamming tone.
            amp = 2*10**(cnr/20)*np.linalg.norm(hs[0])/hs[0].sum()
            off, on = [], []
            for _ in range(batches):
                phase = np.exp(2j*np.pi*rng.random(draws))
                signal = amp/2*(pos[:, None]*phase + neg[:, None]*phase.conj())
                on.append(np.mean(abs(quantize(draw_noise() + signal))**2, axis=1))
                off.append(np.mean(abs(quantize(draw_noise()))**2, axis=1))
            off, on = np.array(off), np.array(on)
            baseline = off.mean(axis=0)
            excess = on.mean(axis=0) / baseline - 1
            # Delta-method SE of ratio of means; independent on/off records.
            residual = (on - (1 + excess)*off) / baseline
            se = residual.std(axis=0, ddof=1) / np.sqrt(batches)
            for i, name in enumerate(FILTERS):
                rows.append(dict(window=name, separation=separation,
                                 hamming_center_cnr_db=cnr, offset=offset,
                                 independent_records_per_arm=batches*draws,
                                 noise_power_codes2=baseline[i],
                                 excess_fraction=excess[i], standard_error=se[i],
                                 prequant_excess_fraction=amp**2/4*(
                                     abs(pos[i])**2 + abs(neg[i])**2)/np.sum(hs[i]**2)))
    save_rows("noisy_leakage.csv", rows)


if __name__ == "__main__":
    main()
