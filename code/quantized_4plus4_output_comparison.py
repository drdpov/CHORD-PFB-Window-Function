"""No-noise control: set the centered tone to seven codes RMS complex radius."""

import numpy as np

import main_experiments as exp
from quantized_18bit_comparison import FILTERS, K, M, prototype, save_rows


def main():
    rows = []
    sampling = exp.prepare_response_sampling(K)
    n = np.arange(4*M)
    rot = np.exp(2j*np.pi*np.arange(8192)/8192)
    for name, window in FILTERS.items():
        h = prototype(window, 17)
        powers = exp.interpolate_channel_powers(h, sampling)
        # For a real tone with two complex images the peak over phase is at
        # most sqrt(2) times its RMS radius (triangle inequality).
        far_bound = 7*np.sqrt(2*np.max(powers[:, abs(sampling["relative_channels"]) >= 4]))
        adj_bound = 7*np.sqrt(2*np.max(powers[len(powers)//2, [K-1, K+1]]))
        p = []
        # Compute target channel phasors directly, including the negative image.
        negative_carrier = np.exp(-4j*np.pi*K*n/M)
        center = np.hypot(h.sum(), abs(h @ negative_carrier))
        for offset in exp.TONE_OFFSETS:
            phasor = np.exp(2j*np.pi*offset*n/M)
            z = 7/center*((h @ phasor)*rot + (h @ (negative_carrier*phasor.conj()))*rot.conj())
            p.append(np.mean(np.clip(np.rint(z.real), -8, 7)**2
                             + np.clip(np.rint(z.imag), -8, 7)**2))
        rows.append(dict(window=name, phases=len(rot), centered_radius_codes=7,
                         scalloping_loss_db=-10*np.log10(min(p)/p[len(p)//2]),
                         centered_adj_peak_bound_codes=adj_bound,
                         far_peak_bound_codes=far_bound))
    save_rows("noiseless_output.csv", rows)


if __name__ == "__main__":
    main()
