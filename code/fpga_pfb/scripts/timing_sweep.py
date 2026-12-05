"""Route identical seed sets after `make synth` and save packed resource counts."""

import csv
import json
import subprocess

from generate_assets import FILTERS, ROOT


def main():
    rows = []
    for window in FILTERS:
        folder = ROOT / "build" / window
        for seed in range(1, 6):
            path = folder / f"aligned_{seed}.json"
            with path.with_suffix(".log").open("w") as log:
                subprocess.run([
                    "nextpnr-ecp5", "--85k", "--package", "CABGA381", "--speed", "6",
                    "--json", str(folder / f"pfb_fir_{window}.json"), "--freq", "100",
                    "--timing-allow-fail", "--seed", str(seed), "--report", str(path)
                ], check=True, stdout=log, stderr=log)
            data = json.loads(path.read_text())
            clock, = data["fmax"].values()
            rows.append(dict(window=window, seed=seed, achieved_mhz=clock["achieved"],
                             **{k: data["utilization"][k]["used"] for k in
                                ("MULT18X18D", "DP16KD", "TRELLIS_COMB", "TRELLIS_FF")}))
    report = ROOT / "reports" / "timing_seeds.csv"
    report.parent.mkdir(exist_ok=True)
    with report.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
