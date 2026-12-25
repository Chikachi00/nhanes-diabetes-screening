"""Check S28 and S29 against public summaries without participant data."""
from pathlib import Path

import numpy as np
import pandas as pd


def main():
    folder = Path(__file__).resolve().parents[1] / "analysis" / "stability"
    keys = ["analysis", "rule"]
    points = pd.read_csv(folder / "estimates.csv").set_index(keys)
    draws = pd.read_csv(folder / "replicates.csv").set_index(
        keys + ["rep"]
    ).sort_index()
    if not points.index.is_unique or not draws.index.is_unique:
        raise ValueError("Duplicate point or replicate keys")
    intervals = pd.read_csv(folder / "intervals.csv")
    if len(intervals) != 393 or intervals.duplicated(keys + ["reference", "metric"]).any():
        raise ValueError("Unexpected contrast count or duplicate contrasts")
    if len(draws) != 15000 or len(points) != 15:
        raise ValueError("Unexpected number of aggregate records")

    for row in intervals.itertuples():
        def values(rule):
            key = (row.analysis, rule)
            series = draws.loc[key, row.metric]
            np.testing.assert_array_equal(series.index, np.arange(1, 1001))
            return points.loc[key, row.metric], series.to_numpy()

        estimate, sample = values(row.rule)
        if row.reference != "absolute":
            baseline, paired = values(row.reference)
            estimate -= baseline
            sample = sample - paired
        if row.valid != 1000 or not np.isfinite(sample).all():
            raise ValueError(f"Invalid draws for {row}")
        lower, upper = np.quantile(sample, [0.025, 0.975])
        np.testing.assert_allclose(
            [estimate, lower, upper], [row.estimate, row.lo, row.hi],
            rtol=0, atol=1e-8, equal_nan=False, err_msg=str(row)
        )
    print(f"Verified {len(intervals)} estimates and paired percentile intervals.")


if __name__ == "__main__":
    main()
