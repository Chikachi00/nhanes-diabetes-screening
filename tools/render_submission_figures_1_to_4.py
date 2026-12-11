"""Render the four production figures from the frozen aggregate figure inputs."""

import os
import runpy
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from PIL import Image


def render(output):
    root = Path(__file__).resolve().parents[1]
    renderer = root / "tools" / "render_figures.py"
    output.mkdir(parents=True, exist_ok=True)
    names = (
        "Figure1_cohort_flow",
        "Figure2_case_score_distribution",
        "Figure3_age_differences",
        "Figure4_calibration",
    )

    with TemporaryDirectory(dir=output) as temporary:
        scratch = Path(temporary)
        with patch.dict(os.environ, {"MPLCONFIGDIR": str(scratch / "mpl")}):
            from matplotlib.figure import Figure
            from matplotlib.text import Text

            original_savefig = Figure.savefig

            def save_without_panel_letters(figure, *args, **kwargs):
                for artist in figure.findobj(Text):
                    label = artist.get_text()
                    if label in ("A", "B", "C", "D"):
                        artist.set_text("")
                    elif label.startswith(("A  ", "B  ", "C  ", "D  ")):
                        artist.set_text(label[3:])
                return original_savefig(figure, *args, **kwargs)

            with patch.object(Figure, "savefig", save_without_panel_letters):
                with patch.object(sys, "argv", [str(renderer), str(scratch)]):
                    runpy.run_path(str(renderer), run_name="__main__")

        for number, name in enumerate(names, start=1):
            with Image.open(scratch / "figures" / f"{name}.png") as image:
                image.convert("RGB").save(
                    output / f"Figure {number}.tif",
                    compression="tiff_lzw",
                    dpi=(390, 390),
                )


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Usage: python tools/render_submission_figures_1_to_4.py OUTPUT_DIRECTORY")
    render(Path(sys.argv[1]).resolve())
