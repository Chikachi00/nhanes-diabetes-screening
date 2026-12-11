"""Build the five PeerJ main figures as standalone US Letter vector PDFs."""

from pathlib import Path
from shutil import copytree
from subprocess import run
from tempfile import TemporaryDirectory
import argparse
import os
import sys

from pypdf import PdfReader, PdfWriter, Transformation


def place_on_letter(source, destination):
    page = PdfReader(source).pages[0]
    width, height = float(page.mediabox.width), float(page.mediabox.height)
    scale = min(468 / width, 648 / height, 1)
    document = PdfWriter()
    canvas = document.add_blank_page(width=612, height=792)
    transform = Transformation().scale(scale).translate(
        (612 - width * scale) / 2, (792 - height * scale) / 2
    )
    canvas.merge_transformed_page(page, transform)
    document.write(destination)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output_directory", type=Path)
    args = parser.parse_args()
    target = args.output_directory.resolve()
    target.mkdir(parents=True, exist_ok=True)
    root = Path(__file__).resolve().parents[1]
    stems = (
        "Figure1_cohort_flow",
        "Figure2_case_score_distribution",
        "Figure3_age_differences",
        "Figure4_calibration",
    )
    with TemporaryDirectory(prefix="peerj_figures_", dir=target) as scratch:
        scratch = Path(scratch)
        out = scratch / "main"
        run([sys.executable, str(root / "tools" / "render_figures.py"), str(out)], check=True)
        module_path = Path("figure_updates/figure5_scienceplots_20261118")
        module = scratch / module_path.name
        copytree(root / module_path, module)
        environment = dict(os.environ, MPLCONFIGDIR=str(scratch / "mpl"))
        run([sys.executable, str(module / "code" / "make_figure5.py")], check=True, env=environment)
        for i, stem in enumerate(stems, 1):
            place_on_letter(out / "figures" / f"{stem}.pdf", target / f"Figure {i}.pdf")
        place_on_letter(module / "Review_with_panel_letters" / "Figure 5.pdf", target / "Figure 5.pdf")


if __name__ == "__main__":
    main()
