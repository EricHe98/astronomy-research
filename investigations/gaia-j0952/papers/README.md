# Building the J0952−3827 preprint

The [investigation README](../README.md) is the manuscript source. The initial
conversion used [9b47256](https://github.com/EricHe98/astronomy-research/commit/9b47256d2ff5be86fa5e5603c72d3123af9b31f6).
The operational **External Handoff** stays in the README. Future manuscript
edits need to be carried over to the TeX files separately.

## Compile locally

Use Linux or WSL with GNU Make, Python 3, curl, sed, sha256sum, and
[Tectonic](https://github.com/tectonic-typesetting/tectonic/releases/tag/tectonic%400.17.0)
0.17.0 on your PATH. From the repository root, run

```sh
cd investigations/gaia-j0952/papers
make
```

Open `build/main.pdf`. Use `make TECTONIC=/path/to/tectonic` to specify the
executable. Run `make clean` to remove the generated files and the downloaded
AASTeX archive. The first build needs network access for the archive and
Tectonic's TeX resources.

The Makefile downloads and checks the SHA-256 digest of the
[official AASTeX 7.0.2 distribution](https://journals.aas.org/aastex-package-for-manuscript-preparation/).
It uses the unmodified `aastex702` class in single-column `preprint` mode.
A build-local copy of the v7.1 BibTeX style clears a leftover year suffix
before the reverse pass and avoids a duplicate comma in preprint entries.
Tectonic runs BibTeX and the necessary LaTeX passes. The build checks the logs
for missing citations, unresolved references, missing characters, and
overflowing boxes.

## Files and PDF artifact

- `main.tex` contains the text through the acknowledgments and calls BibTeX
  before including `appendices.tex` for Appendices A–F.
- `references.bib` includes all 14 references, including the entry
  listed without author–year citations in the text.
- Figures 5, 6 and 8b use vector PDFs from [figures](../figures/), paired with the README’s SVGs. The remaining images use PNGs.
  Figure 8 combines two images under one caption. The J0651 comparison
  remains unnumbered.

The [J0952 preprint workflow](../../../.github/workflows/j0952-preprint.yml)
runs on pull requests and pushes to `main` that change the paper, figures, or
workflow. To download the PDF, open the successful run in GitHub Actions and
select **J0952-preprint** under **Artifacts**.
