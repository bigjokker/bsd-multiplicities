# Which multiplicities occur for BSD data over the rationals?

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25856128.svg)](https://doi.org/10.5281/zenodo.25856128)

**Research draft · Version 1.0.0 · No independent human referee report**

[Paper (PDF, 28 pages)](reader/multiplicities.pdf) · [Guide for referees](reader/REFEREE_GUIDE.md) · [Reader guide](reader/README.md) · [LaTeX source](reader/multiplicities.tex) · [Release v1.0.0 and its assets](https://github.com/bigjokker/bsd-multiplicities/releases/tag/v1.0.0)

Can exactly five rational isomorphism classes of elliptic curves share the same Birch–Swinnerton-Dyer data? This draft argues that any such five have a sixth companion. It gives the possible positive multiplicities as 1, 2, 3, 4 and 6, with a sharp upper bound of two in odd rank. A single family of quadratic twists realizes all five sizes in rank two. For the full real period alone, multiplicity five also occurs.

The second half compares pairs joined by cyclic 16-isogenies. Four rank-three examples have the same labelled prime graph and the same six forward Selmer orders, yet exhibit all four possibilities for which of the two period-compatible pairs agree. The infinite families of rank at most one and the 320 individual rank-one certificates are separate results.

**Research process.** AI systems working under the names Sol, Fable522 and Astra contributed substantially to the mathematical ideas, construction of examples, proofs, literature analysis, writing, software and internal checks. The automated tests cover finite calculations and transcription of numerical evidence. They do not certify the general proofs or establish priority.

## Check the finite calculations

With Python 3.10 or later, run the following from the `reader` directory.

~~~text
python -I -B check_all.py
~~~

The checks use only the standard library and end with the line `PASS all ten runs and printed certificates in Sections 23-25`. The same ten runs passed on Windows and Linux. Instructions for six additional SageMath checks are in [reader/README.md](reader/README.md).

## Release assets

[Release v1.0.0](https://github.com/bigjokker/bsd-multiplicities/releases/tag/v1.0.0) has three assets.

- `multiplicities.pdf`: the 28-page draft.
- `BSD_reader.zip`: the same PDF, LaTeX source, guides, exact input records, programs and expected outputs.
- `ASSET_SHA256SUMS.txt`: the SHA-256 digests of the two downloads.

The `reader` directory and `SHA256SUMS.txt` in this repository are the contents of `BSD_reader.zip`, byte for byte. `SHA256SUMS.txt` lists the SHA-256 digests of the 39 files in `reader`; for example, `sha256sum -c SHA256SUMS.txt` checks them.

## Credit, licenses and citation

The repository belongs to bigjokker, who took part in the research and is responsible for this release. The draft itself has no byline; the AI contributions are described above. The Python programs (`reader/*.py`) are under the [MIT License](LICENSES/MIT.txt). The paper, LaTeX source, guides, data records, expected outputs and metadata are under [CC BY 4.0](LICENSES/CC-BY-4.0.txt). See [LICENSE.md](LICENSE.md) and [CITATION.cff](CITATION.cff).
