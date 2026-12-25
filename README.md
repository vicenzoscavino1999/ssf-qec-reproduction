# Certified bounds on silent logical failure and postselection risk in small-set-flip decoding

Reproduction software and numerical certificates for the article by Vicenzo Scavino Alfaro.

**[Reproduction guide · version 6](REPRODUCTION.md)** · [Zenodo DOI 10.5281/zenodo.25640939](https://doi.org/10.5281/zenodo.25640939) · [`circuit-postselection-v6`](https://github.com/vicenzoscavino1999/ssf-qec-reproduction/releases/tag/circuit-postselection-v6)

With 64-bit Python 3.12, open a terminal in this directory and run

~~~sh
python reproducir.py quick
python reproducir.py postselection
~~~

Both commands use the standard library and the supplied data. The first checks the (17,18) certificate and the values in Tables 2 and 4. The second recomputes the combined, short-run and Lee bounds from the stored counts and decisions. The guide also covers fresh counts, BP+LSD scoring, the [Kunlun analysis](kunlun/README.md) and strip production.

[Paper (PDF)](manuscrito/Silent_logical_failure_in_small_set_flip_decoding.pdf) · [LaTeX source](manuscrito/Silent_logical_failure_in_small_set_flip_decoding.tex) · [Citation metadata](CITATION.cff) · [CC BY 4.0 for the author’s original material](LICENSE)
