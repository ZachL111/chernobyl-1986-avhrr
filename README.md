# Heat at the Chernobyl reactor in a weather satellite image of 26 April 1986

**Zachary J. Lewis** | Independent researcher

[zachthinksmedia@gmail.com](mailto:zachthinksmedia@gmail.com) | December 2026

[Read the paper](chernobyl-1986-avhrr.pdf) | [LaTeX source](chernobyl-1986-avhrr.tex) | [Verifier](verify.py) | [Data](data/README.md)

## Result

Reactor 4 of the Chernobyl nuclear power station exploded on 26 April 1986 at about 01:23:45 local time, which is 21:23:45
on 25 April in Universal Time. The weather satellite NOAA-9 passed over the site 14 hours and 39 minutes later, at 12:03
Universal Time. The station at Dundee received
the image in full resolution, and the sky over the plant was clear.

- The image shows a compact source of heat about 0.3 km from reactor 4, with an error of about 0.2 km.
- In the channel at 3.7 micrometres the raw count changed from 421 on the day before to 150. The four other
  channels agree on both days within three counts.
- The excess over the surrounding land is 17 times its scatter. No other clear place within 100 km has one like it on
  that day, but the day before there was one, 64 km away.
- The source radiated 7 to 14 MW if its temperature was between 700 and 1400 K, or 4 to 13 MW if the small
  excess of the day before is subtracted. The image alone excludes only temperatures below about 400 K. The heat available
  in the core makes more than about 600 K probable.

What the image does not show:

- It does not measure the temperature. It cannot tell the open reactor from burning debris or roofs beside it.
- Such a change can happen without an accident. Six of 4,000 random clear places changed at least as much between the two
  days. A cement works in Poland changed by half as much, and by slightly more in units of the scatter (8.7 against 8.2).
- It does not fully exclude a sheet of dull metal that mirrored the Sun.
- The result rests on this one image. An image of the first night, at 02:12, is undecided. It saw the reactor only at the edge of
  an element, the cooling pond beside it was warm as well, and cloud was close.

The heat of the reactor on 29 April has been known from the satellite Landsat 5 since 1986. A [paper of 1995 by J. R. Givri](https://doi.org/10.1016/0273-1177(95)00078-S)
probably reported heat from NOAA-9 images before us. We could not obtain it. We know only index words of its abstract and its
list of references, not which image it shows. We therefore do not claim that our result is new.

## Files

| File | Contents |
|---|---|
| [chernobyl-1986-avhrr.pdf](chernobyl-1986-avhrr.pdf), [chernobyl-1986-avhrr.tex](chernobyl-1986-avhrr.tex) | The paper and its source |
| [verify.py](verify.py), [verification.txt](verification.txt) | Program that recomputes the numbers in the paper, and its recorded output |
| [requirements.txt](requirements.txt) | The one package that the program needs, NumPy |
| [data/](data/README.md) | Raw counts around the reactor on both days, two original lines of the files, comparison places and tables, with sources and terms |
| [figures/](figures) | The pictures of Figure 1 |
| [SHA256SUMS](SHA256SUMS) | File hashes for this copy |

## Reproduction

### Rebuild the PDF

Use Tectonic or a standard pdfLaTeX installation. Figure 2 is drawn from tables in `data/` during the run.

```sh
tectonic chernobyl-1986-avhrr.tex
```

or

```sh
pdflatex -halt-on-error chernobyl-1986-avhrr.tex
pdflatex -halt-on-error chernobyl-1986-avhrr.tex
```

### Reproduce the numbers

Run the following with Python 3.9 or later:

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -I -B verify.py
```

The program reads only the files in `data/`, compares the numbers with the values printed in the paper and takes a
few seconds. It calibrates the raw counts and measures the reactor and 24 comparison places from them. Some numbers are read
from tables. Section 10 of the paper names them. Expected output is recorded in [verification.txt](verification.txt).

## Status and disclosure

This is a research preprint. It has not been reviewed by a human expert. Section 9 of the paper lists the limitations.

Zachary J. Lewis is the sole author. The author credits **Claude Opus 5.6** (Anthropic) as an AI research assistant.
AI tools searched the literature, wrote the programs, and prepared the manuscript under the author's direction.
A separate AI session measured the noon image again with its own program. It knew the claim but had not opened the files of this package.
Another AI session reviewed the finished paper, and its corrections are included.

The code and the text are under the [MIT License](LICENSE). The data keep the terms of their sources, see
[data/README.md](data/README.md).
