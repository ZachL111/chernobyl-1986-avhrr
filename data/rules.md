# Rules, written before the place was looked at

Written on 26 December 2026. Question: did the weather satellite NOAA-9 record heat, cloud or a plume at the
Chernobyl power station in the first hours after the explosion of 25 April 1986, 21:23:45 UTC?

## 1. What was known when these rules were written

**Time and place.** The explosion was at about 21:23:45 UTC on 25 April 1986
([De Geer, Persson and Rodhe 2017](https://doi.org/10.1080/00295450.2017.1384269)), which is 01:23:45 local time on
26 April. Reactor 4 stands at 51.3896 N, 30.0990 E. The fires on the roofs were out or under control by about 01:00 UTC on
26 April (05:00 local time, [World Nuclear Association after INSAG-1](https://world-nuclear.org/information-library/appendices/chernobyl-accident-appendix-1-sequence-of-events)).
Material was dropped on the reactor from 27 April on.

**Earlier satellite work.**
- Landsat 5, 29 April 1986, about 08:20 UTC: a hot spot at the reactor in bands 5 and 7
  ([Richter and others 1986](https://doi.org/10.1080/01431168608948979); [Rothery 1989](https://doi.org/10.1080/01431168908903976):
  1130 to 1430 K on roughly 2 m2; [Sadowski and Covington 1987, USGS Bulletin 1785](https://pubs.usgs.gov/bul/1785/report.pdf), who also
  report it gone on 8 May and the cooling pond warm on 22 April and cool on 29 April).
- [Givri 1995](https://doi.org/10.1016/0273-1177(95)00078-S): the words of its abstract found through an index include AVHRR, "NOAA 9",
  "hot spot", night, Chernobyl, April and 1986. The paper itself could not be read. It probably reports a hot spot at night in NOAA-9 data.
  The date is not known to us.
- [Toyota and others 1986](https://www.jstage.jst.go.jp/article/rssj1981/6/2/6_2_165/_article): an AVHRR picture of 1982, land cover only.
- A Soviet Meteor picture said to be from about 10 hours after the explosion, published by a group that claims odd cloud forms over the
  plant ([page](http://heliometr-doklad.narod.ru/puc3-1.html)). Only the caption and the text were read, the picture was not opened.
- No report of the passes used here was found in Crossref, OpenAlex, GitHub, Zenodo or SkyDex. That is a search result, not a proof.

**Open.** Whether NOAA-9 shows heat at the reactor in the first night or at the first noon, whether the site was clear, whether a plume can be
seen, and how strong a source can be excluded. If Givri 1995 already shows the same pass, the result is not new.

**What had been looked at.** Header, time code, thermometers, warm target and space view of all ten Dundee passes. Picture data only at
places more than 100 km from the reactor: coasts and lakes (pointing), steelworks, gas flares, power stations and random land (method).
In all programs the elements within 100 km of the reactor were masked. No value nearer than that had been read.

**What geometry says, before any value is read.**

| Pass | Reactor seen | Satellite zenith angle |
|---|---|---|
| 25 April 12:14 UTC, full resolution (before the explosion) | line 1191.1, sample 696.7 of the file | 20 degrees |
| 26 April 02:12 UTC, GAC (4.8 hours after) | between two recorded lines: 1.2 full resolution lines from line 3474, at the edge of element 345 | 44 degrees |
| 26 April 12:03 UTC, full resolution (14.7 hours after) | line 1083.5, sample 909.3 of the file | 7 degrees |
| the other eight Dundee passes | outside the swath | |

The pointing was fitted on 35 to 43 coast and lake windows per full resolution pass (scatter 0.15 to 0.18 elements) and on 41 windows of the
GAC orbit (scatter 0.5 lines and 0.75 samples of full resolution). GAC keeps every third line only, so the night pass can miss a small source.

**What the method can see.** One megawatt radiated by a source of 700 to 1400 K adds about 0.055 W/(m2 sr um) to one square kilometre.
At noon the scatter of clear land is 0.011 to 0.012 of these units. A source must therefore radiate roughly 1 to 2 MW to be certain at noon.
Rothery's source of 29 April radiated about 0.3 MW and would not be certain. "Nothing seen" is a likely result and is worth a limit.

## 2. The measure

Program `spot.py`, as committed with these rules. Around a place the channel 3 radiance is predicted from channels 4 and 5 (by day also 1 and 2)
with a linear fit over clear dry land in a frame around it (full resolution: 6 to 25 elements away; GAC: 3 to 8). **Peak** is the largest
residual in the 3 x 3 elements around the place, **z** is the peak divided by the robust scatter of the frame.

Tests of the method far from the reactor, already done: Cherepovets steelworks z 49 and 43 on the two days, Lipetsk 22, Yenakiieve 23, Kosice 17 and 12,
Katowice 13, Krakow 12. Power stations under clear sky, among them Rivne and Khmelnytskyi: below 4. Of 3000 random clear land places 95 percent lie below z 3.5
and 99 percent below 7.3 at noon. In the night orbit 95 percent lie below 2.7 and 99 percent below 4.3.

## 3. Tests

**T0 Place.** Within 100 km of the reactor the shores of the Kyiv reservoir and of the cooling pond must fit the map to within one element. If not,
all other tests are given for a wider box and the claim is weakened.

**T1 Heat at the first noon (main test), 26 April 12:03 UTC.**
- *Seen*: z above 7.3; the peak on 26 April exceeds the peak on 25 April by more than 5 times the combined scatter; this change is larger than at
  every comparison place without furnaces that was clear on both days; the hottest element is one of the four around the computed position or touches them.
- *Hint*: z between 3.5 and 7.3, or one of the other points fails.
- *Not seen*: z below 3.5.

**T2 Heat in the first night, 26 April 02:12 UTC.** *Seen*: z above 5 in the 3 x 3 elements around line 3474, element 345, with undamaged lines.
*Hint*: 2.7 to 5. *Not seen*: below 2.7. Because the site lies between two lines, "not seen" excludes only a strong source.

**T3 Was the site clear?** *Clear*: all nine elements are within 6 K of the warm land around in channel 4 (water shares taken into account) and not brighter
in channel 1 than the land by more than 5 points of reflectance. *Cloudy*: none. Otherwise *partly*. Under cloud T1 and T2 say nothing about the reactor.

**T4 Strength.** If heat is seen: radiated power from the sum of the residuals in the 3 x 3 box, with a range for the transmission of the air (0.8 to 0.95 at noon),
and the band of temperature and area that fits channel 3 and does not break channels 4 and 5. If heat is not seen: the power that would have
given 5 times the scatter.

**T5 Plume, noon of 26 April.** Rays from the reactor every 10 degrees, 2 to 15 km long and 3 elements wide, against their two flanks, in channel 1, channel 4 and
channel 3 minus 4. *Seen*: the ray along the wind (ERA5 at 100 m, 925 and 850 hPa, within 30 degrees) is the strongest of all rays in at least two of the three
quantities, it is stronger than 99 percent of rays from random clear places, and it is absent on 25 April.

**T6 Cooling pond, for description only.** Channel 4 of the pond against the Kyiv reservoir on both days.

**T7 Other days, supporting.** The PATMOS-x record (0.1 degree, NOAA-9, day and night) from 20 April to 10 May 1986 at the reactor cell and its neighbours, with the same
thinking: channel 3 minus channel 4 against the frame, and against random land cells. It samples, so a missing signal means little.

## 4. What would speak against a hot spot

- The same excess on 25 April, or excess of the same size at comparison power stations, towns or shores.
- A damaged line: line or bit errors, single elements out of line in several channels, neighbours along the scan with impossible values. Line 3507 of the GAC file, 130 km
  from the reactor, holds four false values of 311 K. So the raw counts of all channels around the reactor are printed and looked at.
- A cloud edge, or sunlight mirrored by water, glass or metal (sun and satellite angles are given).
- A place off by more than one element.
- Random places that reach the same z more often than 1 in 100.

## 5. Weighing

The tests are weighed together, and every test that fails is reported with the result. A hot spot that passes T1 is called *seen*; T1 as a hint is only called a finding if an
independent pass supports it. Nothing is called new or first; at most "we found no earlier report", with Givri 1995 named as unread as long as it is.
Changes to these rules after this commit are added below with date and reason, and the numbers above stay as they are.

## 6. Changes

None.
