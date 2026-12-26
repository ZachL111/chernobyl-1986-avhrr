# Data

The sources were read on 26 December 2026. The tables are plain CSV files. Positions are in degrees, dates in Universal Time.
Lines and samples count from 0. The excess and its scatter are in W/(m2 sr um). A value that is missing is written as `nan`.

## The reactor

| File | Rows | Contents |
|---|---:|---|
| `noon_25_april.npz`, `noon_26_april.npz` | 17 arrays each | The noon images around the reactor: raw counts of 121 by 121 elements in five channels, latitude, longitude and share of water of each element, time of each line, readings of the thermometers, the warm target and cold space for 181 lines, computed line and sample of the reactor, direction and distance of the satellite |
| `original_lines.npz` | 2 arrays | Line 1191 of 25 April and line 1083 of 26 April as they stand in the files, 14,800 bytes each |
| `known_words.npz` | 4 arrays | The 106 words of fixed content in each of the 401 lines around the reactor on both days |
| `landsat_29_april.npz` | 5 arrays | Bands 5 and 7 of Landsat 5 around the reactor on 29 April 1986, 21 by 21 elements of 30 m, with the UTM coordinates of the upper left corner (zone 35) |
| `water_map.npz` | 4 arrays | Share of water, in hundredths, in cells of 0.005 degrees around the plant |

A line of the files holds 3,700 groups of 32 bits, high byte first. Each group has three words of 10 bits, from the highest bit on, and two empty bits.
Counted from 1, words 1 to 6 are the frame sync, 9 to 12 the day and the time, 18 to 20 the thermometers, 23 to 52 the warm target in channels 3 to 5,
53 to 102 cold space in channels 1 to 5, 751 to 10,990 the Earth with 2,048 samples of five channels, and 10,991 to 11,090 a second pattern of fixed content.

## Comparison

| File | Rows | Contents |
|---|---:|---|
| `comparison_places.csv` | 53 | The reactor, 45 power stations and towns and seven works with furnaces: position, whether the place was clear on both days, excess and scatter on both days, and the change |
| `comparison_pixels.npz` | 250 arrays | Raw counts of 51 by 51 elements around the reactor and the 24 clear places on both days, share of water, lines without errors, slope and offset of the calibration for channels 3, 4 and 5, and the computed line and sample. The names begin with the key in `comparison_places.csv` |
| `figure_2.csv` | 19 | The points of Figure 2 |
| `random_places.csv` | 4,000 | Random clear places on land: position, excess and scatter on both days |
| `largest_changes.csv` | 12 | The six random places that changed at least as much as the reactor, on both days: raw counts of the element with the strongest channel 3 among the nine, and channel 4 of the coldest of the nine minus that of the warm land, K |
| `hot_spots.csv` | 697 | The highest element of each group of 5 by 5 in the two images with an excess above 0.20 and above 8 times the scatter: position, distance from the reactor, raw counts, excess and scatter |
| `clear_land.csv` | 12 | Clear dry land within several distances from the reactor: number of elements and area |
| `plume_random.csv` | 800 | Contrast along the wind at 400 random clear places on each day |

## Pointing, calibration and other passes

| File | Rows | Contents |
|---|---:|---|
| `shores.csv` | 132 | Windows with coasts and lakes: position, and what is left of the shift in lines and samples after the fit. Windows of the group `near` lie within 100 km of the reactor and were not used for the fit |
| `calibration_check.csv` | 173 | Temperatures at even places in channels 3, 4 and 5, ours and those of PATMOS-x |
| `recorder_test.csv` | 30 | The 15 possible choices of lines and samples of the recorder, and the number of elements of PATMOS-x that agree with each |
| `night_pass.csv` | 289 | The night pass of 26 April, 02:12: place of each element relative to the reactor, share of water, and excess. These are our results. The images themselves are not included |
| `night_cloud.csv` | 150 | The same pass: channel 4 minus that of the warm land, and channel 4 minus channel 5, in K, for the nine elements around the reactor and the 141 land elements of the fit |
| `night_footprints.csv` | 18 | Share of the cooling pond in four elements of this pass, and their response to a source at the reactor, where 1 is the full view of one sample. For the element with the largest excess also with the pointing moved by up to 0.6 lines and 0.7 samples. These shares follow from the field of view and are better than the shares of water in `night_pass.csv` |
| `noaa9_passes.csv` | 24 | Passes of NOAA-9 over the site from 25 April to 1 May 1986, computed from its orbit |

## Rules

`rules.md` is the text of the rules as it was saved on 26 December 2026, before the reactor was measured. It is unchanged. Section 3
of the paper says where we departed from it.

## Sources and terms

- **Dundee images.** NEODAAS Dundee Satellite Receiving Station (2020): Advanced Very High Resolution Radiometer (AVHRR) - Level 0 data
  from NEODAAS Dundee Satellite Receiving Station. Centre for Environmental Data Analysis, 26 December 2026.
  [Catalogue entry](https://catalogue.ceda.ac.uk/uuid/1d76c5f6007648f8b81c37cbcb62024a). The entry permits any use and names the licence
  "NOAA Open Access Data", which allows redistribution without restrictions. We read both in copies of the Internet Archive, of 11 April 2026
  ([entry](https://web.archive.org/web/20260411013859/https://catalogue.ceda.ac.uk/uuid/1d76c5f6007648f8b81c37cbcb62024a/)) and of 18 October 2025 (licence).
  The files are `N9.dat` of the passes `25/1217` and `26/1206` in the folder of April 1986.
- **EUMETSAT.** The night pass and the orbital elements come from the AVHRR fundamental data record,
  [doi:10.15770/EUM_SEC_CLM_0060](https://doi.org/10.15770/EUM_SEC_CLM_0060). Its terms are not known to us in detail, so only numbers derived from it are given.
- **PATMOS-x**, NOAA climate data record, [doi:10.1175/BAMS-D-12-00246.1](https://doi.org/10.1175/BAMS-D-12-00246.1).
- **Landsat 5**, U.S. Geological Survey, scene LT05_L2SP_182024_19860429_02_T1, public domain.
- **Global Surface Water**, Joint Research Centre. Source: EC JRC/Google.
